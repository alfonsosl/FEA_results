"""Lectores de Altair OptiStruct: .fem, ASCII OPTI (.disp, .strs, .spcf), .out y conjunto completo."""

from pathlib import Path

import numpy as np
import pytest

import fea_results as fr
from fea_results.readers.bulk_data import nastran_float, read_bulk_data
from fea_results.readers.optistruct_ascii import OptiFormatError, parse_blocks, read_opti_result, read_out
from fea_results.samples import optistruct_cantilever

DATA = Path(__file__).parent / "data"


def fx(*v):
    return "".join(f"{str(x):<8}" for x in v)


@pytest.fixture()
def fem_file(tmp_path):
    lines = ["SUBCASE       1", "  LABEL = Carga vertical", "  SPC = 1", "  LOAD = 3", "BEGIN BULK",
             fx("CORD2R", 5, 0, 0., 0., 0., 0., 0., 1., "+C1"), fx("+C1", 0., 1., 0.),
             "INCLUDE 'nodos.inc'",
             fx("GRID", 9, 5, 1., 0., 0.),
             fx("CHEXA", 1, 1, 1, 2, 3, 4, 5, 6, "+H1"), fx("+H1", 7, 8),
             fx("CQUAD4", 2, 2, 1, 2, 3, 4),
             fx("PSOLID", 1, 1), fx("PSHELL", 2, 1, 2.0),
             fx("MAT1", 1, "2.1+5", "", 0.3, "7.85-9", "", "", "", "+M1"), fx("+M1", 355., 355., 200.),
             fx("FORCE", 1, 5, 0, 100., 0., 0., -1.), fx("FORCE", 1, 6, 0, 50., 0., 0., -1.),
             fx("MOMENT", 2, 5, 0, 10., 1., 0., 0.),
             fx("LOAD", 3, 2., 1., 1, 0.5, 2),
             fx("PLOAD4", 4, 2, 1.0),
             fx("SPC1", 1, 123456, 1, "THRU", 4),
             "ENDDATA"]
    (tmp_path / "modelo.fem").write_text("\n".join(lines) + "\n")
    inc = ["GRID,1,,0.,0.,0.", "GRID,2,,10.,0.,0.", "GRID,3,,10.,10.,0.", "GRID,4,,0.,10.,0.",
           f"{'GRID*':<8}{'5':>16}{'':>16}{'0.':>16}{'0.':>16}", f"{'*':<8}{'10.':>16}",
           fx("GRID", 6, "", 10., 0., 10.), fx("GRID", 7, "", 10., 10., 10.), fx("GRID", 8, "", 0., 10., 10.)]
    (tmp_path / "nodos.inc").write_text("\n".join(inc) + "\n")
    return tmp_path / "modelo.fem"


def test_nastran_float():
    assert nastran_float("1.5-3") == pytest.approx(1.5e-3)
    assert nastran_float("-.5+2") == pytest.approx(-50)
    assert nastran_float("7.") == 7.0
    assert nastran_float("1.0D+3") == 1000.0


def test_bulk_data_model(fem_file):
    m = read_bulk_data(fem_file)
    n = m.nodes.set_index("id")
    assert tuple(n.loc[5]) == (0.0, 0.0, 10.0)          # GRID* (campo largo) desde INCLUDE
    assert tuple(n.loc[9]) == pytest.approx((0.0, 1.0, 0.0))  # CORD2R: x local = y básico
    assert m.elements[1] == ("CHEXA", 1, [1, 2, 3, 4, 5, 6, 7, 8])  # continuación
    assert m.materials.iloc[0]["E"] == 210000 and m.materials.iloc[0]["ST"] == 355
    # LOAD 3 = 2·(1·FORCE1 + 0,5·MOMENT2)
    assert m.load_sets[3] == pytest.approx([0, 0, -300, 10, 0, 0])
    assert m.load_resultant() == pytest.approx([0, 0, -300])
    assert m.spc_nodes == {1, 2, 3, 4}
    assert m.subcases[0] == {"id": 1, "label": "Carga vertical", "load": 3, "spc": 1}
    assert m.volume == pytest.approx(1000 + 100 * 2)      # hexa 10³ + quad 10²·t
    assert m.mass == pytest.approx(7.85e-9 * 1200)
    assert any("PLOAD4" in w for w in m.warnings)


def test_opti_blocks_and_validation():
    text = "ITERATION 0 1\n 1 2 LOAD\n 1 0 0 0 0 0 0\n 2 1 1 1 0 0 0\nITERATION 5 1\n 1 2 LOAD\n 1 9 0 0 0 0 0\n 2 9 0 0 0 0 0\n"
    blocks = parse_blocks(text)
    assert [b["iteration"] for b in blocks] == [0, 5]
    with pytest.raises(OptiFormatError):
        parse_blocks("ITERATION 0 1\n 1 3 LOAD\n 1 0 0 0 0 0 0\n")


def test_disp_last_iteration(tmp_path):
    p = tmp_path / "m.disp"
    p.write_text("ITERATION 0 1\n 1 2 LOAD\n 1 0 0 0 0 0 0\n 2 1 1 1 0 0 0\n"
                 "ITERATION 5 1\n 1 2 LOAD\n 1 9 0 0 0 0 0\n 2 9 0 0 0 0 0\n")
    df, meta = read_opti_result(p)
    assert meta["iteration"] == 5 and df["ux"].tolist() == [9, 9]
    df0, _ = read_opti_result(p, iteration=0)
    assert df0.set_index("id").loc[2, "uz"] == 1


def test_strs_shell_and_solid_rows(tmp_path):
    from fea_results.analysis.derived import von_mises_from_components as vm

    solid = [10, vm(100, 20, 0, 30, 0, 0), 100, 20, 0, 30, 0, 0]
    # Lámina: Z1 (σx=50, σy=0, τ=0) y Z2 (σx=−80, σy=10, τ=5) → gobierna Z2
    z2 = vm(-80, 10, 0, 5)
    shell = [20, z2, 50, -80, 0, 10, 0, 5]
    p = tmp_path / "m.strs"
    p.write_text("ITERATION 0 1\n 1 2 LOAD\n" + "\n".join(" ".join(f"{v:.6E}" for v in r) for r in (solid, shell)))
    df, meta = read_opti_result(p)
    d = df.set_index("id")
    assert d.loc[10, "tipo"] == "sólido" and d.loc[10, "sxy"] == pytest.approx(30)
    assert d.loc[20, "tipo"] == "lámina"
    c, r = (-80 + 10) / 2, np.hypot((-80 - 10) / 2, 5)
    assert d.loc[20, "s3"] == pytest.approx(c - r) and d.loc[20, "s1"] == pytest.approx(max(c + r, 0))
    assert meta["clasificación"][0]["incoherentes"] == 0


def test_read_out(tmp_path):
    p = tmp_path / "m.out"
    p.write_text("  OptiStruct 2024.1\n  *** ERROR # 1000\n   Missing property 7.\n  *** WARNING # 20\n  aspect\n"
                 "  Total Mass       =  6.280000E-04\n  Total Volume = 8.0E+04\n"
                 "  Mode   Frequency   Eigenvalue\n  1  12.5  6168.5\n  2  30.1  35766.2\n\n  ANALYSIS COMPLETED.\n")
    s = read_out(p)
    assert s.version == "2024.1" and len(s.errors) == 1 and len(s.warnings) == 1 and s.status == "critical"
    vals = dict(zip(s.metrics["magnitud"], s.metrics["valor"]))
    assert vals["Total Mass"] == pytest.approx(6.28e-4) and vals["Total Volume"] == pytest.approx(8e4)
    assert s.modes["modo"].tolist() == [1, 2]


def test_full_optistruct_set_matches_beam_theory(tmp_path):
    f = optistruct_cantilever(tmp_path)
    rs = fr.readers.load_many(list(f.values()), stress_unit="MPa", length_unit="mm", force_unit="N")
    assert rs.has_coords and rs.entity == "node" and len(rs) == 21 * 5 * 3
    # σxx máx en el centroide del primer elemento (x = 5, y = ±7,5): P (L−x) y / Iz
    Iz = 20 * 20**3 / 12
    assert rs.data["von_mises"].max() == pytest.approx(np.hypot(1000 * 195 * 7.5 / Iz,
                                                                np.sqrt(3) * 1000 / (2 * Iz) * (100 - 7.5**2)),
                                                       rel=1e-4)
    tip = rs.data[np.isclose(rs.data["x"], 200)]
    assert tip["uy"].mean() == pytest.approx(-1000 * 200**3 / (3 * 210000 * Iz), rel=1e-4)
    rep = fr.analyze(rs, fr.get_material("S355"))
    assert rep.equilibrium is not None and (rep.equilibrium["cumple"] == "sí").all()
    assert rep.extra["applied_load_source"] == "modelo (.fem)"
    assert rs.metadata["out"].version == "2024.1"
    assert set(rs.metadata["constrained_ids"]) == set(rs.data.loc[np.isclose(rs.data["x"], 0), "id"])


def test_element_location_uses_centroids(tmp_path):
    f = optistruct_cantilever(tmp_path)
    rs = fr.readers.load_altair([f["fem"], f["strs"]], location="element")
    assert rs.entity == "element" and len(rs) == 160
    assert rs.data.set_index("id").loc[1, ["x", "y"]].tolist() == pytest.approx([5.0, -7.5])


def test_messages_for_unusable_sets(tmp_path):
    f = optistruct_cantilever(tmp_path)
    with pytest.raises(ValueError, match="no contienen"):
        fr.readers.load_altair([f["fem"], f["out"]])
    h3d = tmp_path / "m.h3d"
    h3d.write_bytes(b"\x00\x01")
    with pytest.raises(ValueError, match="propietario"):
        fr.load(h3d)
    rs = fr.load(f["strs"])  # sin .fem: por elemento, sin coordenadas
    assert rs.entity == "element" and not rs.has_coords


def test_real_optistruct_op2():
    pytest.importorskip("pyNastran")
    rs = fr.load(DATA / "optistruct_hm14.op2")
    assert len(rs) == 977 and rs.has_coords
    assert {"ux", "sxx", "von_mises"}.issubset(rs.data.columns)
    assert rs.data["von_mises"].between(0, 1e4).all()
