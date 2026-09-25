"""Lector OP2 (Altair OptiStruct / Nastran)."""

import numpy as np
import pytest

pytest.importorskip("pyNastran")

import fea_results as fr  # noqa: E402
from fea_results.readers.nastran_op2 import _parse_grids, op2_to_dataframe  # noqa: E402

from op2_helpers import NODES, build_model  # noqa: E402


def test_nodal_averaging_solids_and_shells():
    df, meta = op2_to_dataframe(build_model(), "node")
    d = df.set_index("id")
    # Nodo 2: esquinas de CTETRA 1 (110) y CTETRA 2 (190) → media 150
    assert d.loc[2, "sxx"] == pytest.approx(150)
    assert d.loc[2, "von_mises"] == pytest.approx(150)
    # Nodo 3: 100 y 210 → 155
    assert d.loc[3, "von_mises"] == pytest.approx(155)
    # Nodos 6 y 7 solo de lámina: fibra más solicitada (σxx = −80 → vm 80, s3 = −80)
    assert d.loc[6, "von_mises"] == pytest.approx(80)
    assert d.loc[6, "s3"] == pytest.approx(-80) and d.loc[6, "s1"] == pytest.approx(0)
    # Desplazamientos, reacciones y coordenadas
    assert d.loc[5, "ux"] == pytest.approx(0.004)
    assert d.loc[1, "rfx"] == pytest.approx(-500)
    assert tuple(d.loc[5, ["x", "y", "z"]]) == NODES[5]
    assert any("centro" in w for w in meta["warnings"])


def test_element_location():
    df, _ = op2_to_dataframe(build_model(), "element")
    d = df.set_index("id")
    assert d.loc[1, "von_mises"] == pytest.approx(100)  # valor en el centroide
    assert d.loc[2, "von_mises"] == pytest.approx(200)
    assert d.loc[10, "von_mises"] == pytest.approx(80)
    assert tuple(d.loc[1, ["x", "y", "z"]]) == pytest.approx((2.5, 2.5, 2.5))


def test_resultset_from_op2_model():
    df, meta = op2_to_dataframe(build_model(), "node")
    rs = fr.from_dataframe(df, stress_unit="MPa", length_unit="mm", force_unit="N", metadata=meta)
    rep = fr.analyze(rs, fr.get_material("S355"))
    assert rep.stats.loc["von_mises", "máx"] == pytest.approx(200)


@pytest.mark.parametrize("fmt", ["optistruct", "nx", "msc"])
def test_real_op2_file_roundtrip(tmp_path, fmt):
    """OP2 binario real escrito con pyNastran en formato OptiStruct/NX/MSC y leído con fr.load."""
    model = build_model(with_stress=False)
    path = tmp_path / f"modelo_{fmt}.op2"
    model.write_op2(str(path), nastran_format=fmt)
    rs = fr.load(path, stress_unit="MPa", length_unit="mm", force_unit="N")
    d = rs.data.set_index("id")
    assert rs.has_coords and len(rs) == len(NODES)
    assert d.loc[7, "ux"] == pytest.approx(0.006)
    assert d.loc[1, "rfx"] == pytest.approx(-500)
    assert d.loc[3, "u"] == pytest.approx(np.hypot(0.002, 0.002))


def test_deck_grid_parser(tmp_path):
    fem = tmp_path / "modelo.fem"
    fem.write_text(
        "$ OptiStruct deck\n"
        "BEGIN BULK\n"
        + "".join(f"{v:<8}" for v in ("GRID", "1", "", "0.", "0.", "0.")) + "\n"
        + "".join(f"{v:>8}" if i else f"{v:<8}" for i, v in enumerate(("GRID", "2", "", "10.0", "2.5-1", "-1.+1"))) + "\n"
        + "GRID,3,,1.0,2.0,3.0\n"
        + f"{'GRID*':<8}{'4':>16}{'':>16}{'1.5':>16}{'2.5':>16}\n"
        + f"{'*':<8}{'3.5':>16}\n"
        + "ENDDATA\n"
    )
    df = _parse_grids(fem).set_index("id")
    assert tuple(df.loc[2]) == pytest.approx((10.0, 0.25, -10.0))
    assert tuple(df.loc[3]) == (1.0, 2.0, 3.0)
    assert tuple(df.loc[4]) == (1.5, 2.5, 3.5)


def test_op2_without_geometry_uses_deck(tmp_path):
    """OP2 sin geometría + fichero .fem de OptiStruct para las coordenadas (vía CLI)."""
    from pyNastran.op2.op2_geom import OP2Geom

    from fea_results.cli import main

    geo = build_model(with_stress=False)
    res = OP2Geom(debug=None)  # sin nodos ni elementos: solo resultados
    res.displacements = geo.displacements
    res.spc_forces = geo.spc_forces
    op2_path = tmp_path / "solo_resultados.op2"
    res.write_op2(str(op2_path), nastran_format="optistruct")
    fem = tmp_path / "modelo.fem"
    fem.write_text("BEGIN BULK\n" + "".join(f"GRID,{n},,{x},{y},{z}\n" for n, (x, y, z) in NODES.items()) + "ENDDATA\n")

    rs_no = fr.load(op2_path)
    assert not rs_no.has_coords
    rs = fr.load(op2_path, deck=fem)
    assert rs.has_coords and rs.data.set_index("id").loc[5, "x"] == 10.0

    out = tmp_path / "inf"
    assert main(["analyze", str(op2_path), "--deck", str(fem), "-o", str(out)]) == 0
    assert out.with_suffix(".html").exists()
