"""Lectura de SOLIDWORKS Simulation: API (con un objeto simulado) y listados CSV."""

import numpy as np
import pandas as pd
import pytest

import fea_results as fr
from fea_results.analysis.derived import principal_stresses, von_mises_from_components
from fea_results.readers.solidworks import LayoutError, parse_stress_array


def _sw_stress_array(n=20, seed=0, shear_order=("sxy", "sxz", "syz")):
    """Array plano como el de ICWResults.GetStress: [nodo, SX, SY, SZ, TXY, TXZ, TYZ, P1, P2, P3, VON, INT]."""
    rng = np.random.default_rng(seed)
    c = {k: rng.normal(0, 80, n) for k in ("sxx", "syy", "szz", "sxy", "syz", "sxz")}
    p = principal_stresses(c["sxx"], c["syy"], c["szz"], c["sxy"], c["syz"], c["sxz"])
    vm = von_mises_from_components(*(c[k] for k in ("sxx", "syy", "szz", "sxy", "syz", "sxz")))
    rows = np.column_stack([np.arange(1, n + 1), c["sxx"], c["syy"], c["szz"], *(c[k] for k in shear_order),
                            p[:, 0], p[:, 1], p[:, 2], vm, p[:, 0] - p[:, 2]])
    return rows.ravel(), c


def test_parse_stress_array_ok():
    arr, c = _sw_stress_array()
    df = parse_stress_array(arr)
    assert df["id"].tolist() == list(range(1, 21))
    assert np.allclose(df["syz"], c["syz"]) and np.allclose(df["sxz"], c["sxz"])


def test_shear_order_is_identified():
    arr, c = _sw_stress_array(shear_order=("sxy", "syz", "sxz"))
    df = parse_stress_array(arr)
    assert np.allclose(df["syz"], c["syz"]) and np.allclose(df["sxz"], c["sxz"])


def test_wrong_layout_raises():
    arr, _ = _sw_stress_array()
    with pytest.raises(LayoutError):
        parse_stress_array(arr[:-1])            # longitud no múltiplo de 12
    bad = arr.reshape(-1, 12).copy()
    bad[:, [1, 10]] = bad[:, [10, 1]]           # VON intercambiado con SX
    with pytest.raises(LayoutError):
        parse_stress_array(bad.ravel())


class _FakeResults:
    def __init__(self, arr):
        self.arr = arr

    def GetMaximumAvailableSteps(self):
        return 1

    def GetStress(self, node_or_elem, step, entities, units):
        return self.arr, 0  # pywin32 devuelve (valor, parámetro de salida)

    def GetTranslationalDisplacement(self, node_or_elem, step, entities, units):
        n = len(self.arr) // 12
        ux = np.linspace(0, 1, n)
        rows = np.column_stack([np.arange(1, n + 1), ux, 0 * ux, 0 * ux, ux])
        return rows.ravel(), 0


class _FakeStudy:
    def __init__(self, name, arr):
        self.Name, self.Results = name, _FakeResults(arr)


class _FakeCosmos:
    def __init__(self, arr):
        studies = [_FakeStudy("Estático 1", arr), _FakeStudy("Estático 2", arr)]

        class SM:
            StudyCount = 2

            def GetStudy(self, i):
                return studies[i]

        class Doc:
            StudyManager = SM()

        self.ActiveDoc = Doc()


def test_extract_study_with_fake_api():
    arr, _ = _sw_stress_array()
    rs = fr.readers.load_solidworks_study(study="Estático 2", cosmos=_FakeCosmos(arr),
                                          displacement_unit_code=0, displacement_unit="mm")
    assert rs.metadata["study"] == "Estático 2"
    assert {"von_mises", "s1", "tresca", "u"}.issubset(rs.data.columns)
    assert rs.data["u"].max() == pytest.approx(1.0)


def test_solidworks_list_files_merge(tmp_path):
    n = 5
    stress = pd.DataFrame({
        "Node": np.arange(1, n + 1),
        "X (mm)": np.arange(n) * 10.0, "Y (mm)": 0.0, "Z (mm)": 0.0,
        "VON: von Mises Stress (N/m^2)": np.array([10, 20, 30, 40, 50]) * 1e6,
    })
    disp = pd.DataFrame({"Node": np.arange(1, n + 1), "URES: Resultant Displacement (mm)": np.linspace(0, 0.4, n)})
    p1, p2 = tmp_path / "Tensiones-VON.csv", tmp_path / "Desplazamientos-URES.csv"
    # Preámbulo como el de un listado guardado y separador coma
    p1.write_text("Model name: soporte\nStudy name: Estático 1\n\n" + stress.to_csv(index=False))
    disp.to_csv(p2, index=False)
    rs = fr.readers.load_many([p1, p2])
    d = rs.data.set_index("id")
    assert d.loc[5, "von_mises"] == pytest.approx(50)   # N/m² → MPa
    assert d.loc[5, "u"] == pytest.approx(0.4)
    assert d.loc[3, "x"] == pytest.approx(20)


def test_cli_merges_several_files(tmp_path):
    from fea_results.cli import main

    n = 4
    a = pd.DataFrame({"Node": range(1, n + 1), "X (mm)": np.arange(n) * 5.0, "Y (mm)": 0.0, "Z (mm)": 0.0,
                      "VON: von Mises Stress (N/m^2)": np.arange(1, n + 1) * 1e7})
    b = pd.DataFrame({"Node": range(1, n + 1), "UX: X Displacement (mm)": np.linspace(0, 0.3, n)})
    pa, pb = tmp_path / "a.csv", tmp_path / "b.csv"
    a.to_csv(pa, index=False)
    b.to_csv(pb, index=False)
    out = tmp_path / "inf"
    assert main(["analyze", str(pa), str(pb), "-m", "S355", "-o", str(out)]) == 0
    html = out.with_suffix(".html").read_text(encoding="utf-8")
    assert "a.csv + b.csv" in html
