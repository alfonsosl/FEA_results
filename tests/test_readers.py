import io

import pandas as pd
import pytest

import fea_results as fr
from fea_results.readers.columns import match_column


@pytest.mark.parametrize("header,canon,unit", [
    ("Equivalent (von-Mises) Stress (MPa)", "von_mises", "MPa"),
    ("S.Mises @Loc 1", "von_mises", None),
    ("S.Max. Principal", "s1", None),
    ("S.Min. Principal", "s3", None),
    ("Total Deformation (mm)", "u", "mm"),
    ("U.U2", "uy", None),
    ("RF.RF1", "rfx", None),
    ("Node Number", "id", None),
    ("X Location (m)", "x", "m"),
    ("COORD.COOR3", "z", None),
    ("SXY [Pa]", "sxy", "Pa"),
    ("Maximum Principal Stress (psi)", "s1", "psi"),
    ("Temperatura", "temperature", None),
])
def test_match_column(header, canon, unit):
    assert match_column(header) == (canon, unit)


def test_ansys_si_decimal_comma(samples):
    rs = fr.load(samples["ansys_txt"])
    # Pa → MPa y m → mm
    assert rs.data["von_mises"].max() == pytest.approx(300, rel=2e-3)
    assert rs.data["x"].min() == pytest.approx(-100)
    assert rs.metadata["original_units"]["stress"] == "Pa"


def test_explicit_units_override():
    df = pd.DataFrame({"id": [1, 2], "sxx": [1e6, 2e6], "syy": [0, 0], "x": [0, 1], "y": [0, 0]})
    rs = fr.from_dataframe(df, stress_unit="Pa", length_unit="m")
    assert rs.data["von_mises"].tolist() == pytest.approx([1, 2])
    assert rs.data["x"].tolist() == [0, 1000]


def test_abaqus_rpt(samples):
    rs = fr.load(samples["abaqus_rpt"])
    assert {"id", "x", "y", "von_mises", "s1", "s3", "u", "rfx"}.issubset(rs.data.columns)
    assert rs.has_coords
    assert rs.data["id"].dtype.kind == "i"


def test_calculix_frd(samples):
    rs = fr.load(samples["calculix_frd"])
    ref = pd.read_csv(samples["placa_csv"])  # distinta malla: solo comprobamos rangos
    assert {"ux", "sxx", "rfx", "x", "von_mises"}.issubset(rs.data.columns)
    assert rs.data["rfx"].sum() == pytest.approx(ref["rfx"].sum(), rel=1e-4)


def test_whitespace_table_with_preamble():
    text = "Resultados exportados\nModelo: prueba\n\nNode  SEQV\n1  10.5\n2  20.0\n3  -\n"
    f = io.StringIO(text.replace("-\n", "30\n"))
    f.name = "t.txt"
    rs = fr.load(f)
    assert rs.data["von_mises"].tolist() == [10.5, 20.0, 30.0]


def test_multistep_csv(samples):
    rs = fr.load(samples["multipaso"])
    assert rs.is_multistep and len(rs.steps) == 8
    assert len(rs.last_step()) == len(rs) // 8


def test_unknown_unit_raises():
    df = pd.DataFrame({"id": [1], "sxx": [1.0], "syy": [0.0]})
    with pytest.raises(ValueError):
        fr.from_dataframe(df, stress_unit="bar")
