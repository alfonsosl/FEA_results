import numpy as np
import pandas as pd
import pytest

import fea_results as fr
from fea_results.analysis.safety import evaluate_safety, safety_factor_array


def _rs(**cols):
    n = len(next(iter(cols.values())))
    return fr.from_dataframe(pd.DataFrame({"id": np.arange(1, n + 1), **cols}), stress_unit="MPa")


def test_von_mises_sf():
    rs = _rs(sxx=[100.0, 200.0], syy=[0.0, 0.0])
    m = fr.Material(yield_strength=300, ultimate_strength=400)
    assert safety_factor_array(rs, m).tolist() == pytest.approx([3.0, 1.5])
    s = evaluate_safety(rs, m, required_sf=1.5)
    assert s.min_sf_yield == pytest.approx(1.5) and s.id_min == 2
    assert s.status == "warning"  # 1.5 ≤ n < 1.2·1.5


def test_coulomb_mohr_quadrants():
    m = fr.Material(ultimate_strength=200, compressive_strength=600, ductile=False)
    # tracción pura, compresión pura y mixto
    rs = _rs(s1=[100.0, 0.0, 50.0], s2=[0.0, 0.0, 0.0], s3=[0.0, -300.0, -150.0])
    n = safety_factor_array(rs, m, "coulomb_mohr")
    assert n[0] == pytest.approx(2.0)
    assert n[1] == pytest.approx(2.0)
    assert n[2] == pytest.approx(1 / (50 / 200 + 150 / 600))


def test_status_critical():
    rs = _rs(sxx=[400.0], syy=[0.0])
    s = evaluate_safety(rs, fr.get_material("S355"), 1.5)
    assert s.status == "critical" and s.pct_yielded == 100


def test_material_library():
    assert "S355" in fr.list_materials()
    assert fr.get_material("s355").yield_strength == 355
    with pytest.raises(KeyError):
        fr.get_material("unobtainium")
    with pytest.raises(ValueError):
        fr.Material(yield_strength=-1)
