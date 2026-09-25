import numpy as np
import pandas as pd
import pytest

from fea_results.analysis.linearization import linearize
from fea_results.samples import thick_cylinder_path


def test_linear_distribution_has_no_peak():
    s = np.linspace(0, 10, 21)
    df = pd.DataFrame({"s": s, "sxx": 50 + 4 * s, "syy": 0.0})
    r = linearize(df)
    assert r.membrane["sxx"] == pytest.approx(70)
    assert r.bending["sxx"] == pytest.approx(-20)  # −b·t/2
    assert r.peak_max == pytest.approx(0, abs=1e-9)
    assert r.pm_pb_start == pytest.approx(50) and r.pm_pb_end == pytest.approx(90)


def test_thick_cylinder_membrane_matches_lame():
    p, ri, ro = 20.0, 100.0, 150.0
    r = linearize(thick_cylinder_path(p, ri, ro, n=401))
    # Membrana circunferencial analítica: ∫σθ dr / t = p·ri / t (equilibrio de medio cilindro)
    assert r.membrane["syy"] == pytest.approx(p * ri / (ro - ri), rel=1e-4)


def test_checks_table():
    r = linearize(thick_cylinder_path(), allowable=100)
    assert list(r.checks["cumple"]) == ["sí", "sí", "sí"]
    r2 = linearize(thick_cylinder_path(), allowable=20)
    assert "NO" in list(r2.checks["cumple"])
