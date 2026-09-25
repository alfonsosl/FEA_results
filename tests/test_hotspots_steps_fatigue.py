import pytest

import fea_results as fr
from fea_results.analysis.fatigue import evaluate_fatigue, fatigue_factor
from fea_results.analysis.hotspots import find_hotspots
from fea_results.analysis.steps import equilibrium_check, load_displacement, reaction_totals
from fea_results.samples import plate_with_hole


def test_hotspots_hole_and_singular_support():
    rs = fr.from_dataframe(plate_with_hole(h=3.0, singularity=2.5))
    spots = find_hotspots(rs)
    # Los dos bordes del agujero (θ = ±90°) son las zonas principales y no son sospechosas
    top2 = spots[:2]
    assert all(abs(abs(s.location[1]) - 10) < 0.5 for s in top2)
    assert not any(s.suspicious for s in top2)
    # La esquina del apoyo se detecta como singularidad
    corner = [s for s in spots if s.location[0] == pytest.approx(-100) and s.location[1] == pytest.approx(-100)]
    assert corner and corner[0].near_constraint and corner[0].suspicious


def test_equilibrium():
    rs = fr.from_dataframe(plate_with_hole(h=5.0))
    F = 100 * 5 * 200
    ok = equilibrium_check(rs, (F, 0, 0))
    assert (ok["cumple"] == "sí").all()
    bad = equilibrium_check(rs, (0.9 * F, 0, 0))
    assert bad.loc[0, "cumple"] == "NO"
    assert reaction_totals(rs)["rfx"].iloc[0] == pytest.approx(-F)


def test_load_displacement_softening(samples):
    rs = fr.load(samples["multipaso"])
    ld = load_displacement(rs)
    assert ld.status in ("softening", "limit")
    assert ld.stiffness_ratio < 0.9


def test_goodman_formula():
    n = fatigue_factor([100], [100], se=200, sut=400, sy=300, criterion="goodman")
    assert n[0] == pytest.approx(1 / (100 / 200 + 100 / 400))
    # compresión media → n = Se/σa
    assert fatigue_factor([100], [-50], 200, 400, 300)[0] == pytest.approx(2.0)


def test_fatigue_two_cases(samples):
    m = fr.get_material("S355")
    res = evaluate_fatigue(fr.load(samples["fatiga_max"]), fr.load(samples["fatiga_min"]), m)
    assert res.se_estimated
    # En el pico: σmax = 300, σmin = 60 → σa = 120, σm = 180
    assert res.sa_at_min == pytest.approx(120, rel=5e-3)
    assert res.sm_at_min == pytest.approx(180, rel=5e-3)
    assert res.min_sf == pytest.approx(1 / (120 / 235 + 180 / 470), rel=5e-3)
