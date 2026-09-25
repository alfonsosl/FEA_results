import numpy as np
import pytest

import fea_results as fr
from fea_results.analysis.convergence import convergence_from_results, mesh_convergence


@pytest.mark.parametrize("r1,r2", [(2.0, 2.0), (1.5, 1.8)])
def test_recovers_exact_order_and_limit(r1, r2):
    # φ(h) = φ_ext + C·h^p con p = 2 exacto → Richardson debe recuperarlo
    h1 = 1.0
    h = np.array([h1, h1 * r1, h1 * r1 * r2])
    phi = 300 - 5 * h**2
    res = mesh_convergence(h, phi)
    assert res.order == pytest.approx(2.0, rel=1e-6)
    assert res.extrapolated == pytest.approx(300.0, rel=1e-8)
    assert res.status == "converged"


def test_diverging_detects_singularity():
    # el valor crece cada vez más al refinar
    res = mesh_convergence([4, 2, 1], [200, 260, 340])
    assert res.status == "diverging"


def test_oscillatory():
    res = mesh_convergence([4, 2, 1], [290, 302, 299])
    assert res.oscillatory


def test_two_meshes_insufficient():
    assert mesh_convergence([2, 1], [290, 298]).status == "insufficient"


def test_from_files(samples):
    rss = [fr.load(samples[k]) for k in ("conv_gruesa", "conv_media", "conv_fina")]
    res = convergence_from_results(rss, point=(0, 10, 0), dim=2)
    assert res.status == "converged"
    assert res.extrapolated == pytest.approx(300, rel=1e-3)  # Kt = 3 de Kirsch
