import numpy as np
import pytest

from fea_results.analysis.derived import principal_stresses, von_mises_from_components, von_mises_from_principals


def test_von_mises_uniaxial():
    assert von_mises_from_components(100, 0) == pytest.approx(100)


def test_von_mises_pure_shear():
    assert von_mises_from_components(0, 0, 0, 50) == pytest.approx(np.sqrt(3) * 50)


def test_von_mises_hydrostatic_is_zero():
    assert von_mises_from_components(80, 80, 80) == pytest.approx(0, abs=1e-12)


def test_principals_of_shear():
    p = principal_stresses(0, 0, 0, 50)[0]
    assert p == pytest.approx([50, 0, -50])


def test_principals_consistent_with_vm():
    rng = np.random.default_rng(1)
    c = rng.normal(0, 100, size=(50, 6))
    p = principal_stresses(*c.T)
    vm1 = von_mises_from_components(*c.T)
    vm2 = von_mises_from_principals(*p.T)
    assert np.allclose(vm1, vm2)
    assert np.all(p[:, 0] >= p[:, 1]) and np.all(p[:, 1] >= p[:, 2])
