"""Construcción de modelos OP2 sintéticos con pyNastran para los tests.

pyNastran 1.4 tiene un fallo al crear tablas de tensiones sintéticas
(faltan ``sort_code`` e ``is_nasa95`` en ``data_code``); se corrige aquí
solo para generar datos de prueba.
"""

import numpy as np


def _patch_pynastran():
    import pyNastran.op2.tables.oes_stressStrain.real.oes_objects as oo

    if getattr(oo, "_fea_patched", False):
        return
    orig = oo.oes_real_data_code

    def patched(*a, **k):
        d = orig(*a, **k)
        d.setdefault("sort_code", 1)
        d.setdefault("is_nasa95", False)
        return d

    oo.oes_real_data_code = patched
    import pyNastran.op2.tables.oes_stressStrain.real.oes_plates as opl
    import pyNastran.op2.tables.oes_stressStrain.real.oes_solids as osol

    for m in (osol, opl):
        if hasattr(m, "oes_real_data_code"):
            m.oes_real_data_code = patched
    oo._fea_patched = True


NODES = {1: (0.0, 0.0, 0.0), 2: (10.0, 0.0, 0.0), 3: (0.0, 10.0, 0.0), 4: (0.0, 0.0, 10.0), 5: (10.0, 10.0, 10.0),
         6: (20.0, 0.0, 0.0), 7: (20.0, 10.0, 0.0)}


def build_model(with_stress: bool = True):
    """Dos CTETRA (1, 2) y un CQUAD4 (10) con desplazamientos, reacciones y tensiones conocidas."""
    _patch_pynastran()
    from pyNastran.op2.op2_geom import OP2Geom
    from pyNastran.op2.tables.oes_stressStrain.real.oes_plates import RealPlateStressArray
    from pyNastran.op2.tables.oes_stressStrain.real.oes_solids import RealSolidStressArray
    from pyNastran.op2.tables.oqg_constraintForces.oqg_spc_forces import RealSPCForcesArray
    from pyNastran.op2.tables.oug.oug_displacements import RealDisplacementArray

    op2 = OP2Geom(debug=None)
    for n, p in NODES.items():
        op2.add_grid(n, list(p))
    op2.add_ctetra(1, 1, [1, 2, 3, 4])
    op2.add_ctetra(2, 1, [2, 3, 4, 5])
    op2.add_cquad4(10, 2, [2, 6, 7, 3])
    op2.add_psolid(1, 1)
    op2.add_pshell(2, 1, 1.0)
    op2.add_mat1(1, 210000.0, None, 0.3)

    ng = np.array([[n, 1] for n in NODES])
    d = np.zeros((1, len(NODES), 6))
    d[0, :, 0] = 0.001 * np.arange(len(NODES))  # ux
    d[0, :, 1] = 0.002                           # uy
    op2.displacements[1] = RealDisplacementArray.add_static_case("OUGV1", ng, d, 1, is_msc=True)
    f = np.zeros((1, len(NODES), 6))
    f[0, 0, 0] = -500.0  # reacción en el nodo 1
    op2.spc_forces[1] = RealSPCForcesArray.add_static_case("OQG1", ng, f, 1, is_msc=True)
    if not with_stress:
        return op2

    # CTETRA: centro (nid 0) + 4 esquinas. Estado uniaxial σxx = valor.
    en = np.array([[1, 0], [1, 1], [1, 2], [1, 3], [1, 4], [2, 0], [2, 2], [2, 3], [2, 4], [2, 5]])
    ec = np.array([[1, 0], [2, 0]])
    sxx = np.array([100, 90, 110, 100, 100, 200, 190, 210, 200, 200], float)
    sd = np.zeros((1, len(en), 10))
    sd[0, :, 0] = sxx
    sd[0, :, 6] = sxx      # omax
    sd[0, :, 9] = sxx      # von Mises
    op2.op2_results.stress.ctetra_stress[1] = RealSolidStressArray.add_static_case(
        "OES1X1", "CTETRA", en, ec, sd, 1, is_msc=True)

    # CQUAD4 solo en el centro, dos fibras (superior/inferior)
    pen = np.array([[10, 0], [10, 0]])
    fiber = np.array([-0.5, 0.5])
    pd_ = np.zeros((1, 2, 8))
    pd_[0, :, 0] = fiber
    pd_[0, 0, [1, 5, 7]] = [50.0, 50.0, 50.0]    # fibra inferior: σ = 50
    pd_[0, 1, [1, 5, 7]] = [-80.0, 0.0, 80.0]    # fibra superior: σxx = −80 (compresión)
    pd_[0, 1, 6] = -80.0
    op2.op2_results.stress.cquad4_stress[1] = RealPlateStressArray.add_static_case(
        "OES1X1", "CQUAD4", 1, pen, fiber, pd_, 1, is_msc=True)
    return op2
