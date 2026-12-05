"""Pruebas unitarias para fea_results.model y fea_results.conclusions."""

from __future__ import annotations

from types import SimpleNamespace

import numpy as np
import pandas as pd
import pytest

from fea_results.analysis.convergence import mesh_convergence
from fea_results.analysis.fatigue import evaluate_fatigue
from fea_results.analysis.linearization import linearize
from fea_results.analysis.safety import evaluate_plastic_strain_safety, evaluate_safety
from fea_results.conclusions import (
    executive_summary,
    generate_findings,
    overall_verdict,
    rule_triaxiality,
    unverified_scope,
)
from fea_results.materials import Material
from fea_results.model import (
    ResultSet,
    convert_temperature,
    normalize_unit_system,
    normalize_units,
)


def _make_report(
    rs: ResultSet,
    *,
    material: Material | None = None,
    safety=None,
    hotspots: list | None = None,
    equilibrium: pd.DataFrame | None = None,
    reactions: pd.DataFrame | None = None,
    load_disp=None,
    analysis_type: str = "linear",
    field: str = "von_mises",
    max_displacement: float | None = None,
    extra: dict | None = None,
) -> SimpleNamespace:
    stats_rows = {}
    if field in rs.data.columns:
        vals = rs.data[field].to_numpy(dtype=float, na_value=np.nan)
        finite = vals[np.isfinite(vals)]
        vmax = float(np.max(finite)) if finite.size else np.nan
        p99 = float(np.percentile(finite, 99)) if finite.size else np.nan
        stats_rows[field] = {"máx": vmax, "máx / P99": (vmax / p99 if p99 else np.nan)}
    stats = pd.DataFrame.from_dict(stats_rows, orient="index")
    cfg = SimpleNamespace(
        analysis_type=analysis_type,
        field=field,
        oversize_sf=4.0,
        max_displacement=max_displacement,
    )
    pct_above = None
    if material and material.yield_strength and "von_mises" in rs.data.columns:
        vm = rs.data["von_mises"].to_numpy(float)
        pct_above = float(100.0 * np.nanmean(vm > material.yield_strength))

    rep = SimpleNamespace(
        rs=rs,
        governing=rs,
        material=material,
        safety=safety,
        hotspots=hotspots or [],
        stats=stats,
        config=cfg,
        pct_above_yield=pct_above,
        equilibrium=equilibrium,
        reactions=reactions,
        load_disp=load_disp,
        extra=extra or {},
        findings=[],
    )
    rep.findings = generate_findings(rep)
    return rep


# --------------------------------------------------------------------------
# Pruebas de model.py (unidades, metadatos e integridad)
# --------------------------------------------------------------------------
def test_model_units_moments_strain_temperature_and_pressure_sign():
    df = pd.DataFrame({
        "id": [1],
        "x": [1.0], "y": [0.0], "z": [0.0],
        "von_mises": [200e6],
        "pressure": [50e6],          # presión mecánica p = +50 MPa (compresión)
        "rfx": [2.0],                # 2 kN
        "rmz": [1.5],                # 1.5 kN·m
        "peeq": [2.5],               # 2.5 %
        "temperature": [300.15],     # 300.15 K = 27 °C
    })
    out = normalize_units(
        df,
        stress_unit="Pa",
        length_unit="m",
        force_unit="kN",
        moment_unit="kN·m",
        strain_unit="%",
        temperature_unit="K",
        pressure_is_compressive=True,
    )
    assert out["x"].iloc[0] == pytest.approx(1000.0)
    assert out["von_mises"].iloc[0] == pytest.approx(200.0)
    assert out["pressure"].iloc[0] == pytest.approx(-50.0)
    assert out["rfx"].iloc[0] == pytest.approx(2000.0)
    assert out["rmz"].iloc[0] == pytest.approx(1.5e6)
    assert out["peeq"].iloc[0] == pytest.approx(0.025)
    assert out["temperature"].iloc[0] == pytest.approx(27.0)

    assert float(convert_temperature(np.array([212.0]), "°F")[0]) == pytest.approx(100.0)

    df_si = normalize_unit_system(pd.DataFrame({"x": [0.5], "von_mises": [100e6], "rmx": [10.0]}), "SI_m_Pa")
    assert df_si["x"].iloc[0] == pytest.approx(500.0)
    assert df_si["von_mises"].iloc[0] == pytest.approx(100.0)
    assert df_si["rmx"].iloc[0] == pytest.approx(10_000.0)


def test_model_metadata_layers_and_quality_summary():
    df = pd.DataFrame({
        "id": [1, 1, 2],
        "layer": ["top", "bottom", "top"],
        "x": [0.0, 0.0, 10.0],
        "y": [0.0, 0.0, 0.0],
        "von_mises": [100.0, np.nan, 2e6],  # NaN + anomalía Pa/MPa
        "u": [0.1, 0.1, 50.0],              # u > L = 10 mm
    })
    rs = ResultSet(df, coord_system="elemental", averaged=False, units_verified=False, thickness=2.0)
    assert "layer" not in rs.fields
    assert rs.layers == ["top", "bottom"]
    assert len(rs.at_layer("top")) == 2

    q = rs.data_quality_summary()
    assert q["nan_counts"] == {"von_mises": 1}
    assert q["duplicate_ids"] == 0  # (id, layer) son únicos
    assert len(q["unit_anomalies"]) == 2


# --------------------------------------------------------------------------
# Pruebas de conclusions.py (compuertas de calidad, bugs y reglas nuevas)
# --------------------------------------------------------------------------
def test_quality_gates_never_claim_fully_verified_when_incomplete():
    """Sin equilibrio ni convergencia, executive_summary NO debe afirmar verificación completa."""
    mat = Material(name="S275", yield_strength=275.0, ultimate_strength=430.0, ductile=True)
    rs = ResultSet(
        pd.DataFrame({"id": [1, 2], "x": [0.0, 100.0], "y": [0.0, 0.0], "von_mises": [100.0, 80.0]}),
        averaged=False,
        units_verified=True,
    )
    sf = evaluate_safety(rs, mat, required_sf=1.5)
    rep_incomplete = _make_report(rs, material=mat, safety=sf)

    code, _ = overall_verdict(rep_incomplete)
    summary = executive_summary(rep_incomplete)
    assert code == "conditional"
    assert "verificación incompleta" in summary
    assert "equilibrio de fuerzas" in unverified_scope(rep_incomplete)
    assert "convergencia de malla (ASME V&V 20)" in unverified_scope(rep_incomplete)

    # Ahora completamos equilibrio (error 0.02 %) y convergencia válida -> verified
    eq_ok = pd.DataFrame({"dirección": ["Fx", "Fy"], "error [%]": [0.01, 0.02], "cumple": ["sí", "sí"]})
    conv_ok = mesh_convergence([1.0, 2.0, 4.0], [100.0, 101.0, 105.0], tolerance=0.05)
    rep_full = _make_report(rs, material=mat, safety=sf, equilibrium=eq_ok, extra={"convergence": conv_ok})

    code_full, _ = overall_verdict(rep_full)
    assert code_full == "verified"
    assert "compuertas de calidad" in executive_summary(rep_full)


def test_rule_triaxiality_fixes_index_bug_without_id_and_finds_subsurface_peak():
    """Sin columna 'id', debe indexar h.id_peak (no iloc[[0]]) y detectar triaxialidad subsuperficial."""
    rs = ResultSet(pd.DataFrame({
        "von_mises": [50.0, 200.0, 180.0],
        "triaxiality": [0.10, 0.33, 1.25],  # pico VM en fila 1, pico triaxialidad subsuperficial en fila 2
    }))
    hotspot = SimpleNamespace(rank=1, id_peak=1, peak=200.0, location=(1.0, 0.0, 0.0), drop=0.1, mesh_size=1.0, n_nodes=5, flags=[], suspicious=False)
    rep = _make_report(rs, hotspots=[hotspot])

    tri_findings = rule_triaxiality(rep)
    assert len(tri_findings) == 1
    assert "1.25" in tri_findings[0].detail
    assert "0.33" in tri_findings[0].detail


def test_rule_data_integrity_and_unverified_units_and_coord_system():
    rs = ResultSet(
        pd.DataFrame({
            "id": [1, 2], "x": [0.0, 10.0], "y": [0.0, 0.0],
            "von_mises": [np.nan, 100.0],
        }),
        coord_system="elemental",
        averaged=False,
        units_verified=False,
    )
    rep = _make_report(rs)
    titles = [f.title for f in rep.findings]

    assert any("NaN" in t for t in titles)
    assert any("Unidades de entrada asumidas" in t for t in titles)
    assert any("elemental" in t for t in titles)
    # Con averaged=False NO debe emitir el aviso de tensiones nodales promediadas
    assert not any("promediadas" in t for t in titles)


def test_rule_thin_shell_displacement_and_linear_equilibrium_nafems_band():
    rs = ResultSet(
        pd.DataFrame({"id": [1, 2], "x": [0.0, 1000.0], "y": [0.0, 0.0], "u": [1.5, 0.0], "von_mises": [50.0, 50.0]}),
        thickness=2.0,  # u/L = 0.15 % (< 1 %), pero u/t = 0.75 (> 0.5) -> aviso membrana
    )
    eq_warn = pd.DataFrame({"dirección": ["Fx"], "error [%]": [0.45], "cumple": ["sí"]})
    rep = _make_report(rs, equilibrium=eq_warn, analysis_type="linear")

    assert any("50 % del espesor" in f.title and f.severity == "warning" for f in rep.findings)
    assert any("0,1 %" in f.title and f.severity == "warning" for f in rep.findings)


def test_rules_convergence_fatigue_linearization_and_plastic_strain():
    """Conflictos entre módulos (estática ok, pero convergencia divergente / fatiga / PEEQ / SCL fallan)."""
    mat = Material(name="S355", yield_strength=355.0, ultimate_strength=510.0, endurance_limit=200.0, ductile=True)
    rs = ResultSet(pd.DataFrame({
        "id": [1, 2], "x": [0.0, 10.0], "y": [0.0, 0.0],
        "sxx": [180.0, 50.0], "syy": [0.0, 0.0], "von_mises": [180.0, 50.0],
        "peeq": [0.08, 0.0], "triaxiality": [1.2, 0.33],
    }))
    sf_ok = evaluate_safety(rs, mat, required_sf=1.5)  # 355/180 = 1.97 -> ok
    conv_div = mesh_convergence([1.0, 1.5, 4.0], [200.0, 166.6667, 125.0])  # divergente
    fat_fail = evaluate_fatigue(rs, None, mat, load_ratio=-1.0)             # 200/180 = 1.11 < 1.5
    ps_fail = evaluate_plastic_strain_safety(rs, mat, code="asme_viii_2", material_class="ferritic")
    s_grid = np.linspace(0.0, 10.0, 21)
    lin_fail = linearize(
        pd.DataFrame({"s": s_grid, "sxx": np.zeros_like(s_grid), "syy": np.full_like(s_grid, 200.0)}),
        code="asme_viii_2",
        allowable=120.0,
    )

    rep = _make_report(
        rs,
        material=mat,
        safety=sf_ok,
        extra={
            "convergence": conv_div,
            "fatigue": fat_fail,
            "plastic_strain": ps_fail,
            "linearization": lin_fail,
        },
    )
    cats_crit = {f.category for f in rep.findings if f.severity == "critical"}
    assert {"Convergencia", "Fatiga", "Daño plástico", "Linealización ASME"}.issubset(cats_crit)
    code, _ = overall_verdict(rep)
    assert code == "rejected"