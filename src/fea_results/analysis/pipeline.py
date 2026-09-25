"""Orquestador: ejecuta el análisis estándar sobre un :class:`ResultSet`.

``analyze`` encadena estadística, coeficientes de seguridad, zonas críticas,
comprobaciones de desplazamiento/equilibrio y el motor de conclusiones, y
devuelve un :class:`AnalysisReport` que consumen la CLI, la app y el informe.
"""

from __future__ import annotations

from dataclasses import dataclass, field

import pandas as pd

from fea_results.analysis.hotspots import HotSpot, find_hotspots, hotspots_table, top_n
from fea_results.analysis.safety import SafetySummary, evaluate_safety
from fea_results.analysis.statistics import describe_fields, fraction_above, step_summary
from fea_results.analysis.steps import LoadDisplacement, equilibrium_check, load_displacement, reaction_totals
from fea_results.conclusions import Finding, generate_findings
from fea_results.materials import Material
from fea_results.model import ResultSet


@dataclass
class AnalysisConfig:
    """Parámetros del análisis (todos opcionales salvo el material para el CS)."""

    field: str = "von_mises"
    required_sf: float = 1.5
    criterion: str | None = None
    top_n: int = 10
    hotspot_percentile: float = 99.0
    max_displacement: float | None = None       # desplazamiento admisible [mm]
    applied_load: tuple[float, float, float] | None = None  # (Fx, Fy, Fz) [N]
    analysis_type: str = "linear"               # "linear" | "nonlinear"
    oversize_sf: float = 4.0                    # CS a partir del cual se sugiere optimizar


@dataclass
class AnalysisReport:
    rs: ResultSet
    governing: ResultSet
    config: AnalysisConfig
    material: Material | None
    stats: pd.DataFrame
    top: pd.DataFrame
    safety: SafetySummary | None = None
    hotspots: list[HotSpot] = field(default_factory=list)
    hotspot_table: pd.DataFrame | None = None
    steps_table: pd.DataFrame | None = None
    reactions: pd.DataFrame | None = None
    equilibrium: pd.DataFrame | None = None
    load_disp: LoadDisplacement | None = None
    pct_above_yield: float | None = None
    findings: list[Finding] = field(default_factory=list)
    extra: dict = field(default_factory=dict)

    @property
    def overall_status(self) -> str:
        sev = [f.severity for f in self.findings]
        if "critical" in sev:
            return "critical"
        if "warning" in sev:
            return "warning"
        return "ok"


def governing_step(rs: ResultSet, field: str) -> ResultSet:
    """Paso en el que ``field`` alcanza su máximo (el propio conjunto si hay uno)."""
    if not rs.is_multistep:
        return rs
    step = rs.data.loc[rs.data[field].idxmax(), "step"]
    return rs.at_step(step)


def analyze(rs: ResultSet, material: Material | None = None, config: AnalysisConfig | None = None) -> AnalysisReport:
    cfg = config or AnalysisConfig()
    fld = cfg.field if cfg.field in rs.data else ("von_mises" if "von_mises" in rs.data else rs.fields[0])
    cfg.field = fld
    gov = governing_step(rs, fld)

    rep = AnalysisReport(
        rs=rs, governing=gov, config=cfg, material=material,
        stats=describe_fields(gov), top=top_n(gov, fld, cfg.top_n),
    )
    if rs.is_multistep:
        rep.steps_table = step_summary(rs)
        cfg.analysis_type = "nonlinear" if cfg.analysis_type == "linear" else cfg.analysis_type
        try:
            has_rf = any(rs.has(c) for c in ("rfx", "rfy", "rfz"))
            rep.load_disp = load_displacement(rs) if rs.has("u") and has_rf else None
        except (ValueError, KeyError):
            rep.load_disp = None

    if material is not None and ("von_mises" in gov.data or not material.ductile):
        try:
            rep.safety = evaluate_safety(gov, material, cfg.required_sf, cfg.criterion)
            if material.yield_strength and "von_mises" in gov.data:
                rep.pct_above_yield = fraction_above(gov, "von_mises", material.yield_strength)
        except ValueError as exc:
            rep.extra["safety_error"] = str(exc)

    if gov.has_coords:
        try:
            rep.hotspots = find_hotspots(gov, fld, percentile=cfg.hotspot_percentile)
            rep.hotspot_table = hotspots_table(rep.hotspots)
        except ValueError as exc:
            rep.extra["hotspot_error"] = str(exc)

    if any(c in rs.data for c in ("rfx", "rfy", "rfz")):
        rep.reactions = reaction_totals(rs)
        applied = cfg.applied_load
        if applied is None and rs.metadata.get("applied_load") is not None:
            # Resultante FORCE/MOMENT leída del modelo (.fem), en sus unidades de fuerza
            from fea_results.model import FORCE_UNITS, unit_factor

            f = unit_factor((rs.metadata.get("original_units") or {}).get("force"), FORCE_UNITS, "fuerza")
            applied = tuple(v * f for v in rs.metadata["applied_load"])
            rep.extra["applied_load_source"] = "modelo (.fem)"
        if applied is not None:
            rep.equilibrium = equilibrium_check(rs, applied)

    rep.findings = generate_findings(rep)
    return rep
