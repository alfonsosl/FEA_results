"""Motor de conclusiones basado en reglas.

Cada regla inspecciona el :class:`~fea_results.analysis.pipeline.AnalysisReport`
y, si procede, emite un :class:`Finding` con:

* ``severity``: ``critical`` (no cumple / resultado no válido), ``warning``
  (revisar), ``info`` (observación útil) u ``ok`` (comprobación superada).
* ``title``, ``detail``: qué se ha observado, con cifras.
* ``recommendation``: qué hacer a continuación.

Las reglas son deliberadamente conservadoras y **transparentes**: su lógica y
umbrales están documentados en ``docs/motor_conclusiones.md``. Son una ayuda
a la revisión, no una certificación del diseño.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import TYPE_CHECKING, Callable

import numpy as np

if TYPE_CHECKING:  # pragma: no cover
    from fea_results.analysis.pipeline import AnalysisReport

SEVERITY_ORDER = {"critical": 0, "warning": 1, "info": 2, "ok": 3}
SEVERITY_LABEL = {"critical": "CRÍTICO", "warning": "REVISAR", "info": "INFO", "ok": "OK"}


@dataclass
class Finding:
    severity: str
    category: str
    title: str
    detail: str
    recommendation: str = ""

    @property
    def label(self) -> str:
        return SEVERITY_LABEL[self.severity]


Rule = Callable[["AnalysisReport"], list[Finding]]
RULES: list[Rule] = []


def rule(fn: Rule) -> Rule:
    RULES.append(fn)
    return fn


def _fmt(v: float, nd: int = 3) -> str:
    return f"{v:.{nd}g}" if v is not None and np.isfinite(v) else "—"


# --------------------------------------------------------------------------
# Resistencia
# --------------------------------------------------------------------------
@rule
def rule_safety_factor(rep: "AnalysisReport") -> list[Finding]:
    s = rep.safety
    if s is None:
        if rep.material is None:
            return [Finding("info", "Resistencia", "Sin material definido",
                            "No se han calculado coeficientes de seguridad.",
                            "Indique el material (o Sy/Sut) para evaluar la resistencia.")]
        return []
    n = s.min_sf_yield if s.min_sf_yield is not None else s.min_sf_ultimate
    base = "plastificación (Sy)" if s.min_sf_yield is not None else "rotura (Sut)"
    loc = f" en el nodo/elemento {s.id_min}" + (f" ({', '.join(_fmt(c) for c in s.location_min)}) mm" if s.location_min else "")
    detail = (f"CS mínimo frente a {base} = {_fmt(n)} con criterio {s.criterion_label}{loc}. "
              f"Requerido: {s.required:g}. Margen de seguridad MS = {100 * s.margin:+.1f} %. "
              f"{s.pct_below_required:.2f} % de los puntos por debajo del CS requerido.")
    if s.status == "critical":
        return [Finding("critical", "Resistencia", "No cumple el coeficiente de seguridad requerido", detail,
                        "Antes de rediseñar, confirme que el pico no es una singularidad (ver zonas críticas "
                        "y convergencia). Si es real: aumente sección/espesor, añada radios de acuerdo, "
                        "cambie de material o redistribuya la carga.")]
    if s.status == "warning":
        return [Finding("warning", "Resistencia", "Cumple con poco margen", detail,
                        "Margen inferior al 20 % sobre el requerido: verifique la convergencia de malla y la "
                        "incertidumbre de cargas y propiedades antes de dar el diseño por válido.")]
    return [Finding("ok", "Resistencia", "Cumple el coeficiente de seguridad requerido", detail)]


@rule
def rule_yield_linear(rep: "AnalysisReport") -> list[Finding]:
    m, s = rep.material, rep.safety
    if m is None or s is None or m.yield_strength is None or s.max_equivalent is None:
        return []
    if s.max_equivalent <= m.yield_strength:
        return []
    pct = rep.pct_above_yield or 0.0
    if rep.config.analysis_type == "linear":
        suspicious = any(h.suspicious for h in rep.hotspots[:1])
        sev = "warning" if pct < 1.0 else "critical"
        rec = ("Un análisis elástico lineal no es válido por encima de Sy: las tensiones reales serán menores y "
               "las deformaciones mayores. ")
        if pct < 1.0:
            rec += ("La zona plastificada es muy localizada: puede tratarse de plastificación local admisible "
                    "(evalúe con análisis elastoplástico, p. ej. deformación plástica equivalente < límite "
                    "del material) o de una singularidad numérica.")
            if suspicious:
                rec += " Los indicadores de la zona crítica apuntan a singularidad."
        else:
            rec += "La plastificación es extensa: realice un análisis no lineal de material o rediseñe."
        return [Finding(sev, "Validez del modelo", "Tensión equivalente por encima del límite elástico",
                        f"σ_eq máx = {_fmt(s.max_equivalent)} MPa > Sy = {m.yield_strength:g} MPa en el "
                        f"{pct:.2f} % de los puntos.", rec)]
    return [Finding("info", "Resistencia", "Plastificación en análisis no lineal",
                    f"σ_eq máx = {_fmt(s.max_equivalent)} MPa > Sy en el {pct:.2f} % de los puntos.",
                    "Revise la deformación plástica equivalente (PEEQ) frente a la ductilidad del material.")]


@rule
def rule_oversized(rep: "AnalysisReport") -> list[Finding]:
    s = rep.safety
    if s is None:
        return []
    n = s.min_sf_yield if s.min_sf_yield is not None else s.min_sf_ultimate
    if n is not None and n > max(rep.config.oversize_sf, s.required):
        return [Finding("info", "Optimización", "Pieza posiblemente sobredimensionada",
                        f"El CS mínimo ({_fmt(n)}) supera ampliamente el requerido ({s.required:g}).",
                        "Si la rigidez y la fatiga lo permiten, hay margen para reducir material "
                        "(espesores, aligeramientos, optimización topológica).")]
    return []


# --------------------------------------------------------------------------
# Calidad numérica
# --------------------------------------------------------------------------
@rule
def rule_hotspots(rep: "AnalysisReport") -> list[Finding]:
    out = []
    for h in rep.hotspots[:3]:
        if not h.flags:
            continue
        sev = "warning" if h.rank == 1 or h.suspicious else "info"
        out.append(Finding(
            sev, "Calidad numérica", f"Zona crítica {h.rank}: indicios a revisar",
            f"Pico {_fmt(h.peak)} en id {h.id_peak} ({', '.join(_fmt(c) for c in h.location)}) mm; "
            f"caída a vecinos {100 * h.drop:.0f} %, tamaño de malla local ≈ {_fmt(h.mesh_size)} mm. "
            + " ".join(h.flags),
            "Haga un estudio de convergencia (3 mallas) evaluando el mismo punto. Si el valor no converge, "
            "se trata de una singularidad: evalúe a una distancia del punto, modele el radio real o use el "
            "método de tensión hot-spot / linealización.",
        ))
    if not out and rep.hotspots:
        h = rep.hotspots[0]
        out.append(Finding("ok", "Calidad numérica", "Zona crítica principal sin indicios de singularidad",
                           f"Pico {_fmt(h.peak)} con {h.n_nodes} nodos por encima del umbral y caída a vecinos "
                           f"del {100 * h.drop:.0f} %.",
                           "Aun así, confirme con un estudio de convergencia si el resultado es determinante."))
    return out


@rule
def rule_peak_concentration(rep: "AnalysisReport") -> list[Finding]:
    f = rep.config.field
    if f not in rep.stats.index:
        return []
    r = rep.stats.loc[f, "máx / P99"]
    if np.isfinite(r) and r > 1.5:
        return [Finding("info", "Distribución", "Máximo muy localizado",
                        f"El máximo de {f} es {r:.2f} veces el percentil 99: la solicitación se concentra en "
                        "muy pocos puntos.",
                        "Los valores pico dominan el diseño; céntrese en esa zona (malla, geometría real, "
                        "radios) y no en el nivel general de tensiones.")]
    return []


# --------------------------------------------------------------------------
# Rigidez y cinemática
# --------------------------------------------------------------------------
@rule
def rule_displacement(rep: "AnalysisReport") -> list[Finding]:
    d = rep.governing.data
    if "u" not in d:
        return []
    umax = float(d["u"].max())
    out = []
    L = rep.governing.characteristic_length()
    if L and umax / L > 0.01 and rep.config.analysis_type == "linear":
        out.append(Finding("warning", "Validez del modelo", "Desplazamientos grandes para un análisis lineal",
                           f"u_máx = {_fmt(umax)} mm = {100 * umax / L:.1f} % de la dimensión característica "
                           f"del modelo ({_fmt(L)} mm).",
                           "Con desplazamientos > ~1 % de la dimensión, active no linealidad geométrica "
                           "(NLGEOM / large deflection) y compare resultados."))
    if rep.config.max_displacement is not None:
        lim = rep.config.max_displacement
        ok = umax <= lim
        out.append(Finding("ok" if ok else "critical", "Rigidez",
                           "Desplazamiento dentro del límite" if ok else "Desplazamiento excesivo",
                           f"u_máx = {_fmt(umax)} mm frente a un admisible de {lim:g} mm "
                           f"(utilización {100 * umax / lim:.0f} %).",
                           "" if ok else "Aumente la rigidez (inercia de sección, nervios, material de mayor E) "
                                         "o revise las condiciones de contorno."))
    return out


@rule
def rule_equilibrium(rep: "AnalysisReport") -> list[Finding]:
    eq = rep.equilibrium
    if eq is None:
        if rep.reactions is not None:
            r = rep.reactions.iloc[-1]
            return [Finding("info", "Verificación", "Reacciones totales",
                            "ΣR = (" + ", ".join(_fmt(r.get(c, 0.0), 4) for c in ("rfx", "rfy", "rfz")) + ") N.",
                            "Compárelas con la resultante de cargas aplicadas (indique --load Fx Fy Fz).")]
        return []
    bad = eq[eq["cumple"] == "NO"]
    if bad.empty:
        src = rep.extra.get("applied_load_source")
        return [Finding("ok", "Verificación", "Equilibrio de fuerzas correcto",
                        "La suma de reacciones equilibra las cargas aplicadas (error ≤ 1 %)"
                        + (f"; carga aplicada leída del {src}." if src else "."))]
    return [Finding("critical", "Verificación", "Desequilibrio entre cargas y reacciones",
                    "Direcciones con error > 1 %: " + ", ".join(bad["dirección"]) + ".",
                    "Revise unidades, cargas no aplicadas, contactos sin converger, o si parte de la carga "
                    "se transmite por muelles/elementos no incluidos en la exportación de reacciones.")]


# --------------------------------------------------------------------------
# Modo de fallo / tipo de solicitación
# --------------------------------------------------------------------------
@rule
def rule_compression(rep: "AnalysisReport") -> list[Finding]:
    d = rep.governing.data
    if not {"s1", "s3"}.issubset(d.columns):
        return []
    s1max = float(d["s1"].max())
    s3min = float(d["s3"].min())
    if s3min < 0 and abs(s3min) > 1.5 * max(s1max, 0.0):
        return [Finding("info", "Modo de fallo", "Solicitación dominada por compresión",
                        f"|σ3 mín| = {_fmt(abs(s3min))} MPa frente a σ1 máx = {_fmt(s1max)} MPa.",
                        "Un análisis estático lineal no detecta el pandeo. Si hay elementos esbeltos o "
                        "chapas delgadas comprimidas, realice un análisis de pandeo (autovalores) y, si el "
                        "factor es bajo, uno no lineal con imperfecciones.")]
    return []


@rule
def rule_triaxiality(rep: "AnalysisReport") -> list[Finding]:
    d = rep.governing.data
    if "triaxiality" not in d or not rep.hotspots:
        return []
    ids = d["id"] if "id" in d else None
    h = rep.hotspots[0]
    row = d[ids == h.id_peak] if ids is not None else d.iloc[[0]]
    if row.empty:
        return []
    eta = float(row["triaxiality"].iloc[0])
    if eta > 0.66:
        return [Finding("info", "Modo de fallo", "Alta triaxialidad en la zona crítica",
                        f"η = σh/σvm = {eta:.2f} en el pico (tracción uniaxial = 0,33).",
                        "La triaxialidad elevada reduce la ductilidad aparente del material (entallas, "
                        "uniones soldadas gruesas): considere criterios de fractura o tenacidad.")]
    return []


# --------------------------------------------------------------------------
# No linealidad
# --------------------------------------------------------------------------
@rule
def rule_load_displacement(rep: "AnalysisReport") -> list[Finding]:
    ld = rep.load_disp
    if ld is None:
        return []
    sev = {"limit": "critical", "softening": "warning", "hardening": "info", "linear": "ok"}[ld.status]
    return [Finding(sev, "No linealidad", "Curva carga-desplazamiento",
                    f"Rigidez tangente final / inicial = {ld.stiffness_ratio:.2f}. {ld.message}")]


@rule
def rule_data_warnings(rep: "AnalysisReport") -> list[Finding]:
    out = []
    for w in rep.rs.metadata.get("warnings", []):
        out.append(Finding("info", "Datos de entrada", "Aviso de lectura", w,
                           "Confirme las unidades del fichero exportado."))
    if rep.rs.entity == "node" and "von_mises" in rep.rs.data:
        out.append(Finding("info", "Datos de entrada", "Tensiones nodales promediadas",
                           "Las tensiones nodales suelen estar promediadas entre elementos; en zonas de gradiente "
                           "alto o en interfases de materiales el promediado puede subestimar el pico.",
                           "Compare con resultados no promediados (por elemento) en la zona crítica: una "
                           "diferencia grande indica malla insuficiente."))
    return out


def generate_findings(rep: "AnalysisReport") -> list[Finding]:
    findings: list[Finding] = []
    for r in RULES:
        findings.extend(r(rep))
    findings.sort(key=lambda f: SEVERITY_ORDER[f.severity])
    return findings


def executive_summary(rep: "AnalysisReport") -> str:
    """Resumen de 2–3 frases para la cabecera del informe."""
    n_c = sum(f.severity == "critical" for f in rep.findings)
    n_w = sum(f.severity == "warning" for f in rep.findings)
    parts = []
    if rep.safety is not None:
        s = rep.safety
        n = s.min_sf_yield if s.min_sf_yield is not None else s.min_sf_ultimate
        parts.append(f"Coeficiente de seguridad mínimo {n:.2f} (requerido {s.required:g}).")
    f = rep.config.field
    if f in rep.stats.index:
        parts.append(f"Máximo de {f}: {rep.stats.loc[f, 'máx']:.4g}.")
    if n_c:
        parts.append(f"{n_c} punto(s) crítico(s) y {n_w} a revisar.")
    elif n_w:
        parts.append(f"Sin incumplimientos; {n_w} punto(s) a revisar.")
    else:
        parts.append("Todas las comprobaciones automáticas se superan.")
    return " ".join(parts)
