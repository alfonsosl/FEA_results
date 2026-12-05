"""Motor de conclusiones basado en reglas con compuertas de calidad (NAFEMS QMS).

Cada regla inspecciona el :class:`~fea_results.analysis.pipeline.AnalysisReport`
y, si procede, emite un :class:`Finding` con:

* ``severity``: ``critical`` (no cumple / resultado no válido), ``warning``
  (revisar), ``info`` (observación útil) u ``ok`` (comprobación superada).
* ``title``, ``detail``: qué se ha observado, con cifras.
* ``recommendation``: qué hacer a continuación.

Además, :func:`unverified_scope` y :func:`overall_verdict` implementan
**compuertas de calidad** (*Quality Gates*): el resumen ejecutivo nunca declara
un diseño plenamente verificado si faltan comprobaciones críticas (material,
equilibrio de fuerzas o convergencia de malla).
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


def _fmt(v: float | None, nd: int = 3) -> str:
    return f"{v:.{nd}g}" if v is not None and np.isfinite(v) else "—"


def _get_extra(rep: "AnalysisReport", name: str):
    val = getattr(rep, name, None)
    if val is not None:
        return val
    extra = getattr(rep, "extra", None) or {}
    return extra.get(name)


def _safety_governing_value(s) -> tuple[float | None, str, float]:
    """Devuelve (cs_gobernante, etiqueta_base, cs_requerido) de forma segura."""
    mode = getattr(s, "governing_mode", None)
    if mode == "ultimate" and s.min_sf_ultimate is not None:
        req = getattr(s, "required_ultimate", None) or s.required
        return s.min_sf_ultimate, "rotura (Sut)", req
    if s.min_sf_yield is not None:
        return s.min_sf_yield, "plastificación (Sy)", s.required
    req = getattr(s, "required_ultimate", None) or s.required
    return s.min_sf_ultimate, "rotura (Sut)", req


# --------------------------------------------------------------------------
# Integridad de datos y unidades
# --------------------------------------------------------------------------
@rule
def rule_data_integrity(rep: "AnalysisReport") -> list[Finding]:
    out: list[Finding] = []
    gov = getattr(rep, "governing", None)
    if gov is not None and hasattr(gov, "data_quality_summary"):
        q = gov.data_quality_summary()
        nan_counts: dict[str, int] = q.get("nan_counts", {})
        inf_counts: dict[str, int] = q.get("inf_counts", {})
        active_field = getattr(rep.config, "field", None)

        if inf_counts:
            cols = ", ".join(f"{k} ({v})" for k, v in inf_counts.items())
            out.append(Finding(
                "critical", "Integridad de datos", "Valores infinitos detectados en los resultados",
                f"Se encontraron valores ±Inf en: {cols}.",
                "Revise el archivo exportado por el solver (posible divergencia o división por cero).",
            ))
        if nan_counts:
            cols = ", ".join(f"{k} ({v})" for k, v in nan_counts.items())
            all_nan_active = (
                active_field in nan_counts and nan_counts[active_field] >= len(gov)
            )
            out.append(Finding(
                "critical" if all_nan_active else "warning",
                "Integridad de datos",
                "Valores NaN/faltantes en los campos de resultados",
                f"Campos con NaN: {cols}.",
                "Verifique nodos sin resultados o filtros de exportación; los NaN quedan excluidos del mínimo.",
            ))
        dup = int(q.get("duplicate_ids", 0))
        if dup > 0:
            out.append(Finding(
                "warning", "Integridad de datos", "Identificadores duplicados en el mismo paso/capa",
                f"Se detectaron {dup} fila(s) con 'id' repetido.",
                "Compruebe si se mezclaron múltiples capas shell, subcasos o tensiones no promediadas por elemento.",
            ))
        for anomaly in q.get("unit_anomalies", []):
            out.append(Finding(
                "warning", "Unidades", "Posible inconsistencia dimensional",
                anomaly,
                "Confirme las unidades declaradas al importar el modelo (sistema interno N-mm-MPa).",
            ))

    rs = getattr(rep, "rs", None)
    if rs is not None:
        units_verified = getattr(rs, "units_verified", None)
        if units_verified is None:
            units_verified = rs.metadata.get("units_verified")
        if units_verified is False:
            out.append(Finding(
                "warning", "Unidades", "Unidades de entrada asumidas sin verificación",
                "El archivo de origen no declara unidades explícitas y se asumió N-mm-MPa por defecto.",
                "Confirme explícitamente las unidades de longitud, fuerza y tensión del solver.",
            ))
        coord_sys = getattr(rs, "coord_system", "global")
        if coord_sys not in ("global", None):
            out.append(Finding(
                "warning", "Datos de entrada", f"Tensor expresado en sistema '{coord_sys}'",
                f"Las componentes del tensor están en coordenadas '{coord_sys}', no globales.",
                "Los invariantes (von Mises, s1..s3) son válidos, pero no promedie ni linealice "
                "componentes entre elementos sin rotar antes a un marco común.",
            ))
    return out


# --------------------------------------------------------------------------
# Resistencia
# --------------------------------------------------------------------------
@rule
def rule_safety_factor(rep: "AnalysisReport") -> list[Finding]:
    s = rep.safety
    if s is None:
        if rep.material is None:
            return [Finding(
                "info", "Resistencia", "Sin material definido",
                "No se han calculado coeficientes de seguridad.",
                "Indique el material (o Sy/Sut) para evaluar la resistencia.",
            )]
        return []
    n, base, req = _safety_governing_value(s)
    loc = f" en el nodo/elemento {s.id_min}" + (
        f" ({', '.join(_fmt(c) for c in s.location_min)}) mm" if s.location_min else ""
    )
    basis_pct = "del volumen" if getattr(s, "volume_weighted", False) else "de los puntos"
    detail = (
        f"CS mínimo frente a {base} = {_fmt(n)} con criterio {s.criterion_label}{loc}. "
        f"Requerido: {req:g}. Margen de seguridad MS = {100 * s.margin:+.1f} %. "
        f"{s.pct_below_required:.2f} % {basis_pct} por debajo del CS requerido."
    )
    if s.status == "critical":
        return [Finding(
            "critical", "Resistencia", "No cumple el coeficiente de seguridad requerido", detail,
            "Antes de rediseñar, confirme que el pico no es una singularidad (ver zonas críticas "
            "y convergencia). Si es real: aumente sección/espesor, añada radios de acuerdo, "
            "cambie de material o redistribuya la carga.",
        )]
    if s.status == "warning":
        return [Finding(
            "warning", "Resistencia", "Cumple con poco margen", detail,
            "Margen inferior al 20 % sobre el requerido: verifique la convergencia de malla y la "
            "incertidumbre de cargas y propiedades antes de dar el diseño por válido.",
        )]
    return [Finding("ok", "Resistencia", "Cumple el coeficiente de seguridad requerido", detail)]


@rule
def rule_yield_linear(rep: "AnalysisReport") -> list[Finding]:
    m, s = rep.material, rep.safety
    if m is None or s is None or m.yield_strength is None or s.max_equivalent is None:
        return []
    if s.max_equivalent <= m.yield_strength:
        return []
    vol_weighted = getattr(s, "volume_weighted", False)
    pct = s.pct_yielded if (vol_weighted and s.pct_yielded is not None) else (rep.pct_above_yield or 0.0)
    basis = "del volumen" if vol_weighted else "de los puntos (sin ponderar por volumen)"
    if rep.config.analysis_type == "linear":
        suspicious = any(h.suspicious for h in rep.hotspots[:1])
        sev = "warning" if pct < 1.0 else "critical"
        rec = (
            "Un análisis elástico lineal no es válido por encima de Sy: las tensiones reales serán menores y "
            "las deformaciones mayores. "
        )
        if pct < 1.0:
            rec += (
                "La zona plastificada es muy localizada: puede tratarse de plastificación local admisible "
                "(evalúe con análisis elastoplástico, p. ej. deformación plástica equivalente < límite "
                "del material) o de una singularidad numérica."
            )
            if suspicious:
                rec += " Los indicadores de la zona crítica apuntan a singularidad."
            if not vol_weighted:
                rec += " Nota: el porcentaje está basado en recuento de nodos y depende del refinamiento local."
        else:
            rec += "La plastificación es extensa: realice un análisis no lineal de material o rediseñe."
        return [Finding(
            sev, "Validez del modelo", "Tensión equivalente por encima del límite elástico",
            f"σ_eq máx = {_fmt(s.max_equivalent)} MPa > Sy = {m.yield_strength:g} MPa en el {pct:.2f} % {basis}.",
            rec,
        )]
    return [Finding(
        "info", "Resistencia", "Plastificación en análisis no lineal",
        f"σ_eq máx = {_fmt(s.max_equivalent)} MPa > Sy en el {pct:.2f} % {basis}.",
        "Verifique la deformación plástica equivalente (PEEQ) frente al límite triaxial (ASME VIII-2 §5.3) "
        "o al 5 % (EN 1993-1-5 Anexo C).",
    )]


@rule
def rule_plastic_strain(rep: "AnalysisReport") -> list[Finding]:
    """Evalúa la deformación plástica equivalente (PEEQ) cuando está disponible."""
    ps = _get_extra(rep, "plastic_strain")
    if ps is not None:
        detail = (
            f"PEEQ máx = {100 * ps.max_peeq:.2f} %, utilización máx = {100 * ps.max_utilization:.1f} %, "
            f"CS plástico mínimo = {_fmt(ps.min_sf)} en id {ps.id_min} (código {ps.code})."
        )
        if ps.status == "critical":
            return [Finding(
                "critical", "Daño plástico", "Deformación plástica equivalente excede el límite normativo",
                detail,
                "Rediseñe la zona crítica, aumente radios/espesor o reduzca la triaxialidad de tensiones.",
            )]
        if ps.status == "warning":
            return [Finding(
                "warning", "Daño plástico", "Deformación plástica cercana al límite normativo",
                detail,
                "Verifique convergencia de malla en la zona plástica y sensibilidad a propiedades reales del material.",
            )]
        return [Finding("ok", "Daño plástico", "Deformación plástica dentro del límite normativo", detail)]

    d = rep.governing.data
    if "peeq" not in d.columns:
        return []
    peeq = d["peeq"].to_numpy(dtype=float, na_value=np.nan)
    finite = peeq[np.isfinite(peeq)]
    if finite.size == 0:
        return []
    max_peeq = float(np.max(finite))
    limit = float(getattr(rep.config, "max_peeq", 0.05))
    if max_peeq <= 0.0:
        return []
    if max_peeq > limit:
        return [Finding(
            "critical", "Daño plástico", "Deformación plástica equivalente (PEEQ) excesiva",
            f"PEEQ máx = {100 * max_peeq:.2f} % > límite de referencia {100 * limit:.1f} % (EN 1993-1-5 Anexo C).",
            "Evalúe también la deformación límite dependiente de triaxialidad (ASME VIII-2 §5.3.3.2) "
            "y rediseñe la zona plastificada.",
        )]
    if max_peeq > 0.8 * limit:
        return [Finding(
            "warning", "Daño plástico", "Deformación plástica cercana al límite de referencia",
            f"PEEQ máx = {100 * max_peeq:.2f} % frente al límite {100 * limit:.1f} %.",
            "Verifique el límite real según la triaxialidad local η y la ductilidad del material.",
        )]
    return [Finding(
        "ok", "Daño plástico", "Deformación plástica equivalente acotada",
        f"PEEQ máx = {100 * max_peeq:.2f} % ≤ {100 * limit:.1f} %.",
    )]


@rule
def rule_oversized(rep: "AnalysisReport") -> list[Finding]:
    s = rep.safety
    if s is None:
        return []
    n, _, req = _safety_governing_value(s)
    if n is not None and np.isfinite(n) and n > max(rep.config.oversize_sf, req):
        return [Finding(
            "info", "Optimización", "Pieza posiblemente sobredimensionada",
            f"El CS mínimo ({_fmt(n)}) supera ampliamente el requerido ({req:g}).",
            "Si la rigidez, el pandeo y la fatiga lo permiten, hay margen para reducir material "
            "(espesores, aligeramientos, optimización topológica).",
        )]
    return []


# --------------------------------------------------------------------------
# Calidad numérica y convergencia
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
        out.append(Finding(
            "ok", "Calidad numérica", "Zona crítica principal sin indicios de singularidad",
            f"Pico {_fmt(h.peak)} con {h.n_nodes} nodos por encima del umbral y caída a vecinos "
            f"del {100 * h.drop:.0f} %.",
            "Aun así, confirme con un estudio de convergencia si el resultado es determinante.",
        ))
    return out


@rule
def rule_convergence(rep: "AnalysisReport") -> list[Finding]:
    conv = _get_extra(rep, "convergence")
    if conv is None:
        return []
    if conv.status == "diverging":
        return [Finding(
            "critical", "Convergencia", "Malla divergente (probable singularidad numérica)",
            conv.message,
            "Los coeficientes de seguridad basados en esta tensión pico NO son válidos. "
            "Redondee la geometría, evalúe tensiones linealizadas (SCL) o método hot-spot.",
        )]
    if conv.status in ("not_converged", "oscillatory"):
        return [Finding(
            "warning", "Convergencia", "Estudio de malla no convergido o fuera del rango asintótico",
            conv.message,
            "Refine la malla en la zona de interés o añada una malla adicional para confirmar el GCI.",
        )]
    if conv.status == "insufficient":
        return [Finding(
            "info", "Convergencia", "Estudio de convergencia incompleto",
            conv.message,
            "Añada una tercera malla (o indique el orden formal) para estimar el GCI según ASME V&V 20.",
        )]
    if conv.status == "converged":
        return [Finding("ok", "Convergencia", "Convergencia de malla verificada (ASME V&V 20)", conv.message)]
    return []


@rule
def rule_peak_concentration(rep: "AnalysisReport") -> list[Finding]:
    f = rep.config.field
    if f not in rep.stats.index:
        return []
    r = rep.stats.loc[f, "máx / P99"]
    if np.isfinite(r) and r > 1.5:
        return [Finding(
            "info", "Distribución", "Máximo muy localizado",
            f"El máximo de {f} es {r:.2f} veces el percentil 99: la solicitación se concentra en "
            "muy pocos puntos.",
            "Los valores pico dominan el diseño; céntrese en esa zona (malla, geometría real, "
            "radios) y no en el nivel general de tensiones.",
        )]
    return []


# --------------------------------------------------------------------------
# Rigidez y cinemática
# --------------------------------------------------------------------------
@rule
def rule_displacement(rep: "AnalysisReport") -> list[Finding]:
    d = rep.governing.data
    if "u" not in d:
        return []
    u_arr = d["u"].to_numpy(dtype=float, na_value=np.nan)
    if np.all(np.isnan(u_arr)):
        return []
    umax = float(np.nanmax(u_arr))
    out = []
    L = rep.governing.characteristic_length()
    if L and umax / L > 0.01 and rep.config.analysis_type == "linear":
        out.append(Finding(
            "warning", "Validez del modelo", "Desplazamientos grandes para un análisis lineal",
            f"u_máx = {_fmt(umax)} mm = {100 * umax / L:.1f} % de la dimensión característica "
            f"del modelo ({_fmt(L)} mm).",
            "Con desplazamientos > ~1 % de la dimensión, active no linealidad geométrica "
            "(NLGEOM / large deflection) y compare resultados.",
        ))
    thickness = getattr(rep.governing, "thickness", None) or rep.governing.metadata.get("thickness")
    if thickness and thickness > 0.0 and umax / thickness > 0.5 and rep.config.analysis_type == "linear":
        out.append(Finding(
            "warning", "Validez del modelo", "Desplazamiento > 50 % del espesor en análisis lineal",
            f"u_máx = {_fmt(umax)} mm frente a un espesor t = {_fmt(thickness)} mm (u/t = {umax / thickness:.2f}).",
            "En placas y láminas delgadas con u > 0,5·t el efecto membrana es significativo: "
            "active no linealidad geométrica (NLGEOM).",
        ))
    if rep.config.max_displacement is not None:
        lim = rep.config.max_displacement
        ok = umax <= lim
        out.append(Finding(
            "ok" if ok else "critical", "Rigidez",
            "Desplazamiento dentro del límite" if ok else "Desplazamiento excesivo",
            f"u_máx = {_fmt(umax)} mm frente a un admisible de {lim:g} mm "
            f"(utilización {100 * umax / lim:.0f} %).",
            "" if ok else "Aumente la rigidez (inercia de sección, nervios, material de mayor E) "
                          "o revise las condiciones de contorno.",
        ))
    return out


@rule
def rule_equilibrium(rep: "AnalysisReport") -> list[Finding]:
    out: list[Finding] = []
    eq = rep.equilibrium
    if eq is None:
        if rep.reactions is not None and not rep.reactions.empty:
            r = rep.reactions.iloc[-1]
            out.append(Finding(
                "info", "Verificación", "Reacciones totales (equilibrio sin contrastar)",
                "ΣR = (" + ", ".join(_fmt(r.get(c, 0.0), 4) for c in ("rfx", "rfy", "rfz")) + ") N.",
                "Compárelas con la resultante de cargas aplicadas (indique --load Fx Fy Fz).",
            ))
        else:
            out.append(Finding(
                "info", "Verificación", "Equilibrio de fuerzas y momentos no verificado",
                "No se proporcionaron reacciones en apoyos ni cargas aplicadas para comprobar ΣF = 0 y ΣM = 0.",
                "Exporte las reacciones (SPCF/RF) y contrástelas con las cargas aplicadas (práctica obligatoria NAFEMS).",
            ))
        return out

    bad = eq[eq["cumple"] == "NO"]
    if not bad.empty:
        out.append(Finding(
            "critical", "Verificación", "Desequilibrio entre cargas y reacciones",
            "Direcciones con error > 1 %: " + ", ".join(bad["dirección"].astype(str)) + ".",
            "Revise unidades, cargas no aplicadas, contactos sin converger, o si parte de la carga "
            "se transmite por muelles/elementos no incluidos en la exportación de reacciones.",
        ))
    else:
        err_col = next((c for c in eq.columns if "error" in str(c).lower()), None)
        max_err = float(np.nanmax(np.abs(eq[err_col].to_numpy(float)))) if err_col else 0.0
        src = rep.extra.get("applied_load_source")
        if rep.config.analysis_type == "linear" and max_err > 0.1:
            out.append(Finding(
                "warning", "Verificación", "Equilibrio de fuerzas aceptable pero por encima del 0,1 %",
                f"Error máximo de equilibrio = {max_err:.2f} % (≤ 1 %, pero > 0,1 % recomendado por NAFEMS en lineal).",
                "Revise el condicionamiento numérico, contactos penalizados o restricciones sobredeterminadas.",
            ))
        else:
            out.append(Finding(
                "ok", "Verificación", "Equilibrio de fuerzas correcto",
                "La suma de reacciones equilibra las cargas aplicadas (error ≤ 1 %)"
                + (f"; carga aplicada leída del {src}." if src else "."),
            ))

    meq = _get_extra(rep, "moment_equilibrium")
    if meq is not None and not meq.empty and "cumple" in meq.columns:
        mbad = meq[meq["cumple"] == "NO"]
        if not mbad.empty:
            out.append(Finding(
                "critical", "Verificación", "Desequilibrio de momentos",
                "Ejes con desequilibrio de momentos: " + ", ".join(mbad["dirección"].astype(str)) + ".",
                "Revise excentricidades de carga, acoplamientos RBE/MPC y momentos de reacción.",
            ))
        else:
            out.append(Finding(
                "ok", "Verificación", "Equilibrio de momentos correcto",
                "La suma de momentos de reacción equilibra los momentos aplicados.",
            ))
    return out


# --------------------------------------------------------------------------
# Fatiga y linealización ASME (cuando están presentes en el informe)
# --------------------------------------------------------------------------
@rule
def rule_fatigue(rep: "AnalysisReport") -> list[Finding]:
    fat = _get_extra(rep, "fatigue")
    if fat is None:
        return []
    req = float(getattr(rep.config, "required_fatigue_sf", 1.5))
    gov_sf = getattr(fat, "governing_sf", fat.min_sf)
    langer = getattr(fat, "min_sf_langer", None)
    detail = (
        f"CS mínimo a fatiga ({fat.criterion}, método {getattr(fat, 'method', 'signed_vm')}) = {_fmt(fat.min_sf)} "
        f"en id {fat.id_min} (σa = {_fmt(fat.sa_at_min)} MPa, σm = {_fmt(fat.sm_at_min)} MPa)."
    )
    if langer is not None:
        detail += f" CS plastificación primer ciclo (Langer) = {_fmt(langer)}."
    if langer is not None and langer < 1.0:
        return [Finding(
            "critical", "Fatiga", "Plastificación en primer ciclo (Langer < 1,0)", detail,
            "El enfoque de fatiga elástica a alto nº de ciclos (S-N) no es válido: use fatiga a bajo nº de ciclos (ε-N) o rediseñe.",
        )]
    if gov_sf < req:
        return [Finding(
            "critical", "Fatiga", "No cumple el coeficiente de seguridad a fatiga", detail,
            "Reduzca concentradores de tensión, mejore el acabado superficial o utilice un material de mayor Se.",
        )]
    if getattr(fat, "se_estimated", False) or gov_sf < 1.2 * req:
        return [Finding(
            "warning", "Fatiga", "Fatiga superada con reservas", detail,
            "Confirme el límite de fatiga Se con factores de Marin/entalla reales y verifique que la carga sea proporcional.",
        )]
    return [Finding("ok", "Fatiga", "Cumple el coeficiente de seguridad a fatiga", detail)]


@rule
def rule_linearization(rep: "AnalysisReport") -> list[Finding]:
    lin = _get_extra(rep, "linearization")
    if lin is None:
        return []
    checks = getattr(lin, "checks", None)
    if checks is None or checks.empty:
        return [Finding(
            "info", "Linealización ASME", "Linealización SCL calculada sin admisible",
            f"Pm = {_fmt(lin.pm)} MPa, PL + Pb = {_fmt(lin.pm_pb)} MPa (espesor t = {_fmt(lin.thickness)} mm).",
            "Indique la tensión admisible S para comprobar los límites de ASME VIII Div. 2.",
        )]
    failed = checks[checks["cumple"] == "NO"]
    if not failed.empty:
        cats = ", ".join(failed["categoría"].astype(str))
        return [Finding(
            "critical", "Linealización ASME", "Incumplimiento en linealización de tensiones (SCL)",
            f"Categorías que superan el admisible: {cats}. Pm = {_fmt(lin.pm)} MPa, PL+Pb = {_fmt(lin.pm_pb)} MPa.",
            "Aumente el espesor de pared o verifique la clasificación primaria (P) frente a secundaria (Q).",
        )]
    return [Finding(
        "ok", "Linealización ASME", "Comprobaciones de linealización SCL superadas",
        f"Pm = {_fmt(lin.pm)} MPa, PL + Pb = {_fmt(lin.pm_pb)} MPa (espesor t = {_fmt(lin.thickness)} mm).",
    )]


# --------------------------------------------------------------------------
# Modo de fallo / tipo de solicitación
# --------------------------------------------------------------------------
@rule
def rule_compression(rep: "AnalysisReport") -> list[Finding]:
    d = rep.governing.data
    if not {"s1", "s3"}.issubset(d.columns):
        return []
    s1max = float(np.nanmax(d["s1"].to_numpy(dtype=float, na_value=np.nan)))
    s3min = float(np.nanmin(d["s3"].to_numpy(dtype=float, na_value=np.nan)))
    if np.isfinite(s3min) and s3min < 0 and abs(s3min) > 1.5 * max(s1max if np.isfinite(s1max) else 0.0, 0.0):
        return [Finding(
            "info", "Modo de fallo", "Solicitación dominada por compresión",
            f"|σ3 mín| = {_fmt(abs(s3min))} MPa frente a σ1 máx = {_fmt(s1max)} MPa.",
            "Un análisis estático lineal no detecta el pandeo. Si hay elementos esbeltos o "
            "chapas delgadas comprimidas, realice un análisis de pandeo (autovalores) y, si el "
            "factor es bajo, uno no lineal con imperfecciones.",
        )]
    return []


@rule
def rule_triaxiality(rep: "AnalysisReport") -> list[Finding]:
    d = rep.governing.data
    if "triaxiality" not in d.columns or len(d) == 0:
        return []
    eta_arr = d["triaxiality"].to_numpy(dtype=float, na_value=np.nan)
    if np.all(np.isnan(eta_arr)):
        return []

    # 1) Valor en el pico principal (corrigiendo indexación sin columna 'id')
    eta_peak: float | None = None
    if rep.hotspots:
        h = rep.hotspots[0]
        if "id" in d.columns:
            row = d[d["id"] == h.id_peak]
        else:
            idx = int(h.id_peak)
            row = d.iloc[[idx]] if 0 <= idx < len(d) else d.iloc[0:0]
        if not row.empty:
            val = float(row["triaxiality"].iloc[0])
            if np.isfinite(val):
                eta_peak = val

    # 2) Máximo en toda la zona altamente solicitada (captura triaxialidad subsuperficial)
    mask = np.isfinite(eta_arr)
    if "peeq" in d.columns and np.nanmax(d["peeq"].to_numpy(dtype=float, na_value=np.nan)) > 0.0:
        mask &= d["peeq"].to_numpy(dtype=float, na_value=np.nan) > 0.0
    elif "von_mises" in d.columns:
        vm = d["von_mises"].to_numpy(dtype=float, na_value=np.nan)
        sy = rep.material.yield_strength if (rep.material and rep.material.yield_strength) else None
        vm_max = float(np.nanmax(vm)) if not np.all(np.isnan(vm)) else 0.0
        thresh = 0.5 * sy if sy is not None else 0.5 * vm_max
        mask &= np.isfinite(vm) & (vm >= thresh)

    eta_zone = float(np.nanmax(eta_arr[mask])) if np.any(mask) else None
    eta_eval = max(v for v in (eta_peak, eta_zone) if v is not None) if (eta_peak is not None or eta_zone is not None) else None

    if eta_eval is not None and eta_eval > 0.66:
        where = (
            f"η = {eta_eval:.2f} en la zona solicitada"
            + (f" (η = {eta_peak:.2f} en el pico de von Mises)" if eta_peak is not None else "")
        )
        return [Finding(
            "info", "Modo de fallo", "Alta triaxialidad en la zona crítica",
            f"{where} (tracción uniaxial = 0,33).",
            "La triaxialidad elevada reduce drásticamente la ductilidad local (entallas, "
            "uniones soldadas gruesas): considere criterios de fractura o límite triaxial ASME VIII-2 §5.3.",
        )]
    return []


# --------------------------------------------------------------------------
# No linealidad y avisos de lectura
# --------------------------------------------------------------------------
@rule
def rule_load_displacement(rep: "AnalysisReport") -> list[Finding]:
    ld = rep.load_disp
    if ld is None:
        return []
    sev = {"limit": "critical", "softening": "warning", "hardening": "info", "linear": "ok"}[ld.status]
    return [Finding(
        sev, "No linealidad", "Curva carga-desplazamiento",
        f"Rigidez tangente final / inicial = {ld.stiffness_ratio:.2f}. {ld.message}",
    )]


@rule
def rule_data_warnings(rep: "AnalysisReport") -> list[Finding]:
    out = []
    for w in rep.rs.metadata.get("warnings", []):
        out.append(Finding(
            "info", "Datos de entrada", "Aviso de lectura", w,
            "Confirme las unidades del fichero exportado.",
        ))
    averaged = getattr(rep.rs, "averaged", None)
    if rep.rs.entity == "node" and "von_mises" in rep.rs.data and averaged is not False:
        out.append(Finding(
            "info", "Datos de entrada", "Tensiones nodales promediadas",
            "Las tensiones nodales suelen estar promediadas entre elementos; en zonas de gradiente "
            "alto o en interfases de materiales el promediado puede subestimar el pico.",
            "Compare con resultados no promediados (por elemento) en la zona crítica: una "
            "diferencia grande indica malla insuficiente.",
        ))
    return out


# --------------------------------------------------------------------------
# Compuertas de calidad (Quality Gates), alcance no verificado y resumen
# --------------------------------------------------------------------------
def unverified_scope(rep: "AnalysisReport") -> list[str]:
    """Lista explícita de comprobaciones normativas NO ejecutadas en el informe."""
    missing: list[str] = []
    if rep.safety is None:
        missing.append("resistencia estática (sin material)")
    if rep.equilibrium is None:
        missing.append("equilibrio de fuerzas")
    if _get_extra(rep, "moment_equilibrium") is None:
        missing.append("equilibrio de momentos")
    if _get_extra(rep, "convergence") is None:
        missing.append("convergencia de malla (ASME V&V 20)")
    if _get_extra(rep, "fatigue") is None:
        missing.append("fatiga")
    if _get_extra(rep, "buckling") is None:
        missing.append("pandeo")
    if _get_extra(rep, "linearization") is None:
        missing.append("linealización de tensiones (SCL)")
    return missing


def overall_verdict(rep: "AnalysisReport") -> tuple[str, str]:
    """Dictamen global sujeto a compuertas de calidad (NAFEMS QMS).

    Returns
    -------
    Tupla ``(code, description)`` con ``code`` en ``{"rejected", "conditional", "verified"}``.
    """
    n_c = sum(f.severity == "critical" for f in rep.findings)
    n_w = sum(f.severity == "warning" for f in rep.findings)
    if n_c > 0:
        return "rejected", f"NO APTO: {n_c} punto(s) crítico(s) y {n_w} a revisar."

    # Compuertas mínimas para un dictamen plenamente verificado
    core_missing: list[str] = []
    if rep.safety is None:
        core_missing.append("resistencia/material")
    if rep.equilibrium is None:
        core_missing.append("equilibrio de fuerzas")
    conv = _get_extra(rep, "convergence")
    if conv is None or getattr(conv, "status", None) != "converged":
        core_missing.append("convergencia de malla")

    if n_w > 0:
        return "conditional", f"Cumplimiento condicional: sin incumplimientos críticos, pero {n_w} punto(s) a revisar."
    if core_missing:
        return (
            "conditional",
            "Sin incumplimientos en las comprobaciones ejecutadas (verificación incompleta: falta "
            + ", ".join(core_missing) + ").",
        )
    return "verified", "Todas las comprobaciones automáticas y compuertas de calidad se superan."


def generate_findings(rep: "AnalysisReport") -> list[Finding]:
    findings: list[Finding] = []
    for r in RULES:
        findings.extend(r(rep))
    findings.sort(key=lambda f: SEVERITY_ORDER[f.severity])
    return findings


def executive_summary(rep: "AnalysisReport") -> str:
    """Resumen de 2–3 frases para la cabecera del informe con compuertas de calidad."""
    parts: list[str] = []
    if rep.safety is not None:
        n, _, req = _safety_governing_value(rep.safety)
        if n is not None and np.isfinite(n):
            parts.append(f"Coeficiente de seguridad mínimo {n:.2f} (requerido {req:g}).")
    f = rep.config.field
    if f in rep.stats.index:
        parts.append(f"Máximo de {f}: {rep.stats.loc[f, 'máx']:.4g}.")
    _, verdict_text = overall_verdict(rep)
    parts.append(verdict_text)
    return " ".join(parts)