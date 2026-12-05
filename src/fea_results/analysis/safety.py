"""Coeficientes de seguridad estáticos y elastoplásticos por nodo/elemento.

Criterios estáticos en tensiones
--------------------------------
``von_mises``     (dúctil)  n = Sy / σ_vm
``tresca``        (dúctil)  n = Sy / (σ1 − σ3)
``rankine``       (frágil)  n = mín(Sut / σ1, Suc / |σ3|)
``coulomb_mohr``  (frágil)  Coulomb-Mohr (Shigley, ec. 5-31):
    σ1 ≥ σ3 ≥ 0        → n = Sut / σ1
    σ1 ≥ 0 > σ3        → 1/n = σ1/Sut − σ3/Suc
    0 > σ1 ≥ σ3        → n = −Suc / σ3
``modified_mohr`` (frágil)  Mohr modificado (Shigley, ec. 5-32, Suc ≥ Sut):
    σ1 ≥ σ3 ≥ 0 ó (σ1 ≥ 0 > σ3 y σ1 ≥ −σ3) → n = Sut / σ1
    σ1 ≥ 0 > σ3 y σ1 < −σ3                 → 1/n = (Suc − Sut)/(Suc·Sut)·σ1 − σ3/Suc
    0 > σ1 ≥ σ3                            → n = −Suc / σ3

Criterio elastoplástico en deformaciones (``evaluate_plastic_strain_safety``)
----------------------------------------------------------------------------
* **ASME BPVC Sec. VIII Div. 2 §5.3.3.2 (Tabla 5.7):** límite de deformación
  plástica dependiente de la triaxialidad η = σ_h / σ_vm:

      ε_L(η) = ε_Lu · exp[ −(α_sl / (1 + m2)) · (η − 1/3) ]

* **EN 1993-1-5 Anexo C (§C.8):** límite de deformación plástica (5 % por defecto).
"""

from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np
import pandas as pd

from fea_results.materials import Material
from fea_results.model import ResultSet

CRITERIA = ("von_mises", "tresca", "rankine", "coulomb_mohr", "modified_mohr")
BRITTLE_CRITERIA = ("rankine", "coulomb_mohr", "modified_mohr")

_CRITERION_LABEL = {
    "von_mises": "von Mises (energía de distorsión)",
    "tresca": "Tresca (tensión tangencial máxima)",
    "rankine": "Rankine (tensión normal máxima)",
    "coulomb_mohr": "Coulomb-Mohr (frágil)",
    "modified_mohr": "Mohr modificado (frágil)",
}

# Parámetros de ASME BPVC Sec. VIII Div. 2 Tabla 5.7:
# m2 = coef * (offset - R) con R = Sy / Su; eps_Lu = m2; alpha_sl según familia.
_ASME_TABLE_5_7: dict[str, tuple[float, float, float]] = {
    "ferritic": (0.60, 1.00, 2.2),
    "austenitic": (0.75, 1.00, 0.6),
    "duplex": (0.70, 0.95, 2.2),
    "nickel": (0.75, 1.00, 0.6),
    "aluminum": (0.52, 0.98, 2.2),
    "copper": (0.50, 1.00, 2.2),
    "titanium": (0.50, 0.98, 2.2),
}


def default_criterion(material: Material) -> str:
    return "von_mises" if material.ductile else "coulomb_mohr"


def _equivalent(rs: ResultSet, criterion: str) -> np.ndarray:
    d = rs.data
    if criterion == "von_mises":
        if "von_mises" not in d:
            raise ValueError("Falta la tensión de von Mises (o sus componentes).")
        return d["von_mises"].to_numpy(float)
    if criterion == "tresca":
        if "tresca" not in d:
            raise ValueError("Falta la tensión de Tresca (o las principales s1, s3).")
        return d["tresca"].to_numpy(float)
    raise ValueError(criterion)


def _brittle_factor(s1: np.ndarray, s3: np.ndarray, sut: float, suc: float, criterion: str) -> np.ndarray:
    if sut <= 0.0 or suc <= 0.0:
        raise ValueError("Las resistencias Sut y Suc deben ser estrictamente positivas.")
    if criterion == "modified_mohr" and suc < sut:
        raise ValueError(
            f"El criterio de Mohr modificado requiere Suc ≥ Sut (recibido Suc={suc:g}, Sut={sut:g})."
        )

    s1 = np.asarray(s1, dtype=float)
    s3 = np.asarray(s3, dtype=float)
    valid = np.isfinite(s1) & np.isfinite(s3)
    if np.any(valid & (s1 < s3 - 1e-6)):
        raise ValueError("Tensiones principales inconsistentes: existen puntos con s1 < s3.")

    n = np.full(s1.shape, np.nan, dtype=float)
    with np.errstate(divide="ignore", invalid="ignore"):
        if criterion == "rankine":
            s1v, s3v = s1[valid], s3[valid]
            n_t = np.where(s1v > 0.0, sut / s1v, np.inf)
            n_c = np.where(s3v < 0.0, suc / (-s3v), np.inf)
            n[valid] = np.minimum(n_t, n_c)
            return n

        if criterion == "coulomb_mohr":
            a = valid & (s3 >= 0.0)
            n[a] = np.where(s1[a] > 0.0, sut / s1[a], np.inf)
            b = valid & (s1 >= 0.0) & (s3 < 0.0)
            n[b] = 1.0 / (s1[b] / sut - s3[b] / suc)
            c = valid & (s1 < 0.0)
            n[c] = -suc / s3[c]
            return n

        if criterion == "modified_mohr":
            # Zona 1 y 2: s1 ≥ s3 ≥ 0  o bien  (s1 ≥ 0 > s3 y s1 ≥ −s3)
            z12 = valid & ((s3 >= 0.0) | ((s1 >= 0.0) & (s3 < 0.0) & (s1 + s3 >= 0.0)))
            n[z12] = np.where(s1[z12] > 0.0, sut / s1[z12], np.inf)
            # Zona 3: s1 ≥ 0 > s3 y s1 < −s3
            z3 = valid & (s1 >= 0.0) & (s3 < 0.0) & (s1 + s3 < 0.0)
            coef = (suc - sut) / (suc * sut)
            n[z3] = 1.0 / (coef * s1[z3] - s3[z3] / suc)
            # Zona 4: 0 > s1 ≥ s3
            z4 = valid & (s1 < 0.0)
            n[z4] = -suc / s3[z4]
            return n

    raise ValueError(f"Criterio frágil desconocido '{criterion}'.")


def safety_factor_array(
    rs: ResultSet,
    material: Material,
    criterion: str | None = None,
    strength: str = "yield",
) -> np.ndarray:
    """Coeficiente de seguridad nodal/elemental (preserva ``NaN`` sin convertirlos en ``+inf``).

    Parameters
    ----------
    strength:
        ``"yield"`` (frente a plastificación, Sy) o ``"ultimate"`` (frente a
        rotura, Sut). Para criterios frágiles siempre se usa Sut/Suc.
    """
    criterion = criterion or default_criterion(material)
    if criterion not in CRITERIA:
        raise ValueError(f"Criterio desconocido '{criterion}'. Válidos: {CRITERIA}")
    if strength not in ("yield", "ultimate"):
        raise ValueError(f"Resistencia desconocida '{strength}'. Válidas: 'yield', 'ultimate'.")

    if criterion in ("von_mises", "tresca"):
        allow = material.yield_strength if strength == "yield" else material.ultimate_strength
        if allow is None or allow <= 0.0:
            raise ValueError(f"El material no define una resistencia '{strength}' válida (> 0).")
        eq = _equivalent(rs, criterion)
        out = np.full(eq.shape, np.nan, dtype=float)
        with np.errstate(divide="ignore", invalid="ignore"):
            zero = eq == 0.0
            pos = eq > 0.0
            out[zero] = np.inf
            out[pos] = allow / eq[pos]
        return out

    if not rs.has("s1", "s3"):
        raise ValueError("Los criterios frágiles necesitan las tensiones principales s1 y s3.")
    sut = material.ultimate_strength
    if sut is None or sut <= 0.0:
        raise ValueError("Los criterios frágiles necesitan Sut > 0.")
    suc = material.compressive_strength if material.compressive_strength is not None else sut
    return _brittle_factor(
        rs.data["s1"].to_numpy(float),
        rs.data["s3"].to_numpy(float),
        float(sut),
        float(suc),
        criterion,
    )


def _valid_volumes(rs: ResultSet, valid_mask: np.ndarray) -> np.ndarray | None:
    """Devuelve el vector de volúmenes si existe y es válido sobre ``valid_mask``."""
    if "volume" not in rs.data.columns:
        return None
    vol = rs.data["volume"].to_numpy(float)
    if np.all(np.isfinite(vol[valid_mask])) and np.all(vol[valid_mask] >= 0.0) and float(np.sum(vol[valid_mask])) > 0.0:
        return vol
    return None


def _weighted_pct(condition: np.ndarray, valid_mask: np.ndarray, volumes: np.ndarray | None) -> float:
    if not np.any(valid_mask):
        return float("nan")
    if volumes is not None:
        v = volumes[valid_mask]
        return float(100.0 * np.sum(v[condition[valid_mask]]) / np.sum(v))
    return float(100.0 * np.mean(condition[valid_mask]))


@dataclass
class SafetySummary:
    """Resultado agregado de la comprobación estática."""

    criterion: str
    criterion_label: str
    required: float
    min_sf_yield: float | None
    min_sf_ultimate: float | None
    margin: float
    id_min: object
    location_min: tuple | None
    pct_below_required: float
    pct_yielded: float | None
    max_equivalent: float | None
    status: str  # "ok" | "warning" | "critical"
    table: pd.DataFrame = field(repr=False, default_factory=pd.DataFrame)
    required_ultimate: float | None = None
    governing_mode: str = "yield"  # "yield" | "ultimate"
    margin_yield: float | None = None
    margin_ultimate: float | None = None
    volume_weighted: bool = False
    nan_count: int = 0
    warnings: list[str] = field(default_factory=list)

    def as_dict(self) -> dict:
        return {k: v for k, v in self.__dict__.items() if k != "table"}


def evaluate_safety(
    rs: ResultSet,
    material: Material,
    required_sf: float = 1.5,
    criterion: str | None = None,
    warning_band: float = 1.2,
    *,
    required_sf_ultimate: float | None = None,
) -> SafetySummary:
    """Calcula coeficientes de seguridad y los resume.

    Parameters
    ----------
    required_sf:
        Coeficiente de seguridad requerido frente a plastificación (o frente a
        rotura en materiales frágiles / sin Sy).
    required_sf_ultimate:
        Coeficiente de seguridad requerido frente a rotura (Sut) para materiales
        dúctiles (p. ej. 2,0–2,4 según ASME VIII-2 o NASA-STD-5001). Si se indica,
        el modo más restrictivo entre fluencia y rotura gobierna ``margin`` y ``status``.
    warning_band:
        Banda de aviso: ``critical`` si MS < 0, ``warning`` si 0 ≤ MS < warning_band − 1,
        ``ok`` en otro caso.
    """
    if required_sf <= 0.0 or not np.isfinite(required_sf):
        raise ValueError("required_sf debe ser positivo y finito.")
    if required_sf_ultimate is not None and (required_sf_ultimate <= 0.0 or not np.isfinite(required_sf_ultimate)):
        raise ValueError("required_sf_ultimate debe ser positivo y finito.")
    if warning_band < 1.0 or not np.isfinite(warning_band):
        raise ValueError("warning_band debe ser ≥ 1,0 y finito.")

    criterion = criterion or default_criterion(material)
    d = rs.data
    brittle = criterion in BRITTLE_CRITERIA
    warnings: list[str] = []

    if rs.is_multistep:
        warnings.append(
            "El conjunto de resultados contiene varios pasos; evaluate_safety evalúa todas las filas "
            "(use rs.last_step() si desea evaluar solo el estado final)."
        )

    sf_y = None if brittle or material.yield_strength is None else safety_factor_array(rs, material, criterion, "yield")
    sf_u = None
    if material.ultimate_strength is not None:
        sf_u = safety_factor_array(rs, material, criterion, "ultimate")
    if sf_y is None and sf_u is None:
        raise ValueError("El material debe definir yield_strength y/o ultimate_strength.")

    # Márgenes nodales por modo
    margin_y_arr = (sf_y / required_sf - 1.0) if sf_y is not None else None
    if sf_u is not None:
        req_u = required_sf_ultimate if (sf_y is not None and required_sf_ultimate is not None) else (
            required_sf if sf_y is None else None
        )
        margin_u_arr = (sf_u / req_u - 1.0) if req_u is not None else None
    else:
        req_u = None
        margin_u_arr = None

    if margin_y_arr is not None and margin_u_arr is not None:
        margin_arr = np.minimum(margin_y_arr, margin_u_arr)
        below_cond = (margin_y_arr < 0.0) | (margin_u_arr < 0.0)
    elif margin_y_arr is not None:
        margin_arr = margin_y_arr
        below_cond = sf_y < required_sf
    else:
        assert margin_u_arr is not None
        margin_arr = margin_u_arr
        below_cond = sf_u < req_u

    valid_mask = ~np.isnan(margin_arr)
    nan_count = int(np.sum(~valid_mask))
    if nan_count == len(margin_arr):
        raise ValueError("No hay puntos válidos para evaluar la seguridad (todos los valores son NaN).")
    if nan_count > 0:
        warnings.append(f"Se detectaron {nan_count} punto(s) con datos NaN/inválidos excluidos del mínimo.")

    i_min = int(np.nanargmin(margin_arr))
    min_margin = float(margin_arr[i_min])

    min_sf_y = float(np.nanmin(sf_y)) if sf_y is not None else None
    min_sf_u = float(np.nanmin(sf_u)) if sf_u is not None else None
    min_margin_y = float(np.nanmin(margin_y_arr)) if margin_y_arr is not None else None
    min_margin_u = float(np.nanmin(margin_u_arr)) if margin_u_arr is not None else None

    if margin_y_arr is not None and margin_u_arr is not None:
        governing_mode = "ultimate" if min_margin_u < min_margin_y else "yield"
    elif margin_y_arr is not None:
        governing_mode = "yield"
    else:
        governing_mode = "ultimate"

    if sf_y is not None and min_sf_u is not None and required_sf_ultimate is None and min_sf_u < 1.0:
        warnings.append(
            f"El coeficiente frente a rotura (Sut) es {min_sf_u:.2f} < 1,0; especifique required_sf_ultimate "
            "para que gobierne el estado."
        )

    volumes = _valid_volumes(rs, valid_mask)
    volume_weighted = volumes is not None
    pct_below = _weighted_pct(below_cond, valid_mask, volumes)
    pct_yield = (
        _weighted_pct(sf_y < 1.0, ~np.isnan(sf_y), _valid_volumes(rs, ~np.isnan(sf_y)))
        if sf_y is not None
        else None
    )

    ratio = 1.0 + min_margin  # equivale a n_min / n_req del modo gobernante
    status = "ok"
    if ratio < 1.0:
        status = "critical"
    elif ratio < warning_band:
        status = "warning"

    table = pd.DataFrame({"id": d["id"] if "id" in d else np.arange(len(d))})
    if sf_y is not None:
        table["sf_yield"] = sf_y
    if sf_u is not None:
        table["sf_ultimate"] = sf_u
    table["margin"] = margin_arr

    eq = None
    if not brittle:
        eq_arr = _equivalent(rs, criterion)
        eq = float(np.nanmax(eq_arr))

    return SafetySummary(
        criterion=criterion,
        criterion_label=_CRITERION_LABEL[criterion],
        required=required_sf,
        min_sf_yield=min_sf_y,
        min_sf_ultimate=min_sf_u,
        margin=min_margin,
        id_min=d["id"].iloc[i_min] if "id" in d else i_min,
        location_min=tuple(rs.coords[i_min]) if rs.has_coords else None,
        pct_below_required=pct_below,
        pct_yielded=pct_yield,
        max_equivalent=eq,
        status=status,
        table=table,
        required_ultimate=req_u if sf_y is not None else required_sf,
        governing_mode=governing_mode,
        margin_yield=min_margin_y,
        margin_ultimate=min_margin_u,
        volume_weighted=volume_weighted,
        nan_count=nan_count,
        warnings=warnings,
    )


# --------------------------------------------------------------------------
# Criterio elastoplástico por deformación plástica límite (ASME VIII-2 / EN 1993-1-5)
# --------------------------------------------------------------------------
@dataclass
class PlasticStrainSummary:
    """Resultado de la comprobación elastoplástica por deformación límite."""

    code: str
    material_class: str | None
    max_peeq: float
    min_strain_limit: float
    max_utilization: float
    min_sf: float
    margin: float
    id_min: object
    location_min: tuple | None
    triaxiality_at_min: float | None
    pct_exceeding: float
    volume_weighted: bool
    status: str  # "ok" | "warning" | "critical"
    warnings: list[str] = field(default_factory=list)
    table: pd.DataFrame = field(repr=False, default_factory=pd.DataFrame)

    def as_dict(self) -> dict:
        return {k: v for k, v in self.__dict__.items() if k != "table"}


def asme_triaxial_strain_limit(
    triaxiality: np.ndarray,
    *,
    material: Material | None = None,
    material_class: str = "ferritic",
    eps_lu: float | None = None,
    m2: float | None = None,
    alpha_sl: float | None = None,
) -> np.ndarray:
    """Deformación plástica límite ε_L(η) según ASME BPVC Sec. VIII Div. 2 §5.3.3.2 (Tabla 5.7).

    ε_L(η) = ε_Lu · exp[ −(α_sl / (1 + m2)) · (η − 1/3) ]
    """
    eta = np.asarray(triaxiality, dtype=float)
    if eps_lu is None or m2 is None or alpha_sl is None:
        key = material_class.strip().lower()
        if key not in _ASME_TABLE_5_7:
            raise ValueError(
                f"Familia de material desconocida '{material_class}'. Válidas: {tuple(_ASME_TABLE_5_7)}"
            )
        coef, offset, alpha_default = _ASME_TABLE_5_7[key]
        if m2 is None or eps_lu is None:
            if material is None or material.yield_strength is None or material.ultimate_strength is None:
                raise ValueError(
                    "ASME VIII-2 Tabla 5.7 requiere Sy y Sut del material (o pasar eps_lu, m2 y alpha_sl)."
                )
            r_ratio = float(material.yield_strength) / float(material.ultimate_strength)
            if r_ratio <= 0.0 or r_ratio >= offset:
                raise ValueError(
                    f"Relación Sy/Su = {r_ratio:.3f} fuera del rango admisible (0, {offset:g}) para '{key}'."
                )
            m2_calc = coef * (offset - r_ratio)
            m2 = m2_calc if m2 is None else float(m2)
            eps_lu = m2_calc if eps_lu is None else float(eps_lu)
        alpha_sl = alpha_default if alpha_sl is None else float(alpha_sl)

    if eps_lu <= 0.0 or alpha_sl < 0.0 or (1.0 + m2) <= 0.0:
        raise ValueError("Parámetros inválidos para ε_L(η): se requiere eps_lu > 0, alpha_sl ≥ 0 y 1 + m2 > 0.")

    exponent = np.clip(-(alpha_sl / (1.0 + m2)) * (eta - 1.0 / 3.0), -50.0, 50.0)
    return float(eps_lu) * np.exp(exponent)


def evaluate_plastic_strain_safety(
    rs: ResultSet,
    material: Material | None = None,
    *,
    code: str = "asme_viii_2",
    material_class: str = "ferritic",
    required_sf: float = 1.0,
    warning_band: float = 1.2,
    cold_forming_strain: float = 0.0,
    strain_limit_en: float = 0.05,
    eps_lu: float | None = None,
    m2: float | None = None,
    alpha_sl: float | None = None,
) -> PlasticStrainSummary:
    """Evalúa la seguridad frente a daño plástico local (ASME VIII-2 §5.3.3.2 o EN 1993-1-5 Anexo C)."""
    if code not in ("asme_viii_2", "en_1993_1_5"):
        raise ValueError("code debe ser 'asme_viii_2' o 'en_1993_1_5'.")
    if "peeq" not in rs.data.columns:
        raise ValueError("La comprobación elastoplástica requiere la columna 'peeq'.")
    if required_sf <= 0.0 or warning_band < 1.0 or cold_forming_strain < 0.0:
        raise ValueError("Parámetros de entrada inválidos (required_sf > 0, warning_band ≥ 1, cold_forming_strain ≥ 0).")

    warnings: list[str] = []
    if rs.is_multistep:
        warnings.append("El conjunto tiene varios pasos; se utiliza el último paso (last_step).")
        rs = rs.last_step()

    d = rs.data
    peeq = d["peeq"].to_numpy(float)
    eps_demand = peeq + float(cold_forming_strain)

    eta: np.ndarray | None = None
    if code == "asme_viii_2":
        if "triaxiality" in d.columns:
            eta = d["triaxiality"].to_numpy(float)
        elif rs.has("pressure", "von_mises"):
            p = d["pressure"].to_numpy(float)
            vm = d["von_mises"].to_numpy(float)
            with np.errstate(divide="ignore", invalid="ignore"):
                eta = np.where(vm > 0.0, p / vm, 0.0)
        else:
            raise ValueError(
                "ASME VIII-2 §5.3.3.2 requiere 'triaxiality' (o 'pressure' y 'von_mises')."
            )
        eps_lim = asme_triaxial_strain_limit(
            eta,
            material=material,
            material_class=material_class,
            eps_lu=eps_lu,
            m2=m2,
            alpha_sl=alpha_sl,
        )
        mat_cls: str | None = material_class
    else:
        if strain_limit_en <= 0.0:
            raise ValueError("strain_limit_en debe ser positivo.")
        eps_lim = np.full_like(peeq, float(strain_limit_en), dtype=float)
        mat_cls = None
        if "triaxiality" in d.columns:
            eta = d["triaxiality"].to_numpy(float)

    valid = np.isfinite(eps_demand) & (eps_demand >= 0.0) & np.isfinite(eps_lim) & (eps_lim > 0.0)
    if not np.any(valid):
        raise ValueError("No hay puntos válidos para evaluar la deformación plástica límite.")
    n_nan = int(np.sum(~valid))
    if n_nan > 0:
        warnings.append(f"Se excluyeron {n_nan} punto(s) con datos NaN/inválidos en peeq o triaxialidad.")

    sf = np.full_like(peeq, np.nan, dtype=float)
    util = np.full_like(peeq, np.nan, dtype=float)
    with np.errstate(divide="ignore", invalid="ignore"):
        util[valid] = eps_demand[valid] / eps_lim[valid]
        sf[valid] = np.where(eps_demand[valid] > 0.0, eps_lim[valid] / eps_demand[valid], np.inf)

    i_min = int(np.nanargmin(sf))
    min_sf = float(sf[i_min])
    margin = min_sf / required_sf - 1.0
    max_util = float(np.nanmax(util))
    max_peeq = float(np.nanmax(peeq[valid]))
    min_lim = float(np.nanmin(eps_lim[valid]))

    volumes = _valid_volumes(rs, valid)
    pct_exc = _weighted_pct(sf < required_sf, valid, volumes)

    status = "ok"
    if min_sf < required_sf:
        status = "critical"
    elif min_sf < warning_band * required_sf:
        status = "warning"

    table = pd.DataFrame({
        "id": d["id"] if "id" in d else np.arange(len(d)),
        "peeq": peeq,
        "eps_limit": eps_lim,
        "utilization": util,
        "sf_plastic": sf,
    })
    if eta is not None:
        table["triaxiality"] = eta

    return PlasticStrainSummary(
        code=code,
        material_class=mat_cls,
        max_peeq=max_peeq,
        min_strain_limit=min_lim,
        max_utilization=max_util,
        min_sf=min_sf,
        margin=margin,
        id_min=d["id"].iloc[i_min] if "id" in d else i_min,
        location_min=tuple(rs.coords[i_min]) if rs.has_coords else None,
        triaxiality_at_min=float(eta[i_min]) if (eta is not None and np.isfinite(eta[i_min])) else None,
        pct_exceeding=pct_exc,
        volume_weighted=volumes is not None,
        status=status,
        warnings=warnings,
        table=table,
    )