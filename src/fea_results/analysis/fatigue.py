"""Evaluación simplificada de fatiga a alto número de ciclos (enfoque S-N / tensión).

A partir de dos estados de carga (máximo y mínimo del ciclo) se obtiene en
cada nodo la tensión alterna y media:

    σ_a = |σ_max − σ_min| / 2 ,   σ_m = (σ_max + σ_min) / 2

usando una **tensión equivalente con signo** (von Mises con el signo de la
tensión principal de mayor valor absoluto, o de la hidrostática). Es una
aproximación habitual para estados multiaxiales **proporcionales**; para
cargas no proporcionales se requieren métodos de plano crítico.

Criterios de tensión media (Shigley, cap. 6):

* Goodman modificado:  1/n = σ_a/Se + σ_m/Sut
* Gerber:              n = ½(Sut/σ_m)²(σ_a/Se)[−1 + √(1 + (2σ_m Se/(Sut σ_a))²)]
* Soderberg:           1/n = σ_a/Se + σ_m/Sy
* ASME elíptico:       1/n² = (σ_a/Se)² + (σ_m/Sy)²

Con σ_m < 0 (compresión media) se adopta de forma conservadora n = Se/σ_a.
Si el material no define Se, se estima Se' = 0,5·Sut (≤ 700 MPa, aceros)
**sin factores de Marin**, lo que puede ser muy poco conservador: se avisa.
"""

from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np
import pandas as pd

from fea_results.materials import Material
from fea_results.model import ResultSet

MEAN_STRESS_CRITERIA = ("goodman", "gerber", "soderberg", "asme_elliptic")


def signed_von_mises(rs: ResultSet, sign_from: str = "principal") -> np.ndarray:
    vm = rs.data["von_mises"].to_numpy(float)
    if sign_from == "principal" and rs.has("s1", "s3"):
        s1, s3 = rs.data["s1"].to_numpy(float), rs.data["s3"].to_numpy(float)
        sign = np.where(np.abs(s1) >= np.abs(s3), np.sign(s1), np.sign(s3))
    elif rs.has("pressure"):
        sign = np.sign(rs.data["pressure"].to_numpy(float))
    else:
        sign = np.ones_like(vm)
    sign[sign == 0] = 1.0
    return vm * sign


def fatigue_factor(sa, sm, se: float, sut: float, sy: float | None, criterion: str = "goodman") -> np.ndarray:
    sa = np.asarray(sa, float)
    sm = np.asarray(sm, float)
    n = np.full(sa.shape, np.inf)
    comp = sm < 0
    with np.errstate(divide="ignore", invalid="ignore"):
        n[comp] = np.where(sa[comp] > 0, se / sa[comp], np.inf)
        t = ~comp
        a, m = sa[t], sm[t]
        if criterion == "goodman":
            n[t] = 1.0 / (a / se + m / sut)
        elif criterion == "soderberg":
            if sy is None:
                raise ValueError("Soderberg necesita Sy.")
            n[t] = 1.0 / (a / se + m / sy)
        elif criterion == "gerber":
            nn = np.where(
                m > 0,
                0.5 * (sut / m) ** 2 * (a / se) * (-1 + np.sqrt(1 + (2 * m * se / (sut * a)) ** 2)),
                se / a,
            )
            n[t] = nn
        elif criterion == "asme_elliptic":
            if sy is None:
                raise ValueError("ASME elíptico necesita Sy.")
            n[t] = 1.0 / np.sqrt((a / se) ** 2 + (m / sy) ** 2)
        else:
            raise ValueError(f"Criterio desconocido '{criterion}'. Válidos: {MEAN_STRESS_CRITERIA}")
    n[~np.isfinite(n) | (n < 0)] = np.inf
    return n


@dataclass
class FatigueResult:
    criterion: str
    se: float
    se_estimated: bool
    min_sf: float
    id_min: object
    sa_at_min: float
    sm_at_min: float
    table: pd.DataFrame = field(repr=False)
    warnings: list[str] = field(default_factory=list)


def evaluate_fatigue(
    rs_max: ResultSet,
    rs_min: ResultSet | None,
    material: Material,
    criterion: str = "goodman",
    load_ratio: float | None = None,
) -> FatigueResult:
    """Coeficiente de seguridad a fatiga por nodo.

    Parameters
    ----------
    rs_max, rs_min:
        Estados de carga máximo y mínimo (mismos nodos). Si ``rs_min`` es None
        se usa ``load_ratio`` R = σ_min/σ_max (p. ej. R = 0 carga pulsante,
        R = −1 alternante pura) sobre un único caso lineal.
    """
    warnings = []
    if material.ultimate_strength is None:
        raise ValueError("La fatiga necesita Sut.")
    sut, sy = material.ultimate_strength, material.yield_strength
    se, est = material.endurance_limit, False
    if se is None:
        se, est = min(0.5 * sut, 700.0), True
        warnings.append(f"Se estimado como 0,5·Sut = {se:.0f} MPa SIN factores de Marin (superficie, tamaño, "
                        "carga, temperatura, fiabilidad). El resultado real puede ser muy inferior.")

    s_max = signed_von_mises(rs_max)
    if rs_min is not None:
        a = rs_max.data.set_index("id")
        b = rs_min.data.set_index("id")
        common = a.index.intersection(b.index)
        if len(common) < 0.95 * len(a):
            warnings.append("Los dos casos no comparten todos los nodos; se usan solo los comunes.")
        s_max = pd.Series(s_max, index=a.index).loc[common].to_numpy()
        s_min = pd.Series(signed_von_mises(rs_min), index=b.index).loc[common].to_numpy()
        ids = common.to_numpy()
    else:
        if load_ratio is None:
            raise ValueError("Indique el caso mínimo o la relación de carga R.")
        s_min = load_ratio * s_max
        ids = rs_max.data["id"].to_numpy() if "id" in rs_max.data else np.arange(len(s_max))

    sa = np.abs(s_max - s_min) / 2.0
    sm = (s_max + s_min) / 2.0
    n = fatigue_factor(sa, sm, se, sut, sy, criterion)
    i = int(np.argmin(n))
    table = pd.DataFrame({"id": ids, "sigma_a": sa, "sigma_m": sm, "sf_fatigue": n})
    if sy is not None and np.any(np.abs(s_max) > sy):
        warnings.append("Hay nodos con σ_max > Sy: la hipótesis de fatiga elástica (alto nº de ciclos) no es válida allí.")
    return FatigueResult(criterion, se, est, float(n[i]), ids[i], float(sa[i]), float(sm[i]), table, warnings)
