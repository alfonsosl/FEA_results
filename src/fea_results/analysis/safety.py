"""Coeficientes de seguridad estáticos por nodo/elemento.

Criterios disponibles
---------------------
``von_mises``   (dúctil)   n = Sy / σ_vm
``tresca``      (dúctil)   n = Sy / (σ1 − σ3)
``rankine``     (frágil)   n = Sut / σ1 (si σ1 > 0) ó Suc / |σ3| (si domina compresión)
``coulomb_mohr`` (frágil)  Coulomb-Mohr (Shigley, ec. 5-31):
    σ1 ≥ σ3 ≥ 0        → n = Sut / σ1
    σ1 ≥ 0 ≥ σ3        → 1/n = σ1/Sut − σ3/Suc
    0 ≥ σ1 ≥ σ3        → n = −Suc / σ3

Además se calcula el coeficiente frente a rotura (``Sut``) con el mismo
criterio cuando el material lo permite, y el **margen de seguridad**
MS = n / n_req − 1 (MS ≥ 0 ⇒ cumple).
"""

from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np
import pandas as pd

from fea_results.materials import Material
from fea_results.model import ResultSet

CRITERIA = ("von_mises", "tresca", "rankine", "coulomb_mohr")

_CRITERION_LABEL = {
    "von_mises": "von Mises (energía de distorsión)",
    "tresca": "Tresca (tensión tangencial máxima)",
    "rankine": "Rankine (tensión normal máxima)",
    "coulomb_mohr": "Coulomb-Mohr (frágil)",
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
    with np.errstate(divide="ignore", invalid="ignore"):
        if criterion == "rankine":
            n_t = np.where(s1 > 0, sut / s1, np.inf)
            n_c = np.where(s3 < 0, suc / -s3, np.inf)
            return np.minimum(n_t, n_c)
        # Coulomb-Mohr
        n = np.full(s1.shape, np.inf)
        a = s3 >= 0
        n[a] = np.where(s1[a] > 0, sut / s1[a], np.inf)
        b = (s1 >= 0) & (s3 < 0)
        n[b] = 1.0 / (s1[b] / sut - s3[b] / suc)
        c = s1 < 0
        n[c] = -suc / s3[c]
        return n


def safety_factor_array(rs: ResultSet, material: Material, criterion: str | None = None,
                        strength: str = "yield") -> np.ndarray:
    """Coeficiente de seguridad nodal.

    Parameters
    ----------
    strength:
        ``"yield"`` (frente a plastificación, Sy) o ``"ultimate"`` (frente a
        rotura, Sut). Para criterios frágiles siempre se usa Sut/Suc.
    """
    criterion = criterion or default_criterion(material)
    if criterion not in CRITERIA:
        raise ValueError(f"Criterio desconocido '{criterion}'. Válidos: {CRITERIA}")
    if criterion in ("von_mises", "tresca"):
        allow = material.yield_strength if strength == "yield" else material.ultimate_strength
        if allow is None:
            raise ValueError(f"El material no define la resistencia '{strength}'.")
        eq = _equivalent(rs, criterion)
        with np.errstate(divide="ignore"):
            return np.where(eq > 0, allow / eq, np.inf)
    if not rs.has("s1", "s3"):
        raise ValueError("Los criterios frágiles necesitan las tensiones principales s1 y s3.")
    sut = material.ultimate_strength
    suc = material.compressive_strength or sut
    return _brittle_factor(rs.data["s1"].to_numpy(float), rs.data["s3"].to_numpy(float), sut, suc, criterion)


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

    def as_dict(self) -> dict:
        return {k: v for k, v in self.__dict__.items() if k != "table"}


def evaluate_safety(
    rs: ResultSet,
    material: Material,
    required_sf: float = 1.5,
    criterion: str | None = None,
    warning_band: float = 1.2,
) -> SafetySummary:
    """Calcula coeficientes de seguridad y los resume.

    ``status``:
      * ``critical`` si n_min < n_req,
      * ``warning`` si n_req ≤ n_min < ``warning_band``·n_req,
      * ``ok`` en otro caso.
    """
    criterion = criterion or default_criterion(material)
    d = rs.data
    brittle = criterion in ("rankine", "coulomb_mohr")

    sf_y = None if brittle or material.yield_strength is None else safety_factor_array(rs, material, criterion, "yield")
    sf_u = None
    if material.ultimate_strength is not None:
        sf_u = safety_factor_array(rs, material, criterion, "ultimate")
    governing = sf_y if sf_y is not None else sf_u

    i_min = int(np.nanargmin(governing))
    n_min = float(governing[i_min])
    pct_below = float(100.0 * np.mean(governing < required_sf))
    pct_yield = float(100.0 * np.mean(sf_y < 1.0)) if sf_y is not None else None

    status = "ok"
    if n_min < required_sf:
        status = "critical"
    elif n_min < warning_band * required_sf:
        status = "warning"

    table = pd.DataFrame({"id": d["id"] if "id" in d else np.arange(len(d))})
    if sf_y is not None:
        table["sf_yield"] = sf_y
    if sf_u is not None:
        table["sf_ultimate"] = sf_u
    table["margin"] = governing / required_sf - 1.0

    eq = None
    if not brittle:
        eq = float(np.nanmax(_equivalent(rs, criterion)))

    return SafetySummary(
        criterion=criterion,
        criterion_label=_CRITERION_LABEL[criterion],
        required=required_sf,
        min_sf_yield=float(np.nanmin(sf_y)) if sf_y is not None else None,
        min_sf_ultimate=float(np.nanmin(sf_u)) if sf_u is not None else None,
        margin=n_min / required_sf - 1.0,
        id_min=d["id"].iloc[i_min] if "id" in d else i_min,
        location_min=tuple(rs.coords[i_min]) if rs.has_coords else None,
        pct_below_required=pct_below,
        pct_yielded=pct_yield,
        max_equivalent=eq,
        status=status,
        table=table,
    )
