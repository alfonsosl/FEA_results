"""Materiales y biblioteca de propiedades.

La biblioteca (``data/materials.json``) contiene valores **orientativos**; el
usuario debe verificar siempre la norma, el espesor y el certificado. Cualquier
material puede definirse a mano con :class:`Material`.
"""

from __future__ import annotations

import json
from dataclasses import asdict, dataclass
from importlib import resources


@dataclass
class Material:
    """Propiedades mecánicas necesarias para el post-proceso (MPa).

    Parameters
    ----------
    yield_strength:
        Límite elástico Sy / Rp0,2. Obligatorio para materiales dúctiles.
    ultimate_strength:
        Resistencia a tracción Sut / Rm.
    compressive_strength:
        Resistencia a compresión Suc (materiales frágiles, criterio de
        Coulomb-Mohr). Por defecto = Sut.
    endurance_limit:
        Límite de fatiga *corregido* Se (con factores de Marin). Si falta, el
        módulo de fatiga lo estima como 0,5·Sut (≤ 700 MPa) y lo avisa.
    ductile:
        Selecciona el criterio de fallo por defecto (von Mises / Coulomb-Mohr).
    """

    name: str = "Material de usuario"
    yield_strength: float | None = None
    ultimate_strength: float | None = None
    compressive_strength: float | None = None
    endurance_limit: float | None = None
    E: float | None = None
    nu: float | None = None
    density: float | None = None
    ductile: bool = True
    basis: str = "Definido por el usuario"

    def __post_init__(self) -> None:
        if self.ductile and self.yield_strength is None and self.ultimate_strength is None:
            raise ValueError("Un material dúctil necesita al menos yield_strength o ultimate_strength.")
        if not self.ductile and self.ultimate_strength is None:
            raise ValueError("Un material frágil necesita ultimate_strength (Sut).")
        for name in ("yield_strength", "ultimate_strength", "compressive_strength", "endurance_limit"):
            v = getattr(self, name)
            if v is not None and v <= 0:
                raise ValueError(f"{name} debe ser positivo (recibido {v}).")

    def to_dict(self) -> dict:
        return asdict(self)


def _load_library() -> dict[str, dict]:
    text = resources.files("fea_results").joinpath("data/materials.json").read_text(encoding="utf-8")
    return {k: v for k, v in json.loads(text).items() if not k.startswith("_")}


def list_materials() -> dict[str, str]:
    """Clave → nombre de los materiales de la biblioteca."""
    return {k: v["name"] for k, v in _load_library().items()}


def get_material(key: str) -> Material:
    """Devuelve un material de la biblioteca (clave sin distinguir mayúsculas)."""
    lib = _load_library()
    lookup = {k.upper(): k for k in lib}
    k = lookup.get(key.upper())
    if k is None:
        raise KeyError(f"Material '{key}' no encontrado. Disponibles: {', '.join(lib)}")
    return Material(**lib[k])
