"""Modelo de datos central: :class:`ResultSet`.

Todos los lectores (``fea_results.readers``) devuelven un ``ResultSet`` con
columnas de nombre **canónico** y unidades **normalizadas**:

* Tensiones en **MPa** (N/mm²).
* Longitudes (coordenadas y desplazamientos) en **mm**.
* Fuerzas en **N**.

Trabajar siempre en un sistema coherente (N-mm-MPa) evita errores al comparar
con las propiedades del material y simplifica todos los módulos de análisis.

Columnas canónicas
------------------
============  ==============================================================
Columna       Significado
============  ==============================================================
``id``        Identificador de nodo o elemento
``step``      Paso de carga / incremento / instante (opcional)
``x,y,z``     Coordenadas [mm]
``ux,uy,uz``  Componentes de desplazamiento [mm]
``u``         Módulo del desplazamiento [mm]
``sxx…sxz``   Componentes del tensor de tensiones [MPa]
``s1,s2,s3``  Tensiones principales (s1 ≥ s2 ≥ s3) [MPa]
``von_mises`` Tensión equivalente de von Mises [MPa]
``tresca``    Tensión equivalente de Tresca (s1 − s3) [MPa]
``pressure``  Tensión hidrostática σ_h = (σ1+σ2+σ3)/3 [MPa]
``triaxiality`` Triaxialidad η = σ_h / σ_vm [-]
``eqv_strain`` Deformación equivalente [-]
``peeq``      Deformación plástica equivalente [-]
``rfx…rfz``   Fuerzas de reacción [N]
``temperature`` Temperatura
``volume``    Volumen del elemento (permite ponderar estadísticas)
============  ==============================================================
"""

from __future__ import annotations

from dataclasses import dataclass, field, replace
from typing import Iterator

import numpy as np
import pandas as pd

# --------------------------------------------------------------------------
# Unidades
# --------------------------------------------------------------------------
#: Factor para convertir a MPa.
STRESS_UNITS: dict[str, float] = {
    "pa": 1e-6,
    "n/m2": 1e-6,
    "n/m^2": 1e-6,
    "kpa": 1e-3,
    "mpa": 1.0,
    "n/mm2": 1.0,
    "n/mm^2": 1.0,
    "gpa": 1e3,
    "psi": 6.894757e-3,
    "ksi": 6.894757,
}

#: Factor para convertir a mm.
LENGTH_UNITS: dict[str, float] = {
    "m": 1e3,
    "cm": 10.0,
    "mm": 1.0,
    "um": 1e-3,
    "µm": 1e-3,
    "in": 25.4,
    "ft": 304.8,
}

#: Factor para convertir a N.
FORCE_UNITS: dict[str, float] = {
    "n": 1.0,
    "kn": 1e3,
    "mn": 1e6,
    "lbf": 4.448222,
    "kip": 4448.222,
}

STRESS_COLUMNS = (
    "sxx", "syy", "szz", "sxy", "syz", "sxz",
    "s1", "s2", "s3", "von_mises", "tresca", "pressure",
)
LENGTH_COLUMNS = ("x", "y", "z", "ux", "uy", "uz", "u")
FORCE_COLUMNS = ("rfx", "rfy", "rfz", "rf")

#: Nombres legibles para gráficas e informes.
FIELD_LABELS: dict[str, str] = {
    "von_mises": "Tensión de von Mises [MPa]",
    "tresca": "Tensión de Tresca [MPa]",
    "s1": "Tensión principal máxima σ1 [MPa]",
    "s2": "Tensión principal intermedia σ2 [MPa]",
    "s3": "Tensión principal mínima σ3 [MPa]",
    "sxx": "σxx [MPa]", "syy": "σyy [MPa]", "szz": "σzz [MPa]",
    "sxy": "τxy [MPa]", "syz": "τyz [MPa]", "sxz": "τxz [MPa]",
    "pressure": "Tensión hidrostática σh [MPa]",
    "triaxiality": "Triaxialidad η [-]",
    "u": "Desplazamiento total [mm]",
    "ux": "Desplazamiento X [mm]", "uy": "Desplazamiento Y [mm]", "uz": "Desplazamiento Z [mm]",
    "eqv_strain": "Deformación equivalente [-]",
    "peeq": "Deformación plástica equivalente [-]",
    "rfx": "Reacción X [N]", "rfy": "Reacción Y [N]", "rfz": "Reacción Z [N]",
    "rf": "Reacción total [N]",
    "temperature": "Temperatura",
    "sf": "Coeficiente de seguridad [-]",
}

NON_FIELD_COLUMNS = {"id", "step", "time", "x", "y", "z", "volume", "int_pt"}


def unit_factor(unit: str | None, table: dict[str, float], kind: str) -> float:
    """Devuelve el factor de conversión de ``unit`` según ``table``.

    ``None`` o cadena vacía se interpretan como "ya está en la unidad base".
    """
    if not unit:
        return 1.0
    key = unit.strip().lower().replace(" ", "").replace("²", "2")
    if key not in table:
        raise ValueError(
            f"Unidad de {kind} desconocida: '{unit}'. Válidas: {', '.join(sorted(table))}"
        )
    return table[key]


def field_label(name: str) -> str:
    return FIELD_LABELS.get(name, name)


# --------------------------------------------------------------------------
# ResultSet
# --------------------------------------------------------------------------
@dataclass
class ResultSet:
    """Conjunto de resultados MEF en formato tabular normalizado.

    Attributes
    ----------
    data:
        ``DataFrame`` con una fila por nodo/elemento (y por paso si hay varios).
    entity:
        ``"node"``, ``"element"`` o ``"integration_point"``.
    source:
        Ruta o nombre del fichero de origen.
    metadata:
        Información libre (software de origen, unidades originales, avisos...).
    """

    data: pd.DataFrame
    entity: str = "node"
    source: str | None = None
    metadata: dict = field(default_factory=dict)

    # ---- introspección --------------------------------------------------
    @property
    def fields(self) -> list[str]:
        """Columnas numéricas de resultados (excluye id, coordenadas, paso...)."""
        return [
            c for c in self.data.columns
            if c not in NON_FIELD_COLUMNS and pd.api.types.is_numeric_dtype(self.data[c])
        ]

    @property
    def has_coords(self) -> bool:
        return {"x", "y"}.issubset(self.data.columns)

    @property
    def coords(self) -> np.ndarray:
        """Matriz (n, 3) de coordenadas; z = 0 si el modelo es 2D."""
        if not self.has_coords:
            raise ValueError("El conjunto de resultados no contiene coordenadas.")
        z = self.data["z"] if "z" in self.data else np.zeros(len(self.data))
        return np.column_stack([self.data["x"], self.data["y"], z]).astype(float)

    @property
    def steps(self) -> list:
        if "step" not in self.data:
            return []
        return list(pd.unique(self.data["step"]))

    @property
    def is_multistep(self) -> bool:
        return len(self.steps) > 1

    def has(self, *columns: str) -> bool:
        return all(c in self.data.columns for c in columns)

    def __len__(self) -> int:
        return len(self.data)

    # ---- selección --------------------------------------------------------
    def at_step(self, step) -> "ResultSet":
        """Subconjunto correspondiente a un paso."""
        sub = self.data[self.data["step"] == step].reset_index(drop=True)
        return replace(self, data=sub, metadata={**self.metadata, "step": step})

    def last_step(self) -> "ResultSet":
        """Último paso (o el propio conjunto si solo hay uno)."""
        if not self.is_multistep:
            return self
        return self.at_step(self.steps[-1])

    def iter_steps(self) -> Iterator[tuple[object, "ResultSet"]]:
        if not self.steps:
            yield None, self
            return
        for s in self.steps:
            yield s, self.at_step(s)

    def with_data(self, data: pd.DataFrame) -> "ResultSet":
        return replace(self, data=data)

    def characteristic_length(self) -> float | None:
        """Diagonal de la caja envolvente del modelo [mm] (None sin coordenadas)."""
        if not self.has_coords:
            return None
        c = self.coords
        return float(np.linalg.norm(c.max(axis=0) - c.min(axis=0)))

    def summary(self) -> str:
        parts = [
            f"ResultSet ({self.entity}s: {len(self)})",
            f"  origen: {self.source}",
            f"  campos: {', '.join(self.fields)}",
        ]
        if self.steps:
            parts.append(f"  pasos: {len(self.steps)}")
        return "\n".join(parts)

    def __repr__(self) -> str:  # pragma: no cover - cosmético
        return self.summary()


def normalize_units(
    df: pd.DataFrame,
    stress_unit: str | None = None,
    length_unit: str | None = None,
    force_unit: str | None = None,
) -> pd.DataFrame:
    """Convierte las columnas canónicas al sistema N-mm-MPa (copia)."""
    df = df.copy()
    fs = unit_factor(stress_unit, STRESS_UNITS, "tensión")
    fl = unit_factor(length_unit, LENGTH_UNITS, "longitud")
    ff = unit_factor(force_unit, FORCE_UNITS, "fuerza")
    for cols, f in ((STRESS_COLUMNS, fs), (LENGTH_COLUMNS, fl), (FORCE_COLUMNS, ff)):
        if f != 1.0:
            for c in cols:
                if c in df:
                    df[c] = df[c] * f
    if "volume" in df and fl != 1.0:
        df["volume"] = df["volume"] * fl**3
    return df
