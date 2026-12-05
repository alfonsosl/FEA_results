"""Modelo de datos central: :class:`ResultSet`.

Todos los lectores (``fea_results.readers``) devuelven un ``ResultSet`` con
columnas de nombre **canónico** y unidades **normalizadas**:

* Tensiones en **MPa** (N/mm²).
* Longitudes (coordenadas y desplazamientos) en **mm**.
* Fuerzas en **N** y momentos en **N·mm**.
* Deformaciones adimensionales (mm/mm).
* Temperaturas en **°C**.

Convención de signo de tensión hidrostática:
``pressure`` y ``sigma_h`` almacenan la **tensión hidrostática media**
σ_h = (σ_1 + σ_2 + σ_3)/3 (**positiva en tracción**). Si un solver exporta
presión mecánica p = −σ_h (p. ej. ``PRESS`` en Abaqus), use
``pressure_is_compressive=True`` en :func:`normalize_units`.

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
``pressure``  Tensión hidrostática σ_h = (σ1+σ2+σ3)/3 [MPa] (> 0 tracción)
``sigma_h``   Alias explícito de tensión hidrostática σ_h [MPa] (> 0 tracción)
``triaxiality`` Triaxialidad η = σ_h / σ_vm [-]
``eqv_strain`` Deformación equivalente [-]
``peeq``      Deformación plástica equivalente [-]
``rfx…rfz``   Fuerzas de reacción [N]
``rmx…rmz``   Momentos de reacción [N·mm]
``temperature`` Temperatura [°C]
``volume``    Volumen del elemento [mm³] (permite ponderar estadísticas)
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

#: Factor para convertir a N·mm.
MOMENT_UNITS: dict[str, float] = {
    "nmm": 1.0,
    "n·mm": 1.0,
    "n*mm": 1.0,
    "n-mm": 1.0,
    "nm": 1e3,
    "n·m": 1e3,
    "n*m": 1e3,
    "n-m": 1e3,
    "knm": 1e6,
    "kn·m": 1e6,
    "kn*m": 1e6,
    "kn-m": 1e6,
    "lbfin": 112.984829,
    "lbf·in": 112.984829,
    "lbf-in": 112.984829,
    "lbfft": 1355.817948,
    "lbf·ft": 1355.817948,
    "lbf-ft": 1355.817948,
}

#: Factor para convertir a deformación adimensional (mm/mm).
STRAIN_UNITS: dict[str, float] = {
    "-": 1.0,
    "mm/mm": 1.0,
    "m/m": 1.0,
    "in/in": 1.0,
    "%": 1e-2,
    "pct": 1e-2,
    "ustrain": 1e-6,
    "ue": 1e-6,
    "με": 1e-6,
    "microstrain": 1e-6,
}

#: Sistemas consistentes habituales para conversión en bloque.
UNIT_SYSTEMS: dict[str, dict[str, str]] = {
    "SI_mm_MPa": {"stress_unit": "MPa", "length_unit": "mm", "force_unit": "N", "moment_unit": "N·mm"},
    "SI_m_Pa": {"stress_unit": "Pa", "length_unit": "m", "force_unit": "N", "moment_unit": "N·m"},
    "Imperial_in_psi": {"stress_unit": "psi", "length_unit": "in", "force_unit": "lbf", "moment_unit": "lbf·in"},
}

STRESS_COLUMNS = (
    "sxx", "syy", "szz", "sxy", "syz", "sxz",
    "s1", "s2", "s3", "von_mises", "tresca", "pressure", "sigma_h",
)
LENGTH_COLUMNS = ("x", "y", "z", "ux", "uy", "uz", "u")
FORCE_COLUMNS = ("rfx", "rfy", "rfz", "rf")
MOMENT_COLUMNS = ("rmx", "rmy", "rmz", "rm")
STRAIN_COLUMNS = ("eqv_strain", "peeq")
TEMPERATURE_COLUMNS = ("temperature",)

COORD_SYSTEMS = ("global", "elemental", "material", "cylindrical", "unknown")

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
    "sigma_h": "Tensión hidrostática σh [MPa]",
    "triaxiality": "Triaxialidad η [-]",
    "u": "Desplazamiento total [mm]",
    "ux": "Desplazamiento X [mm]", "uy": "Desplazamiento Y [mm]", "uz": "Desplazamiento Z [mm]",
    "eqv_strain": "Deformación equivalente [-]",
    "peeq": "Deformación plástica equivalente [-]",
    "rfx": "Reacción X [N]", "rfy": "Reacción Y [N]", "rfz": "Reacción Z [N]",
    "rf": "Reacción total [N]",
    "rmx": "Momento de reacción X [N·mm]",
    "rmy": "Momento de reacción Y [N·mm]",
    "rmz": "Momento de reacción Z [N·mm]",
    "rm": "Momento de reacción total [N·mm]",
    "temperature": "Temperatura [°C]",
    "sf": "Coeficiente de seguridad [-]",
}

NON_FIELD_COLUMNS = {
    "id", "step", "time", "x", "y", "z", "volume", "int_pt",
    "layer", "section_point", "elem_id", "part", "material", "set",
}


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


def convert_temperature(values: pd.Series | np.ndarray, unit: str | None) -> pd.Series | np.ndarray:
    """Convierte temperaturas desde ``°C``, ``K`` o ``°F`` a ``°C``."""
    if not unit:
        return values
    key = unit.strip().lower().replace(" ", "").replace("°", "")
    if key in ("c", "celsius", "degc"):
        return values
    if key in ("k", "kelvin"):
        return values - 273.15
    if key in ("f", "fahrenheit", "degf"):
        return (values - 32.0) * (5.0 / 9.0)
    raise ValueError(f"Unidad de temperatura desconocida: '{unit}'. Válidas: C, K, F.")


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
    coord_system:
        Sistema de coordenadas de las componentes del tensor:
        ``"global"``, ``"elemental"``, ``"material"``, ``"cylindrical"`` o ``"unknown"``.
    averaged:
        Indica si los resultados nodales están promediados entre elementos
        (``True``), sin promediar (``False``) o se desconoce (``None``).
    units_verified:
        Indica si las unidades fueron declaradas/detectadas explícitamente
        (``True``), asumidas sin confirmación (``False``) o no registradas (``None``).
    thickness:
        Espesor característico de pared/chapa [mm] en modelos delgados (opcional).
    """

    data: pd.DataFrame
    entity: str = "node"
    source: str | None = None
    metadata: dict = field(default_factory=dict)
    coord_system: str = "global"
    averaged: bool | None = None
    units_verified: bool | None = None
    thickness: float | None = None

    def __post_init__(self) -> None:
        if self.coord_system not in COORD_SYSTEMS:
            raise ValueError(
                f"Sistema de coordenadas desconocido '{self.coord_system}'. Válidos: {COORD_SYSTEMS}"
            )
        if self.thickness is not None and (not np.isfinite(self.thickness) or self.thickness <= 0.0):
            raise ValueError("El espesor característico 'thickness' debe ser positivo y finito.")

    # ---- introspección --------------------------------------------------
    @property
    def fields(self) -> list[str]:
        """Columnas numéricas de resultados (excluye id, coordenadas, paso, capa...)."""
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

    @property
    def layers(self) -> list:
        """Capas / fibras shell presentes si existe la columna ``layer`` o ``section_point``."""
        for col in ("layer", "section_point"):
            if col in self.data.columns:
                return list(pd.unique(self.data[col]))
        return []

    def has(self, *columns: str) -> bool:
        return all(c in self.data.columns for c in columns)

    def __len__(self) -> int:
        return len(self.data)

    # ---- selección --------------------------------------------------------
    def at_step(self, step) -> "ResultSet":
        """Subconjunto correspondiente a un paso."""
        sub = self.data[self.data["step"] == step].reset_index(drop=True)
        return replace(self, data=sub, metadata={**self.metadata, "step": step})

    def at_layer(self, layer) -> "ResultSet":
        """Subconjunto correspondiente a una capa/fibra shell."""
        for col in ("layer", "section_point"):
            if col in self.data.columns:
                sub = self.data[self.data[col] == layer].reset_index(drop=True)
                return replace(self, data=sub, metadata={**self.metadata, "layer": layer})
        raise ValueError("El conjunto de resultados no contiene columnas 'layer' ni 'section_point'.")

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

    # ---- geometría e integridad ------------------------------------------
    def bounding_box_dims(self) -> tuple[float, float, float] | None:
        """Dimensiones (Δx, Δy, Δz) de la caja envolvente [mm] (None sin coordenadas)."""
        if not self.has_coords or len(self.data) == 0:
            return None
        c = self.coords
        span = np.nanmax(c, axis=0) - np.nanmin(c, axis=0)
        return (float(span[0]), float(span[1]), float(span[2]))

    def characteristic_length(self) -> float | None:
        """Diagonal de la caja envolvente del modelo [mm] (None sin coordenadas)."""
        dims = self.bounding_box_dims()
        if dims is None:
            return None
        return float(np.linalg.norm(dims))

    def data_quality_summary(self) -> dict[str, object]:
        """Inspecciona integridad numérica (NaN, Inf, IDs duplicados y coherencia dimensional)."""
        nan_counts: dict[str, int] = {}
        inf_counts: dict[str, int] = {}
        for c in self.fields:
            arr = self.data[c].to_numpy(dtype=float, na_value=np.nan)
            n_nan = int(np.sum(np.isnan(arr)))
            n_inf = int(np.sum(np.isinf(arr)))
            if n_nan:
                nan_counts[c] = n_nan
            if n_inf:
                inf_counts[c] = n_inf

        duplicate_ids = 0
        if "id" in self.data.columns:
            key_cols = ["id"]
            for extra_key in ("step", "layer", "section_point", "int_pt"):
                if extra_key in self.data.columns:
                    key_cols.append(extra_key)
            duplicate_ids = int(self.data.duplicated(subset=key_cols).sum())

        unit_anomalies: list[str] = []
        if "von_mises" in self.data.columns:
            vm = self.data["von_mises"].to_numpy(dtype=float, na_value=np.nan)
            finite_vm = vm[np.isfinite(vm)]
            if finite_vm.size:
                if float(np.min(finite_vm)) < -1e-6:
                    unit_anomalies.append(
                        f"Se detectaron tensiones de von Mises negativas (mín = {float(np.min(finite_vm)):.3g} MPa)."
                    )
                if float(np.max(finite_vm)) > 1e5:
                    unit_anomalies.append(
                        f"Tensión máxima de von Mises extremadamente alta ({float(np.max(finite_vm)):.3g} MPa): "
                        "posible confusión entre Pa y MPa (factor 10⁶)."
                    )
        if "u" in self.data.columns and self.has_coords:
            u = self.data["u"].to_numpy(dtype=float, na_value=np.nan)
            finite_u = u[np.isfinite(u)]
            char_len = self.characteristic_length()
            if finite_u.size and char_len and char_len > 0.0 and float(np.max(finite_u)) > char_len:
                unit_anomalies.append(
                    f"Desplazamiento máximo ({float(np.max(finite_u)):.3g} mm) superior a la dimensión "
                    f"característica del modelo ({char_len:.3g} mm): revise unidades (m frente a mm) o "
                    "posibles modos de sólido rígido."
                )

        return {
            "nan_counts": nan_counts,
            "inf_counts": inf_counts,
            "duplicate_ids": duplicate_ids,
            "unit_anomalies": unit_anomalies,
        }

    def summary(self) -> str:
        parts = [
            f"ResultSet ({self.entity}s: {len(self)})",
            f"  origen: {self.source}",
            f"  campos: {', '.join(self.fields)}",
        ]
        if self.coord_system != "global":
            parts.append(f"  coordenadas tensor: {self.coord_system}")
        if self.steps:
            parts.append(f"  pasos: {len(self.steps)}")
        if self.layers:
            parts.append(f"  capas: {len(self.layers)}")
        return "\n".join(parts)

    def __repr__(self) -> str:  # pragma: no cover - cosmético
        return self.summary()


def normalize_units(
    df: pd.DataFrame,
    stress_unit: str | None = None,
    length_unit: str | None = None,
    force_unit: str | None = None,
    *,
    moment_unit: str | None = None,
    strain_unit: str | None = None,
    temperature_unit: str | None = None,
    pressure_is_compressive: bool = False,
) -> pd.DataFrame:
    """Convierte las columnas canónicas al sistema N-mm-MPa-°C (copia)."""
    df = df.copy()
    fs = unit_factor(stress_unit, STRESS_UNITS, "tensión")
    fl = unit_factor(length_unit, LENGTH_UNITS, "longitud")
    ff = unit_factor(force_unit, FORCE_UNITS, "fuerza")
    fm = unit_factor(moment_unit, MOMENT_UNITS, "momento") if moment_unit else (ff * fl)
    fe = unit_factor(strain_unit, STRAIN_UNITS, "deformación")

    for cols, f in (
        (STRESS_COLUMNS, fs),
        (LENGTH_COLUMNS, fl),
        (FORCE_COLUMNS, ff),
        (MOMENT_COLUMNS, fm),
        (STRAIN_COLUMNS, fe),
    ):
        if f != 1.0:
            for c in cols:
                if c in df:
                    df[c] = df[c] * f

    if pressure_is_compressive and "pressure" in df:
        df["pressure"] = -df["pressure"]

    if temperature_unit:
        for c in TEMPERATURE_COLUMNS:
            if c in df:
                df[c] = convert_temperature(df[c], temperature_unit)

    if "volume" in df and fl != 1.0:
        df["volume"] = df["volume"] * fl**3
    return df


def normalize_unit_system(
    df: pd.DataFrame,
    system: str,
    *,
    strain_unit: str | None = None,
    temperature_unit: str | None = None,
    pressure_is_compressive: bool = False,
) -> pd.DataFrame:
    """Convierte un DataFrame desde un sistema consistente predefinido (p. ej. ``'SI_m_Pa'``)."""
    if system not in UNIT_SYSTEMS:
        raise ValueError(f"Sistema de unidades desconocido '{system}'. Válidos: {tuple(UNIT_SYSTEMS)}")
    return normalize_units(
        df,
        **UNIT_SYSTEMS[system],
        strain_unit=strain_unit,
        temperature_unit=temperature_unit,
        pressure_is_compressive=pressure_is_compressive,
    )