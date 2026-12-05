"""Evaluación de fatiga a alto número de ciclos (enfoque S-N / tensión).

Implementa:

1. **Cálculo tensorial (ASME BPVC Sec. VIII Div. 2 §5.5.3.2)** cuando se dispone
   de las componentes del tensor de tensiones en ambos estados de carga:

       Δσ_ij = σ_max,ij − σ_min,ij   →   σ_a = ½ · σ_vm(Δσ)
       σ_m,ij = ½ · (σ_max,ij + σ_min,ij)

   La tensión media escalar σ_m puede obtenerse como:
   * ``"signed_vm"`` (por defecto, conservador): σ_vm(σ_m) con el signo del
     primer invariante I_1,m = σ_m,xx + σ_m,yy + σ_m,zz (+1 si I_1,m = 0).
   * ``"sines"``: primer invariante I_1,m (criterio de Sines; coincide con σ_m
     en estados uniaxiales y vale 0 en cortante puro).

   Este método es invariante bajo rotaciones 3D y evalúa correctamente ciclos
   de cortante puro alternante (R = −1), donde von Mises con signo falla.
   Si solo existen escalares, se recurre a von Mises con signo con aviso.

2. **Criterios de tensión media** (Shigley, cap. 6; FKM Guideline):
   * ``goodman``:        1/n = σ_a/Se + σ_m/Sut
   * ``gerber``:         n·(σ_a/Se) + (n·σ_m/Sut)² = 1
   * ``soderberg``:      1/n = σ_a/Se + σ_m/Sy
   * ``asme_elliptic``:  1/n² = (σ_a/Se)² + (σ_m/Sy)²
   * ``fkm``:            1/n = (σ_a + M·σ_m)/Se

   Con σ_m < 0 (compresión media) se adopta de forma conservadora n = Se/σ_a.

3. **Plastificación en el primer ciclo (línea de Langer)**:
   Calcula n_y = Sy / máx(σ_vm,max, σ_vm,min) para detectar fluencia tanto en
   tracción como en compresión.

4. **Factores de Marin** (k_a, k_b, k_c, k_d, k_e) y factor de entalla K_f.

5. **Conteo Rainflow (ASTM E1049-85 §5.4.4)** y **daño acumulado de
   Palmgren-Miner** (con curva de Basquin y opción Haibach).
"""

from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np
import pandas as pd

from fea_results.analysis.derived import TENSOR_COMPONENTS, von_mises_from_components
from fea_results.materials import Material
from fea_results.model import ResultSet

MEAN_STRESS_CRITERIA = ("goodman", "gerber", "soderberg", "asme_elliptic", "fkm")
MEAN_STRESS_METHODS = ("signed_vm", "sines")

# Coeficientes de acabado superficial de Shigley (Tabla 6-2, Sut en MPa): ka = a * Sut^b
_SURFACE_FINISH_COEFFS: dict[str, tuple[float, float]] = {
    "ground": (1.58, -0.085),
    "machined": (4.51, -0.265),
    "cold_drawn": (4.51, -0.265),
    "hot_rolled": (57.7, -0.718),
    "as_forged": (272.0, -0.995),
}

# Factores de fiabilidad de Shigley (Tabla 6-5, CV = 8 %)
_RELIABILITY_FACTORS: dict[float, float] = {
    0.50: 1.000,
    0.90: 0.897,
    0.95: 0.868,
    0.99: 0.814,
    0.999: 0.753,
    0.9999: 0.702,
}

_NON_FERROUS_HINTS = ("al", "alum", "ti", "titan", "cu", "bron", "laton", "brass", "mag", "cast", "fundi")


@dataclass(frozen=True)
class MarinFactors:
    """Factores modificadores del límite de fatiga (Shigley) y entalla Kf.

    El límite efectivo se calcula como:
        Se = Se' · (ka · kb · kc · kd · ke) / kf
    """

    ka: float = 1.0  # acabado superficial
    kb: float = 1.0  # tamaño
    kc: float = 1.0  # tipo de carga
    kd: float = 1.0  # temperatura
    ke: float = 1.0  # fiabilidad
    kf: float = 1.0  # factor de concentración de tensiones a fatiga (≥ 1)

    def __post_init__(self) -> None:
        for name in ("ka", "kb", "kc", "kd", "ke"):
            val = getattr(self, name)
            if not np.isfinite(val) or val <= 0:
                raise ValueError(f"El factor de Marin '{name}' debe ser positivo y finito (recibido {val}).")
        if not np.isfinite(self.kf) or self.kf < 1.0:
            raise ValueError(f"El factor de entalla kf debe ser ≥ 1.0 (recibido {self.kf}).")

    @property
    def total(self) -> float:
        return (self.ka * self.kb * self.kc * self.kd * self.ke) / self.kf

    @staticmethod
    def surface_factor(finish: str, sut: float) -> float:
        """Factor de acabado superficial ka (Shigley, Tabla 6-2, Sut en MPa)."""
        key = finish.strip().lower()
        if key not in _SURFACE_FINISH_COEFFS:
            raise ValueError(f"Acabado desconocido '{finish}'. Válidos: {tuple(_SURFACE_FINISH_COEFFS)}")
        if sut <= 0:
            raise ValueError("Sut debe ser positivo.")
        a, b = _SURFACE_FINISH_COEFFS[key]
        return float(min(1.0, a * (sut**b)))

    @staticmethod
    def reliability_factor(reliability: float) -> float:
        """Factor de fiabilidad ke (Shigley, Tabla 6-5)."""
        if reliability in _RELIABILITY_FACTORS:
            return _RELIABILITY_FACTORS[reliability]
        if not (0.50 <= reliability < 1.0):
            raise ValueError("La fiabilidad debe estar en [0.50, 1.0).")
        from scipy.stats import norm

        z = float(norm.ppf(reliability))
        return float(max(0.0, 1.0 - 0.08 * z))


def default_fkm_mean_stress_sensitivity(sut: float) -> float:
    """Sensibilidad a tensión media M para aceros forjados (FKM Tabla 4.4.1)."""
    return float(np.clip(0.00035 * sut - 0.1, 0.05, 0.50))


def _signed_von_mises_with_flag(rs: ResultSet, sign_from: str = "principal") -> tuple[np.ndarray, bool]:
    if "von_mises" not in rs.data:
        if any(c in rs.data.columns for c in TENSOR_COMPONENTS):
            comps = {c: rs.data[c].to_numpy(float) if c in rs.data else np.zeros(len(rs)) for c in TENSOR_COMPONENTS}
            vm = von_mises_from_components(**comps)
        else:
            raise ValueError("Falta 'von_mises' o las componentes del tensor de tensiones.")
    else:
        vm = rs.data["von_mises"].to_numpy(float)

    unsigned_fallback = False
    if sign_from == "principal" and rs.has("s1", "s3"):
        s1, s3 = rs.data["s1"].to_numpy(float), rs.data["s3"].to_numpy(float)
        sign = np.where(np.abs(s1) >= np.abs(s3), np.sign(s1), np.sign(s3))
    elif sign_from == "trace" and any(c in rs.data.columns for c in ("sxx", "syy", "szz")):
        trace = sum(rs.data[c].to_numpy(float) for c in ("sxx", "syy", "szz") if c in rs.data.columns)
        sign = np.sign(trace)
    elif rs.has("pressure"):
        sign = np.sign(rs.data["pressure"].to_numpy(float))
    elif any(c in rs.data.columns for c in ("sxx", "syy", "szz")):
        trace = sum(rs.data[c].to_numpy(float) for c in ("sxx", "syy", "szz") if c in rs.data.columns)
        sign = np.sign(trace)
    else:
        sign = np.ones_like(vm)
        unsigned_fallback = True

    sign = np.where(sign == 0, 1.0, sign)
    return vm * sign, unsigned_fallback


def signed_von_mises(rs: ResultSet, sign_from: str = "principal") -> np.ndarray:
    """Tensión de von Mises con signo (principal dominante, traza o hidrostática)."""
    values, _ = _signed_von_mises_with_flag(rs, sign_from=sign_from)
    return values


def _extract_tensor(df: pd.DataFrame) -> dict[str, np.ndarray]:
    n = len(df)
    return {c: df[c].to_numpy(float) if c in df.columns else np.zeros(n, dtype=float) for c in TENSOR_COMPONENTS}


def _has_consistent_tensor(df: pd.DataFrame) -> bool:
    """Comprueba si el DataFrame contiene componentes tensoriales consistentes con von_mises."""
    present = [c for c in TENSOR_COMPONENTS if c in df.columns]
    if not present:
        return False
    if "von_mises" not in df.columns:
        return True
    comps = _extract_tensor(df)
    vm_calc = von_mises_from_components(**comps)
    vm_given = df["von_mises"].to_numpy(float)
    valid = np.isfinite(vm_calc) & np.isfinite(vm_given)
    if not np.any(valid):
        return False
    return bool(np.allclose(vm_calc[valid], vm_given[valid], rtol=2e-2, atol=1e-2))


def fatigue_factor(
    sa,
    sm,
    se: float,
    sut: float,
    sy: float | None,
    criterion: str = "goodman",
    mean_stress_sensitivity: float | None = None,
) -> np.ndarray:
    """Coeficiente de seguridad a fatiga (vida infinita) según el criterio de tensión media.

    Preserva valores ``NaN`` (nunca los convierte en ``+inf``) y trata de forma
    exacta y numéricamente estable los límites degenerados (σ_a = 0 ó σ_m = 0).
    """
    if criterion not in MEAN_STRESS_CRITERIA:
        raise ValueError(f"Criterio desconocido '{criterion}'. Válidos: {MEAN_STRESS_CRITERIA}")
    if se <= 0 or sut <= 0:
        raise ValueError("Se y Sut deben ser estrictamente positivos.")
    if criterion in ("soderberg", "asme_elliptic") and (sy is None or sy <= 0):
        raise ValueError(f"El criterio '{criterion}' necesita Sy > 0.")

    sa_arr, sm_arr = np.broadcast_arrays(np.asarray(sa, dtype=float), np.asarray(sm, dtype=float))
    n = np.full(sa_arr.shape, np.nan, dtype=float)

    valid = np.isfinite(sa_arr) & np.isfinite(sm_arr) & (sa_arr >= 0.0)
    comp = valid & (sm_arr < 0.0)
    tens = valid & (sm_arr >= 0.0)

    with np.errstate(divide="ignore", invalid="ignore"):
        # Compresión media: conservador n = Se / σ_a
        n[comp] = np.where(sa_arr[comp] > 0.0, se / sa_arr[comp], np.inf)

        a = sa_arr[tens]
        m = sm_arr[tens]
        if criterion == "goodman":
            denom = a / se + m / sut
            n[tens] = np.where(denom > 0.0, 1.0 / denom, np.inf)
        elif criterion == "soderberg":
            denom = a / se + m / sy
            n[tens] = np.where(denom > 0.0, 1.0 / denom, np.inf)
        elif criterion == "gerber":
            # Raíz positiva de (m/Sut)^2 * n^2 + (a/Se) * n - 1 = 0
            # Forma libre de cancelación y exacta para a = 0 (n = Sut/m) o m = 0 (n = Se/a)
            b_term = a / se
            a_term = (m / sut) ** 2
            denom = b_term + np.sqrt(b_term**2 + 4.0 * a_term)
            n[tens] = np.where(denom > 0.0, 2.0 / denom, np.inf)
        elif criterion == "asme_elliptic":
            denom = np.sqrt((a / se) ** 2 + (m / sy) ** 2)
            n[tens] = np.where(denom > 0.0, 1.0 / denom, np.inf)
        elif criterion == "fkm":
            M = (
                default_fkm_mean_stress_sensitivity(sut)
                if mean_stress_sensitivity is None
                else float(mean_stress_sensitivity)
            )
            if M < 0:
                raise ValueError("La sensibilidad a tensión media M debe ser ≥ 0.")
            denom = (a + M * m) / se
            n[tens] = np.where(denom > 0.0, 1.0 / denom, np.inf)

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
    method: str = "signed_vm"
    min_sf_langer: float | None = None
    id_min_langer: object = None
    marin_factor: float = 1.0

    @property
    def governing_sf(self) -> float:
        """Menor coeficiente entre fatiga y plastificación en primer ciclo (Langer)."""
        if self.min_sf_langer is None or np.isnan(self.min_sf_langer):
            return self.min_sf
        return min(self.min_sf, self.min_sf_langer)


def _align_states(rs_max: ResultSet, rs_min: ResultSet, warnings: list[str]) -> tuple[pd.DataFrame, pd.DataFrame, np.ndarray]:
    if rs_max.is_multistep:
        warnings.append("El caso máximo tiene varios pasos; se utiliza el último paso.")
        rs_max = rs_max.last_step()
    if rs_min.is_multistep:
        warnings.append("El caso mínimo tiene varios pasos; se utiliza el último paso.")
        rs_min = rs_min.last_step()

    df_a, df_b = rs_max.data, rs_min.data
    if "id" in df_a.columns and "id" in df_b.columns:
        if df_a["id"].duplicated().any() or df_b["id"].duplicated().any():
            raise ValueError(
                "Se detectaron identificadores 'id' duplicados (p. ej. múltiples capas shell o pasos). "
                "Filtre primero por capa/entidad única antes de evaluar fatiga."
            )
        a = df_a.set_index("id")
        b = df_b.set_index("id")
        common = a.index.intersection(b.index)
        if len(common) == 0:
            raise ValueError("Los estados máximo y mínimo no comparten ningún 'id' común.")
        if len(common) < 0.95 * max(len(a), len(b)):
            warnings.append(
                f"Los dos casos no comparten todos los nodos ({len(common)} comunes de "
                f"{len(a)} y {len(b)}); se evalúan solo los comunes."
            )
        return a.loc[common].reset_index(), b.loc[common].reset_index(), common.to_numpy()

    if len(df_a) != len(df_b):
        raise ValueError(
            "Los estados máximo y mínimo no tienen columna 'id' y su número de filas difiere "
            f"({len(df_a)} frente a {len(df_b)})."
        )
    if rs_max.has_coords and rs_min.has_coords:
        if not np.allclose(rs_max.coords, rs_min.coords, atol=1e-3, rtol=1e-4, equal_nan=True):
            warnings.append(
                "Alineación posicional sin columna 'id': las coordenadas de ambos casos difieren; "
                "verifique que el orden de nodos sea idéntico."
            )
    ids = np.arange(len(df_a))
    return df_a.reset_index(drop=True), df_b.reset_index(drop=True), ids


def evaluate_fatigue(
    rs_max: ResultSet,
    rs_min: ResultSet | None,
    material: Material,
    criterion: str = "goodman",
    load_ratio: float | None = None,
    *,
    marin: MarinFactors | None = None,
    mean_stress_method: str = "signed_vm",
    mean_stress_sensitivity: float | None = None,
) -> FatigueResult:
    """Coeficiente de seguridad a fatiga por nodo.

    Parameters
    ----------
    rs_max, rs_min:
        Estados de carga máximo y mínimo. Si ``rs_min`` es None se usa
        ``load_ratio`` R = σ_min/σ_max (p. ej. R = 0 pulsante, R = −1 alternante
        pura) sobre un único caso lineal.
    material:
        Material con al menos ``ultimate_strength``.
    criterion:
        Criterio de tensión media (``goodman``, ``gerber``, ``soderberg``,
        ``asme_elliptic``, ``fkm``).
    marin:
        Factores modificadores de Marin y factor de entalla Kf opcionales.
    mean_stress_method:
        Cálculo de σ_m en modo tensorial: ``"signed_vm"`` (por defecto) o ``"sines"``.
    mean_stress_sensitivity:
        Sensibilidad a tensión media M para ``criterion="fkm"``.
    """
    if mean_stress_method not in MEAN_STRESS_METHODS:
        raise ValueError(f"Método de tensión media desconocido '{mean_stress_method}'. Válidos: {MEAN_STRESS_METHODS}")

    warnings: list[str] = []
    if material.ultimate_strength is None or material.ultimate_strength <= 0:
        raise ValueError("La fatiga necesita Sut > 0.")
    sut, sy = float(material.ultimate_strength), material.yield_strength

    se_base = material.endurance_limit
    se_estimated = False
    if se_base is None:
        se_base = min(0.5 * sut, 700.0)
        se_estimated = True
        mat_name = (getattr(material, "name", "") or "").lower()
        non_ferrous = (not getattr(material, "ductile", True)) or any(h in mat_name for h in _NON_FERROUS_HINTS)
        if non_ferrous:
            warnings.append(
                f"Se' estimado con la regla de aceros (0,5·Sut = {se_base:.0f} MPa), pero el material "
                "parece no ferroso o frágil (aluminio/titanio/fundición no siguen 0,5·Sut). "
                "Defina explícitamente endurance_limit."
            )
        if marin is None:
            warnings.append(
                f"Se estimado como 0,5·Sut = {se_base:.0f} MPa SIN factores de Marin (superficie, tamaño, "
                "carga, temperatura, fiabilidad). El resultado real puede ser muy inferior."
            )
    else:
        se_base = float(se_base)

    marin_total = marin.total if marin is not None else 1.0
    se = se_base * marin_total

    if rs_min is not None:
        df_max, df_min, ids = _align_states(rs_max, rs_min, warnings)
        use_tensor = _has_consistent_tensor(df_max) and _has_consistent_tensor(df_min)
        if use_tensor:
            method = f"tensor_{mean_stress_method}"
            c_max = _extract_tensor(df_max)
            c_min = _extract_tensor(df_min)
            c_diff = {c: c_max[c] - c_min[c] for c in TENSOR_COMPONENTS}
            c_mean = {c: 0.5 * (c_max[c] + c_min[c]) for c in TENSOR_COMPONENTS}

            sa = 0.5 * von_mises_from_components(**c_diff)
            trace_m = c_mean["sxx"] + c_mean["syy"] + c_mean["szz"]
            if mean_stress_method == "sines":
                sm = trace_m
            else:
                vm_m = von_mises_from_components(**c_mean)
                sign_m = np.where(trace_m < -1e-12, -1.0, 1.0)
                sm = np.where(vm_m == 0.0, 0.0, vm_m * sign_m)

            vm_max = von_mises_from_components(**c_max)
            vm_min = von_mises_from_components(**c_min)
            vm_peak = np.maximum(vm_max, vm_min)
        else:
            method = "signed_vm"
            if any(c in df_max.columns for c in TENSOR_COMPONENTS) or any(c in df_min.columns for c in TENSOR_COMPONENTS):
                warnings.append(
                    "Las componentes tensoriales son incompletas o inconsistentes con von_mises; "
                    "se usa von Mises con signo (solo válido para cargas proporcionales sin inversión de cortante puro)."
                )
            else:
                warnings.append(
                    "Sin componentes tensoriales: se emplea von Mises con signo (solo válido para cargas "
                    "proporcionales; en cortante puro alternante o cargas no proporcionales puede subestimar σ_a)."
                )
            rs_a_aligned = rs_max.with_data(df_max)
            rs_b_aligned = rs_min.with_data(df_min)
            s_max, fb_a = _signed_von_mises_with_flag(rs_a_aligned)
            s_min, fb_b = _signed_von_mises_with_flag(rs_b_aligned)
            if fb_a or fb_b:
                warnings.append(
                    "No se encontraron tensiones principales ni hidrostática para determinar el signo de von Mises; "
                    "se asumió signo positivo en todos los nodos."
                )
            sa = np.abs(s_max - s_min) / 2.0
            sm = (s_max + s_min) / 2.0
            vm_peak = np.maximum(np.abs(s_max), np.abs(s_min))
    else:
        if load_ratio is None or not np.isfinite(load_ratio):
            raise ValueError("Indique el caso mínimo o una relación de carga R finita.")
        if rs_max.is_multistep:
            warnings.append("El caso de carga tiene varios pasos; se utiliza el último paso.")
            rs_max = rs_max.last_step()
        df_max = rs_max.data
        ids = df_max["id"].to_numpy() if "id" in df_max.columns else np.arange(len(df_max))

        if _has_consistent_tensor(df_max):
            method = f"proportional_tensor_{mean_stress_method}"
            c_max = _extract_tensor(df_max)
            vm_max = von_mises_from_components(**c_max)
            sa = 0.5 * abs(1.0 - load_ratio) * vm_max
            trace_max = c_max["sxx"] + c_max["syy"] + c_max["szz"]
            if mean_stress_method == "sines":
                sm = 0.5 * (1.0 + load_ratio) * trace_max
            else:
                sign_max = np.where(trace_max < -1e-12, -1.0, 1.0)
                s_max = np.where(vm_max == 0.0, 0.0, vm_max * sign_max)
                sm = 0.5 * (1.0 + load_ratio) * s_max
        else:
            method = "proportional_signed_vm"
            s_max, fb = _signed_von_mises_with_flag(rs_max)
            if fb:
                warnings.append(
                    "No se encontraron tensiones principales ni hidrostática para determinar el signo de von Mises; "
                    "se asumió signo positivo en todos los nodos."
                )
            vm_max = np.abs(s_max)
            sa = 0.5 * abs(1.0 - load_ratio) * vm_max
            sm = 0.5 * (1.0 + load_ratio) * s_max
        vm_peak = max(1.0, abs(load_ratio)) * vm_max

    n = fatigue_factor(
        sa,
        sm,
        se,
        sut,
        sy,
        criterion=criterion,
        mean_stress_sensitivity=mean_stress_sensitivity,
    )

    n_nan = int(np.sum(np.isnan(n)))
    if n_nan == len(n):
        raise ValueError("No hay nodos válidos para evaluar fatiga (todos los valores son NaN).")
    if n_nan > 0:
        warnings.append(f"Se detectaron {n_nan} nodo(s) con datos NaN/inválidos en el cálculo de fatiga.")

    i = int(np.nanargmin(n))
    table = pd.DataFrame({"id": ids, "sigma_a": sa, "sigma_m": sm, "sf_fatigue": n})

    min_sf_langer: float | None = None
    id_min_langer: object = None
    if sy is not None and sy > 0:
        with np.errstate(divide="ignore", invalid="ignore"):
            sf_langer = np.where(
                np.isnan(vm_peak),
                np.nan,
                np.where(vm_peak > 0.0, sy / vm_peak, np.inf),
            )
        table["sf_langer"] = sf_langer
        if not np.all(np.isnan(sf_langer)):
            j = int(np.nanargmin(sf_langer))
            min_sf_langer = float(sf_langer[j])
            id_min_langer = ids[j]
            if min_sf_langer < 1.0:
                warnings.append(
                    f"Plastificación en primer ciclo (Langer): CS_y = {min_sf_langer:.2f} < 1,0 en id {id_min_langer}. "
                    "La hipótesis de fatiga elástica (alto nº de ciclos) no es válida allí."
                )
            elif min_sf_langer < float(n[i]):
                warnings.append(
                    f"La plastificación estática (Langer, CS_y = {min_sf_langer:.2f}) es más restrictiva que "
                    f"el criterio de fatiga (CS_f = {float(n[i]):.2f})."
                )

    return FatigueResult(
        criterion=criterion,
        se=se,
        se_estimated=se_estimated,
        min_sf=float(n[i]),
        id_min=ids[i],
        sa_at_min=float(sa[i]),
        sm_at_min=float(sm[i]),
        table=table,
        warnings=warnings,
        method=method,
        min_sf_langer=min_sf_langer,
        id_min_langer=id_min_langer,
        marin_factor=marin_total,
    )


# --------------------------------------------------------------------------
# Conteo de ciclos Rainflow (ASTM E1049-85) y daño acumulado Palmgren-Miner
# --------------------------------------------------------------------------
def _extract_reversals(series: np.ndarray) -> np.ndarray:
    """Extrae los puntos de inversión (picos y valles) manteniendo extremos."""
    arr = np.asarray(series, dtype=float)
    if arr.ndim != 1:
        raise ValueError("La historia de carga debe ser un vector 1D.")
    if not np.all(np.isfinite(arr)):
        raise ValueError("La historia de carga contiene valores NaN o infinitos.")
    if arr.size < 2:
        return arr.copy()

    # Eliminar duplicados consecutivos
    dedup = [arr[0]]
    for val in arr[1:]:
        if val != dedup[-1]:
            dedup.append(val)
    if len(dedup) <= 2:
        return np.asarray(dedup, dtype=float)

    reversals = [dedup[0]]
    for k in range(1, len(dedup) - 1):
        d1 = dedup[k] - dedup[k - 1]
        d2 = dedup[k + 1] - dedup[k]
        if d1 * d2 < 0:
            reversals.append(dedup[k])
    reversals.append(dedup[-1])
    return np.asarray(reversals, dtype=float)


def rainflow_count(series) -> pd.DataFrame:
    """Conteo de ciclos Rainflow según ASTM E1049-85 (Sección 5.4.4).

    Parameters
    ----------
    series:
        Secuencia temporal 1D de tensiones [MPa] (no necesita prefiltrado de picos).

    Returns
    -------
    DataFrame con columnas ``range``, ``amplitude``, ``mean`` y ``cycles`` (0.5 ó 1.0).
    """
    reversals = _extract_reversals(np.asarray(series, dtype=float))
    if reversals.size < 2:
        return pd.DataFrame(columns=["range", "amplitude", "mean", "cycles"])

    points: list[float] = []
    rows: list[dict[str, float]] = []

    for x in reversals:
        points.append(float(x))
        while len(points) >= 3:
            rng_x = abs(points[-1] - points[-2])
            rng_y = abs(points[-2] - points[-3])
            if rng_x < rng_y:
                break
            mean_y = 0.5 * (points[-3] + points[-2])
            if len(points) == 3:
                rows.append({"range": rng_y, "amplitude": 0.5 * rng_y, "mean": mean_y, "cycles": 0.5})
                points.pop(0)
            else:
                rows.append({"range": rng_y, "amplitude": 0.5 * rng_y, "mean": mean_y, "cycles": 1.0})
                points.pop(-2)
                points.pop(-2)

    for k in range(len(points) - 1):
        rng = abs(points[k + 1] - points[k])
        mean = 0.5 * (points[k] + points[k + 1])
        rows.append({"range": rng, "amplitude": 0.5 * rng, "mean": mean, "cycles": 0.5})

    return pd.DataFrame(rows, columns=["range", "amplitude", "mean", "cycles"])


@dataclass
class MinerResult:
    damage: float
    life_blocks: float
    slope_m: float
    table: pd.DataFrame = field(repr=False)
    warnings: list[str] = field(default_factory=list)


def _equivalent_reversed_amplitude(
    sa: np.ndarray,
    sm: np.ndarray,
    sut: float,
    sy: float | None,
    criterion: str,
    mean_stress_sensitivity: float | None,
) -> np.ndarray:
    """Convierte cada par (σ_a, σ_m) a amplitud equivalente alternante pura (R = −1)."""
    sa_eq = np.array(sa, dtype=float, copy=True)
    tens = sm > 0.0
    m = sm[tens]
    a = sa[tens]

    with np.errstate(divide="ignore", invalid="ignore"):
        if criterion == "goodman":
            ratio = m / sut
            sa_eq[tens] = np.where(ratio < 1.0, a / (1.0 - ratio), np.inf)
        elif criterion == "soderberg":
            if sy is None or sy <= 0:
                raise ValueError("Soderberg necesita Sy > 0.")
            ratio = m / sy
            sa_eq[tens] = np.where(ratio < 1.0, a / (1.0 - ratio), np.inf)
        elif criterion == "gerber":
            ratio = (m / sut) ** 2
            sa_eq[tens] = np.where(ratio < 1.0, a / (1.0 - ratio), np.inf)
        elif criterion == "asme_elliptic":
            if sy is None or sy <= 0:
                raise ValueError("ASME elíptico necesita Sy > 0.")
            ratio = (m / sy) ** 2
            sa_eq[tens] = np.where(ratio < 1.0, a / np.sqrt(1.0 - ratio), np.inf)
        elif criterion == "fkm":
            M = (
                default_fkm_mean_stress_sensitivity(sut)
                if mean_stress_sensitivity is None
                else float(mean_stress_sensitivity)
            )
            sa_eq[tens] = a + M * m
        else:
            raise ValueError(f"Criterio desconocido '{criterion}'. Válidos: {MEAN_STRESS_CRITERIA}")
    return sa_eq


def miner_damage(
    cycles: pd.DataFrame,
    se: float,
    sut: float,
    sy: float | None = None,
    *,
    criterion: str = "goodman",
    slope_m: float | None = None,
    n_knee: float = 1e6,
    f_fraction: float = 0.9,
    haibach: bool = False,
    mean_stress_sensitivity: float | None = None,
) -> MinerResult:
    """Daño acumulado de Palmgren-Miner D = Σ (n_i / N_i) a partir de ciclos Rainflow.

    Si ``slope_m`` no se proporciona, se calibra la curva de Basquin entre
    ``(1e3, f_fraction * Sut)`` y ``(n_knee, Se)``. Si ``haibach=True``, bajo el
    límite ``Se`` se aplica la pendiente modificada ``2·m − 1`` (FKM / EN 1993-1-9)
    en lugar de límite horizontal infinito.
    """
    if se <= 0 or sut <= 0 or n_knee <= 1e3:
        raise ValueError("Se > 0, Sut > 0 y n_knee > 10^3 son obligatorios.")
    if not {"amplitude", "mean", "cycles"}.issubset(cycles.columns):
        raise ValueError("La tabla de ciclos debe incluir 'amplitude', 'mean' y 'cycles'.")

    warnings: list[str] = []
    if slope_m is None:
        s_1e3 = f_fraction * sut
        if s_1e3 <= se:
            raise ValueError("f_fraction * Sut debe ser mayor que Se para calibrar la pendiente de Basquin.")
        slope_m = float(np.log10(n_knee / 1e3) / np.log10(s_1e3 / se))
    elif slope_m <= 0:
        raise ValueError("La pendiente S-N slope_m debe ser positiva.")

    df = cycles.copy().reset_index(drop=True)
    if df.empty:
        df["sigma_a_eq"] = pd.Series(dtype=float)
        df["N_allow"] = pd.Series(dtype=float)
        df["damage"] = pd.Series(dtype=float)
        return MinerResult(0.0, np.inf, float(slope_m), df, warnings)

    sa = df["amplitude"].to_numpy(float)
    sm = df["mean"].to_numpy(float)
    ni = df["cycles"].to_numpy(float)
    sa_eq = _equivalent_reversed_amplitude(sa, sm, sut, sy, criterion, mean_stress_sensitivity)

    n_allow = np.full_like(sa_eq, np.inf, dtype=float)
    above = sa_eq >= se
    below = (sa_eq > 0.0) & (sa_eq < se)

    with np.errstate(divide="ignore", invalid="ignore", over="ignore"):
        n_allow[above] = np.where(np.isinf(sa_eq[above]), 0.0, n_knee * (se / sa_eq[above]) ** slope_m)
        if haibach:
            m_below = max(1.0, 2.0 * slope_m - 1.0)
            n_allow[below] = n_knee * (se / sa_eq[below]) ** m_below
        d_i = np.where(n_allow == 0.0, np.inf, np.where(np.isinf(n_allow), 0.0, ni / n_allow))

    if np.any(sa_eq > sut):
        warnings.append("Existen ciclos con amplitud equivalente superior a Sut (régimen de muy bajo nº de ciclos / rotura estática).")

    df["sigma_a_eq"] = sa_eq
    df["N_allow"] = n_allow
    df["damage"] = d_i
    total_damage = float(np.sum(d_i))
    life_blocks = float(1.0 / total_damage) if total_damage > 0.0 else np.inf
    return MinerResult(total_damage, life_blocks, float(slope_m), df, warnings)