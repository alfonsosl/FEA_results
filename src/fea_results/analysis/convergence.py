"""Estudio de convergencia de malla: extrapolación de Richardson, GCI y ajuste LSQ.

Implementa el procedimiento de Celik et al. (2008) / **ASME V&V 20** y el ajuste
por mínimos cuadrados de **Eça & Hoekstra (2014)** para ≥ 4 mallas.

Con tres mallas (1 = fina, 2 = media, 3 = gruesa) de tamaño característico
h1 < h2 < h3 y valores φ1, φ2, φ3:

* r21 = h2/h1, r32 = h3/h2  (ASME V&V 20 recomienda r ≥ 1,3)
* ε21 = φ2 − φ1, ε32 = φ3 − φ2, s = sign(ε32/ε21)
* Para comportamiento monótono (s > 0), existe convergencia (p > 0) **si y solo si**:
      ε32 / ε21 > ln(r32) / ln(r21)
  Si se incumple, la serie diverge (p ≤ 0, indicio de singularidad).
* El orden observado p se resuelve con precisión de máquina en espacio
  logarítmico mediante ``scipy.optimize.brentq`` (sin desbordamientos ni
  ocultación de signo).
* Control del rango asintótico: se comprueba GCI_23 / (r21^p · GCI_12) ≈ 1
  y se acota la superconvergencia elevando Fs a 3,0 si p es atípico o se
  desvía del orden formal del elemento (Oberkampf & Roy / ASME V&V 20).
"""

from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np
import pandas as pd
from scipy.optimize import brentq, minimize_scalar

from fea_results.model import ResultSet

CONVERGENCE_METHODS = ("celik", "least_squares")


@dataclass
class ConvergenceResult:
    h: list[float]
    values: list[float]
    table: pd.DataFrame
    order: float | None = None
    extrapolated: float | None = None
    gci_fine: float | None = None
    gci_medium: float | None = None
    asymptotic_ratio: float | None = None
    oscillatory: bool = False
    diverging: bool = False
    status: str = "unknown"  # "converged" | "not_converged" | "diverging" | "oscillatory" | "insufficient"
    message: str = ""
    effective_order: float | None = None
    safety_factor: float | None = None
    in_asymptotic_range: bool | None = None
    warnings: list[str] = field(default_factory=list)
    method: str = "celik"
    refinement_ratios: tuple[float, ...] = ()


def h_from_nodes(n_nodes: list[int] | np.ndarray, dim: int = 3) -> np.ndarray:
    """Tamaño característico relativo a partir del nº de nodos: h = N^(−1/d)."""
    arr = np.asarray(n_nodes, dtype=float)
    if dim not in (1, 2, 3):
        raise ValueError(f"La dimensión debe ser 1, 2 o 3 (recibido {dim}).")
    if arr.size == 0 or not np.all(np.isfinite(arr)) or np.any(arr <= 0):
        raise ValueError("El número de nodos debe ser finito y estrictamente positivo.")
    return arr ** (-1.0 / dim)


def _log_monotone_ratio(p: float, ln_r32: float, ln_r21: float) -> float:
    """Evalúa ln[(r21^p · (r32^p − 1)) / (r21^p − 1)] de forma estable para todo p ∈ ℝ."""
    if abs(p) < 1e-12:
        return float(np.log(ln_r32 / ln_r21) + 0.5 * p * (ln_r32 + ln_r21))
    if p > 0.0:
        x32 = ln_r32 * p
        x21 = ln_r21 * p
        t32 = np.log(-np.expm1(-x32)) if x32 < 700.0 else 0.0
        t21 = np.log(-np.expm1(-x21)) if x21 < 700.0 else 0.0
        return float(x32 + t32 - t21)
    q = -p
    x32 = ln_r32 * q
    x21 = ln_r21 * q
    t32 = np.log(-np.expm1(-x32)) if x32 < 700.0 else 0.0
    t21 = np.log(-np.expm1(-x21)) if x21 < 700.0 else 0.0
    return float(-x21 + t32 - t21)


def _log_oscillatory_ratio(p: float, ln_r32: float, ln_r21: float) -> float:
    """Evalúa ln[r21^p · (r32^p + 1) / (r21^p + 1)] de forma estable para todo p ∈ ℝ."""
    x32 = ln_r32 * p
    x21 = ln_r21 * p
    return float(x21 + np.logaddexp(0.0, x32) - np.logaddexp(0.0, x21))


def observed_order(
    h: tuple[float, float, float],
    phi: tuple[float, float, float],
    max_iter: int = 200,
    tol: float = 1e-10,
) -> tuple[float, float]:
    """Orden observado p y signo s (resolución exacta con ``brentq`` en espacio logarítmico).

    ``h`` y ``phi`` deben ordenarse de malla fina a gruesa (h1 < h2 < h3).
    Devuelve ``p > 0`` si la serie converge y ``p ≤ 0`` si diverge (sin ocultar
    el signo mediante valor absoluto).
    """
    h1, h2, h3 = (float(x) for x in h)
    f1, f2, f3 = (float(x) for x in phi)
    if not (0.0 < h1 < h2 < h3):
        raise ValueError("Los tamaños de malla deben ser estrictamente positivos y crecientes (h1 < h2 < h3).")

    ln_r21 = float(np.log(h2 / h1))
    ln_r32 = float(np.log(h3 / h2))
    e21, e32 = f2 - f1, f3 - f2
    if e21 == 0.0 or e32 == 0.0:
        return float("nan"), 1.0

    ratio = e32 / e21
    s = float(np.sign(ratio))
    target = float(np.log(abs(ratio)))

    if s > 0.0:
        f_eval = lambda p: _log_monotone_ratio(p, ln_r32, ln_r21) - target
        f0 = float(np.log(ln_r32 / ln_r21) - target)
    else:
        f_eval = lambda p: _log_oscillatory_ratio(p, ln_r32, ln_r21) - target
        f0 = -target

    if abs(f0) <= tol:
        return 0.0, s

    # Ambas funciones son estrictamente crecientes en todo ℝ
    if f0 < 0.0:
        lo, hi = 0.0, 1.0
        while f_eval(hi) < 0.0 and hi < 1e6:
            hi *= 2.0
        if f_eval(hi) < 0.0:
            return float("inf"), s
    else:
        lo, hi = -1.0, 0.0
        while f_eval(lo) > 0.0 and lo > -1e6:
            lo *= 2.0
        if f_eval(lo) > 0.0:
            return float("-inf"), s

    p_root = float(brentq(f_eval, lo, hi, xtol=tol, rtol=tol, maxiter=max_iter))
    return p_root, s


def _safe_rel_diff(num: float, denom: float, ref_scale: float) -> float:
    """Error relativo protegido frente a denominadores nulos."""
    if abs(denom) > 1e-12 * max(ref_scale, 1.0):
        return abs(num / denom)
    if ref_scale > 0.0:
        return abs(num / ref_scale)
    return 0.0


def _build_table(h_arr: np.ndarray, v_arr: np.ndarray) -> pd.DataFrame:
    table = pd.DataFrame({"h": h_arr, "valor": v_arr})
    ref = float(v_arr[0])
    if abs(ref) > 1e-12:
        table["dif. vs. malla más fina [%]"] = 100.0 * (v_arr - ref) / ref
    else:
        scale = float(np.max(np.abs(v_arr)))
        table["dif. vs. malla más fina [%]"] = (
            100.0 * (v_arr - ref) / scale if scale > 0.0 else np.zeros_like(v_arr)
        )
    return table


def _least_squares_fit(
    h_arr: np.ndarray,
    v_arr: np.ndarray,
    tolerance: float,
    formal_order: float | None,
    asymptotic_tol: float,
    min_refinement_ratio: float,
) -> ConvergenceResult:
    """Ajuste φ(h) = φ_0 + α·h^p por mínimos cuadrados (Eça & Hoekstra, 2014)."""
    table = _build_table(h_arr, v_arr)
    ratios = tuple(float(h_arr[i + 1] / h_arr[i]) for i in range(len(h_arr) - 1))
    warnings: list[str] = []
    if any(r < min_refinement_ratio for r in ratios):
        warnings.append(
            f"Alguna razón de refinamiento es inferior a {min_refinement_ratio:g} "
            f"(r = {', '.join(f'{r:.2f}' for r in ratios)}); ASME V&V 20 recomienda r ≥ 1,3."
        )

    res = ConvergenceResult(
        h=list(h_arr),
        values=list(v_arr),
        table=table,
        warnings=warnings,
        method="least_squares",
        refinement_ratios=ratios,
    )

    diffs = np.diff(v_arr)
    if np.all(diffs == 0.0):
        res.status = "converged"
        res.extrapolated = float(v_arr[0])
        res.gci_fine = 0.0
        res.in_asymptotic_range = True
        res.message = "Todas las mallas devuelven el mismo valor."
        return res

    # Comprobar si la serie es oscilatoria o divergente en las 3 mallas más finas
    p3, s3 = observed_order((h_arr[0], h_arr[1], h_arr[2]), (v_arr[0], v_arr[1], v_arr[2]))
    res.oscillatory = s3 < 0.0
    if s3 > 0.0 and np.isfinite(p3) and p3 <= 0.0:
        res.order = p3
        res.diverging = True
        res.status = "diverging"
        res.in_asymptotic_range = False
        res.message = (
            f"Las mallas más finas divergen (orden observado p = {p3:.2f} ≤ 0). Indicio de singularidad "
            "o falta de resolución extrema: el ajuste asintótico no es válido."
        )
        return res

    h_norm = h_arr / h_arr[0]
    weights = 1.0 / h_norm  # ponderación estándar de Eça & Hoekstra (mayor peso a mallas finas)

    def _fit_given_p(p: float) -> tuple[float, float, float]:
        x = h_norm**p
        design = np.column_stack([np.ones_like(x), x])
        w_sqrt = np.sqrt(weights)
        coef, *_ = np.linalg.lstsq(design * w_sqrt[:, None], v_arr * w_sqrt, rcond=None)
        pred = design @ coef
        sse = float(np.sum(weights * (v_arr - pred) ** 2))
        return float(coef[0]), float(coef[1]), sse

    p_upper = max(6.0, 2.0 * formal_order) if formal_order is not None else 6.0
    opt = minimize_scalar(lambda p: _fit_given_p(p)[2], bounds=(0.05, p_upper), method="bounded")
    p_fit = float(opt.x)
    phi0, alpha, _ = _fit_given_p(p_fit)
    pred = phi0 + alpha * (h_norm**p_fit)
    n = len(h_arr)
    dof = max(1, n - 3)
    u_s = float(np.sqrt(np.sum((v_arr - pred) ** 2) / dof))

    p_cap = formal_order if formal_order is not None else 4.0
    p_eff = min(p_fit, p_cap)
    atypical = (
        (p_fit < 0.5 or p_fit > p_cap)
        if formal_order is None
        else (abs(p_fit - formal_order) / formal_order > 0.30 or p_fit < 0.5)
    )
    fs = 3.0 if (atypical or res.oscillatory) else 1.25
    if p_eff != p_fit:
        phi0_eff, alpha_eff, _ = _fit_given_p(p_eff)
        warnings.append(
            f"Orden ajustado p = {p_fit:.2f} acotado a p_eff = {p_eff:.2f} con Fs = {fs:.2f} "
            "para evitar un GCI no conservador."
        )
    else:
        phi0_eff, alpha_eff = phi0, alpha

    ref_scale = float(np.max(np.abs(v_arr)))
    u_phi = fs * abs(v_arr[0] - phi0_eff) + u_s
    gci_fine = _safe_rel_diff(u_phi, float(v_arr[0]), ref_scale)

    r21 = float(h_arr[1] / h_arr[0])
    ea21 = _safe_rel_diff(float(v_arr[0] - v_arr[1]), float(v_arr[0]), ref_scale)
    ea32 = _safe_rel_diff(float(v_arr[1] - v_arr[2]), float(v_arr[1]), ref_scale)
    r32 = float(h_arr[2] / h_arr[1])
    gci_med = fs * ea32 / (r32**p_eff - 1.0)
    gci_12_std = fs * ea21 / (r21**p_eff - 1.0)
    asymp = gci_med / ((r21**p_eff) * gci_12_std) if gci_12_std > 0.0 else None

    in_asymp = (
        (asymp is not None and abs(asymp - 1.0) <= asymptotic_tol)
        and (not atypical)
        and (not res.oscillatory)
    )
    if asymp is not None and abs(asymp - 1.0) > asymptotic_tol:
        warnings.append(
            f"Razón asintótica = {asymp:.2f} fuera de [{1 - asymptotic_tol:.2f}, {1 + asymptotic_tol:.2f}]: "
            "posible falta de régimen asintótico."
        )

    res.order = p_fit
    res.effective_order = p_eff
    res.safety_factor = fs
    res.extrapolated = phi0_eff
    res.gci_fine = gci_fine
    res.gci_medium = gci_med
    res.asymptotic_ratio = asymp
    res.in_asymptotic_range = in_asymp
    res.table["ajuste LSQ"] = pred

    if res.oscillatory:
        res.status = "oscillatory"
        res.message = (
            f"Convergencia oscilatoria (ajuste LSQ sobre {n} mallas: p = {p_fit:.2f}, "
            f"incertidumbre relativa = {100 * gci_fine:.2f} %)."
        )
    elif gci_fine <= tolerance and in_asymp:
        res.status = "converged"
        res.message = (
            f"Convergido (LSQ {n} mallas): incertidumbre = {100 * gci_fine:.2f} % ≤ {100 * tolerance:.0f} %, "
            f"p = {p_fit:.2f}."
        )
    else:
        res.status = "not_converged"
        reason = (
            f"incertidumbre = {100 * gci_fine:.2f} % > {100 * tolerance:.0f} %"
            if gci_fine > tolerance
            else "fuera del rango asintótico fiable"
        )
        res.message = f"No convergido (LSQ {n} mallas): {reason} (p = {p_fit:.2f})."
    return res


def mesh_convergence(
    h: list[float],
    values: list[float],
    tolerance: float = 0.05,
    *,
    formal_order: float | None = None,
    asymptotic_tol: float = 0.15,
    min_refinement_ratio: float = 1.3,
    method: str = "celik",
) -> ConvergenceResult:
    """Analiza una serie de mallas (Celik / ASME V&V 20 o mínimos cuadrados LSQ).

    Parameters
    ----------
    h:
        Tamaño característico de elemento de cada malla (cualquier orden).
    values:
        Magnitud de interés en cada malla (p. ej. desplazamiento o σ_vm máx.).
    tolerance:
        GCI admisible (5 % por defecto) para dar el resultado por convergido.
    formal_order:
        Orden teórico del método/elemento (p. ej. 1 para tensiones de elementos
        lineales, 2 para desplazamientos lineales o tensiones cuadráticas).
        Permite estimación conservadora con 2 mallas (Fs = 3,0) y acota la
        superconvergencia en 3+ mallas.
    asymptotic_tol:
        Tolerancia alrededor de 1,0 para ``asymptotic_ratio`` (0,15 ⇒ [0,85; 1,15]).
    min_refinement_ratio:
        Razón de refinamiento mínima recomendada (ASME V&V 20: 1,3).
    method:
        ``"celik"`` (3 mallas más finas, por defecto) o ``"least_squares"``
        (Eça & Hoekstra sobre ≥ 4 mallas; con 3 mallas recurre a Celik).
    """
    if method not in CONVERGENCE_METHODS:
        raise ValueError(f"Método desconocido '{method}'. Válidos: {CONVERGENCE_METHODS}")
    if tolerance <= 0.0 or not np.isfinite(tolerance):
        raise ValueError("La tolerancia de GCI debe ser positiva y finita.")
    if formal_order is not None and (formal_order <= 0.0 or not np.isfinite(formal_order)):
        raise ValueError("formal_order debe ser positivo y finito.")

    h_arr = np.asarray(h, dtype=float)
    v_arr = np.asarray(values, dtype=float)
    if h_arr.ndim != 1 or v_arr.ndim != 1 or h_arr.size != v_arr.size or h_arr.size < 2:
        raise ValueError("Se necesitan al menos 2 mallas con el mismo nº de tamaños y valores.")
    if not (np.all(np.isfinite(h_arr)) and np.all(np.isfinite(v_arr))):
        raise ValueError("Los tamaños de malla y los valores deben ser finitos (sin NaN ni Inf).")
    if np.any(h_arr <= 0.0):
        raise ValueError("Todos los tamaños de malla h deben ser estrictamente positivos.")

    order_idx = np.argsort(h_arr)  # fina → gruesa
    h_arr, v_arr = h_arr[order_idx], v_arr[order_idx]
    if np.any(np.diff(h_arr) <= 0.0):
        raise ValueError("Todas las mallas deben tener tamaños característicos h distintos.")

    if method == "least_squares" and h_arr.size >= 4:
        return _least_squares_fit(
            h_arr, v_arr, tolerance, formal_order, asymptotic_tol, min_refinement_ratio
        )

    table = _build_table(h_arr, v_arr)
    ratios = tuple(float(h_arr[i + 1] / h_arr[i]) for i in range(len(h_arr) - 1))
    warnings: list[str] = []

    if h_arr.size == 2:
        r21 = float(h_arr[1] / h_arr[0])
        ref_scale = float(np.max(np.abs(v_arr)))
        ea = _safe_rel_diff(float(v_arr[0] - v_arr[1]), float(v_arr[0]), ref_scale)
        if r21 < min_refinement_ratio:
            warnings.append(
                f"Razón de refinamiento r21 = {r21:.2f} < {min_refinement_ratio:g} (ASME V&V 20 recomienda ≥ 1,3)."
            )
        res = ConvergenceResult(
            h=list(h_arr),
            values=list(v_arr),
            table=table,
            warnings=warnings,
            method="two_grid" if formal_order is not None else "celik",
            refinement_ratios=ratios,
        )
        if formal_order is None:
            res.status = "insufficient"
            res.message = (
                f"Con 2 mallas solo puede darse la variación relativa ({100 * ea:.2f} %). "
                "Se necesitan 3 mallas para estimar el orden observado y el GCI "
                "(o indicar formal_order para una estimación conservadora con Fs = 3,0)."
            )
            return res

        # Estimación conservadora con 2 mallas (Roache / ASME V&V 20, Fs = 3,0)
        fs = 3.0
        rp = r21**formal_order
        res.order = None
        res.effective_order = float(formal_order)
        res.safety_factor = fs
        res.extrapolated = float((rp * v_arr[0] - v_arr[1]) / (rp - 1.0))
        res.gci_fine = float(fs * ea / (rp - 1.0))
        res.in_asymptotic_range = None
        warnings.append(
            f"Estudio con solo 2 mallas: se asume orden formal p = {formal_order:g} con Fs = 3,0 "
            "(no es posible verificar el régimen asintótico ni descartar singularidades)."
        )
        if res.gci_fine <= tolerance:
            res.status = "converged"
            res.message = (
                f"Convergido (2 mallas, orden asumido p = {formal_order:g}, Fs = 3,0): "
                f"GCI = {100 * res.gci_fine:.2f} % ≤ {100 * tolerance:.0f} %. "
                "Añada una 3.ª malla para confirmar el orden observado."
            )
        else:
            res.status = "not_converged"
            res.message = (
                f"No convergido (2 mallas, p = {formal_order:g}, Fs = 3,0): "
                f"GCI = {100 * res.gci_fine:.2f} % > {100 * tolerance:.0f} %."
            )
        return res

    # 3+ mallas con Celik (se usan las tres más finas)
    if h_arr.size > 3:
        warnings.append(
            f"Se proporcionaron {h_arr.size} mallas; el método 'celik' utiliza las 3 más finas "
            "(use method='least_squares' para ajustar todas)."
        )

    (h1, h2, h3), (f1, f2, f3) = h_arr[:3], v_arr[:3]
    r21, r32 = float(h2 / h1), float(h3 / h2)
    if r21 < min_refinement_ratio or r32 < min_refinement_ratio:
        warnings.append(
            f"Razón de refinamiento baja (r21 = {r21:.2f}, r32 = {r32:.2f}); "
            f"ASME V&V 20 recomienda r ≥ {min_refinement_ratio:g}."
        )

    res = ConvergenceResult(
        h=list(h_arr),
        values=list(v_arr),
        table=table,
        warnings=warnings,
        method="celik",
        refinement_ratios=(r21, r32),
    )

    e21, e32 = float(f2 - f1), float(f3 - f2)
    if e21 == 0.0:
        res.status = "converged"
        res.extrapolated = float(f1)
        res.gci_fine = 0.0
        res.gci_medium = 0.0
        res.asymptotic_ratio = 1.0
        res.in_asymptotic_range = True
        res.safety_factor = 1.25
        res.message = "Las dos mallas más finas dan el mismo valor."
        return res

    if e32 == 0.0:
        res.order = 0.0
        res.diverging = True
        res.status = "diverging"
        res.in_asymptotic_range = False
        res.message = (
            "Las mallas media y gruesa coinciden (ε32 = 0) pero la fina varía (ε21 ≠ 0): "
            "el error no decrece al refinar."
        )
        return res

    p, s = observed_order((h1, h2, h3), (f1, f2, f3))
    res.order = p
    res.oscillatory = s < 0.0

    # Criterio matemático exacto de divergencia (válido para cualquier r21, r32)
    if s > 0.0 and (not np.isfinite(p) or p <= 0.0):
        res.diverging = True
        res.status = "diverging"
        res.in_asymptotic_range = False
        p_txt = f"{p:.2f}" if np.isfinite(p) else "≤ 0"
        res.message = (
            f"El valor diverge al refinar (orden observado p = {p_txt} ≤ 0; "
            f"ε32/ε21 = {e32 / e21:.2f} ≤ ln(r32)/ln(r21) = {np.log(r32) / np.log(r21):.2f}). "
            "Indicio claro de singularidad (esquina viva, carga o apoyo puntual): la tensión pico "
            "no es un resultado físico. Evalúe a una distancia del punto, redondee la geometría "
            "o use tensiones linealizadas / hot-spot."
        )
        return res

    if res.oscillatory and (not np.isfinite(p) or p <= 0.0):
        res.diverging = True
        res.status = "oscillatory"
        res.in_asymptotic_range = False
        warnings.append(
            f"Oscilación creciente al refinar (p = {p:.2f} ≤ 0): la serie oscila y no amortigua; "
            "no es posible extrapolar ni calcular un GCI fiable."
        )
        res.message = (
            "Convergencia oscilatoria divergente (la amplitud de oscilación crece al refinar). "
            "Revise el modelo, la calidad de malla o añada mallas adicionales."
        )
        return res

    # Selección de orden efectivo y Fs (ASME V&V 20 / Oberkampf & Roy)
    p_cap = float(formal_order) if formal_order is not None else 4.0
    if formal_order is not None:
        atypical_order = (p < 0.5) or (abs(p - formal_order) / formal_order > 0.30)
        p_eff = float(min(max(p, 0.5), formal_order)) if atypical_order else float(min(p, formal_order))
        fs = 3.0 if (atypical_order or res.oscillatory) else 1.25
    else:
        atypical_order = (p < 0.5) or (p > 4.0)
        p_eff = float(min(p, p_cap))
        fs = 3.0 if (atypical_order or res.oscillatory) else 1.25

    if p > p_cap:
        warnings.append(
            f"Orden observado atípicamente alto (p = {p:.2f} > {p_cap:g}): se acota a p_eff = {p_eff:.2f} "
            f"y Fs = {fs:.2f} para evitar un GCI no conservador."
        )
    elif p < 0.5:
        warnings.append(
            f"Orden observado muy bajo (p = {p:.2f} < 0,5): se aplica Fs = {fs:.2f}; "
            "posible singularidad débil o malla fuera del rango asintótico."
        )
    elif formal_order is not None and atypical_order:
        warnings.append(
            f"Orden observado p = {p:.2f} se desvía > 30 % del orden formal ({formal_order:g}): "
            f"se aplica Fs = {fs:.2f}."
        )

    ref_scale = float(np.max(np.abs([f1, f2, f3])))
    ea21 = _safe_rel_diff(f1 - f2, f1, ref_scale)
    ea32 = _safe_rel_diff(f2 - f3, f2, ref_scale)
    rp21, rp32 = r21**p_eff, r32**p_eff

    res.effective_order = p_eff
    res.safety_factor = fs
    res.extrapolated = float((rp21 * f1 - f2) / (rp21 - 1.0))
    res.gci_fine = float(fs * ea21 / (rp21 - 1.0))
    res.gci_medium = float(fs * ea32 / (rp32 - 1.0))
    res.asymptotic_ratio = (
        float(res.gci_medium / (rp21 * res.gci_fine)) if res.gci_fine > 0.0 else None
    )

    asymp_ok = res.asymptotic_ratio is not None and abs(res.asymptotic_ratio - 1.0) <= asymptotic_tol
    if res.asymptotic_ratio is not None and not asymp_ok:
        warnings.append(
            f"Razón asintótica = {res.asymptotic_ratio:.2f} fuera de "
            f"[{1 - asymptotic_tol:.2f}, {1 + asymptotic_tol:.2f}]: "
            "la solución puede no encontrarse aún en el rango asintótico."
        )
    res.in_asymptotic_range = bool(asymp_ok and not atypical_order and not res.oscillatory)

    if res.oscillatory:
        res.status = "oscillatory"
        res.message = (
            f"Convergencia oscilatoria (el signo de la variación cambia; p = {p:.2f}). "
            f"El GCI ({100 * res.gci_fine:.2f} % con Fs = {fs:.2f}) es solo orientativo; añada una malla más."
        )
    elif res.gci_fine <= tolerance and res.in_asymptotic_range:
        res.status = "converged"
        res.message = (
            f"Convergido: GCI malla fina = {100 * res.gci_fine:.2f} % ≤ {100 * tolerance:.0f} %. "
            f"Orden observado p = {p:.2f}, razón asintótica = {res.asymptotic_ratio:.2f}."
        )
    else:
        res.status = "not_converged"
        if res.gci_fine > tolerance:
            res.message = (
                f"No convergido: GCI malla fina = {100 * res.gci_fine:.2f} % > {100 * tolerance:.0f} % "
                f"(p = {p:.2f}, Fs = {fs:.2f}). Refine la malla en la zona de interés."
            )
        else:
            res.message = (
                f"No convergido: aunque GCI = {100 * res.gci_fine:.2f} % ≤ {100 * tolerance:.0f} %, "
                f"la serie no cumple los criterios de rango asintótico (p = {p:.2f}, "
                f"razón asintótica = {res.asymptotic_ratio:.2f}). Refine o añada una malla adicional."
            )
    return res


def convergence_from_results(
    results: list[ResultSet],
    field: str = "von_mises",
    point: tuple[float, float, float] | None = None,
    dim: int = 3,
    tolerance: float = 0.05,
    mesh_sizes: list[float] | None = None,
    *,
    formal_order: float | None = None,
    method: str = "celik",
) -> ConvergenceResult:
    """Estudio de convergencia a partir de varios ficheros de resultados.

    Parameters
    ----------
    point:
        Si se da, se usa el valor del nodo más cercano a ese punto en cada malla
        (recomendado: comparar siempre el mismo lugar físico). Si no, el máximo.
    mesh_sizes:
        Tamaños de elemento reales. Si faltan, h = N^(−1/dim).
    """
    from scipy.spatial import cKDTree

    if len(results) < 2:
        raise ValueError("Se necesitan al menos 2 conjuntos de resultados.")

    vals: list[float] = []
    point_dists: list[float] = []
    peak_coords: list[np.ndarray] = []
    steps_rs = [r.last_step() for r in results]
    all_have_coords = all(r.has_coords for r in steps_rs)

    for idx_m, rs in enumerate(steps_rs):
        if field not in rs.data.columns:
            raise ValueError(f"El conjunto de resultados #{idx_m} no contiene el campo '{field}'.")
        if point is not None:
            if not rs.has_coords:
                raise ValueError("Se indicó 'point' pero falta información de coordenadas en alguna malla.")
            dist, i = cKDTree(rs.coords).query(np.asarray(point, dtype=float))
            vals.append(float(rs.data[field].iloc[int(i)]))
            point_dists.append(float(dist))
        else:
            col = rs.data[field].to_numpy(float)
            if np.all(np.isnan(col)):
                raise ValueError(f"El campo '{field}' es completamente NaN en la malla #{idx_m}.")
            i_max = int(np.nanargmax(col))
            vals.append(float(col[i_max]))
            if all_have_coords:
                peak_coords.append(rs.coords[i_max])

    h = list(mesh_sizes) if mesh_sizes is not None else list(h_from_nodes([len(r) for r in steps_rs], dim))
    res = mesh_convergence(h, vals, tolerance, formal_order=formal_order, method=method)

    # Comprobaciones de consistencia espacial ordenadas de fina a gruesa
    order_idx = np.argsort(np.asarray(h, dtype=float))
    if point is not None and point_dists:
        sorted_dists = [point_dists[i] for i in order_idx]
        res.table["dist. al punto [mm]"] = sorted_dists
        if mesh_sizes is not None:
            bad_offset = [
                (k + 1, d, res.h[k]) for k, d in enumerate(sorted_dists) if d > 0.5 * res.h[k]
            ]
            if bad_offset:
                m_idx, d_val, h_val = bad_offset[0]
                res.warnings.append(
                    f"El nodo más cercano al punto en la malla {m_idx} dista {d_val:.3g} mm (> 0,5·h = {0.5 * h_val:.3g} mm): "
                    "el error por desplazamiento espacial puede contaminar la convergencia."
                )
    elif peak_coords:
        sorted_peaks = [peak_coords[i] for i in order_idx]
        char_len = steps_rs[int(order_idx[0])].characteristic_length()
        drifts = [float(np.linalg.norm(p - sorted_peaks[0])) for p in sorted_peaks]
        res.table["desp. del pico vs. fina [mm]"] = drifts
        drift_limit = (
            max(5.0 * max(res.h), 0.05 * char_len)
            if (mesh_sizes is not None and char_len)
            else (0.05 * char_len if char_len else np.inf)
        )
        if any(d > drift_limit for d in drifts[1:]):
            res.warnings.append(
                f"La ubicación del máximo global de '{field}' cambió hasta {max(drifts):.3g} mm entre mallas: "
                "puede estar comparando concentradores distintos. Indique un 'point' fijo."
            )
    return res


def multi_field_convergence(
    results: list[ResultSet],
    fields: tuple[str, ...] = ("u", "von_mises"),
    point: tuple[float, float, float] | None = None,
    dim: int = 3,
    tolerance: float = 0.05,
    mesh_sizes: list[float] | None = None,
    *,
    formal_order: float | None = None,
    method: str = "celik",
) -> dict[str, ConvergenceResult]:
    """Evalúa convergencia en varias magnitudes (p. ej. desplazamiento global y tensión local).

    Permite distinguir si una falta de convergencia en tensiones se debe a una
    singularidad local (desplazamiento ``u`` converge, tensión diverge) o a una
    malla globalmente insuficiente (ninguna magnitud converge).
    """
    out: dict[str, ConvergenceResult] = {}
    for f in fields:
        if all(f in r.last_step().data.columns for r in results):
            pt = point if f != "u" else None
            out[f] = convergence_from_results(
                results,
                field=f,
                point=pt,
                dim=dim,
                tolerance=tolerance,
                mesh_sizes=mesh_sizes,
                formal_order=formal_order,
                method=method,
            )
    return out