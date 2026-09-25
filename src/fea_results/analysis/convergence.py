"""Estudio de convergencia de malla: extrapolación de Richardson y GCI.

Implementa el procedimiento recomendado por Celik et al. (2008),
*"Procedure for Estimation and Reporting of Uncertainty Due to Discretization
in CFD Applications"*, J. Fluids Eng. 130(7), 078001 — adoptado también por
ASME V&V 20 y aplicable a MEF.

Con tres mallas (1 = fina, 2 = media, 3 = gruesa) de tamaño característico
h1 < h2 < h3 y valores φ1, φ2, φ3:

* r21 = h2/h1, r32 = h3/h2
* ε21 = φ2 − φ1, ε32 = φ3 − φ2, s = sign(ε32/ε21)
* Orden observado p (iteración de punto fijo):
  p = |ln|ε32/ε21| + q(p)| / ln r21,  q(p) = ln[(r21^p − s)/(r32^p − s)]
* Valor extrapolado: φ_ext = (r21^p φ1 − φ2)/(r21^p − 1)
* Error relativo aproximado: e_a = |(φ1 − φ2)/φ1|
* GCI_fina = 1,25 · e_a / (r21^p − 1)

Si solo se conoce el número de nodos N de cada malla, se usa
h ∝ N^(−1/d) con d = dimensión del modelo (solo importan los cocientes).

Diagnósticos:

* ``oscillatory`` (s < 0): convergencia oscilatoria, el GCI es poco fiable.
* ``diverging``: |ε21| ≥ |ε32| con el mismo signo → el valor no se estabiliza al
  refinar. Típico de **singularidades** (la tensión teórica es infinita).
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
import pandas as pd

from fea_results.model import ResultSet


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


def h_from_nodes(n_nodes: list[int] | np.ndarray, dim: int = 3) -> np.ndarray:
    """Tamaño característico relativo a partir del nº de nodos: h = N^(−1/d)."""
    return np.asarray(n_nodes, float) ** (-1.0 / dim)


def observed_order(h: tuple[float, float, float], phi: tuple[float, float, float],
                   max_iter: int = 200, tol: float = 1e-10) -> tuple[float, float]:
    """Orden observado p y signo s (Celik 2008). h y φ ordenados de fina a gruesa."""
    h1, h2, h3 = h
    f1, f2, f3 = phi
    r21, r32 = h2 / h1, h3 / h2
    e21, e32 = f2 - f1, f3 - f2
    if e21 == 0 or e32 == 0:
        return float("nan"), 1.0
    s = float(np.sign(e32 / e21))
    p = abs(np.log(abs(e32 / e21))) / np.log(r21)
    for _ in range(max_iter):
        with np.errstate(invalid="ignore", divide="ignore"):
            q = np.log((r21**p - s) / (r32**p - s))
            p_new = abs(np.log(abs(e32 / e21)) + q) / np.log(r21)
        if not np.isfinite(p_new):
            break
        if abs(p_new - p) < tol:
            p = p_new
            break
        p = p_new
    return float(p), s


def mesh_convergence(h: list[float], values: list[float], tolerance: float = 0.05) -> ConvergenceResult:
    """Analiza una serie de mallas.

    Parameters
    ----------
    h:
        Tamaño característico de elemento de cada malla (cualquier orden).
    values:
        Magnitud de interés en cada malla (p. ej. σ_vm máx. en la zona crítica).
    tolerance:
        GCI admisible (5 % por defecto) para dar el resultado por convergido.
    """
    h_arr = np.asarray(h, float)
    v_arr = np.asarray(values, float)
    if h_arr.size != v_arr.size or h_arr.size < 2:
        raise ValueError("Se necesitan al menos 2 mallas con el mismo nº de tamaños y valores.")
    order = np.argsort(h_arr)  # fina → gruesa
    h_arr, v_arr = h_arr[order], v_arr[order]

    table = pd.DataFrame({"h": h_arr, "valor": v_arr})
    table["dif. vs. malla más fina [%]"] = 100 * (v_arr - v_arr[0]) / v_arr[0]
    res = ConvergenceResult(h=list(h_arr), values=list(v_arr), table=table)

    if h_arr.size == 2:
        ea = abs((v_arr[0] - v_arr[1]) / v_arr[0])
        res.status = "insufficient"
        res.message = (f"Con 2 mallas solo puede darse la variación relativa ({100 * ea:.2f} %). "
                       "Se necesitan 3 mallas para estimar el orden y el GCI.")
        return res

    # Se usan las tres mallas más finas.
    (h1, h2, h3), (f1, f2, f3) = h_arr[:3], v_arr[:3]
    e21, e32 = f2 - f1, f3 - f2
    if e21 == 0:
        res.status = "converged"
        res.extrapolated = f1
        res.gci_fine = 0.0
        res.message = "Las dos mallas más finas dan el mismo valor."
        return res
    p, s = observed_order((h1, h2, h3), (f1, f2, f3))
    res.order = p
    res.oscillatory = s < 0
    res.diverging = (s > 0) and abs(e21) >= abs(e32)
    r21, r32 = h2 / h1, h3 / h2

    if res.diverging:
        res.status = "diverging"
        res.message = ("El valor no converge al refinar (|φ1−φ2| ≥ |φ2−φ3|). Indicio claro de singularidad "
                       "(esquina viva, carga o apoyo puntual): la tensión pico no es un resultado físico. "
                       "Evalúe a una distancia del punto, redondee la geometría o use tensiones lineales/hot-spot.")
        return res

    ea21 = abs((f1 - f2) / f1)
    ea32 = abs((f2 - f3) / f2)
    rp21, rp32 = r21**p, r32**p
    res.extrapolated = (rp21 * f1 - f2) / (rp21 - 1)
    res.gci_fine = 1.25 * ea21 / (rp21 - 1)
    res.gci_medium = 1.25 * ea32 / (rp32 - 1)
    res.asymptotic_ratio = res.gci_medium / (rp21 * res.gci_fine) if res.gci_fine else None

    if res.oscillatory:
        res.status = "oscillatory"
        res.message = ("Convergencia oscilatoria (el signo de la variación cambia). El GCI es orientativo; "
                       "añada una malla más.")
    elif res.gci_fine <= tolerance:
        res.status = "converged"
        res.message = (f"Convergido: GCI malla fina = {100 * res.gci_fine:.2f} % ≤ {100 * tolerance:.0f} %. "
                       f"Orden observado p = {p:.2f}.")
    else:
        res.status = "not_converged"
        res.message = (f"No convergido: GCI malla fina = {100 * res.gci_fine:.2f} % > {100 * tolerance:.0f} %. "
                       "Refine la malla en la zona de interés.")
    if p is not None and np.isfinite(p) and (p < 0.5 or p > 4) and res.status != "oscillatory":
        res.message += f" Atención: orden observado atípico (p = {p:.2f}); puede no estar en el rango asintótico."
    return res


def convergence_from_results(
    results: list[ResultSet],
    field: str = "von_mises",
    point: tuple[float, float, float] | None = None,
    dim: int = 3,
    tolerance: float = 0.05,
    mesh_sizes: list[float] | None = None,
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

    vals = []
    for rs in results:
        rs = rs.last_step()
        if point is not None:
            _, i = cKDTree(rs.coords).query(np.asarray(point, float))
            vals.append(float(rs.data[field].iloc[int(i)]))
        else:
            vals.append(float(rs.data[field].max()))
    h = mesh_sizes or list(h_from_nodes([len(r.last_step()) for r in results], dim))
    return mesh_convergence(h, vals, tolerance)
