"""Análisis multipaso: historias, curva carga-desplazamiento y equilibrio.

* :func:`history` — evolución de un campo en un nodo o del máximo global.
* :func:`reaction_totals` — suma de reacciones por paso (ΣRx, ΣRy, ΣRz).
* :func:`equilibrium_check` — compara ΣR con la carga aplicada conocida.
* :func:`load_displacement` — curva carga-desplazamiento y pérdida de rigidez.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
import pandas as pd

from fea_results.model import ResultSet


def history(rs: ResultSet, field: str, node_id=None, reducer: str = "max") -> pd.DataFrame:
    """Valor de ``field`` por paso en ``node_id`` o, si no se indica, su máximo/mínimo global."""
    if not rs.steps:
        raise ValueError("El conjunto no tiene varios pasos.")
    d = rs.data
    if node_id is not None:
        sub = d[d["id"] == node_id]
        out = sub.groupby("step", sort=False)[field].first()
    else:
        out = d.groupby("step", sort=False)[field].agg(reducer)
    res = out.reset_index()
    if "time" in d:
        res.insert(1, "time", d.groupby("step", sort=False)["time"].first().to_numpy())
    return res


def reaction_totals(rs: ResultSet) -> pd.DataFrame:
    """Suma de reacciones por paso (o global si solo hay uno)."""
    cols = [c for c in ("rfx", "rfy", "rfz") if c in rs.data]
    if not cols:
        raise ValueError("No hay fuerzas de reacción (rfx, rfy, rfz) en los resultados.")
    if rs.steps:
        out = rs.data.groupby("step", sort=False)[cols].sum()
    else:
        out = rs.data[cols].sum().to_frame().T
        out.index = ["único"]
    out["|ΣR|"] = np.sqrt((out[cols] ** 2).sum(axis=1))
    return out


def equilibrium_check(rs: ResultSet, applied: tuple[float, float, float], tol: float = 0.01) -> pd.DataFrame:
    """Comprueba ΣF_aplicadas + ΣR = 0 (convenio: la reacción se opone a la carga).

    Parameters
    ----------
    applied:
        Resultante de las cargas externas aplicadas (Fx, Fy, Fz) [N] del
        último paso / caso analizado.
    """
    tot = reaction_totals(rs.last_step()).iloc[-1]
    rows = []
    for comp, fa in zip(("rfx", "rfy", "rfz"), applied):
        r = float(tot.get(comp, 0.0))
        err = abs(fa + r)
        ref = max(abs(fa), 1e-12)
        rows.append({"dirección": comp[-1].upper(), "carga aplicada [N]": fa, "ΣR [N]": r,
                     "desequilibrio [N]": fa + r, "error [%]": 100 * err / ref if abs(fa) > 0 else np.nan,
                     "cumple": "sí" if (err / ref <= tol if abs(fa) > 0 else abs(r) < 1e-6 * max(1, abs(tot).max())) else "NO"})
    return pd.DataFrame(rows)


@dataclass
class LoadDisplacement:
    curve: pd.DataFrame
    initial_stiffness: float
    final_tangent_stiffness: float
    stiffness_ratio: float
    status: str  # "linear" | "softening" | "hardening" | "limit"
    message: str


def load_displacement(rs: ResultSet, load: str = "rf", displacement: str = "u",
                      node_id=None, load_values: list[float] | None = None) -> LoadDisplacement:
    """Curva carga-desplazamiento de un análisis multipaso.

    Parameters
    ----------
    load:
        ``"rf"`` (módulo de ΣR por paso), ``"rfx"``, ``"rfy"``, ``"rfz"`` o se ignora si
        se pasa ``load_values`` (p. ej. factor de carga por paso).
    displacement:
        Campo de desplazamiento; se toma en ``node_id`` o el máximo global.
    """
    disp = history(rs, displacement, node_id=node_id, reducer="max")[displacement].abs().to_numpy(float)
    if load_values is not None:
        f = np.abs(np.asarray(load_values, float))
    else:
        tot = reaction_totals(rs)
        col = "|ΣR|" if load == "rf" else load
        f = tot[col].abs().to_numpy(float)
    curve = pd.DataFrame({"desplazamiento [mm]": np.r_[0.0, disp], "carga [N]": np.r_[0.0, f]})
    d, F = curve.iloc[:, 0].to_numpy(), curve.iloc[:, 1].to_numpy()
    with np.errstate(divide="ignore", invalid="ignore"):
        k = np.diff(F) / np.diff(d)
    k = k[np.isfinite(k)]
    if k.size < 2:
        return LoadDisplacement(curve, float(k[0]) if k.size else np.nan, np.nan, np.nan, "linear",
                                "Pocos pasos para evaluar la no linealidad.")
    k0, kt = float(k[0]), float(k[-1])
    ratio = kt / k0 if k0 else np.nan
    if ratio < 0.05:
        status, msg = "limit", ("La rigidez tangente final es < 5 % de la inicial: se está alcanzando la carga "
                                "límite (colapso plástico o inestabilidad). Verifique la convergencia de los "
                                "últimos incrementos y considere un método de longitud de arco (Riks).")
    elif ratio < 0.9:
        status, msg = "softening", (f"Pérdida de rigidez del {100 * (1 - ratio):.0f} %: comportamiento no lineal "
                                    "(plastificación, contacto o no linealidad geométrica).")
    elif ratio > 1.1:
        status, msg = "hardening", (f"Rigidización del {100 * (ratio - 1):.0f} %: típico de efecto membrana, cierre "
                                    "de contactos o grandes desplazamientos.")
    else:
        status, msg = "linear", "Respuesta prácticamente lineal (variación de rigidez < 10 %)."
    return LoadDisplacement(curve, k0, kt, ratio, status, msg)
