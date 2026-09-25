"""Linealización de tensiones a lo largo de una SCL (*Stress Classification Line*).

Implementa la integración de tensiones de ASME BPVC Sec. VIII Div. 2,
Anexo 5-A (método de integración de tensiones):

* Membrana:  σ_m,ij = (1/t) ∫₀ᵗ σ_ij dx
* Flexión (en las superficies):  σ_b,ij = (6/t²) ∫₀ᵗ σ_ij (t/2 − x) dx
  con signo + en x = 0 y − en x = t.
* Pico: σ_F = σ_total − (σ_m + σ_b · (1 − 2x/t))

Las tensiones equivalentes se calculan con von Mises sobre el tensor
linealizado. La comparación con admisibles usa los límites habituales
(Parte 5, análisis elástico):

* P_m ≤ S
* P_L + P_b ≤ 1,5 S
* P_L + P_b + Q ≤ S_PS (≈ 3 S)

**La clasificación primaria/secundaria (P frente a Q) es responsabilidad del
ingeniero**; esta herramienta solo compara las cantidades linealizadas con
los límites indicados.

Nota ASME: con componentes en ejes locales de la SCL, el Anexo 5-A indica
calcular la flexión solo para las componentes normales en dirección
circunferencial y meridional; use ``no_bending`` para excluir de la flexión
las componentes que proceda (p. ej. la normal a la SCL y los cortantes).
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
import pandas as pd

from fea_results.analysis.derived import TENSOR_COMPONENTS, von_mises_from_components


@dataclass
class LinearizationResult:
    thickness: float
    membrane: dict[str, float]
    bending: dict[str, float]
    pm: float
    pm_pb_start: float
    pm_pb_end: float
    total_start: float
    total_end: float
    peak_max: float
    profile: pd.DataFrame
    checks: pd.DataFrame | None = None

    @property
    def pm_pb(self) -> float:
        return max(self.pm_pb_start, self.pm_pb_end)


def _integrate(y: np.ndarray, x: np.ndarray) -> float:
    """Regla de Simpson compuesta (exacta hasta cúbicas; admite paso no uniforme)."""
    from scipy.integrate import simpson

    return float(simpson(y, x=x))


def linearize(
    path: pd.DataFrame,
    distance_col: str = "s",
    no_bending: tuple[str, ...] = (),
    allowable: float | None = None,
    sps: float | None = None,
) -> LinearizationResult:
    """Linealiza las tensiones de una SCL.

    Parameters
    ----------
    path:
        Tabla con la distancia a lo largo de la SCL (``distance_col``) y las
        componentes de tensión disponibles (``sxx``… ``sxz``; mínimo ``sxx``,
        ``syy``). Se recomiendan ≥ 20 puntos.
    allowable:
        Tensión admisible S [MPa]. Si se da, se genera la tabla de comprobación.
    sps:
        Límite de rango primario + secundario. Por defecto 3·S.
    """
    df = path.sort_values(distance_col).reset_index(drop=True)
    x = df[distance_col].to_numpy(float)
    x = x - x[0]
    t = float(x[-1])
    if t <= 0 or len(x) < 3:
        raise ValueError("La SCL necesita al menos 3 puntos y longitud positiva.")
    comps = {c: df[c].to_numpy(float) if c in df else np.zeros_like(x) for c in TENSOR_COMPONENTS}
    if not {"sxx", "syy"}.issubset(df.columns):
        raise ValueError("Se necesitan al menos las componentes sxx y syy.")

    mem = {c: _integrate(v, x) / t for c, v in comps.items()}
    ben = {c: (0.0 if c in no_bending else 6.0 / t**2 * _integrate(v * (t / 2 - x), x)) for c, v in comps.items()}

    lin = {c: mem[c] + ben[c] * (1 - 2 * x / t) for c in comps}
    peak = {c: comps[c] - lin[c] for c in comps}
    vm_total = von_mises_from_components(**comps)
    vm_lin = von_mises_from_components(**lin)
    vm_peak = von_mises_from_components(**peak)
    pm = float(von_mises_from_components(**{c: np.array([mem[c]]) for c in comps})[0])

    profile = pd.DataFrame({
        "s": x,
        "total_vm": vm_total,
        "membrana_vm": np.full_like(x, pm),
        "memb+flex_vm": vm_lin,
        "pico_vm": vm_peak,
    })
    res = LinearizationResult(
        thickness=t,
        membrane=mem,
        bending=ben,
        pm=pm,
        pm_pb_start=float(vm_lin[0]),
        pm_pb_end=float(vm_lin[-1]),
        total_start=float(vm_total[0]),
        total_end=float(vm_total[-1]),
        peak_max=float(np.max(vm_peak)),
        profile=profile,
    )
    if allowable is not None:
        sps = sps or 3.0 * allowable
        rows = [
            ("Pm (membrana general)", res.pm, allowable),
            ("PL + Pb (membrana + flexión)", res.pm_pb, 1.5 * allowable),
            ("PL + Pb + Q (rango primario + secundario)", res.pm_pb, sps),
        ]
        res.checks = pd.DataFrame(
            [{"categoría": n, "valor [MPa]": v, "límite [MPa]": lim, "utilización [%]": 100 * v / lim,
              "cumple": "sí" if v <= lim else "NO"} for n, v, lim in rows]
        )
    return res


def sample_along_line(rs, p0, p1, n_points: int = 30, fields: tuple[str, ...] = TENSOR_COMPONENTS,
                      k: int = 4) -> pd.DataFrame:
    """Muestrea campos nodales a lo largo del segmento p0→p1 (IDW con k vecinos).

    Útil cuando no se dispone de un *path* exportado desde el programa MEF.
    La precisión depende de la densidad de malla cerca del segmento: para
    cálculos de diseño es preferible exportar el *path* desde el propio
    programa MEF (que interpola con las funciones de forma).
    """
    from scipy.spatial import cKDTree

    p0, p1 = np.asarray(p0, float), np.asarray(p1, float)
    pts = p0 + np.linspace(0, 1, n_points)[:, None] * (p1 - p0)
    coords = rs.coords
    tree = cKDTree(coords)
    d, idx = tree.query(pts, k=k)
    w = 1.0 / np.maximum(d, 1e-12) ** 2
    w /= w.sum(axis=1, keepdims=True)
    out = pd.DataFrame({"s": np.linalg.norm(pts - p0, axis=1), "x": pts[:, 0], "y": pts[:, 1], "z": pts[:, 2]})
    for f in fields:
        if f in rs.data:
            v = rs.data[f].to_numpy(float)
            out[f] = (v[idx] * w).sum(axis=1)
    out["dist. al nodo más cercano [mm]"] = d[:, 0]
    return out
