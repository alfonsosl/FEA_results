"""Magnitudes derivadas del tensor de tensiones y del desplazamiento.

Todas las fórmulas son estándar de mecánica de sólidos:

* Von Mises:
  σ_vm = √{½[(σxx−σyy)² + (σyy−σzz)² + (σzz−σxx)²] + 3(τxy² + τyz² + τxz²)}
* Tensiones principales: autovalores del tensor simétrico (σ1 ≥ σ2 ≥ σ3).
* Tresca (intensidad de tensión): σ_T = σ1 − σ3.
* Hidrostática: σ_h = (σ1 + σ2 + σ3)/3.
* Triaxialidad: η = σ_h / σ_vm.

Si solo existen ``sxx, syy, sxy`` se asume **tensión plana** (σzz = τyz = τxz = 0).
"""

from __future__ import annotations

import numpy as np
import pandas as pd

from fea_results.model import ResultSet

TENSOR_COMPONENTS = ("sxx", "syy", "szz", "sxy", "syz", "sxz")


def _tensor_arrays(df: pd.DataFrame) -> dict[str, np.ndarray] | None:
    if not {"sxx", "syy"}.issubset(df.columns):
        return None
    n = len(df)
    return {c: (df[c].to_numpy(float) if c in df else np.zeros(n)) for c in TENSOR_COMPONENTS}


def von_mises_from_components(sxx, syy, szz=0.0, sxy=0.0, syz=0.0, sxz=0.0) -> np.ndarray:
    sxx, syy, szz, sxy, syz, sxz = map(np.asarray, (sxx, syy, szz, sxy, syz, sxz))
    return np.sqrt(
        0.5 * ((sxx - syy) ** 2 + (syy - szz) ** 2 + (szz - sxx) ** 2)
        + 3.0 * (sxy**2 + syz**2 + sxz**2)
    )


def von_mises_from_principals(s1, s2, s3) -> np.ndarray:
    s1, s2, s3 = map(np.asarray, (s1, s2, s3))
    return np.sqrt(0.5 * ((s1 - s2) ** 2 + (s2 - s3) ** 2 + (s3 - s1) ** 2))


def principal_stresses(sxx, syy, szz=0.0, sxy=0.0, syz=0.0, sxz=0.0) -> np.ndarray:
    """Devuelve una matriz (n, 3) con σ1 ≥ σ2 ≥ σ3 (vectorizado)."""
    sxx = np.atleast_1d(np.asarray(sxx, float))
    n = sxx.size
    comps = [np.broadcast_to(np.asarray(v, float), (n,)) for v in (syy, szz, sxy, syz, sxz)]
    syy, szz, sxy, syz, sxz = comps
    T = np.empty((n, 3, 3))
    T[:, 0, 0], T[:, 1, 1], T[:, 2, 2] = sxx, syy, szz
    T[:, 0, 1] = T[:, 1, 0] = sxy
    T[:, 1, 2] = T[:, 2, 1] = syz
    T[:, 0, 2] = T[:, 2, 0] = sxz
    eig = np.linalg.eigvalsh(T)  # orden ascendente
    return eig[:, ::-1]


def enrich(rs: ResultSet) -> tuple[ResultSet, list[str]]:
    """Añade las columnas derivadas que falten. Devuelve (ResultSet, lista añadidas)."""
    df = rs.data.copy()
    added: list[str] = []

    if "u" not in df and any(c in df for c in ("ux", "uy", "uz")):
        comps = [df[c].to_numpy(float) for c in ("ux", "uy", "uz") if c in df]
        df["u"] = np.sqrt(np.sum(np.square(comps), axis=0))
        added.append("u")

    if not {"rfx", "rfy", "rfz"}.isdisjoint(df.columns) and "rf" not in df:
        comps = [df[c].fillna(0).to_numpy(float) for c in ("rfx", "rfy", "rfz") if c in df]
        df["rf"] = np.sqrt(np.sum(np.square(comps), axis=0))
        added.append("rf")

    t = _tensor_arrays(df)
    if t is not None:
        if not {"s1", "s2", "s3"}.issubset(df.columns):
            p = principal_stresses(**t)
            df["s1"], df["s2"], df["s3"] = p[:, 0], p[:, 1], p[:, 2]
            added += ["s1", "s2", "s3"]
        if "von_mises" not in df:
            df["von_mises"] = von_mises_from_components(**t)
            added.append("von_mises")
    elif {"s1", "s2", "s3"}.issubset(df.columns) and "von_mises" not in df:
        df["von_mises"] = von_mises_from_principals(df["s1"], df["s2"], df["s3"])
        added.append("von_mises")

    if {"s1", "s3"}.issubset(df.columns) and "tresca" not in df:
        df["tresca"] = df["s1"] - df["s3"]
        added.append("tresca")
    if {"s1", "s2", "s3"}.issubset(df.columns):
        if "pressure" not in df:
            df["pressure"] = (df["s1"] + df["s2"] + df["s3"]) / 3.0
            added.append("pressure")
        if "von_mises" in df and "triaxiality" not in df:
            vm = df["von_mises"].to_numpy(float)
            with np.errstate(divide="ignore", invalid="ignore"):
                df["triaxiality"] = np.where(vm > 1e-12, df["pressure"] / vm, np.nan)
            added.append("triaxiality")

    return rs.with_data(df), added
