"""Estadística descriptiva de campos de resultados.

Aviso importante: con resultados **nodales** el porcentaje de nodos no es un
porcentaje de volumen (las mallas refinadas concentran nodos en las zonas de
interés). Si la tabla incluye la columna ``volume`` (resultados por elemento),
las fracciones se ponderan por volumen.
"""

from __future__ import annotations

import numpy as np
import pandas as pd

from fea_results.model import ResultSet

PERCENTILES = (50, 90, 95, 99, 99.9)


def _weights(rs: ResultSet, mask: np.ndarray | None = None) -> np.ndarray | None:
    if "volume" not in rs.data:
        return None
    w = rs.data["volume"].to_numpy(float)
    return w[mask] if mask is not None else w


def describe_fields(rs: ResultSet, fields: list[str] | None = None) -> pd.DataFrame:
    """Tabla resumen por campo: extremos, media, percentiles y ubicación del máximo."""
    fields = fields or rs.fields
    rows = []
    df = rs.data
    for f in fields:
        if f not in df:
            continue
        v = df[f].to_numpy(float)
        ok = np.isfinite(v)
        if not ok.any():
            continue
        vv = v[ok]
        i_max = int(np.nanargmax(np.where(ok, v, -np.inf)))
        i_min = int(np.nanargmin(np.where(ok, v, np.inf)))
        row = {
            "campo": f,
            "n": int(ok.sum()),
            "mín": vv.min(),
            "máx": vv.max(),
            "media": vv.mean(),
            "desv. típ.": vv.std(ddof=1) if vv.size > 1 else 0.0,
        }
        for p in PERCENTILES:
            row[f"P{p:g}"] = np.percentile(vv, p)
        row["máx / P99"] = vv.max() / row["P99"] if row["P99"] not in (0, 0.0) else np.nan
        row["id máx"] = df["id"].iloc[i_max] if "id" in df else i_max
        row["id mín"] = df["id"].iloc[i_min] if "id" in df else i_min
        if rs.has_coords:
            c = rs.coords[i_max]
            row["pos. máx [mm]"] = f"({c[0]:.4g}, {c[1]:.4g}, {c[2]:.4g})"
        rows.append(row)
    return pd.DataFrame(rows).set_index("campo") if rows else pd.DataFrame()


def exceedance(values: np.ndarray, weights: np.ndarray | None = None) -> tuple[np.ndarray, np.ndarray]:
    """Curva de excedencia: para cada nivel, % de nodos/volumen que lo supera.

    Returns
    -------
    levels, percent_above
        Ordenados de menor a mayor nivel.
    """
    v = np.asarray(values, float)
    ok = np.isfinite(v)
    v = v[ok]
    w = np.ones_like(v) if weights is None else np.asarray(weights, float)[ok]
    order = np.argsort(v)
    v, w = v[order], w[order]
    cum = np.cumsum(w[::-1])[::-1]  # peso con valor ≥ nivel
    return v, 100.0 * cum / w.sum()


def fraction_above(rs: ResultSet, field: str, threshold: float) -> float:
    """% de nodos (o de volumen, si existe ``volume``) con ``field > threshold``."""
    v = rs.data[field].to_numpy(float)
    ok = np.isfinite(v)
    w = _weights(rs)
    w = np.ones(ok.sum()) if w is None else w[ok]
    return float(100.0 * w[v[ok] > threshold].sum() / w.sum())


def step_summary(rs: ResultSet, fields: list[str] | None = None) -> pd.DataFrame:
    """Máximo, mínimo y media de cada campo en cada paso (análisis multipaso)."""
    fields = [f for f in (fields or rs.fields) if f in rs.data and f not in ("time",)]
    if not rs.steps:
        raise ValueError("El conjunto no tiene columna 'step'.")
    agg = rs.data.groupby("step", sort=False)[fields].agg(["max", "min", "mean"])
    if "time" in rs.data:
        agg.insert(0, ("time", ""), rs.data.groupby("step", sort=False)["time"].first())
    return agg
