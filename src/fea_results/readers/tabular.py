"""Lector genérico de tablas (CSV, TXT, XLSX).

Cubre la vía de exportación más universal: prácticamente cualquier programa
MEF (ANSYS Workbench/MAPDL, Abaqus/CAE, SolidWorks Simulation, Inventor Nastran,
Fusion 360, COMSOL, Salome-Meca, FreeCAD FEM...) permite exportar los resultados
de nodos o elementos a una tabla.

Características:

* Detección automática de separador (``,`` ``;`` tabulador o espacios).
* Soporte de coma decimal (exportaciones con configuración regional española).
* Salto de líneas de cabecera/preámbulo no tabulares.
* Traducción de cabeceras a nombres canónicos y lectura de unidades.
"""

from __future__ import annotations

import csv
import io
import re
from pathlib import Path

import numpy as np
import pandas as pd

from fea_results.readers.columns import classify_unit, match_column, normalize_name

_NUM_RE = re.compile(r"^[\s]*[-+]?(\d+[.,]?\d*|[.,]\d+)([eE][-+]?\d+)?[\s]*$")


def _looks_numeric(tok: str) -> bool:
    return bool(_NUM_RE.match(tok))


def _detect_layout(lines: list[str]) -> tuple[str | None, int, str]:
    """Detecta (separador, índice de la línea de cabecera, separador decimal)."""
    sample = [ln for ln in lines[:200] if ln.strip()]
    best: tuple[int, str | None] = (0, None)
    for sep in ["\t", ";", ",", None]:  # None = espacios en blanco
        counts = [len(ln.split(sep)) if sep else len(ln.split()) for ln in sample]
        if not counts:
            continue
        mode = max(set(counts), key=counts.count)
        score = counts.count(mode) * (mode if mode > 1 else 0)
        if score > best[0]:
            best = (score, sep)
    sep = best[1]

    def toks(ln: str) -> list[str]:
        return [t.strip().strip('"') for t in (ln.split(sep) if sep else ln.split())]

    # Primera línea con datos numéricos: la cabecera es la anterior no vacía.
    first_data = None
    for i, ln in enumerate(lines):
        t = toks(ln)
        if len(t) > 1 and sum(_looks_numeric(x) for x in t) >= max(2, int(0.8 * len(t))):
            first_data = i
            break
    if first_data is None:
        raise ValueError("No se han encontrado filas numéricas en el fichero.")
    header_idx = first_data - 1
    while header_idx >= 0 and not lines[header_idx].strip():
        header_idx -= 1

    decimal = "."
    data_toks = toks(lines[first_data])
    if sep != "," and any(re.match(r"^-?\d+,\d+", x) for x in data_toks):
        decimal = ","
    return sep, header_idx, decimal


def read_table(path: str | Path | io.IOBase, sheet: str | int = 0) -> pd.DataFrame:
    """Lee una tabla "cruda" (sin renombrar columnas)."""
    name = getattr(path, "name", str(path))
    if str(name).lower().endswith((".xlsx", ".xlsm", ".xls")):
        return pd.read_excel(path, sheet_name=sheet)

    if hasattr(path, "read"):
        raw = path.read()
        text = raw.decode("utf-8", errors="replace") if isinstance(raw, bytes) else raw
    else:
        raw_bytes = Path(path).read_bytes()
        try:
            text = raw_bytes.decode("utf-8-sig")
        except UnicodeDecodeError:
            text = raw_bytes.decode("latin-1")

    lines = text.splitlines()
    sep, header_idx, decimal = _detect_layout(lines)
    body = "\n".join(lines[header_idx:] if header_idx >= 0 else lines)
    kwargs = dict(decimal=decimal, header=0 if header_idx >= 0 else None)
    if sep is None:
        # Espacios: la cabecera puede tener nombres con espacios → se usa
        # separación por 2+ espacios si así queda coherente.
        head = lines[header_idx] if header_idx >= 0 else ""
        n_data = len(lines[header_idx + 1].split())
        if header_idx >= 0 and len(re.split(r"\s{2,}", head.strip())) == n_data:
            df = pd.read_csv(io.StringIO(body), sep=r"\s{2,}|\t", engine="python", **kwargs)
        else:
            df = pd.read_csv(io.StringIO(body), sep=r"\s+", engine="python", **kwargs)
    else:
        df = pd.read_csv(io.StringIO(body), sep=sep, quoting=csv.QUOTE_MINIMAL, **kwargs)
    df.columns = [str(c).strip().strip('"') for c in df.columns]
    return df.dropna(axis=1, how="all")


def canonicalize(
    df: pd.DataFrame, column_map: dict[str, str] | None = None
) -> tuple[pd.DataFrame, dict[str, str | None], dict[str, str]]:
    """Renombra columnas a sus nombres canónicos.

    Returns
    -------
    df, units, mapping
        ``units`` asocia tipo de magnitud ('stress', 'length', 'force') con la
        unidad detectada en las cabeceras; ``mapping`` es original → canónico.
    """
    column_map = {k: v for k, v in (column_map or {}).items()}
    mapping: dict[str, str] = {}
    units: dict[str, str | None] = {"stress": None, "length": None, "force": None}
    used: set[str] = set()
    for col in df.columns:
        if col in column_map:
            canon, unit = column_map[col], match_column(col)[1]
        else:
            canon, unit = match_column(col)
        kind = classify_unit(unit)
        if kind and units[kind] is None:
            units[kind] = unit
        if canon is None or canon in used:
            canon = normalize_name(col).replace(" ", "_") or col
            if canon in used:
                canon = f"{canon}_{len(used)}"
        used.add(canon)
        mapping[col] = canon
    out = df.rename(columns=mapping)
    # Conversión a numérico (tolerante con coma decimal residual).
    for c in out.columns:
        if out[c].dtype == object:
            conv = pd.to_numeric(out[c].astype(str).str.replace(",", ".", regex=False), errors="coerce")
            if conv.notna().mean() > 0.9:
                out[c] = conv
    if "id" in out:
        out = out[out["id"].notna()].copy()
        if np.allclose(out["id"], out["id"].round()):
            out["id"] = out["id"].astype(np.int64)
    return out.reset_index(drop=True), units, mapping
