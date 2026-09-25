"""Lector de informes de Abaqus/CAE (``Report > Field Output``, fichero ``.rpt``).

Formato soportado: disposición tabular (opción por defecto de Abaqus/CAE), con
uno o varios bloques (pasos / frames). Ejemplo abreviado::

    Source 1
    ---------
       ODB: /tmp/job.odb
       Step: Step-1
       Frame: Increment      1: Step Time =    1.000

    Field Output reported at nodes for part: PART-1-1

          Node          S.Mises             U.U1
         Label          @Loc 1           @Loc 1
    ------------------------------------------------
             1      12.3456E+00      1.2345E-03
             2 ...

      Minimum ...

Las columnas se delimitan por su **posición** (los valores van alineados a la
derecha), lo que permite cabeceras con espacios como ``S.Max. Principal``.
"""

from __future__ import annotations

import re
from pathlib import Path

import numpy as np
import pandas as pd

_DASH_RE = re.compile(r"^\s*-{10,}\s*$")
_STEP_RE = re.compile(r"^\s*Step:\s*(.+?)\s*$")
_FRAME_RE = re.compile(r"^\s*Frame:\s*(.+?)\s*$")
_TIME_RE = re.compile(r"(?:Step|Total)\s+Time\s*=\s*([-+0-9.Ee]+)")
_END_RE = re.compile(r"^\s*(Minimum|Maximum|Total|At\s+(Node|Element))", re.I)


def _column_spans(rows: list[str]) -> list[tuple[int, int]]:
    """Rangos [inicio, fin) de columnas a partir de las filas de datos."""
    width = max(len(r) for r in rows)
    occupied = np.zeros(width, dtype=bool)
    for r in rows:
        for i, ch in enumerate(r):
            if not ch.isspace():
                occupied[i] = True
    spans, start = [], None
    for i, occ in enumerate(occupied):
        if occ and start is None:
            start = i
        elif not occ and start is not None:
            spans.append((start, i))
            start = None
    if start is not None:
        spans.append((start, width))
    return spans


def _parse_block(header_lines: list[str], rows: list[str]) -> pd.DataFrame:
    spans = _column_spans(rows)
    names = []
    prev_end = 0
    for k, (s, e) in enumerate(spans):
        # La cabecera de una columna ocupa desde el final de la anterior hasta su fin.
        end = e if k < len(spans) - 1 else None
        parts = [h[prev_end:end].strip() for h in header_lines]
        names.append(" ".join(p for p in parts if p))
        prev_end = e
    data = []
    for r in rows:
        vals = []
        for s, e in spans:
            tok = r[s:e].strip()
            try:
                vals.append(float(tok))
            except ValueError:
                vals.append(tok if tok else np.nan)
        data.append(vals)
    return pd.DataFrame(data, columns=names)


def read_abaqus_rpt(path: str | Path) -> tuple[pd.DataFrame, dict]:
    """Lee un ``.rpt`` tabular. Devuelve (tabla cruda, metadatos)."""
    text = Path(path).read_text(encoding="utf-8", errors="replace")
    lines = text.splitlines()
    blocks: list[pd.DataFrame] = []
    step_name = frame = None
    step_time = None
    meta: dict = {"software": "Abaqus", "steps": []}
    i = 0
    while i < len(lines):
        ln = lines[i]
        if m := _STEP_RE.match(ln):
            step_name = m.group(1)
        elif m := _FRAME_RE.match(ln):
            frame = m.group(1)
            t = _TIME_RE.search(ln)
            step_time = float(t.group(1)) if t else None
        elif _DASH_RE.match(ln) and i >= 1 and lines[i - 1].strip():
            # Cabecera = líneas no vacías inmediatamente anteriores (máx. 3)
            h = []
            j = i - 1
            while j >= 0 and lines[j].strip() and len(h) < 3 and not _STEP_RE.match(lines[j]):
                h.insert(0, lines[j])
                j -= 1
            rows = []
            i += 1
            while i < len(lines) and lines[i].strip() and not _END_RE.match(lines[i]):
                rows.append(lines[i].rstrip())
                i += 1
            if rows and any(ch.isdigit() for ch in rows[0]) and not h[0].lstrip().startswith("Source"):
                df = _parse_block(h, rows)
                label = f"{step_name or 'Step'} | {frame or ''}".strip(" |")
                df.insert(0, "step", label)
                if step_time is not None:
                    df.insert(1, "time", step_time)
                blocks.append(df)
                meta["steps"].append(label)
            continue
        i += 1
    if not blocks:
        raise ValueError("No se ha encontrado ninguna tabla de resultados en el .rpt.")
    return pd.concat(blocks, ignore_index=True), meta
