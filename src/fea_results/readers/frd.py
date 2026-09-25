"""Lector de resultados CalculiX / CGX en formato ASCII ``.frd``.

Se leen los bloques:

* ``2C`` — coordenadas nodales.
* ``100C`` — bloques de resultados nodales (``DISP``, ``STRESS``, ``FORC``,
  ``NDTEMP``, ``TOSTRAIN``, ``PE``...), uno por paso/incremento.

Los registros de datos empiezan por ``-1`` seguidos del número de nodo y los
valores en formato ``E12.5``. Como los números negativos pueden quedar pegados
al anterior, los valores se extraen por expresión regular y el número de nodo
se toma como el entero que precede al primer valor (válido tanto para el
formato corto ``I5`` como para el largo ``I10``).

Referencia: *CalculiX CrunchiX User's Manual* y *CGX manual*, sección
"Result Format" (G. Dhondt, K. Wittig).

Limitaciones: formato binario no soportado; registros de continuación
``-2`` (más de 6 componentes) se añaden a la fila anterior.
"""

from __future__ import annotations

import re
from pathlib import Path

import pandas as pd

_FLOAT_RE = re.compile(r"[-+]?\d*\.\d+(?:[EeDd][-+]?\d+)?")

#: Traducción componente FRD → columna canónica, por nombre de bloque.
COMPONENT_MAP: dict[str, dict[str, str]] = {
    "DISP": {"D1": "ux", "D2": "uy", "D3": "uz"},
    "STRESS": {"SXX": "sxx", "SYY": "syy", "SZZ": "szz", "SXY": "sxy", "SYZ": "syz", "SZX": "sxz"},
    "FORC": {"F1": "rfx", "F2": "rfy", "F3": "rfz"},
    "NDTEMP": {"T": "temperature"},
    "TOSTRAIN": {"EXX": "exx", "EYY": "eyy", "EZZ": "ezz", "EXY": "exy", "EYZ": "eyz", "EZX": "exz"},
    "PE": {"PE": "peeq"},
}


def _parse_record(line: str) -> tuple[int, list[float]]:
    body = line[3:]
    m = _FLOAT_RE.search(body)
    if m is None:
        raise ValueError(f"Registro FRD sin valores: {line!r}")
    node = int(body[: m.start()].strip())
    vals = [float(v.replace("D", "E").replace("d", "e")) for v in _FLOAT_RE.findall(body[m.start():])]
    return node, vals


def read_frd(path: str | Path) -> tuple[pd.DataFrame, dict]:
    """Lee un ``.frd`` ASCII. Devuelve (tabla con columnas canónicas, metadatos)."""
    lines = Path(path).read_text(encoding="utf-8", errors="replace").splitlines()
    coords: dict[int, list[float]] = {}
    steps: dict[float, dict[int, dict[str, float]]] = {}
    meta: dict = {"software": "CalculiX", "blocks": []}
    i, n = 0, len(lines)
    while i < n:
        ln = lines[i]
        tag = ln[:6].strip()
        if tag == "2C":
            i += 1
            while i < n and not lines[i].startswith(" -3"):
                if lines[i].startswith(" -1"):
                    node, vals = _parse_record(lines[i])
                    coords[node] = vals[:3]
                i += 1
        elif tag.startswith("100C"):
            # Cabecera: "  100CL  <set> <valor E12.5> <nº nodos> ...": el primer real
            # es el valor del paso (tiempo, factor de carga o frecuencia).
            m_val = _FLOAT_RE.search(ln[7:])
            step_val = float(m_val.group(0)) if m_val else 0.0
            i += 1
            # Línea -4: nombre del bloque
            while i < n and not lines[i].startswith(" -4"):
                i += 1
            block = lines[i][3:].split()[0].upper()
            i += 1
            comps: list[str] = []
            while i < n and lines[i].startswith(" -5"):
                comps.append(lines[i][3:].split()[0].upper())
                i += 1
            cmap = COMPONENT_MAP.get(block, {})
            meta["blocks"].append(block)
            target = steps.setdefault(step_val, {})
            last_node = None
            buffer: list[float] = []

            def flush() -> None:
                if last_node is None:
                    return
                row = target.setdefault(last_node, {})
                for name, v in zip(comps, buffer):
                    if name == "ALL":
                        continue
                    row[cmap.get(name, f"{block.lower()}_{name.lower()}")] = v

            while i < n and not lines[i].startswith(" -3"):
                rec = lines[i]
                if rec.startswith(" -1"):
                    flush()
                    last_node, buffer = _parse_record(rec)
                elif rec.startswith(" -2"):
                    buffer += [float(v) for v in _FLOAT_RE.findall(rec[3:])]
                i += 1
            flush()
        i += 1

    frames = []
    for k, (step_val, rows) in enumerate(sorted(steps.items()), start=1):
        df = pd.DataFrame.from_dict(rows, orient="index")
        df.index.name = "id"
        df = df.reset_index()
        df.insert(1, "step", k)
        df.insert(2, "time", step_val)
        frames.append(df)
    if not frames:
        raise ValueError("El fichero .frd no contiene bloques de resultados (100C).")
    out = pd.concat(frames, ignore_index=True)
    if coords:
        cdf = pd.DataFrame.from_dict(coords, orient="index", columns=["x", "y", "z"])
        cdf.index.name = "id"
        out = out.merge(cdf.reset_index(), on="id", how="left")
    if len(frames) == 1:
        out = out.drop(columns=["step", "time"])
    return out, meta
