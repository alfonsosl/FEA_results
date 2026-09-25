"""Resultados ASCII de Altair OptiStruct (formato OPTI) y resumen ``.out``.

Ficheros de resultados
----------------------
OptiStruct escribe estos ficheros si en el ``.fem`` se pide el formato OPTI
(p. ej. ``DISPLACEMENT(OPTI) = ALL``, ``STRESS(OPTI) = ALL``,
``SPCFORCE(OPTI) = ALL``):

========  =====================================  ===================================
Fichero   Contenido                              Columnas por fila
========  =====================================  ===================================
``.disp`` Desplazamientos nodales                ID, X, Y, Z, RX, RY, RZ
``.spcf`` Reacciones en apoyos (SPC)             ID, FX, FY, FZ, MX, MY, MZ
``.mpcf`` Fuerzas de restricciones MPC           ID, FX, FY, FZ, MX, MY, MZ
``.strs`` Tensiones por elemento                 ver abajo
``.strn`` Deformaciones por elemento             igual que ``.strs``
``.dens`` Densidad (optimización topológica)     ID, densidad
========  =====================================  ===================================

Columnas de ``.strs`` (según la documentación de OptiStruct):

* Sólidos (3D): ``EID, von Mises, σx, σy, σz, τxy, τyz, τxz``
* Láminas (2D): ``EID, von Mises, σx(Z1), σx(Z2), σy(Z1), σy(Z2), τxy(Z1), τxy(Z2)``
* Barras (1D): ``EID, tensión axial máxima, …``

Cada bloque empieza con una línea ``ITERATION`` (iteración de optimización;
0 en un análisis sin optimizar) y, por subcaso, una cabecera con el número de
subcaso, el número de entidades y el tipo (``LOAD`` = estático lineal).

**Cómo se interpreta cada fila de tensiones.** Una fila de lámina y una de
sólido tienen el mismo número de columnas. Para distinguirlas, el lector
recalcula von Mises con las dos hipótesis y elige la que coincide con la
columna de von Mises del fichero. Si se dispone del ``.fem``, se usa además el
tipo real del elemento. Las filas que no encajan en ninguna (barras, soldaduras)
conservan solo su valor equivalente.

Estado de verificación: la estructura se ha implementado a partir de la
descripción publicada por Altair; no se ha podido contrastar con ficheros
reales en este desarrollo. El lector es tolerante con el orden de las
cabeceras y valida lo que lee (número de filas por bloque, coherencia de von
Mises). Si un fichero real no se lee, el error indica la línea problemática.

Resumen ``.out``
----------------
:func:`read_out` extrae de forma **heurística** (el formato es texto libre y
cambia entre versiones): versión de OptiStruct, mensajes de ERROR y
WARNING, líneas con masa, volumen, compliance y energía, y tablas de modos o
factores de pandeo cuando aparecen.
"""

from __future__ import annotations

import io
import re
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np
import pandas as pd

from fea_results.analysis.derived import von_mises_from_components

NODAL_FILES = {".disp": ("ux", "uy", "uz", "rx", "ry", "rz"),
               ".spcf": ("rfx", "rfy", "rfz", "rmx", "rmy", "rmz"),
               ".mpcf": ("mpcfx", "mpcfy", "mpcfz", "mpcmx", "mpcmy", "mpcmz")}
ELEMENT_FILES = {".strs", ".strn", ".dens"}
ALTAIR_RESULT_EXTS = tuple(NODAL_FILES) + tuple(ELEMENT_FILES)

_NUM = re.compile(r"^[-+]?(\d+\.?\d*|\.\d+)([EeDd][-+]?\d+)?$")
SUBCASE_TYPES = {"LOAD", "MODE", "BUCK", "FREQ", "TRAN", "NLSTAT", "NLOAD", "HEAT", "EIGEN"}


class OptiFormatError(ValueError):
    """El fichero no tiene la estructura esperada."""


def _text(path) -> tuple[str, str]:
    if hasattr(path, "read"):
        raw = path.read()
        return (raw.decode("utf-8", errors="replace") if isinstance(raw, bytes) else raw), getattr(path, "name", "")
    return Path(path).read_text(encoding="utf-8", errors="replace"), str(path)


def parse_blocks(text: str) -> list[dict]:
    """Divide un fichero OPTI en bloques ``{iteration, subcase, type, n, rows}``."""
    blocks: list[dict] = []
    iteration = 0
    cur: dict | None = None
    for lineno, raw in enumerate(text.splitlines(), start=1):
        s = raw.strip()
        if not s or s.startswith(("$", "#")):
            continue
        toks = s.replace(",", " ").split()
        upper = [t.upper() for t in toks]
        if upper[0].startswith("ITER"):
            nums = [t for t in toks[1:] if _NUM.match(t)]
            iteration = int(float(nums[0])) if nums else iteration
            cur = None
            continue
        kw = [t for t in upper if t in SUBCASE_TYPES]
        if kw and all(_NUM.match(t) or t.upper() in SUBCASE_TYPES for t in toks):
            ints = [int(float(t)) for t in toks if _NUM.match(t)]
            cur = {"iteration": iteration, "type": kw[0], "subcase": ints[0] if ints else len(blocks) + 1,
                   "n": ints[1] if len(ints) > 1 else None, "rows": [], "line": lineno}
            blocks.append(cur)
            continue
        if all(_NUM.match(t) for t in toks):
            if cur is None:  # datos sin cabecera: bloque implícito
                cur = {"iteration": iteration, "type": "LOAD", "subcase": 1, "n": None, "rows": [], "line": lineno}
                blocks.append(cur)
            cur["rows"].append([float(t.replace("D", "E").replace("d", "e")) for t in toks])
            continue
        # Línea de texto (título, etc.): se ignora
    for b in blocks:
        if b["n"] is not None and b["rows"] and len(b["rows"]) != b["n"]:
            raise OptiFormatError(
                f"El bloque del subcaso {b['subcase']} (línea {b['line']}) anuncia {b['n']} filas y contiene "
                f"{len(b['rows'])}.")
    return [b for b in blocks if b["rows"]]


def _nodal_frame(rows: list[list[float]], names: tuple[str, ...]) -> pd.DataFrame:
    width = max(len(r) for r in rows)
    if width not in (4, 7):
        raise OptiFormatError(f"Se esperaban 4 o 7 columnas por nodo y hay {width}.")
    arr = np.array([r + [np.nan] * (width - len(r)) for r in rows], float)
    df = pd.DataFrame(arr[:, 1:], columns=list(names[: width - 1]))
    df.insert(0, "id", arr[:, 0].astype(np.int64))
    return df


def _stress_frame(rows: list[list[float]], element_types: dict[int, str] | None = None,
                  rel_tol: float = 0.02) -> tuple[pd.DataFrame, dict]:
    """Interpreta filas de ``.strs`` (sólido o lámina) validando con von Mises."""
    width = max(len(r) for r in rows)
    arr = np.full((len(rows), max(width, 8)), np.nan)
    for i, r in enumerate(rows):
        arr[i, : len(r)] = r
    eid = arr[:, 0].astype(np.int64)
    vm_file = arr[:, 1]
    c = arr[:, 2:8]
    scale = np.maximum(np.abs(vm_file), 1e-9)

    vm3 = von_mises_from_components(c[:, 0], c[:, 1], c[:, 2], c[:, 3], c[:, 4], c[:, 5])
    vz1 = von_mises_from_components(c[:, 0], c[:, 2], 0, c[:, 4])
    vz2 = von_mises_from_components(c[:, 1], c[:, 3], 0, c[:, 5])
    vm2 = np.maximum(vz1, vz2)
    ok3 = np.abs(vm3 - vm_file) / scale <= rel_tol
    ok2 = np.abs(vm2 - vm_file) / scale <= rel_tol

    kind = np.full(len(rows), "otro", dtype=object)
    if element_types:
        fam = np.array([element_types.get(int(e), "") for e in eid], dtype=object)
        kind[np.isin(fam, ["CTETRA", "CPENTA", "CHEXA", "CPYRAM"])] = "sólido"
        kind[np.isin(fam, ["CQUAD4", "CQUADR", "CQUAD8", "CTRIA3", "CTRIAR", "CTRIA6"])] = "lámina"
    undecided = kind == "otro"
    kind[undecided & ok3 & ~ok2] = "sólido"
    kind[undecided & ok2 & ~ok3] = "lámina"
    kind[undecided & ok2 & ok3] = "sólido"  # caso degenerado (p. ej. tensiones nulas)

    df = pd.DataFrame({"id": eid, "von_mises": vm_file, "tipo": kind})
    for col in ("sxx", "syy", "szz", "sxy", "syz", "sxz", "s1", "s2", "s3"):
        df[col] = np.nan
    solid = kind == "sólido"
    df.loc[solid, ["sxx", "syy", "szz", "sxy", "syz", "sxz"]] = c[solid]
    shell = kind == "lámina"
    if shell.any():
        top = vz2[shell] >= vz1[shell]
        sx = np.where(top, c[shell, 1], c[shell, 0])
        sy = np.where(top, c[shell, 3], c[shell, 2])
        txy = np.where(top, c[shell, 5], c[shell, 4])
        centre, rad = (sx + sy) / 2, np.sqrt(((sx - sy) / 2) ** 2 + txy**2)
        p = np.sort(np.column_stack([centre + rad, centre - rad, np.zeros_like(sx)]), axis=1)[:, ::-1]
        df.loc[shell, ["s1", "s2", "s3"]] = p
    mismatch = (solid & ~ok3) | (shell & ~ok2)
    info = {"sólidos": int(solid.sum()), "láminas": int(shell.sum()), "otros": int((kind == "otro").sum()),
            "incoherentes": int(mismatch.sum())}
    return df, info


def read_opti_result(path, element_types: dict[int, str] | None = None, iteration: str | int = "last"
                     ) -> tuple[pd.DataFrame, dict]:
    """Lee ``.disp``, ``.spcf``, ``.mpcf``, ``.strs``, ``.strn`` o ``.dens``.

    Returns
    -------
    (tabla, metadatos). La tabla tiene ``id`` y, si hay varios subcasos,
    ``step`` (``SC<n>``). Solo se conserva una iteración (la última por
    defecto, es decir, el diseño final de una optimización).
    """
    text, name = _text(path)
    ext = Path(name).suffix.lower()
    blocks = parse_blocks(text)
    if not blocks:
        raise OptiFormatError(f"{Path(name).name}: no se han encontrado filas de resultados.")
    its = sorted({b["iteration"] for b in blocks})
    it = its[-1] if iteration == "last" else int(iteration)
    blocks = [b for b in blocks if b["iteration"] == it]
    meta: dict = {"software": "Altair OptiStruct (ASCII OPTI)", "file_type": ext, "iteration": it,
                  "iterations": its, "subcases": [b["subcase"] for b in blocks], "warnings": []}
    frames = []
    for b in blocks:
        if ext in NODAL_FILES:
            df = _nodal_frame(b["rows"], NODAL_FILES[ext])
        elif ext == ".strs":
            df, info = _stress_frame(b["rows"], element_types)
            meta.setdefault("clasificación", []).append(info)
            if info["incoherentes"]:
                meta["warnings"].append(f"Subcaso {b['subcase']}: {info['incoherentes']} elementos cuyo von Mises no "
                                        "coincide con sus componentes (revise el tipo de elemento).")
        elif ext == ".strn":
            w = max(len(r) for r in b["rows"])
            cols = ["id", "eqv_strain", "exx", "eyy", "ezz", "exy", "eyz", "exz"][:w]
            df = pd.DataFrame([r + [np.nan] * (w - len(r)) for r in b["rows"]], columns=cols + [f"c{i}" for i in range(len(cols), w)])
            df["id"] = df["id"].astype(np.int64)
        elif ext == ".dens":
            df = pd.DataFrame([r[:2] for r in b["rows"]], columns=["id", "density"])
            df["id"] = df["id"].astype(np.int64)
        else:
            raise OptiFormatError(f"Extensión no soportada: {ext}")
        df.insert(1, "step", f"SC{b['subcase']}" + ("" if b["type"] == "LOAD" else f" {b['type']}"))
        frames.append(df)
    out = pd.concat(frames, ignore_index=True)
    if out["step"].nunique() == 1:
        out = out.drop(columns="step")
    meta["entity"] = "node" if ext in NODAL_FILES else "element"
    return out, meta


# --------------------------------------------------------------------------
# Resumen .out
# --------------------------------------------------------------------------
@dataclass
class OutSummary:
    source: str = ""
    version: str | None = None
    errors: list[str] = field(default_factory=list)
    warnings: list[str] = field(default_factory=list)
    metrics: pd.DataFrame = field(default_factory=lambda: pd.DataFrame(columns=["magnitud", "valor", "línea"]))
    modes: pd.DataFrame = field(default_factory=pd.DataFrame)
    completed: bool | None = None
    text: str = ""

    @property
    def status(self) -> str:
        if self.errors:
            return "critical"
        if self.warnings:
            return "warning"
        return "ok"


_METRIC_RE = re.compile(
    r"(?P<label>[A-Za-z][A-Za-z .()/_-]*?(mass|volume|compliance|energy|weight|masa|volumen)[A-Za-z .()/_-]*?)"
    r"\s*[=:]?\s+(?P<val>[-+]?\d+\.?\d*(?:[EeDd][-+]?\d+)?)", re.I)
_FLOAT = r"[-+]?\d+\.?\d*(?:[EeDd][-+]?\d+)?"


def read_out(path) -> OutSummary:
    """Extrae la información útil de un ``.out`` de OptiStruct (heurístico, tolerante)."""
    text, name = _text(path)
    s = OutSummary(source=name, text=text)
    if m := re.search(r"OptiStruct\s*(?:Version|v)?\s*([0-9]{2,4}(?:\.[0-9A-Za-z]+)*)", text, re.I):
        s.version = m.group(1)
    lines = text.splitlines()
    for i, ln in enumerate(lines):
        u = ln.upper()
        if "ERROR" in u and not re.search(r"\b0\s+ERROR|NO ERRORS?|ERRORS?\s*:\s*0\b", u):
            msg = " ".join(x.strip() for x in lines[i:i + 3] if x.strip())
            s.errors.append(msg[:300])
        elif "WARNING" in u and not re.search(r"\b0\s+WARNING|NO WARNINGS?|WARNINGS?\s*:\s*0\b", u):
            msg = " ".join(x.strip() for x in lines[i:i + 3] if x.strip())
            s.warnings.append(msg[:300])
    rows = []
    for i, ln in enumerate(lines, start=1):
        for m in _METRIC_RE.finditer(ln):
            try:
                v = float(m.group("val").replace("D", "E").replace("d", "e"))
            except ValueError:
                continue
            rows.append({"magnitud": re.sub(r"\s+", " ", m.group("label")).strip(" .:="), "valor": v, "línea": i})
    s.metrics = pd.DataFrame(rows, columns=["magnitud", "valor", "línea"]).drop_duplicates(["magnitud", "valor"])
    # Tablas de modos/pandeo: cabecera con "Mode" y filas "entero real real..."
    for i, ln in enumerate(lines):
        if re.search(r"\bMode\b", ln, re.I) and re.search(r"Frequency|Eigenvalue|Buckling", ln, re.I):
            tab = []
            for nxt in lines[i + 1:]:
                if re.match(rf"^\s*\d+\s+{_FLOAT}(\s+{_FLOAT})*\s*$", nxt):
                    tab.append([float(t) for t in nxt.split()])
                elif tab:
                    break
            if tab:
                w = max(len(r) for r in tab)
                cols = ["modo"] + [f"valor {k}" for k in range(1, w)]
                s.modes = pd.DataFrame([r + [np.nan] * (w - len(r)) for r in tab], columns=cols)
                s.modes.attrs["cabecera"] = ln.strip()
                break
    low = text.lower()
    if "completed" in low or "finished" in low or "successfully" in low:
        s.completed = not s.errors
    return s


def read_out_text(text: str, name: str = "modelo.out") -> OutSummary:
    f = io.StringIO(text)
    f.name = name
    return read_out(f)
