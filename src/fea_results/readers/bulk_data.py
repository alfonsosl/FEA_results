"""Lector ligero de ficheros de entrada Nastran / Altair OptiStruct (``.fem``, ``.bdf``, ``.dat``, ``.nas``).

No depende de pyNastran (funciona también en Python ≥ 3.13). Extrae lo que el
post-proceso necesita del modelo:

* **Nodos** (``GRID``), con transformación de sistemas ``CORD2R``, ``CORD2C`` y
  ``CORD2S`` definidos respecto al sistema básico.
* **Elementos**: tipo, propiedad y conectividad (sólidos, láminas, barras,
  muelles, rígidos).
* **Materiales** ``MAT1`` (E, G, ν, ρ y admisibles ST/SC/SS) y propiedades
  ``PSHELL``/``PSOLID``/``PBAR``/``PBEAM``/``PROD``.
* **Cargas**: resultante de ``FORCE``/``MOMENT`` por conjunto, incluidas las
  combinaciones ``LOAD``. Las cargas distribuidas (``PLOAD4``, ``GRAV``…) se
  cuentan pero **no** se suman a la resultante; se avisa.
* **Restricciones**: nodos con ``SPC``/``SPC1``.
* **Subcasos** del *case control* (``SUBCASE``, ``LABEL``, ``LOAD``, ``SPC``).
* **Volumen y masa** estimados de sólidos lineales (tetra, penta, hexa) y
  láminas (tria, quad) con su espesor.

Formatos de campo admitidos: corto (8 caracteres), largo (``GRID*``, 16
caracteres) y libre (comas), con líneas de continuación. Se siguen las
tarjetas ``INCLUDE`` relativas al fichero.
"""

from __future__ import annotations

import io
import re
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np
import pandas as pd

#: Tarjeta de elemento → (familia, nº mínimo de nodos, nº máximo de nodos, ¿tiene PID?)
ELEMENT_CARDS: dict[str, tuple[str, int, int, bool]] = {
    "CTETRA": ("sólido", 4, 10, True), "CPENTA": ("sólido", 6, 15, True), "CHEXA": ("sólido", 8, 20, True),
    "CPYRAM": ("sólido", 5, 13, True),
    "CQUAD4": ("lámina", 4, 4, True), "CQUADR": ("lámina", 4, 4, True), "CQUAD8": ("lámina", 4, 8, True),
    "CTRIA3": ("lámina", 3, 3, True), "CTRIAR": ("lámina", 3, 3, True), "CTRIA6": ("lámina", 3, 6, True),
    "CBAR": ("viga", 2, 2, True), "CBEAM": ("viga", 2, 2, True), "CROD": ("viga", 2, 2, True),
    "CONROD": ("viga", 2, 2, False), "CBUSH": ("muelle", 1, 2, True), "CELAS1": ("muelle", 1, 2, True),
    "CELAS2": ("muelle", 1, 2, False), "CWELD": ("unión", 2, 2, True), "CGAP": ("contacto", 2, 2, True),
    "CONM2": ("masa", 1, 1, False),
}
RIGID_CARDS = {"RBE2", "RBE3", "RBAR", "RBAR1", "RROD", "RJOINT"}
DISTRIBUTED_LOADS = {"PLOAD", "PLOAD1", "PLOAD2", "PLOAD4", "GRAV", "RFORCE", "TEMP", "TEMPD", "ACCEL", "ACCEL1"}

_NUM_FIX = re.compile(r"(?<=[0-9.])([+-])(?=\d)")


def nastran_float(s: str) -> float:
    """Convierte reales Nastran: ``1.5-3``, ``-.5+2``, ``1.0D+3``, ``7.`` → float."""
    s = s.strip().upper().replace("D", "E")
    if not s:
        return 0.0
    if "E" not in s:
        s = _NUM_FIX.sub(r"E\1", s)
    return float(s)


def _int(s: str) -> int | None:
    s = s.strip()
    if not s:
        return None
    try:
        return int(s)
    except ValueError:
        try:
            v = nastran_float(s)
        except ValueError:
            return None
        return int(v) if v == int(v) else None


def _float(s: str) -> float | None:
    s = s.strip()
    if not s:
        return None
    try:
        return nastran_float(s)
    except ValueError:
        return None


@dataclass
class ModelInfo:
    """Información del modelo extraída del fichero de entrada."""

    source: str = ""
    nodes: pd.DataFrame = field(default_factory=lambda: pd.DataFrame(columns=["id", "x", "y", "z"]))
    elements: dict[int, tuple[str, int | None, list[int]]] = field(default_factory=dict)
    materials: pd.DataFrame = field(default_factory=pd.DataFrame)
    properties: dict[int, dict] = field(default_factory=dict)
    load_sets: dict[int, np.ndarray] = field(default_factory=dict)
    subcases: list[dict] = field(default_factory=list)
    spc_nodes: set[int] = field(default_factory=set)
    card_counts: dict[str, int] = field(default_factory=dict)
    volume: float | None = None
    mass: float | None = None
    warnings: list[str] = field(default_factory=list)

    # ---- resúmenes --------------------------------------------------------
    def element_summary(self) -> pd.DataFrame:
        """Recuento de elementos por tipo y familia."""
        rows: dict[str, int] = {}
        for t, _, _ in self.elements.values():
            rows[t] = rows.get(t, 0) + 1
        df = pd.DataFrame([{"tipo": t, "familia": ELEMENT_CARDS.get(t, ("rígido" if t in RIGID_CARDS else "otro",))[0],
                            "cantidad": n} for t, n in sorted(rows.items())])
        return df

    def load_resultant(self, sid: int | None = None) -> np.ndarray | None:
        """Resultante (Fx, Fy, Fz) de un conjunto de carga; por defecto el del primer subcaso."""
        if sid is None:
            sids = [s.get("load") for s in self.subcases if s.get("load")]
            sid = sids[0] if sids else (next(iter(self.load_sets)) if len(self.load_sets) == 1 else None)
        if sid is None or sid not in self.load_sets:
            return None
        return self.load_sets[sid][:3]

    def element_centroids(self) -> pd.DataFrame:
        """Coordenadas del centroide de cada elemento (media de sus nodos)."""
        if self.nodes.empty:
            return pd.DataFrame(columns=["id", "x", "y", "z"])
        idx = {int(n): i for i, n in enumerate(self.nodes["id"])}
        xyz = self.nodes[["x", "y", "z"]].to_numpy(float)
        rows = []
        for eid, (_, _, ns) in self.elements.items():
            ii = [idx[n] for n in ns if n in idx]
            if ii:
                c = xyz[ii].mean(axis=0)
                rows.append((eid, c[0], c[1], c[2]))
        return pd.DataFrame(rows, columns=["id", "x", "y", "z"])

    def summary_table(self) -> pd.DataFrame:
        rows = [("Nodos", len(self.nodes)), ("Elementos", len(self.elements)),
                ("Materiales", len(self.materials)), ("Propiedades", len(self.properties)),
                ("Subcasos", len(self.subcases)), ("Nodos restringidos (SPC)", len(self.spc_nodes))]
        if self.volume is not None:
            rows.append(("Volumen estimado [unid. long.³]", f"{self.volume:.6g}"))
        if self.mass is not None:
            rows.append(("Masa estimada [unid. masa]", f"{self.mass:.6g}"))
        return pd.DataFrame(rows, columns=["concepto", "valor"])


# --------------------------------------------------------------------------
# Tokenizado de tarjetas
# --------------------------------------------------------------------------
def _split_fixed(line: str, large: bool) -> list[str]:
    body = line[8:72]
    w = 16 if large else 8
    return [body[i:i + w] for i in range(0, len(body), w)]


def _iter_cards(lines: list[str]):
    """Genera (nombre, campos) agrupando continuaciones. Los campos excluyen el nombre."""
    name, fields = None, []

    def is_cont(ln: str) -> bool:
        return ln[:1] in ("+", "*") or (ln[:1] == " " and ln[:8].strip() == "" and ln.strip() != "") or ln.startswith(",")

    for raw in lines:
        ln = raw.rstrip("\n").split("$", 1)[0].rstrip()
        if not ln.strip():
            continue
        if name is not None and is_cont(ln):
            if "," in ln:
                fields += [t.strip() for t in ln.split(",")[1:]]
            else:
                fields += _split_fixed(ln, ln.startswith("*"))
            continue
        if name is not None:
            yield name, fields
        if "," in ln:  # campo libre
            toks = [t.strip() for t in ln.split(",")]
            name, fields = toks[0].upper().rstrip("*"), toks[1:]
        else:
            head = ln[:8].strip().upper()
            large = head.endswith("*")
            name, fields = head.rstrip("*"), _split_fixed(ln, large)
    if name is not None:
        yield name, fields


def _read_lines(path: Path, seen: set | None = None) -> tuple[list[str], list[str]]:
    """Lee un fichero siguiendo INCLUDE. Devuelve (líneas, avisos)."""
    seen = seen or set()
    warns: list[str] = []
    if path in seen:
        return [], warns
    seen.add(path)
    text = path.read_text(encoding="utf-8", errors="replace").splitlines()
    out: list[str] = []
    for ln in text:
        m = re.match(r"^\s*INCLUDE\s+['\"]?([^'\"]+)['\"]?", ln, re.I)
        if m:
            inc = (path.parent / m.group(1).strip()).resolve()
            if inc.exists():
                sub, w = _read_lines(inc, seen)
                out += sub
                warns += w
            else:
                warns.append(f"INCLUDE no encontrado: {m.group(1)}")
            continue
        out.append(ln)
    return out, warns


# --------------------------------------------------------------------------
# Sistemas de coordenadas
# --------------------------------------------------------------------------
def _cord_matrix(a: np.ndarray, b: np.ndarray, c: np.ndarray) -> np.ndarray:
    ez = b - a
    ez = ez / np.linalg.norm(ez)
    ex = c - a
    ex = ex - ez * np.dot(ex, ez)
    ex = ex / np.linalg.norm(ex)
    ey = np.cross(ez, ex)
    return np.column_stack([ex, ey, ez])  # columnas = ejes locales en básico


def _to_basic(kind: str, origin: np.ndarray, rot: np.ndarray, p: np.ndarray) -> np.ndarray:
    if kind == "C":  # (R, θ[grados], Z)
        r, th, z = p[:, 0], np.radians(p[:, 1]), p[:, 2]
        p = np.column_stack([r * np.cos(th), r * np.sin(th), z])
    elif kind == "S":  # (R, θ, φ) en grados
        r, th, ph = p[:, 0], np.radians(p[:, 1]), np.radians(p[:, 2])
        p = np.column_stack([r * np.sin(th) * np.cos(ph), r * np.sin(th) * np.sin(ph), r * np.cos(th)])
    return origin + p @ rot.T


# --------------------------------------------------------------------------
# Lectura principal
# --------------------------------------------------------------------------
def read_bulk_data(path: str | Path | io.IOBase) -> ModelInfo:
    """Lee un fichero de entrada Nastran/OptiStruct y devuelve un :class:`ModelInfo`."""
    if hasattr(path, "read"):
        raw = path.read()
        text = raw.decode("utf-8", errors="replace") if isinstance(raw, bytes) else raw
        lines, warns = text.splitlines(), []
        name = getattr(path, "name", "fichero")
    else:
        p = Path(path)
        lines, warns = _read_lines(p.resolve())
        name = str(p)
    info = ModelInfo(source=name, warnings=list(warns))

    # ---- case control (antes de BEGIN BULK) -----------------------------------
    bulk_start = 0
    for i, ln in enumerate(lines):
        if re.match(r"^\s*BEGIN\s+BULK", ln, re.I):
            bulk_start = i + 1
            break
    current: dict | None = None
    for ln in lines[:bulk_start]:
        s = ln.split("$", 1)[0].strip()
        if m := re.match(r"^SUBCASE\s+(\d+)", s, re.I):
            current = {"id": int(m.group(1)), "label": "", "load": None, "spc": None}
            info.subcases.append(current)
        elif current is not None and (m := re.match(r"^(LABEL|SUBTITLE)\s*=?\s*(.*)$", s, re.I)):
            current["label"] = current["label"] or m.group(2).strip()
        elif current is not None and (m := re.match(r"^(LOAD|SPC)\s*=\s*(\d+)", s, re.I)):
            current[m.group(1).lower()] = int(m.group(2))

    # ---- bulk data -----------------------------------------------------------------
    grids: dict[int, tuple[int, float, float, float]] = {}
    cords: dict[int, tuple[str, int, np.ndarray, np.ndarray, np.ndarray]] = {}
    mats: list[dict] = []
    forces: dict[int, np.ndarray] = {}
    combos: dict[int, tuple[float, list[tuple[float, int]]]] = {}
    counts: dict[str, int] = {}

    for card, f in _iter_cards(lines[bulk_start:] if bulk_start else lines):
        counts[card] = counts.get(card, 0) + 1
        f = f + [""] * 24
        try:
            if card == "GRID":
                nid = _int(f[0])
                cp = _int(f[1]) or 0
                grids[nid] = (cp, _float(f[2]) or 0.0, _float(f[3]) or 0.0, _float(f[4]) or 0.0)
            elif card in ("CORD2R", "CORD2C", "CORD2S"):
                cid, rid = _int(f[0]), _int(f[1]) or 0
                vals = [_float(v) or 0.0 for v in f[2:11]]
                a, b, c = np.array(vals[0:3]), np.array(vals[3:6]), np.array(vals[6:9])
                cords[cid] = (card[-1], rid, a, b, c)
            elif card in ELEMENT_CARDS:
                fam, nmin, nmax, has_pid = ELEMENT_CARDS[card]
                eid = _int(f[0])
                pid = _int(f[1]) if has_pid else None
                start = 2 if has_pid else 1
                ns = [_int(v) for v in f[start:start + nmax]]
                ns = [n for n in ns if n]
                if card in ("CBAR", "CBEAM", "CBUSH"):
                    ns = ns[:2]
                info.elements[eid] = (card, pid, ns)
            elif card in RIGID_CARDS:
                eid = _int(f[0])
                ns = [n for n in (_int(v) for v in f[1:24]) if n and n > 0]
                info.elements[eid] = (card, None, ns)
            elif card == "MAT1":
                mats.append({"MID": _int(f[0]), "E": _float(f[1]), "G": _float(f[2]), "NU": _float(f[3]),
                             "RHO": _float(f[4]), "A": _float(f[5]), "TREF": _float(f[6]), "GE": _float(f[7]),
                             "ST": _float(f[8]), "SC": _float(f[9]), "SS": _float(f[10])})
            elif card in ("PSHELL", "PSOLID", "PBAR", "PBEAM", "PROD", "PCOMP", "PBUSH", "PELAS", "PWELD"):
                pid = _int(f[0])
                entry = {"tipo": card, "MID": _int(f[1]) if card != "PCOMP" else None}
                if card == "PSHELL":
                    entry["T"] = _float(f[2])
                info.properties[pid] = entry
            elif card in ("FORCE", "MOMENT"):
                sid, cid = _int(f[0]), _int(f[2]) or 0
                mag = _float(f[3]) or 0.0
                vec = np.array([_float(f[4]) or 0.0, _float(f[5]) or 0.0, _float(f[6]) or 0.0]) * mag
                if cid in cords:
                    kind, _, a, b, c = cords[cid]
                    vec = _cord_matrix(a, b, c) @ vec if kind == "R" else vec
                    if kind != "R":
                        info.warnings.append(f"{card} en sistema no cartesiano (CID {cid}): se suma sin transformar.")
                acc = forces.setdefault(sid, np.zeros(6))
                if card == "FORCE":
                    acc[:3] += vec
                else:
                    acc[3:] += vec
            elif card == "LOAD":
                sid, s = _int(f[0]), _float(f[1]) or 1.0
                pairs = []
                vals = [v for v in f[2:] if v.strip()]
                for k in range(0, len(vals) - 1, 2):
                    si, li = _float(vals[k]), _int(vals[k + 1])
                    if si is not None and li:
                        pairs.append((si, li))
                combos[sid] = (s, pairs)
            elif card == "SPC1":
                comp = f[1]
                vals = [v.strip() for v in f[2:] if v.strip()]
                if len(vals) >= 3 and vals[1].upper() == "THRU":
                    a, b = _int(vals[0]), _int(vals[2])
                    info.spc_nodes.update(range(a, b + 1))
                else:
                    info.spc_nodes.update(n for n in (_int(v) for v in vals) if n)
                del comp  # grados de libertad restringidos: no se usan en el post-proceso
            elif card == "SPC":
                for k in (1, 4):
                    n = _int(f[k])
                    if n:
                        info.spc_nodes.add(n)
        except (ValueError, TypeError, IndexError) as exc:
            info.warnings.append(f"Tarjeta {card} no interpretada ({exc}).")
    info.card_counts = counts

    # ---- coordenadas en el sistema básico ------------------------------------------
    if grids:
        ids = np.array(list(grids), dtype=np.int64)
        arr = np.array([grids[i][1:] for i in ids], float)
        cps = np.array([grids[i][0] for i in ids])
        for cp in set(cps) - {0}:
            if cp not in cords:
                info.warnings.append(f"Sistema CP {cp} no definido: coordenadas sin transformar.")
                continue
            kind, rid, a, b, c = cords[cp]
            if rid != 0:
                info.warnings.append(f"Sistema {cp} referido a otro sistema ({rid}): no se transforma.")
                continue
            m = cps == cp
            arr[m] = _to_basic(kind, a, _cord_matrix(a, b, c), arr[m])
        info.nodes = pd.DataFrame({"id": ids, "x": arr[:, 0], "y": arr[:, 1], "z": arr[:, 2]}).sort_values("id",
                                                                                                          ignore_index=True)

    info.materials = pd.DataFrame(mats)
    # ---- cargas: FORCE/MOMENT y combinaciones LOAD ----------------------------------
    info.load_sets = {sid: v.copy() for sid, v in forces.items()}
    for sid, (s, pairs) in combos.items():
        tot = np.zeros(6)
        for si, li in pairs:
            if li in forces:
                tot += si * forces[li]
        info.load_sets[sid] = s * tot
    dist = {c: n for c, n in counts.items() if c in DISTRIBUTED_LOADS}
    if dist:
        info.warnings.append("Cargas distribuidas no incluidas en la resultante: "
                             + ", ".join(f"{c} ×{n}" for c, n in dist.items()) + ".")

    _estimate_mass(info)
    return info


def _tet_volume(p: np.ndarray) -> float:
    return abs(np.linalg.det(np.array([p[1] - p[0], p[2] - p[0], p[3] - p[0]]))) / 6.0


# Descomposición en tetraedros de penta y hexa lineales (índices locales)
_PENTA_TETS = [(0, 1, 2, 3), (1, 2, 3, 4), (2, 3, 4, 5)]
_HEXA_TETS = [(0, 1, 3, 4), (1, 2, 3, 6), (1, 4, 5, 6), (3, 4, 6, 7), (1, 3, 4, 6)]


def _estimate_mass(info: ModelInfo) -> None:
    if info.nodes.empty or not info.elements:
        return
    idx = {int(n): i for i, n in enumerate(info.nodes["id"])}
    xyz = info.nodes[["x", "y", "z"]].to_numpy(float)
    rho = {}
    if not info.materials.empty and "MID" in info.materials:
        rho = {int(r.MID): r.RHO for r in info.materials.itertuples() if r.MID is not None}
    vol_tot, mass_tot, has_rho = 0.0, 0.0, bool(rho)
    for card, pid, ns in info.elements.values():
        try:
            p = xyz[[idx[n] for n in ns]]
        except KeyError:
            continue
        v = 0.0
        if card == "CTETRA":
            v = _tet_volume(p[:4])
        elif card == "CPENTA" and len(p) >= 6:
            v = sum(_tet_volume(p[list(t)]) for t in _PENTA_TETS)
        elif card == "CHEXA" and len(p) >= 8:
            v = sum(_tet_volume(p[list(t)]) for t in _HEXA_TETS)
        elif card in ("CTRIA3", "CTRIAR", "CTRIA6", "CQUAD4", "CQUADR", "CQUAD8"):
            t = (info.properties.get(pid) or {}).get("T")
            if not t:
                continue
            k = 3 if card.startswith("CTRIA") else 4
            q = p[:k]
            area = 0.5 * np.linalg.norm(np.cross(q[1] - q[0], q[2] - q[0]))
            if k == 4:
                area += 0.5 * np.linalg.norm(np.cross(q[2] - q[0], q[3] - q[0]))
            v = area * t
        else:
            continue
        vol_tot += v
        mid = (info.properties.get(pid) or {}).get("MID")
        r = rho.get(mid)
        if r:
            mass_tot += r * v
    info.volume = vol_tot or None
    info.mass = mass_tot if has_rho and mass_tot > 0 else None
