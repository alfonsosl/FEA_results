"""Lector directo de resultados binarios OP2: Altair OptiStruct y Nastran (MSC, Simcenter/NX).

OptiStruct escribe OP2 de forma nativa si se pide en el fichero ``.fem``
(control de salida ``OUTPUT,OP2``; revise la sintaxis exacta en la ayuda de
su versión de OptiStruct/HyperMesh). El formato ``.h3d`` de Altair es
propietario y no tiene especificación pública: para leer resultados de
OptiStruct fuera de HyperView, pida también el OP2.

La lectura se apoya en `pyNastran <https://github.com/SteveDoyle2/pyNastran>`_
(dependencia opcional: ``pip install "fea-results[altair]"``).

Qué se extrae
-------------
=========================  ==================================================
Tabla OP2                  Columnas
=========================  ==================================================
Geometría (GEOM1)          ``x, y, z`` en el sistema básico (CP resueltos)
``displacements``          ``ux, uy, uz``
``spc_forces``             ``rfx, rfy, rfz``
Tensiones sólidos          ``sxx … sxz`` (+ von Mises, principales)
(CTETRA, CHEXA, CPENTA,
CPYRAM)
Tensiones láminas          ``von_mises, s1, s2, s3`` (fibra más solicitada)
(CQUAD4, CTRIA3, CQUAD8,
CTRIA6, CQUADR, CTRIAR)
=========================  ==================================================

Ubicación (``location``)
------------------------
* ``"node"`` (por defecto): tensiones **promediadas en nodos**. Para sólidos
  se promedian las componentes en las esquinas de los elementos que
  comparten el nodo (lo mismo que hacen por defecto los post-procesadores).
  Para láminas se promedian los invariantes (von Mises y principales),
  porque las componentes vienen en el sistema de cada elemento. Si el OP2
  solo tiene valores en el centro de la lámina, se reparten a sus nodos
  usando la conectividad.
* ``"element"``: una fila por elemento con el valor en el centroide
  (sólidos) o de la fibra más solicitada (láminas), y las coordenadas del
  centroide.

Cada subcaso (y cada instante de un análisis transitorio o no lineal) se
convierte en un paso (columna ``step``).

Unidades: el OP2 no guarda unidades. En OptiStruct es habitual trabajar en
N-mm-MPa (t-mm-s), pero indíquelas siempre al cargar si su modelo usa otro
sistema.
"""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd

from fea_results.analysis.derived import principal_stresses, von_mises_from_components

SOLID_TABLES = ("ctetra_stress", "chexa_stress", "cpenta_stress", "cpyram_stress")
SHELL_TABLES = ("cquad4_stress", "ctria3_stress", "cquad8_stress", "ctria6_stress", "cquadr_stress", "ctriar_stress")
SOLID_COLS = ["sxx", "syy", "szz", "sxy", "syz", "sxz"]  # orden OP2: oxx, oyy, ozz, txy, tyz, txz


def _require_pynastran():
    try:
        import pyNastran  # noqa: F401
    except ImportError as exc:  # pragma: no cover - depende del entorno
        import sys

        extra = ""
        if sys.version_info >= (3, 13):
            extra = (" pyNastran exige numpy<2, que no está disponible para Python ≥ 3.13: cree el entorno "
                     "con Python 3.12 (py -3.12 -m venv .venv) para leer OP2.")
        raise ImportError(
            "Para leer OP2 (OptiStruct/Nastran) instale pyNastran: pip install \"fea-results[altair]\"." + extra
        ) from exc


def _get_table(model, name: str) -> dict:
    """Devuelve ``{subcaso: objeto}`` para una tabla de resultados (compatible con varias versiones)."""
    for path in (f"stress.{name}", name):
        try:
            res = model.get_result(path)
            if isinstance(res, dict):
                return res
        except (AttributeError, KeyError, NotImplementedError):
            pass
    res = getattr(getattr(getattr(model, "op2_results", None), "stress", None), name, None)
    if isinstance(res, dict):
        return res
    return getattr(model, name, {}) or {}


def _steps_of(obj, subcase) -> list[tuple[int, str, float | None]]:
    """(índice de tiempo, etiqueta de paso, valor de tiempo) para un objeto de resultados."""
    n = int(getattr(obj, "ntimes", 1) or 1)
    times = np.atleast_1d(getattr(obj, "_times", [None] * n))
    sc = subcase[0] if isinstance(subcase, tuple) else subcase
    out = []
    for i in range(n):
        t = times[i] if i < len(times) else None
        t = None if t is None or (isinstance(t, float) and np.isnan(t)) else float(t)
        label = f"SC{sc}" if n == 1 or t is None else f"SC{sc} t={t:g}"
        out.append((i, label, t))
    return out


def node_coordinates(model) -> pd.DataFrame:
    """Coordenadas nodales en el sistema básico (resuelve los sistemas CP)."""
    nodes = getattr(model, "nodes", None) or {}
    if not nodes:
        return pd.DataFrame(columns=["id", "x", "y", "z"])
    nids = np.array(sorted(nodes), dtype=np.int64)
    try:
        xyz = np.asarray(model.get_xyz_in_coord(cid=0), float)
        if xyz.shape[0] != nids.size:
            raise ValueError
    except Exception:  # noqa: BLE001 - respaldo sin transformación de sistemas
        xyz = np.array([nodes[n].xyz for n in nids], float)
        if any(getattr(nodes[n], "cp", 0) not in (0, None) for n in nids):
            raise ValueError("Hay nodos con sistema CP ≠ 0 y no se han podido transformar al básico.")
    return pd.DataFrame({"id": nids, "x": xyz[:, 0], "y": xyz[:, 1], "z": xyz[:, 2]})


def _element_nodes(model) -> dict[int, list[int]]:
    elems = getattr(model, "elements", None) or {}
    out = {}
    for eid, e in elems.items():
        try:
            out[int(eid)] = [int(n) for n in e.node_ids if n]
        except AttributeError:
            continue
    return out


def _solid_frame(obj, itime: int, location: str) -> pd.DataFrame:
    en = np.asarray(obj.element_node)
    data = np.asarray(obj.data[itime])
    df = pd.DataFrame(data[:, :6], columns=SOLID_COLS)
    df["eid"], df["nid"] = en[:, 0], en[:, 1]
    if location == "element":
        sub = df[df["nid"] == 0].drop(columns="nid").rename(columns={"eid": "id"})
    else:
        sub = df[df["nid"] > 0].drop(columns="eid").rename(columns={"nid": "id"})
    return sub


def _shell_frame(obj, itime: int, location: str, conn: dict[int, list[int]]) -> tuple[pd.DataFrame, bool]:
    """Invariantes de lámina por (elemento, nodo) tomando la fibra con mayor von Mises."""
    en = np.asarray(obj.element_node)
    data = np.asarray(obj.data[itime])
    # columnas OP2: fiber_distance, oxx, oyy, txy, angle, omax, omin, von_mises
    df = pd.DataFrame({"eid": en[:, 0], "nid": en[:, 1], "omax": data[:, 5], "omin": data[:, 6], "von_mises": data[:, 7]})
    df = df.loc[df.groupby(["eid", "nid"])["von_mises"].idxmax()]
    p = np.sort(np.column_stack([df["omax"], df["omin"], np.zeros(len(df))]), axis=1)[:, ::-1]
    df["s1"], df["s2"], df["s3"] = p[:, 0], p[:, 1], p[:, 2]
    df = df.drop(columns=["omax", "omin"])
    if location == "element":
        return df[df["nid"] == 0].drop(columns="nid").rename(columns={"eid": "id"}), False
    corners = df[df["nid"] > 0]
    if len(corners):
        return corners.drop(columns="eid").rename(columns={"nid": "id"}), False
    # Solo centroide: repartir a los nodos del elemento
    cen = df[df["nid"] == 0].set_index("eid")
    rows = [(n, *cen.loc[e, ["von_mises", "s1", "s2", "s3"]]) for e in cen.index for n in conn.get(int(e), [])]
    return pd.DataFrame(rows, columns=["id", "von_mises", "s1", "s2", "s3"]), True


def _finish_solid_nodal(df: pd.DataFrame) -> pd.DataFrame:
    """Tras promediar componentes, recalcula von Mises y principales (solo filas con componentes)."""
    if df.empty or "sxx" not in df:
        return df
    comp = df[SOLID_COLS].to_numpy(float)
    ok = np.isfinite(comp).all(axis=1)
    if ok.any():
        vm = von_mises_from_components(*comp[ok].T)
        p = principal_stresses(*comp[ok].T)
        for c in ("von_mises", "s1", "s2", "s3"):
            if c not in df:
                df[c] = np.nan
        df.loc[ok, "von_mises"] = vm
        df.loc[ok, ["s1", "s2", "s3"]] = p
    return df


def op2_to_dataframe(model, location: str = "node", coords: pd.DataFrame | None = None) -> tuple[pd.DataFrame, dict]:
    """Convierte un modelo OP2 ya leído (objeto de pyNastran) en una tabla canónica."""
    if location not in ("node", "element"):
        raise ValueError("location debe ser 'node' o 'element'.")
    meta: dict = {"software": "OP2 (OptiStruct/Nastran)", "location": location, "tables": [], "warnings": []}
    conn = _element_nodes(model)
    if coords is None:
        coords = node_coordinates(model)
    if coords.empty:
        meta["warnings"].append("El OP2 no contiene geometría: indique el .fem/.bdf (parámetro deck) para tener "
                                "coordenadas.")

    frames: dict[tuple, list[pd.DataFrame]] = {}
    times: dict[tuple, float | None] = {}

    def add(key, df):
        frames.setdefault(key, []).append(df)

    for table, cols in (("displacements", ["ux", "uy", "uz"]), ("spc_forces", ["rfx", "rfy", "rfz"])):
        res = getattr(model, table, {}) or {}
        for sc, obj in res.items():
            meta["tables"].append(table)
            ng = np.asarray(obj.node_gridtype)
            grid = ng[:, 1] == 1  # solo nodos GRID (no puntos escalares)
            for i, label, t in _steps_of(obj, sc):
                d = np.asarray(obj.data[i])[grid, :3]
                df = pd.DataFrame(d, columns=cols)
                df.insert(0, "id", ng[grid, 0])
                if location == "element":
                    continue  # magnitudes nodales: se usan solo en ubicación nodal
                key = (sc if not isinstance(sc, tuple) else sc[0], i, label)
                times[key] = t
                add(key, df.groupby("id", as_index=False).mean())

    distributed = False
    for group, names in (("solid", SOLID_TABLES), ("shell", SHELL_TABLES)):
        for name in names:
            res = _get_table(model, name)
            for sc, obj in res.items():
                meta["tables"].append(name)
                for i, label, t in _steps_of(obj, sc):
                    key = (sc if not isinstance(sc, tuple) else sc[0], i, label)
                    times[key] = t
                    if group == "solid":
                        add(key, ("stress", _solid_frame(obj, i, location)))
                    else:
                        df, dist = _shell_frame(obj, i, location, conn)
                        distributed |= dist
                        add(key, ("stress", df))
    if distributed:
        meta["warnings"].append("Láminas con resultados solo en el centro: se han repartido a los nodos por "
                                "conectividad (pida salida en esquinas, p. ej. STRESS(CORNER), para más precisión).")

    if not frames:
        raise ValueError("El OP2 no contiene desplazamientos, reacciones ni tensiones reconocidas.")

    out = []
    for key in sorted(frames, key=lambda k: (k[0], k[1])):
        parts = frames[key]
        nodal = [p for p in parts if not isinstance(p, tuple)]
        stress = [p[1] for p in parts if isinstance(p, tuple)]
        merged = None
        for p in nodal:
            merged = p if merged is None else merged.merge(p, on="id", how="outer")
        if stress:
            st = pd.concat(stress, ignore_index=True).groupby("id", as_index=False).mean(numeric_only=True)
            st = _finish_solid_nodal(st)
            merged = st if merged is None else merged.merge(st, on="id", how="outer")
        merged.insert(1, "step", key[2])
        if times.get(key) is not None:
            merged.insert(2, "time", times[key])
        out.append(merged)
    df = pd.concat(out, ignore_index=True)

    if not coords.empty:
        if location == "node":
            df = df.merge(coords, on="id", how="left")
        else:
            cidx = coords.set_index("id")
            cent = {e: cidx.loc[[n for n in ns if n in cidx.index], ["x", "y", "z"]].mean().to_numpy()
                    for e, ns in conn.items()}
            c = pd.DataFrame([(e, *v) for e, v in cent.items()], columns=["id", "x", "y", "z"])
            df = df.merge(c, on="id", how="left")
    if df["step"].nunique() == 1:
        df = df.drop(columns=[c for c in ("step", "time") if c in df])
    meta["tables"] = sorted(set(meta["tables"]))
    return df, meta


def read_deck_coordinates(path: str | Path) -> pd.DataFrame:
    """Coordenadas de un fichero de entrada Nastran/OptiStruct (``.fem``, ``.bdf``, ``.dat``).

    Primero intenta pyNastran (resuelve sistemas CP). Si falla (tarjetas
    específicas de OptiStruct que pyNastran no admite), lee directamente las
    tarjetas GRID en campo corto, largo (``GRID*``) o libre (comas); en ese
    caso solo se admiten nodos con CP = 0.
    """
    try:
        from pyNastran.bdf.bdf import read_bdf

        model = read_bdf(str(path), xref=True, debug=None, punch=False)
        return node_coordinates(model)
    except Exception:  # noqa: BLE001
        pass
    return _parse_grids(Path(path))


def _parse_grids(path: Path) -> pd.DataFrame:
    def f(s: str) -> float:
        s = s.strip()
        if not s:
            return 0.0
        # Notación Nastran sin 'E': 1.5-3 → 1.5E-3
        import re

        s = re.sub(r"(?<=[0-9.])([+-])(?=\d)", r"E\1", s) if "e" not in s.lower() else s
        return float(s)

    rows = []
    lines = path.read_text(encoding="utf-8", errors="replace").splitlines()
    i = 0
    while i < len(lines):
        ln = lines[i]
        up = ln.upper()
        if up.startswith("GRID*"):
            nxt = lines[i + 1] if i + 1 < len(lines) else ""
            nid, cp = int(ln[8:24]), ln[24:40].strip()
            x, y, z = f(ln[40:56]), f(ln[56:72]), f(nxt[8:24])
            rows.append((nid, int(cp or 0), x, y, z))
            i += 2
            continue
        if up.startswith("GRID"):
            if "," in ln:
                t = [s.strip() for s in ln.split(",")]
                t += [""] * 6
                rows.append((int(t[1]), int(t[2] or 0), f(t[3]), f(t[4]), f(t[5])))
            else:
                rows.append((int(ln[8:16]), int(ln[16:24].strip() or 0), f(ln[24:32]), f(ln[32:40]), f(ln[40:48])))
        i += 1
    df = pd.DataFrame(rows, columns=["id", "cp", "x", "y", "z"])
    if (df["cp"] != 0).any():
        raise ValueError("El fichero tiene nodos con CP ≠ 0; instale/actualice pyNastran para transformarlos.")
    return df.drop(columns="cp")


def read_op2(path: str | Path, location: str = "node", deck: str | Path | None = None) -> tuple[pd.DataFrame, dict]:
    """Lee un OP2 de OptiStruct/Nastran. Devuelve (tabla canónica, metadatos).

    Parameters
    ----------
    deck:
        Fichero de entrada (``.fem``/``.bdf``) para obtener coordenadas si el OP2
        no incluye la geometría.
    """
    _require_pynastran()
    from pyNastran.op2.op2 import read_op2 as _read
    from pyNastran.op2.op2_geom import read_op2_geom

    try:
        model = read_op2_geom(str(path), debug=None, build_dataframe=False)
    except Exception:  # noqa: BLE001 - geometría no legible: solo resultados
        model = _read(str(path), debug=None, build_dataframe=False)
    coords = read_deck_coordinates(deck) if deck else None
    return op2_to_dataframe(model, location=location, coords=coords)
