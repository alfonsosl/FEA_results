"""Carga conjunta de los ficheros de un cálculo de Altair OptiStruct.

Un cálculo de OptiStruct deja varios ficheros con el mismo nombre base.
:func:`load_altair` recibe cualquier combinación y los une en un único
:class:`~fea_results.model.ResultSet`:

===============================  =============================================
Fichero                          Uso
===============================  =============================================
``.fem`` (``.bdf .dat .nas``)    Modelo: coordenadas, conectividad, materiales,
                                 cargas aplicadas, apoyos, subcasos, masa
``.op2``                         Resultados binarios completos (pyNastran)
``.disp``                        Desplazamientos (ASCII OPTI)
``.spcf`` / ``.mpcf``            Reacciones SPC / fuerzas MPC (ASCII OPTI)
``.strs`` / ``.strn``            Tensiones / deformaciones por elemento (ASCII)
``.dens``                        Densidades de optimización topológica
``.out``                         Resumen del cálculo: versión, errores, avisos,
                                 masa, volumen, compliance, modos
===============================  =============================================

No legibles (formatos propietarios binarios sin especificación pública):
``.h3d`` (HyperView), ``.res`` (HyperMesh). Otros ficheros que genera
OptiStruct (``.stat``, ``.hgdata``, ``.mvw``, ``.html``, ``.sh``, ``.grid``,
``.oss``) son de sesión, tiempos u optimización de forma y no contienen
resultados de tensiones.
"""

from __future__ import annotations

from pathlib import Path

import pandas as pd

from fea_results.readers.bulk_data import ModelInfo, read_bulk_data
from fea_results.readers.optistruct_ascii import ALTAIR_RESULT_EXTS, NODAL_FILES, OutSummary, read_opti_result, read_out

DECK_EXTS = (".fem", ".bdf", ".dat", ".nas")
ALTAIR_EXTS = DECK_EXTS + (".op2", ".out") + ALTAIR_RESULT_EXTS
UNREADABLE = {
    ".h3d": "formato binario propietario de HyperView sin especificación pública: pida también salida OP2 u OPTI",
    ".res": "resultados binarios de HyperMesh (propietario): pida salida OP2 u OPTI",
}

#: Tabla informativa de soporte (se muestra en la app y en la documentación).
SUPPORT_TABLE = pd.DataFrame([
    (".fem / .bdf / .dat", "Modelo (entrada)", "Sí", "Nodos, elementos, materiales, cargas, apoyos, masa"),
    (".op2", "Resultados binarios", "Sí (pyNastran, Python ≤ 3.12)", "Desplazamientos, reacciones, tensiones"),
    (".disp", "Desplazamientos ASCII", "Sí", "ux, uy, uz, rotaciones"),
    (".spcf", "Reacciones ASCII", "Sí", "rfx, rfy, rfz, momentos"),
    (".mpcf", "Fuerzas MPC ASCII", "Sí", "Fuerzas en restricciones MPC"),
    (".strs", "Tensiones ASCII", "Sí", "von Mises y componentes (sólidos y láminas)"),
    (".strn", "Deformaciones ASCII", "Sí", "Deformación equivalente y componentes"),
    (".dens", "Densidades (topología)", "Sí", "Densidad por elemento"),
    (".out", "Resumen del cálculo", "Sí (heurístico)", "Versión, errores, avisos, masa, compliance, modos"),
    (".h3d", "Resultados HyperView", "No", "Formato propietario: use OP2 u OPTI"),
    (".res", "Resultados HyperMesh", "No", "Formato propietario"),
    (".stat / .hgdata / .mvw / .html", "Sesión y tiempos", "No aplica", "No contienen resultados de tensiones"),
], columns=["extensión", "contenido", "lectura", "qué se obtiene"])


def _name(f) -> str:
    return getattr(f, "name", str(f))


def _ext(f) -> str:
    return Path(_name(f)).suffix.lower()


def elements_to_nodes(df: pd.DataFrame, model: ModelInfo) -> tuple[pd.DataFrame, int]:
    """Promedia resultados por elemento en los nodos (media simple de los elementos que comparten el nodo).

    Sólidos: se promedian componentes (y después se recalculan invariantes).
    Láminas: se promedian invariantes (las componentes están en ejes del elemento).
    Devuelve (tabla nodal, nº de elementos sin conectividad conocida).
    """
    conn = model.elements
    keys = [c for c in ("step",) if c in df]
    val_cols = [c for c in df.columns if c not in ("id", "tipo", *keys) and pd.api.types.is_numeric_dtype(df[c])]
    rows, missing = [], 0
    for rec in df.itertuples(index=False):
        rd = rec._asdict()
        el = conn.get(int(rd["id"]))
        if el is None:
            missing += 1
            continue
        for n in el[2]:
            rows.append({**{k: rd[k] for k in keys}, "id": n, **{c: rd[c] for c in val_cols}})
    if not rows:
        return pd.DataFrame(columns=["id"]), missing
    nodal = pd.DataFrame(rows).groupby(keys + ["id"], as_index=False).mean(numeric_only=True)
    from fea_results.readers.nastran_op2 import _finish_solid_nodal

    return _finish_solid_nodal(nodal), missing


def load_altair(files, *, location: str = "node", stress_unit: str | None = None, length_unit: str | None = None,
                force_unit: str | None = None, iteration: str | int = "last", derive: bool = True):
    """Carga un conjunto de ficheros de OptiStruct y devuelve un ``ResultSet``.

    Parameters
    ----------
    files:
        Rutas o ficheros abiertos (``.fem``, ``.op2``, ``.disp``, ``.strs``, ``.spcf``, ``.out``…).
    location:
        ``"node"`` (tensiones promediadas en nodos, requiere el ``.fem``) o ``"element"``.
    iteration:
        Iteración de optimización a leer de los ficheros OPTI (por defecto la última).
    """
    from fea_results.readers import from_dataframe

    files = list(files)
    for f in files:
        if _ext(f) in UNREADABLE:
            raise ValueError(f"{Path(_name(f)).name}: {UNREADABLE[_ext(f)]}.")
    decks = [f for f in files if _ext(f) in DECK_EXTS]
    outs = [f for f in files if _ext(f) == ".out"]
    op2s = [f for f in files if _ext(f) == ".op2"]
    ascii_files = [f for f in files if _ext(f) in ALTAIR_RESULT_EXTS]

    model = read_bulk_data(decks[0]) if decks else None
    out_summary: OutSummary | None = read_out(outs[0]) if outs else None
    warnings: list[str] = list(model.warnings) if model else []
    meta: dict = {"software": "Altair OptiStruct", "files": [Path(_name(f)).name for f in files]}

    if not op2s and not ascii_files:
        raise ValueError("No hay ficheros de resultados (.op2, .disp, .strs, .spcf…). El .fem y el .out describen el "
                         "modelo y el cálculo, pero no contienen tensiones ni desplazamientos por nodo.")

    etypes = {eid: e[0] for eid, e in model.elements.items()} if model else None
    frames_nodal: list[pd.DataFrame] = []
    frames_elem: list[pd.DataFrame] = []

    if op2s:
        from fea_results.readers.nastran_op2 import read_op2

        path = op2s[0]
        if hasattr(path, "read"):
            import tempfile

            raw = path.read()
            with tempfile.NamedTemporaryFile(suffix=".op2", delete=False) as tmp:
                tmp.write(raw)
                path = tmp.name
        df, m = read_op2(path, location=location)
        warnings += m.get("warnings", [])
        (frames_nodal if location == "node" else frames_elem).append(df)

    for f in ascii_files:
        df, m = read_opti_result(f, etypes, iteration=iteration)
        warnings += m.get("warnings", [])
        meta.setdefault("opti", {})[Path(_name(f)).name] = {k: v for k, v in m.items() if k != "warnings"}
        if m["entity"] == "node":
            frames_nodal.append(df)
        else:
            frames_elem.append(df.drop(columns=[c for c in ("tipo",) if c in df]) if location == "element" else df)

    key = ["id", "step"]

    def merge_all(frames):
        out = None
        for d in frames:
            k = [c for c in key if c in d]
            if out is None:
                out = d
            else:
                kk = [c for c in k if c in out]
                new = [c for c in d.columns if c not in out.columns or c in kk]
                out = out.merge(d[new], on=kk, how="outer")
        return out

    if location == "node" and frames_elem and model is None:
        warnings.append("Resultados por elemento sin .fem: no se pueden promediar en nodos y se muestran por "
                        "elemento. Cargue también el .fem.")
        location = "element"
    if location == "node":
        for d in frames_elem:
            nodal, missing = elements_to_nodes(d, model)
            if missing:
                warnings.append(f"{missing} elementos del fichero de tensiones no están en el .fem.")
            frames_nodal.append(nodal)
        data = merge_all(frames_nodal)
    else:
        data = merge_all(frames_elem) if frames_elem else merge_all(frames_nodal)
        if frames_nodal and frames_elem:
            warnings.append("Ubicación por elemento: los resultados nodales (.disp, .spcf) no se incluyen.")

    # Coordenadas
    if model is not None and not model.nodes.empty and "x" not in data:
        coords = model.nodes if location == "node" else model.element_centroids()
        data = data.merge(coords, on="id", how="left")

    if model is not None:
        meta["model"] = model
        meta["constrained_ids"] = sorted(model.spc_nodes)
        res = model.load_resultant()
        dist = any(c in model.card_counts for c in ("PLOAD", "PLOAD1", "PLOAD2", "PLOAD4", "GRAV", "RFORCE"))
        if res is not None and not dist and len({s.get("load") for s in model.subcases} - {None}) <= 1:
            meta["applied_load"] = tuple(float(v) for v in res)
    if out_summary is not None:
        meta["out"] = out_summary
        warnings += [f"OptiStruct .out: {e}" for e in out_summary.errors[:5]]
    meta["warnings"] = warnings
    meta["location"] = location
    return from_dataframe(data, entity=location, stress_unit=stress_unit, length_unit=length_unit,
                          force_unit=force_unit, source=" + ".join(meta["files"]), metadata=meta, derive=derive)


def is_altair_set(files) -> bool:
    """True si la lista contiene ficheros propios de OptiStruct (``.dat`` solo cuenta si va acompañado)."""
    own = {".fem", ".bdf", ".nas", ".out", *ALTAIR_RESULT_EXTS, *UNREADABLE}
    exts = {_ext(f) for f in files}
    return bool(exts & own) or (".dat" in exts and ".op2" in exts)


__all__ = ["ALTAIR_EXTS", "DECK_EXTS", "NODAL_FILES", "SUPPORT_TABLE", "elements_to_nodes", "is_altair_set",
           "load_altair"]
