"""Lectura de ficheros de resultados MEF.

Punto de entrada único: :func:`load`. Selecciona el lector según la extensión,
renombra columnas a nombres canónicos, normaliza unidades a N-mm-MPa y
calcula magnitudes derivadas (von Mises, principales, módulo del
desplazamiento...) cuando faltan.

==========================  ==============================================
Extensión                   Lector
==========================  ==============================================
``.csv .txt .dat .tsv``     :mod:`~fea_results.readers.tabular`
``.xlsx .xls``              :mod:`~fea_results.readers.tabular`
``.rpt``                    :mod:`~fea_results.readers.abaqus_rpt`
``.frd``                    :mod:`~fea_results.readers.frd`
``.op2``                    :mod:`~fea_results.readers.nastran_op2`
                            (Altair OptiStruct, MSC/Simcenter Nastran)
``.disp .strs .spcf …``     :mod:`~fea_results.readers.optistruct_ascii`
``.fem .out`` (+ lo anterior) :mod:`~fea_results.readers.altair`
                            (conjunto de ficheros de OptiStruct)
==========================  ==============================================

Además:

* :func:`load_solidworks_study` — extracción directa de un estudio de
  SOLIDWORKS Simulation vía API (Windows + SOLIDWORKS).
* :func:`load_many` — combina varios listados (tensiones, desplazamientos,
  reacciones…) del mismo modelo por número de nodo.
"""

from __future__ import annotations

import io
from pathlib import Path

import pandas as pd

from fea_results.model import ResultSet, normalize_units
from fea_results.readers.abaqus_rpt import read_abaqus_rpt
from fea_results.readers.frd import read_frd
from fea_results.readers.tabular import canonicalize, read_table

from fea_results.readers.altair import load_altair  # noqa: E402

__all__ = ["load", "load_altair", "load_many", "load_solidworks_study", "from_dataframe", "read_table", "read_abaqus_rpt",
           "read_frd"]


def from_dataframe(
    df: pd.DataFrame,
    *,
    entity: str | None = None,
    stress_unit: str | None = None,
    length_unit: str | None = None,
    force_unit: str | None = None,
    column_map: dict[str, str] | None = None,
    source: str | None = None,
    metadata: dict | None = None,
    derive: bool = True,
) -> ResultSet:
    """Crea un :class:`ResultSet` a partir de un ``DataFrame`` cualquiera.

    Las unidades explícitas tienen prioridad sobre las detectadas en las
    cabeceras. Si no hay ninguna, se asume N-mm-MPa.
    """
    from fea_results.analysis.derived import enrich

    df, detected, mapping = canonicalize(df, column_map)
    units = {
        "stress": stress_unit or detected["stress"],
        "length": length_unit or detected["length"],
        "force": force_unit or detected["force"],
    }
    from fea_results.model import FORCE_COLUMNS, LENGTH_COLUMNS, STRESS_COLUMNS

    assumed = []
    for kind, base, cols in (("tensión", "MPa", STRESS_COLUMNS), ("longitud", "mm", LENGTH_COLUMNS),
                             ("fuerza", "N", FORCE_COLUMNS)):
        key = {"tensión": "stress", "longitud": "length", "fuerza": "force"}[kind]
        if units[key] is None and any(c in df.columns for c in cols):
            assumed.append(f"{kind} en {base}")
    warnings = [f"Unidades no indicadas ni detectadas en las cabeceras; se asume: {', '.join(assumed)}."] if assumed else []
    df = normalize_units(df, units["stress"], units["length"], units["force"])
    if entity is None:
        first = next(iter(mapping), "").lower()
        entity = "element" if first.startswith(("elem", "eid")) else "node"
        if "int_pt" in df:
            entity = "integration_point"
    meta = {
        **(metadata or {}),
        "original_units": units,
        "column_mapping": mapping,
        "warnings": (metadata or {}).get("warnings", []) + warnings,
    }
    rs = ResultSet(data=df, entity=entity, source=source, metadata=meta)
    if derive:
        rs, derived = enrich(rs)
        rs.metadata["derived_fields"] = derived
    return rs


def load(
    path: str | Path | io.IOBase,
    *,
    fmt: str | None = None,
    entity: str | None = None,
    stress_unit: str | None = None,
    length_unit: str | None = None,
    force_unit: str | None = None,
    column_map: dict[str, str] | None = None,
    sheet: str | int = 0,
    derive: bool = True,
    location: str = "node",
    deck: str | Path | None = None,
) -> ResultSet:
    """Carga un fichero de resultados y devuelve un :class:`ResultSet`.

    Parameters
    ----------
    path:
        Ruta o fichero abierto (p. ej. el ``UploadedFile`` de Streamlit).
    fmt:
        Forzar formato: ``"table"``, ``"rpt"``, ``"frd"`` u ``"op2"``. Por
        defecto se deduce de la extensión.
    stress_unit, length_unit, force_unit:
        Unidades del fichero si no figuran en las cabeceras
        (p. ej. ``"Pa"`` y ``"m"`` para un modelo en SI).
    column_map:
        Asignación manual ``{"cabecera original": "nombre canónico"}``.
    location, deck:
        Solo OP2: ``"node"`` (tensiones promediadas en nodos) o ``"element"``,
        y fichero ``.fem``/``.bdf`` para las coordenadas si el OP2 no trae
        geometría.
    """
    name = getattr(path, "name", str(path))
    ext = Path(name).suffix.lower()
    from fea_results.readers.altair import ALTAIR_RESULT_EXTS, UNREADABLE, load_altair

    if fmt is None and (ext in ALTAIR_RESULT_EXTS or ext in UNREADABLE or ext in (".fem", ".bdf", ".nas", ".out")):
        return load_altair([path], location=location, stress_unit=stress_unit, length_unit=length_unit,
                           force_unit=force_unit, derive=derive)
    fmt = fmt or {".rpt": "rpt", ".frd": "frd", ".op2": "op2"}.get(ext, "table")

    meta: dict = {}
    if fmt == "table":
        df = read_table(path, sheet=sheet)
    else:
        if hasattr(path, "read"):  # ficheros subidos: volcar a disco temporal
            import tempfile

            raw = path.read()
            with tempfile.NamedTemporaryFile(suffix=ext, delete=False) as tmp:
                tmp.write(raw if isinstance(raw, bytes) else raw.encode())
                real = tmp.name
        else:
            real = path
        if fmt == "rpt":
            df, meta = read_abaqus_rpt(real)
        elif fmt == "op2":
            from fea_results.readers.nastran_op2 import read_op2

            df, meta = read_op2(real, location=location, deck=deck)
            if entity is None:
                entity = location
        else:
            df, meta = read_frd(real)
    return from_dataframe(
        df,
        entity=entity,
        stress_unit=stress_unit,
        length_unit=length_unit,
        force_unit=force_unit,
        column_map=column_map,
        source=str(name),
        metadata=meta,
        derive=derive,
    )


def load_many(paths: list, *, stress_unit: str | None = None, length_unit: str | None = None,
              force_unit: str | None = None, derive: bool = True, location: str = "node") -> ResultSet:
    """Combina varios ficheros tabulares del mismo modelo por número de nodo/elemento.

    Útil cuando el programa exporta cada resultado por separado (listados de
    SOLIDWORKS, exportaciones de ANSYS Workbench o HyperView). Cada fichero
    convierte sus propias unidades antes de unirse. Si la lista contiene
    ficheros de OptiStruct (``.fem``, ``.disp``, ``.strs``, ``.out``…) se usa
    :func:`fea_results.readers.altair.load_altair`.
    """
    from fea_results.readers.altair import is_altair_set, load_altair

    if is_altair_set(paths):
        return load_altair(paths, stress_unit=stress_unit, length_unit=length_unit, force_unit=force_unit,
                           derive=derive, location=location)
    from fea_results.readers.solidworks import read_list_files

    kw = {"stress_unit": stress_unit, "length_unit": length_unit, "force_unit": force_unit}
    df = read_list_files(list(paths), **kw)
    return from_dataframe(df, stress_unit="MPa", length_unit="mm", force_unit="N",
                          source=" + ".join(Path(getattr(p, "name", str(p))).name for p in paths),
                          metadata={"merged_files": [str(getattr(p, "name", p)) for p in paths]}, derive=derive)


def load_solidworks_study(model_path: str | Path | None = None, study: str | int = 0, *,
                          derive: bool = True, **kwargs) -> ResultSet:
    """Extrae un estudio de SOLIDWORKS Simulation directamente (Windows + SOLIDWORKS abierto).

    Los argumentos adicionales se pasan a
    :func:`fea_results.readers.solidworks.extract_study`.
    """
    from fea_results.readers.solidworks import extract_study

    df, meta = extract_study(model_path, study, **kwargs)
    units = meta.pop("units", {})
    return from_dataframe(df, stress_unit=units.get("stress"), length_unit=units.get("length") or "mm",
                          source=f"SOLIDWORKS: {meta.get('study')}", metadata=meta, derive=derive)
