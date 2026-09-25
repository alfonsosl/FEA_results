"""Lectura de resultados de SOLIDWORKS Simulation.

El fichero de resultados nativo (``.cwr``) es binario y propietario, sin
especificación pública, por lo que no se puede leer fuera de SOLIDWORKS. Hay
dos vías:

1. **Extracción directa desde SOLIDWORKS** (:func:`extract_study`): con
   SOLIDWORKS abierto en Windows, se conecta por COM a la API de Simulation
   y lee las tensiones nodales del estudio sin exportar nada a mano.
   Requiere ``pywin32`` (``pip install "fea-results[solidworks]"``).
2. **Listados exportados** (:func:`read_list_files`): los CSV que genera
   *Lista seleccionada / Enumerar resultados → Guardar*. Se pueden combinar
   varios listados (tensiones, desplazamientos, reacciones) por número de nodo.

Estructura de ``ICWResults.GetStress`` (resultados nodales)
-----------------------------------------------------------
12 valores por nodo:
``[nodo, SX, SY, SZ, TXY, TXZ, TYZ, P1, P2, P3, VON, INT]``.

Esta estructura se ha contrastado con macros públicas que usan la API. Como
no se ha podido probar contra SOLIDWORKS en este desarrollo, el lector
**comprueba la coherencia** de lo que recibe: recalcula von Mises y las
tensiones principales a partir de las componentes y los compara con las
columnas VON y P1–P3 (esto fija además el orden de los cortantes). Si no
coinciden, se detiene con un error en lugar de devolver datos mal
interpretados.

Unidades: el código de unidad que se pasa a la API (``unit_code``) debe
corresponder a ``stress_unit``. Por defecto se usa 3 → N/mm² (MPa), valor
que emplean macros públicas para trabajar en MPa. **Verifíquelo una vez**
comparando el máximo de von Mises con el trazado de SOLIDWORKS.
"""

from __future__ import annotations

import itertools
from pathlib import Path

import numpy as np
import pandas as pd

from fea_results.analysis.derived import principal_stresses, von_mises_from_components

STRESS_LAYOUT = ["id", "sxx", "syy", "szz", "sxy", "sxz", "syz", "s1", "s2", "s3", "von_mises", "tresca"]
DISP_LAYOUT = ["id", "ux", "uy", "uz", "u"]


class LayoutError(RuntimeError):
    """El array devuelto por la API no tiene la estructura esperada."""


def _unpack_com(ret):
    """Separa (valor, código de error) según cómo pywin32 devuelva los parámetros de salida."""
    if isinstance(ret, tuple) and len(ret) == 2 and isinstance(ret[1], (int, np.integer)):
        return ret[0], int(ret[1])
    return ret, 0


def parse_stress_array(values, rel_tol: float = 0.01) -> pd.DataFrame:
    """Convierte el array plano de ``GetStress`` en una tabla y valida su estructura."""
    arr = np.asarray(values, dtype=float).ravel()
    width = len(STRESS_LAYOUT)
    if arr.size == 0 or arr.size % width:
        raise LayoutError(f"GetStress devolvió {arr.size} valores, que no es múltiplo de {width}.")
    df = pd.DataFrame(arr.reshape(-1, width), columns=STRESS_LAYOUT)
    vm = von_mises_from_components(df.sxx, df.syy, df.szz, df.sxy, df.syz, df.sxz)
    scale = max(float(np.nanmax(np.abs(df.von_mises))), 1e-30)
    err = np.nanmax(np.abs(vm - df.von_mises)) / scale
    if err > rel_tol:
        raise LayoutError(
            f"La columna VON no coincide con el von Mises recalculado (discrepancia {100 * err:.1f} %). "
            "La estructura del array de esta versión de SOLIDWORKS no es la esperada."
        )
    # El orden de los cortantes no afecta a von Mises pero sí a las principales:
    # se identifica comparando con P1, P2, P3 devueltas por la propia API.
    shear = ["sxy", "sxz", "syz"]
    raw = df[shear].to_numpy().copy()
    pref = df[["s1", "s2", "s3"]].to_numpy()
    pscale = max(float(np.nanmax(np.abs(pref))), 1e-30)
    for perm in itertools.permutations(range(3)):
        cand = {shear[k]: raw[:, perm[k]] for k in range(3)}
        p = principal_stresses(df.sxx, df.syy, df.szz, cand["sxy"], cand["syz"], cand["sxz"])
        if np.nanmax(np.abs(p - pref)) / pscale <= rel_tol:
            for k in shear:
                df[k] = cand[k]
            break
    else:
        raise LayoutError("Las tensiones principales P1–P3 no son coherentes con las componentes: "
                          "estructura de array inesperada.")
    if not np.allclose(df["id"], df["id"].round()):
        raise LayoutError("La primera columna no contiene números de nodo enteros.")
    df["id"] = df["id"].astype(np.int64)
    return df


def parse_displacement_array(values, n_nodes: int | None = None, rel_tol: float = 0.01) -> pd.DataFrame:
    """Array plano de ``GetTranslationalDisplacement``: 5 valores por nodo ``[nodo, UX, UY, UZ, URES]``."""
    arr = np.asarray(values, dtype=float).ravel()
    width = len(DISP_LAYOUT)
    if arr.size == 0 or arr.size % width or (n_nodes and arr.size // width != n_nodes):
        raise LayoutError(f"Desplazamientos: {arr.size} valores no encajan con {width} por nodo.")
    df = pd.DataFrame(arr.reshape(-1, width), columns=DISP_LAYOUT)
    norm = np.sqrt(df.ux**2 + df.uy**2 + df.uz**2)
    scale = max(float(df.u.abs().max()), 1e-30)
    if np.nanmax(np.abs(norm - df.u)) / scale > rel_tol:
        raise LayoutError("URES no coincide con √(UX²+UY²+UZ²): estructura de array inesperada.")
    df["id"] = df["id"].astype(np.int64)
    return df


def _connect(model_path: str | Path | None):
    try:
        import win32com.client  # type: ignore
    except ImportError as exc:  # pragma: no cover - solo Windows
        raise ImportError("La extracción directa necesita Windows, SOLIDWORKS y pywin32 "
                          "(pip install \"fea-results[solidworks]\").") from exc
    sw = win32com.client.Dispatch("SldWorks.Application")
    if model_path:
        ext = Path(model_path).suffix.lower()
        doc_type = {".sldprt": 1, ".sldasm": 2}.get(ext)
        if doc_type is None:
            raise ValueError("El modelo debe ser .sldprt o .sldasm")
        sw.OpenDoc(str(Path(model_path).resolve()), doc_type)
    addin = sw.GetAddInObject("SldWorks.Simulation")
    if addin is None:
        raise RuntimeError("El complemento SOLIDWORKS Simulation no está cargado (Herramientas → Complementos).")
    return addin.CosmosWorks


def list_studies(cosmos) -> list[str]:
    sm = cosmos.ActiveDoc.StudyManager
    return [sm.GetStudy(i).Name for i in range(sm.StudyCount)]


def extract_study(
    model_path: str | Path | None = None,
    study: str | int = 0,
    step: int | None = None,
    unit_code: int = 3,
    stress_unit: str = "MPa",
    displacement_unit_code: int | None = None,
    displacement_unit: str | None = None,
    coords_file: str | Path | None = None,
    cosmos=None,
) -> tuple[pd.DataFrame, dict]:
    """Extrae los resultados nodales de un estudio de SOLIDWORKS Simulation.

    Parameters
    ----------
    model_path:
        Pieza o ensamblaje a abrir. Si es None se usa el documento activo.
    study:
        Nombre o índice (base 0) del estudio.
    step:
        Paso de solución. Por defecto, el último disponible.
    unit_code, stress_unit:
        Código de unidad de tensión de la API y su unidad equivalente.
    displacement_unit_code, displacement_unit:
        Si se indican, se leen también los desplazamientos con ese código.
        Por defecto no se leen, porque el código de unidad no se ha podido
        verificar sin SOLIDWORKS.
    coords_file:
        Listado CSV de SOLIDWORKS con coordenadas nodales (se une por número
        de nodo). La API de nodos de malla no se usa por no estar verificada.
    cosmos:
        Objeto ``CosmosWorks`` ya obtenido (uso avanzado y tests).

    Returns
    -------
    (tabla, metadatos), lista para :func:`fea_results.readers.from_dataframe`.
    """
    cw = cosmos if cosmos is not None else _connect(model_path)
    sm = cw.ActiveDoc.StudyManager
    names = [sm.GetStudy(i).Name for i in range(sm.StudyCount)]
    idx = names.index(study) if isinstance(study, str) else int(study)
    st = sm.GetStudy(idx)
    res = st.Results
    if res is None:
        raise RuntimeError(f"El estudio '{names[idx]}' no tiene resultados: ejecútelo antes.")
    max_step = int(res.GetMaximumAvailableSteps())
    step = max_step if step is None else int(step)

    arr, err = _unpack_com(res.GetStress(0, step, None, unit_code))
    if err:
        raise RuntimeError(f"GetStress devolvió el código de error {err}.")
    df = parse_stress_array(arr)
    meta = {"software": "SOLIDWORKS Simulation (API)", "study": names[idx], "step": step, "max_step": max_step,
            "stress_unit_code": unit_code, "warnings": []}

    if displacement_unit_code is not None:
        try:
            darr, derr = _unpack_com(res.GetTranslationalDisplacement(0, step, None, displacement_unit_code))
            if derr:
                raise RuntimeError(f"código de error {derr}")
            disp = parse_displacement_array(darr, len(df))
            df = df.merge(disp, on="id", how="left")
        except Exception as exc:  # noqa: BLE001 - no bloquear la lectura de tensiones
            meta["warnings"].append(f"No se han podido leer los desplazamientos: {exc}")

    if coords_file:
        c = read_list_files([coords_file])
        cols = [k for k in ("id", "x", "y", "z") if k in c]
        df = df.merge(c[cols], on="id", how="left")

    meta["units"] = {"stress": stress_unit, "length": displacement_unit}
    return df, meta


def read_list_files(paths: list[str | Path], **kwargs) -> pd.DataFrame:
    """Combina varios listados exportados por SOLIDWORKS (u otro programa) por número de nodo.

    Cada listado se lee con el lector tabular (reconoce ``VON``, ``SX``, ``P1``,
    ``URES``, ``RFRES``…, también con descripción: ``VON: von Mises Stress``) y
    convierte sus propias unidades. Devuelve la tabla ya en N-mm-MPa.
    """
    from fea_results.readers import load

    merged = None
    for p in paths:
        d = load(p, derive=False, **kwargs).data
        if merged is None:
            merged = d
        else:
            new = [c for c in d.columns if c not in merged.columns or c == "id"]
            merged = merged.merge(d[new], on="id", how="outer")
    return merged
