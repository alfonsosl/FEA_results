"""Estado de la sesión, carga de datos y análisis en caché.

Todo lo que el usuario elige (ficheros, unidades, material, criterios) vive en
``st.session_state``. La lectura y el análisis se guardan en caché con una
clave derivada de esos valores, de modo que navegar entre ventanas no repite
cálculos.
"""

from __future__ import annotations

import hashlib
import io
import tempfile
from dataclasses import dataclass
from pathlib import Path

import streamlit as st

from fea_results.analysis.pipeline import AnalysisConfig, analyze
from fea_results.materials import Material, get_material, list_materials

UNITS_S = ["(auto)", "Pa", "kPa", "MPa", "GPa", "psi", "ksi"]
UNITS_L = ["(auto)", "m", "cm", "mm", "in"]
UNITS_F = ["(auto)", "N", "kN", "lbf"]

DEFAULTS = {
    "files": None,             # tupla de (nombre, bytes)
    "dataset_name": None,
    "units": {"stress": "(auto)", "length": "(auto)", "force": "(auto)"},
    "location": "node",
    "material_key": "(ninguno)",
    "custom_material": {"Sy": 235.0, "Sut": 360.0, "Suc": 0.0, "Se": 0.0, "brittle": False},
    "required_sf": 1.5,
    "criterion": "(auto)",
    "analysis_type": "linear",
    "max_disp": 0.0,
    "use_load": False,
    "load": (0.0, 0.0, 0.0),
    "field": "von_mises",
}


def init_state() -> None:
    for k, v in DEFAULTS.items():
        if k not in st.session_state:
            st.session_state[k] = v


def _u(v: str) -> str | None:
    return None if v in (None, "(auto)") else v


def files_digest(files) -> str:
    h = hashlib.sha1()
    for name, data in files or ():
        h.update(name.encode())
        h.update(hashlib.sha1(data).digest())
    return h.hexdigest()


# --------------------------------------------------------------------------
# Ejemplos
# --------------------------------------------------------------------------
@st.cache_resource(show_spinner="Preparando ejemplos…")
def samples_dir() -> Path:
    from fea_results.samples import write_all

    d = Path(tempfile.mkdtemp(prefix="fea_samples_"))
    write_all(d)
    return d


EXAMPLES = {
    "Placa con agujero · CSV nodal": ["placa_agujero_nodal.csv"],
    "Altair OptiStruct · viga en voladizo (.fem .disp .strs .spcf .out)": [
        "optistruct/voladizo.fem", "optistruct/voladizo.disp", "optistruct/voladizo.strs",
        "optistruct/voladizo.spcf", "optistruct/voladizo.out"],
    "ANSYS · exportación SI con coma decimal": ["ansys_export_SI_coma_decimal.txt"],
    "Abaqus · informe .rpt": ["abaqus_report.rpt"],
    "CalculiX · .frd": ["calculix.frd"],
    "Análisis no lineal multipaso": ["no_lineal_multipaso.csv"],
}


def load_example(name: str) -> None:
    d = samples_dir()
    files = tuple((Path(p).name, (d / p).read_bytes()) for p in EXAMPLES[name])
    set_files(files, name)


def set_files(files, name: str | None = None) -> None:
    st.session_state.files = tuple(files)
    st.session_state.dataset_name = name or " + ".join(n for n, _ in files)


# --------------------------------------------------------------------------
# Lectura y análisis en caché
# --------------------------------------------------------------------------
@st.cache_resource(max_entries=6, show_spinner="Leyendo resultados…")
def _load_cached(digest: str, _files, su, lu, fu, location):
    from fea_results.readers import load, load_many

    handles = []
    for name, data in _files:
        f = io.BytesIO(data)
        f.name = name
        handles.append(f)
    if len(handles) == 1:
        return load(handles[0], stress_unit=su, length_unit=lu, force_unit=fu, location=location)
    return load_many(handles, stress_unit=su, length_unit=lu, force_unit=fu, location=location)


@dataclass
class LoadResult:
    rs: object | None
    error: str | None


def get_resultset() -> LoadResult:
    files = st.session_state.files
    if not files:
        return LoadResult(None, None)
    u = st.session_state.units
    try:
        rs = _load_cached(files_digest(files), files, _u(u["stress"]), _u(u["length"]), _u(u["force"]),
                          st.session_state.location)
        return LoadResult(rs, None)
    except Exception as exc:  # noqa: BLE001 - se muestra al usuario
        return LoadResult(None, str(exc))


def get_material_obj() -> Material | None:
    key = st.session_state.material_key
    if key == "(ninguno)":
        return None
    if key == "(personalizado)":
        c = st.session_state.custom_material
        try:
            return Material(name="Material personalizado", yield_strength=c["Sy"] or None,
                            ultimate_strength=c["Sut"] or None, compressive_strength=c["Suc"] or None,
                            endurance_limit=c["Se"] or None, ductile=not c["brittle"])
        except ValueError:
            return None
    return get_material(key)


def material_label() -> str:
    key = st.session_state.material_key
    if key == "(ninguno)":
        return "sin material"
    if key == "(personalizado)":
        return "personalizado"
    return list_materials().get(key, key)


def get_config(rs) -> AnalysisConfig:
    fields = rs.fields
    fld = st.session_state.field if st.session_state.field in fields else (
        "von_mises" if "von_mises" in fields else fields[0])
    return AnalysisConfig(
        field=fld, required_sf=float(st.session_state.required_sf),
        criterion=None if st.session_state.criterion == "(auto)" else st.session_state.criterion,
        max_displacement=float(st.session_state.max_disp) or None,
        applied_load=tuple(st.session_state.load) if st.session_state.use_load else None,
        analysis_type=st.session_state.analysis_type,
    )


@st.cache_resource(max_entries=12, show_spinner="Analizando…")
def _analyze_cached(digest: str, cfg_key: tuple, mat_key: tuple, _rs, _mat, _cfg):
    return analyze(_rs, _mat, _cfg)


def get_report(rs):
    cfg = get_config(rs)
    mat = get_material_obj()
    files = st.session_state.files
    u = st.session_state.units
    cfg_key = (cfg.field, cfg.required_sf, cfg.criterion, cfg.max_displacement, cfg.applied_load,
               cfg.analysis_type, tuple(u.values()), st.session_state.location)
    mat_key = tuple(sorted(mat.to_dict().items())) if mat else ()
    return _analyze_cached(files_digest(files), cfg_key, mat_key, rs, mat, cfg)
