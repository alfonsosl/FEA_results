"""Ventanas modales: abrir archivos y configurar el análisis."""

from __future__ import annotations

import streamlit as st

from fea_results.materials import get_material, list_materials
from fea_results.ui.state import EXAMPLES, UNITS_F, UNITS_L, UNITS_S, load_example, set_files

ACCEPTED = ["csv", "txt", "dat", "tsv", "xlsx", "xls", "rpt", "frd", "op2", "fem", "bdf", "nas", "out",
            "disp", "strs", "strn", "spcf", "mpcf", "dens", "h3d", "res"]


@st.dialog("📂 Abrir resultados", width="large")
def open_dialog() -> None:
    tab_file, tab_example = st.tabs(["Mis ficheros", "Ejemplos"])
    with tab_file:
        st.caption("Puede seleccionar varios ficheros del mismo cálculo: se combinan por número de nodo. "
                   "Para Altair OptiStruct, añada el .fem junto a .op2 o .disp/.strs/.spcf y el .out.")
        ups = st.file_uploader("Ficheros de resultados", type=ACCEPTED, accept_multiple_files=True,
                               label_visibility="collapsed")
        c = st.columns(4)
        su = c[0].selectbox("Tensión", UNITS_S, index=UNITS_S.index(st.session_state.units["stress"]),
                            help="Solo si las cabeceras del fichero no indican la unidad")
        lu = c[1].selectbox("Longitud", UNITS_L, index=UNITS_L.index(st.session_state.units["length"]))
        fu = c[2].selectbox("Fuerza", UNITS_F, index=UNITS_F.index(st.session_state.units["force"]))
        loc = c[3].selectbox("Tensiones en", ["node", "element"], index=["node", "element"].index(
            st.session_state.location), format_func=lambda v: {"node": "Nodos (promedio)", "element": "Elementos"}[v],
            help="Para OP2 y resultados por elemento de OptiStruct")
        if st.button("Abrir", type="primary", disabled=not ups, width="stretch"):
            st.session_state.units = {"stress": su, "length": lu, "force": fu}
            st.session_state.location = loc
            set_files([(u.name, u.getvalue()) for u in ups])
            st.rerun()
    with tab_example:
        st.caption("Datos sintéticos basados en soluciones analíticas (Kirsch, Euler-Bernoulli…).")
        name = st.radio("Ejemplo", list(EXAMPLES), label_visibility="collapsed")
        if st.button("Abrir ejemplo", type="primary", width="stretch"):
            st.session_state.units = {"stress": "(auto)", "length": "(auto)", "force": "(auto)"}
            load_example(name)
            if st.session_state.material_key == "(ninguno)":
                st.session_state.material_key = "S355"
            st.rerun()


@st.dialog("⚙️ Configuración del análisis", width="large")
def config_dialog(rs=None) -> None:
    lib = list_materials()
    keys = ["(ninguno)", "(personalizado)"] + list(lib)
    t_mat, t_crit, t_chk = st.tabs(["Material", "Criterios", "Comprobaciones"])
    with t_mat:
        mk = st.selectbox("Material", keys, index=keys.index(st.session_state.material_key),
                          format_func=lambda k: lib.get(k, k))
        cm = dict(st.session_state.custom_material)
        model = rs.metadata.get("model") if rs is not None else None
        if mk == "(personalizado)":
            c = st.columns(4)
            cm["Sy"] = c[0].number_input("Sy [MPa]", 0.0, 5000.0, float(cm["Sy"]))
            cm["Sut"] = c[1].number_input("Sut [MPa]", 0.0, 5000.0, float(cm["Sut"]))
            cm["Se"] = c[2].number_input("Se corregido [MPa]", 0.0, 3000.0, float(cm["Se"]),
                                         help="0 = estimar como 0,5·Sut (sin factores de Marin)")
            cm["brittle"] = c[3].checkbox("Frágil", value=bool(cm["brittle"]))
            if cm["brittle"]:
                cm["Suc"] = st.number_input("Suc [MPa]", 0.0, 10000.0, float(cm["Suc"]))
        if model is not None and not model.materials.empty:
            m1 = model.materials.iloc[0]
            st.caption(f"MAT1 del modelo (.fem): E = {m1.get('E')}, ν = {m1.get('NU')}, ST = {m1.get('ST')}, "
                       f"SC = {m1.get('SC')}. OptiStruct no guarda el límite elástico: indíquelo aquí.")
        elif mk != "(ninguno)":
            m = get_material(mk)
            st.info(f"Sy = {m.yield_strength} MPa · Sut = {m.ultimate_strength} MPa · E = {m.E} MPa\n\n{m.basis}")
    with t_crit:
        c = st.columns(3)
        sf = c[0].number_input("CS requerido", 1.0, 10.0, float(st.session_state.required_sf), 0.05)
        crits = ["(auto)", "von_mises", "tresca", "rankine", "coulomb_mohr"]
        crit = c[1].selectbox("Criterio de fallo", crits, index=crits.index(st.session_state.criterion))
        at = c[2].selectbox("Tipo de análisis", ["linear", "nonlinear"],
                            index=["linear", "nonlinear"].index(st.session_state.analysis_type),
                            format_func=lambda s: {"linear": "Lineal elástico", "nonlinear": "No lineal"}[s])
        fld = st.session_state.field
        if rs is not None:
            opts = [f for f in rs.fields if f != "time"]
            fld = st.selectbox("Campo principal a evaluar", opts,
                               index=opts.index(fld) if fld in opts else (opts.index("von_mises")
                                                                          if "von_mises" in opts else 0))
    with t_chk:
        md = st.number_input("Desplazamiento admisible [mm] (0 = no comprobar)", 0.0, 1e6,
                             float(st.session_state.max_disp))
        use = st.checkbox("Comprobar equilibrio con una carga aplicada conocida", value=st.session_state.use_load)
        ld = st.session_state.load
        if use:
            c = st.columns(3)
            ld = (c[0].number_input("Fx [N]", value=float(ld[0])), c[1].number_input("Fy [N]", value=float(ld[1])),
                  c[2].number_input("Fz [N]", value=float(ld[2])))
        if rs is not None and rs.metadata.get("applied_load") is not None:
            st.caption("El modelo (.fem) define la carga aplicada: el equilibrio se comprueba automáticamente "
                       "si no se indica otra.")
    if st.button("Aplicar", type="primary", width="stretch"):
        st.session_state.material_key = mk
        st.session_state.custom_material = cm
        st.session_state.required_sf = sf
        st.session_state.criterion = crit
        st.session_state.analysis_type = at
        st.session_state.field = fld
        st.session_state.max_disp = md
        st.session_state.use_load = use
        st.session_state.load = tuple(ld)
        st.rerun()
