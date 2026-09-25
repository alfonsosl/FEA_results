"""Aplicación gráfica (Streamlit).

Ejecución::

    fea-results app            # o bien
    streamlit run src/fea_results/app.py

Flujo: cargar fichero (o ejemplo) → definir unidades, material y requisitos en
la barra lateral → revisar pestañas → descargar informe HTML / Excel.
"""

from __future__ import annotations

import io
import tempfile
from pathlib import Path

import pandas as pd
import streamlit as st

from fea_results import plots
from fea_results.analysis.convergence import convergence_from_results, mesh_convergence
from fea_results.analysis.fatigue import MEAN_STRESS_CRITERIA, evaluate_fatigue
from fea_results.analysis.hotspots import top_n
from fea_results.analysis.linearization import linearize, sample_along_line
from fea_results.analysis.pipeline import AnalysisConfig, analyze
from fea_results.analysis.safety import safety_factor_array
from fea_results.analysis.steps import history
from fea_results.conclusions import executive_summary
from fea_results.materials import Material, get_material, list_materials
from fea_results.model import field_label
from fea_results.readers import load
from fea_results.readers.tabular import canonicalize, read_table
from fea_results.report import render_html, write_excel

st.set_page_config(page_title="FEA Results", page_icon="📊", layout="wide")

UNITS_S = ["(auto)", "Pa", "kPa", "MPa", "GPa", "psi", "ksi"]
UNITS_L = ["(auto)", "m", "cm", "mm", "in"]
UNITS_F = ["(auto)", "N", "kN", "lbf"]
ICON = {"critical": "🔴", "warning": "🟠", "info": "🔵", "ok": "🟢"}


def _u(v: str) -> str | None:
    return None if v == "(auto)" else v


@st.cache_data(show_spinner="Leyendo resultados…")
def _load_bytes(data: bytes, name: str, su, lu, fu):
    f = io.BytesIO(data)
    f.name = name
    return load(f, stress_unit=su, length_unit=lu, force_unit=fu)


@st.cache_data(show_spinner="Combinando ficheros…")
def _load_many_bytes(files: tuple, su, lu, fu):
    from fea_results.readers import load_many

    handles = []
    for data, name in files:
        f = io.BytesIO(data)
        f.name = name
        handles.append(f)
    return load_many(handles, stress_unit=su, length_unit=lu, force_unit=fu)


@st.cache_resource
def _samples_dir() -> Path:
    from fea_results.samples import write_all

    d = Path(tempfile.mkdtemp(prefix="fea_samples_"))
    write_all(d)
    return d


def _show(fig) -> None:
    st.pyplot(fig, clear_figure=True)


# ---------------------------------------------------------------- barra lateral
st.sidebar.title("📊 FEA Results")
st.sidebar.caption("Post-procesado analítico de resultados MEF")

src = st.sidebar.radio("Origen de datos", ["Subir fichero", "Ejemplo"], horizontal=True)
su = _u(st.sidebar.selectbox("Unidad de tensión", UNITS_S, help="Si las cabeceras no la indican"))
lu = _u(st.sidebar.selectbox("Unidad de longitud", UNITS_L))
fu = _u(st.sidebar.selectbox("Unidad de fuerza", UNITS_F))

rs = None
if src == "Subir fichero":
    ups = st.sidebar.file_uploader(
        "Resultados (.csv .txt .xlsx .rpt .frd .op2)",
        type=["csv", "txt", "dat", "tsv", "xlsx", "xls", "rpt", "frd", "op2"], accept_multiple_files=True,
        help="Varios ficheros tabulares (p. ej. listados de SOLIDWORKS de tensiones y desplazamientos) se "
             "combinan por número de nodo.")
    if ups:
        try:
            if len(ups) == 1:
                rs = _load_bytes(ups[0].getvalue(), ups[0].name, su, lu, fu)
            else:
                rs = _load_many_bytes(tuple((u.getvalue(), u.name) for u in ups), su, lu, fu)
        except Exception as exc:  # noqa: BLE001 - mostrar cualquier error de lectura
            st.sidebar.error(f"No se pudo leer: {exc}")
else:
    d = _samples_dir()
    choice = st.sidebar.selectbox("Ejemplo", sorted(p.name for p in d.iterdir() if p.name != "cilindro_scl.csv"))
    p = d / choice
    rs = _load_bytes(p.read_bytes(), p.name, su, lu, fu)

st.sidebar.divider()
lib = list_materials()
mat_choice = st.sidebar.selectbox("Material", ["(ninguno)", "(personalizado)"] + list(lib),
                                  format_func=lambda k: lib.get(k, k))
material: Material | None = None
if mat_choice == "(personalizado)":
    c1, c2 = st.sidebar.columns(2)
    sy = c1.number_input("Sy [MPa]", 0.0, 5000.0, 235.0)
    sut = c2.number_input("Sut [MPa]", 0.0, 5000.0, 360.0)
    brittle = st.sidebar.checkbox("Material frágil")
    suc = st.sidebar.number_input("Suc [MPa]", 0.0, 10000.0, 0.0) if brittle else 0.0
    se = st.sidebar.number_input("Se corregido [MPa] (0 = estimar)", 0.0, 3000.0, 0.0)
    material = Material(yield_strength=sy or None, ultimate_strength=sut or None, ductile=not brittle,
                        compressive_strength=suc or None, endurance_limit=se or None)
elif mat_choice != "(ninguno)":
    material = get_material(mat_choice)
    st.sidebar.caption(f"Sy = {material.yield_strength} · Sut = {material.ultimate_strength} MPa — {material.basis}")

req_sf = st.sidebar.number_input("CS requerido", 1.0, 10.0, 1.5, 0.1)
criterion = st.sidebar.selectbox("Criterio de fallo", ["(auto)", "von_mises", "tresca", "rankine", "coulomb_mohr"])
atype = st.sidebar.selectbox("Tipo de análisis", ["linear", "nonlinear"],
                             format_func=lambda s: {"linear": "Lineal elástico", "nonlinear": "No lineal"}[s])
with st.sidebar.expander("Comprobaciones opcionales"):
    max_disp = st.number_input("Desplazamiento admisible [mm] (0 = no)", 0.0, 1e6, 0.0)
    use_load = st.checkbox("Comprobar equilibrio")
    load_vec = None
    if use_load:
        c = st.columns(3)
        load_vec = (c[0].number_input("Fx [N]", value=0.0), c[1].number_input("Fy [N]", value=0.0),
                    c[2].number_input("Fz [N]", value=0.0))

# ---------------------------------------------------------------- contenido
st.title("Análisis de resultados MEF")
if rs is None:
    st.info("Sube un fichero de resultados o elige un ejemplo en la barra lateral. "
            "Formatos: tablas CSV/TXT/XLSX exportadas desde cualquier programa MEF, informes .rpt de Abaqus "
            "y ficheros .frd de CalculiX. Consulta `docs/guia_usuario.md` para exportar desde cada programa.")
    st.stop()

field_opts = [f for f in rs.fields if f not in ("time",)]
default_field = field_opts.index("von_mises") if "von_mises" in field_opts else 0
fld = st.selectbox("Campo principal a evaluar", field_opts, index=default_field, format_func=field_label)

cfg = AnalysisConfig(field=fld, required_sf=req_sf, criterion=None if criterion == "(auto)" else criterion,
                     max_displacement=max_disp or None, applied_load=load_vec, analysis_type=atype)
rep = analyze(rs, material, cfg)
g = rep.governing

tabs = st.tabs(["Resumen", "Estadística", "Resistencia", "Zonas críticas", "Multipaso",
                "Convergencia", "Linealización", "Fatiga", "Informe"])

# --- Resumen
with tabs[0]:
    st.subheader(f"{ICON[rep.overall_status]} {executive_summary(rep)}")
    cols = st.columns(4)
    if rep.safety:
        s = rep.safety
        n = s.min_sf_yield if s.min_sf_yield is not None else s.min_sf_ultimate
        cols[0].metric("CS mínimo", f"{n:.2f}", f"{100 * s.margin:+.1f} % margen")
        if s.max_equivalent is not None:
            cols[1].metric("σ eq. máx. [MPa]", f"{s.max_equivalent:.4g}")
        if s.pct_yielded is not None:
            cols[2].metric("% puntos > Sy", f"{s.pct_yielded:.2f} %")
    cols[3].metric(f"{rs.entity}s", f"{len(g):,}".replace(",", "."), f"{len(rs.steps)} pasos" if rs.steps else None)
    st.markdown("#### Conclusiones")
    for f in rep.findings:
        with st.container(border=True):
            st.markdown(f"{ICON[f.severity]} **{f.label} · {f.title}** — _{f.category}_")
            st.write(f.detail)
            if f.recommendation:
                st.caption("→ " + f.recommendation)
    with st.expander("Datos leídos"):
        st.write(rs.summary())
        st.json({"unidades originales": rs.metadata.get("original_units"),
                 "columnas": rs.metadata.get("column_mapping"),
                 "derivados": rs.metadata.get("derived_fields")})
        st.dataframe(rs.data.head(200), width="stretch")

# --- Estadística
with tabs[1]:
    st.dataframe(rep.stats.style.format(precision=4), width="stretch")
    refs = {}
    if material and material.yield_strength and fld in ("von_mises", "tresca", "s1"):
        refs = {"Sy": material.yield_strength, f"Sy/{req_sf:g}": material.yield_strength / req_sf}
    c1, c2 = st.columns(2)
    with c1:
        _show(plots.exceedance_plot(g, fld, refs))
    with c2:
        _show(plots.histogram(g, fld, refs, bins=st.slider("Nº de intervalos", 10, 200, 50)))
    n = st.slider("Top N", 5, 50, 10)
    tn = top_n(g, fld, n)
    c1, c2 = st.columns([1, 1])
    c1.dataframe(tn, width="stretch")
    with c2:
        _show(plots.top_n_bar(tn, fld, refs))
    if g.has("s1", "s3"):
        _show(plots.principal_scatter(g, material))

# --- Resistencia
with tabs[2]:
    if rep.safety is None:
        st.warning(rep.extra.get("safety_error", "Defina un material en la barra lateral."))
    else:
        s = rep.safety
        st.write(f"Criterio: **{s.criterion_label}** · CS requerido: **{s.required:g}**")
        st.dataframe(pd.DataFrame([s.as_dict()]).T.rename(columns={0: "valor"}).astype(str), width="stretch")
        sf = safety_factor_array(g, material, s.criterion, "yield" if s.min_sf_yield is not None else "ultimate")
        _show(plots.safety_factor_curve(sf, s.required))
        worst = s.table.sort_values(s.table.columns[1]).head(50)
        st.markdown("**50 puntos con menor coeficiente de seguridad**")
        st.dataframe(worst, width="stretch")

# --- Zonas críticas
with tabs[3]:
    if rep.hotspot_table is None or rep.hotspot_table.empty:
        st.info(rep.extra.get("hotspot_error", "Sin zonas críticas (se requieren coordenadas)."))
    else:
        st.dataframe(rep.hotspot_table.style.format(precision=4), width="stretch")
        for h in rep.hotspots:
            if h.flags:
                st.warning(f"Zona {h.rank}: " + " ".join(h.flags))
        st.caption("Indicadores heurísticos (ver docs/fundamentos_teoricos.md §4). Confirme siempre con un estudio "
                   "de convergencia.")

# --- Multipaso
with tabs[4]:
    if not rs.is_multistep:
        st.info("El fichero contiene un único paso de carga.")
    else:
        st.dataframe(rep.steps_table, width="stretch")
        node = st.text_input("Historia en un nodo concreto (id, vacío = máximo global)")
        hf = st.selectbox("Campo", field_opts, index=default_field, key="hist_field")
        hist = history(rs, hf, int(node) if node.strip() else None)
        _show(plots.step_plot(hist, "step", hf))
        if rep.load_disp is not None:
            st.write(rep.load_disp.message)
            _show(plots.load_displacement_plot(rep.load_disp))

# --- Convergencia
with tabs[5]:
    st.markdown("Compare **3 o más mallas** evaluando la misma magnitud en el mismo lugar físico.")
    mode = st.radio("Entrada", ["Valores manuales", "Ficheros de cada malla"], horizontal=True)
    res = None
    if mode == "Valores manuales":
        base = pd.DataFrame({"h (tamaño elemento)": [4.0, 2.0, 1.0], "valor": [0.0, 0.0, 0.0]})
        ed = st.data_editor(base, num_rows="dynamic", width="stretch")
        ed = ed.dropna()
        if (ed["valor"] != 0).sum() >= 2:
            res = mesh_convergence(ed.iloc[:, 0].tolist(), ed.iloc[:, 1].tolist())
    else:
        files = st.file_uploader("Ficheros (uno por malla)", accept_multiple_files=True, key="conv")
        pt = st.text_input("Punto de evaluación x, y, z (vacío = máximo)")
        dim = st.selectbox("Dimensión del modelo (para h = N^-1/d)", [3, 2], index=0)
        if files and len(files) >= 2:
            rss = [_load_bytes(f.getvalue(), f.name, su, lu, fu) for f in files]
            point = tuple(float(v) for v in pt.split(",")) if pt.strip() else None
            res = convergence_from_results(rss, fld, point, dim)
    if res is not None:
        st.dataframe(res.table, width="stretch")
        c = st.columns(3)
        if res.order is not None:
            c[0].metric("Orden observado p", f"{res.order:.2f}")
        if res.extrapolated is not None:
            c[1].metric("Extrapolado (Richardson)", f"{res.extrapolated:.5g}")
        if res.gci_fine is not None:
            c[2].metric("GCI malla fina", f"{100 * res.gci_fine:.2f} %")
        (st.success if res.status == "converged" else st.warning)(res.message)
        _show(plots.convergence_plot(res))

# --- Linealización
with tabs[6]:
    st.markdown("Linealización ASME VIII-2 Anexo 5-A a lo largo de una SCL.")
    lm = st.radio("Origen de la SCL", ["Fichero de path exportado", "Segmento sobre el modelo actual", "Ejemplo (cilindro)"],
                  horizontal=True)
    path_df = None
    if lm == "Fichero de path exportado":
        pf = st.file_uploader("Path (distancia + componentes)", key="scl")
        if pf is not None:
            path_df, _, _ = canonicalize(read_table(pf))
            dcol = st.selectbox("Columna de distancia", list(path_df.columns))
            path_df = path_df.rename(columns={dcol: "s"})
    elif lm == "Segmento sobre el modelo actual":
        if not g.has_coords:
            st.info("El modelo no tiene coordenadas.")
        else:
            c = st.columns(2)
            p0 = c[0].text_input("Punto inicial x, y, z", "0, 10, 0")
            p1 = c[1].text_input("Punto final x, y, z", "0, 30, 0")
            try:
                path_df = sample_along_line(g, [float(v) for v in p0.split(",")], [float(v) for v in p1.split(",")])
                st.caption("Muestreo IDW de nodos cercanos; para diseño es preferible exportar el path del programa MEF.")
            except Exception as exc:  # noqa: BLE001
                st.error(str(exc))
    else:
        from fea_results.samples import thick_cylinder_path

        path_df = thick_cylinder_path()
    allow = st.number_input("Tensión admisible S [MPa] (0 = sin comprobación)", 0.0, 5000.0, 0.0)
    if path_df is not None:
        try:
            lr = linearize(path_df, "s", allowable=allow or None)
            c = st.columns(4)
            c[0].metric("Pm [MPa]", f"{lr.pm:.4g}")
            c[1].metric("Pm+Pb máx [MPa]", f"{lr.pm_pb:.4g}")
            c[2].metric("Pico máx [MPa]", f"{lr.peak_max:.4g}")
            c[3].metric("Espesor t [mm]", f"{lr.thickness:.4g}")
            if lr.checks is not None:
                st.dataframe(lr.checks, width="stretch")
            _show(plots.linearization_plot(lr, allow or None))
        except ValueError as exc:
            st.error(str(exc))

# --- Fatiga
with tabs[7]:
    if material is None or material.ultimate_strength is None:
        st.info("Defina un material con Sut en la barra lateral.")
    else:
        fm = st.radio("Ciclo de carga", ["Relación R sobre el caso actual", "Caso mínimo en otro fichero"], horizontal=True)
        crit = st.selectbox("Criterio de tensión media", MEAN_STRESS_CRITERIA)
        fres = None
        if fm.startswith("Relación"):
            R = st.number_input("R = σmin/σmax", -1.0, 0.99, 0.0, 0.1)
            fres = evaluate_fatigue(g, None, material, crit, R)
        else:
            mf = st.file_uploader("Resultados del caso mínimo", key="fatmin")
            if mf is not None:
                fres = evaluate_fatigue(g, _load_bytes(mf.getvalue(), mf.name, su, lu, fu), material, crit)
        if fres is not None:
            c = st.columns(3)
            c[0].metric("CS fatiga mínimo", f"{fres.min_sf:.2f}")
            c[1].metric("Se [MPa]", f"{fres.se:.4g}", "estimado" if fres.se_estimated else None)
            c[2].metric("id crítico", str(fres.id_min))
            for w in fres.warnings:
                st.warning(w)
            _show(plots.goodman_plot(fres, material))

# --- Informe
with tabs[8]:
    title = st.text_input("Título", "Informe de resultados MEF")
    project = st.text_input("Proyecto", "")
    author = st.text_input("Autor", "")
    if st.button("Generar informe", type="primary"):
        html = render_html(rep, title=title, project=project, author=author)
        st.download_button("⬇ Descargar HTML", html.encode("utf-8"), "informe_fea.html", "text/html")
        with tempfile.TemporaryDirectory() as tmp:
            xp = write_excel(rep, Path(tmp) / "informe_fea.xlsx")
            st.download_button("⬇ Descargar Excel", xp.read_bytes(), "informe_fea.xlsx",
                               "application/vnd.openxmlformats-officedocument.spreadsheetml.sheet")
        st.success("Informe generado.")
