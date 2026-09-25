"""Marco de la aplicación: barra de aplicación, navegación por módulos y barra de estado."""

from __future__ import annotations

import streamlit as st

from fea_results.ui import dialogs, views
from fea_results.ui.state import get_report, get_resultset, init_state, material_label
from fea_results.ui.theme import chip, esc, inject_css, status_bar

PAGES = {
    "Proyecto": [
        (views.page_summary, "Resumen", ":material/dashboard:", "resumen", True),
        (views.page_data, "Datos de entrada", ":material/table_chart:", "datos", False),
        (views.page_model, "Modelo y registro", ":material/account_tree:", "modelo", False),
    ],
    "Resultados": [
        (views.page_statistics, "Estadística", ":material/bar_chart:", "estadistica", False),
        (views.page_strength, "Resistencia", ":material/shield:", "resistencia", False),
        (views.page_hotspots, "Zonas críticas", ":material/crisis_alert:", "zonas", False),
        (views.page_steps, "Multipaso", ":material/timeline:", "multipaso", False),
    ],
    "Herramientas": [
        (views.page_convergence, "Convergencia de malla", ":material/grid_on:", "convergencia", False),
        (views.page_linearization, "Linealización ASME", ":material/straighten:", "linealizacion", False),
        (views.page_fatigue, "Fatiga", ":material/autorenew:", "fatiga", False),
    ],
    "Salida": [
        (views.page_export, "Exportar", ":material/download:", "exportar", False),
        (views.page_help, "Ayuda y formatos", ":material/help:", "ayuda", False),
    ],
}


def _app_bar(pages_by_key) -> None:
    lr = get_resultset()
    rs = lr.rs
    status_html = ""
    if rs is not None:
        try:
            status_html = chip(get_report(rs).overall_status)
        except Exception:  # noqa: BLE001 - el error se muestra en la ventana
            status_html = ""
    name = st.session_state.dataset_name or "Ningún fichero abierto"
    st.markdown(
        f'<div class="app-bar"><div class="app-brand"><span class="logo">FE</span>FEA Results</div>'
        f'<div class="app-file">📄 {esc(name)}</div>{status_html}</div>', unsafe_allow_html=True)
    c = st.columns([1, 1, 1, 5])
    if c[0].button("📂 Abrir", width="stretch", help="Abrir ficheros de resultados o un ejemplo"):
        dialogs.open_dialog()
    if c[1].button("⚙️ Configurar", width="stretch", help="Material, criterios y comprobaciones"):
        dialogs.config_dialog(rs)
    if c[2].button("⬇ Exportar", width="stretch", help="Informe HTML, Excel con gráficas, CSV, JSON",
                   disabled=rs is None):
        st.switch_page(pages_by_key["exportar"])


def _status_bar() -> None:
    lr = get_resultset()
    parts = [("Fichero", st.session_state.dataset_name or "—")]
    if lr.rs is not None:
        rs = lr.rs
        from fea_results.ui.components import entity_plural

        parts += [("Entidades", f"{len(rs.last_step()):,} {entity_plural(rs.entity)}".replace(",", ".")),
                  ("Pasos", str(len(rs.steps) or 1)), ("Unidades", "N · mm · MPa")]
    parts += [("Material", material_label()), ("CS requerido", f"{st.session_state.required_sf:g}")]
    status_bar(parts)


def run() -> None:
    st.set_page_config(page_title="FEA Results", page_icon="📊", layout="wide", initial_sidebar_state="expanded")
    init_state()
    inject_css()
    nav, by_key = {}, {}
    for section, items in PAGES.items():
        nav[section] = []
        for fn, title, icon, key, default in items:
            p = st.Page(fn, title=title, icon=icon, url_path=key, default=default)
            nav[section].append(p)
            by_key[key] = p
    page = st.navigation(nav, position="sidebar")
    with st.sidebar:
        st.caption("FEA Results · post-procesado analítico de resultados MEF")
    _app_bar(by_key)
    _status_bar()  # antes de la página: algunas ventanas detienen el script con st.stop()
    page.run()
