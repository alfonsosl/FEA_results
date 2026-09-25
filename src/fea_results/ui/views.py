"""Ventanas (páginas) de la aplicación.

Cada función es una página de la navegación lateral y organiza su contenido
en ventanas (:func:`fea_results.ui.components.window`).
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
from fea_results.analysis.safety import safety_factor_array
from fea_results.analysis.steps import history
from fea_results.conclusions import executive_summary
from fea_results.ui import dialogs
from fea_results.ui.components import (FIELD_GROUPS, SHORT_NAMES, entity_plural, findings_panel, fmt_num,
                                       friendly_field, grouped_stats, show_fig, table, window)
from fea_results.ui.state import EXAMPLES, get_material_obj, get_report, get_resultset, load_example
from fea_results.ui.theme import STATUS, kpi_cards


# --------------------------------------------------------------------------
def current():
    """(ResultSet, AnalysisReport) del proyecto activo, o ventana de bienvenida y st.stop()."""
    lr = get_resultset()
    if lr.error:
        with window("No se ha podido leer", "⚠️"):
            st.error(lr.error)
            st.caption("Revise el formato y las unidades, o abra otro fichero.")
            if st.button("📂 Abrir otros ficheros", type="primary"):
                dialogs.open_dialog()
        st.stop()
    if lr.rs is None:
        welcome()
        st.stop()
    return lr.rs, get_report(lr.rs)


def _refs(rep) -> dict[str, float]:
    m, f = rep.material, rep.config.field
    if m is None or not m.yield_strength or f not in ("von_mises", "tresca", "s1"):
        return {}
    return {"Sy": m.yield_strength, f"Sy/{rep.config.required_sf:g}": m.yield_strength / rep.config.required_sf}


# --------------------------------------------------------------------------
def welcome() -> None:
    with window("Bienvenido a FEA Results", "👋", "post-procesado analítico de resultados MEF"):
        st.markdown(
            "Esta aplicación **complementa** a su programa de elementos finitos: en lugar de mapas de color, "
            "le da **gráficas, tablas y conclusiones** para decidir si el diseño cumple y si el modelo es fiable.")
        c = st.columns(3)
        steps = [("1", "Abra sus resultados", "CSV/XLSX de cualquier programa, Abaqus .rpt, CalculiX .frd, "
                  "OP2 y ficheros de Altair OptiStruct (.fem, .disp, .strs, .spcf, .out)."),
                 ("2", "Configure el análisis", "Material, coeficiente de seguridad requerido, criterio de fallo y "
                  "comprobaciones opcionales (desplazamiento admisible, equilibrio)."),
                 ("3", "Revise y exporte", "Resumen con veredicto, zonas críticas, convergencia, fatiga… y descarga "
                  "del informe HTML y del Excel con gráficas.")]
        for col, (n, t, p) in zip(c, steps):
            col.markdown(f'<div class="step"><span class="n">{n}</span><span class="t">{t}</span><p>{p}</p></div>',
                         unsafe_allow_html=True)
        st.write("")
        b = st.columns([1, 1, 2])
        if b[0].button("📂 Abrir ficheros", type="primary", width="stretch"):
            dialogs.open_dialog()
        if b[1].button("⚙️ Configurar", width="stretch"):
            dialogs.config_dialog()
    with window("Probar con un ejemplo", "🧪", "datos sintéticos con solución analítica conocida"):
        cols = st.columns(3)
        for i, name in enumerate(EXAMPLES):
            if cols[i % 3].button(name, key=f"ex_{i}", width="stretch"):
                load_example(name)
                if st.session_state.material_key == "(ninguno)":
                    st.session_state.material_key = "S355"
                st.rerun()


# --------------------------------------------------------------------------
def page_summary() -> None:
    rs, rep = current()
    s = rep.safety
    items = []
    if s is not None:
        n = s.min_sf_yield if s.min_sf_yield is not None else s.min_sf_ultimate
        items.append(("CS mínimo", f"{n:.2f}", f"requerido {s.required:g} · margen {100 * s.margin:+.1f} %", s.status))
        if s.max_equivalent is not None:
            items.append(("σ equivalente máx.", f"{s.max_equivalent:.4g} MPa", s.criterion_label.split(" (")[0], None))
        if s.pct_yielded is not None:
            items.append(("Puntos > Sy", f"{s.pct_yielded:.2f} %", "fracción plastificada",
                          "critical" if s.pct_yielded >= 1 else ("warning" if s.pct_yielded > 0 else "ok")))
    if "u" in rep.governing.data:
        items.append(("Desplazamiento máx.", f"{rep.governing.data['u'].max():.4g} mm", None, None))
    items.append((entity_plural(rs.entity).capitalize(), f"{len(rep.governing):,}".replace(",", "."),
                  f"{len(rs.steps)} pasos" if rs.steps else "1 paso", None))
    st.markdown(kpi_cards(items), unsafe_allow_html=True)

    left, right = st.columns([3, 2])
    with left:
        with window("Conclusiones y recomendaciones", "📋", badge=f"{len(rep.findings)} hallazgos"):
            findings_panel(rep.findings)
    with right:
        fg, bg, icon, label = STATUS[rep.overall_status]
        with window("Veredicto", "🏁"):
            st.markdown(f'<div style="background:{bg};color:{fg};border-radius:10px;padding:12px 14px;'
                        f'font-weight:800;font-size:1.25rem">{icon} {label}</div>', unsafe_allow_html=True)
            st.write(executive_summary(rep))
        with window("Distribución", "📈", friendly_field(rep.config.field)):
            show_fig(plots.exceedance_plot(rep.governing, rep.config.field, _refs(rep)))
        if rep.hotspot_table is not None and len(rep.hotspot_table):
            with window("Zonas críticas", "🎯", badge=f"{len(rep.hotspots)} zonas"):
                table(rep.hotspot_table[["zona", "pico", "id pico", "posición pico [mm]", "sospechosa"]].head(5))


# --------------------------------------------------------------------------
def page_data() -> None:
    rs, rep = current()
    meta = rs.metadata
    c1, c2 = st.columns([2, 3])
    with c1:
        with window("Fichero", "📄"):
            u = meta.get("original_units", {})
            info = pd.DataFrame([
                ("Origen", rs.source), ("Entidad", entity_plural(rs.entity)), ("Filas", f"{len(rs):,}".replace(",", ".")),
                ("Pasos", len(rs.steps) or 1), ("Coordenadas", "sí" if rs.has_coords else "no"),
                ("Unidad de tensión", u.get("stress") or "MPa (supuesta)"),
                ("Unidad de longitud", u.get("length") or "mm (supuesta)"),
                ("Unidad de fuerza", u.get("force") or "N (supuesta)"),
                ("Campos derivados", ", ".join(meta.get("derived_fields", [])) or "—"),
            ], columns=["concepto", "valor"]).astype(str)
            table(info)
            for w in meta.get("warnings", []):
                st.warning(w)
        with window("Correspondencia de columnas", "🔗", badge=str(len(meta.get("column_mapping", {})))):
            cm = meta.get("column_mapping", {})
            table(pd.DataFrame({"cabecera original": list(cm), "nombre interno": list(cm.values())}), height=260)
    with c2:
        with window("Tabla de resultados", "🗂️", "normalizada a N-mm-MPa"):
            groups = [g for g, cols in FIELD_GROUPS.items() if any(c in rs.data for c in cols)]
            sel = st.pills("Grupos de columnas", groups, selection_mode="multi", default=groups[:2])
            base = [c for c in ("id", "step", "x", "y", "z") if c in rs.data]
            cols = base + [c for g in (sel or []) for c in FIELD_GROUPS[g] if c in rs.data]
            df = rs.data[cols]
            q = st.text_input("Filtrar por id (p. ej. 12 o 10-50)", "")
            if q.strip():
                try:
                    a, _, b = q.partition("-")
                    lo, hi = int(a), int(b or a)
                    df = df[(df["id"] >= lo) & (df["id"] <= hi)]
                except ValueError:
                    st.caption("Formato no válido: use un número o un rango a-b.")
            table(df.rename(columns=SHORT_NAMES), height=420)
            st.download_button("⬇ Descargar CSV normalizado", rs.data.to_csv(index=False).encode("utf-8"),
                               "resultados_normalizados.csv", "text/csv")


# --------------------------------------------------------------------------
def page_statistics() -> None:
    rs, rep = current()
    g, f = rep.governing, rep.config.field
    with window("Estadística por campo", "📊", "paso determinante" if rs.is_multistep else None):
        groups = grouped_stats(rep.stats)
        tabs = st.tabs(list(groups))
        for tab, (name, df) in zip(tabs, groups.items()):
            with tab:
                table(df)
    refs = _refs(rep)
    c1, c2 = st.columns(2)
    with c1:
        with window("Curva de excedencia", "📈", SHORT_NAMES.get(f, f)):
            show_fig(plots.exceedance_plot(g, f, refs))
            st.caption("% de puntos que supera cada nivel. En el cruce con Sy se lee la fracción plastificada.")
    with c2:
        with window("Histograma", "📊", SHORT_NAMES.get(f, f)):
            bins = st.slider("Intervalos", 10, 200, 50, key="bins")
            show_fig(plots.histogram(g, f, refs, bins=bins))
    with window("Valores máximos", "🔝"):
        n = st.slider("Número de puntos", 5, 50, 10, key="topn")
        tn = top_n(g, f, n)
        c1, c2 = st.columns([2, 3])
        with c1:
            table(tn.rename(columns=SHORT_NAMES), height=min(38 * (n + 1), 520))
        with c2:
            show_fig(plots.top_n_bar(tn, f, refs))
    if g.has("s1", "s3"):
        with window("Estado tensional", "🧭", "σ1 frente a σ3"):
            c1, c2 = st.columns([3, 2])
            with c1:
                show_fig(plots.principal_scatter(g, rep.material))
            c2.caption("Cada punto es un nodo. Compresión dominante (σ3 ≪ 0 con σ1 ≈ 0) indica revisar el pandeo. "
                       "La línea discontinua es Tresca σ1 − σ3 = Sy (proyección que ignora σ2).")


# --------------------------------------------------------------------------
def page_strength() -> None:
    rs, rep = current()
    s = rep.safety
    if s is None:
        with window("Resistencia", "🛡️"):
            st.info(rep.extra.get("safety_error", "Defina un material para calcular coeficientes de seguridad."))
            if st.button("⚙️ Configurar material", type="primary"):
                dialogs.config_dialog(rs)
        return
    n = s.min_sf_yield if s.min_sf_yield is not None else s.min_sf_ultimate
    st.markdown(kpi_cards([
        ("CS mínimo", f"{n:.2f}", f"requerido {s.required:g}", s.status),
        ("Margen de seguridad", f"{100 * s.margin:+.1f} %", "MS = n/n_req − 1", s.status),
        ("Puntos bajo el CS requerido", f"{s.pct_below_required:.2f} %", None, None),
        ("Ubicación del mínimo", f"id {s.id_min}", ", ".join(fmt_num(v) for v in (s.location_min or ())) or None,
         None),
    ]), unsafe_allow_html=True)
    c1, c2 = st.columns([3, 2])
    with c1:
        with window("Distribución del coeficiente de seguridad", "🛡️", s.criterion_label):
            sf = safety_factor_array(rep.governing, rep.material, s.criterion,
                                     "yield" if s.min_sf_yield is not None else "ultimate")
            show_fig(plots.safety_factor_curve(sf, s.required))
    with c2:
        with window("Parámetros", "🧾"):
            d = {k: (", ".join(fmt_num(x) for x in v) if isinstance(v, tuple) else v) for k, v in s.as_dict().items()}
            names = {"criterion_label": "Criterio", "required": "CS requerido", "min_sf_yield": "CS mín. (Sy)",
                     "min_sf_ultimate": "CS mín. (Sut)", "margin": "Margen", "id_min": "id del mínimo",
                     "location_min": "Posición [mm]", "pct_below_required": "% bajo requerido",
                     "pct_yielded": "% por encima de Sy", "max_equivalent": "σ eq. máx. [MPa]", "status": "Estado"}
            rows = [(names[k], fmt_num(v) if isinstance(v, float) else str(v)) for k, v in d.items() if k in names]
            table(pd.DataFrame(rows, columns=["parámetro", "valor"]))
    with window("Puntos con menor coeficiente de seguridad", "🔻", badge="50"):
        worst = s.table.sort_values(s.table.columns[1]).head(50)
        table(worst, height=360)


# --------------------------------------------------------------------------
def page_hotspots() -> None:
    rs, rep = current()
    if rep.hotspot_table is None or rep.hotspot_table.empty:
        with window("Zonas críticas", "🎯"):
            st.info(rep.extra.get("hotspot_error", "Sin zonas críticas: se necesitan coordenadas nodales."))
        return
    with window("Zonas críticas", "🎯", "agrupación de los puntos por encima del percentil 99",
                badge=f"{len(rep.hotspots)} zonas"):
        table(rep.hotspot_table)
    for h in rep.hotspots:
        fg, bg, icon, _ = STATUS["warning" if h.suspicious else ("info" if h.flags else "ok")]
        with window(f"Zona {h.rank}", "📍", f"pico {h.peak:.4g} en id {h.id_peak}",
                    badge="sospechosa" if h.suspicious else "sin indicios"):
            c = st.columns(4)
            c[0].metric("Nodos en la zona", h.n_nodes)
            c[1].metric("Caída a vecinos", f"{100 * h.drop:.0f} %")
            c[2].metric("Tamaño de malla local", f"{h.mesh_size:.3g} mm")
            c[3].metric("Junto a apoyo", "sí" if h.near_constraint else "no")
            for fl in h.flags:
                st.markdown(f'<div style="color:{fg}">{icon} {fl}</div>', unsafe_allow_html=True)
    st.caption("Indicadores heurísticos (docs/fundamentos_teoricos.md §4). Confírmelos con un estudio de convergencia.")


# --------------------------------------------------------------------------
def page_steps() -> None:
    rs, rep = current()
    if not rs.is_multistep:
        with window("Análisis multipaso", "⏱️"):
            st.info("El fichero contiene un único paso de carga o subcaso.")
        return
    with window("Resumen por paso", "🗒️", badge=f"{len(rs.steps)} pasos"):
        stt = rep.steps_table
        avail = [f for f in dict.fromkeys(c[0] for c in stt.columns if isinstance(c, tuple)) if f != "time"]
        default = [f for f in (rep.config.field, "u", "rf") if f in avail] or avail[:3]
        sel = st.multiselect("Magnitudes", avail, default=default, format_func=lambda f: SHORT_NAMES.get(f, f))
        stat = st.segmented_control("Valor por paso", ["max", "min", "mean"], default="max",
                                    format_func=lambda v: {"max": "Máximo", "min": "Mínimo", "mean": "Media"}[v])
        cols = {("time", ""): "tiempo"} if ("time", "") in stt.columns else {}
        cols.update({(f, stat or "max"): SHORT_NAMES.get(f, f) for f in sel})
        view = stt[list(cols)].copy()
        view.columns = list(cols.values())
        table(view.reset_index().rename(columns={"step": "paso"}), height=300)
    c1, c2 = st.columns(2)
    with c1:
        with window("Historia", "📉"):
            opts = [f for f in rs.fields if f != "time"]
            hf = st.selectbox("Campo", opts, index=opts.index(rep.config.field) if rep.config.field in opts else 0)
            node = st.text_input("Nodo (vacío = máximo global)", "")
            try:
                hist = history(rs, hf, int(node) if node.strip() else None)
                show_fig(plots.step_plot(hist, "step", hf))
            except ValueError:
                st.warning("Id de nodo no válido.")
    with c2:
        with window("Carga-desplazamiento", "📐"):
            if rep.load_disp is not None:
                show_fig(plots.load_displacement_plot(rep.load_disp))
                st.write(rep.load_disp.message)
            else:
                st.info("Se necesitan reacciones y desplazamientos en cada paso.")


# --------------------------------------------------------------------------
def page_model() -> None:
    rs, rep = current()
    model = rs.metadata.get("model")
    out = rs.metadata.get("out")
    if model is None and out is None:
        with window("Modelo y registro del cálculo", "🏗️"):
            st.info("Esta ventana muestra la información del fichero de entrada (.fem/.bdf) y del registro .out de "
                    "Altair OptiStruct. Ábralos junto a los resultados.")
        return
    if model is not None:
        c1, c2 = st.columns([2, 3])
        with c1:
            with window("Modelo", "🏗️", Path(model.source).name):
                table(model.summary_table().astype(str))
                for w in model.warnings:
                    st.warning(w)
        with c2:
            with window("Elementos", "🧱", badge=f"{len(model.elements)}"):
                table(model.element_summary())
            if not model.materials.empty:
                with window("Materiales (MAT1)", "🧪"):
                    table(model.materials.dropna(axis=1, how="all"), fmt="%.5g")
        c1, c2 = st.columns(2)
        with c1:
            with window("Subcasos", "🗂️", badge=f"{len(model.subcases)}"):
                table(pd.DataFrame(model.subcases) if model.subcases else pd.DataFrame({"—": ["sin subcasos"]}))
        with c2:
            with window("Cargas aplicadas (FORCE / MOMENT)", "➡️"):
                if model.load_sets:
                    rows = [(sid, *v) for sid, v in model.load_sets.items()]
                    table(pd.DataFrame(rows, columns=["conjunto", "Fx", "Fy", "Fz", "Mx", "My", "Mz"]))
                else:
                    st.caption("Sin cargas FORCE/MOMENT.")
    if out is not None:
        with window("Registro del cálculo (.out)", "📜", f"OptiStruct {out.version or ''}".strip(),
                    badge=f"{len(out.errors)} errores · {len(out.warnings)} avisos"):
            for e in out.errors[:20]:
                st.error(e)
            for w in out.warnings[:20]:
                st.warning(w)
            if not out.metrics.empty:
                table(out.metrics)
            if not out.modes.empty:
                st.markdown(f"**{out.modes.attrs.get('cabecera', 'Modos')}**")
                table(out.modes)
            with st.expander("Texto completo del .out"):
                st.code(out.text[:200000], language=None)


# --------------------------------------------------------------------------
def page_convergence() -> None:
    rs, rep = current()
    with window("Estudio de convergencia de malla", "🔁", "Richardson · GCI (Celik 2008)"):
        mode = st.segmented_control("Entrada", ["Valores manuales", "Ficheros de cada malla"],
                                    default="Valores manuales")
        res = None
        if mode == "Valores manuales":
            base = pd.DataFrame({"h (tamaño de elemento)": [4.0, 2.0, 1.0], "valor": [0.0, 0.0, 0.0]})
            ed = st.data_editor(base, num_rows="dynamic", width="stretch").dropna()
            if (ed["valor"] != 0).sum() >= 2:
                res = mesh_convergence(ed.iloc[:, 0].tolist(), ed.iloc[:, 1].tolist())
        else:
            from fea_results.readers import load

            files = st.file_uploader("Un fichero por malla", accept_multiple_files=True, key="conv")
            c = st.columns(2)
            pt = c[0].text_input("Punto de evaluación x, y, z (vacío = máximo)")
            dim = c[1].selectbox("Dimensión (para h = N^-1/d)", [3, 2])
            if files and len(files) >= 2:
                rss = []
                for f in files:
                    b = io.BytesIO(f.getvalue())
                    b.name = f.name
                    rss.append(load(b))
                point = tuple(float(v) for v in pt.split(",")) if pt.strip() else None
                res = convergence_from_results(rss, rep.config.field, point, dim)
    if res is not None:
        c1, c2 = st.columns([2, 3])
        with c1:
            with window("Resultado", "✅"):
                items = []
                if res.order is not None:
                    items.append(("Orden observado p", f"{res.order:.2f}", None, None))
                if res.extrapolated is not None:
                    items.append(("Valor extrapolado", f"{res.extrapolated:.5g}", None, None))
                if res.gci_fine is not None:
                    items.append(("GCI malla fina", f"{100 * res.gci_fine:.2f} %", None,
                                  "ok" if res.status == "converged" else "warning"))
                st.markdown(kpi_cards(items), unsafe_allow_html=True)
                (st.success if res.status == "converged" else st.warning)(res.message)
                table(res.table)
        with c2:
            with window("Gráfica", "📈"):
                show_fig(plots.convergence_plot(res))


# --------------------------------------------------------------------------
def page_linearization() -> None:
    rs, rep = current()
    g = rep.governing
    with window("Linealización de tensiones", "📏", "ASME VIII-2 Anexo 5-A"):
        mode = st.segmented_control("Origen de la SCL", ["Path exportado", "Segmento sobre el modelo", "Ejemplo"],
                                    default="Segmento sobre el modelo" if g.has_coords else "Ejemplo")
        path_df = None
        if mode == "Path exportado":
            from fea_results.readers.tabular import canonicalize, read_table

            pf = st.file_uploader("Tabla del path (distancia + componentes)", key="scl")
            if pf is not None:
                path_df, _, _ = canonicalize(read_table(pf))
                dcol = st.selectbox("Columna de distancia", list(path_df.columns))
                path_df = path_df.rename(columns={dcol: "s"})
        elif mode == "Segmento sobre el modelo":
            if not g.has_coords:
                st.info("El modelo no tiene coordenadas.")
            else:
                c = st.columns(2)
                p0 = c[0].text_input("Punto inicial x, y, z", "0, 10, 0")
                p1 = c[1].text_input("Punto final x, y, z", "0, 30, 0")
                try:
                    path_df = sample_along_line(g, [float(v) for v in p0.split(",")],
                                                [float(v) for v in p1.split(",")])
                    st.caption("Muestreo por interpolación de los nodos cercanos; para diseño, exporte el path desde "
                               "el programa MEF.")
                except Exception as exc:  # noqa: BLE001
                    st.error(str(exc))
        else:
            from fea_results.samples import thick_cylinder_path

            path_df = thick_cylinder_path()
        allow = st.number_input("Tensión admisible S [MPa] (0 = sin comprobación)", 0.0, 5000.0, 0.0)
    if path_df is not None:
        try:
            lr = linearize(path_df, "s", allowable=allow or None)
        except ValueError as exc:
            st.error(str(exc))
            return
        st.markdown(kpi_cards([("Pm", f"{lr.pm:.4g} MPa", "membrana", None),
                               ("Pm + Pb", f"{lr.pm_pb:.4g} MPa", "membrana + flexión", None),
                               ("Pico máx.", f"{lr.peak_max:.4g} MPa", None, None),
                               ("Espesor t", f"{lr.thickness:.4g} mm", None, None)]), unsafe_allow_html=True)
        c1, c2 = st.columns([3, 2])
        with c1:
            with window("Perfil de tensiones", "📈"):
                show_fig(plots.linearization_plot(lr, allow or None))
        with c2:
            if lr.checks is not None:
                with window("Comprobación", "✅"):
                    table(lr.checks)
                    st.caption("La clasificación primaria/secundaria corresponde al ingeniero.")


# --------------------------------------------------------------------------
def page_fatigue() -> None:
    rs, rep = current()
    material = get_material_obj()
    if material is None or material.ultimate_strength is None:
        with window("Fatiga", "🔄"):
            st.info("Defina un material con Sut.")
            if st.button("⚙️ Configurar material", type="primary"):
                dialogs.config_dialog(rs)
        return
    with window("Fatiga a alto número de ciclos", "🔄", "corrección de tensión media"):
        c = st.columns(3)
        fm = c[0].segmented_control("Ciclo de carga", ["Relación R", "Caso mínimo en fichero"], default="Relación R")
        crit = c[1].selectbox("Criterio", MEAN_STRESS_CRITERIA)
        res = None
        if fm == "Relación R":
            R = c[2].number_input("R = σmin/σmax", -1.0, 0.99, 0.0, 0.1)
            res = evaluate_fatigue(rep.governing, None, material, crit, R)
        else:
            from fea_results.readers import load

            mf = st.file_uploader("Resultados del caso mínimo", key="fatmin")
            if mf is not None:
                b = io.BytesIO(mf.getvalue())
                b.name = mf.name
                res = evaluate_fatigue(rep.governing, load(b), material, crit)
    if res is not None:
        st.markdown(kpi_cards([
            ("CS fatiga mínimo", f"{res.min_sf:.2f}", None, "ok" if res.min_sf >= 1 else "critical"),
            ("Se", f"{res.se:.4g} MPa", "estimado sin Marin" if res.se_estimated else "indicado", None),
            ("Punto crítico", f"id {res.id_min}", f"σa = {res.sa_at_min:.4g} · σm = {res.sm_at_min:.4g}", None),
        ]), unsafe_allow_html=True)
        for w in res.warnings:
            st.warning(w)
        with window("Diagrama de Haigh", "📈"):
            show_fig(plots.goodman_plot(res, material))


# --------------------------------------------------------------------------
def page_export() -> None:
    rs, rep = current()
    from fea_results.report import render_html, to_json
    from fea_results.report.excel import write_excel

    with window("Datos del informe", "📝"):
        c = st.columns(3)
        title = c[0].text_input("Título", "Informe de resultados MEF")
        project = c[1].text_input("Proyecto", "")
        author = c[2].text_input("Autor", "")
    c1, c2 = st.columns(2)
    with c1:
        with window("Informe HTML", "🌐", "un único fichero con gráficas"):
            st.caption("Veredicto, conclusiones, gráficas, zonas críticas, tablas y datos de entrada.")
            if st.button("Generar HTML", width="stretch"):
                st.session_state["_html"] = render_html(rep, title=title, project=project, author=author)
            if st.session_state.get("_html"):
                st.download_button("⬇ Descargar informe HTML", st.session_state["_html"].encode("utf-8"),
                                   "informe_fea.html", "text/html", type="primary", width="stretch")
    with c2:
        with window("Libro Excel", "📗", "tablas + gráficas"):
            st.caption("Resumen, estadística, seguridad, zonas críticas, pasos, modelo, gráficas nativas de Excel y "
                       "hoja con todas las figuras.")
            if st.button("Generar Excel", width="stretch"):
                with tempfile.TemporaryDirectory() as tmp:
                    p = write_excel(rep, Path(tmp) / "informe_fea.xlsx", project=project, author=author)
                    st.session_state["_xlsx"] = p.read_bytes()
            if st.session_state.get("_xlsx"):
                st.download_button("⬇ Descargar Excel", st.session_state["_xlsx"], "informe_fea.xlsx",
                                   "application/vnd.openxmlformats-officedocument.spreadsheetml.sheet",
                                   type="primary", width="stretch")
    with window("Otros formatos", "🗃️"):
        c = st.columns(2)
        c[0].download_button("⬇ Datos normalizados (CSV)", rs.data.to_csv(index=False).encode("utf-8"),
                             "resultados_normalizados.csv", "text/csv", width="stretch")
        c[1].download_button("⬇ Resumen (JSON)", to_json(rep).encode("utf-8"), "resumen_fea.json",
                             "application/json", width="stretch")


# --------------------------------------------------------------------------
def page_help() -> None:
    from fea_results.readers.altair import SUPPORT_TABLE

    with window("Formatos admitidos", "📚"):
        general = pd.DataFrame([
            (".csv .txt .dat .xlsx", "Cualquier programa (ANSYS, SOLIDWORKS, COMSOL, Inventor…)", "Tabla exportada"),
            (".rpt", "Abaqus/CAE", "Report → Field Output (tabla)"),
            (".frd", "CalculiX", "ASCII"),
            (".op2", "Altair OptiStruct, MSC/Simcenter Nastran", "Binario (pyNastran)"),
            ("Estudio SOLIDWORKS", "SOLIDWORKS Simulation", "API (línea de comandos: fea-results solidworks)"),
        ], columns=["extensión", "programa", "notas"])
        table(general)
    with window("Altair OptiStruct", "🅰️", "qué se lee de cada fichero"):
        table(SUPPORT_TABLE)
        st.caption("Abra a la vez el .fem y los resultados (.op2 o .disp/.strs/.spcf) y, si quiere, el .out: se "
                   "combinan automáticamente y el equilibrio se comprueba con las cargas del modelo.")
    with window("Cómo leer los resultados", "💡"):
        st.markdown(
            "- **Veredicto**: CUMPLE / REVISAR / NO CUMPLE según las reglas documentadas en "
            "`docs/motor_conclusiones.md`.\n"
            "- **Antes de rediseñar** por un «NO CUMPLE», revise la ventana *Zonas críticas*: un pico junto a un "
            "apoyo o aislado suele ser una singularidad, y se confirma con *Convergencia*.\n"
            "- Las unidades internas son **N-mm-MPa**; indíquelas al abrir si el fichero no las incluye.")
