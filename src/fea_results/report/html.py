"""Generación de informes: HTML autocontenido, Excel y JSON.

El HTML incrusta las figuras en base64, de modo que es un único fichero que
se puede enviar por correo o adjuntar a una memoria de cálculo.
"""

from __future__ import annotations

import datetime as _dt
import json
from importlib import resources
from pathlib import Path

import numpy as np
import pandas as pd
from jinja2 import Environment, select_autoescape

from fea_results import plots
from fea_results.analysis.safety import safety_factor_array
from fea_results.conclusions import executive_summary

STATUS_TEXT = {"ok": "CUMPLE", "warning": "REVISAR", "critical": "NO CUMPLE / NO VÁLIDO"}


def _table_html(df: pd.DataFrame | None, index: bool = False, float_fmt: str = "{:.4g}") -> str:
    if df is None or len(df) == 0:
        return ""
    def cell(v, f=float_fmt):
        if isinstance(v, (float, np.floating)):
            return f.format(v) if np.isfinite(v) else "—"
        return str(v)

    fmt = {c: cell for c in df.columns}
    return df.to_html(index=index, classes="tbl", border=0, formatters=fmt, na_rep="—", escape=True)


def build_figures(rep) -> list[tuple[str, str, str]]:
    """Genera (título, descripción, png_base64) para el informe."""
    figs = []
    g, f = rep.governing, rep.config.field
    refs = {}
    if rep.material is not None:
        if rep.material.yield_strength:
            refs["Sy"] = rep.material.yield_strength
        if rep.material.yield_strength and rep.safety is not None:
            refs[f"Sy/{rep.safety.required:g}"] = rep.material.yield_strength / rep.safety.required
    stress_field = f in ("von_mises", "tresca", "s1")
    r = refs if stress_field else None

    figs.append(("Curva de excedencia", "Porcentaje de puntos que supera cada nivel. Donde la curva cruza "
                 "la línea de Sy se lee directamente qué fracción del modelo plastifica.",
                 plots.fig_to_base64(plots.exceedance_plot(g, f, r))))
    figs.append(("Histograma", "Distribución de valores (escala logarítmica para ver la cola de valores altos).",
                 plots.fig_to_base64(plots.histogram(g, f, r))))
    figs.append(("Valores máximos", "Nodos/elementos con los valores más altos.",
                 plots.fig_to_base64(plots.top_n_bar(rep.top, f, r))))
    if rep.safety is not None and rep.material is not None:
        try:
            crit = rep.safety.criterion
            sf = safety_factor_array(g, rep.material, crit, "yield" if rep.safety.min_sf_yield is not None else "ultimate")
            figs.append(("Coeficiente de seguridad", "Fracción de puntos con coeficiente de seguridad inferior a cada "
                         "valor. Idealmente la curva empieza a la derecha del CS requerido.",
                         plots.fig_to_base64(plots.safety_factor_curve(sf, rep.safety.required))))
        except ValueError:
            pass
    if g.has("s1", "s3"):
        figs.append(("Estado tensional", "σ1 frente a σ3 por punto: cuadrante superior izquierdo = cortante/"
                     "tracción-compresión; eje σ3 negativo dominante = compresión (revisar pandeo).",
                     plots.fig_to_base64(plots.principal_scatter(g, rep.material))))
    if rep.load_disp is not None:
        figs.append(("Carga-desplazamiento", rep.load_disp.message,
                     plots.fig_to_base64(plots.load_displacement_plot(rep.load_disp))))
    if rep.steps_table is not None and (f, "max") in rep.steps_table.columns:
        dfp = rep.steps_table[(f, "max")].reset_index()
        dfp.columns = ["paso", f]
        figs.append(("Evolución por paso", f"Máximo de {f} en cada paso.",
                     plots.fig_to_base64(plots.step_plot(dfp, "paso", f))))
    for key, (title, desc, fig) in rep.extra.get("figures", {}).items():
        figs.append((title, desc, plots.fig_to_base64(fig)))
    return figs


def render_html(rep, title: str = "Informe de resultados MEF", project: str = "", author: str = "") -> str:
    env = Environment(autoescape=select_autoescape(["html", "j2"]))
    tpl_text = resources.files("fea_results").joinpath("report/templates/report.html.j2").read_text(encoding="utf-8")
    tpl = env.from_string(tpl_text)
    s = rep.safety
    ctx = {
        "title": title,
        "project": project,
        "author": author,
        "date": _dt.datetime.now().strftime("%Y-%m-%d %H:%M"),
        "source": rep.rs.source,
        "entity": rep.rs.entity,
        "n_points": len(rep.governing),
        "n_steps": len(rep.rs.steps),
        "governing_step": rep.governing.metadata.get("step"),
        "fields": rep.rs.fields,
        "derived": rep.rs.metadata.get("derived_fields", []),
        "units": rep.rs.metadata.get("original_units", {}),
        "mapping": rep.rs.metadata.get("column_mapping", {}),
        "material": rep.material.to_dict() if rep.material else None,
        "config": rep.config.__dict__,
        "status": rep.overall_status,
        "status_text": STATUS_TEXT[rep.overall_status],
        "summary": executive_summary(rep),
        "findings": rep.findings,
        "safety": s.as_dict() if s else None,
        "stats_html": _table_html(rep.stats.reset_index()),
        "top_html": _table_html(rep.top),
        "hotspots_html": _table_html(rep.hotspot_table),
        "steps_html": _table_html(rep.steps_table.reset_index() if rep.steps_table is not None else None),
        "reactions_html": _table_html(rep.reactions.reset_index() if rep.reactions is not None else None),
        "equilibrium_html": _table_html(rep.equilibrium),
        "extra_tables": [(t, _table_html(df)) for t, df in rep.extra.get("tables", {}).items()],
        "figures": build_figures(rep),
    }
    return tpl.render(**ctx)


def write_html_report(rep, path: str | Path, **kwargs) -> Path:
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(render_html(rep, **kwargs), encoding="utf-8")
    return path


def write_excel(rep, path: str | Path) -> Path:
    """Exporta todas las tablas del análisis a un libro Excel (una hoja por tabla)."""
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with pd.ExcelWriter(path, engine="openpyxl") as xw:
        pd.DataFrame([{"severidad": f.label, "categoría": f.category, "conclusión": f.title,
                       "detalle": f.detail, "recomendación": f.recommendation} for f in rep.findings]
                     ).to_excel(xw, sheet_name="Conclusiones", index=False)
        rep.stats.to_excel(xw, sheet_name="Estadística")
        rep.top.to_excel(xw, sheet_name="Top N", index=False)
        if rep.safety is not None:
            pd.DataFrame([rep.safety.as_dict()]).T.rename(columns={0: "valor"}).astype(str).to_excel(
                xw, sheet_name="Seguridad")
            worst = rep.safety.table.sort_values(rep.safety.table.columns[1]).head(1000)
            worst.to_excel(xw, sheet_name="CS (1000 peores)", index=False)
        if rep.hotspot_table is not None and len(rep.hotspot_table):
            rep.hotspot_table.to_excel(xw, sheet_name="Zonas críticas", index=False)
        if rep.steps_table is not None:
            st = rep.steps_table.copy()
            st.columns = [" ".join(str(p) for p in c if p) if isinstance(c, tuple) else c for c in st.columns]
            st.to_excel(xw, sheet_name="Pasos")
        if rep.reactions is not None:
            rep.reactions.to_excel(xw, sheet_name="Reacciones")
        if rep.equilibrium is not None:
            rep.equilibrium.to_excel(xw, sheet_name="Equilibrio", index=False)
        for t, df in rep.extra.get("tables", {}).items():
            df.to_excel(xw, sheet_name=t[:31], index=False)
    return path


def to_json(rep) -> str:
    """Resumen serializable (para integraciones o trazabilidad)."""

    def conv(o):
        if isinstance(o, (np.integer,)):
            return int(o)
        if isinstance(o, (np.floating,)):
            return float(o)
        if isinstance(o, tuple):
            return list(o)
        return str(o)

    data = {
        "source": rep.rs.source,
        "status": rep.overall_status,
        "summary": executive_summary(rep),
        "material": rep.material.to_dict() if rep.material else None,
        "safety": rep.safety.as_dict() if rep.safety else None,
        "findings": [f.__dict__ for f in rep.findings],
        "hotspots": [{k: v for k, v in h.__dict__.items()} for h in rep.hotspots],
        "stats": json.loads(rep.stats.to_json(orient="index", force_ascii=False)),
    }
    return json.dumps(data, default=conv, ensure_ascii=False, indent=2)
