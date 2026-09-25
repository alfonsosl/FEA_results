"""Exportación a Excel con tablas formateadas y gráficas.

El libro incluye:

* **Resumen**: veredicto, datos del cálculo, indicadores clave y conclusiones
  coloreadas por severidad.
* Una hoja por tabla (estadística, valores máximos, seguridad, zonas críticas,
  pasos, reacciones, equilibrio, modelo…), con cabeceras destacadas, formato
  numérico, filtros, paneles inmovilizados y resaltado de los coeficientes de
  seguridad por debajo del requerido.
* **Gráficas nativas de Excel** (editables) para la curva de excedencia, los
  valores máximos, la evolución por paso y la curva carga-desplazamiento.
* Hoja **Gráficas** con las mismas figuras del informe HTML como imágenes.
"""

from __future__ import annotations

import io
from pathlib import Path

import numpy as np
import pandas as pd
from openpyxl import Workbook
from openpyxl.chart import BarChart, LineChart, Reference, ScatterChart, Series
from openpyxl.drawing.image import Image as XLImage
from openpyxl.formatting.rule import CellIsRule
from openpyxl.styles import Alignment, Border, Font, PatternFill, Side
from openpyxl.utils import get_column_letter

from fea_results.analysis.statistics import exceedance
from fea_results.conclusions import SEVERITY_LABEL, executive_summary
from fea_results.model import field_label

NAVY = "1F3A5F"
BLUE = "2A78D6"
GREY = "F2F4F7"
LINE = "D0D5DD"
SEV_FILL = {"critical": "F8D7D7", "warning": "FDEBC8", "info": "DCEBFB", "ok": "D9F2D9"}
SEV_FONT = {"critical": "A12626", "warning": "8A5A00", "info": "1C5CAB", "ok": "0B6B0B"}
STATUS_TEXT = {"ok": "CUMPLE", "warning": "REVISAR", "critical": "NO CUMPLE / NO VÁLIDO"}

_thin = Side(style="thin", color=LINE)
BORDER = Border(left=_thin, right=_thin, top=_thin, bottom=_thin)
HEAD_FILL = PatternFill("solid", fgColor=NAVY)
HEAD_FONT = Font(bold=True, color="FFFFFF")
TITLE_FONT = Font(bold=True, size=14, color=NAVY)
SUB_FONT = Font(bold=True, size=11, color=NAVY)


def _num_format(values: pd.Series) -> str:
    v = pd.to_numeric(values, errors="coerce").abs()
    v = v[np.isfinite(v) & (v > 0)]
    if v.empty:
        return "General"
    if pd.api.types.is_integer_dtype(values):
        return "0"
    if v.max() >= 1e6 or v.min() < 1e-3:
        return "0.000E+00"
    if v.max() >= 100:
        return "0.0"
    return "0.000"


def write_table(ws, df: pd.DataFrame, row: int = 1, col: int = 1, title: str | None = None,
                index: bool = False, autofilter: bool = True, freeze: bool = True) -> tuple[int, int, int, int]:
    """Escribe un DataFrame con formato. Devuelve (fila cabecera, primera fila datos, última fila, última col)."""
    if index:
        df = df.reset_index()
    df = df.copy()
    df.columns = [" ".join(str(p) for p in c if str(p)) if isinstance(c, tuple) else str(c) for c in df.columns]
    if title:
        ws.cell(row=row, column=col, value=title).font = SUB_FONT
        row += 1
    for j, name in enumerate(df.columns):
        c = ws.cell(row=row, column=col + j, value=name)
        c.fill, c.font, c.border = HEAD_FILL, HEAD_FONT, BORDER
        c.alignment = Alignment(horizontal="center", vertical="center", wrap_text=True)
    fmts = [_num_format(df[c]) if pd.api.types.is_numeric_dtype(df[c]) else None for c in df.columns]
    for i, rec in enumerate(df.itertuples(index=False), start=1):
        for j, v in enumerate(rec):
            if isinstance(v, (np.floating, float)) and not np.isfinite(v):
                v = None
            elif isinstance(v, np.generic):
                v = v.item()
            elif not isinstance(v, (int, float, str, type(None))):
                v = str(v)
            c = ws.cell(row=row + i, column=col + j, value=v)
            c.border = BORDER
            if fmts[j]:
                c.number_format = fmts[j]
            if i % 2 == 0:
                c.fill = PatternFill("solid", fgColor=GREY)
    last_row, last_col = row + len(df), col + len(df.columns) - 1
    for j, name in enumerate(df.columns):
        letter = get_column_letter(col + j)
        width = max([len(str(name))] + [len(f"{v:.4g}" if isinstance(v, float) else str(v))
                                        for v in df.iloc[:200, j].tolist()])
        ws.column_dimensions[letter].width = max(ws.column_dimensions[letter].width or 0, min(max(width + 2, 9), 48))
    if autofilter and len(df):
        ws.auto_filter.ref = f"{get_column_letter(col)}{row}:{get_column_letter(last_col)}{last_row}"
    if freeze and row < 20:
        ws.freeze_panes = ws.cell(row=row + 1, column=col)
    return row, row + 1, last_row, last_col


def _fig_png(fig, dpi: int = 110) -> io.BytesIO:
    import matplotlib.pyplot as plt

    buf = io.BytesIO()
    fig.savefig(buf, format="png", dpi=dpi)
    plt.close(fig)
    buf.seek(0)
    return buf


def _summary_sheet(wb, rep, project: str = "", author: str = "") -> None:
    ws = wb.active
    ws.title = "Resumen"
    ws.sheet_view.showGridLines = False
    ws.column_dimensions["A"].width = 26
    ws.column_dimensions["B"].width = 60
    ws["A1"] = "Informe de resultados MEF"
    ws["A1"].font = Font(bold=True, size=18, color=NAVY)
    status = rep.overall_status
    ws["A3"], ws["B3"] = "Veredicto", STATUS_TEXT[status]
    ws["B3"].font = Font(bold=True, size=13, color=SEV_FONT[status])
    ws["B3"].fill = PatternFill("solid", fgColor=SEV_FILL[status])
    ws["A4"], ws["B4"] = "Resumen", executive_summary(rep)
    ws["B4"].alignment = Alignment(wrap_text=True, vertical="top")
    info = [("Proyecto", project), ("Autor", author), ("Fichero", rep.rs.source),
            ("Entidades", f"{len(rep.governing)} {rep.rs.entity}s"),
            ("Campo evaluado", field_label(rep.config.field)),
            ("Material", rep.material.name if rep.material else "—"),
            ("CS requerido", rep.config.required_sf)]
    r = 5
    for k, v in info:
        if v in ("", None):
            continue
        ws.cell(row=r, column=1, value=k).font = Font(bold=True, color="52514E")
        ws.cell(row=r, column=2, value=v)
        r += 1

    # Indicadores clave
    r += 1
    ws.cell(row=r, column=1, value="Indicadores clave").font = SUB_FONT
    r += 1
    kpis = []
    s = rep.safety
    if s is not None:
        n = s.min_sf_yield if s.min_sf_yield is not None else s.min_sf_ultimate
        kpis += [("CS mínimo", n, "0.00"), ("Margen de seguridad", s.margin, "0.0%")]
        if s.max_equivalent is not None:
            kpis.append(("σ equivalente máx. [MPa]", s.max_equivalent, "0.0"))
        if s.pct_yielded is not None:
            kpis.append(("Puntos por encima de Sy [%]", s.pct_yielded, "0.00"))
    if "u" in rep.governing.data:
        kpis.append(("Desplazamiento máx. [mm]", float(rep.governing.data["u"].max()), "0.000"))
    for k, v, fmt in kpis:
        ws.cell(row=r, column=1, value=k).font = Font(bold=True, color="52514E")
        c = ws.cell(row=r, column=2, value=float(v))
        c.number_format, c.font = fmt, Font(bold=True, size=12)
        c.alignment = Alignment(horizontal="left")
        r += 1

    # Conclusiones
    r += 1
    ws.cell(row=r, column=1, value="Conclusiones y recomendaciones").font = SUB_FONT
    r += 1
    heads = ["Severidad", "Conclusión", "Categoría", "Detalle", "Recomendación"]
    for j, h in enumerate(heads, start=1):
        c = ws.cell(row=r, column=j, value=h)
        c.fill, c.font, c.border = HEAD_FILL, HEAD_FONT, BORDER
    for col, w in zip("CDE", (18, 70, 60)):
        ws.column_dimensions[col].width = w
    for f in rep.findings:
        r += 1
        vals = [SEVERITY_LABEL[f.severity], f.title, f.category, f.detail, f.recommendation]
        for j, v in enumerate(vals, start=1):
            c = ws.cell(row=r, column=j, value=v)
            c.border = BORDER
            c.alignment = Alignment(wrap_text=True, vertical="top")
        sev = ws.cell(row=r, column=1)
        sev.fill = PatternFill("solid", fgColor=SEV_FILL[f.severity])
        sev.font = Font(bold=True, color=SEV_FONT[f.severity])


def _chart_style(ch, title: str, x_title: str, y_title: str) -> None:
    ch.title = title
    ch.x_axis.title = x_title
    ch.y_axis.title = y_title
    ch.height, ch.width = 9, 17
    ch.legend = None
    # openpyxl ≥ 3.1 oculta los ejes por defecto: se muestran explícitamente
    ch.x_axis.delete = False
    ch.y_axis.delete = False


def _exceedance_sheet(wb, rep) -> None:
    g, f = rep.governing, rep.config.field
    w = g.data["volume"].to_numpy(float) if "volume" in g.data else None
    lv, pct = exceedance(g.data[f].to_numpy(float), w)
    if lv.size == 0:
        return
    idx = np.unique(np.linspace(0, lv.size - 1, min(250, lv.size)).astype(int))
    df = pd.DataFrame({field_label(f): lv[idx], "% por encima": pct[idx]})
    ws = wb.create_sheet("Excedencia")
    h, first, last, _ = write_table(ws, df, title=f"Curva de excedencia de {f}")
    ch = ScatterChart()
    _chart_style(ch, f"Curva de excedencia de {f}", field_label(f), "% de puntos por encima")
    ch.y_axis.scaling.logBase = 10
    ch.style = 13
    s = Series(Reference(ws, min_col=2, min_row=first, max_row=last), Reference(ws, min_col=1, min_row=first, max_row=last))
    s.marker.symbol = "none"
    s.graphicalProperties.line.solidFill = BLUE
    s.graphicalProperties.line.width = 22000
    ch.series.append(s)
    ws.add_chart(ch, "D3")


def _top_sheet(wb, rep) -> None:
    ws = wb.create_sheet("Valores máximos")
    f = rep.config.field
    top = rep.top.copy()
    h, first, last, lc = write_table(ws, top, title=f"Los {len(top)} valores más altos de {f}")
    ch = BarChart()
    ch.type = "bar"
    _chart_style(ch, f"Valores máximos de {f}", "id", field_label(f))
    col_val = list(top.columns).index(f) + 1
    col_id = list(top.columns).index("id") + 1 if "id" in top else 1
    ch.add_data(Reference(ws, min_col=col_val, min_row=h, max_row=last), titles_from_data=True)
    ch.set_categories(Reference(ws, min_col=col_id, min_row=first, max_row=last))
    ch.series[0].graphicalProperties.solidFill = BLUE
    ch.y_axis.scaling.min = 0  # barras desde cero: no exagerar diferencias
    ch.x_axis.scaling.orientation = "maxMin"
    ws.add_chart(ch, f"{get_column_letter(lc + 2)}3")


def _steps_sheet(wb, rep) -> None:
    st = rep.steps_table.copy()
    ws = wb.create_sheet("Pasos")
    st.columns = [" ".join(str(p) for p in c if str(p)) if isinstance(c, tuple) else c for c in st.columns]
    st = st.reset_index()
    h, first, last, lc = write_table(ws, st, title="Resumen por paso (máx., mín., media)")
    f = rep.config.field
    col = f"{f} max"
    if col in st.columns:
        ch = LineChart()
        _chart_style(ch, f"Máximo de {f} por paso", "Paso", field_label(f))
        j = list(st.columns).index(col) + 1
        ch.add_data(Reference(ws, min_col=j, min_row=h, max_row=last), titles_from_data=True)
        ch.set_categories(Reference(ws, min_col=1, min_row=first, max_row=last))
        ch.series[0].graphicalProperties.line.solidFill = BLUE
        ws.add_chart(ch, f"B{last + 3}")


def _load_disp_sheet(wb, rep) -> None:
    ld = rep.load_disp
    ws = wb.create_sheet("Carga-desplazamiento")
    h, first, last, _ = write_table(ws, ld.curve, title=ld.message)
    ch = ScatterChart()
    _chart_style(ch, "Curva carga-desplazamiento", ld.curve.columns[0], ld.curve.columns[1])
    s = Series(Reference(ws, min_col=2, min_row=first, max_row=last), Reference(ws, min_col=1, min_row=first, max_row=last))
    s.marker.symbol = "circle"
    s.graphicalProperties.line.solidFill = BLUE
    ch.series.append(s)
    ws.add_chart(ch, "D3")


def _images_sheet(wb, rep) -> None:
    from fea_results.report.html import figure_specs

    ws = wb.create_sheet("Gráficas")
    ws.sheet_view.showGridLines = False
    ws["A1"] = "Gráficas del análisis"
    ws["A1"].font = TITLE_FONT
    row = 3
    for k, (title, desc, fig) in enumerate(figure_specs(rep)):
        col = "A" if k % 2 == 0 else "L"
        ws[f"{col}{row}"] = title
        ws[f"{col}{row}"].font = SUB_FONT
        ws[f"{col}{row + 1}"] = desc
        ws[f"{col}{row + 1}"].font = Font(italic=True, color="52514E", size=9)
        img = XLImage(_fig_png(fig))
        scale = 620 / img.width
        img.width, img.height = int(img.width * scale), int(img.height * scale)
        ws.add_image(img, f"{col}{row + 2}")
        if k % 2 == 1:
            row += 24


def write_excel(rep, path: str | Path, project: str = "", author: str = "") -> Path:
    """Escribe el libro Excel completo del análisis."""
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    wb = Workbook()
    _summary_sheet(wb, rep, project, author)

    ws = wb.create_sheet("Estadística")
    write_table(ws, rep.stats, index=True, title="Estadística descriptiva por campo (paso determinante)")
    _top_sheet(wb, rep)
    _exceedance_sheet(wb, rep)

    if rep.safety is not None:
        ws = wb.create_sheet("Seguridad")
        d = {k: (", ".join(f"{x:.4g}" for x in v) if isinstance(v, tuple) else v)
             for k, v in rep.safety.as_dict().items()}
        write_table(ws, pd.DataFrame(list(d.items()), columns=["parámetro", "valor"]).astype({"valor": str}),
                    title="Coeficientes de seguridad", autofilter=False)
        tab = rep.safety.table.sort_values(rep.safety.table.columns[1]).head(1000).reset_index(drop=True)
        h, first, last, lc = write_table(ws, tab, col=4, title="1000 puntos con menor CS")
        for j, c in enumerate(tab.columns):
            if c.startswith("sf_"):
                letter = get_column_letter(4 + j)
                ws.conditional_formatting.add(
                    f"{letter}{first}:{letter}{last}",
                    CellIsRule(operator="lessThan", formula=[str(rep.safety.required)],
                               fill=PatternFill("solid", fgColor=SEV_FILL["critical"]),
                               font=Font(color=SEV_FONT["critical"], bold=True)))

    if rep.hotspot_table is not None and len(rep.hotspot_table):
        write_table(wb.create_sheet("Zonas críticas"), rep.hotspot_table, title="Zonas críticas")
    if rep.steps_table is not None:
        _steps_sheet(wb, rep)
    if rep.load_disp is not None:
        _load_disp_sheet(wb, rep)
    if rep.reactions is not None:
        ws = wb.create_sheet("Reacciones")
        h, first, last, lc = write_table(ws, rep.reactions, index=True, title="Suma de reacciones")
        if rep.equilibrium is not None:
            write_table(ws, rep.equilibrium, row=last + 3, title="Comprobación de equilibrio", autofilter=False,
                        freeze=False)
    model = rep.rs.metadata.get("model")
    if model is not None:
        ws = wb.create_sheet("Modelo")
        h, f1, last, _ = write_table(ws, model.summary_table(), title="Modelo (.fem)", autofilter=False)
        h, f1, last, _ = write_table(ws, model.element_summary(), row=last + 3, title="Elementos", autofilter=False,
                                     freeze=False)
        if not model.materials.empty:
            write_table(ws, model.materials, row=last + 3, title="Materiales (MAT1)", autofilter=False, freeze=False)
    for t, df in rep.extra.get("tables", {}).items():
        write_table(wb.create_sheet(t[:31]), df, title=t)
    _images_sheet(wb, rep)
    wb.save(path)
    return path
