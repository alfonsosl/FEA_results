"""Componentes reutilizables de la interfaz: ventanas, tablas ordenadas y gráficas."""

from __future__ import annotations

from contextlib import contextmanager

import numpy as np
import pandas as pd
import streamlit as st

from fea_results.model import FIELD_LABELS
from fea_results.ui.theme import finding_card, window_title

#: Agrupación de campos para mostrar las tablas ordenadas por familia.
FIELD_GROUPS: dict[str, list[str]] = {
    "Tensiones [MPa]": ["von_mises", "tresca", "s1", "s2", "s3", "sxx", "syy", "szz", "sxy", "syz", "sxz", "pressure"],
    "Desplazamientos [mm]": ["u", "ux", "uy", "uz", "rx", "ry", "rz"],
    "Reacciones [N]": ["rf", "rfx", "rfy", "rfz", "rmx", "rmy", "rmz"],
    "Deformaciones y otros": ["triaxiality", "eqv_strain", "peeq", "exx", "eyy", "ezz", "exy", "eyz", "exz",
                              "temperature", "density"],
}

SHORT_NAMES = {
    "von_mises": "von Mises", "tresca": "Tresca", "s1": "σ1", "s2": "σ2", "s3": "σ3", "sxx": "σxx", "syy": "σyy",
    "szz": "σzz", "sxy": "τxy", "syz": "τyz", "sxz": "τxz", "pressure": "σ hidrostática", "u": "|u|",
    "ux": "ux", "uy": "uy", "uz": "uz", "rf": "|R|", "rfx": "Rx", "rfy": "Ry", "rfz": "Rz",
    "triaxiality": "Triaxialidad η", "eqv_strain": "ε equivalente", "peeq": "PEEQ", "temperature": "Temperatura",
    "density": "Densidad",
}


def group_of(field: str) -> str:
    for g, cols in FIELD_GROUPS.items():
        if field in cols:
            return g
    return "Deformaciones y otros"


@contextmanager
def window(title: str, icon: str = "▣", subtitle: str | None = None, badge: str | None = None):
    """Ventana: contenedor con borde y barra de título."""
    box = st.container(border=True)
    with box:
        st.markdown(window_title(title, icon, subtitle, badge), unsafe_allow_html=True)
        yield box


def show_fig(fig) -> None:
    st.pyplot(fig, clear_figure=True, use_container_width=True)


def num_config(df: pd.DataFrame, fmt: str = "%.4g") -> dict:
    return {c: st.column_config.NumberColumn(c, format=fmt) for c in df.columns
            if pd.api.types.is_float_dtype(df[c])}


def table(df: pd.DataFrame, height: int | None = None, fmt: str = "%.4g", hide_index: bool = True, **kw) -> None:
    if height is not None:
        kw["height"] = int(height)
    st.dataframe(df, hide_index=hide_index, width="stretch", column_config=num_config(df, fmt), **kw)


def grouped_stats(stats: pd.DataFrame) -> dict[str, pd.DataFrame]:
    """Divide la tabla de estadística por familias de campos, con nombres legibles."""
    cols = ["mín", "máx", "media", "P95", "P99", "id máx"]
    if "pos. máx [mm]" in stats.columns:
        cols.append("pos. máx [mm]")
    out: dict[str, pd.DataFrame] = {}
    for g in FIELD_GROUPS:
        rows = [f for f in stats.index if group_of(f) == g]
        if not rows:
            continue
        d = stats.loc[rows, [c for c in cols if c in stats.columns]].copy()
        d.insert(0, "magnitud", [SHORT_NAMES.get(f, f) for f in rows])
        out[g] = d.reset_index(drop=True)
    return out


def findings_panel(findings, max_items: int | None = None) -> None:
    counts = {s: sum(f.severity == s for f in findings) for s in ("critical", "warning", "info", "ok")}
    from fea_results.ui.theme import chip

    labels = {"critical": "críticos", "warning": "a revisar", "info": "informativos", "ok": "superados"}
    st.markdown('<div class="sev-count">' + "".join(chip(s, f"{counts[s]} {labels[s]}") for s in counts if counts[s])
                + "</div>", unsafe_allow_html=True)
    items = findings[:max_items] if max_items else findings
    st.markdown("".join(finding_card(f) for f in items), unsafe_allow_html=True)


ENTITY_ES = {"node": ("nodo", "nodos"), "element": ("elemento", "elementos"),
             "integration_point": ("punto de integración", "puntos de integración")}


def entity_plural(entity: str) -> str:
    return ENTITY_ES.get(entity, (entity, entity + "s"))[1]


def friendly_field(f: str) -> str:
    return FIELD_LABELS.get(f, f)


def fmt_num(v, nd: int = 4) -> str:
    if v is None or (isinstance(v, float) and not np.isfinite(v)):
        return "—"
    return f"{v:.{nd}g}"
