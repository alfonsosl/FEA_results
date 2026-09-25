"""Estilo visual de la aplicación: escritorio con ventanas.

La interfaz imita un entorno de ventanas de escritorio:

* **Barra de aplicación** superior con el proyecto activo y las acciones
  principales (abrir, configurar, exportar), que abren ventanas modales.
* **Panel de navegación** lateral con los módulos agrupados.
* **Ventanas**: cada bloque de contenido es un panel con barra de título.
* **Barra de estado** inferior con fichero, entidades, unidades, material y
  veredicto.

Los colores de estado siempre van acompañados de icono y texto (nunca solo
color), para que sean legibles con daltonismo y en impresión.
"""

from __future__ import annotations

import html

import streamlit as st

NAVY = "#1f3a5f"
BLUE = "#2a78d6"
DESK = "#eef2f7"
INK = "#0b0b0b"
INK2 = "#52514e"
MUTED = "#898781"
LINE = "#d0d5dd"
STATUS = {
    "ok": ("#0b6b0b", "#d9f2d9", "✔", "CUMPLE"),
    "warning": ("#8a5a00", "#fdebc8", "▲", "REVISAR"),
    "critical": ("#a12626", "#f8d7d7", "✖", "NO CUMPLE"),
    "info": ("#1c5cab", "#dcebfb", "ℹ", "INFO"),
}
SEVERITY_ICON = {"critical": "✖", "warning": "▲", "info": "ℹ", "ok": "✔"}

CSS = f"""
<style>
/* ---------- Escritorio ---------- */
.stApp {{ background: {DESK}; }}
.block-container {{ padding-top: 3.4rem; padding-bottom: 4.5rem; max-width: 1500px; }}
[data-testid="stHeader"] {{ background: transparent; }}
[data-testid="stSidebar"] {{ background: #f7f9fc; border-right: 1px solid {LINE}; }}
[data-testid="stSidebarNav"] a span {{ font-size: 0.92rem; }}

/* ---------- Ventanas (contenedores con borde) ---------- */
[data-testid="stVerticalBlockBorderWrapper"]:has(.win-title) {{
  background: #ffffff; border: 1px solid {LINE} !important; border-radius: 12px !important;
  box-shadow: 0 1px 2px rgba(16,24,40,.06), 0 4px 14px rgba(16,24,40,.06);
  overflow: hidden;
}}
.win-title {{
  margin: -1rem -1rem 0.9rem -1rem; padding: 0.55rem 1rem;
  background: linear-gradient(90deg, {NAVY} 0%, {BLUE} 100%); color: #fff;
  display: flex; align-items: center; gap: 0.6rem; font-weight: 600; font-size: 0.98rem;
  letter-spacing: 0.01em;
}}
.win-title .win-icon {{ font-size: 1.05rem; opacity: .95; }}
.win-title .win-sub {{ font-weight: 400; opacity: .85; font-size: 0.82rem; }}
.win-title .win-badge {{
  margin-left: auto; background: rgba(255,255,255,.18); border: 1px solid rgba(255,255,255,.35);
  padding: 1px 10px; border-radius: 999px; font-size: 0.78rem; font-weight: 500;
}}

/* ---------- Barra de aplicación ---------- */
.app-bar {{
  display: flex; align-items: center; gap: 14px; flex-wrap: wrap;
  background: #ffffff; border: 1px solid {LINE}; border-radius: 12px; padding: 10px 16px;
  box-shadow: 0 1px 2px rgba(16,24,40,.05); margin-bottom: 0.6rem;
}}
.app-brand {{ font-weight: 800; color: {NAVY}; font-size: 1.15rem; display:flex; align-items:center; gap:8px; }}
.app-brand .logo {{ background: linear-gradient(135deg,{NAVY},{BLUE}); color:#fff; border-radius: 8px;
  width: 30px; height: 30px; display:inline-flex; align-items:center; justify-content:center; font-size: 0.95rem; }}
.app-file {{ color: {INK2}; font-size: 0.9rem; overflow: hidden; text-overflow: ellipsis; white-space: nowrap;
  max-width: 55vw; }}
.chip {{ display:inline-flex; align-items:center; gap:6px; font-weight:700; font-size:0.8rem; padding:3px 12px;
  border-radius:999px; border:1.5px solid currentColor; white-space: nowrap; }}

/* ---------- Tarjetas de indicadores ---------- */
.kpi-row {{ display:grid; grid-template-columns: repeat(auto-fit, minmax(170px, 1fr)); gap: 12px; margin: 2px 0 6px; }}
.kpi {{ background:#fff; border:1px solid {LINE}; border-radius:10px; padding:10px 14px; border-top:4px solid {BLUE}; }}
.kpi .l {{ color:{INK2}; font-size:0.82rem; font-weight:600; }}
.kpi .v {{ font-size:1.55rem; font-weight:750; color:{INK}; line-height:1.25; }}
.kpi .s {{ color:{MUTED}; font-size:0.8rem; }}

/* ---------- Hallazgos ---------- */
.finding {{ border:1px solid {LINE}; border-left:5px solid; border-radius:8px; padding:9px 12px; margin:8px 0;
  background:#fff; }}
.finding .h {{ display:flex; gap:8px; align-items:center; flex-wrap: wrap; }}
.finding .t {{ font-weight:700; color:{INK}; }}
.finding .c {{ color:{MUTED}; font-size:0.8rem; }}
.finding .d {{ color:{INK}; font-size:0.9rem; margin-top:4px; }}
.finding .r {{ color:{INK2}; font-size:0.86rem; margin-top:4px; }}
.sev-count {{ display:flex; gap:8px; flex-wrap:wrap; margin-bottom:6px; }}

/* ---------- Pasos de bienvenida ---------- */
.step {{ background:#fff; border:1px solid {LINE}; border-radius:12px; padding:14px 16px; height:100%; }}
.step .n {{ background:{BLUE}; color:#fff; border-radius:50%; width:26px; height:26px; display:inline-flex;
  align-items:center; justify-content:center; font-weight:700; margin-right:8px; }}
.step .t {{ font-weight:700; color:{NAVY}; }}
.step p {{ color:{INK2}; font-size:0.88rem; margin:.5rem 0 0; }}

/* ---------- Barra de estado ---------- */
.status-bar {{
  position: fixed; left: 0; right: 0; bottom: 0; z-index: 1000100;
  background: {NAVY}; color: #e8eef7; font-size: 0.8rem; padding: 5px 18px;
  display: flex; gap: 22px; flex-wrap: wrap; align-items: center; border-top: 1px solid #16304f;
}}
.status-bar b {{ color:#fff; font-weight:600; }}
.status-bar .sep {{ opacity:.35; }}

/* Tablas y pestañas más compactas */
[data-testid="stDataFrame"] {{ border-radius: 8px; }}
button[data-baseweb="tab"] p {{ font-size: 0.9rem; }}
</style>
"""


def inject_css() -> None:
    st.markdown(CSS, unsafe_allow_html=True)


def esc(text) -> str:
    return html.escape(str(text))


def chip(status: str, text: str | None = None) -> str:
    fg, bg, icon, label = STATUS[status]
    return (f'<span class="chip" style="color:{fg};background:{bg}">{icon} {esc(text or label)}</span>')


def window_title(title: str, icon: str = "▣", subtitle: str | None = None, badge: str | None = None) -> str:
    sub = f'<span class="win-sub">· {esc(subtitle)}</span>' if subtitle else ""
    b = f'<span class="win-badge">{esc(badge)}</span>' if badge else ""
    return f'<div class="win-title"><span class="win-icon">{icon}</span><span>{esc(title)}</span>{sub}{b}</div>'


def kpi_cards(items: list[tuple[str, str, str | None, str | None]]) -> str:
    """items: (etiqueta, valor, subtítulo, estado para el color del borde)."""
    cards = []
    for label, value, sub, status in items:
        color = STATUS[status][0] if status in STATUS else BLUE
        s = f'<div class="s">{esc(sub)}</div>' if sub else ""
        cards.append(f'<div class="kpi" style="border-top-color:{color}"><div class="l">{esc(label)}</div>'
                     f'<div class="v">{esc(value)}</div>{s}</div>')
    return '<div class="kpi-row">' + "".join(cards) + "</div>"


def finding_card(f) -> str:
    fg, bg, icon, _ = STATUS[f.severity]
    rec = f'<div class="r">→ {esc(f.recommendation)}</div>' if f.recommendation else ""
    return (f'<div class="finding" style="border-left-color:{fg}"><div class="h">'
            f'<span class="chip" style="color:{fg};background:{bg}">{icon} {esc(f.label)}</span>'
            f'<span class="t">{esc(f.title)}</span><span class="c">· {esc(f.category)}</span></div>'
            f'<div class="d">{esc(f.detail)}</div>{rec}</div>')


def status_bar(parts: list[tuple[str, str]]) -> None:
    body = '<span class="sep">|</span>'.join(f"<span>{esc(k)}: <b>{esc(v)}</b></span>" for k, v in parts)
    st.markdown(f'<div class="status-bar">{body}</div>', unsafe_allow_html=True)
