"""Gráficas de post-proceso (matplotlib).

Todas las funciones devuelven una ``matplotlib.figure.Figure`` sin mostrarla,
de modo que sirven igual para la app (``st.pyplot``), el informe HTML
(:func:`fig_to_base64`) o un script (``fig.savefig``).

Estilo: marcas finas, rejilla tenue, una sola escala por gráfica, colores con
significado fijo (serie principal azul, referencia de material en rojo
"crítico", referencia de requisito en ámbar) y etiquetas directas en las
líneas de referencia para no depender solo del color.
"""

from __future__ import annotations

import base64
import io

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

from fea_results.analysis.statistics import exceedance  # noqa: E402
from fea_results.model import ResultSet, field_label  # noqa: E402

# Paleta (validada para daltonismo en su orden) y tinta.
C_SERIES = ["#2a78d6", "#eb6834", "#1baf7a", "#eda100"]
C_CRITICAL = "#d03b3b"
C_WARNING = "#c98500"
C_GOOD = "#0ca30c"
INK = "#0b0b0b"
INK_2 = "#52514e"
MUTED = "#898781"
GRID = "#e1e0d9"
AXIS = "#c3c2b7"
SURFACE = "#fcfcfb"

REF_COLORS = [C_CRITICAL, C_WARNING, MUTED, INK_2]

plt.rcParams.update({
    "figure.facecolor": SURFACE,
    "axes.facecolor": SURFACE,
    "axes.edgecolor": AXIS,
    "axes.labelcolor": INK_2,
    "axes.titlecolor": INK,
    "axes.titlesize": 11,
    "axes.titleweight": "bold",
    "axes.titlelocation": "left",
    "axes.labelsize": 9,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "axes.grid": True,
    "grid.color": GRID,
    "grid.linewidth": 0.6,
    "xtick.color": MUTED,
    "ytick.color": MUTED,
    "xtick.labelsize": 8,
    "ytick.labelsize": 8,
    "legend.frameon": False,
    "legend.fontsize": 8,
    "lines.linewidth": 1.6,
    "font.family": "sans-serif",
    "figure.dpi": 110,
    "savefig.bbox": "tight",
})


def _fig(w: float = 6.4, h: float = 3.6):
    fig, ax = plt.subplots(figsize=(w, h))
    return fig, ax


def _vref(ax, refs: dict[str, float] | None, orientation: str = "v") -> None:
    """Líneas de referencia con etiqueta directa."""
    for k, (label, val) in enumerate((refs or {}).items()):
        if val is None or not np.isfinite(val):
            continue
        c = REF_COLORS[k % len(REF_COLORS)]
        if orientation == "v":
            ax.axvline(val, color=c, lw=1.2, ls="--")
            ax.annotate(f"{label} = {val:.4g}", xy=(val, 1), xycoords=("data", "axes fraction"),
                        xytext=(3, -3 - 11 * k), textcoords="offset points", va="top", ha="left", fontsize=8,
                        color=INK_2)  # desplazamiento vertical por línea: las etiquetas no se solapan
        else:
            ax.axhline(val, color=c, lw=1.2, ls="--")
            ax.annotate(f"{label} = {val:.4g}", xy=(1, val), xycoords=("axes fraction", "data"),
                        xytext=(-3, 3), textcoords="offset points", va="bottom", ha="right", fontsize=8, color=INK_2)


def fig_to_base64(fig, fmt: str = "png") -> str:
    buf = io.BytesIO()
    fig.savefig(buf, format=fmt, dpi=130)
    plt.close(fig)
    return base64.b64encode(buf.getvalue()).decode("ascii")


# --------------------------------------------------------------------------
def histogram(rs: ResultSet, field: str, refs: dict[str, float] | None = None, bins: int = 50):
    """Distribución de ``field`` (escala log en Y para que se vean las colas)."""
    v = rs.data[field].dropna().to_numpy(float)
    fig, ax = _fig()
    ax.hist(v, bins=bins, color=C_SERIES[0], edgecolor=SURFACE, linewidth=0.6)
    ax.set_yscale("log")
    ax.set_xlabel(field_label(field))
    ax.set_ylabel("Nº de nodos / elementos (log)")
    ax.set_title(f"Distribución de {field}")
    _vref(ax, refs)
    return fig


def exceedance_plot(rs: ResultSet, field: str, refs: dict[str, float] | None = None):
    """% de nodos (o volumen) que supera cada nivel. Lectura directa: ¿cuánto material pasa de Sy?"""
    w = rs.data["volume"].to_numpy(float) if "volume" in rs.data else None
    lv, pct = exceedance(rs.data[field].to_numpy(float), w)
    fig, ax = _fig()
    ax.plot(lv, pct, color=C_SERIES[0])
    ax.set_yscale("log")
    ax.set_ylim(max(pct.min(), 1e-3), 100)
    ax.set_xlabel(field_label(field))
    ax.set_ylabel("% " + ("del volumen" if w is not None else "de nodos") + " por encima (log)")
    ax.set_title(f"Curva de excedencia de {field}")
    _vref(ax, refs)
    return fig


def top_n_bar(top: pd.DataFrame, field: str, refs: dict[str, float] | None = None):
    fig, ax = _fig(6.4, 0.35 * len(top) + 1.2)
    labels = [str(i) for i in top["id"]] if "id" in top else [str(i) for i in top.index]
    y = np.arange(len(top))[::-1]
    ax.barh(y, top[field], color=C_SERIES[0], height=0.6)
    ax.set_yticks(y, labels)
    ax.set_ylabel("id")
    ax.set_xlabel(field_label(field))
    ax.set_title(f"Top {len(top)}: valores máximos de {field}")
    ax.grid(axis="y", visible=False)
    for yi, v in zip(y, top[field]):
        ax.annotate(f"{v:.4g}", (v, yi), xytext=(3, 0), textcoords="offset points", va="center",
                    fontsize=7, color=INK_2)
    _vref(ax, refs)
    return fig


def safety_factor_curve(sf: np.ndarray, required: float, label: str = "CS"):
    """% de puntos con CS menor que x (curva acumulada, eje X log)."""
    v = np.asarray(sf, float)
    v = np.sort(v[np.isfinite(v) & (v > 0)])
    pct = 100.0 * np.arange(1, v.size + 1) / v.size
    fig, ax = _fig()
    ax.plot(v, pct, color=C_SERIES[0])
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlabel(f"Coeficiente de seguridad ({label})")
    ax.set_ylabel("% de puntos con CS menor (log)")
    ax.set_title("Distribución acumulada del coeficiente de seguridad")
    _vref(ax, {"CS requerido": required, "CS = 1": 1.0})
    return fig


def principal_scatter(rs: ResultSet, material=None):
    """σ1 frente a σ3 por nodo, con la envolvente de Tresca (σ2 ignorada)."""
    d = rs.data
    fig, ax = _fig(5.0, 4.6)
    ax.scatter(d["s3"], d["s1"], s=6, color=C_SERIES[0], alpha=0.35, linewidths=0)
    ax.set_xlabel("σ3 [MPa]")
    ax.set_ylabel("σ1 [MPa]")
    ax.set_title("Estado tensional: σ1 frente a σ3")
    if material is not None and material.yield_strength:
        sy = material.yield_strength
        lo = min(float(d["s3"].min()), -sy)
        xs = np.array([lo, max(float(d["s1"].max()) - sy, 0.0)])
        ax.plot(xs, xs + sy, color=C_CRITICAL, lw=1.2, ls="--")
        ax.annotate("σ1 − σ3 = Sy (Tresca)", (xs[0], xs[0] + sy), xytext=(4, 4), textcoords="offset points",
                    fontsize=8, color=INK_2)
    ax.axhline(0, color=AXIS, lw=0.8)
    ax.axvline(0, color=AXIS, lw=0.8)
    return fig


def convergence_plot(res):
    """Valor frente a tamaño de malla con el extrapolado de Richardson y banda GCI."""
    fig, ax = _fig()
    ax.plot(res.h, res.values, "o-", color=C_SERIES[0], ms=6, label="Resultado MEF")
    if res.extrapolated is not None:
        ax.axhline(res.extrapolated, color=C_GOOD, ls="--", lw=1.2)
        ax.annotate(f"Extrapolado (Richardson) = {res.extrapolated:.4g}", xy=(1, res.extrapolated),
                    xycoords=("axes fraction", "data"), xytext=(-3, 3), textcoords="offset points",
                    ha="right", va="bottom", fontsize=8, color=INK_2)
        if res.gci_fine is not None:
            f1 = res.values[0]
            band = abs(f1) * res.gci_fine
            ax.errorbar([res.h[0]], [f1], yerr=[[band], [band]], color=C_SERIES[0], capsize=4, lw=1)
    ax.set_xlim(left=0)
    ax.set_xlabel("Tamaño característico de elemento h")
    ax.set_ylabel("Magnitud evaluada")
    ax.set_title("Convergencia de malla")
    return fig


def step_plot(df: pd.DataFrame, x: str, y: str, ylabel: str | None = None, title: str = "Evolución por paso"):
    fig, ax = _fig()
    ax.plot(df[x], df[y], "o-", color=C_SERIES[0], ms=4)
    ax.set_xlabel(x)
    ax.set_ylabel(ylabel or field_label(y))
    ax.set_title(title)
    return fig


def load_displacement_plot(ld):
    c = ld.curve
    fig, ax = _fig()
    d, F = c.iloc[:, 0].to_numpy(), c.iloc[:, 1].to_numpy()
    ax.plot(d, F, "o-", color=C_SERIES[0], ms=4)
    if np.isfinite(ld.initial_stiffness):
        ax.plot([0, d.max()], [0, ld.initial_stiffness * d.max()], color=MUTED, ls="--", lw=1)
        ax.annotate("Rigidez inicial", (d.max(), min(ld.initial_stiffness * d.max(), F.max() * 1.05)),
                    xytext=(-3, -3), textcoords="offset points", ha="right", va="top", fontsize=8, color=INK_2)
    ax.set_ylim(0, F.max() * 1.15 if F.max() > 0 else 1)
    ax.set_xlabel(c.columns[0])
    ax.set_ylabel(c.columns[1])
    ax.set_title("Curva carga-desplazamiento")
    return fig


def linearization_plot(res, allowable: float | None = None):
    p = res.profile
    fig, ax = _fig()
    ax.plot(p["s"], p["total_vm"], color=C_SERIES[0], label="Total (von Mises)")
    ax.plot(p["s"], p["memb+flex_vm"], color=C_SERIES[1], label="Membrana + flexión")
    ax.plot(p["s"], p["membrana_vm"], color=C_SERIES[2], ls="-", label="Membrana")
    ax.set_xlabel("Posición a lo largo de la SCL [mm]")
    ax.set_ylabel("Tensión equivalente [MPa]")
    ax.set_title("Linealización de tensiones")
    ax.legend(loc="best")
    if allowable:
        _vref(ax, {"S": allowable, "1,5·S": 1.5 * allowable}, orientation="h")
    return fig


def goodman_plot(fat, material, max_points: int = 4000):
    t = fat.table
    if len(t) > max_points:
        t = pd.concat([t.nsmallest(200, "sf_fatigue"), t.sample(max_points - 200, random_state=0)]).drop_duplicates()
    fig, ax = _fig(5.6, 4.2)
    ax.scatter(t["sigma_m"], t["sigma_a"], s=6, color=C_SERIES[0], alpha=0.35, linewidths=0, label="Nodos")
    sut, se = material.ultimate_strength, fat.se
    ax.plot([0, sut], [se, 0], color=C_CRITICAL, lw=1.2, ls="--", label="Goodman")
    if material.yield_strength:
        sy = material.yield_strength
        ax.plot([0, sy], [sy, 0], color=MUTED, lw=1.0, ls=":", label="Fluencia (Langer)")
    worst = t.iloc[int(np.argmin(t["sf_fatigue"].to_numpy()))]
    ax.scatter([worst["sigma_m"]], [worst["sigma_a"]], s=40, color=C_CRITICAL, edgecolor=SURFACE, lw=1.5, zorder=5)
    ax.annotate(f"CS mín = {fat.min_sf:.2f}", (worst["sigma_m"], worst["sigma_a"]), xytext=(6, 6),
                textcoords="offset points", fontsize=8, color=INK)
    ax.set_xlim(left=min(0, t["sigma_m"].min() * 1.1))
    ax.set_ylim(bottom=0)
    ax.set_xlabel("Tensión media σm [MPa]")
    ax.set_ylabel("Tensión alterna σa [MPa]")
    ax.set_title("Diagrama de Haigh (fatiga)")
    ax.legend(loc="upper right")
    return fig
