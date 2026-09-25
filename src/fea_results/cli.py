"""Interfaz de línea de comandos ``fea-results``.

Subcomandos::

    fea-results analyze      FICHERO [opciones]   → informe HTML/Excel/JSON
    fea-results convergence  F1 F2 F3 [opciones]  → estudio de convergencia (GCI)
    fea-results linearize    SCL.csv [opciones]   → linealización ASME
    fea-results fatigue      MAX.csv [MIN.csv]    → coeficiente a fatiga
    fea-results materials                         → biblioteca de materiales
    fea-results samples      CARPETA              → genera ficheros de ejemplo
    fea-results app                               → abre la aplicación gráfica

Ejecute ``fea-results <subcomando> -h`` para ver todas las opciones.
"""

from __future__ import annotations

import argparse
import subprocess
import sys
from pathlib import Path

import pandas as pd

from fea_results.materials import Material, get_material, list_materials


def _material_from_args(a) -> Material | None:
    if getattr(a, "material", None):
        m = get_material(a.material)
        if a.yield_strength or a.ultimate:
            m = Material(**{**m.to_dict(), **({"yield_strength": a.yield_strength} if a.yield_strength else {}),
                            **({"ultimate_strength": a.ultimate} if a.ultimate else {})})
        if getattr(a, "endurance", None):
            m.endurance_limit = a.endurance
        return m
    if getattr(a, "yield_strength", None) or getattr(a, "ultimate", None):
        return Material(yield_strength=a.yield_strength, ultimate_strength=a.ultimate,
                        compressive_strength=getattr(a, "compressive", None),
                        endurance_limit=getattr(a, "endurance", None),
                        ductile=not getattr(a, "brittle", False))
    return None


def _add_units(p: argparse.ArgumentParser) -> None:
    g = p.add_argument_group("unidades del fichero (si no están en las cabeceras)")
    g.add_argument("--stress-unit", help="Pa, kPa, MPa, GPa, psi, ksi")
    g.add_argument("--length-unit", help="m, cm, mm, in")
    g.add_argument("--force-unit", help="N, kN, lbf")


def _add_material(p: argparse.ArgumentParser) -> None:
    g = p.add_argument_group("material")
    g.add_argument("-m", "--material", help="clave de la biblioteca (ver 'fea-results materials')")
    g.add_argument("--yield", dest="yield_strength", type=float, help="límite elástico Sy [MPa]")
    g.add_argument("--ultimate", type=float, help="resistencia a tracción Sut [MPa]")
    g.add_argument("--compressive", type=float, help="resistencia a compresión Suc [MPa] (frágiles)")
    g.add_argument("--endurance", type=float, help="límite de fatiga corregido Se [MPa]")
    g.add_argument("--brittle", action="store_true", help="material frágil (Coulomb-Mohr)")


def _load(path, a):
    from fea_results.readers import load

    return load(path, stress_unit=a.stress_unit, length_unit=a.length_unit, force_unit=a.force_unit)


def _print_findings(rep) -> None:
    from fea_results.conclusions import executive_summary

    print(f"\n{executive_summary(rep)}\n")
    for f in rep.findings:
        print(f"[{f.label:^8}] {f.title}")
        print(f"           {f.detail}")
        if f.recommendation:
            print(f"           → {f.recommendation}")


def cmd_analyze(a) -> int:
    from fea_results.analysis.pipeline import AnalysisConfig, analyze
    from fea_results.report import to_json, write_excel, write_html_report

    rs = _load(a.file, a)
    cfg = AnalysisConfig(
        field=a.field, required_sf=a.sf, criterion=a.criterion, top_n=a.top,
        max_displacement=a.max_disp, applied_load=tuple(a.load) if a.load else None,
        analysis_type=a.analysis_type,
    )
    rep = analyze(rs, _material_from_args(a), cfg)
    print(rs.summary())
    with pd.option_context("display.width", 160, "display.max_columns", 20, "display.precision", 4):
        print("\nEstadística:\n", rep.stats[["mín", "máx", "media", "P99", "id máx"]])
        if rep.hotspot_table is not None:
            print("\nZonas críticas:\n", rep.hotspot_table)
    _print_findings(rep)
    out = Path(a.out)
    html = write_html_report(rep, out.with_suffix(".html"), title=a.title, project=a.project, author=a.author)
    print(f"\nInforme HTML: {html}")
    if a.excel:
        print(f"Excel:        {write_excel(rep, out.with_suffix('.xlsx'))}")
    if a.json:
        out.with_suffix(".json").write_text(to_json(rep), encoding="utf-8")
        print(f"JSON:         {out.with_suffix('.json')}")
    return 2 if rep.overall_status == "critical" and a.strict else 0


def cmd_convergence(a) -> int:
    from fea_results.analysis.convergence import convergence_from_results, mesh_convergence

    if a.values:
        if not a.sizes or len(a.sizes) != len(a.values):
            print("Con --values indique también --sizes con el mismo nº de elementos.", file=sys.stderr)
            return 1
        res = mesh_convergence(a.sizes, a.values, a.tol)
    else:
        rss = [_load(f, a) for f in a.files]
        res = convergence_from_results(rss, a.field, tuple(a.point) if a.point else None, a.dim, a.tol, a.sizes)
    print(res.table.to_string(index=False))
    if res.order is not None:
        print(f"\nOrden observado p = {res.order:.3f}")
    if res.extrapolated is not None:
        print(f"Valor extrapolado (Richardson) = {res.extrapolated:.5g}")
    if res.gci_fine is not None:
        print(f"GCI malla fina = {100 * res.gci_fine:.2f} %")
    print(f"\n[{res.status}] {res.message}")
    if a.plot:
        from fea_results.plots import convergence_plot

        convergence_plot(res).savefig(a.plot)
        print(f"Gráfica: {a.plot}")
    return 0


def cmd_linearize(a) -> int:
    from fea_results.analysis.linearization import linearize

    from fea_results.readers.tabular import canonicalize, read_table

    df, _, _ = canonicalize(read_table(a.file))
    if a.distance not in df:
        df = df.rename(columns={df.columns[0]: a.distance})
    res = linearize(df, a.distance, tuple(a.no_bending or ()), a.allowable)
    print(f"Espesor SCL t = {res.thickness:.4g} mm")
    print(f"Pm (membrana)            = {res.pm:.4g} MPa")
    print(f"Pm+Pb inicio / fin       = {res.pm_pb_start:.4g} / {res.pm_pb_end:.4g} MPa")
    print(f"Total inicio / fin       = {res.total_start:.4g} / {res.total_end:.4g} MPa")
    print(f"Pico máximo              = {res.peak_max:.4g} MPa")
    if res.checks is not None:
        print("\n" + res.checks.to_string(index=False))
    if a.plot:
        from fea_results.plots import linearization_plot

        linearization_plot(res, a.allowable).savefig(a.plot)
        print(f"Gráfica: {a.plot}")
    return 0


def cmd_fatigue(a) -> int:
    from fea_results.analysis.fatigue import evaluate_fatigue

    m = _material_from_args(a)
    if m is None:
        print("Indique el material (--material o --ultimate).", file=sys.stderr)
        return 1
    rmax = _load(a.max, a)
    rmin = _load(a.min, a) if a.min else None
    res = evaluate_fatigue(rmax, rmin, m, a.criterion, a.ratio)
    print(f"Criterio: {res.criterion} · Se = {res.se:.4g} MPa{' (estimado)' if res.se_estimated else ''}")
    print(f"CS mínimo a fatiga = {res.min_sf:.3f} en id {res.id_min} (σa = {res.sa_at_min:.4g}, σm = {res.sm_at_min:.4g} MPa)")
    for w in res.warnings:
        print(f"AVISO: {w}")
    if a.plot:
        from fea_results.plots import goodman_plot

        goodman_plot(res, m).savefig(a.plot)
        print(f"Gráfica: {a.plot}")
    return 0


def cmd_materials(a) -> int:
    for k, name in list_materials().items():
        m = get_material(k)
        print(f"{k:<12} {name:<40} Sy={m.yield_strength or '—':>6}  Sut={m.ultimate_strength:>6}  [{m.basis}]")
    print("\nValores orientativos: verifique norma, espesor y certificado del material.")
    return 0


def cmd_samples(a) -> int:
    from fea_results.samples import write_all

    for k, p in write_all(a.folder).items():
        print(f"{k:<14} {p}")
    return 0


def cmd_app(a) -> int:
    app = Path(__file__).with_name("app.py")
    return subprocess.call([sys.executable, "-m", "streamlit", "run", str(app), *a.extra])


def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(prog="fea-results", description=__doc__.split("\n\n")[0],
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = p.add_subparsers(dest="cmd", required=True)

    s = sub.add_parser("analyze", help="análisis completo e informe")
    s.add_argument("file")
    s.add_argument("-o", "--out", default="informe_fea.html", help="ruta base del informe")
    s.add_argument("-f", "--field", default="von_mises", help="campo a evaluar (por defecto von_mises)")
    s.add_argument("--sf", type=float, default=1.5, help="coeficiente de seguridad requerido")
    s.add_argument("--criterion", choices=["von_mises", "tresca", "rankine", "coulomb_mohr"])
    s.add_argument("--top", type=int, default=10)
    s.add_argument("--max-disp", type=float, help="desplazamiento admisible [mm]")
    s.add_argument("--load", type=float, nargs=3, metavar=("FX", "FY", "FZ"), help="resultante de cargas aplicadas [N]")
    s.add_argument("--analysis-type", choices=["linear", "nonlinear"], default="linear")
    s.add_argument("--excel", action="store_true", help="exportar también a Excel")
    s.add_argument("--json", action="store_true", help="exportar también un resumen JSON")
    s.add_argument("--title", default="Informe de resultados MEF")
    s.add_argument("--project", default="")
    s.add_argument("--author", default="")
    s.add_argument("--strict", action="store_true", help="código de salida 2 si hay hallazgos críticos (CI)")
    _add_material(s)
    _add_units(s)
    s.set_defaults(func=cmd_analyze)

    s = sub.add_parser("convergence", help="estudio de convergencia de malla (Richardson/GCI)")
    s.add_argument("files", nargs="*", help="ficheros de resultados de cada malla")
    s.add_argument("-f", "--field", default="von_mises")
    s.add_argument("--point", type=float, nargs=3, metavar=("X", "Y", "Z"), help="evaluar en el nodo más cercano")
    s.add_argument("--sizes", type=float, nargs="+", help="tamaño de elemento de cada malla")
    s.add_argument("--values", type=float, nargs="+", help="valores directos (sin ficheros)")
    s.add_argument("--dim", type=int, default=3, help="dimensión para h = N^(-1/d)")
    s.add_argument("--tol", type=float, default=0.05, help="GCI admisible (fracción)")
    s.add_argument("--plot", help="guardar gráfica (png/svg/pdf)")
    _add_units(s)
    s.set_defaults(func=cmd_convergence)

    s = sub.add_parser("linearize", help="linealización de tensiones (ASME VIII-2, Anexo 5-A)")
    s.add_argument("file", help="tabla de la SCL: distancia + componentes de tensión")
    s.add_argument("--distance", default="s", help="nombre de la columna de distancia")
    s.add_argument("--allowable", type=float, help="tensión admisible S [MPa]")
    s.add_argument("--no-bending", nargs="*", help="componentes excluidas de la flexión (p. ej. sxx sxy)")
    s.add_argument("--plot")
    s.set_defaults(func=cmd_linearize)

    s = sub.add_parser("fatigue", help="coeficiente de seguridad a fatiga (HCF)")
    s.add_argument("max", help="resultados del caso de carga máxima")
    s.add_argument("min", nargs="?", help="resultados del caso de carga mínima")
    s.add_argument("--ratio", type=float, help="R = σmin/σmax si no hay caso mínimo")
    s.add_argument("--criterion", default="goodman", choices=["goodman", "gerber", "soderberg", "asme_elliptic"])
    s.add_argument("--plot")
    _add_material(s)
    _add_units(s)
    s.set_defaults(func=cmd_fatigue)

    s = sub.add_parser("materials", help="listar la biblioteca de materiales")
    s.set_defaults(func=cmd_materials)

    s = sub.add_parser("samples", help="generar ficheros de ejemplo")
    s.add_argument("folder", nargs="?", default="examples/data")
    s.set_defaults(func=cmd_samples)

    s = sub.add_parser("app", help="abrir la aplicación gráfica (Streamlit)")
    s.add_argument("extra", nargs=argparse.REMAINDER, help="argumentos para streamlit")
    s.set_defaults(func=cmd_app)
    return p


def main(argv: list[str] | None = None) -> int:
    args = build_parser().parse_args(argv)
    return int(args.func(args) or 0)


if __name__ == "__main__":  # pragma: no cover
    raise SystemExit(main())
