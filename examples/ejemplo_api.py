"""Ejemplo de uso de la API de fea_results.

Ejecutar desde la raíz del repositorio:

    python examples/ejemplo_api.py

Genera en ``output/`` un informe HTML y un Excel de la placa con agujero,
e imprime el estudio de convergencia, la linealización y la fatiga.
"""

from pathlib import Path

import fea_results as fr
from fea_results import plots
from fea_results.analysis.convergence import convergence_from_results
from fea_results.analysis.fatigue import evaluate_fatigue
from fea_results.analysis.linearization import linearize
from fea_results.report import write_excel
from fea_results.samples import write_all

data = Path("examples/data")
if not (data / "placa_agujero_nodal.csv").exists():
    write_all(data)
out = Path("output")
out.mkdir(exist_ok=True)

# 1) Análisis estático completo -------------------------------------------------
rs = fr.load(data / "placa_agujero_nodal.csv", stress_unit="MPa", length_unit="mm", force_unit="N")
mat = fr.get_material("S355")
cfg = fr.AnalysisConfig(required_sf=1.5, applied_load=(100 * 5 * 200, 0, 0), max_displacement=0.5)
rep = fr.analyze(rs, mat, cfg)

print(rs.summary())
for f in rep.findings:
    print(f"[{f.label}] {f.title}: {f.detail}")

# 2) Convergencia de malla en el borde del agujero (θ = 90°) ---------------------
rss = [fr.load(data / f"convergencia_malla_{t}.csv") for t in ("gruesa", "media", "fina")]
conv = convergence_from_results(rss, "von_mises", point=(0, 10, 0), dim=2)
print(f"\nConvergencia: {conv.message}  φ_ext = {conv.extrapolated:.2f} MPa (Kirsch: 300)")
rep.extra["tables"] = {"Convergencia de malla": conv.table}
rep.extra["figures"] = {"conv": ("Convergencia", conv.message, plots.convergence_plot(conv))}

# 3) Linealización de un cilindro de pared gruesa --------------------------------
import pandas as pd  # noqa: E402

lin = linearize(pd.read_csv(data / "cilindro_scl.csv"), allowable=138)
print(f"\nLinealización: Pm = {lin.pm:.1f} MPa, Pm+Pb = {lin.pm_pb:.1f} MPa")
print(lin.checks.to_string(index=False))

# 4) Fatiga entre dos estados de carga ------------------------------------------
fat = evaluate_fatigue(fr.load(data / "fatiga_caso_max.csv"), fr.load(data / "fatiga_caso_min.csv"),
                       fr.Material(name="S355 (Se corregido 150 MPa)", yield_strength=355,
                                   ultimate_strength=470, endurance_limit=150))
print(f"\nFatiga (Goodman): CS mínimo = {fat.min_sf:.2f} en el nodo {fat.id_min}")

# 5) Informes -------------------------------------------------------------------
print("\nHTML:", fr.write_html_report(rep, out / "informe_placa.html", project="Ejemplo placa con agujero"))
print("Excel:", write_excel(rep, out / "informe_placa.xlsx"))
