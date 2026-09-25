import json


import fea_results as fr
from fea_results.cli import main
from fea_results.report import to_json, write_excel


def test_analyze_and_findings(samples):
    rs = fr.load(samples["placa_csv"])
    rep = fr.analyze(rs, fr.get_material("S355"), fr.AnalysisConfig(required_sf=1.5, applied_load=(100000, 0, 0)))
    cats = {(f.severity, f.title) for f in rep.findings}
    assert ("critical", "No cumple el coeficiente de seguridad requerido") in cats
    assert ("ok", "Equilibrio de fuerzas correcto") in cats
    assert any(f.category == "Calidad numérica" and f.severity == "warning" for f in rep.findings)
    assert rep.overall_status == "critical"


def test_oversized_and_ok():
    rs = fr.from_dataframe(fr.samples.plate_with_hole(h=5.0, sigma=10.0, singularity=1.0))
    rep = fr.analyze(rs, fr.get_material("S355"))
    assert rep.overall_status in ("ok", "warning")
    assert any(f.title.startswith("Pieza posiblemente sobredimensionada") for f in rep.findings)


def test_large_displacement_rule():
    df = fr.samples.plate_with_hole(h=5.0, singularity=1.0)
    df["ux"] *= 100  # desplazamientos exagerados
    rep = fr.analyze(fr.from_dataframe(df), fr.get_material("S355"))
    assert any("Desplazamientos grandes" in f.title for f in rep.findings)


def test_reports(samples, tmp_path):
    rep = fr.analyze(fr.load(samples["multipaso"]), fr.get_material("S235"))
    html = fr.write_html_report(rep, tmp_path / "r.html").read_text(encoding="utf-8")
    assert "Conclusiones y recomendaciones" in html and "data:image/png;base64" in html
    assert write_excel(rep, tmp_path / "r.xlsx").stat().st_size > 0
    data = json.loads(to_json(rep))
    assert data["status"] in ("ok", "warning", "critical")


def test_cli_end_to_end(samples, tmp_path, capsys):
    out = tmp_path / "inf"
    assert main(["analyze", str(samples["abaqus_rpt"]), "-m", "S355", "-o", str(out), "--excel", "--json"]) == 0
    assert out.with_suffix(".html").exists() and out.with_suffix(".xlsx").exists()
    assert main(["analyze", str(samples["placa_csv"]), "-m", "S355", "-o", str(out), "--strict"]) == 2
    assert main(["convergence", "--values", "280", "295", "299", "--sizes", "4", "2", "1"]) == 0
    assert main(["linearize", str(samples["scl"]), "--allowable", "138"]) == 0
    assert main(["fatigue", str(samples["fatiga_max"]), "--ratio", "0", "-m", "S355"]) == 0
    assert main(["materials"]) == 0
    assert "GCI" in capsys.readouterr().out
