"""Excel con gráficas y prueba de humo de la aplicación."""

from pathlib import Path

import openpyxl
import pytest

import fea_results as fr
from fea_results.report.excel import write_excel


def test_excel_has_native_charts_and_images(samples, tmp_path):
    rep = fr.analyze(fr.load(samples["multipaso"]), fr.get_material("S235"))
    p = write_excel(rep, tmp_path / "r.xlsx", project="P", author="A")
    wb = openpyxl.load_workbook(p)
    for name in ("Resumen", "Estadística", "Valores máximos", "Excedencia", "Seguridad", "Pasos",
                 "Carga-desplazamiento", "Gráficas"):
        assert name in wb.sheetnames
    charts = sum(len(ws._charts) for ws in wb)
    assert charts >= 4
    assert len(wb["Gráficas"]._images) >= 5
    assert wb["Resumen"]["B3"].value in ("CUMPLE", "REVISAR", "NO CUMPLE / NO VÁLIDO")


def test_excel_includes_model_sheet(tmp_path):
    from fea_results.samples import optistruct_cantilever

    f = optistruct_cantilever(tmp_path)
    rep = fr.analyze(fr.readers.load_many(list(f.values())), fr.get_material("S355"))
    wb = openpyxl.load_workbook(write_excel(rep, tmp_path / "m.xlsx"))
    assert "Modelo" in wb.sheetnames and "Reacciones" in wb.sheetnames


def test_app_smoke():
    pytest.importorskip("streamlit")
    from streamlit.testing.v1 import AppTest

    app = Path(fr.__file__).with_name("app.py")
    at = AppTest.from_file(str(app), default_timeout=120)
    at.run()
    assert not at.exception
    assert any("Bienvenido" in m.value for m in at.markdown)
    from fea_results.samples import plate_with_hole

    data = plate_with_hole(h=5.0).to_csv(index=False).encode()
    at.session_state["files"] = (("placa.csv", data),)
    at.session_state["dataset_name"] = "placa.csv"
    at.session_state["material_key"] = "S355"
    at.run()
    assert not at.exception
    assert any("kpi-row" in m.value for m in at.markdown)
