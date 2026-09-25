"""fea_results — post-procesado analítico de resultados de elementos finitos.

Complemento a los programas MEF clásicos: en lugar de mapas de color sobre el
modelo, ofrece gráficas, tablas y conclusiones orientadas a la toma de
decisiones (resistencia, validez del modelo, calidad de malla, convergencia,
linealización, fatiga y comportamiento no lineal).

Uso rápido::

    import fea_results as fr

    rs = fr.load("resultados.csv", stress_unit="MPa", length_unit="mm")
    rep = fr.analyze(rs, fr.get_material("S355"), fr.AnalysisConfig(required_sf=1.5))
    fr.write_html_report(rep, "informe.html")
"""

from fea_results.analysis.pipeline import AnalysisConfig, AnalysisReport, analyze
from fea_results.materials import Material, get_material, list_materials
from fea_results.model import ResultSet
from fea_results.readers import from_dataframe, load

__version__ = "0.1.0"


def write_html_report(rep, path, **kwargs):
    """Atajo a :func:`fea_results.report.html.write_html_report`."""
    from fea_results.report.html import write_html_report as _w

    return _w(rep, path, **kwargs)


__all__ = [
    "AnalysisConfig", "AnalysisReport", "Material", "ResultSet",
    "analyze", "from_dataframe", "get_material", "list_materials", "load", "write_html_report",
]
