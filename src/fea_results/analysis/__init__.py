"""Módulos de análisis de resultados MEF.

=====================  =====================================================
Módulo                 Contenido
=====================  =====================================================
``derived``            von Mises, principales, Tresca, triaxialidad
``statistics``         estadística descriptiva, curvas de excedencia
``safety``             coeficientes de seguridad (dúctil y frágil)
``hotspots``           zonas críticas e indicadores de singularidad
``convergence``        convergencia de malla (Richardson, GCI)
``linearization``      linealización de tensiones ASME VIII-2 Anexo 5-A
``steps``              multipaso, carga-desplazamiento, equilibrio
``fatigue``            fatiga HCF con corrección de tensión media
``pipeline``           orquestador ``analyze``
=====================  =====================================================
"""

from fea_results.analysis.pipeline import AnalysisConfig, AnalysisReport, analyze

__all__ = ["AnalysisConfig", "AnalysisReport", "analyze"]
