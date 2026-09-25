"""Aplicación gráfica (Streamlit) con interfaz de ventanas.

Ejecución::

    fea-results app            # o bien
    streamlit run src/fea_results/app.py

La interfaz está en :mod:`fea_results.ui`:

* :mod:`~fea_results.ui.main` — barra de aplicación, navegación y barra de estado.
* :mod:`~fea_results.ui.views` — una función por módulo (Resumen, Estadística…).
* :mod:`~fea_results.ui.dialogs` — ventanas modales (abrir, configurar).
* :mod:`~fea_results.ui.state` — estado de la sesión y caché de lectura/análisis.
* :mod:`~fea_results.ui.theme` — estilo visual.
"""

from fea_results.ui.main import run

run()
