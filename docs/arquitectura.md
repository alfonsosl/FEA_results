# Arquitectura

## Flujo de datos

```
fichero ──► readers.load ──► ResultSet (N-mm-MPa, columnas canónicas)
                │                 │
                │   derived.enrich (von Mises, principales, u, rf…)
                ▼                 ▼
         column aliases     analysis.pipeline.analyze(rs, material, config)
                                  │
     ┌───────────────┬────────────┼──────────────┬──────────────┐
 statistics       safety      hotspots        steps     (convergence, linearization,
                                                           fatigue: bajo demanda)
     └───────────────┴────────────┼──────────────┴──────────────┘
                                  ▼
                           AnalysisReport ──► conclusions.generate_findings
                                  │
             ┌────────────────────┼──────────────────┐
         report (HTML/Excel/JSON)  cli.py          app.py (Streamlit)
                                  plots.py (figuras compartidas)
```

## Módulos

| Módulo | Responsabilidad | Dependencias |
|---|---|---|
| `model.py` | `ResultSet`, tablas de unidades, etiquetas de campos | numpy, pandas |
| `materials.py` | `Material`, biblioteca JSON | — |
| `readers/columns.py` | Alias de cabeceras → nombres canónicos, extracción de unidades | re |
| `readers/tabular.py` | CSV/TXT/XLSX: separador, coma decimal, preámbulo | pandas |
| `readers/abaqus_rpt.py` | `.rpt` tabular de Abaqus/CAE | pandas |
| `readers/frd.py` | `.frd` ASCII de CalculiX | pandas |
| `readers/nastran_op2.py` | OP2 binario de OptiStruct/Nastran, promediado nodal, GRID de `.fem` | pyNastran (opcional) |
| `readers/bulk_data.py` | `.fem`/`.bdf` de OptiStruct/Nastran sin dependencias: nodos, sistemas, elementos, MAT1, cargas, SPC, subcasos, masa | numpy, pandas |
| `readers/optistruct_ascii.py` | Resultados ASCII OPTI (`.disp`, `.strs`, `.spcf`…) con validación; resumen `.out` | numpy, pandas |
| `readers/altair.py` | Combina el conjunto de ficheros de OptiStruct; promedio elemento → nodo; carga aplicada y apoyos del modelo | — |
| `readers/solidworks.py` | API COM de SOLIDWORKS Simulation con validación de estructura; combinación de listados | pywin32 (opcional, Windows) |
| `analysis/derived.py` | Invariantes y equivalentes del tensor | numpy |
| `analysis/statistics.py` | Descriptiva, excedencia, resumen por paso | numpy, pandas |
| `analysis/safety.py` | Coeficientes de seguridad y `SafetySummary` | numpy |
| `analysis/hotspots.py` | Agrupación de zonas e indicadores de singularidad | scipy (cKDTree, grafos) |
| `analysis/convergence.py` | Richardson y GCI | numpy |
| `analysis/linearization.py` | Linealización ASME y muestreo sobre una recta | scipy (Simpson, cKDTree) |
| `analysis/steps.py` | Historias, reacciones, equilibrio, carga-desplazamiento | pandas |
| `analysis/fatigue.py` | Tensión media y CS a fatiga | numpy |
| `analysis/pipeline.py` | Orquestación → `AnalysisReport` | todos los anteriores |
| `conclusions.py` | Reglas → `Finding` | — |
| `plots.py` | Figuras matplotlib (backend Agg) | matplotlib |
| `report/html.py` | Plantilla Jinja2 con figuras en base64; JSON; `figure_specs` (figuras comunes a HTML y Excel) | jinja2 |
| `report/excel.py` | Libro Excel: resumen con colores, tablas formateadas, gráficas nativas y hoja de figuras | openpyxl, pillow |
| `samples.py` | Datos sintéticos analíticos | numpy |
| `cli.py` | argparse, subcomandos | — |
| `app.py` | Punto de entrada de la app | streamlit (opcional) |
| `ui/main.py` | Marco: barra de aplicación, navegación (`st.navigation`), barra de estado | streamlit |
| `ui/views.py` | Una función por módulo; contenido organizado en ventanas | streamlit |
| `ui/dialogs.py` | Ventanas modales (`st.dialog`): abrir ficheros y configuración | streamlit |
| `ui/state.py` | Estado de la sesión, ejemplos, caché de lectura y análisis | streamlit |
| `ui/components.py`, `ui/theme.py` | Ventana, tablas agrupadas por familias con unidades, tarjetas; CSS del escritorio | streamlit |

## Decisiones de diseño

- **Un único sistema de unidades interno (N-mm-MPa)**: elimina errores de unidades en las comparaciones con el material. La conversión se hace una sola vez, al leer.
- **Tabla plana (`DataFrame`) en lugar de malla**: no se necesita la conectividad para las comprobaciones implementadas. Así se admite cualquier exportación tabular y el paquete sigue siendo ligero. La vecindad se aproxima con árboles k-d sobre las coordenadas.
- **Funciones puras que devuelven figuras**: la misma figura sirve para la app, el informe y los scripts.
- **Reglas transparentes y registrables**: cada conclusión es trazable a una función y un umbral documentados.
- **Streamlit, pyNastran y pywin32 como dependencias opcionales**: el núcleo funciona en servidores o integración continua sin interfaz gráfica, y cada lector nativo solo exige lo que necesita.
- **Validación en lugar de confianza** en las fuentes no verificables (API de SOLIDWORKS, formato ASCII de OptiStruct): los datos recibidos se contrastan con invariantes físicos (von Mises, principales, módulo del desplazamiento) antes de usarlos.
- **Interfaz de ventanas sobre Streamlit**: la app sigue siendo una web local (sin instalar un entorno gráfico nativo). El aspecto de escritorio se consigue con CSS, ventanas modales y navegación lateral. El estado vive en `st.session_state` y la lectura y el análisis se guardan en caché, así que cambiar de módulo no recalcula.

## Cómo ampliar

### Nuevo lector

1. Crea `readers/mi_formato.py` con una función que devuelva `(DataFrame, metadata)`. Las columnas pueden tener cualquier nombre reconocible por `columns.ALIASES` o ya canónico.
2. Regístralo en `readers/__init__.py` (`load`: extensión → formato).
3. Añade un test con un fichero mínimo.

Para lectores externos (p. ej. `pyNastran` para `.op2` o `ansys-dpf-core` para `.rst`), basta con construir el `DataFrame` y llamar a `from_dataframe`.

### Nueva regla

Ver [motor_conclusiones.md](motor_conclusiones.md#cómo-añadir-una-regla).

### Nuevo material

Añade una entrada a `src/fea_results/data/materials.json`. Incluye siempre la base (`basis`: norma y tipo de valor, mínimo o típico).

### Nueva gráfica en el informe

Añádela en `report/html.py:build_figures`, o de forma puntual con `rep.extra["figures"]`.

## Tests

`tests/` usa pytest. La fixture `samples` genera una vez los ficheros de ejemplo en un directorio temporal. Las pruebas numéricas comparan con soluciones cerradas (Kirsch, Lamé, Richardson exacto, Goodman) para que un error de fórmula no pase desapercibido.
