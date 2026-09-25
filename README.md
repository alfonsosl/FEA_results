# FEA Results

Post-procesado **analítico** de resultados de elementos finitos (MEF/FEA) en Python.

No dibuja el modelo con mapas de color: eso ya lo hace tu programa MEF. Este proyecto es un **complemento** que convierte los resultados exportados en **gráficas, tablas y conclusiones** para decidir si el diseño es válido y si el modelo es fiable.

| Pregunta del ingeniero | Qué aporta la herramienta |
|---|---|
| ¿Cumple el coeficiente de seguridad? | CS por nodo (von Mises, Tresca, Rankine, Coulomb-Mohr), margen de seguridad, % de puntos por debajo del requisito |
| ¿Cuánto material plastifica? | Curva de excedencia: % de nodos/volumen por encima de Sy |
| ¿El pico es real o es una singularidad? | Zonas críticas agrupadas, caída a vecinos, proximidad a apoyos, gradiente relativo χ* |
| ¿La malla está convergida? | Extrapolación de Richardson, orden observado y GCI (Celik et al., 2008) |
| ¿Es válido el análisis lineal? | Avisos por σ > Sy, desplazamientos grandes (NLGEOM), compresión dominante (pandeo) |
| ¿Están bien las cargas? | Suma de reacciones y comprobación de equilibrio |
| ¿Recipientes a presión? | Linealización de tensiones ASME VIII-2 Anexo 5-A (Pm, Pm+Pb, pico) |
| ¿Aguanta a fatiga? | Diagrama de Haigh, Goodman / Gerber / Soderberg / ASME elíptico |
| ¿Y en un análisis no lineal? | Resumen por paso, historia de nodos, curva carga-desplazamiento y pérdida de rigidez |

Todo se resume en un **informe HTML autocontenido** y un **libro Excel con gráficas** (más CSV y JSON), con un veredicto CUMPLE / REVISAR / NO CUMPLE y recomendaciones concretas.

La **aplicación gráfica** funciona como un escritorio de ventanas:
- una barra de aplicación con el proyecto activo, el veredicto y las acciones Abrir, Configurar y Exportar (que abren ventanas modales);
- un panel lateral de navegación por módulos;
- el contenido organizado en ventanas con barra de título;
- una barra de estado inferior.

## Instalación

Requiere Python ≥ 3.10. **Si vas a leer OP2 de Altair OptiStruct/Nastran, usa Python 3.10–3.12** (ver abajo).

```bash
git clone <repo> && cd FEA_results
pip install -e ".[app,dev]"      # núcleo + aplicación gráfica + tests
```

Solo el núcleo (CLI y API): `pip install -e .`

Lectores opcionales:

```bash
pip install -e ".[altair]"       # OP2 de OptiStruct/Nastran (pyNastran) — solo Python 3.10–3.12
pip install -e ".[solidworks]"   # extracción directa de SOLIDWORKS (pywin32, solo Windows)
```

> **OP2 y versión de Python.** pyNastran (1.4.1, la última versión publicada) exige `numpy<2`, y numpy 1.x no publica instaladores para Python 3.13 o superior. Si se fuerza, pip compila numpy desde el código fuente y el resultado falla al arrancar (`OverflowError: cannot convert longdouble infinity to integer`). Por eso, en Python ≥ 3.13 el extra `altair` no instala nada y el resto del programa funciona con normalidad. Para leer OP2, crea el entorno con Python 3.12: `py -3.12 -m venv .venv` en Windows.

## Uso rápido

```bash
fea-results samples examples/data                # genera ficheros de ejemplo
fea-results analyze examples/data/placa_agujero_nodal.csv -m S355 --sf 1.5 --excel
fea-results app                                  # aplicación gráfica en el navegador

# Altair OptiStruct (OP2) y SOLIDWORKS Simulation
fea-results analyze modelo.op2 --deck modelo.fem -m AL6061-T6
fea-results solidworks --model soporte.sldprt --study "Estático 1" -m S275
fea-results analyze Tensiones-VON.csv Desplazamientos-URES.csv -m S355   # listados combinados
fea-results analyze modelo.fem modelo.disp modelo.strs modelo.spcf modelo.out -m S355 --excel  # OptiStruct ASCII
```

Desde Python:

```python
import fea_results as fr

rs  = fr.load("resultados.txt", stress_unit="Pa", length_unit="m")   # → N-mm-MPa
rep = fr.analyze(rs, fr.get_material("S355"), fr.AnalysisConfig(required_sf=1.5))
for f in rep.findings:
    print(f.label, f.title, "→", f.recommendation)
fr.write_html_report(rep, "informe.html")
```

## Formatos de entrada

| Formato | Origen típico |
|---|---|
| `.csv` `.txt` `.dat` `.xlsx` | Exportación tabular de ANSYS, SolidWorks Simulation, Inventor/Fusion, COMSOL, FreeCAD, Abaqus… |
| `.rpt` | Abaqus/CAE *Report → Field Output* (formato tabular) |
| `.frd` | CalculiX (ASCII) |
| `.op2` | **Altair OptiStruct** y Nastran (MSC, Simcenter/NX): lectura binaria directa con geometría, desplazamientos, reacciones y tensiones de sólidos y láminas |
| `.fem` `.disp` `.strs` `.strn` `.spcf` `.mpcf` `.dens` `.out` | **Altair OptiStruct**: modelo (nodos, elementos, materiales, cargas, apoyos, masa), resultados ASCII y registro del cálculo; se combinan automáticamente al abrirlos juntos |
| Estudio de SOLIDWORKS | **SOLIDWORKS Simulation**: extracción directa del estudio vía API (Windows con SOLIDWORKS), o combinación de varios listados CSV exportados |

Las cabeceras se reconocen automáticamente (`Equivalent (von-Mises) Stress (MPa)`, `S.Mises`, `SEQV`, `U.U1`…) y las unidades entre paréntesis se convierten. Se admite coma decimal. Detalles: [docs/formatos_entrada.md](docs/formatos_entrada.md).

## Documentación

| Documento | Contenido |
|---|---|
| [Guía de usuario](docs/guia_usuario.md) | Flujo de trabajo, CLI, app, API, cómo exportar desde cada programa MEF |
| [Formatos de entrada](docs/formatos_entrada.md) | Columnas reconocidas, unidades, lectores `.rpt` y `.frd` |
| [Fundamentos teóricos](docs/fundamentos_teoricos.md) | Fórmulas, criterios, métodos y referencias bibliográficas |
| [Motor de conclusiones](docs/motor_conclusiones.md) | Cada regla: condición, umbral, severidad y recomendación |
| [Arquitectura](docs/arquitectura.md) | Estructura del código y cómo ampliarlo (nuevos lectores, reglas…) |

## Estructura

```
src/fea_results/
├── model.py            ResultSet y unidades (N-mm-MPa)
├── materials.py        Material + biblioteca (data/materials.json)
├── readers/            tabular, Abaqus .rpt, CalculiX .frd, OP2 (OptiStruct/Nastran),
│                       OptiStruct (.fem, ASCII OPTI, .out), SOLIDWORKS (API + listados)
├── analysis/           derived, statistics, safety, hotspots, convergence,
│                       linearization, steps, fatigue, pipeline
├── conclusions.py      motor de reglas → hallazgos y recomendaciones
├── plots.py            gráficas matplotlib
├── report/             informe HTML (Jinja2), Excel con gráficas, JSON
├── samples.py          datos sintéticos (Kirsch, Lamé, voladizo OptiStruct)
├── cli.py              línea de comandos
├── ui/                 interfaz de ventanas (marco, vistas, diálogos, estado, tema)
└── app.py              punto de entrada de la aplicación Streamlit
```

## Tests

```bash
pytest
```

Los tests validan las fórmulas frente a soluciones analíticas: Kt = 3 de Kirsch, cilindro de Lamé, recuperación exacta del orden de convergencia, cuadrantes de Coulomb-Mohr, Goodman, lectores y CLI de extremo a extremo.

## Limitaciones importantes

- Las conclusiones automáticas **ayudan a revisar; no certifican un diseño** ni sustituyen la normativa aplicable ni el criterio del ingeniero.
- Los indicadores de singularidad son **heurísticos**. La prueba definitiva es un estudio de convergencia.
- Con resultados nodales, «% de nodos» no equivale a «% de volumen» (salvo si se exporta el volumen de elemento).
- La biblioteca de materiales es orientativa: verifica norma, espesor y certificado.
- El lector `.frd` solo admite ASCII y el `.rpt`, el formato tabular de Abaqus/CAE. Se han validado con ficheros sintéticos que siguen la especificación de cada formato; si un fichero real falla, exporta a CSV como alternativa y abre una incidencia.
- Los formatos nativos `.cwr` (SOLIDWORKS), `.h3d` (HyperView) y `.res` (HyperMesh) son propietarios y sin especificación pública: no se leen. Para OptiStruct, pide salida OP2 u OPTI (`.disp`, `.strs`…); para SOLIDWORKS, usa la extracción por API o los listados.
- Los lectores ASCII de OptiStruct (`.disp`, `.strs`, `.spcf`…) y del `.out` se han escrito a partir de la descripción publicada por Altair y se han probado con ficheros sintéticos, no con salidas reales de OptiStruct. El lector valida lo que lee (filas por bloque, coherencia de von Mises) y el `.out` se interpreta de forma heurística. El lector OP2 sí se ha probado con un OP2 real de OptiStruct (`tests/data`).
- El lector OP2 se ha probado con OP2 binarios escritos con pyNastran en formatos OptiStruct, NX y MSC. La extracción de SOLIDWORKS se ha probado con una API simulada, no contra SOLIDWORKS. Por eso valida la estructura de los datos que recibe y se detiene si no es coherente. Ver [formatos](docs/formatos_entrada.md#8-solidworks-simulation).
- La fatiga se evalúa con tensión equivalente con signo (cargas proporcionales). No se hace análisis de plano crítico ni de soldaduras (IIW/EC3).

## Licencia

MIT
