# Guía de usuario

## 0. Instalación en Windows (resumen)

1. Instala **Python 3.12** desde python.org (marca «Add Python to PATH»). Python 3.12 es necesario para leer OP2 de Altair; para el resto sirve cualquier versión ≥ 3.10.
2. Abre PowerShell **sin permisos de administrador**, para que empiece en tu carpeta de usuario y no en `C:\Windows\System32`, y trabaja en una carpeta propia:
   ```powershell
   cd $HOME\Documents
   git clone https://github.com/alfonsosl/FEA_results.git
   cd FEA_results
   py -3.12 -m venv .venv
   .venv\Scripts\activate
   pip install -e ".[app,altair,solidworks]"
   fea-results app
   ```

Si al arrancar aparece `OverflowError: cannot convert longdouble infinity to integer`, numpy se instaló mal por usar Python ≥ 3.13 junto con el extra `altair`. Borra la carpeta `.venv` y repite con Python 3.12.

## 1. Flujo de trabajo recomendado

1. **Resuelve** el modelo en tu programa MEF como siempre.
2. **Exporta** los resultados nodales (o por elemento) a una tabla: id, coordenadas, componentes de tensión o von Mises, desplazamientos y, si puedes, reacciones. Ver §6.
3. **Analiza** con `fea-results analyze` o con la app, indicando material y CS requerido.
4. **Lee las conclusiones** en orden de severidad. Antes de actuar sobre un «NO CUMPLE», revisa si hay avisos de *calidad numérica* o de *validez del modelo*: un pico singular o un análisis lineal por encima de Sy invalidan la comparación directa con el admisible.
5. Si el resultado es determinante, haz un **estudio de convergencia** con 3 mallas (`fea-results convergence`).
6. Adjunta el **informe HTML** o el Excel a la memoria de cálculo.

## 2. Línea de comandos

### `analyze`: análisis completo

```bash
fea-results analyze FICHERO [FICHERO…] [opciones]
```

Con varios ficheros tabulares se combinan por número de nodo (listados separados de tensiones, desplazamientos…).

| Opción | Descripción |
|---|---|
| `-m, --material S355` | Material de la biblioteca (`fea-results materials`) |
| `--yield 275 --ultimate 430` | Material manual (o para sobrescribir el de la biblioteca) |
| `--brittle --compressive 750` | Material frágil (criterio de Coulomb-Mohr) |
| `--sf 1.5` | Coeficiente de seguridad requerido |
| `--criterion tresca` | Forzar criterio: `von_mises`, `tresca`, `rankine`, `coulomb_mohr` |
| `-f, --field s1` | Campo a evaluar (por defecto `von_mises`) |
| `--max-disp 2.5` | Desplazamiento admisible [mm] (p. ej. L/300) |
| `--load FX FY FZ` | Resultante de cargas aplicadas [N] para comprobar el equilibrio |
| `--analysis-type nonlinear` | Indica que el análisis ya es no lineal (cambia las reglas de plastificación y NLGEOM) |
| `--stress-unit Pa --length-unit m` | Unidades del fichero si no figuran en las cabeceras |
| `-o informe` | Ruta base de salida (`informe.html`, `.xlsx`, `.json`) |
| `--excel`, `--json` | Exportaciones adicionales. El Excel incluye una hoja de resumen con colores, tablas formateadas, gráficas nativas (excedencia, valores máximos, pasos, carga-desplazamiento) y una hoja *Gráficas* con todas las figuras del informe |
| `--strict` | Devuelve el código de salida 2 si hay hallazgos críticos (útil en scripts o integración continua) |
| `--location node\|element` | Solo OP2: tensiones promediadas en nodos (por defecto) o por elemento |
| `--deck modelo.fem` | Solo OP2: fichero de entrada para las coordenadas si el OP2 no trae la geometría |

Ejemplo con un modelo en SI exportado desde ANSYS:

```bash
fea-results analyze soporte.txt -m S275 --sf 1.5 --stress-unit Pa --length-unit m \
    --load 0 -12000 0 --max-disp 1.5 --excel --project "Soporte motor" --author "A. S."
```

### `solidworks`: extracción directa de SOLIDWORKS Simulation (Windows)

```bash
fea-results solidworks --list
fea-results solidworks --model soporte.sldprt --study "Estático 1" -m S275 --coords nodos.csv --excel
```

Admite las mismas opciones de material e informe que `analyze`, además de `--step`, `--unit-code`/`--stress-unit-sw` y `--disp-unit-code`/`--disp-unit`. Lee [formatos §8](formatos_entrada.md#8-solidworks-simulation) antes del primer uso: explica qué se ha verificado y cómo comprobar las unidades.

### `convergence`: convergencia de malla

```bash
# Con los ficheros de cada malla (h estimado a partir del nº de nodos)
fea-results convergence gruesa.csv media.csv fina.csv --point 0 10 0 --dim 3 --plot conv.png
# Con valores ya extraídos y tamaños de elemento reales
fea-results convergence --values 281 296 299.5 --sizes 4 2 1
```

- `--point X Y Z`: evalúa el nodo más cercano a ese punto en cada malla. **Es lo recomendable**: el máximo global puede cambiar de sitio entre mallas.
- `--dim`: 2 para modelos planos o placas y 3 para sólidos (se usa en h = N^(−1/d)).
- `--tol`: GCI admisible (0,05 = 5 %).

### `linearize`: linealización de tensiones (ASME)

```bash
fea-results linearize scl.csv --allowable 138 --plot lin.png
```

La tabla debe contener la distancia a lo largo de la SCL (columna `s`, o la primera columna) y las componentes `sxx, syy, szz, sxy, syz, sxz` (al menos `sxx` y `syy`). Exporta el *path* desde tu programa MEF con al menos 20 puntos. Usa `--no-bending sxx sxy` para excluir componentes de la flexión (ver [fundamentos §6](fundamentos_teoricos.md#6-linealización-de-tensiones)).

### `fatigue`: fatiga a alto número de ciclos

```bash
fea-results fatigue caso_max.csv caso_min.csv -m S355 --endurance 160 --criterion goodman --plot haigh.png
fea-results fatigue caso_unico.csv --ratio -1 -m AL6061-T6 --endurance 60
```

Indica siempre `--endurance` con el límite de fatiga **corregido** (factores de Marin). Si falta, se estima como 0,5·Sut y se muestra un aviso.

### Otros

```bash
fea-results materials          # biblioteca de materiales
fea-results samples carpeta/   # ficheros de ejemplo
fea-results app                # aplicación gráfica
```

## 3. Aplicación gráfica

`fea-results app` abre la aplicación en el navegador (por defecto, `http://localhost:8501`). La interfaz funciona como un escritorio de ventanas.

**Elementos fijos**

| Elemento | Función |
|---|---|
| Barra de aplicación (arriba) | Fichero activo y veredicto (✔ CUMPLE / ▲ REVISAR / ✖ NO CUMPLE). Botones **📂 Abrir**, **⚙️ Configurar** y **⬇ Exportar** |
| Ventana *Abrir resultados* | Pestaña *Mis ficheros*: selección múltiple (se combinan por nodo), unidades y ubicación de tensiones (nodos o elementos). Pestaña *Ejemplos*: datos sintéticos listos para probar |
| Ventana *Configuración del análisis* | Pestañas *Material* (biblioteca o personalizado), *Criterios* (CS requerido, criterio de fallo, tipo de análisis, campo principal) y *Comprobaciones* (desplazamiento admisible, carga aplicada para el equilibrio) |
| Panel lateral | Navegación por módulos, agrupados en Proyecto, Resultados, Herramientas y Salida |
| Barra de estado (abajo) | Fichero, número de nodos o elementos, pasos, unidades, material y CS requerido |

**Módulos** (cada uno organizado en ventanas con barra de título)

| Grupo | Módulo | Contenido |
|---|---|---|
| Proyecto | Resumen | Indicadores clave, conclusiones agrupadas por severidad, veredicto, curva de excedencia y zonas críticas |
| | Datos de entrada | Fichero, unidades detectadas, correspondencia de columnas, tabla de resultados por grupos (tensiones, desplazamientos, reacciones…) con filtro por id y descarga CSV |
| | Modelo y registro | Solo con Altair: modelo del `.fem` (nodos, elementos, materiales, subcasos, cargas) y registro del `.out` (errores, avisos, masa, modos) |
| Resultados | Estadística | Tabla por familias de campos con unidades, excedencia, histograma, valores máximos y σ1–σ3 |
| | Resistencia | CS mínimo, margen, distribución del CS y los 50 puntos más desfavorables |
| | Zonas críticas | Tabla de zonas y una ventana por zona con sus indicadores |
| | Multipaso | Resumen por paso (seleccionando magnitudes y estadístico), historia de un nodo y curva carga-desplazamiento |
| Herramientas | Convergencia, Linealización ASME, Fatiga | Igual que en la línea de comandos |
| Salida | Exportar | Informe HTML, Excel con gráficas, CSV normalizado y JSON |
| | Ayuda y formatos | Formatos admitidos y qué se lee de cada fichero de Altair |

## 4. API de Python

```python
import fea_results as fr
from fea_results.analysis.convergence import convergence_from_results
from fea_results.analysis.linearization import linearize, sample_along_line
from fea_results.analysis.fatigue import evaluate_fatigue
from fea_results import plots

rs = fr.load("modelo.rpt")                 # ResultSet (N-mm-MPa)
rs.fields, rs.steps, rs.has_coords         # introspección
g = rs.last_step()                         # último paso de un análisis multipaso

mat = fr.Material(name="S460 Q&T", yield_strength=460, ultimate_strength=550)
rep = fr.analyze(rs, mat, fr.AnalysisConfig(required_sf=1.25, max_displacement=3.0))
rep.stats, rep.safety, rep.hotspots, rep.findings

fig = plots.exceedance_plot(g, "von_mises", {"Sy": 460})
fig.savefig("excedencia.png")

# Añadir tablas o figuras propias al informe
rep.extra["tables"] = {"Mi tabla": my_dataframe}
rep.extra["figures"] = {"mi_fig": ("Título", "Descripción", fig)}
fr.write_html_report(rep, "informe.html")
```

Un `ResultSet` se puede construir desde cualquier `DataFrame` con `fr.from_dataframe(df, stress_unit=..., column_map={...})`, lo que permite conectar otros lectores (p. ej. `pyNastran`, `meshio`, `ansys-dpf-core`).

## 5. Interpretación de las gráficas

| Gráfica | Cómo leerla |
|---|---|
| **Curva de excedencia** | Eje X: nivel de tensión. Eje Y (log): % de puntos que lo superan. En el cruce con la línea Sy se lee la fracción plastificada. Una cola casi vertical al final indica un pico muy localizado. |
| **Histograma** | Eje Y logarítmico para ver los pocos puntos de alta tensión. Una distribución bimodal suele indicar dos regiones con solicitación distinta. |
| **Top N** | Si los N valores más altos pertenecen a nodos contiguos, la zona está resuelta; si hay uno muy destacado y el resto mucho más bajo, sospecha de singularidad. |
| **CS acumulado** | Fracción de puntos con CS menor que x. La curva debería empezar a la derecha de la línea del CS requerido. |
| **σ1 frente a σ3** | Cuadrante σ1 > 0 y σ3 < 0: cortante o mixto. Puntos en σ3 ≪ 0 con σ1 ≈ 0: compresión, así que revisa el pandeo. Línea discontinua: Tresca σ1 − σ3 = Sy (proyección que ignora σ2). |
| **Convergencia** | Los puntos deben acercarse a la línea del valor extrapolado. La barra de error de la malla fina es la banda ±GCI. |
| **Carga-desplazamiento** | La línea discontinua es la rigidez inicial. La separación indica no linealidad; una meseta indica carga límite. |
| **Haigh** | Puntos por debajo de la línea de Goodman: vida infinita (con el Se indicado). El punto rojo es el nodo con menor CS. |

## 6. Cómo exportar resultados desde cada programa

Estas rutas pueden variar entre versiones. Compruébalas en la ayuda de tu versión.

| Programa | Procedimiento orientativo |
|---|---|
| **ANSYS Workbench (Mechanical)** | En cada resultado (Equivalent Stress, Total Deformation, Normal/Shear Stress X…): clic derecho → *Export → Text File*. Exporta Node Number, X/Y/Z Location y el valor. Para combinar varios resultados, exporta cada uno y únelos por `Node Number`, o usa *Worksheet* / scripting. Las reacciones se obtienen con *Force Reaction* (probe). |
| **ANSYS MAPDL** | `/POST1`, `PRNSOL,S,COMP` / `PRNSOL,S,PRIN` / `PRNSOL,U,COMP` / `PRRSOL` con salida redirigida (`/OUTPUT`), o `*VGET` + `*VWRITE` a CSV. |
| **Abaqus/CAE** | *Report → Field Output*: elige la variable (S: Mises, componentes, principales; U; RF; COORD) y la posición *Unique Nodal*. Formato: *Layout: Table*. El `.rpt` se lee directamente. |
| **SOLIDWORKS Simulation** | **Directo**: `fea-results solidworks` (Windows + SOLIDWORKS). **Listados**: resultado → *List Selected* / *List Stress, Displacement…* → *Save* (CSV), con coordenadas; pasa varios listados juntos a `analyze`. Ver [formatos §8](formatos_entrada.md#8-solidworks-simulation). |
| **Altair OptiStruct / HyperWorks** | **Directo**: abre juntos el `.fem` y los resultados, bien el `.op2` (`OUTPUT,OP2`), bien los ASCII `.disp`/`.strs`/`.spcf` (`DISPLACEMENT(OPTI)`, `STRESS(OPTI)`, `SPCFORCE(OPTI)`), y el `.out` si quieres. El `.h3d` no es legible fuera de Altair. Ver [formatos §7](formatos_entrada.md#7-altair-optistruct-y-nastran-op2) y [§10](formatos_entrada.md#10-altair-optistruct-conjunto-de-ficheros). |
| **Nastran (MSC, Simcenter/NX)** | Analiza el `.op2` directamente (`PARAM,POST,-1` para incluir la geometría). |
| **Inventor / Fusion 360 (Nastran)** | *Results → Export* a CSV. |
| **CalculiX** | Usa el `.frd` ASCII directamente (`*NODE FILE` con `U, RF` y `*EL FILE` con `S`). |
| **COMSOL** | *Results → Export → Data* (expresiones `solid.mises`, `solid.sx`…, `u`, `v`, `w`) con coordenadas. |
| **FreeCAD FEM** | Exporta el resultado a VTK y conviértelo a CSV con ParaView o `meshio` (y usa `from_dataframe`). |

Consejos:

- Exporta en **nodos** para la mayoría de comprobaciones; en **elementos** (con la columna `volume`) si quieres fracciones por volumen.
- Incluye **coordenadas**: sin ellas no hay detección de zonas críticas ni evaluación por punto.
- Incluye las **reacciones** si quieres comprobar el equilibrio y detectar picos junto a apoyos.
- Si el programa no pone unidades en las cabeceras, pásalas con `--stress-unit` y `--length-unit`.
