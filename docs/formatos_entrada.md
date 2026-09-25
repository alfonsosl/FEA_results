# Formatos de entrada

Todos los lectores devuelven un `ResultSet` con **nombres de columna canónicos** y unidades **N-mm-MPa**.

## 1. Tablas (CSV, TXT, DAT, TSV, XLSX)

Lector: `fea_results/readers/tabular.py`

- **Separador**: se detecta automáticamente (`,` `;` tabulador o espacios).
- **Coma decimal**: se detecta si el separador no es la coma (p. ej. `;` con `12,5`).
- **Preámbulo**: se ignoran las líneas anteriores a la cabecera. La cabecera es la última línea no vacía antes de la primera fila numérica.
- **Espacios en los nombres**: con separación por espacios, se usan 2 o más espacios como separador si así cuadra con el número de columnas de datos.
- **Excel**: primera hoja por defecto (parámetro `sheet`).

## 2. Columnas reconocidas

El reconocimiento se hace sobre el nombre **normalizado**: minúsculas, sin acentos, sin la unidad final, sin `@Loc 1` y con la puntuación sustituida por espacios. La tabla completa de patrones está en `readers/columns.py` (`ALIASES`).

| Canónico | Ejemplos de cabecera reconocidos |
|---|---|
| `id` | `Node Number`, `Node Label`, `Element`, `NID`, `Nodo` |
| `step`, `time` | `Step`, `Load Step`, `Increment`, `Frame`, `Time`, `Step Time` |
| `x, y, z` | `X Location (mm)`, `X`, `Coord X`, `COORD.COOR1` |
| `von_mises` | `Equivalent (von-Mises) Stress`, `S.Mises`, `SEQV`, `VON`, `Tensión equivalente` |
| `tresca` | `Stress Intensity`, `SINT`, `S.Tresca` |
| `s1, s2, s3` | `Maximum/Middle/Minimum Principal Stress`, `S.Max. Principal`, `S1`, `P1` |
| `sxx … sxz` | `SX`, `S11`, `S.S11`, `Normal Stress X`, `SXY`, `S12`, `Shear Stress XY` |
| `u` | `Total Deformation`, `USUM`, `URES`, `U.Magnitude` |
| `ux, uy, uz` | `UX`, `U1`, `U.U1`, `D1`, `Directional Deformation X` |
| `rfx, rfy, rfz` | `RF1`, `RF.RF1`, `FX`, `Reaction Force X` |
| `peeq` | `PEEQ`, `Equivalent Plastic Strain`, `EPPLEQV` |
| `eqv_strain` | `Equivalent Elastic Strain`, `EPELEQV` |
| `temperature` | `TEMP`, `NT11`, `Temperatura` |
| `volume` | `Volume`, `EVOL`, `IVOL` |
| `int_pt` | `Int Pt`, `Integration Point` |

Las columnas no reconocidas se conservan con un nombre «limpio» y siguen disponibles como campos. Para forzar una asignación:

```python
fr.load("f.csv", column_map={"Mi columna rara": "von_mises"})
```

> **Cuidado con las cabeceras ambiguas.** `Directional Deformation` sin eje, o `Normal Stress` sin dirección, no se asignan. Renómbralas o usa `column_map`.

## 3. Unidades

Orden de prioridad:

1. Argumentos explícitos: `stress_unit`, `length_unit`, `force_unit` (CLI: `--stress-unit`…).
2. Unidad entre paréntesis o corchetes al final de la cabecera: `(MPa)`, `[Pa]`, `(m)`, `(N)`.
3. Si no hay ninguna, se **asume N-mm-MPa** y se genera un aviso en las conclusiones.

| Magnitud | Unidades admitidas |
|---|---|
| Tensión | `Pa`, `N/m2`, `kPa`, `MPa`, `N/mm2`, `GPa`, `psi`, `ksi` |
| Longitud | `m`, `cm`, `mm`, `um`, `in`, `ft` |
| Fuerza | `N`, `kN`, `MN`, `lbf`, `kip` |

La unidad detectada en la **primera** cabecera de cada tipo se aplica a todas las columnas de ese tipo. Si mezclas unidades en un mismo fichero (p. ej. coordenadas en m y desplazamientos en mm), normalízalas antes de exportar.

## 4. Abaqus `.rpt`

Lector: `fea_results/readers/abaqus_rpt.py`. Generado con *Report → Field Output* y formato tabular.

- Se leen todos los bloques de tabla (una línea de guiones bajo la cabecera). Cada bloque toma el `Step:` y `Frame:` anteriores, y el `Step Time` si aparece.
- Las columnas se delimitan por la **posición** de los datos, alineados a la derecha, así que se admiten cabeceras con espacios (`S.Max. Principal`).
- Se ignoran las líneas de resumen (`Minimum`, `Maximum`, `At Node`, `Total`).
- Con varios bloques, el resultado es multipaso (columna `step` con el texto `Step-1 | Increment 1: …`).

Si un `.rpt` no se lee, comprueba que el formato sea *Table* (no *Single column*) y que cada bloque incluya el id de nodo o elemento.

## 5. CalculiX `.frd`

Lector: `fea_results/readers/frd.py`. Solo ASCII.

| Bloque FRD | Columnas |
|---|---|
| `2C` | `x, y, z` |
| `DISP` | `ux, uy, uz` |
| `STRESS` | `sxx, syy, szz, sxy, syz, sxz` |
| `FORC` | `rfx, rfy, rfz` |
| `NDTEMP` | `temperature` |
| `TOSTRAIN` | `exx … exz` |
| `PE` | `peeq` |
| otros | `<bloque>_<componente>` |

Los bloques se agrupan por el valor de su cabecera `100C` (tiempo o factor de carga). Si hay más de un valor distinto, se genera un resultado multipaso. Los registros de continuación `-2` se añaden a la fila anterior.

## 6. Magnitudes derivadas

Tras la lectura, `analysis.derived.enrich` añade las columnas que faltan:

| Si existen | Se añade |
|---|---|
| `ux, uy, uz` | `u` |
| `rfx, rfy, rfz` | `rf` |
| `sxx, syy` (+ opcionales) | `s1, s2, s3`, `von_mises` (tensión plana si faltan componentes) |
| `s1, s2, s3` sin componentes | `von_mises` |
| `s1, s3` | `tresca` |
| `s1, s2, s3` | `pressure`, `triaxiality` |

Los campos derivados se indican en el informe («Campos derivados»).

## 7. Altair OptiStruct y Nastran: `.op2`

> Para abrir el `.op2` junto con el `.fem`, los ASCII y el `.out` de OptiStruct, ver también la [§10](#10-altair-optistruct-conjunto-de-ficheros). El lector se ha probado con un OP2 real de OptiStruct (`tests/data/optistruct_hm14.op2`, de los modelos de prueba de pyNastran).

Lector: `fea_results/readers/nastran_op2.py`, basado en [pyNastran](https://github.com/SteveDoyle2/pyNastran). Instálalo con `pip install "fea-results[altair]"`. **Requiere Python 3.10–3.12**: pyNastran 1.4.x depende de `numpy<2`, que no existe para Python ≥ 3.13 (ver README).

**Cómo obtener el OP2 en OptiStruct.** Pide salida OP2 en el `.fem` (control de salida `OUTPUT,OP2`, o desde HyperMesh en *Analysis → Control cards → OUTPUT*). Pide también `DISPLACEMENT`, `SPCFORCE` y `STRESS` en el subcaso. Revisa la sintaxis exacta en la ayuda de tu versión de OptiStruct.

> El formato `.h3d` de HyperView es propietario y no tiene especificación pública, así que no se puede leer fuera de las herramientas de Altair. Pide el OP2 junto al H3D. Otra opción es exportar desde HyperView una tabla (*Export → Query/CSV*): se lee con el lector tabular, que reconoce cabeceras como `Entity ID` o `Contour(...): vonMises`.

| Tabla OP2 | Columnas |
|---|---|
| Geometría (GEOM1) | `x, y, z` en el sistema básico. Los sistemas CP se resuelven. |
| `displacements` | `ux, uy, uz` (solo nodos GRID, no puntos escalares) |
| `spc_forces` | `rfx, rfy, rfz` |
| CTETRA, CHEXA, CPENTA, CPYRAM | `sxx … sxz`, von Mises y principales |
| CQUAD4, CTRIA3, CQUAD8, CTRIA6, CQUADR, CTRIAR | `von_mises, s1, s2, s3` de la fibra (superior o inferior) con mayor von Mises |

Opciones:

- `location="node"` (por defecto): tensiones **promediadas en nodos**.
  - Sólidos: se promedian las componentes de las esquinas de los elementos que comparten el nodo y después se recalculan von Mises y las principales. Es el promediado estándar de los post-procesadores.
  - Láminas: se promedian los invariantes, porque las componentes están en el sistema de cada elemento. Si el OP2 solo tiene el valor en el centro, se reparte a los nodos del elemento y se avisa. Para mayor precisión, pide la salida en esquinas (`STRESS(CORNER)` o equivalente).
  - Nodos compartidos entre sólido y lámina: prevalece el valor del sólido.
- `location="element"`: una fila por elemento con el valor del centroide y las coordenadas del centroide. No incluye desplazamientos (son nodales).
- `deck="modelo.fem"`: si el OP2 no incluye la geometría, las coordenadas se leen del fichero de entrada. Primero se intenta con pyNastran, que resuelve los CP. Si falla por tarjetas propias de OptiStruct, se leen directamente las tarjetas `GRID` (campo corto, largo `GRID*` y libre con comas; solo CP = 0).

Cada subcaso, y cada instante de un análisis transitorio o no lineal, es un paso (`step`). El OP2 no guarda unidades: indícalas al cargar si no trabajas en N-mm-MPa.

```python
rs = fr.load("modelo.op2", deck="modelo.fem", location="node", stress_unit="MPa", length_unit="mm")
```

## 8. SOLIDWORKS Simulation

Lector: `fea_results/readers/solidworks.py`.

El fichero de resultados nativo (`.cwr`) es binario y propietario, sin especificación pública. Hay dos vías:

### 8.1 Extracción directa desde SOLIDWORKS (API)

Requisitos: Windows, SOLIDWORKS con el complemento Simulation activo y `pip install "fea-results[solidworks]"` (pywin32). El estudio debe estar resuelto.

```bash
fea-results solidworks --list                                   # estudios del documento activo
fea-results solidworks --model soporte.sldprt --study "Estático 1" -m S275 --sf 1.5 \
    --coords listado_con_coordenadas.csv
```

```python
rs = fr.readers.load_solidworks_study("soporte.sldprt", "Estático 1", coords_file="nodos.csv")
```

Qué hace:

1. Conecta con `SldWorks.Application` → complemento `SldWorks.Simulation` → `CosmosWorks.ActiveDoc.StudyManager` → estudio → `Results`.
2. Lee `GetStress(0, paso, Nothing, código_unidad)`, que devuelve 12 valores por nodo: `[nodo, SX, SY, SZ, TXY, TXZ, TYZ, P1, P2, P3, VON, INT]`.
3. **Valida** los datos recibidos: recalcula von Mises y las principales a partir de las componentes y los compara con VON y P1–P3 (tolerancia del 1 %). Así también se identifica el orden de los cortantes. Si no cuadra, se detiene con `LayoutError` en lugar de devolver datos mal interpretados.
4. Opcionalmente lee los desplazamientos (`GetTranslationalDisplacement`, 5 valores por nodo `[nodo, UX, UY, UZ, URES]`, validado con URES = ‖U‖) si se indican `--disp-unit-code` y `--disp-unit`.
5. Las coordenadas se toman de un listado CSV exportado (`--coords`). La API de nodos de malla no se usa porque no se ha podido verificar.

> **Estado de verificación.** La estructura de `GetStress` y el uso de `GetMaximumAvailableSteps` se han contrastado con una macro pública que usa la API ([vkopey/FOS](https://github.com/vkopey/FOS/blob/master/calcFOS.bas)). El código de unidad 3 = N/mm² (MPa) se deduce de esa macro. No se ha podido probar contra SOLIDWORKS en este desarrollo (los tests usan una API simulada). La primera vez que lo uses, compara el von Mises máximo con el trazado de SOLIDWORKS. Si difiere en un factor constante, el código de unidad no es el esperado: ajusta `--unit-code` / `--stress-unit-sw`. Los códigos de unidad de desplazamiento no se han verificado, por eso esa lectura solo se activa si la pides.

### 8.2 Listados exportados (cualquier sistema operativo)

En SOLIDWORKS: clic derecho sobre el trazado → *Enumerar resultados / Lista seleccionada* → *Guardar* (CSV). Activa las coordenadas en las opciones del listado. Guarda un listado por resultado (tensiones, desplazamientos, reacciones) y pásalos juntos: se combinan por número de nodo.

```bash
fea-results analyze Tensiones-VON.csv Desplazamientos-URES.csv Reacciones.csv -m S355
```

```python
rs = fr.readers.load_many(["Tensiones-VON.csv", "Desplazamientos-URES.csv"])
```

Se reconocen las abreviaturas de SOLIDWORKS, también con descripción (`VON: von Mises Stress (N/m^2)`):

| SOLIDWORKS | Canónico |
|---|---|
| `VON`, `INT` | `von_mises`, `tresca` |
| `SX, SY, SZ, TXY, TXZ, TYZ` | `sxx … sxz` |
| `P1, P2, P3` | `s1, s2, s3` |
| `URES, UX, UY, UZ` | `u, ux, uy, uz` |
| `RFRES, RFX…` | `rf, rfx…` |
| `ESTRN` | `eqv_strain` |

Cada listado convierte sus propias unidades (p. ej. `N/m^2` → MPa) antes de combinarse. Si un listado solo tiene una columna genérica `Value`, asígnala con `column_map`.

## 9. Combinar varios ficheros (`load_many`)

`fr.readers.load_many([...])` o `fea-results analyze F1 F2 …` sirven para cualquier programa que exporte cada resultado por separado (ANSYS Workbench, HyperView, SOLIDWORKS…). Se unen por `id`. Si una columna aparece en varios ficheros, se conserva la del primero.

## 10. Altair OptiStruct: conjunto de ficheros

Lector: `fea_results/readers/altair.py` (función `load_altair`, usada automáticamente al abrir varios ficheros de OptiStruct a la vez). No necesita pyNastran salvo para el `.op2`.

| Fichero | Qué se obtiene | Lector |
|---|---|---|
| `.fem` (`.bdf`, `.nas`, `.dat`) | Nodos (con `CORD2R/C/S`), elementos y conectividad, `MAT1` (E, ν, ρ, ST/SC/SS), propiedades, cargas `FORCE`/`MOMENT` y combinaciones `LOAD`, apoyos `SPC`/`SPC1`, subcasos, volumen y masa estimados. Sigue los `INCLUDE`. | `bulk_data.py` |
| `.op2` | Resultados binarios completos | `nastran_op2.py` (pyNastran) |
| `.disp` | ux, uy, uz, rx, ry, rz | `optistruct_ascii.py` |
| `.spcf` / `.mpcf` | Reacciones y momentos en apoyos / fuerzas MPC | `optistruct_ascii.py` |
| `.strs` | von Mises y componentes por elemento (sólidos y láminas) | `optistruct_ascii.py` |
| `.strn` | Deformación equivalente y componentes | `optistruct_ascii.py` |
| `.dens` | Densidad por elemento (optimización topológica) | `optistruct_ascii.py` |
| `.out` | Versión, errores, avisos, masa, volumen, compliance, tablas de modos | `optistruct_ascii.read_out` (heurístico) |
| `.h3d`, `.res` | **No legibles**: formatos propietarios | — |
| `.stat`, `.hgdata`, `.mvw`, `.html`… | No contienen resultados de tensiones | — |

**Cómo pedir los ficheros ASCII en OptiStruct** (en el *case control* del `.fem`):

```
DISPLACEMENT(OPTI) = ALL
STRESS(OPTI) = ALL
SPCFORCE(OPTI) = ALL
```

Revisa la sintaxis exacta y las opciones de formato en la ayuda de tu versión.

**Qué se hace al combinar los ficheros**

1. Los resultados por elemento (`.strs`) se **promedian en los nodos** con la conectividad del `.fem`. En sólidos se promedian las componentes y se recalculan von Mises y las principales. En láminas se promedian los invariantes, porque las componentes están en el sistema de cada elemento. Con `location="element"` (o *Tensiones en: Elementos* en la app) se usan los centroides.
2. Las coordenadas salen del `.fem`.
3. Los nodos `SPC` se marcan como apoyos. La detección de singularidades junto a apoyos funciona aunque no haya reacciones.
4. Si el modelo solo tiene cargas `FORCE`/`MOMENT` (sin `PLOAD4`, `GRAV`…) y un único conjunto de carga, su resultante se usa para **comprobar el equilibrio** con las reacciones del `.spcf` sin introducir nada a mano.
5. Los errores del `.out` aparecen como avisos en las conclusiones. Su contenido completo está en la ventana *Modelo y registro*.

**Formato OPTI y cómo se valida.** Cada bloque empieza con `ITERATION <n>` y, por subcaso, con una cabecera (subcaso, número de filas y tipo; `LOAD` = estático lineal). Solo se lee la **última iteración** (el diseño final de una optimización), salvo que se pida otra.

- **Filas de `.strs`.** Las de sólido son `EID, vM, σx, σy, σz, τxy, τyz, τxz`. Las de lámina son `EID, vM, σx(Z1), σx(Z2), σy(Z1), σy(Z2), τxy(Z1), τxy(Z2)`.
- **Cómo se distinguen.** Ambas tienen el mismo número de columnas. Se recalcula von Mises con las dos interpretaciones y se elige la que coincide con la columna del fichero; si está el `.fem`, prevalece el tipo real del elemento.
- **Qué se comprueba.** El lector verifica el número de filas de cada bloque y cuenta los elementos incoherentes.

> **Estado de verificación.** La estructura OPTI se ha implementado con la descripción publicada por Altair (la documentación completa no era accesible durante el desarrollo) y se ha probado con ficheros sintéticos coherentes con ella (`samples.optistruct_cantilever`, validado frente a Euler-Bernoulli). Si un fichero real no se lee o aparecen elementos incoherentes, el mensaje indica el bloque y la línea: envía una muestra para ajustar el lector. El `.out` es texto libre que cambia entre versiones, así que su lectura es heurística.
