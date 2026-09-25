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
