# Motor de conclusiones

Código: `src/fea_results/conclusions.py`

Cada regla es una función que recibe el `AnalysisReport` y devuelve cero o más `Finding`:

| Campo | Contenido |
|---|---|
| `severity` | `critical` (no cumple o resultado no válido), `warning` (revisar), `info` (observación), `ok` (comprobación superada) |
| `category` | Resistencia, Validez del modelo, Calidad numérica, Rigidez, Verificación, Modo de fallo, No linealidad, Distribución, Optimización, Datos de entrada |
| `title`, `detail` | Qué se observa, con cifras |
| `recommendation` | Qué hacer |

El **estado global** del informe es `critical` si hay algún hallazgo crítico, `warning` si hay alguno a revisar y `ok` en otro caso. Los hallazgos `info` no cambian el estado global.

## Reglas

| # | Regla | Condición | Severidad |
|---|---|---|---|
| 1 | `rule_safety_factor` | n_min < n_req | critical |
| | | n_req ≤ n_min < 1,2·n_req | warning |
| | | en otro caso | ok |
| | | sin material | info |
| 2 | `rule_yield_linear` | σ_eq,máx > Sy en un análisis **lineal**, con < 1 % de puntos por encima | warning (plastificación local o singularidad) |
| | | ídem con ≥ 1 % de puntos | critical (hace falta un análisis no lineal) |
| | | análisis **no lineal** con σ > Sy | info (revisar PEEQ) |
| 3 | `rule_oversized` | n_min > max(4, n_req) | info (posible optimización) |
| 4 | `rule_hotspots` | alguna de las 3 primeras zonas tiene indicadores | warning si es la zona 1 o es sospechosa; info en otro caso |
| | | la zona 1 no tiene indicadores | ok |
| 5 | `rule_peak_concentration` | máx/P99 > 1,5 | info |
| 6 | `rule_displacement` | u_máx > 1 % de la diagonal de la caja envolvente (análisis lineal) | warning (NLGEOM) |
| | | u_máx > admisible indicado | critical; ok si cumple |
| 7 | `rule_equilibrium` | error > 1 % en alguna dirección | critical; ok si cumple |
| | | sin carga indicada pero con reacciones | info (muestra ΣR) |
| 8 | `rule_compression` | \|σ3,mín\| > 1,5·max(σ1,máx, 0) | info (análisis de pandeo) |
| 9 | `rule_triaxiality` | η > 0,66 en el pico de la zona 1 | info |
| 10 | `rule_load_displacement` | kt/k0 < 0,05 / < 0,9 / > 1,1 / resto | critical / warning / info / ok |
| 11 | `rule_data_warnings` | unidades supuestas | info |
| | | tensiones nodales | info (promediado) |

### Justificación de los umbrales

- **1,2·n_req** para *revisar*: un margen inferior al 20 % suele quedar dentro de la incertidumbre de cargas, propiedades y discretización.
- **1 % de puntos por encima de Sy**: separa la plastificación local, que puede ser admisible o deberse a una singularidad, de la plastificación extendida. Es un umbral práctico y se puede ajustar.
- **Caída a vecinos > 30 %**: entre nodos adyacentes, con una malla adecuada, la variación en la zona crítica suele ser pequeña. Una caída del 30 % indica que el gradiente no está resuelto.
- **u > 1 % de la dimensión**: regla práctica para plantearse la no linealidad geométrica. No es normativa.
- **Equilibrio 1 %**: tolerancia para errores de redondeo y de exportación. Un desequilibrio mayor indica un error de modelado o de exportación.
- **kt/k0**: umbrales de clasificación orientativos.

Todos los umbrales son constantes en el código de cada regla y están pensados para modificarse.

## Cómo añadir una regla

```python
from fea_results.conclusions import Finding, rule

@rule
def rule_mi_criterio(rep):
    d = rep.governing.data
    if "temperature" in d and d["temperature"].max() > 200:
        return [Finding("warning", "Material", "Temperatura elevada",
                        f"T máx = {d['temperature'].max():.0f} °C",
                        "Use propiedades del material a temperatura (Sy(T), E(T)).")]
    return []
```

El decorador `@rule` registra la función en `RULES`. Basta con importar el módulo que la define antes de llamar a `analyze`.

## Limitaciones

- Las reglas no conocen la geometría (radios reales, soldaduras, contactos), ni la normativa del sector, ni el origen de las cargas.
- Un «OK» significa que se superan las comprobaciones **implementadas**, no que el diseño sea válido.
