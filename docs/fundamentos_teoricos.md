# Fundamentos teóricos

Este documento resume las fórmulas y métodos implementados, con sus hipótesis y referencias. La notación usa tensiones en MPa y longitudes en mm.

## 1. Tensiones equivalentes (`analysis/derived.py`)

- **Von Mises** (energía de distorsión):
  σ_vm = √{½[(σxx−σyy)² + (σyy−σzz)² + (σzz−σxx)²] + 3(τxy² + τyz² + τxz²)}
- **Tensiones principales**: autovalores del tensor simétrico, ordenados σ1 ≥ σ2 ≥ σ3.
- **Tresca** (intensidad de tensión): σ_T = σ1 − σ3.
- **Hidrostática**: σ_h = (σ1 + σ2 + σ3)/3.
- **Triaxialidad**: η = σ_h/σ_vm. Tracción uniaxial: 1/3. Cortante puro: 0. Entallas profundas y secciones gruesas: > 2/3.

Si solo existen `sxx, syy, sxy`, se asume **tensión plana** (σzz = τyz = τxz = 0).

## 2. Estadística y excedencia (`analysis/statistics.py`)

- Percentiles P50, P90, P95, P99 y P99,9, y cociente **máx/P99**: un valor > 1,5 indica un máximo muy localizado.
- **Curva de excedencia**: para cada nivel σ, el porcentaje de puntos con valor ≥ σ. Si existe la columna `volume`, se pondera por volumen.

> Con tensiones nodales, el % de nodos **no** es un % de volumen: las mallas refinadas concentran nodos en las zonas de interés, lo que sobrerrepresenta los picos.

## 3. Coeficientes de seguridad (`analysis/safety.py`)

| Criterio | Tipo | Coeficiente de seguridad n |
|---|---|---|
| von Mises | dúctil | Sy/σ_vm |
| Tresca | dúctil | Sy/(σ1 − σ3) |
| Rankine | frágil | min(Sut/σ1 si σ1 > 0; Suc/\|σ3\| si σ3 < 0) |
| Coulomb-Mohr | frágil | σ3 ≥ 0: Sut/σ1 · σ1 ≥ 0 ≥ σ3: 1/n = σ1/Sut − σ3/Suc · σ1 ≤ 0: −Suc/σ3 |

- También se calcula el coeficiente frente a rotura (Sut) con el mismo criterio.
- **Margen de seguridad**: MS = n/n_req − 1 (MS ≥ 0 ⇒ cumple).
- **Estado**: *crítico* si n < n_req; *revisar* si n_req ≤ n < 1,2·n_req; *ok* en otro caso.

Referencia: Budynas & Nisbett, *Shigley's Mechanical Engineering Design*, cap. 5.

> En un análisis **elástico lineal**, un σ_vm > Sy no representa la tensión real (el material habría plastificado). Por eso el motor de conclusiones separa «no cumple el CS» de «análisis lineal fuera de rango».

## 4. Zonas críticas y singularidades (`analysis/hotspots.py`)

Algoritmo:

1. Se seleccionan los puntos por encima del percentil 99 (configurable).
2. Se agrupan con un árbol k-d: dos puntos pertenecen a la misma zona si están a menos de 3·h̄, siendo h̄ la mediana de la distancia al vecino más próximo en todo el modelo. Cada componente conexa es una zona.
3. Para el pico de cada zona, con sus k = 8 vecinos más próximos (de todo el modelo):
   - **Caída a vecinos**: 1 − σ̄_vec/σ_pico.
   - **Gradiente relativo** χ* ≈ (σ_pico − σ̄_vec)/(σ_pico · d̄), en 1/mm. Es la magnitud que usa la directriz FKM para el factor de soporte; aquí es solo una estimación.
   - **Junto a apoyo**: distancia al nodo con reacción no nula más cercano ≤ 2·d̄.
   - **Aislada**: zona con ≤ 2 puntos.
4. La zona es **sospechosa** si está junto a un apoyo, o si está aislada y la caída es > 30 %.

Por qué: en la teoría de la elasticidad, las esquinas vivas entrantes, las cargas y apoyos puntuales y las restricciones rígidas de nodos producen tensiones **teóricamente infinitas**. El MEF da un valor finito que crece al refinar la malla, así que ese valor no es un resultado físico. Los indicadores anteriores señalan dónde puede ocurrir esto, pero **la confirmación es la convergencia** (§5).

> En sólidos 3D, parte de la caída hacia el interior es física (gradiente normal a la superficie). Interpreta la caída con criterio y úsala para priorizar dónde refinar la malla.

## 5. Convergencia de malla (`analysis/convergence.py`)

Procedimiento de Celik et al. (2008), recomendado por ASME V&V 20:

Con las mallas 1 (fina), 2 y 3 (gruesa), h1 < h2 < h3:

- r21 = h2/h1, r32 = h3/h2; ε21 = φ2 − φ1, ε32 = φ3 − φ2; s = sign(ε32/ε21)
- Orden observado (iteración de punto fijo):
  p = |ln|ε32/ε21| + q(p)| / ln r21, con q(p) = ln[(r21^p − s)/(r32^p − s)]
- Valor extrapolado (Richardson): φ_ext = (r21^p·φ1 − φ2)/(r21^p − 1)
- Error aproximado: e_a = |(φ1 − φ2)/φ1|
- **GCI_fina** = 1,25·e_a/(r21^p − 1) (factor de seguridad 1,25 para 3 mallas)
- Rango asintótico: GCI32/(r21^p·GCI21) ≈ 1

Diagnósticos:

| Estado | Condición | Interpretación |
|---|---|---|
| `converged` | GCI ≤ tolerancia (5 %) | Resultado independiente de la malla dentro de la tolerancia |
| `not_converged` | GCI > tolerancia | Refinar la malla |
| `oscillatory` | s < 0 | El GCI no es fiable: añadir una malla |
| `diverging` | s > 0 y \|ε21\| ≥ \|ε32\| | El valor no se estabiliza: **singularidad** |
| `insufficient` | 2 mallas | Solo se da la variación relativa |

Además se avisa si p < 0,5 o p > 4 (fuera del rango asintótico). Para elementos lineales se espera p ≈ 2 en desplazamientos y algo menos en tensiones.

Tamaño de elemento: si no se indica, h = N^(−1/d), donde N es el número de nodos y d la dimensión. Solo importan los cocientes r21 y r32. Se recomienda r ≥ 1,3 entre mallas sucesivas.

Referencia: I. B. Celik, U. Ghia, P. J. Roache, C. J. Freitas, H. Coleman, P. E. Raad, «Procedure for Estimation and Reporting of Uncertainty Due to Discretization in CFD Applications», *J. Fluids Eng.* 130(7), 078001, 2008.

## 6. Linealización de tensiones (`analysis/linearization.py`)

Método de integración de tensiones de ASME BPVC Sec. VIII Div. 2, Anexo 5-A, a lo largo de una SCL de longitud t (x = 0 en un extremo):

- **Membrana**: σ_m,ij = (1/t)·∫₀ᵗ σ_ij dx
- **Flexión** (en las superficies): σ_b,ij = (6/t²)·∫₀ᵗ σ_ij·(t/2 − x) dx, positiva en x = 0 y negativa en x = t
- **Pico**: σ_F = σ_total − [σ_m + σ_b·(1 − 2x/t)]
- Las equivalentes (Pm, Pm+Pb) se calculan con von Mises sobre el **tensor** linealizado, no sobre las equivalentes.
- Integración: regla de Simpson compuesta (exacta para polinomios de hasta grado 3; admite paso no uniforme).

Comprobaciones (análisis elástico, Parte 5):

| Categoría | Límite |
|---|---|
| Pm | S |
| PL + Pb | 1,5·S |
| PL + Pb + Q (rango) | S_PS ≈ 3·S |

> **La clasificación primaria/secundaria es responsabilidad del ingeniero.** La herramienta compara el mismo valor linealizado con los tres límites. Solo es correcto para PL+Pb si la carga es primaria, y para PL+Pb+Q si el resultado es un **rango** de tensiones.
>
> El Anexo 5-A indica calcular la flexión solo para las componentes normales en dirección circunferencial y meridional (en ejes locales de la SCL). Usa `no_bending` para excluir la componente normal a la SCL y los cortantes cuando proceda.

Validación: en un cilindro de pared gruesa (Lamé), la membrana circunferencial es p·ri/t (test automático).

## 7. Análisis multipaso (`analysis/steps.py`)

- **Resumen por paso**: máximo, mínimo y media de cada campo.
- **Paso determinante**: aquel en el que el campo evaluado alcanza su máximo. El resto del análisis (CS, zonas críticas) se hace sobre ese paso.
- **Reacciones**: ΣRx, ΣRy, ΣRz por paso.
- **Equilibrio**: F_aplicada + ΣR = 0. Se da por correcto con un error ≤ 1 %.
- **Carga-desplazamiento**: carga = |ΣR| por paso (o valores dados) y desplazamiento = máximo |u| (o el de un nodo).
  - Rigidez inicial k0 = pendiente del primer tramo; rigidez tangente final kt = pendiente del último tramo.
  - kt/k0 < 0,05: carga límite (colapso o inestabilidad). < 0,9: ablandamiento. > 1,1: rigidización. En otro caso: lineal.

## 8. Fatiga (`analysis/fatigue.py`)

Enfoque S-N de alto número de ciclos con tensión equivalente con signo:

- σ_eq,s = σ_vm·sign(σ_p), siendo σ_p la principal de mayor valor absoluto (σ1 o σ3).
- σ_a = |σ_max − σ_min|/2 ; σ_m = (σ_max + σ_min)/2.

| Criterio | Expresión |
|---|---|
| Goodman modificado | 1/n = σa/Se + σm/Sut |
| Gerber | n = ½(Sut/σm)²(σa/Se)[−1 + √(1 + (2σm·Se/(Sut·σa))²)] |
| Soderberg | 1/n = σa/Se + σm/Sy |
| ASME elíptico | 1/n² = (σa/Se)² + (σm/Sy)² |

- Con σm < 0 se toma n = Se/σa (conservador).
- Si no se indica Se, se estima Se' = 0,5·Sut (≤ 700 MPa, aceros) **sin factores de Marin**, y se avisa. Para diseño, calcula Se = ka·kb·kc·kd·ke·kf·Se' (Shigley, cap. 6).
- Hipótesis: carga proporcional. No es válido para cargas no proporcionales (se necesitan métodos de plano crítico), soldaduras (IIW / EN 1993-1-9) ni fatiga de bajo número de ciclos.

## 9. Validez del análisis lineal

| Síntoma | Criterio | Acción |
|---|---|---|
| Plastificación | σ_vm,máx > Sy | Análisis elastoplástico, o justificar plastificación local (singularidad o redistribución) |
| Grandes desplazamientos | u_máx > 1 % de la diagonal de la caja envolvente | Activar la no linealidad geométrica (NLGEOM) y comparar |
| Compresión dominante | \|σ3,mín\| > 1,5·σ1,máx | Análisis de pandeo (autovalores) y, si procede, no lineal con imperfecciones |

El umbral del 1 % es una regla práctica, no normativa. En elementos esbeltos (láminas, vigas), los efectos geométricos pueden importar antes.

## Referencias

1. Budynas, R. G., Nisbett, J. K. *Shigley's Mechanical Engineering Design*. McGraw-Hill.
2. Celik, I. B. et al. (2008). *J. Fluids Eng.* 130(7), 078001.
3. ASME BPVC Section VIII, Division 2, Part 5 y Annex 5-A.
4. ASME V&V 20, *Standard for Verification and Validation in Computational Fluid Dynamics and Heat Transfer*.
5. FKM-Richtlinie, *Rechnerischer Festigkeitsnachweis für Maschinenbauteile* (gradiente relativo y factor de soporte).
6. Kirsch, G. (1898). Solución de la placa infinita con agujero circular, usada en los tests.
7. Sinclair, G. B. (2004). «Stress singularities in classical elasticity». *Applied Mechanics Reviews* 57(4-5).
