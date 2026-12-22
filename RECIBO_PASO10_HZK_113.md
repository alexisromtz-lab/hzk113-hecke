# Recibo — Paso 10: ley de dos caracteres, estrato C4 y complejo de incidencia (H_ZK_113)

Fecha: 2026-12-21
Todo en `scratchpad/`. Script final: `hzk113_paso10_final.py` (Python puro,
`int`/`Fraction`, sin dependencias). Salida: `salida_paso10_final.txt`.
Tercer lector independiente: `verifica_sympy_paso10.py` (sympy.galois_group),
salida `salida_verifica_sympy_paso10.txt`.
Los archivos y hashes de Paso 5–9 quedan intactos; solo se añaden líneas nuevas
a `SHA256SUMS.txt` (verificadas con `sha256sum -c`).

## 0. Resultado en una línea

Los cuárticos autorecíprocos de la familia no se clasifican por la paridad
`c1=0` sino por **dos caracteres cuadráticos**:

```
delta = a^2 - 4c,          N = (c+20)^2 - 20 a^2 = (Y_1^2-20)(Y_2^2-20)
disc(P) = 25 * N * delta^2
[N] = 1        -> Gal = V4
[N] = [delta]  -> Gal = C4      (estrato nuevo, no visto en Paso 6–9)
resto          -> Gal = D4
```

donde `[.]` es la clase en `Q*/Q*^2` **con signo**. `[N]` es exactamente el
campo cuadrático que el Paso 9 leyó empíricamente como "discriminante y
resolvente comparten campo": `Q(sqrt(N))`.

## 1. La ley y su verificación

### 1.1 Convención

El polinomio del corpus se escribe ascendente, `P(T)=c0+c1T+c2T^2+c3T^3+c4T^4`,
con `c4=25c0`, `c3=5c1`. Para `c0=1`, el recíproco mónico es

```
P(T) = T^4 + a T^3 + (c+10) T^2 + 5a T + 25,     a=c1, c=c2-10,
```

que tiene el mismo cuerpo de escisión (y el mismo discriminante) que el
polinomio ascendente del corpus. Escribimos `P(T)=T^2 g(T+5/T)` con
`g(Y)=Y^2+aY+c`.

### 1.2 Teorema (dos caracteres)

Sea `P` irreducible, `delta=a^2-4c>0` no cuadrado. Sean `Y_1,Y_2` las raíces
de `g`, `D_i=Y_i^2-20 in Q(sqrt(delta))` y `N=D_1D_2`. Entonces:

1. `disc(P)=25 N delta^2`.
2. El cuerpo de escisión es `K=Q(sqrt(delta), sqrt(D_1), sqrt(N))`
   (porque `sqrt(D_2)=sqrt(N)/sqrt(D_1)`), y `Gal(P) <= D4=C2 wr S2`.
3. `Gal(P)=V4` si `N in Q^2`; `Gal(P)=C4` si `[N]=[delta]!=1`;
   `Gal(P)=D4` en el resto.

**Prueba (esquema).** Las raíces son `T_{i,±}=(Y_i ± sqrt(D_i))/2`. La acción
sobre los dos pares `{T_{1,±}}, {T_{2,±}}` da `Gal -> S2`; el núcleo actúa por
signos sobre `sqrt(D_1)`, así que es un 2-grupo elemental. Si `N` es cuadrado,
`sqrt(D_2)=sqrt(N)/sqrt(D_1)` y la conjugación manda `sqrt(D_1)` a
`±sqrt(D_2)=±sqrt(D_1)`: todos los elementos son involuciones, `Gal=V4`.
Si `[N]=[delta]!=1`, `sqrt(N)=r sqrt(delta) in Q(sqrt(delta))`, luego
`K=Q(sqrt(delta),sqrt(D_1))` tiene grado 4 y el automorfismo no trivial de
`Q(sqrt(delta))` manda `sqrt(D_1)` a `±r sqrt(delta)/sqrt(D_1) != ±sqrt(D_1)`;
el grupo es cíclico `C4`. En el resto `[K:Q]=8`, y el único subgrupo
transitivo de `S4` de orden 8 contenido en `D4` es `D4`. `q.e.d.`

**Caso `delta` cuadrado.** `g` se escinde sobre `Q` y `P` es producto de dos
cuadráticas; `Gal <= (Z/2)^2`. La familia de Paso 6–9 no visita ese caso
(los cinco tienen `delta` no cuadrado).

### 1.3 Tabla de los cinco cuárticos

| Etiqueta | `P` (asc) | `a` | `c` | `delta` | `[delta]` | `N` | `[N]` | tipo | mod `q<=100` |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| Q1 | `[1,0,4,0,25]` | 0 | -6 | 24 | 6 | 196 | 1 | **V4** | 0/21 irr; `{2^2:18, 1^4:3}` |
| Q2 | `[1,-4,12,-20,25]` | -4 | 2 | 8 | 2 | 164 | 41 | **D4** | 7/22 irr; `{4:7,1^2*2:7,1^4:3,2^2:5}` |
| Q3 | `[1,0,2,0,25]` | 0 | -8 | 32 | 2 | 144 | 1 | **V4** | 0/22 irr; `{1^4:5,2^2:17}` |
| Q4 | `[1,-1,0,-5,25]` | -1 | -10 | 41 | 41 | 80 | 5 | **D4** | 8/22 irr; `{4:8,2^2:8,1^2*2:5,1^4:1}` |
| Q5 | `[1,-2,5,-10,25]` | -2 | -5 | 24 | 6 | 145 | 145 | **D4** | 9/21 irr; `{4:9,2^2:4,1^2*2:4,1^4:4}` |

Verificaciones exactas en la salida:
- `disc(P)=25 N delta^2` en los cinco (coincide con el discriminante entero del
  Paso 9).
- La firma local mod `q<=100` es la esperada: V4 solo `1^4`/`2^2` y **0**
  irreducibles; D4 incluye `4` y `1^2*2`.
- Q1 y Q5 comparten `delta=24` (mismo `Q(sqrt(6))`) pero difieren en `[N]`:
  `[N]=1` (Q1, V4) frente a `[N]=145` (Q5, D4). El campo del discriminante no
  decide el tipo; el segundo carácter sí.
- `a=0 => N=(c+20)^2`, siempre cuadrado. La implicación `c1=0 => V4` es
  correcta, pero su recíproca no: hay V4 con `a!=0`.

### 1.4 Verificación independiente (tercer lector)

`verifica_sympy_paso10.py` calcula `sympy.galois_group` para todos los
cuárticos irreducibles con `a in [-10,10]`, `c in [-15,15]`:

```
total: 557
pares (prediccion, real): {('D4','D4'): 512, ('V4','V4'): 43, ('C4','C4'): 2}
discrepancias: 0
casos C4 reales: [(-5,5,5,125), (5,5,5,125)]
VEREDICTO: OK
```

La ley no es una lectura post-hoc de la muestra: acierta los 557 casos y
**predice** los dos casos C4 de la ventana, que el corpus no había visto.

## 2. El estrato C4 (nuevo)

La ley predice un tercer tipo, `C4`, cuando `[N]=[delta]!=1`. Los primeros
ejemplos certificados son `a=±5, c=5`:

```
P = [1, ±5, 15, ±25, 25],  delta=5, N=125, [delta]=[N]=5
Gal = C4  (sympy: grupo cíclico de orden 4)
mod q<=200: 25/45 irreducibles | {4:25, 1^4:10, 2^2:10}
```

La firma local distingue los tres tipos sin ambigüedad:

| tipo | `1^4` | `2^2` | `4` | `1^2*2` |
| --- | --- | --- | --- | --- |
| V4 | sí | sí | no | no |
| C4 | sí | sí | **sí** | **no** |
| D4 | sí | sí | sí | **sí** |

Por tanto el lector local es: `1^2*2` presente ⇔ D4; si no, `4` presente ⇔ C4;
si no, V4. Esto es un criterio de decisión sobre la factorización mod `q`, no
una estadística.

## 3. Corrección al Paso 9: la paridad es una proyección binaria

El Paso 9 clasificó con `c1=0 => V4`, `c1!=0 => D4`. La segunda implicación es
falsa. La regla de paridad colapsa tres tipos en dos y produce **falsos verdes
unidireccionales** (nunca falsos V4, pero sí D4 falsos):

```
(tipo real, prediccion por paridad) -> conteo
  ('D4','D4'): 840
  ('V4','V4'): 34
  ('V4','D4'): 18      <- V4 con a!=0 leidos como D4
  ('C4','D4'): 2       <- todo el estrato C4 leido como D4
```

En la ventana contada, la proyección de paridad acierta 874/894 y falla 20
(2.2%), pero falla **sistemáticamente** en el estrato C4 y en los V4 con
`a!=0`. Esta es exactamente la patología de `investigacion-funtores-frontera`
§3: una proyección binaria que ve una mitad de la obstrucción y declara verde
la otra. El refinamiento correcto es el par `([delta],[N])`, no la paridad.

## 4. Diccionario Y: todo factor es `T^d g(T+5/T)`

La misma sustitución que define los cuárticos vale para todos los factores del
corpus. La Sección 5 de la salida calcula `g` por interpolación exacta:

| grado | `g(Y)` | lectura |
| --- | --- | --- |
| 2 (elíptica) | `Y+2`, `Y`, `Y-2`, `Y+4`, `Y+1`, `Y-4` | traza `-2,0,2,-4,-1,4`; carácter `a_E^2-20` |
| 4 (cuártica) | `Y^2-6`, `Y^2-4Y+2`, `Y^2-8`, `Y^2-Y-10`, `Y^2-2Y-5`, `Y^2-12` | ley de dos caracteres |
| 6 (séxtica) | `Y^3-2Y^2-14Y+18`, `Y^3+Y^2-12Y-4`, `Y^3-16Y-8` | tres caracteres `sqrt(Y_i^2-20)` |
| 8 (óctica) | `Y^4-3Y^3-12Y^2+24Y+28`, `Y^4-4Y^3-11Y^2+36Y+28` | cuatro caracteres |
| 10 (décima) | `Y^5-3Y^4-23Y^3+55Y^2+118Y-144` | la `R` del Paso 6 |

El diccionario reduce el problema de factorización a dos pasos finitos:
(1) factorizar `g` sobre `Q` (grado `d`), y (2) calcular los caracteres
cuadráticos `sqrt(Y_i^2-20)`. Para `d=1` queda un carácter (cuerpo CM de la
elíptica); para `d=2`, dos (V4/C4/D4); para `d=3,4`, el grupo es un subgrupo
de `(Z/2)^d semidirecto S_d` y la clasificación se hace por el cuerpo de
escisión de `g` y la forma normica `prod_i (Y_i^2-20)`.

## 5. Complejo de incidencia de factores entre estratos

Se construyó la matriz de incidencia (13 miembros × 18 factores) con las
factorizaciones exactas de Paso 6–9:

- **4 componentes conexas**:
  - C1: `paso5_final` (décima irreducible);
  - C2: `c_ciclo` (Q4 + séxtica);
  - C3: `b_arbol`, `base`, `B` (`[1,1,5]` + óctica);
  - C4: la componente grande, 13 factores, que conecta `falsadorB_v2`,
    `a_disjuntas`, `a_encadenadas`, `d_1cruzado`, `A`, `C`, `U`, `V` mediante
    los factores atómicos `[1,2,5]`, `[1,4,5]`, `[1,0,5]`, Q3 y Q5.
- **Rango 10**, nulidad por filas **3**, nulidad por columnas **8**.
- Las tres relaciones entre miembros son exactamente las aristas planas:
  `b_arbol=base=B` (2 relaciones) y `U=V` (1). No hay una relación lineal
  oculta entre factorizaciones distintas: los colapsos de isogenia son las
  igualdades visibles de `P_1`, no una estructura lineal mayor.
- Factores compartidos por ≥2 miembros: `[1,-2,5]`, `[1,1,5]`, `[1,2,5]`,
  `[1,4,5]`, `[1,0,5]`, Q5, Q3 y la óctica base.

Lectura: el objeto global no es cada `P_1`, sino el complejo de incidencia. La
componente grande muestra que los estratos de 1 cruce, 2 cruces, árbol parcial
y la rejilla `q03 × q02` comparten un núcleo de factores atómicos. `A` y `C`
comparten `[1,2,5]` y `P_E`, pero el bloque 8 difiere (`8` en A, `2+6` en C):
la diferencia es de refinamiento, no de factor atómico.

## 6. Conexiones con las otras ramas del corpus

1. **`investigacion-reticulos-exactos` (retículos de divisores).**
   La sustitución `T -> 5/T` es un operador de cierre; `P` es el "pullback" de
   `g` por ese cierre. Los bloques `2s_j` son las componentes del retículo de
   signos; `[N]` es la medida de torsión (la clase cuadrática) del bloque. La
   ley de dos caracteres es el análogo exacto de `|gamma(S)|=1+sum_{m in ↓S} phi(m)`:
   un objeto global se descompone en la medida de su cierre, no en la
   proyección escalar.
2. **`investigacion-funtores-frontera` (objeto de obstrucción).**
   La proyección de paridad `c1=0` es una proyección binaria que colapsa
   `V4/C4/D4` en dos y produce falsos verdes; el refinamiento correcto separa
   `O_dom` (`[delta]`) y `O_val` (`[N]`). Es el mismo teorema de partición
   exacta y completitud, aplicado a tipos de Galois.
3. **HZK_114 (barcode de torsión).**
   La clase cuadrática `[N]` es el análogo del exponente `a_i` de torsión; los
   tres tipos `V4/C4/D4` son las "páginas" de la filtración. La ley
   `disc=25N delta^2` es la versión aritmética de `k(r)=b r+sum min(a_i,r)`:
   un invariante global que se lee por truncación en bloques elementales.
4. **`invariantes-topologicos-grafos` / `investigacion-hipergrafos-ci`.**
   El complejo de incidencia de factores es un hipergrafo; su rango (10),
   nulidad (3) y componentes (4) son los invariantes topológicos del corpus de
   factorizaciones. Las aristas planas son los "deficit" nulos; el refinamiento
   `8 -> 2+6` es un ciclo no trivial.
5. **Metodología común.** Los cinco comparten el mismo esqueleto epistémico:
   objeto finito + acción de grupo/retículo + función de rango + proyección +
   obstrucción exacta + dos lectores independientes + horizonte declarado. La
   HZK_113 no necesitaba más puntos; necesitaba el segundo carácter.

## 7. Paso 11 propuesto (con falsadores)

1. **Buscar un miembro C4 en la familia de curvas**, no solo en el espacio de
   cuárticos: variar los 30 parámetros de las tres cuádricas (o los soportes de
   la rejilla) y factorizar `P_1`; predecir `C4` por `[N]=[delta]!=1` antes de
   contar. Falsador: un cuártico con `[N]=[delta]!=1` que muestre `1^2*2` mod
   `q`, o uno con `[N]!=[delta]` que no lo muestre.
2. **Clasificar las séxticas y ócticas** por el cuerpo de escisión de `g` y la
   forma normica `prod_i (Y_i^2-20)`; construir la tabla de tipos para `d=3,4`
   y verificar con `sympy.galois_group` (grupos `<= (Z/2)^d semidirecto S_d`).
3. **Completar el complejo de incidencia** con todos los estratos de Paso 5–9
   (incluidos los representantes de 0, 1, 2, 3, 4 cruces) y calcular su
   homología/cycle rank; contrastar con `invariantes-topologicos-grafos`.
4. **Probar la conjetura de conservación**: el número de tipos de Galois
   realizados en una componente del complejo es igual a la medida del cierre
   de sus caracteres; el "exceso" es el refinamiento no realizado.

## 8. Archivos nuevos sellados

- `hzk113_paso10_final.py`
- `salida_paso10_final.txt`
- `verifica_sympy_paso10.py`
- `salida_verifica_sympy_paso10.txt`
- `RECIBO_PASO10_HZK_113.md`
