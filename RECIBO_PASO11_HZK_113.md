# Recibo — Paso 11: barrido de coeficientes, C4/Pell, W(C_d) e incidencia extendida (H_ZK_113)

Fecha: 2026-12-21
Todo en `scratchpad/`. Script principal: `hzk113_paso11_final.py`
(Python puro para el barrido y la estructura; SymPy solo como tercer lector
para `Gal(g)` de grado 3 y 4). Salida unificada: `salida_paso11_final.txt`.
Filtro de lisitud: `post_sweep_paso11.py` → `sweep_paso11_smooth.jsonl`.
Tercer lector: `verifica_sympy_paso11.py` → `salida_verifica_sympy_paso11.txt`.
Los 41 hashes previos quedan intactos; se añaden líneas nuevas a
`SHA256SUMS.txt` (verificadas con `sha256sum -c`).

## 0. Resultado en una línea

Barrido de 42 variaciones de coeficientes: **35 curvas lisas**, sin `C4` en la
familia de curvas, pero con un **patrón nuevo `8 → 2+2+4`** (cuártico `D4`) y
**excepciones no genéricas** en los factores de grado 6 y 8. En el espacio de
cuárticos, el estrato `C4` sí existe y **no está confinado a `p=5`**: aparecen
clases `5`, `29` y `41`. La nulidad por filas del complejo de incidencia sigue
siendo **3** (solo aristas planas) incluso con 26 `P_1` nuevos.

## 1. Barrido de coeficientes de las tres cuádricas (Sección A)

Método: se parte del árbol base `P6.CASES[2]` (grafo `(4,1)`, x4 aislada),
se varía **un coeficiente no nulo** a cada uno de los otros valores de `F_5^*`,
preservando el soporte y el grafo. 14 posiciones no nulas × 3 alternativas =
**42 candidatos**. Para cada uno: conteos sobre `F_{5^r}`, `r=1..5`;
reconstrucción exacta de `P_1`; factorización exacta vía `R(Y)`; ley de dos
caracteres; firma local mod `q<=100`; y **certificado de lisitud de Buchberger**
(`verify_smooth_closure`).

### 1.1 Filtro de lisitud

| clase | registros | patrones |
| --- | --- | --- |
| lisos | **35** | `[2,8]`: 31, `[2,2,6]`: 3, `[2,2,2,4]`: 1 |
| no lisos | 7 | `[10]`: 6, `[2,8]`: 1 |

Los seis `[10]` y el `[2,8]` no liso **fallan Buchberger** (`no pure power`).
Son artefactos de curvas singulares: el conteo y la ecuación funcional pueden
producir un grado 10, pero la curva no es lisa. **Lección metodológica:** no
aceptar un `P_1` sin certificado de lisitud; el barrido lo confirma.

### 1.2 Patrones lisos nuevos

| posición | cambio | grados | factores |
| --- | --- | --- | --- |
| 22 (`c33`) | 4→2 | `[2,2,6]` | `[1,-2,5]`, `[1,0,5]`, séxtica `[1,2,-1,-8,-5,50,125]` |
| 23 (`c44`) | 2→3 | `[2,2,6]` | `[1,1,5]`, `[1,3,5]`, séxtica `[1,2,3,12,15,50,125]` |
| 20 (`c11`) | 3→4 | `[2,2,6]` | `[1,1,5]`, `[1,4,5]`, séxtica `[1,-3,9,-18,45,-75,125]` |
| 22 (`c33`) | 4→3 | **`[2,2,2,4]`** | `[1,1,5]`, `[1,2,5]`, `[1,4,5]`, cuártico `[1,-1,6,-5,25]` |

El caso `[2,2,2,4]` es la primera descomposición lisa del bloque 8 en **tres**
piezas: `8 → 2+2+4` (dos elípticas y una superficie abeliana). El cuártico
nuevo `[1,-1,6,-5,25]` tiene

```
a=-1, c=-4, delta=17, N=236=4*59, [delta]=17, [N]=59  ->  D4
firma mod q<=100: {4:8, 2^2:7, 1^2*2:3, 1^4:3}  ->  OK
```

No refuta la ley: la confirma en un cuártico nuevo. El coeficiente `c33`
(diagonal de Q3) es la **perilla de control** del refinamiento: `c33: 4→2` da
`8→2+6`, `c33: 4→3` da `8→2+2+4`. Esto abre una dirección experimental
concreta: el bloque 8 se parte según la diagonal de Q3, no según una simetría
monomial.

### 1.3 Colapsos y estabilidad

- 35 curvas lisas → **27 `P_1` distintos**.
- 5 grupos de `P_1` repetidos (direcciones planas del espacio de coeficientes):
  `{(15,4,2),(19,4,2),(15,4,3)}`, `{(15,4,1),(18,4,1),(9,1,4)}`,
  `{(6,3,4),(7,2,4)}`, `{(9,1,2),(9,1,3)}`,
  `{(18,4,2),(20,3,2),(18,4,3)}`.
- **0 `C4`** en la familia de curvas y **0 refutaciones** de firma.
- El barrido no alcanzó el estrato `C4`: los coeficientes de las cuádricas
  inducen cuárticos concretos; para llegar a `C4` hay que **elegir** el
  cuártico objetivo y resolver el sistema, no muestrear al azar.

## 2. Estrato C4 y estructura de Pell (Sección B)

Censo exacto en el espacio de cuárticos, `a,c in [-200,200]`, con certificado
de irreducibilidad:

```
18 casos C4
clases: 5 -> 12,  29 -> 4,  41 -> 2
divisibles por 5: 12
coprimas con 5:    6
```

Ejemplos:

| `a` | `c` | `delta` | `N` | `[N]=[delta]` | certificado |
| --- | --- | --- | --- | --- | --- |
| -5 | 5 | 5 | 125 | 5 | mod 2 |
| 20 | 80 | 80 | 2000 | 5 | mod 3 |
| -15 | 49 | 29 | 261 | 29 | mod 2 |
| -30 | 184 | 164 | 23616 | 41 | mod 7 |
| -35 | 155 | 605 | 6125 | 5 | mod 2 |

La rama minimal `[N]=5` es una **ecuación de Pell**. Para `s=5`, `N=25 delta`:

```
(c+20)^2 - 20 a^2 = 25(a^2 - 4c)
=> c^2 + 140 c + 400 - 45 a^2 = 0
=> (c+70)^2 = 45(100+a^2)
=> a^2 - 5 m^2 = -100       (c+70 = 15 m)
```

Soluciones: `(a,c)=(±5,5),(±20,80),(±5,-145),...`, todas con clase `5`. Pero
el estrato **no está confinado a 5**: las clases `29` y `41` son coprimas con
5 y también son `C4` (confirmadas con `sympy.galois_group`). La intuición de
`p=5` era correcta para la **rama mínima**, no para todo el estrato.

## 3. Clasificación en `W(C_d)` (Sección C)

Se aplicó el diccionario `P(T)=T^d g(T+5/T)` a todos los factores de grado 6
y 8 del corpus **y del barrido liso**. Para cada `g` se calculó `Gal(g)`
(SymPy como tercer lector, grado 3/4), el perfil de ciclos mod `q<=100`, y se
buscó el subgrupo mínimo de la forma `Gal(g) ⋉ V` (V subespacio invariante de
`(Z/2)^d`) que contiene el perfil observado.

| grado | `Gal(g)` | subgrupo mínimo | orden | n.º de `g` |
| --- | --- | --- | --- | --- |
| 6 | S3 (6) | `full` = W(C_3) | **48** | 5 |
| 6 | S3 (6) | `<1>` (signo global) | **12** | 1 |
| 8 | S4 (24) | `full` = W(C_4) | **384** | 21 |
| 8 | S4 (24) | `<1>` (signo global) | **48** | 2 |

Lectura:

- La mayoría de los factores de grado alto son **genéricos**: W(C_3)=48 y
  W(C_4)=384. Esto confirma que el refinamiento `2+6`/`4+4` no viene de una
  simetría pequeña del factor de grado alto.
- Pero **no todos** son genéricos. Hay **1/6** séxticas de orden 12 y **2/23**
  ócticas de orden 48. Son estratos excepcionales reales, encontrados al variar
  coeficientes, no visibles en el corpus base.
- Las dos ócticas excepcionales tienen forma nórmica
  `Res(g, Y^2-20) = 4096 = 64^2` (**cuadrado**). Las 21 genéricas tienen norma
  no cuadrada. La séxtica excepcional tiene norma `-256` (no cuadrada en Q),
  así que el criterio simple "norma cuadrada" **no** la explica: su subgrupo
  exacto de orden 12 (¿`S3×C2` o `C3⋉sum0`?) queda abierto para el Paso 12.
- Conjetura: el signo global `U` (el elemento `<1>` de W(C_d)) está en el grupo
  exactamente cuando la forma nórmica es un cuadrado en el cuerpo de escisión
  de `g`. Para las ócticas se cumple (norma 4096); para la séxtica hay que
  afinar la clase de `-256` en el cuerpo de escisión.

## 4. Complejo de incidencia extendido (Sección D)

| conjunto | miembros | factores | rango | nulidad filas | nulidad columnas | componentes |
| --- | --- | --- | --- | --- | --- | --- |
| Base Paso 10 | 13 | 18 | 10 | **3** | 8 | 4 |
| + barrido liso | 39 | 46 | 36 | **3** | 10 | 5 |

La **nulidad por filas sigue siendo 3** al añadir 26 `P_1` nuevos. Las tres
relaciones son exactamente las aristas planas: `b_arbol=base=B` (2) y `U=V`
(1). No aparece ninguna relación lineal nueva no trivial: los 26 `P_1` nuevos
son direcciones independientes. La nulidad por columnas sube de 8 a 10, pero
eso es una relación entre factores, no entre miembros.

Componentes nuevas: `sweep_12` (aislada), `sweep_4/sweep_9` (comparten la
elíptica `[1,-3,5]`), y la componente grande (34 miembros, 38 factores) que
absorbe la mayoría de los estratos. El complejo crece, pero su espacio de
relaciones entre miembros **no**.

## 5. Proyecciones de mayor dimensión y mapa de expansión

### 5.1 Escalera de dimensión `d`

| `d` | grado del factor | grupo máximo | orden | estado |
| --- | --- | --- | --- | --- |
| 1 | 2 | W(C_1) | 2 | elíptica, un carácter `a_E^2-20`, cuerpo CM |
| 2 | 4 | D4 | 8 | ley de dos caracteres `([delta],[N])`; V4/C4/D4; Pell |
| 3 | 6 | W(C_3) | 48 | 5 genéricas + 1 excepcional de orden 12 |
| 4 | 8 | W(C_4) | 384 | 21 genéricas + 2 excepcionales de orden 48 |
| `n` | `2n` | W(C_n) | `2^n n!` | genéricas + estratos de signo global |

La consecuencia estratégica es que **subir `n` a ciegas no es el camino**: el
techo es casi siempre genérico y la información está en `d=1,2` (caracteres) y
en los **estratos excepcionales** de `d=3,4`. El algoritmo escalable es la
**recursión hacia abajo** `2d → d → ... → 1`, no el barrido de puntos.

### 5.2 Escalera de género

`n` cuádricas en `P^{n+1}`:

```
n=3: genero 5   (HZK_113)
n=4: genero 17  (siguiente salto)
n=5: genero 49
g = 1 + 2^{n-1}(n-2)
```

El mismo diccionario `T^d g(T+5/T)` aplica a `P_1` de grado `2g` y lo reduce a
grado `g`. El cuello de botella es el conteo de puntos sobre `F_{5^r}`; para
género 17 hay que usar la ecuación funcional y la fórmula de trazas para no
enumerar. La apuesta correcta es un **piloto de género 17** con 4 cuádricas en
`P^5`: medir el costo de `P_1` (grado 34), aplicar la recursión y ver si los
factores de grado alto vuelven a ser W(C_g) genéricos con excepciones de signo
global. No se necesita el barrido completo para aprender la estructura.

### 5.3 Expansión a otras ciencias

- **Cuántica / estabilizadores.** `W(C_n) = (Z/2)^n ⋊ S_n` es el grupo de
  Clifford módulo Pauli; el grupo de signos es el grupo de Pauli y las clases
  cuadráticas son formas cuadráticas sobre `F_2`. Los subgrupos excepcionales
  `<1>` son simetrías de signo global, análogas a las simetrías de un código
  estabilizador. Piloto: mapear los tipos `V4/C4/D4` y las excepciones de
  grado 6/8 a clases de entrelazamiento / órbitas de Clifford de pocos qubits.
- **Espectral / Floquet.** El plegamiento `Y=T+5/T` es el mapa de Joukowsky
  sobre `|T|=sqrt(5)`, con puntos de ramificación `Y=±2sqrt(5)`. Los caracteres
  `sqrt(Y_i^2-20)` son los bordes de banda; `V4/C4/D4` son las tres simetrías
  de autovalores (clases BDI/DIII). Piloto: construir una matriz de
  transferencia cuyo polinomio característico sea `P_1` y medir la estructura
  de bandas; el `C4` es una degeneración de borde.
- **Retículos / criptografía.** La rama `[N]=5` es la ecuación de Pell
  `a^2-5m^2=-100`; el grupo de clases de `Q(sqrt(5))` es trivial, lo que
  explica la rigidez de la rama mínima. Las clases `29,41` son otras ramas.
  Piloto: usar la ecuación de Pell y la forma nórmica como banco de pruebas de
  reducción de retículos / fracciones continuas (sin reclamar seguridad).
- **TDA / homología persistente.** El complejo de incidencia y el barrido de 42
  puntos forman una **filtración** parametrizada. La nulidad estable (3) y las
  componentes (5) son el `H_0`/`H_1` de esa filtración. Piloto: calcular el
  barcode persistente del barrido y conectarlo con HZK_114 (barcode de torsión).
- **Estadística aritmética.** Los perfiles mod `q` son distribuciones de
  Chebotarev. Las clases genéricas son W(C_d); las excepcionales son subgrupos
  propios. Piloto: estimar densidades de Chebotarev con más primos y comparar
  con las órdenes 48/384 vs 12/48. Es un test estadístico independiente.
- **Auditoría / software.** Dos reglas exportables: (1) **no confiar en un
  `P_1` sin certificado de lisitud** (los `[10]` lo demuestran); (2) **no
  colapsar tres tipos en dos** con una proyección escalar (la paridad del
  Paso 9 y los falsos verdes del Paso 10). Es la misma lección de
  `funtores-frontera` y de los umbrales de `bifurcacion_sdk`.

### 5.4 Principio de no colisión

Asignar a cada rama un nivel `d` o un objeto distinto:

- **HZK_114**: torsión / barcode (módulo sobre un PID, graduado asociado).
- **HZK_113**: descomposición de Frobenius, diccionario `Y`, tipos de Galois.
- **Retículos de divisores**: cierre / rango, Möbius y totient.
- **Funtores-frontera**: proyección binaria / partición de obstrucción.
- **Teorema común**: objeto global + acción de grupo/retículo + función de
  rango + proyección + exceso exacto + dos lectores independientes. HZK_113
  aporta la **ley de dos caracteres** y el **diccionario Y**; las otras ramas
  deben consumirlo, no re-derivarlo.

La regla: si un resultado de grado alto es genérico (W(C_d)), no es ahí donde
está la información; si es excepcional, es un nuevo estrato. Los nuevos
proyectos deben apuntar a `d` distintos o a obstrucciones distintas, no a otro
barrido del mismo `P_1`.

## 6. Paso 12 propuesto (con falsadores)

1. **Estructura exacta de la séxtica de orden 12.** Decidir si es `S3×C2` o
   `C3⋉sum0`; calcular la clase de la norma `-256` en el cuerpo de escisión de
   `g`; generalizar el criterio de signo global a `d=3,4`.
2. **C4 en la familia de curvas.** En lugar de muestrear, elegir un cuártico
   `C4` de la tabla de Pell (p. ej. `(a,c)=(-15,49)` o `(-30,184)`) y resolver
   las condiciones de las cuádricas para realizarlo; usar `c33` como perilla.
   Falsador: un `C4` de la tabla que no aparezca en ninguna curva lisa, o un
   `[N]=[delta]≠1` con `1^2*2`.
3. **Criterio de norma para grado alto.** Probar: `norma cuadrada ⇔` signo
   global `U` realizado `⇔` grupo `Gal(g)×C2` (no W(C_d)). Falsador: una
   óctica con norma cuadrada y orden 384, o una con norma no cuadrada y orden
   48.
4. **Piloto de género 17.** 4 cuádricas en `P^5`; `P_1` de grado 34; medir el
   costo y aplicar la recursión `34 → 17 → ...`; ver si reaparecen las
   excepciones de signo global.
5. **Piloto espectral/cuántico.** Matriz de transferencia o código
   estabilizador de pocos qubits; comparar los tipos `V4/C4/D4` y las
   excepciones con las clases del modelo.
6. **Barcode persistente del barrido.** Construir la filtración de los 42
   registros y calcular `H_0/H_1`; contrastar con HZK_114.

## 7. Archivos nuevos

- `hzk113_paso11_final.py`
- `post_sweep_paso11.py`
- `verifica_sympy_paso11.py`
- `salida_paso11_B.txt`
- `salida_paso11_C_full.txt`
- `salida_paso11_Asum.txt`
- `salida_paso11_D.txt`
- `salida_paso11_smooth.txt`
- `salida_paso11_final.txt`
- `salida_verifica_sympy_paso11.txt`
- `sweep_paso11_chunk_0.jsonl`, `sweep_paso11_chunk_1.jsonl`,
  `sweep_paso11_chunk_2.jsonl`
- `sweep_paso11_smooth.jsonl`
- `RECIBO_PASO11_HZK_113.md`
