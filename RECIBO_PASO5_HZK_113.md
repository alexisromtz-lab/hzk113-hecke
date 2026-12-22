# Recibo — Paso 5: cierre del diagrama de fases de H_ZK_113

Fecha: 2026-12-18
Todo en `scratchpad/`, Python puro (`int`/`Fraction`), sin dependencias externas.
Script final: `hzk113_paso5_final.py`; salida: `salida_paso5_final.txt`.

## Correcciones de diseño antes de contar
1. **Se necesitan 4 términos cruzados, no 3.** En P^4 el grupo de signos es
   `(Z/2)^5/{global} ≅ (Z/2)^4` (4 generadores). Cada término cruzado `x_i x_j`
   impone una ecuación sobre F_2 (`ε_i ε_j = 1`); con 3 términos queda al menos
   un `(Z/2)` residual. Para romper todas las simetrías de signo hace falta un
   árbol generador sobre las 5 coordenadas (4 aristas).
2. **Familias de soporte demasiado pequeñas tienen obstáculos geométricos:**
   - si una variable aparece en una sola cuádrica, al completar cuadrados la
     curva es doble cubierta de la intersección de las otras dos (una elíptica):
     el Jacobiano hereda un factor elíptico (esto explica las factorizaciones
     observadas en las familias triangulares previas);
   - si una fila del Jacobiano se anula en un plano contenido en la curva,
     aparecen puntos singulares sobre extensiones (el caso de `Q2` que se
     anulaba en `(x0,x3,x4)=0`);
   - también se detectó y corrigió el uso de multiplicación escalar de F_5 en
     lugar de multiplicación de campo tras sustituir una línea en una cónica.
   Cada paso se validó contra enumeración directa / puntos generados antes de
   aceptar los conteos.


## Curva final (p = 5, género 5, lisa sobre F_5bar)
Intersección en P^4 de las tres cuádricas (coeficientes en F_5):
```
Q1 = 3 x0^2 + 3 x3^2 + 2 x4^2 + 3 x0 x3 + 2 x0 x4 + 4 x3 x4
Q2 = x0^2 + 4 x3^2 + 2 x4^2 + 3 x0 x1 + x1 x3 + 2 x1 x4 + 4 x0 x2
     + 3 x2 x3 + 3 x2 x4 + 4 x1 x2 + 4 x0 x3 + x0 x4 + x3 x4
Q3 = x0^2 + 2 x1^2 + 4 x2^2 + 2 x3^2 + 3 x4^2 + 4 x0 x1 + 2 x0 x2
     + 3 x0 x3 + x0 x4 + 2 x1 x2 + 3 x1 x3 + 2 x1 x4
     + x2 x3 + 2 x2 x4 + 2 x3 x4
```
(orden de parámetros completo en `PARAMS` de `hzk113_paso5_final.py`.)

### Lisitud sobre la clausura algebraica
- Ideal jacobiano generado por `Q1,Q2,Q3` y los 10 menores 3×3 del Jacobiano.
- Buchberger implementado en Python puro sobre F_5:
  `len(G)=29`, `16` pares S procesados.
- En el ideal jacobiano están las potencias puras
  `x0^5, x1^5, x2^5, x3^5, x4^5`.
- Por tanto el único punto singular afín es el origen
  `(0,0,0,0,0)`; no hay puntos singulares proyectivos:
  **C es lisa sobre F_5bar y tiene género 5**.
- Chequeo independiente en F_25: `|C(F_25)|=21`, 0 puntos singulares.

### Conteos y polinomio de Weil
- `N_r = |C(F_{5^r})|` para `r=1..5`:
  `N_1..N_5 = [3, 21, 102, 641, 3043]`.
- `S_r = 5^r + 1 - N_r = [3, 5, 24, -15, 83]`.
- `e_1..e_5 = [3, 2, 5, 23, 44]`.
- `P_1(T)` (coeficientes ascendentes, grado 10):
  ```
  [1, -3, 2, -5, 23, -44, 115, -125, 250, -1875, 3125]
  ```
  es decir
  `P_1(T) = 1 - 3T + 2T^2 - 5T^3 + 23T^4 - 44T^5 + 115T^6 - 125T^7 + 250T^8 - 1875T^9 + 3125T^10`.
- Ecuación funcional `P_1(T) = 5^5 T^10 P_1(1/(5T))`: OK.
- **Paridad en T rota**: todos los coeficientes impares son no nulos:
  `[c_1,c_3,c_5,c_7,c_9] = [-3, -5, -44, -125, -1875]`.
- **Sin factores elípticos racionales** (`1-aT+5T^2`, `a∈[-4,4]`): ninguno.
- **`P_1(T)` es irreducible sobre Q** (certificado: irreducible módulo 23).
  Por tanto el resto de grado 10 no se parte; no hay bloque de caracteres de
  signo y `J(C)` es simple sobre F_5.
- **RH exacta**: `A(y)` tiene grado 5 y las 5 raíces de su parte libre de
  cuadrados son reales y están en `[0, 4p] = [0,20]`; `deg_sf=5, n_real=5, n_band=5`.

## Diagrama de fases de H_ZK_113 (género 5, cuádricas en P^4)
| Régimen | Grupo residual de signos | Multiplicidades en H^0(K_C) (twist det) | Factorización de P_1(T) (grado 10) |
| --- | --- | --- | --- |
| 0 cruzados (diagonal) | (Z/2)^4 | (1,1,1,1,1) | 5 cuadráticas (5 elípticas) |
| 1 cruzado (Falsador B v2, p=5) | (Z/2)^3 | (2,1,1,1) | cuártica irreducible × 3 cuadráticas (traces -2,0,0) |
| **4 cruzados (este paso, p=5)** | **trivial** | **(5)** (sin caracteres de signo) | **irreducible de grado 10**; impares no nulos |

Nota: con 3 cruzados queda un (Z/2) residual y no se alcanza el extremo
trivial; además, en las familias de soporte restringido aparecen dobles
cubiertas de elípticas que fuerzan factores elípticos aunque se rompan los
signos. La curva final usa una familia genérica con soportes de tamaños
`3,4,5` que evita esos obstáculos.

### Proyección a género 17 (p=7)
En el género 17 diagonal de 4 cuádricas en P^5, Humbert/Kani–Rosen da
15 elípticas (subconjuntos de tamaño 4 de los 6 puntos de ramificación) más
`H_6` de género 2. En `p=7` resultó
`P_{H_6}(T)=1-2T^2+49T^4=(1-4T+7T^2)(1+4T+7T^2)`, así que `H_6` también se
divide en dos elípticas y el total son 17 cuadráticas:
`P_1(T)=(1+7T^2)^9 (1-4T+7T^2)^5 (1+4T+7T^2)^3`.
El caso diagonal es siempre el extremo de máxima simetría (Humbert–Edge /
Kani–Rosen).

## Referencias conceptuales
- Descomposición de Humbert / Humbert–Edge / Kani–Rosen: los caracteres del
  grupo de signos residual en `H^0(K_C)` dan bloques de dimensión `m_χ`; el
  grado máximo de un factor irreducible forzado es `2 m_χ`.
- `H_ZK_111/114` y `H_ZK_112/113` son dos instancias del mismo patrón:
  truncar/restar un objeto global en bloques elementales (exponentes de
  torsión `Z/p^{a_i}` vs caracteres de Frobenius `χ`).

## SHA-256 (se añaden a `SHA256SUMS.txt`)
- `hzk113_paso5_final.py`, `salida_paso5_final.txt`,
  `hzk113_paso5_lib.py`, `hzk113_paso5_lib2.py`,
  `PREREG_PASO5_4CRUZADOS.md` y el resto de archivos del scratchpad.
