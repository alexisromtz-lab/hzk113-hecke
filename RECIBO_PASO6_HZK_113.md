# Recibo — Paso 6: niveles intermedios del diagrama de fases y test de Galois de H_ZK_113

Fecha: 2026-12-18
Todo en `scratchpad/`, Python puro (`int`/`Fraction`), cero dependencias externas.
Script final: `hzk113_paso6_final.py`; salida: `salida_paso6_final.txt`.
Herramientas: `hzk113_paso6_tools.py` (contador rápido O(q)); búsqueda: `hzk113_paso6_buscar.py`.
Los archivos sellados de Paso 5 y las líneas existentes de `SHA256SUMS.txt` quedan intactos;
solo se añaden al manifiesto las líneas nuevas de Paso 6.

## 1. Invariante oculto: tamaño de las componentes del grafo de signos

En `P^4`, el grafo de signos `G` tiene vértices `{x_0,...,x_4}` y una arista `(i,j)` por cada
término cruzado `x_i x_j` no nulo (en cualquiera de las tres cuádricas). El grupo residual es

```
K = { (ε_0,...,ε_4) ∈ (Z/2)^5 / {±1} : ε_i ε_j = 1 para toda arista (i,j) } ≅ (Z/2)^{c-1},
```

donde `c` es el número de componentes conexas de `G`. Además, cada componente de tamaño `s_j`
aporta un carácter de signo con multiplicidad `s_j` en `H^0(K_C) ≅ span{x_0,...,x_4}`
(por adjunción, `K_C = O_C(1)`). Como Frobenius está definido sobre `F_5` y conmuta con las
involuciones de signo, `P_1(T)` se factoriza en bloques de grados `2 s_j` (suma `2·5 = 10`).

**El grafo se lee en la partición de grados de `P_1(T)`.** No basta el grupo abstracto:
dos grafos con el mismo `(Z/2)^2` residual pueden tener componentes distintas `(2,2,1)` vs
`(3,1,1)`, y eso distingue los grados de los factores `(4,4,2)` vs `(6,2,2)`.

| Régimen (p=5, g=5) | Aristas pedidas | Componentes `s` | Residual | Grados forzados `2s` | Factorización realizada |
| --- | --- | --- | --- | --- | --- |
| 0 cruzados (Paso 5) | — | 1,1,1,1,1 | `(Z/2)^4` | 2,2,2,2,2 | 5 cuadráticas |
| 1 cruzado (Paso 3 v2) | (0,1) | 2,1,1,1 | `(Z/2)^3` | 4,2,2,2 | cuártica × 3 cuadráticas |
| **a) 2 disjuntas** | **(0,1),(2,3)** | **2,2,1** | **`(Z/2)^2`** | **4,4,2** | **cuártica × cuártica × cuadrática** |
| **a) 2 encadenadas** | **(0,1),(1,2)** | **3,1,1** | **`(Z/2)^2`** | **6,2,2** | **sextica × cuadrática × cuadrática** |
| **b) 3 árbol parcial** | **(0,1),(1,2),(2,3)** | **4,1** | **`Z/2`** | **8,2** | **octic × cuadrática** |
| 4 árbol generador (Paso 5) | árbol conexo | 5 | trivial | 10 | irreducible de grado 10 |
| **c) 4 con ciclo** | **(0,1),(1,2),(0,2),(3,4)** | **3,2** | **`Z/2`** | **6,4** | **sextica × cuártica** |

Nota de rango: en `F_2`, un grafo con `c` componentes tiene rango `5-c`. El caso (c) tiene
4 aristas pero una es redundante (triángulo cerrado): rango `3 = 5-2` y por tanto sigue
dejando un `Z/2` residual, igual que el árbol parcial de 3 aristas.

Observación de muestreo: la partición por componentes es la forzada; miembros especiales de
un mismo estrato pueden refinar algún bloque por isogenias extra (p.ej. `4+4 → 2+2+2+2` o
`6 → 4+2`). Los representantes elegidos realizan la partición gruesa `2s`.

## 2. Representantes lisos y verificaciones (p = 5)

Para el contador triangular se usa la reetiquetación
`new0=old2, new1=old0, new2=old1, new3=old3, new4=old4`; así el par `(1,2)` del template
contiene una arista (`e12≠0`) y evita el plano singular `{x0,x3,x4=0}`.
Las ecuaciones se muestran ya en las etiquetas originales `x0..x4` pedidas.
En los cuatro casos cada variable aparece en ≥2 cuádricas (no triangular):
`x0,x1` en `Q2,Q3` (2); `x2,x3,x4` en `Q1,Q2,Q3` (3).

### a) 2 aristas disjuntas: `(x0x1, x2x3)` → `(Z/2)^2`, componentes `(2,2,1)`

`PARAMS` (template) = `(3, 4, 1, 0, 0, 0, 2, 2, 4, 4, 0, 0, 0, 0, 0, 0, 0, 0, 2, 2, 2, 4, 4, 2, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0)`

```
Q1 = 3 x2^2 + 4 x3^2 + x4^2
Q2 = 2 x2^2 + 2 x3^2 + 4 x4^2 + 4 x2 x3 + 2 x0 x1
Q3 = 2 x2^2 + 2 x0^2 + 4 x1^2 + 4 x3^2 + 2 x4^2
```

- Buchberger jacobiano: `len(G)=26`, `13` pasos S; potencias puras `x_i^5` en el ideal
  `=>` lisa sobre `F_5bar`.
- Chequeo `F_5`: contador 0 = enumeración 0. `F_25`: contador 48 = enumeración 48, 0 singulares.
- `N_1..N_5 = [0, 48, 168, 712, 3080]`.
- `S_r = [6, -22, -42, -86, 46]`; `e_1..e_5 = [6, 29, 88, 250, 556]`.
- `P_1(T) = [1, -6, 29, -88, 250, -556, 1250, -2200, 3625, -3750, 3125]`
  (ascendente; `1 -6T +29T^2 -88T^3 +250T^4 -556T^5 +1250T^6 -2200T^7 +3625T^8 -3750T^9 +3125T^10`).
- Factorización exacta verificada:
  `P_1(T) = (1 - 2T + 5T^2)(1 - 4T + 12T^2 - 20T^3 + 25T^4)(1 + 4T^2 + 25T^4)`.
  Grados `[2,4,4] = 2·(2,2,1)`.
  Certificados: cuadrática y primera cuártica irreducibles mod 3; segunda cuártica
  `1+4T^2+25T^4` irreducible sobre Q por prueba exacta de divisores (sin raíces racionales
  ni factor cuadrático entero).
- RH: `A_sf` grado 4, 4 raíces reales, 4 en `[0,20]` (raíz repetida en `A`, todas en banda)
  `=>` RH OK.

### a) 2 aristas encadenadas: `(x0x1, x1x2)` → `(Z/2)^2`, componentes `(3,1,1)`

`PARAMS` (template) = `(1, 4, 1, 0, 0, 0, 3, 2, 2, 0, 0, 0, 0, 0, 0, 4, 0, 0, 2, 4, 4, 2, 2, 4, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0)`

```
Q1 = x2^2 + 4 x3^2 + x4^2
Q2 = 3 x2^2 + 2 x3^2 + 2 x4^2 + 4 x1 x2 + 2 x0 x1
Q3 = 4 x2^2 + 4 x0^2 + 2 x1^2 + 2 x3^2 + 4 x4^2
```

- Buchberger: `len(G)=26`, `13` pasos; `x_i^5` en el ideal `=>` lisa sobre `F_5bar`.
- `F_5`: 8=8; `F_25`: 24=24, 0 singulares.
- `N_1..N_5 = [8, 24, 128, 632, 2928]`.
- `S_r = [-2, 2, -2, -6, 198]`; `e_1..e_5 = [-2, 1, 0, 2, 36]`.
- `P_1(T) = [1, 2, 1, 0, 2, -36, 10, 0, 125, 1250, 3125]`.
- Factorización exacta verificada:
  `P_1(T) = (1 - 2T + 5T^2)(1 + 4T + 5T^2)(1 - T^2 - 8T^3 - 5T^4 + 125T^6)`.
  Grados `[2,2,6] = 2·(3,1,1)`. Los tres factores irreducibles mod 3.
- RH: `deg_sf=5, n_real=5, n_band=5` OK.

**Respuesta a 1a:** ambos grafos tienen el mismo grupo residual abstracto `(Z/2)^2`, pero la
topología sí distingue los factores: `(2,2,1)` da grados `4,4,2`; `(3,1,1)` da `6,2,2`.

### b) 3 aristas en árbol parcial: `(x0x1, x1x2, x2x3)` → `Z/2`, componentes `(4,1)`

`PARAMS` (template) = `(3, 4, 2, 0, 0, 0, 3, 2, 4, 1, 0, 0, 0, 0, 0, 4, 0, 0, 4, 4, 3, 2, 4, 2, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0)`

```
Q1 = 3 x2^2 + 4 x3^2 + 2 x4^2
Q2 = 3 x2^2 + 2 x3^2 + 4 x4^2 + x2 x3 + 4 x1 x2 + 4 x0 x1
Q3 = 4 x2^2 + 3 x0^2 + 2 x1^2 + 4 x3^2 + 2 x4^2
```

- Buchberger: `len(G)=27`, `14` pasos; `x_i^5` en el ideal `=>` lisa sobre `F_5bar`.
- `F_5`: 4=4; `F_25`: 42=42, 0 singulares.
- `N_1..N_5 = [4, 42, 94, 654, 3344]`.
- `S_r = [2, -16, 32, -28, -218]`; `e_1..e_5 = [2, 10, 28, 77, 152]`.
- `P_1(T) = [1, -2, 10, -28, 77, -152, 385, -700, 1250, -1250, 3125]`.
- Factorización exacta verificada:
  `P_1(T) = (1 + T + 5T^2)(1 - 3T + 8T^2 - 21T^3 + 58T^4 - 105T^5 + 200T^6 - 375T^7 + 625T^8)`.
  Grados `[2,8] = 2·(4,1)`.
  Certificados: cuadrática mod 2; octica mod 11.
- RH: `deg_sf=5, n_real=5, n_band=5` OK.

**Respuesta a 1b:** la involución residual `Z/2` sí fuerza una separación de `J(C)` en dos
bloques de dimensiones `4` y `1` (`H^0`), es decir `P_1(T)` se parte como octica ×
cuadrática (`8+2`).

### c) 4 aristas con ciclo (triángulo + arista): `(x0x1, x1x2, x0x2, x3x4)` → `Z/2`, componentes `(3,2)`

`PARAMS` (template) = `(1, 2, 1, 0, 0, 0, 2, 1, 1, 0, 0, 2, 1, 0, 0, 2, 0, 0, 1, 1, 2, 2, 2, 4, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0)`

```
Q1 = x2^2 + 2 x3^2 + x4^2
Q2 = 2 x2^2 + x3^2 + x4^2 + 2 x3 x4 + x0 x2 + 2 x1 x2 + x0 x1
Q3 = x2^2 + 2 x0^2 + 2 x1^2 + 2 x3^2 + 4 x4^2
```

- Buchberger: `len(G)=24`, `11` pasos; `x_i^5` en el ideal `=>` lisa sobre `F_5bar`.
- `F_5`: 6=6; `F_25`: 30=30, 0 singulares.
- `N_1..N_5 = [6, 30, 120, 734, 3246]`.
- `S_r = [0, -4, 6, -108, -120]`; `e_1..e_5 = [0, 2, 2, 29, -20]`.
- `P_1(T) = [1, 0, 2, -2, 29, 20, 145, -50, 250, 0, 3125]`.
- Factorización exacta verificada:
  `P_1(T) = (1 - T - 5T^3 + 25T^4)(1 + T + 3T^2 + 6T^3 + 15T^4 + 25T^5 + 125T^6)`.
  Grados `[4,6] = 2·(3,2)`. Ambos factores irreducibles mod 3.
- RH: `deg_sf=5, n_real=5, n_band=5` OK.

**Respuesta a 1c:** pese a tener 4 términos cruzados, el grafo es disconexo (triángulo +
arista suelta, rango 3), conserva `Z/2` residual y mantiene la factorización no trivial
`6+4`. No basta contar aristas; manda el rango/componentes del grafo.

## 3. Test de Galois de la curva final de Paso 5 (grado 10 irreducible)

`P_1(T)` de Paso 5:
`[1, -3, 2, -5, 23, -44, 115, -125, 250, -1875, 3125]`.

- Discriminante (valor absoluto): `|disc P_1| = 2^18 · 5^20 · 11^2 · 19^2 · 86307887^2`.
  Primos `q ≤ 100` que dividen el discriminante (o el coeficiente líder): `2, 5, 11, 19`.
  Quedan **21 primos squarefree** (`q ≤ 100`): 3, 7, 13, 17, 23, 29, 31, 37, 41, 43, 47,
  53, 59, 61, 67, 71, 73, 79, 83, 89, 97.
- Polinomio de pares recíprocas:
  `P_1(T) = T^5 R(5T + 1/T)` con
  `R(Y) = Y^5 - 3Y^4 - 23Y^3 + 55Y^2 + 118Y - 144`
  (identidad verificada exactamente). Sus raíces son `U_i = α_i + 5/α_i` (5 pares).

| q | ciclo de `P_1` (10 raíces) | ciclo de `R` (5 pares) |
| --- | --- | --- |
| 3 | `1^2·8` | `1·4` |
| 7 | `2^5` | `1^3·2` |
| 13 | `2^2·3^2` | `2·3` |
| 17 | `5^2` | `5` |
| 23 | `10` | `5` |
| 29 | `1^2·4^2` | `1·4` |
| 31 | `2·4^2` | `1·4` |
| 37 | `1^2·2·6` | `1^2·3` |
| 41 | `5^2` | `5` |
| 43 | `10` | `5` |
| 47 | `1^2·8` | `1·4` |
| 53 | `2·8` | `1·4` |
| 59 | `1^2·2^2·4` | `1^3·2` |
| 61 | `1^4·2·4` | `1^3·2` |
| 67 | `1^2·8` | `1·4` |
| 71 | `1^2·2^2·4` | `1·2^2` |
| 73 | `1^2·4^2` | `1·4` |
| 79 | `2·4^2` | `1·4` |
| 83 | `1^4·6` | `1^2·3` |
| 89 | `1^2·2·6` | `1^2·3` |
| 97 | `2·8` | `1·4` |

Distribución de ciclos de `P_1` (21 primos):
`1^2·8 (3)`, `1^2·2^2·4 (2)`, `1^2·2·6 (2)`, `1^2·4^2 (2)`, `2·4^2 (2)`, `2·8 (2)`,
`5^2 (2)`, `10 (2)`, `1^4·2·4 (1)`, `1^4·6 (1)`, `2^5 (1)`, `2^2·3^2 (1)`.

Distribución de `R`: `1·4 (9)`, `5 (4)`, `1^3·2 (3)`, `1^2·3 (3)`, `1·2^2 (1)`, `2·3 (1)`.

### Acotación del grupo de Galois

1. Como las raíces de `P_1` vienen emparejadas por `α ↦ 5/α`, la acción de Galois conmuta
   con esa involución de pares; por tanto
   `Gal(P_1/Q) ⊆ W(C_5) = (Z/2)^5 ⋊ S_5` (centralizador de la involución en `S_10`, orden 3840).
2. `R mod q` presenta ciclos `5`, `4+1`, `3+1+1`, `2+1+1+1`, `2+2+1`, `3+2`. Un subgrupo
   transitivo de `S_5` con un 5-ciclo, un 3-ciclo y un 4-ciclo (impar) es necesariamente
   `S_5` (descarta `C_5,D_5,F_{20}` por el 3-ciclo y `A_5` por el 4-ciclo). Así
   **`Gal(R/Q) = S_5`**, y la proyección de `Gal(P_1)` sobre los 5 pares es todo `S_5`.
3. `P_1 mod q` tiene 10-ciclos en `q=23,43`. Un 10-ciclo `g ∈ W(C_5)` tiene `g^5 = U`, el
   producto de las 5 transposiciones que intercambian cada par (`α ↔ 5/α`). Como `g∈Gal`,
   `U ∈ Gal`. Por tanto el núcleo sobre `S_5` contiene a `U`, y
   **`240 = 2·120` divide a `|Gal(P_1)| ≤ 3840`**.
4. Los 21 tipos de ciclo observados están todos entre las 24 clases de ciclo de `W(C_5)`
   sobre 10 raíces (ninguno prohibido; no hay escisión sistemática ni paridad forzada).
   La distribución es compatible con el grupo genérico `W(C_5)`; con solo `q ≤ 100` no se
   certifica la igualdad (haría falta, p.ej., un primo donde `R` se parta completamente para
   leer más vectores del núcleo), pero no hay evidencia de subgrupo menor con simetría oculta.

## 4. Archivos nuevos sellados (se añaden a `SHA256SUMS.txt`)

- `hzk113_paso6_tools.py`
- `hzk113_paso6_buscar.py`
- `hzk113_paso6_final.py`
- `salida_paso6_final.txt`
- `RECIBO_PASO6_HZK_113.md`
