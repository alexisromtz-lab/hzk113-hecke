# Recibo — H_ZK_112 / H_ZK_113 / H_ZK_114: pasos 1–4

Fecha: 2026-12-18
Todo en `scratchpad/`, Python puro (`int`/`Fraction`), cero dependencias externas.
Los scripts y salidas están sellados con SHA-256 al final.

## Paso 1 — H_ZK_112, Prueba A: género 5 diagonal en p = 7

Script: `hzk112_pruebaA_p7.py`; salida: `salida_hzk112_p7.txt`.

- `|C(F_7)| = 8`.
- Conteos exactos (contador de su `cont2_genus5_weil.py` parametrizado a `P=7`):
  `(N_1,...,N_5) = (8, 88, 344, 2296, 16808)`.
- `S_r = 7^r+1-N_r = [0, -38, 0, 106, 0]`.
- `e_1..e_5 = [0, 19, 0, 154, 0]`.
- `P_1(T)` de grado 10 (coeffs asc):
  `[1, 0, 19, 0, 154, 0, 1078, 0, 6517, 0, 16807]`.
- Factorización explícita mediante Humbert/Kani–Rosen (curva derivada de
  `u=(t-s, s, t, s+t, s+2t)`, ramificación en `B={0,1,-1,-2,∞}`):
  - `E_0: Y^2=z(z+1)(z+2)` (traza 0),
  - `E_1: Y^2=(1-z)(z+1)(z+2)` (traza -4),
  - `E_2: Y^2=z(1-z)(z+1)(z+2)` (traza 0),
  - `E_3: Y^2=(1-z)z(z+2)` (traza +4),
  - `E_4: Y^2=(1-z)z(z+1)` (traza 0).
- Trazas de las 5 curvas: `[0, -4, 0, 4, 0]`;
  multiplicidades `{0: 3, -4: 1, 4: 1}`.
  Las 3 curvas de traza 0 son **curvas distintas** en la misma clase de
  isogenia sobre `F_7` (no son "la misma curva repetida").
- `P_1(T) = (1+7T^2)^3 (1-4T+7T^2) (1+4T+7T^2)` verificado exactamente
  contra Newton y contra `S_r`.
- Ecuación funcional `P_1(T)=7^5 T^10 P_1(1/(7T))`: OK.
  Todas las trazas cumplen `|a|<=2 sqrt(7)` => RH OK.

## Paso 2 — H_ZK_114: barcode de torsión exacto (4 fixtures)

Script: `hzk114_barcode_torsion.py`; salida: `salida_hzk114.txt`.

Ley exacta (UCT para complejos de Z-módulos libres):
```
H_1(C) = Z^b ⊕ ⊕_i Z/p^{a_i}
H_0(C) = Z^{b_0} ⊕ ⊕_j Z/p^{e_j}
k(r) = log_p |H_1(C ⊗ Z/p^r)| = b*r + Σ_i min(a_i,r) + Σ_j min(e_j,r)
Δk(r) = k(r)-k(r-1) = b + #{i: a_i>=r} + #{j: e_j>=r}
n_r := #{i: a_i=r} = Δk(r) - Δk(r+1)
```
Si `H_0(C)` no tiene p-torsión (p. ej. `H_0=Z`), el último sumando se anula.
Si hay parte libre `Z^b`, `b` se suma a **cada** `Δk(r)`; para leer la torsión
pura hay que restar `b = β_1(Q)`.

Resultados de los fixtures (p=2):
- `M(Z/4,1) ∨ M(Z/4,1)` (`Z/4 ⊕ Z/4`):
  `k(r) = [0,2,4,4,4,4]`; `Δk = [2,2,0,0,0]`;
  multiplicidades exactas `n_r = [0,2,0,0]` => `{a_i}={2,2}`;
  páginas Bockstein `{2,2}`.
- `M(Z/2,1) ∨ M(Z/8,1)` (`Z/2 ⊕ Z/8`):
  `k(r) = [0,2,3,4,4,4]`; `Δk = [2,1,1,0,0]`;
  multiplicidades exactas `n_r = [1,0,1,0]` => `{a_i}={1,3}`;
  páginas `{1,3}`.
- Fixture con parte libre `M(Z,1) ∨ M(Z/4,1)` (`Z ⊕ Z/4`, `b=1`):
  `k(r) = [0,2,4,5,6,7,8]`; `Δk = [2,2,1,1,1,1]`;
  `Δk - b = [1,1,0,0,0,0]` => recupera `{a_i}={2}`.
- Fixture de contaminación por `Tor_1(H_0, Z/p^r)`: complejo
  `C_1=Z --p^2--> C_0=Z` (`H_1=0`, `H_0=Z/4`):
  `k(r) = [0,1,2,2,2,2] = min(2,r)`.
  Aunque `H_1(Z)=0`, el perfil fabrica una torsión falsa si no se controla
  `Tor_1(H_0(C),Z/p^r) = Z/p^{min(c,r)}` (`c=2` aquí).
- La ley exacta se verificó en los cuatro fixtures.

Nota de limpieza: se elimina la frase antigua
`"(1,1,1,1) vs (1,2,1,0)"`; los vectores correctos son
`Δk=[2,2,0]` para `{4,4}` y `Δk=[2,1,1]` para `{2,8}`.

## Paso 3 — H_ZK_112, Falsador B pre-registrado

### v1 (pre-registro original, fallido por lisitud)
Archivos: `PREREG_FALSADOR_B.md`, `hzk112b_falsador_b.py`,
`salida_falsador_b.txt`.

- Curva: `Q_1=x_0^2+x_1^2-x_2^2+λ x_0x_1`, `λ=1`, `p=5`.
- En `P^4(F_5)` no había singulares racionales, pero **sí hay 4 singulares
  sobre `F_25`** (p. ej. `[1:3:8:11:0]` y conjugados). De hecho, para todo
  `λ∈F_5^*` con el término `+λ x_0x_1` la curva es singular sobre `F_25`
  (`λ=2,3` ya tienen 4 singulares racionales en `F_5`; `λ=1,4` tienen 4 en
  `F_25`).
- El contador `O(q^2)` coincidió con enumeración directa en `F_25` (`N_2=60`),
  pero la curva no es lisa de género 5; el `P_1(T)` reconstruido no se
  factoriza en 3 cuadráticas × cuártica. Se descarta como falsador válido y
  se conserva el registro del fallo.

### v2 (enmienda pre-registrada antes del cálculo)
Archivos: `PREREG_FALSADOR_B_ENMIENDA.md`, `hzk112b_falsador_b_v2.py`,
`salida_falsador_b_v2.txt`.

- Curva lisa de género 5 sobre `F_5`:
  `Q_1=x_0^2+x_1^2-x_2^2+2 x_2x_3`,
  `Q_2=x_1^2+x_2^2-x_3^2`,
  `Q_3=x_2^2+x_3^2-x_4^2`.
  `λ=2` (y `3`) no tienen singulares sobre `F_25`; el análisis de los menores
  `3x3` no da soluciones en la clausura algebraica (las condiciones de
  rango `<3` en las cartas `x2=0`, `x2=1`, `x0=0`, `x4=0` exigen `λ=±1` o
  raíces incompatibles).
- Simetría residual `H'=(Z/2)^3` (`ε2=ε3`); caracteres en `H^0(K_C)` con
  twist `det`: multiplicidades `(1,1,2,1)`, el carácter doble corresponde a
  `x_2,x_3`.
- Conteos exactos por el contador `O(q)` (homogeneidad + `t=x_3/x_2`):
  `(N_1,...,N_5) = (8, 48, 104, 632, 3208)`.
  `N_1` coincide con enumeración directa en `P^4(F_5)`; `N_2=48` coincide con
  la enumeración directa en `P^4(F_25)`.
- `S_r = [ -2, -22, 22, -6, -82 ]`.
- `P_1(T)` de grado 10 (coeffs asc):
  `[1, 2, 13, 16, 70, 60, 350, 400, 1625, 1250, 3125]`.
- Factorización hallada:
  `P_1(T) = (1+2T+5T^2) · (1+5T^2)^2 · (1-2T^2+25T^4)`.
  - 3 factores cuadráticos elípticos con trazas `[-2, 0, 0]`.
  - Resto cuártico `1-2T^2+25T^4`, correspondiente a `A_2`.
- La cuártica es **irreducible sobre Q** (certificado algebraico:
  `25T^4-2T^2+1 = Q(T^2)` con `Q(X)=25X^2-2X+1`, discriminante `-96`;
  en `K=Q(√-6)`, `u=(1+2√-6)/25` no es cuadrado en `K` porque
  `z=25a^2` satisface `z^2-z-6=0`, i.e. `z∈{3,-2}`, ninguno cuadrado
  racional). Su grupo de Galois es `V_4`, por eso es reducible módulo todo
  primo pequeño; el test mod-p no aplica aquí.
  => `A_2` es simple (no isógena a producto de elípticas sobre `F_5`).
- RH: las 3 cuadráticas cumplen Hasse; para la cuártica, `A_sf=y-12`, raíz
  en `[0,20]`; RH OK.
- Verificación exacta del producto: OK.
  `=>` la simetría residual `(Z/2)^3` impone bloque `2+1+1+1`; **no** aparece
  grado 10 irreducible. Se confirma el "muro de caracteres" en el régimen
  con un término cruzado.

## Paso 4 — H_ZK_113: género 17 diagonal en p = 7 (predicción barata)

Script: `hzk113_genero17_p7.py`; salida: `salida_genero17_p7.txt`.

Curva en `P^5` (4 cuádricas diagonales en cadena):
`Q_1=x_0^2+x_1^2-x_2^2`,
`Q_2=x_1^2+x_2^2-x_3^2`,
`Q_3=x_2^2+x_3^2-x_4^2`,
`Q_4=x_3^2+x_4^2-x_5^2`.

- Formas `u_i(s,t)` sobre `L`:
  `(t-s, s, t, s+t, s+2t, 2s+3t)`.
  Puntos de ramificación en `p=7`: `B={0,1,2,5,6,∞}` (6 puntos distintos).
  En `p=5` hay colisión (`u_5: z=-3/2 ≡ 1 = z(u_0)`), por eso se usa `p=7`.
- 15 subconjuntos `S` de tamaño 4 => 15 elípticas `E_S` (dobles cubiertas
  de `P^1` ramificadas en `S`). Trazas en `F_7`:
  `[0, 4, 0, 0, 0, 4, -4, 4, 0, 0, 0, 4, 0, -4, 0]`,
  multiplicidades `{0: 9, 4: 4, -4: 2}`.
- Curva de género 2 `H_6` (ramificada en los 6 puntos):
  `N_1(F_7)=8`, `N_2(F_49)=46`;
  `S_1(H_6)=0`, `S_2(H_6)=4`, `e_2=-2`;
  `P_{H_6}(T)=[1, 0, -2, 0, 49]`.
  - Cumple ecuación funcional y RH (A_sf grado 1, raíz en `[0,28]`).
  - Se factoriza completamente: `P_{H_6}(T)=(1-4T+7T^2)(1+4T+7T^2)`
    (trazas `-4, +4`). No es simple: `Jac(H_6)` es isógena a dos elípticas
    sobre `F_7`.
- Trazas totales (15 elípticas + 2 de `H_6`, 17 en total):
  multiplicidades `{0: 9, 4: 5, -4: 3}`.
- Predicción completa de `P_1(T)` de grado 34:
  `P_1(T) = (1+7T^2)^9 (1-4T+7T^2)^5 (1+4T+7T^2)^3`.
  Coeficientes ascendentes:
  ```
  [1, -8, 87, -512, 3304, -15552, 76792, -307712, 1285548, -4591328,
   17074708, -55770624, 188959288, -569764160, 1776144552, -4965191168,
   14341513942, -37322027568, 100390597594, -243294367232, 609217581336,
   -1368003748160, 3175838753416, -6561358142976, 14061756250444,
   -26468092245728, 51876498771636, -86921023820288, 151842875248456,
   -215259698549952, 320121290384728, -347250213298688, 413037851365041,
   -265863444556808, 232630513987207]
  ```
- Ecuación funcional `P_1(T)=7^17 T^34 P_1(1/(7T))`: OK.
- Verificación independiente sobre la curva original: conteo directo en
  `P^5(F_7)` (19608 puntos proyectivos) da `|C(F_7)|=0`, sin singulares en
  `F_7`; coincide exactamente con `7+1-Σ trazas = 0`.
- `=>` Aun con grado 34, el género 17 diagonal **no** produce un grado 34
  irreducible: se escinde en 17 cuadráticas. Para buscar un irreducible grande
  hay que romper las simetrías de signos con varios términos cruzados.

## SHA-256

```
db68c2163060eca9c9331e4ccfc8d5696adb5c350127dfc0916b3c266330bda1  hzk112_pruebaA_p7.py
cb4a21927c3c0dfca0dd9d6e8e8bf39d97989601997a64b1ec38cdfa17c84b4e  hzk112b_falsador_b_v2.py
273b001cb4d1007f233fa5640576276a6bb470b8f602b355142b4fa04fcd4045  hzk112b_falsador_b.py
419dc4512ccdf1f8406fba1d3d384a5f8c5f07e9cfd8f315e63fe68430f10209  hzk113_genero17_p7.py
a631922e60ca3a27d50cdb5ba1bf6190a38d7c86b94f905ec1d7013c3c362bc5  hzk114_barcode_torsion.py
fbe2e68568f0be8c2e0b6875eab9cc7d61fb4ecb9b0f5119cfa617456d30c6e4  PREREG_FALSADOR_B_ENMIENDA.md
dc0c1df0afd943b126feb0d5824031c7359e9f62727ecdb278790aeaa0976188  PREREG_FALSADOR_B.md
41f246931fb0fc08970210306f772ddfaffe085613695370608c98eefb3f9fb4  salida_falsador_b_v2.txt
674846f98c1e9dd8e01b37451055e8a458868054b90d8eee83e0f60a132a9bb9  salida_falsador_b.txt
02d2317076fa97b94addb3b10abf6d448464112fb64e482e9d761afe37728855  salida_genero17_p7.txt
3a1b1fe294c898c862ab226ad6cf4dd6bd59db6a46e18d01f24a92e1b78c22af  salida_hzk112_p7.txt
a89603f1e773f29067892554f56a7dfa883be24957e6f3501ba4def3d341bf19  salida_hzk114.txt
```
