# Recibo — Paso 14: C4 liso realizado, V de la óctica par y testigo gemelo (H_ZK_113)

Fecha: 2026-12-21
Script de certificados: `hzk113_paso14_c4.py` (Python puro + SymPy como
lector independiente para `galois_group` y `factor_list` sobre `Q(√101)`).
Salida: `salida_paso14_c4.txt`.
Buscador acelerado (solo exploración): `f5count.c` (contador exacto en C de
`|C(F_{5^r})|`, verificado contra Python en base/U/c33=3), `p14_scan.py`,
`p14_buscar_c4.py`; salida de búsqueda: `salida_paso14_busqueda.txt`.
Los 62 hashes previos quedan intactos; se añaden líneas nuevas a
`SHA256SUMS.txt` (verificado con `shasum -a 256 -c`).

## 0. Resumen en cuatro líneas

1. **`V` de la óctica par no es `C₂`/orden 16: es `V₄`/orden 32.** El atajo
   en `Q(√101)` es correcto para decidir `√D₁ ∈ K_g` (da `V ≠ 0`), pero para
   fijar `V` hace falta también `D₂`: como `D₁D₂ = 47` y `47 ∉ ⟨u₁,u₂⟩` (y
   tampoco cae en `⟨u₁,u₂,D₁⟩`), `D₁` y `D₂` son independientes sobre `K_g`.
   Chebotarev sobre 2257 primos da χ²(`V₄/32`) = 0.89 frente a χ²(`D4/8`) =
   340.3 y χ²(`D4×C₂/16`) = 353.8. El perfil de tipos `{4², 2⁴, 1⁴2²}` (y
   además `1⁸`) es compartido por los tres modelos; no basta como cota.
2. **Testigo gemelo `N = −256`** confirmado: `sweep_23_2→3` (orden 12) y
   `a_encadenadas` (orden 48) tienen la misma `d=3` y la misma norma; la
   norma escalar no decide y el perfil sí (factor 4 en el orden).
3. **Admisibilidad Weil de los cuatro C4 de Pell:** solo `(5,5)` y `(−5,5)`
   pueden ser factores de Frobenius de una curva sobre `F₅`; `(−15,49)` y
   `(−30,184)` tienen raíces `y_i` fuera de `[-2√5, 2√5]`. Esto explica por
   qué la caza solo podía tener éxito en los dos primeros.
4. **C4 liso realizado.** Dos testigos a distancia Hamming 2 del miembro
   `c_ciclo` (soporte triángulo + arista, 4 cruces), con certificado
   Buchberger, factorización exacta de `P₁`, `Gal = C₄` en SymPy, `F₅/F₂₅`
   y RH exactos:
   - `H1`: factor C4 `[1,−5,15,−25,25]` = `(a,c)=(−5,5)`, grados `[4,6]`.
   - `H2`: factor C4 `[1,5,15,25,25]` = `(a,c)=(5,5)`, grados `[2,4,4]`.
   Se verifican además otros 6 testigos (`R3..R8`) del muestreo determinista.

## 1. `V` de la óctica par en `K_f = Q(√101)` (Sección A)

`g(Y) = Y⁴ − 23Y² + 107 = f(Y²)`, `f(u) = u² − 23u + 107`, `disc f = 101`.
Raíces `u₁,₂ = (23 ± √101)/2`. Con `D_i = Y_i² − 20`:

| elemento | valor en `K_f` | `Norm` | ¿cuadrado en `K_f`? |
| --- | --- | --- | --- |
| `D₁` | `−17/2 + (1/2)√101` | 47 | no |
| `D₁u₁` | `−145/2 + (3/2)√101` | 5029 | no |
| `D₁u₂` | `−123 + 10√101` | 5029 | no |
| `D₁·107` | `−1819/2 + (107/2)√101` | 538103 | no |

`D₁D₂ = f(20) = 47`. Primero:

- Ninguno de los 4 elementos es cuadrado en `K_f` (norma no cuadrada o
  lector SymPy `factor_list(X²−α)` con grado `[2]`).
- Por tanto `√D₁ ∉ K_g = K_f(√u₁,√u₂)`: `V ≠ 0`.

Segundo, para decidir `V` no basta `D₁`:

- `47 ∉ ⟨u₁,u₂⟩` en `K_fˣ/(K_fˣ)²` (los 4 representantes no son cuadrados).
  Luego `√47 ∉ K_g` y `D₁, D₂` son independientes sobre `K_g`.
  (`47 ∉ ⟨u₁,u₂,D₁⟩` también: los 8 representantes fallan.)
- El kernel `V ⊆ (Z/2)⁴` es el subespacio par por pares
  `V = span{(1,0,1,0),(0,1,0,1)} = {0000,1010,0101,1111}` (cambios de signo
  sobre los pares conjugados `Y=±√u₁` y `Y=±√u₂` juntos).
- `|V| = 4`, `|Gal(P₈)| = 8·4 = 32`.

Chebotarev de `P₈(T) = 625T⁸ − 75T⁶ + 27T⁴ − 3T² + 1` sobre los 2257 primos
`q ≤ 20000`, `q ≠ 5`:

| tipo | observado (2257) | frec. | `V=0` (8) | `C₂` (16) | `V₄` (32) |
| --- | --- | --- | --- | --- | --- |
| `4²` | 840 | 0.3722 | 0.25 | 0.25 | 0.375 |
| `2⁴` | 920 | 0.4076 | 0.375 | 0.5625 | 0.4062 |
| `1⁴2²` | 433 | 0.1918 | 0.25 | 0.125 | 0.1875 |
| `1⁸` | 64 | 0.0284 | 0.125 | 0.0625 | 0.0312 |
| χ² | — | — | 340.34 | 353.79 | **0.89** |

**Corrección al atajo:** el criterio de `u₁−20` decide `V ≠ 0` (es la
condición `√D₁ ∈ K_g`); para distinguir `C₂` de `V₄` hay que mirar también
`D₂` (o `√47`). El perfil de tipos no separa los tres modelos; el χ² de
Chebotarev y la clase de Kummer sí.

## 2. Testigo gemelo `N = −256` (Sección B)

| miembro | `d` | `N` | `g(Y)` | tipos | subgrupo mínimo |
| --- | --- | --- | --- | --- | --- |
| `sweep_23_2→3` | 3 | −256 | `−8,−12,2,1` | 4 | `<1>` / 12 |
| `a_encadenadas` | 3 | −256 | `−8,−16,0,1` | 6 | `full` / 48 |

Misma `d` y misma norma `−256`; el orden salta por factor 4. La norma no
separa el estrato excepcional del genérico; el perfil sí.

## 3. C4 de Pell: frontera Weil (Sección C)

Cota Weil para las raíces `y_i` de `g(Y)=Y²+aY+c` de un factor de Frobenius
sobre `F₅`: `|y_i| ≤ 2√5 = 4.4721`.

| `(a,c)` | `δ` | `[δ]` | `N` | `[N]` | `Gal` | raíces `y₁,y₂` | Weil sobre `F₅` |
| --- | --- | --- | --- | --- | --- | --- | --- |
| `(−15,49)` | 29 | 29 | 261 | 29 | 4 | 10.193, 4.807 | **no** |
| `(−30,184)` | 164 | 41 | 23616 | 41 | 4 | 21.403, 8.597 | **no** |
| `(5,5)` | 5 | 5 | 125 | 5 | 4 | −1.382, −3.618 | **sí** |
| `(−5,5)` | 5 | 5 | 125 | 5 | 4 | 3.618, 1.382 | **sí** |

Los cuatro son `C₄` formales de `Q[T]`, pero solo los dos de la rama
minimal son admisibles como factor de Frobenius sobre `F₅`; los otros dos
no pueden aparecer en `P₁` de una curva sobre `F₅`. La búsqueda solo podía
encontrar `(±5,5)`.

## 4. Camino de búsqueda (por qué `c_ciclo`, no `c33`)

- El template de 3 cuádricas tiene 34 casillas potenciales (no 32); el
  soporte `(4,1)` activa 14 y `c_ciclo` activa 15.
- Intentos sin éxito con el contador C: radio 1 alrededor de A,C,base,U
  (168), radio 2 alrededor de U (819), radio 3 alrededor de U (9828),
  exhaustivo sobre las 6 coordenadas influyentes de U (4096). El `c33`
  como perilla en U no alcanza `(±5,5)` en esos radios.
- En el soporte `c_ciclo` (triángulo + arista, 4 cruces):
  * radio 2 alrededor de `c_ciclo` (945 candidatos) → `H1,H2`.
  * muestreo determinista 1500 semillas (0..1499) → 6 testigos `R3..R8`.
- El contador C (`f5count.c`) solo se usó para explorar; todos los
  certificados de la Sección 5 son Python puro + SymPy y coinciden con C.

## 5. Testigos C4 lisos (Sección D)

Base `c_ciclo` (4 cruces):
`[1,2,1,0,0,0,2,1,1,0,0,2,1,0,0,2,0,0,1,1,2,2,2,4,0,...]`.
Soporte: aristas `[(0,1),(0,2),(1,2),(3,4)]`, componentes `[3,2]`.

### 5.1 Testigos canónicos H1 y H2

`H1` difiere de `c_ciclo` en `(2: 1→2)` y `(18: 1→3)`:

```
params H1 = [1,2,2,0,0,0,2,1,1,0,0,2,1,0,0,2,0,0,3,1,2,2,2,4,0,0,0,0,0,0,0,0,0,0]
Buchberger: len=24, pasos S=11, potencias={0:5,1:5,2:5,3:5,4:5}
N_1..N_5 = [4,42,160,642,3024]  (F5 enum=4, F25 singulares=0)
P_1 = [1,-2,10,-6,30,10,150,-150,1250,-1250,3125]
R(Y) = [-30,5,34,-15,-2,1] = (Y²-5Y+5)(Y³+3Y²-5Y-6)
P_1 = [1,-5,15,-25,25] (C4, a=-5, c=5, δ=5, N=125, [5]=[5], Gal_sympy=4)
     × sextica [1,3,10,24,50,75,125] (cert mod 17)
RH: deg_sf=5, reales=5, en [0,20]=5
```

`H2` difiere de `c_ciclo` en `(7: 1→2)` y `(20: 2→1)`:

```
params H2 = [1,2,1,0,0,0,2,2,1,0,0,2,1,0,0,2,0,0,1,1,1,2,2,4,0,0,0,0,0,0,0,0,0,0]
Buchberger: len=23, pasos S=10, potencias={0:5,1:5,2:5,3:5,4:5}
N_1..N_5 = [12,50,96,658,3092]  (F5 enum=12, F25 singulares=0)
P_1 = [1,6,30,98,290,670,1450,2450,3750,3750,3125]
R(Y) = [-10,-35,-22,5,6,1] = (Y+2)(Y²+3Y+1)(Y²+5Y+5)
P_1 = [1,-2,5] (elíptica) × [1,3,11,15,25] (D4, a=3, c=1, δ=5, N=261, [5]=[29], Gal=8)
     × [1,5,15,25,25] (C4, a=5, c=5, δ=5, N=125, [5]=[5], Gal_sympy=4)
RH: deg_sf=5, reales=5, en [0,20]=5
```

Los cuárticos C4 son exactamente los reversos de los objetivos del Paso 13:
`[1,−5,15,−25,25] ↔ [25,−25,15,−5,1]` (`(−5,5)`) y
`[1,5,15,25,25] ↔ [25,25,15,5,1]` (`(5,5)`). Queda así cerrada la
realización lisa de la tabla de Pell.

### 5.2 Tabla de los 8 testigos verificados

| testigo | origen | `N_1..N_5` | grados `P₁` | C4 (a,c) | otros factores | Buchberger (len,pasos,potencias) |
| --- | --- | --- | --- | --- | --- | --- |
| `H1` | radio 2 | 4,42,160,642,3024 | [4,6] | (−5,5) | sextica | 24, 11, 5⁵ |
| `H2` | radio 2 | 12,50,96,658,3092 | [2,4,4] | (5,5) + D4 | elíptica + D4 | 23, 10, 5⁵ |
| `R3` | seed 318 | 2,46,152,682,3052 | [4,6] | (−5,5) | sextica | 25, 12, x₀:4 resto:5 |
| `R4` | seed 396 | 2,42,122,738,3352 | [2,4,4] | (−5,5) | elíptica + D4 | 27, 14, 5⁵ |
| `R5` | seed 398 | 16,42,100,578,3156 | [4,6] | (5,5) | sextica | 26, 13, x₀:4 resto:5 |
| `R6` | seed 485 | 2,30,104,714,3172 | [2,4,4] | (−5,5) | elíptica + D4 | 27, 14, 5⁵ |
| `R7` | seed 930 | 2,34,170,658,3172 | [4,6] | (−5,5) | sextica | 24, 11, 5⁵ |
| `R8` | seed 1432 | 2,42,182,658,2852 | [2,4,4] | (−5,5) | elíptica + D4 | 26, 13, 5⁵ |

En los ocho: `F₂₅` con 0 singulares, factorización exacta certificada (`mod q`
o prueba por divisores), `Gal(C4)=4` en SymPy y RH exacta (5 raíces reales
en `[0,20]`). Las potencias `x₀⁴` (en vez de `x₀⁵`) también implican
`V(ideal jacobiano) = {origen}`, luego lisitud proyectiva.

## 6. Conexiones y lectura para las publicaciones

- **Misma firma, dos escalas:** la norma `N` no separa `sweep_23` de
  `a_encadenadas` (misma `N=−256`, orden 12 vs 48), y el perfil de tipos no
  separa `D4/D4×C₂/D4⋉V₄`; en ambos casos el invariante escalar coincide y
  la estructura (perfil/Kummer/Chebotarev) decide.
- **Salida 3 (`HZK_113`):** el teorema `d=2` gana tres ejemplos lisos
  constructivos (H1, H2, y R3..R8 como familia), además de cerrar la
  frontera Weil de la rama de Pell. La óctica par pasa de "`V` abierto" a
  `Gal(P₈)` de orden 32 con kernel `V₄` (corregir la nota del Paso 13).
- **Nuevo camino:** la admisibilidad Weil separa el estrato `C4` formal del
  realizable sobre `F₅`; los cuatro objetivos de Pell no son iguales como
  datos de una curva sobre `F₅`. La rama `(±5,5)` vive en el soporte
  `c_ciclo` (4 cruces), no en el camino `(4,1)`; es un invariante de soporte
  que conecta con la rejilla del Paso 9.

## 7. Archivos nuevos

- `hzk113_paso14_c4.py`
- `salida_paso14_c4.txt`
- `f5count.c` (contador C, búsqueda)
- `p14_scan.py`, `p14_buscar_c4.py`, `salida_paso14_busqueda.txt`
- `RECIBO_PASO14_HZK_113.md`

Se añaden sus SHA-256 a `SHA256SUMS.txt` (verificado con `shasum -a 256 -c`).
