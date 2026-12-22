# Recibo Paso 32 · HZK_113 v2.1 — Auditoría `H_HECKE_M`

**Objeto.** Cierre algebraico antes de congelar el CLI y la etiqueta de
"tres patas": auditoría de la alarma `S3 cruzada`, sellado del primer
cociclo no escindido en `C4`, ataque a la diagonal `d=4` con filtro de
signos + norma, y frontera `S3` con `Δ<0` + caza de la cuarta órbita.

**Script:** `hzk113_v21.py`
**Salida exacta:** `salida_v21.txt`
**Sellos nuevos:** `SHA256SUMS_v2.1.txt` (no se tocó el `SHA256SUMS.txt`
previo del directorio anterior).

---

## 1. Auditoría de la alarma `S3 cruzada` y confirmación `C3 diagonal`

### 1.1 `S3 cruzada`: `f = x³ − 4x + 1`, `Δ = 229`, `ℓ = 2`, `|Gal(g_d)| = 48`

Resultados exactos en `K_f = S3Field(-4,1)`:

| invariante | valor |
| --- | --- |
| `r_u` | **3** |
| `r_v` | **3** |
| `r_d` | **3** |
| `dim(U+D)` | **6** |
| `dim(D ∩ U)` | **0** |
| `dim(D ∩ V)` (`V` complemento de `U` en `W`) | **3** |
| `rank M_W : D ↪ U⊕V` | **3** |
| `rank M_U : D → U` | **0** (`M_U = [None, None, None]`) |

En la base `B_W = ([u₁],[u₂],[u₃] | [d₁],[d₂],[d₃])` (las tres primeras
columnas son `U`, las tres siguientes el complemento `V=D`):

```text
coordenadas de [d_i] en W: 001000, 010000, 100000   (int 8, 16, 32)
matriz 3×6 M_W:
  [0, 0, 0, 1, 0, 0]
  [0, 0, 0, 0, 1, 0]
  [0, 0, 0, 0, 0, 1]
```

**Acción de una transposición `τ = (12)` y un 3-ciclo `σ = (123)`:**

```text
τ = (12): sobre ([u1],[u2],[u3]) y ([d1],[d2],[d3]) -> perm [1,0,2]
          matriz (columnas=imágenes): [[0,1,0],[1,0,0],[0,0,1]]
          idéntica en U y en D: True

σ = (123): sobre ([u1],[u2],[u3]) y ([d1],[d2],[d3]) -> perm [1,2,0]
           matriz: [[0,0,1],[1,0,0],[0,1,0]]
           idéntica en U y en D: True
```

**Diagnóstico.** La supuesta alarma `rank 3 ≠ I₃` no es una anomalía
algebraica. Se resuelve por **(a): `D ⊄ U`**, y de hecho de forma más
fuerte `D ∩ U = 0` y `W = U ⊕ D` (dim 6). No existe un endomorfismo de
`U` de rango 3 distinto de `I₃`: `End_{F₂[S₃]}(F₂³) = span{I, J−I}` tiene
dimensión 2 (matrices posibles: `0`, `I₃` rango 3, `J₃−I₃` rango 2,
`J₃` rango 1). El "rango 3" observado es la **inclusión `D ↪ W`**, con
bloque `[0 | I₃]` en la base `W = U ⊕ D`, y no una matriz en `End(U)`.
La acción de `G` sobre las clases `[d_i]` coincide con la de `[u_i]`
(opción c falsa); la base natural `[u_i]` es libre (opción b falsa).

### 1.2 `C3 diagonal`: `f = x³ − 3x² − 6x − 1`, `Δ = 729`, `ℓ = 1`

| invariante | valor |
| --- | --- |
| `r_u` | **2** |
| `r_v` | **0** |
| `r_d` | **2** |
| `dim(U+D)` | **2** |
| `relation_space(u)` | `[0, 7]` (`u₁u₂u₃ = 1 = □`) |

Base `B_U = ([u₁],[u₂])` (`ru = 2`). Coordenadas exactas:

```text
[d1] -> 1 = 01   ([d1]=[u1])
[d2] -> 2 = 10   ([d2]=[u2])
[d3] -> 3 = 11   ([d3]=[u1]+[u2]=[u3])
M = [1,2,3] = ['01','10','11']   rank = 2 = r_u
```

Confirmado: son **máscaras de 2 bits** sobre una base de `r_u = 2`.

### 1.3 Tabla de rango de permutación `r(G) = |G\\(X×X)|`

Verificada exactamente en el script:

| grupo | `|G|` | `r(G)` | `2^r − 1` |
| --- | --- | --- | --- |
| `C₂` (`d=2`) | 2 | **2** | 3 |
| `S₃` (`d=3`) | 6 | **2** | 3 |
| `C₃` (`d=3`) | 3 | **3** | 7 |
| `S₄` (`d=4`) | 24 | **2** | 3 |
| `A₄` (`d=4`) | 12 | **2** | 3 |
| `D₄` (`d=4`) | 8 | **3** | 7 |
| `C₄` (`d=4`) | 4 | **4** | 15 |
| `V₄` (`d=4`) | 4 | **4** | 15 |

---

## 2. Primer cociclo no escindido: `C4`, `f = x⁴ − 4x² + 2`, `ℓ = 1/2`

### 2.1 Identidades exactas en `K = Q(α₁)`, `α₁⁴ = 4α₁² − 2`

Raíces en orden `(α₁, −α₁, α₃, −α₃)` con `α₁ = √(2+√2)`,
`α₃ = √(2−√2)`; `d_i = α_i − 2`. Verificado exactamente por
multiplicación en la base `(1, α₁, α₁², α₁³)`:

| producto | cuadrado | raíz en `K` |
| --- | --- | --- |
| `d₁d₂` | `True` | `u₃ = α₃` (raíz `(0,−3,0,1)`) |
| `d₁d₃` | `True` | `(2,1,−1,0) = α₁ − √2` |
| `d₁d₂d₃d₄` | `True` | `(−2,0,1,0) = √2` |
| `d₂d₃` | `True` | `(−2,−3,1,1)` |
| (las seis parejas) | todas `True` | — |

Máscaras cuadradas de `(d₁,d₂,d₃,d₄)`:
`[0, 3, 5, 6, 9, 10, 12, 15]` → rango de relación 3 → **`r_d = 1`**.
Luego `[d₁]=[d₂]=[d₃]=[d₄]`.

### 2.2 Cuerpo y grupo de Galois

- `g_d(Z) = f(Z²+2) = Z⁸ + 8Z⁶ + 20Z⁴ + 16Z² + 2`, **irreducible**.
- `minpoly(β = ζ₃₂ − ζ₃₂⁻¹) = Z⁸ + 8Z⁶ + 20Z⁴ + 16Z² + 2 = g_d`
  (verificado con `sympy.minimal_polynomial`, coincide exactamente).
- En `Q[z]/(z¹⁶+1)`: `β ≡ z¹⁵ + z`, `g_d(β) ≡ 0`, y el estabilizador
  de `β` en `(Z/32Z)^×` es exactamente **`{1, 15}`**.
- `(Z/32Z)^× / {1,15}` tiene orden 8, es abeliano y su exponente es
  **8** (la clase de `5` tiene orden 8; órdenes de las clases:
  `[1,2,4,8]`).
- Por tanto:

```text
Gal(L/Q) = (Z/32Z)^× / {1,15} ≅ C8
```

Los otros grupos de orden 8 (`D₄`, `Q₈`, `C₄×C₂`) tienen exponente
`≤ 4`; `Gal(L/Q)` es abeliano, así que **`C8`, ni `D₄`, ni `Q₈`, ni
`C₄×C₂`**.

`K = Q(α₁)`: `f` irreducible, las cuatro raíces `±α₁, ±α₃` están en `K`,
`[K:Q]=4`, `disc = 2048` no cuadrado ⇒ `Gal(K/Q) = C4`, y `[L:K]=2`.
La extensión

```text
1 → C2 → C8 → C4 → 1
```

es **no escindida** (`C8` no tiene subgrupo de orden 4 que proyecte
isomorfo a `C4`). La acción de `C4` sobre `D = <[d₁]>` es trivial (`r_d=1`,
`G` fija la clase), y `H²(C4, F2) ≅ Z/2`; la clase de esta extensión es
**no nula**. Primer cociclo no escindido confirmado.

---

## 3. Diagonal en `d=4` con `C4`: filtro de signos + ecuación de norma

`f = x⁴ − 4x² + 2`, raíces `(α₁, −α₁, α₃, −α₃)` con signos `(+,-,+,-)`.

Condición de signos `sgn(α_i − 4ℓ) = sgn(α_i)` para todo `i`:

```text
−α₃ < 4ℓ < α₃            (α₃ = √(2−√2) ≈ 0.765366865)
|ℓ| < α₃/4 ≈ 0.191341716
```

El barrido previo `ℓ = k/2, k = 1..40` tiene `4ℓ = 2k ≥ 2 > α₁ > α₃`:
los 40 puntos dan `d_i < 0` para las cuatro raíces. El signo era
incompatible; no era una barrera aritmética profunda.

Ecuación de norma (`N(u₁)=2`, `N(d₁)=f(4ℓ)`):

```text
(-1)^4 f(4ℓ) / N(u₁) = f(4ℓ)/2 = y²
```

Búsqueda exacta en el intervalo de signo con denominador de `ℓ` ≤ 24:

```text
ℓ = 0      4ℓ = 0     y = 1      y² = 1        (trivial/degenerado)
ℓ = −1/7   4ℓ = −4/7  y = 31/49  y² = 961/2401
ℓ = +1/7   4ℓ = +4/7  y = 31/49  y² = 961/2401
```

Los únicos no nulos son `ℓ = ±1/7`. Un control extendido a
`denominador(ℓ) ≤ 200` devuelve exactamente los mismos tres puntos
(`0, ±1/7`). Ambos no nulos pasan el filtro de signos y la
norma, pero el **test exacto de cuadrado en `K`** para `d_i u_i`
(equivalente a `[d_i]=[u_i]`) devuelve **`False` en las cuatro
posiciones**, aun siendo todas las imágenes reales de `d_i u_i`
positivas. Invariantes de esos puntos:

| `ℓ` | `r_u` | `r_v` | `r_d` | `dim(U+D)` | `dim(D∩U)` | `dim(D∩V)` | `M_U` |
| --- | --- | --- | --- | --- | --- | --- | --- |
| `+1/7` | 3 | 1 | 3 | 4 | 2 | 1 | `[None; None; None; None]` |
| `−1/7` | 3 | 1 | 3 | 4 | 2 | 1 | `[None; None; None; None]` |

**Obstrucción exacta:** no es de signo ni de norma; el cociente/la clase
`d_i u_i` no es un cuadrado en `K`: es una obstrucción en `K×/K×2`
(la ecuación de norma de género 1 sí tiene puntos racionales, pero
ninguno levanta a un cuadrado en `K` en esta ventana de altura).

---

## 4. Frontera `S3` con `Δ < 0` y caza de la cuarta órbita

### 4.1 `S3` con `Δ < 0`: `f = x³ − 8x − 9`, `Δ = −139`, `ℓ = 1`

Raíces complejas `(3.278, −1.639 ± 0.2432i)`. En `K_f = Q(θ, √Δ)`:

- **`u₁` es cuadrado** en `K₁ = Q(θ)`: `u₁ = θ = (6 + 2θ − θ²)²`
  (raíz `(6,2,−1,0,0,0)`); lo mismo `u₂, u₃` (raíces completas en la
  salida). Luego `U = 0`, `r_u = 0`.
- `r_d = 3`, `r_v = 3`, `dim(U+D) = 3`, `W = U + V + D = D`,
  `dim(D∩U)=0`, `dim(D∩V)=3`.
- Coordenadas de `[d_i]` en la base `(d₁,d₂,d₃)` de `W`:
  `[1, 2, 4] = 001, 010, 100` → **`M = I₃`**, rango 3.
- `P₁₂` factoriza exactamente como `R(T)·R(−T)` con

```text
R(T)  = T⁶ − 2T⁵ + 5T⁴ − 7T³ + 5T² − 2T + 1
R(−T) = T⁶ + 2T⁵ + 5T⁴ + 7T³ + 5T² + 2T + 1
```

verificado `R(−T) = segundo factor`. Es la **diagonal tipo O** (no
`Q₁(T²)`).
- `g_d = Z⁶ + 12Z⁴ + 40Z² + 23`, irreducible, `|Gal(g_d)| = 48 = 6·2³`,
  cumpliendo la ley.

### 4.2 Testigo explícito de cuarta órbita fuera de `{I, permutación, J}`

**En `S3` — `J₃ − I₃` (rango 2):**

```text
f = x³ − 21x − 2,  Δ = 36936,  ℓ = 1/2
r_u = 3, r_v = 0, r_d = 2, dim(U+D)=3, dim(D∩U)=2, dim(D∩V)=0
M = [6,5,3] = ['110','101','011']   rank = 2
g_d = Z⁶ + 6Z⁴ − 9Z² − 36,  |Gal(g_d)| = 24 = 6·2²
```

`[6,5,3]` son exactamente las filas `(011,101,110)` transpuestas =
matriz `J₃ − I₃` (co-diagonal). No es `I`, no es permutación, no es `J`.

**En `C3` — `I + σ` (rango 2, con `r_u = 3`):**

```text
f = x³ + 5x² − 8x + 1,  Δ = 2401 = 49²,  ℓ = 1/4
r_u = 3, r_v = 0, r_d = 2, dim(U+D)=3, dim(D∩U)=2, dim(D∩V)=0
σ = (123),  S (columnas=imágenes) = [[0,0,1],[1,0,0],[0,1,0]]
I + σ = [[1,0,1],[1,1,0],[0,1,1]] -> filas máscara [5,3,6] = ['101','011','110']
M observado = [5,3,6]   rank = 2
g_d = Z⁶ + 8Z⁴ + 5Z² − 1,  |Gal(g_d)| = 12 = 3·2²
```

No es `I=[1,2,4]`, ni `σ=[4,1,2]`, ni `σ²=[2,4,1]`, ni `J=[7,7,7]`.

---

## Resumen operativo `H_HECKE_M v2.1`

1. `S3 cruzada` no contiene ninguna alarma: `D ∩ U = 0`, `W = U ⊕ D`
   (dim 6); el rango 3 es la inclusión `D ↪ W = [0|I₃]`, no una matriz
   en `End(F₂^3)` (dimensión 2). `C3 diagonal` confirmado con
   `M=[1,2,3]=01,10,11` sobre `r_u=2`.
2. `C4, ℓ=1/2`: `r_d=1` y `Gal(g_d/Q) ≅ C₈`; la extensión
   `1→C₂→C₈→C₄→1` es no escindida (`clase ≠ 0` en `H²(C₄,F₂) ≅ Z/2`).
3. `d=4` diagonal: la ventana correcta es `|4ℓ| < α₃ ≈ 0.7654`; la
   ecuación de norma tiene candidatos `ℓ=±1/7`, pero ambos fallan el
   test exacto de cuadrado en `K` por una obstrucción de clase
   `K×/K×2`, no de signo ni de norma.
4. `S3` con `Δ<0`: `U=0`, `W=D`, `M=I₃` diagonal tipo O
   (`P=R(T)R(−T)`). Cuarta órbita hallada con testigos exactos:
   `J₃−I₃` en `S3` (`x³−21x−2, ℓ=1/2`) e `I+σ` en `C3`
   (`x³+5x²−8x+1, ℓ=1/4`).
