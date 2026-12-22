# Recibo — Extensión `HZK_113 v1.1` (Pasos 20–28)

Fecha: 2026-12-21. Scripts y salidas en este scratchpad. No toca `SHA256SUMS.txt`
(sigue 81/81) ni repos de producto.

## 0. Resultado en una línea

La separación `(P_{4d}, g_d)` del Paso 19 se generaliza a una **ley de dos
observables**: con `rd = dim⟨[d₁],…,[d_d]⟩ ⊂ K_f^×/K_f^×²`,

\[
|\mathrm{Gal}(g_d)| = |\mathrm{Gal}(f)|\cdot 2^{rd},
\qquad
|\mathrm{Gal}(P_{4d})| = |\mathrm{Gal}(f)|\cdot 2^{ru+rv}.
\]

`P_{4d}` detecta la **reducibilidad/bloques** (pata diagonal); `g_d` detecta la
**caída de orden** (pata central). En `d=2` las tres patas conviven; en `d=3` la
estructura real (`signo de Δ`) separa las patas.

## 1. P1: rigidez en `ℓ` (Paso 20)

Censo en `D4/ru2/rv0` con la caja `s∈[-25,25], p∈[-36,36]`:

| `ℓ` | censo (cruz/diag/central) | diagonal `P8` | cruzada `P8` | central `P8` | `Gal(g_d)` |
| --- | --- | --- | --- | --- | --- |
| 3 | 7 / 16 / 7 | **RED** | IRR | IRR | **8 / 8 / 4** |
| 5 | 4 / 7 / 9 | **RED** | IRR | IRR | **8 / 8 / 4** |
| 7 | 5 / 1 / 4 | **RED** | IRR | IRR | **8 / 8 / 4** |

Los perfiles `P8` y el orden `8/8/4` de `g_d` **no dependen de `ℓ`**; solo el
censo cambia. `χ² < 3` en todos los casos contra el modelo exacto.

## 2. `d=3` en `C3`: obstrucción de cuerpo impar

`f` cúbico con `Gal(f)=C3` (Δ cuadrado). `K_f` tiene grado impar y **no tiene
subcuerpo cuadrático**, así que un racional `q` es cuadrado en `K_f` solo si lo
es en `Q`. Con `d_i = u_i - 4ℓ`,

\[
\prod_i d_i = -f(4ℓ) =: q,
\]

de modo que `rv=0` exige `q = f(4ℓ)<0` y `-f(4ℓ)` cuadrado. En los cúbicos más
simples `x³-nx²-(n+3)x-1` esto ocurre en `n=3, ℓ=1` (`q=9`) y `n=5, ℓ=1`
(`q=49`).

## 3. `d=3` con `C3`: las patas diagonal y cruzada

Testigos (mecánica exacta en `Q(θ)`, test de cuadrados por Vandermonde 3×3):

| `n` | `ℓ` | `f` | `q=-f(4)` | `ru` | `rv` | `rd` | `M` | `P12` | `Gal(g_d)` |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 3 | 1 | `x³-3x²-6x-1` | 9 | 2 | **0** | 2 | `[1,2,3]` | **`(T⁶-3T²-1)(T⁶+3T⁴-1)`** | **12 = 3·2²** |
| 5 | 1 | `x³-5x²-8x-1` | 49 | 2 | **0** | 2 | `[1,2,3]` | **`(T⁶-3T⁴-4T²-1)(T⁶+4T⁴+3T²-1)`** | **12 = 3·2²** |
| 1 | 1 | `x³-x²-4x-1` | -31 | 2 | 3 | 3 | `[—]` | `T¹²+…` irreducible | 24 = 3·2³ |
| 2 | 1 | `x³-2x²-5x-1` | -11 | 2 | 3 | 3 | `[—]` | irreducible | 24 = 3·2³ |
| 4 | 1 | `x³-4x²-7x-1` | -29 | 2 | 3 | 3 | `[—]` | irreducible | 24 = 3·2³ |

`M=[1,2,3]` significa `[d_i]=[u_i]` para los tres: la **alineación diagonal
completa**. `P12` se parte en dos séxticos y `Gal(g_d)` queda en su orden máximo
para `rd=2` (no hay caída). En `n≤25, ℓ≤20` **no apareció `rd=1`**: la pata
central no está en esta familia.

## 4. `d=3` con `S3`: la pata central

`f=x³-4x+1` (Δ=229, tres raíces reales), `ru=3`:

| `ℓ` | `Q=f(4ℓ)` | `Qsq` | `ru` | `rv` | `rd` | `M` | `P12` | `Gal(g_d)` |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 1 | 49 | sí | 3 | **0** | **1** | `[7,7,7]` | irreducible | **12 = 6·2** |
| 2 | 481 | no | 3 | 3 | 3 | `[—]` | irreducible | 48 = 6·2³ |
| 3 | 1681 | sí | 3 | **0** | **1** | `[7,7,7]` | irreducible | **12 = 6·2** |
| 5 | 7921 | sí | 3 | **0** | **1** | `[7,7,7]` | irreducible | **12 = 6·2** |
| 4,6,7,8 | no | no | 3 | 3 | 3 | `[—]` | irreducible | 48 |

`M=[7,7,7]` significa que los tres `[d_i]` coinciden con `[u₁u₂u₃]=[-1]`: los
tres `d_i` son `−`cuadrado. Eso fuerza `rd=1` y la caída `48→12`, con `P12`
**irreducible**. Es la pata central, ahora en `S3` y no en `d=2`.

## 5. `d=3` con `S3` y `Δ<0`: la pata diagonal

| `f` | `Δ` | `ℓ` | `P12` | `Gal(g_d)` |
| --- | --- | --- | --- | --- |
| `x³-8x-9` | -139 | 1…8 | **`R(T)·R(−T)`**, `[6,6]` | 48 (genérico) |
| `x³-4x-4` | -176 | 1 | **`[6,6]`** | 24 |
| `x³-4x-4` | -176 | 2…8 | **`[6,6]`** | 48 |
| `x³-4x+4` | -176 | 2 | **`[6,6]`** | 12 |
| `x³-2x+2` | -76 | 6 | **`[6,6]`** | 48 |
| `x³-x+4` | -428 | 1 | **`[6,6]`** | 48 |
| `x³-x+8` | -1724 | 2 | **`[6,6]`** | 48 |

Barrido de 1584 cúbicos (`p∈[-12,-1], q∈[-10,10], ℓ∈[1,8]`): **20 reducibles,
los 20 con `Δ<0`**; **0 reducibles con `Δ>0`**; `C3` (80 casos) todos
irreducibles. La reducibilidad diagonal es, en `d=3`, un fenómeno de **una raíz
real**.

## 6. Ley de dos observables (hipótesis `H_HOLOGRAMA`)

> Sea `f` de grado `d`, `u_i` sus raíces, `d_i=u_i-4ℓ`,
> `P_{4d}(T)=T^{2d} f((T+ℓ/T)²)=Q(T²)`, `g_d(Z)=f(Z²+4ℓ)=∏(Z²-d_i)`.
> Entonces
> 1. `|Gal(g_d)| = |Gal(f)|·2^{rd}`, `rd=dim⟨[d_i]⟩`.
> 2. `|Gal(P_{4d})| = |Gal(f)|·2^{ru+rv}`, `ru=dim⟨[u_i]⟩`,
>    `rv=dim(⟨[u_i],[d_i]⟩/⟨[u_i]⟩)`.
> 3. Las tres patas son: **diagonal** = `P_{4d}` reducible; **central** =
>    `P_{4d}` irreducible y `rd` por debajo del genérico; **cruzada** = ambas
>    completas.
> 4. En `d=2` (cuerpo cuadrático real) las tres conviven. En `d=3`, la diagonal
>    vive en `Δ<0` (una raíz real) y la central en `q=∏d_i` cuadrado (o clase
>    común `[-1]`), estructuras reales opuestas.

Verificación de la ley en los casos medidos:

| caso | `|Gal(f)|` | `rd` | `|Gal(g_d)|` predicho = observado |
| --- | --- | --- | --- |
| `d=2` diagonal/cruzada | 2 | 2 | 8 = 8 |
| `d=2` central | 2 | 1 | 4 = 4 |
| `C3`, `n=3,5`, `ℓ=1` | 3 | 2 | 12 = 12 |
| `C3`, genérico | 3 | 3 | 24 = 24 |
| `S3`, `x³-4x+1`, `ℓ=1` | 6 | 1 | 12 = 12 |
| `S3`, `x³-4x+1`, `ℓ=2` | 6 | 3 | 48 = 48 |
| `S3`, `x³-4x-4`, `ℓ=1` | 6 | 2 | 24 = 24 |

## 7. Falsadores y frontera

- Falsador de la separación real: un `f` con `Δ>0` (tres raíces reales) y `P12`
  reducible, o un `f` con `Δ<0` y `rd=1` con `P12` irreducible.
- Falsador de la ley: un caso con `|Gal(g_d)| ≠ |Gal(f)|·2^{rd}`.
- Falsador de `ℓ`-rigidez: un estrato cuyo perfil Chebotarev cambie con `ℓ`.
- Frontera inmediata: implementar el test de cuadrados exacto para `Δ<0`
  (embebimientos complejos) y calcular `rd,M` en la pata diagonal `S3`;
  calcular `Gal(P12)` por estadística de tipos de ciclo (grado 12, sympy no da
  el grupo directamente); luego `d=4` (`P16`, `g_d` de grado 8).

## 8. Archivos nuevos (sin hash en manifiesto)

`hzk113_paso20_ell37.py`, `salida_paso20_ell37.txt`,
`hzk113_paso21_cubic.py`, `hzk113_paso22_cubic3.py`,
`hzk113_paso24_s3field.py`, `hzk113_paso25_s3_analyze.py`,
`hzk113_paso26_diag.py`, `hzk113_paso27_p12_scan.py`,
`hzk113_paso23_s3_scan.py`,
`salida_paso22_cubic3.txt`, `salida_paso25_s3_analyze.txt`,
`salida_paso26_diag.txt`, `salida_paso27_p12_scan.txt`, `salida_paso23_s3_scan.txt`.

## 9. Paso 28: `d=4` y el teorema de Kummer

`f=x⁴-4x²+1` (disc 2304, `Gal=V4`), `K_f=Q(√2,√3)`; aritmética exacta en la
base `1,√2,√3,√6`.

| `ℓ` | `Q=f(4ℓ)` | `ru` | `rv` | `rd` | pata | `|Gal(g_d)|` | `|Gal(P16)|` | `P16` |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 1 | 193 | 2 | 4 | 4 | cruzada | 64 | 256 | irreducible |
| 1/2 | 1 | 2 | 1 | 1 | **central** | **8** | **32** | irreducible |
| 1/4 | -2 | 2 | 2 | 4 | mixta (`U⊂D`) | 64 | 64 | irreducible |

La ley `|Gal(g_d)|=|G|·2^{rd}` y `|Gal(P)|=|G|·2^{ru+rv}` se cumple un grado
más. `ℓ=1/2` es la pata central exacta (`rd=1`, caída `64→8`).

El enunciado y las pruebas están en `TEOREMA_HOLOGRAMA_HZK_113.md`:
(a) `|Gal(g_d)|=|G|·2^{rd}`; (b) `|Gal(P_{4d})|=|G|·2^{ru+rv}`;
(c) criterio diagonal (cociclo de signos = coborde; caso suficiente
`[d_i]=[u_i] ∀i`); (d) criterio central (`rd=1` y no diagonal).
