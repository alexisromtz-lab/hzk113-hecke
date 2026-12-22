# Recibo Pasos 29–31 · `HZK_113 v2.0`

## 1. Órdenes exactas (Paso 29)

Grupos de Galois de `g_d` calculados con `sympy` (grados 4 y 6), sin aproximar:

| `d` | caso | `g_d` | `|Gal(g_d)|` | grupo |
| --- | --- | --- | --- | --- |
| 2 | diagonal `(20,-80,5)` | `Z⁴+20Z²-80` | 8 | `D4` |
| 2 | diagonal `(-22,5,5)` | `Z⁴+62Z²+845` | 8 | `D4` |
| 2 | cruzada `(-24,2,5)` | `Z⁴+64Z²+882` | 8 | `D4` |
| 2 | cruzada `(-12,8,5)` | `Z⁴+52Z²+648` | 8 | `D4` |
| 2 | central `(-20,-16,5)` | `Z⁴+60Z²+784` | **4** | **`V4`** |
| 3 | `C3` diagonal `x³-3x²-6x-1, ℓ=1` | `Z⁶+9Z⁴+18Z²-9` | 12 | `C3⋉(Z/2)²` |
| 3 | `S3` central `x³-4x+1, ℓ=1` | `Z⁶+12Z⁴+44Z²+49` | 12 | `C6⋊C2` |
| 3 | `S3` cruzada `x³-4x+1, ℓ=2` | `Z⁶+24Z⁴+188Z²+481` | 48 | orden 48 |

La ley `|Gal(g_d)|=|G|·2^{rd}` se cumple en los ocho casos.

## 2. La matriz etiquetada `M` (Paso 30)

En `d=2`, con `K=Q(√Δ)` y base `([u₁],[u₂])` de `U`, la matriz exacta de
coordenadas `[d_i]=Σ_j M_{ij}[u_j]` es:

| pata | `M` | `rd` | `P8` | `Gal(g_d)` |
| --- | --- | --- | --- | --- |
| diagonal `(20,-80,5)` | `[[1,0],[0,1]]` | 2 | reducible | `D4` |
| diagonal `(-22,5,5)` | `[[1,0],[0,1]]` | 2 | reducible | `D4` |
| cruzada `(-24,2,5)` | `[[0,1],[1,0]]` | 2 | irreducible | `D4` |
| cruzada `(-12,8,5)` | `[[0,1],[1,0]]` | 2 | irreducible | `D4` |
| central `(-20,-16,5)` | `[[1,1],[1,1]]` | **1** | irreducible | **`V4`** |

**Las tres patas son las tres órbitas de `M` bajo la acción de Galois
(swap de filas/columnas):** identidad → diagonal; swap (permutación no
trivial) → cruzada; rango 1 (todas las filas iguales) → central.

En `d=3` los valores ya medidos encajan: `C3` diagonal `M=[1,2,3]` (identidad);
`S3` central `M=[7,7,7]` (rango 1, `7=u₁u₂u₃`); `S3` cruzada `M` de rango 3
(genérica). En `d=4` con `rv>0`, `M` se generaliza a la matriz de inclusión
`D ↪ U+D` (columnas extra para las clases independientes).

## 3. `d=4` (Paso 31)

`f=x⁴-4x²+2`, `Gal=C4`, `K=Q(α)`, `α⁴=4α²-2`, totalmente real, base
`1,α,α²,α³`; embebimientos `α=±√(2±√2)`.

| `ℓ` | `Q=f(4ℓ)` | `ru` | `rv` | `rd` | pata | `|Gal(g_d)|` | `|Gal(P16)|` |
| --- | --- | --- | --- | --- | --- | --- | --- |
| 1/2 | 2 | 3 | 1 | **1** | **central** | **8** | **64** |

`g_d=Z⁸+8Z⁶+20Z⁴+16Z²+2` y `P16` son **irreducibles**; la caída de orden es
exactamente la predicha. En el barrido `ℓ=k/2, k=1..40`, **no** apareció
alineación diagonal `[d_i]=[u_i]` en esta familia `C4`; la diagonal a `d=4`
queda como frontera (probablemente requiere otra estructura aritmética o `ℓ`
en un cuerpo mayor).

Con el cuártico `V4` anterior (`x⁴-4x²+1`): `ℓ=1` cruzada (`ru=2,rv=4,rd=4`,
`P16` y `g_d` irreducibles, órdenes 256/64); `ℓ=1/2` central (`ru=2,rv=1,rd=1`,
órdenes 32/8); `ℓ=1/4` mixta `U⊂D` (`ru=2,rv=2,rd=4`, órdenes 64/64).

## 4. Clasificación (enunciado operativo)

Sea `M` la matriz etiquetada de `[d_i]` en una base de `U` (o de `U+D` si
`rv>0`). Entonces:

- **Diagonal E** ⇔ `M` es la identidad ⇔ `[d_i]=[u_i]` para todo `i`
  ⇔ `P_{4d}` tiene un factor par de grado `2d` (`Q₁(T²)`).
- **Central** ⇔ `rango(M)=1` (todas las filas iguales) y `M≠I`
  ⇔ `rd=1` ⇔ `|Gal(g_d)|=|G|·2`, con `P` irreducible.
- **Cruzada** ⇔ `M` es una permutación no trivial (derangement) o de rango
  genérico ⇔ `P` irreducible y `g_d` genérico.
- **Diagonal O** (`P=R(T)R(−T)`, `S3` con `Δ<0`) es una clase distinta, aún
  sin `M` calculada: es la frontera abierta.

Dualidad: `P_{4d}` ve el **bloque/transitividad** (alineación de `M` con la
diagonal); `g_d` ve el **rango** (`dim D`). Juntos separan las tres patas; por
separado, cada uno empata dos.

## 5. Qué queda (orden de ataque)

1. `M` exacta en `S3` con `Δ<0` (cuerpo de grado 6 complejo) para cerrar la
   diagonal O y la tabla de `d=3`.
2. Diagonal a `d=4`: buscar en otra familia (cuártico con raíces en un cuerpo
   multiquadrático, o `ℓ` no racional) usando el criterio `[d_i]=[u_i]`.
3. Protocolo certificado: `(f,ℓ) → (ru,rv,rd,M, pata, órdenes, testigos)`
   como CLI reproducible.
4. `d=5` con `S5` (grado 120) solo si el cuerpo de descomposición es tratable;
   la ley no depende de `d`, el cuello es el cuerpo.

## 6. Hashes

Ver `sha256` al pie del archivo de salida de cada paso.
