# NOTA ESTACIONADA — Cubo de twists de `E` sobre `F = Q(√2)` (borrador para `v3.3.0`)

Estado: **estacionada** detrás de `H_WEYL_DUPLICACION` (Carril 3). No forma
parte de las afirmaciones de `hzk113-hecke v3.2.0`. No abrir `P` ni el
2-descenso de `P` en esta rama antes de cerrar `v3.2.0`.

## 1. Grupo correcto de los 8 vértices

El grupo de clases que interviene en el cubo de twists de `E` no es
`F*/(F*)^2` (infinito), sino el subgrupo de `S`-unidades módulo cuadrados para
`S = {(√2)}` (el único primo sobre 2, única mala reducción de `E`):

\[
\mathcal O_{F,\{2\}}^*/(\mathcal O_{F,\{2\}}^*)^2
  = \langle -1,\; 1+\sqrt2,\; \sqrt2 \rangle
  \cong (\mathbb Z/2)^3.
\]

Los 8 vértices son `±1, ±ε, ±π, ±πε` con `ε = 1+√2`, `π = √2`.

## 2. `rank_F E^{(-1)} = 1` ya está probado

El twist por `-1` es
\[
E^{(-1)}:\ y^2=x^3-16x^2+32x
\]
(raíces `0, 8±4√2`, proveniente de `E: y^2=x^3+16x^2+32x`). La 2-isógena
\[
E':\ y^2=x^3-32x^2+128x
\]
es **`F`-isomorfa a `E^{(-1)}`** mediante
\[
(x',y')=(2x,\,2\sqrt2\,y)
\]
(desde `E^{(-1)}` hacia `E'`), porque `2^3=8=(2√2)^2 ∈ F^{*2}`:
\[
y'^2 = 8x^3-128x^2+256x = 8(x^3-16x^2+32x).
\]
La imagen inversa de `φ(R)=(4,8) ∈ E'(Q)` es
\[
Q^{(-1)}=(2,\,2\sqrt2)\in E^{(-1)}(F),
\]
que satisface `(2√2)^2 = 8 = 2^3-16·2^2+32·2`. El punto `(4,8)` tiene orden
infinito por Nagell–Lutz (`2Q=(49,217)` y `y^2=217^2` no divide el
discriminante `2^27` de `E'`). El 2-descenso de `E^{(-1)}` sobre `F` da
`|Sel₁||Sel₂| = 2·4 = 8`, luego `rank_F E^{(-1)} ≤ 1`. Con el punto explícito:
\[
\boxed{\operatorname{rank}_F E^{(-1)} = 1}.
\]

**Lectura estructural:** como `E` tiene CM por `Z[√-2]` y la 2-isogenia
`E → E'` compone con el isomorfismo `E' ≅ E^{(-1)}`, se obtiene
`E^{(d)} ∼_F E^{(-d)}` para todo `d` (misma clase de 2-isogenia sobre `F`).
Por eso los pares `{d,-d}` de la tabla de los 8 twists repiten rango y el
cubo colapsa al cuadrado `⟨ε,π⟩ ≅ (Z/2)^2`.

Tabla reproducible de los 8 twists de `E` (2-descenso exacto sobre `F`,
producto `|Sel₁||Sel₂|`):

| `d` (bits `s,e,p`) | `d` | producto | cota de rango |
|---|---:|---:|---:|
| `(0,0,0)` | `1` | 8 | `≤1` (rango conocido 1) |
| `(1,0,0)` | `-1` | 8 | **1** (punto explícito arriba) |
| `(0,1,0)` | `ε=1+√2` | 4 | **0** |
| `(1,1,0)` | `-ε` | 4 | **0** |
| `(0,0,1)` | `π=√2` | 4 | **0** |
| `(1,0,1)` | `-π=-√2` | 4 | **0** |
| `(0,1,1)` | `πε=2+√2` | 4 | **0** |
| `(1,1,1)` | `-πε` | 4 | **0** |

## 3. Falsador estacionado para `v3.3.0` (sin `8 → 8`)

- **No** emparejar los 8 vértices con `E''(F)_tors ≅ Z/4 × Z/2`: no son
  isomorfos como grupos y no hay morfismo equivariante construido. Descartar
  la predicción `8 → 8`.
- Lo que sí queda estacionado como falsador limpio: si `P` es no-CM, no hereda
  la simetría `P^{(d)} ∼_F P^{(-d)}` de `E`; correr el 2-descenso de `P` en
  los 8 vértices de `O_{F,{2}}^*/(O_{F,{2}}^*)^2` y decidir
  `rank_F P^{(-1)}`. Si aparecen diferencias de rango entre `d` y `-d`, el
  colapso por 2-isogenia es específico de la capa CM `E` y no de `P`.
