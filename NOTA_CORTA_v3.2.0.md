# `hzk113-hecke v3.2.0` — nota corta de cierre

**Versión:** `v3.2.0` (addendum de `v3.1.1`, DOI `10.5281/zenodo.25543228`,
concepto `10.5281/zenodo.25538170`); se publica como nueva versión bajo ese
mismo concepto.
**Autor:** José Alexis Román Martínez — ORCID `0009-0001-9116-075X`.
**Código:** GPL-3.0-only. **Documentación:** CC BY 4.0.

## 1. Dos correcciones al reporte anterior

### 1.1 Twist de `E''` y 2-descenso exacto

El cociente real de `C_F^desc` no es `y²=x³−16√2 x²+64x`, sino el modelo
traducido con 2-torsión completa
\[
E'':\quad y^2=X^3+(8-4\sqrt2)X^2+(12-8\sqrt2)X,
\]
obtenido de
\[
w^2=(1-2X)(1-\sqrt2\,X)(1-(2-\sqrt2)X),\qquad X=1/t^2.
\]
El modelo anterior difiere por el twist cuadrático `d₀ = 1−√2`, no cuadrado
en `F`, y allí la torsión es `Z/2 × Z/2` (sin punto de orden 4). Sobre el
modelo correcto, el 2-descenso por 2-isogenia sobre `F = Q(√2)` da
\[
\left|\frac{E''(F)}{\hat\phi(\hat E''(F))}\right|=4,
\qquad
\left|\frac{\hat E''(F)}{\phi(E''(F))}\right|=1,
\]
producto `4`, luego `2^{r+2} ≤ 4` y `rank_F E'' = 0`. La torsión es
\[
E''(F)_{\mathrm{tors}}\cong \mathbb Z/4\times\mathbb Z/2,
\]
con generador de orden 4 `P₄=(2(√2−1), 4(1−√2))` (en el modelo corregido,
`2P₄=(0,0)`), y 2-torsión independiente `(-2,0)`. Se mantiene
`C_F^desc(F) = 8`, calculado sobre este cociente real.

### 1.2 `E_A` no es 2-isógeno a `E/E'`; `rank_F E_A = 0` y torsión `Z/2`

`E_A` (`j = 56032 + 38944√2`) no es 2-isógeno a `E` (`j=8000`): los únicos
tres `j` 2-isógenos a `8000` son `8000` y `26125000 ± 18473000√2`; `E_B`
(`j=26125000+18473000√2`) sí es 2-isógeno a `E`, con `rank_F E_B=1`.

Del cociente de `C'` con `S=16−8√2`, `S₂=16+8√2`,
\[
Y^2=(1-u)(4S_2u^2-4S_2u+S),
\]
se obtiene el modelo de Weierstrass
\[
E_A:\quad y^2=X^3+(-64-32\sqrt2)X^2+512X,
\]
con `E_A(F)[2] ≅ Z/2` generado por `(0,0)` y dual con 2-torsión completa.
El 2-descenso exacto sobre `F` da
\[
\left|\frac{E_A(F)}{\hat\phi(\hat E_A(F))}\right|=1,
\qquad
\left|\frac{\hat E_A(F)}{\phi(E_A(F))}\right|=4,
\]
producto `4`; por la fórmula `2^r = |Sel₁||Sel₂|/4`, se concluye
\[
\boxed{\operatorname{rank}_F E_A=0}.
\]
La reducción en el primo split `p=7` con `√2 ≡ 4` da `#E_A(F₇)=4`. Como
`E_A(F)[2]=Z/2` y `(0,0)` no es divisible por 2 (la duplicación exige
`x=±16√2` y `A+2x ∈ {−64, −64(1+√2)}`, ninguno cuadrado en `F`),
\[
\boxed{E_A(F)=\{O,(0,0)\}\cong \mathbb Z/2}.
\]

## 2. Pullback de torsión y cierre de `C'`

La aplicación `C' → E_A` es `(w,Y) ↦ u=w²`, `X=-4S₂(u-1)`, `Y_w=-4S₂Y`.
Como `E_A(F)=Z/2`:

- `O` no tiene preimagen F-racional: el coeficiente líder del sextico de
  `C'` es `−4S₂`, negativo en la inmersión `√2 ↦ +√2`, luego no es cuadrado
  en `F`; no hay puntos F-racionales en infinito.
- `T=(0,0)` tiene preimágenes `X=0 ⇒ u=1 ⇒ w=±1`, con `Y=0`.

Por tanto
\[
\boxed{C'(F)=\{(1,0),\,(-1,0)\}},
\]
y ambos puntos se proyectan a `Q=O ∈ E'(F)`.

## 3. Chequeo editorial de la equivalencia `v3.1.1 ↔ C'`

Sea `K=F(α)`, `α²=d=2+√2`, y `β=U+Vα ∈ K` con
\[
\beta^2=1-\frac{x}{d}\alpha.
\]
Entonces
\[
U^2+dV^2=1,\qquad 2UV=-\frac{x}{d},
\]
y poniendo `s=U²−dV² ∈ F`:
\[
s^2=1-\frac{x^2}{d}=\Delta,\qquad
U^2=\frac{1+s}{2},\qquad
V^2=\frac{1-s}{2d}.
\]
La componente `V` no crea un twist adicional: si `U=w∈F^\times`, entonces
\[
V=-\frac{x}{2dw}\in F
\]
automáticamente. (El caso `U=0` exigiría `V²=1/d`, no cuadrado en `F`.)
Casos degenerados:
- `w=0`: en `C'`, `Y²=S=16−8√2`; su norma es `128`, no cuadrado racional,
  luego `S∉F²`.
- `Q=(0,0) ∈ E'`: no está en `φ(E(Q))` (la imagen de `E(Q)` es
  `Z·φ(R)` con `φ(R)=(4,8)` de orden infinito por Nagell–Lutz:
  `2φ(R)=(49,217)` y `217²` no divide `Δ(E')=2^27`).
- `Q=O`: `φ(nR)=O` implica `nφ(R)=O`, luego `n=0`.

Así, bajo la equivalencia ya fijada en `v3.1.1`, se concluye
\[
\boxed{\forall n:\ n=0\text{ es la única solución.}}
\]

## 4. Qué queda abierto

- Prueba formal no-CM de `P`: **abierta**; solo hay evidencia de Frobenius
  (`24/536 = 4.5%` trazas nulas frente a `278/536 = 51.9%` en `E`).
- Saturación impar completa de `R`: **abierta** (no necesaria para esta cola).
- El cubo de twists de `E` y el falsador de `P` quedan estacionados como
  borrador para `v3.3.0` (`NOTA_CUBO_TWISTS_v3.3.0_BORRADOR.md`); no se abren
  aquí.

## 5. Reproducción

```sh
python3 -B reproducir_v3_2_0.py
```

Salida esperada: `ALL CHECKS PASSED: 14` (archivo `SALIDA_v3_2_0.txt`).
