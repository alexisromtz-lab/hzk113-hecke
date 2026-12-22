# Teorema del holograma de Kummer (`HZK_113`)

## 0. Enunciado corto

Toda la torre `HZK_113` es un **2-descenso de Kummer**. Los dos polinomios
observables son las dos cubiertas de Kummer de un mismo módulo de Galois, y las
tres "geometrías" (diagonal, central, cruzada) son los tres tipos de órbita de
`[d_i]` respecto de `[u_i]`.

## 1. Montaje

Sea `f ∈ Q[x]` irreducible de grado `d`, raíces `u_1,…,u_d`, cuerpo de
descomposición `K = K_f`, `G = Gal(K/Q)`. Sea `ℓ ∈ Q^×` y

\[
d_i := u_i - 4\ell \in K,\qquad
P_{4d}(T) := T^{2d} f\!\left(\left(T+\frac{\ell}{T}\right)^2\right),
\qquad
g_d(Z) := f(Z^2+4\ell).
\]

Entonces

\[
P_{4d}(T)=\prod_{i=1}^d Q_i(T),\quad Q_i(T)=T^4+(2\ell-u_i)T^2+\ell^2,
\qquad
g_d(Z)=\prod_{i=1}^d (Z^2-d_i),
\]

y las raíces son

\[
T=\frac{\varepsilon\sqrt{u_i}+\eta\sqrt{d_i}}{2},\qquad
Z=\pm\sqrt{d_i}.
\]

Por tanto

\[
\mathrm{Split}(g_d)=K(\sqrt{d_1},\dots,\sqrt{d_d}),\qquad
\mathrm{Split}(P_{4d})=K(\sqrt{u_1},\dots,\sqrt{u_d},\sqrt{d_1},\dots,\sqrt{d_d}).
\]

## 2. Los tres invariantes

En el `F_2`-espacio `V = K^\times/K^{\times 2}` (con la acción de `G`), sean

\[
U=\langle [u_1],\dots,[u_d]\rangle,\qquad
D=\langle [d_1],\dots,[d_d]\rangle,
\]

\[
ru=\dim U,\qquad rd=\dim D,\qquad rv=\dim(U+D)-\dim U.
\]

Como `G` permuta las `u_i` y las `d_i`, `U` y `D` son `G`-submódulos. El
cociclo del Paso 19 es la matriz `M` de coordenadas de `[d_i]` en una base de
`U` (definida solo cuando `D ⊆ U`, es decir `rv=0`).

## 3. Teorema (ley de dos observables)

> **(a)** `Split(g_d)/K` es la extensión de Kummer de exponente 2 asociada a
> `D`; es Galois sobre `Q` y
> \[
> |\mathrm{Gal}(g_d)| = |G|\cdot 2^{rd}.
> \]
> **(b)** `Split(P_{4d})/K` es la extensión de Kummer asociada a `U+D`; es
> Galois sobre `Q` y
> \[
> |\mathrm{Gal}(P_{4d})| = |G|\cdot 2^{ru+rv}.
> \]

**Prueba.** `Kummer` para exponente 2 sobre un cuerpo que contiene `μ_2={\pm1}`:
si `S` es un subespacio de `K^\times/K^{\times2}` de dimensión `r`, entonces
`[K(\sqrt{s}:s\in S):K]=2^r`, y la extensión es Galois si `S` es `G`-estable.
Aplicando a `S=D` y `S=U+D`, y usando `[K:Q]=|G|`, salen (a) y (b). La
estabilidad de `G` viene de que `G` permuta las raíces y por tanto las `u_i` y
las `d_i`. ∎

## 4. Corolario (las tres patas)

El par `(P_{4d}, g_d)` es el holograma del par de módulos `(U,D)`:

| Pata | Condición de módulo | `P_{4d}` | `rd` | `g_d` |
| --- | --- | --- | --- | --- |
| **Diagonal** | `[d_i]` alineado con `[u_i]` (cociclo = borde) | **reducible** | genérico | orden genérico |
| **Central** | `D` colapsa (`rd < genérico`, típicamente `rd=1`) | irreducible | **bajo** | **orden baja** |
| **Cruzada** | `D` genérico, sin alineación | irreducible | genérico | orden genérico |

La pata diagonal es la única que cambia la **transitividad/bloques** de `P`;
la central es la única que cambia el **orden** de `g_d`. Son observables duales:
una ve el bloque, la otra el rango. Esa es la proyección holográfica: `U` y `D`
son dos sombras del mismo módulo `V`, y cada polinomio lee una sombra.


## 4.1 Criterio exacto de la pata diagonal

> `P_{4d}` tiene un factor de grado `2d` sobre `Q` si y solo si
> \[
> [d_i]=[u_i]\quad	ext{en }K^	imes/K^{	imes2}\ 	ext{para todo }i,
> \]
> es decir, `d_i/u_i` es un cuadrado en `K` para todo `i`.

**Prueba.** Escribiendo `P_{4d}(T)=Q(T^2)`, un factor de grado `2d` de `P` es
`Q_1(T^2)` con `Q_1(y)` de grado `d`. Las raíces de `Q` son
`y_i=(u_i-2\ell\pm\sqrt{u_i d_i})/2`. El conjunto `{y_i}` es `G`-estable (y por
tanto `Q_1\in Q[y]`) exactamente cuando `\sqrt{u_i d_i}\in K` para todo `i`, o
sea `d_i/u_i\in K^2`. Entonces
\[
Q_1(y)=\prod_{i=1}^d \left(y-rac{u_i-2\ell+u_i s_i}{2}
ight),
\qquad s_i^2=d_i/u_i.
\]
∎

En el lenguaje del cociclo del Paso 19: `M` es la matriz identidad (en la base
`[u_i]`), y el cociclo de signos es un **coborde**. La obstrucción residual
(la clase no nula en `H^1`) es exactamente la que separa la pata diagonal
"tipo E" (factor par `Q_1(T^2)`) de la "tipo O" (`P=R(T)R(-T)`, observada en
`S3` con `\Delta<0`).

## 4.2 Criterio de la pata central

> `rd=1` (todas las `[d_i]` coinciden) y **no** se cumple el criterio diagonal.
> Entonces `Split(g_d)=K(\sqrt{lpha})` con `lpha=[d_i]`, y
> `|Gal(g_d)|=|G|\cdot2`, mientras `P_{4d}` sigue irreducible.

Los casos intermedios (`1<rd<d`, o alineación parcial) son estratos mixtos; el
`d=4`, `\ell=1/4` con `U\subset D`, `ru=2, rv=2, rd=4` es uno de ellos.

## 5. Instancias (todo exacto)

| `d` | `f` | `|G|` | `ℓ` | `ru` | `rv` | `rd` | pata | `|Gal(g_d)|` | `|Gal(P)|` |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 2 | `x²-sx+p`, `D4/ru2/rv0`, diagonal | 2 | 5 | 2 | 0 | 2 | diagonal | 8 | 8 |
| 2 | ídem, central | 2 | 5 | 2 | 0 | 1 | central | 4 | 8 |
| 3 | `x³-3x²-6x-1` | 3 | 1 | 2 | 0 | 2 | diagonal | 12 | 12 |
| 3 | `x³-4x+1` | 6 | 1 | 3 | 0 | 1 | central | 12 | 48 |
| 3 | `x³-4x+1` | 6 | 2 | 3 | 3 | 3 | cruzada | 48 | 384 |
| 3 | `x³-8x-9` (`Δ<0`) | 6 | 1 | — | — | 3 | diagonal | 48 | — |
| 4 | `x⁴-4x²+1` | 4 | 1/2 | 2 | 1 | 1 | central | **8** | **32** |
| 4 | `x⁴-4x²+1` | 4 | 1 | 2 | 4 | 4 | cruzada | 64 | 256 |

El caso `d=4, ℓ=1/2` es la confirmación decisiva: `Q=f(4ℓ)=1`, `rd=1`, y la ley
predice `|Gal(g_d)|=4·2=8`, `|Gal(P16)|=4·2³=32`, con ambos polinomios
irreducibles sobre `Q` (verificado por factorización exacta).

## 6. Predicciones y falsadores

- **P1 (universalidad):** para todo `f` irreducible y todo `ℓ`, valen (a) y (b).
  Falsador: un solo caso con `|Gal(g_d)| ≠ |G|·2^{rd}`.
- **P2 (paridad real):** en `d=3`, la pata diagonal exige `Δ<0`; la central
  exige `rd` bajo (clase común `[-1]` o `q=±□`). Falsador: `Δ>0` con `P12`
  reducible, o `Δ<0` con `rd=1` y `P12` irreducible.
- **P3 (ℓ-rigidez):** el estrato (no el censo) no depende de `ℓ`. Falsador: un
  perfil Chebotarev que cambie con `ℓ`.
- **P4 (d=4):** la central debe tener `rd=1`, `P16` irreducible y orden
  `|G|·2`. Falsador: un `ℓ` con `Q=□` y `rd>1` en el cuártico `V4`.

## 7. Por qué esta visión es superior

1. **De instancia a ley.** Las órdenes dejan de ser ajustes empíricos: son
   grados de Kummer. El Paso 19 pasa de anécdota a corolario.
2. **De tabla a clasificación.** Las familias no se enumeran: se clasifican por
   el tipo de órbita de `[d_i]` en el `G`-módulo `V`. Eso es exactamente lo que
   se puede proyectar y vender como estructura.
3. **De `ℓ=5` a todo `d`.** La ley no depende de `ℓ` ni de `d`; `d=4` ya la
   confirma. El mismo código exacto (Vandermonde + verificación) sirve para
   `d=5,6` mientras el cuerpo de descomposición sea tratable.
4. **Producto.** El activo es un protocolo de **certificados de Kummer**:
   dado `(f,ℓ)`, devuelve `ru,rv,rd,M`, el estrato y las órdenes exactas, con
   testigos. Eso alimenta (i) benchmark AI-for-math, (ii) auditoría de "dos
   proyecciones" para arquitecturas, (iii) conformidad de isogenias/Kummer.

## 8. Frontera abierta

- Caracterizar la pata diagonal como **coborde** explícito (qué 1-cociclo de
  `G` en `V` se anula) y no solo por factorización de `P`.
- Implementar el test de cuadrados para `K_f` no totalmente real (`Δ<0`) y para
  `d=5` (`S5`, grado 120); el cuello es el cuerpo de descomposición, no la ley.
- Construir la tabla de estratos de `d=4` completa (diagonal, central, cruzada)
  y verificar `P4`.
