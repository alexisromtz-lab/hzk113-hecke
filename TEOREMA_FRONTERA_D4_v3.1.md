# Frontera diagonal `d=4` — refuerzo `v3.1` (`H_HECKE_M`)

Extensión de `TEOREMA_H_HECKE_M.md` (v3.0). No modifica ningún archivo
sellado por `SHA256SUMS_v3.0.txt`; el certificado nuevo es
`RECIBO_FRONTERA_v3.1.json` y se verifica con `hecke_m_frontera.py`
(Python puro, stdlib, sin floats/red/reloj).

## 0. Qué cambia respecto de v3.0

- v3.0 verificaba `nR` para `n = 0..10` en
  `E: Y² = (X−32)(X²−512)` y dejaba abierta la frontera general.
- v3.1 añade:
  1. `rango(E(Q)) = 1` y torsión `Z/2`, por descenso exacto de
     2-isogenia; generadores visibles `R=(16,64)` y `T=(32,0)`.
  2. La identificación exacta de la ventana de signos con la componente
     identidad de `E(R)`: los `n` impares quedan fuera y los pares dentro;
     la traslación por `T` no añade condiciones (solo `ℓ=0` trivial).
  3. Un cribado modular de 32 primos que certifica **todos los `n` pares
     `2 ≤ n ≤ 1_000_000`**, por clases `n mod ord_p(R)` (un testigo por
     clase, no una lista punto a punto).
- Sigue **abierta en general**: no se afirma ausencia global de diagonal
  para `n > 1_000_000`, ni se cierra la saturación impar completa de `R`
  en `E(Q)` ni la cubierta de cuadrado general.

## 1. Rango y torsión

En la coordenada desplazada `u = X − 32`:

\[
E:\ Y^2 = u^3 + 64u^2 + 512u = u(u^2+64u+512),
\qquad T=(u=0,0),
\]

y la 2-isogenia da

\[
E':\ Y^2 = u^3 -128u^2 + 2048u = u(u^2-128u+2048).
\]

Con `a=64`, `b=512`, `a'=-128`, `b'=2048`:

- `α: E(Q) → Q*/Q*²`, `α(O)=1`, `α((0,0))=b`, `α((u,y))=u mod cuadrados`.
  Las cuatro clases posibles (`±1, ±2`) se realizan:
  `α(O)=1`, `α(R)=α(u=-16)=-1`, `α(T)=512 ~ 2`,
  `α(R+T)=α(u=-32) ~ -2`. Por tanto `|α(E)|=4`.
- En `E'`, para `u<0`:
  `u(u²−128u+2048) = u((u−64)²−2048) < 0`, luego no hay puntos reales
  con `u<0` y `α'(E')` sólo puede contener clases positivas. Como los
  divisores de `b'=2048` dan `±1, ±2`, se obtiene `|α'(E')|={1,2}`,
  tamaño `2` (con `O→1` y `T'=(0,0)→b'~2`).
- La fórmula estándar de descenso por 2-isogenia da

\[
2^r = \frac{|\alpha(E)|\,|\alpha'(E')|}{4}
    = \frac{4\cdot 2}{4} = 2 \quad\Longrightarrow\quad r=1.
\]

- Torsión: `#E(F_3)=6` y `#E(F_7)=8` (buenas reducciones; el
  discriminante de `E` es `2^33`), luego el orden de la torsión racional
  divide `gcd(6,8)=2`. Como `T` tiene orden 2, la torsión es exactamente
  `Z/2`.
- `R` tiene orden infinito. Las imágenes de `R` y `T` generan
  `E(Q)/2E(Q)`, por lo que `⟨R,T⟩` tiene **índice impar** en `E(Q)`. La
  saturación impar completa (si el índice fuese `>1`) queda fuera del
  certificado y se declara abierta.

Convención de signos: el mapa birracional con la cuártica de norma es

\[
\ell=\frac{2Y}{X^2-512},\qquad x=4\ell=\frac{8Y}{X^2-512},
\qquad y_q=\frac{X\ell^2}{2}-1.
\]

## 2. Componentes reales y ventana de signos

El cubo tiene raíces reales `−16√2, 16√2, 32`; por tanto `E(R)` tiene dos
componentes:

- **oval:** `X ∈ [−16√2, 16√2]`;
- **identidad:** `X ≥ 32`.

Para un punto real, usando `Y²=(X−32)(X²−512)`:

\[
x^2 = \left(\frac{8Y}{X^2-512}\right)^2
    = \frac{64(X-32)}{X^2-512}.
\]

En la componente identidad (`X ≥ 32`, denominador positivo):

\[
(2-\sqrt2)(X^2-512) - 64(X-32)
  = (2-\sqrt2)\,(X-32-16\sqrt2)^2 \ge 0,
\]

con igualdad sólo en el irracional `X=32+16√2`; para `X` racional es
estricta. Luego `x² < 2−√2 = α₃²`, es decir `|x| < α₃`: **todo punto
racional de la componente identidad cae en la ventana de signos**.

En la oval racional (`|X| < 16√2`, `512−X²>0`):

\[
64(32-X) - (2+\sqrt2)(512-X^2)
  = (2+\sqrt2)\,(X-32+16\sqrt2)^2 > 0,
\]

otra vez estricta para `X` racional. Luego `x² > 2+√2 = α₁²`, y
`|x| > α₁ > α₃`: **ningún punto racional de la oval cae en la ventana**.

`R=(16,64)` está en la oval (`16²<512`), `T=(32,0)` en la identidad.
Además `T` es torsión de orden 2:

- `n` impar `⇒ nR` y `nR+T` están en la oval: fuera de la ventana;
- `n` par `⇒ nR` y `nR+T` están en la identidad: dentro de la ventana.

La traslación por `T` cumple

\[
X(P+T)=\frac{32(X-16)}{X-32},
\]

y sustituyendo en `x²=64(X−32)/(X²−512)` se obtiene el mismo `x²`; por
tanto `x(P+T)=±x(P)`. La condición de cuadrado
`A(x)=(α−x)/α ∈ K²` es invariante bajo `x→−x`, porque el automorfismo
`σ²` de `Gal(K/Q)≅C₄` envía `α→−α` y conduce `A(x)` en
`A(−x)=(α+x)/α`. El único punto de torsión en la ventana es `T`, con
`x=0` y `A=1` (la diagonal trivial `ℓ=0`, ya excluida como caso
degenerado). Así, para el subgrupo `⟨R,T⟩`, la frontera no trivial se
reduce a **`n` par positivo**.

## 3. Cribado modular certificado

Sea `p` un primo bueno impar con `f` separable y completamente escindido
módulo `p`, y sea `r` una raíz de `f` módulo `p`. Si `P=nR` tiene
reducción afín con `X²−512 ≠ 0 mod p`, la reducción de
`A=(α−x)/α` en el primo definido por `α↦r` es

\[
A_p = \frac{r-x_p}{r}\pmod p,\qquad
x_p = \frac{8Y_p}{X_p^2-512}\pmod p.
\]

Si `(A_p/p) = −1`, entonces `A` **no es cuadrado en `K`**. Como `x_p`
sólo depende de `n mod ord_p(R)`, un solo testigo `(p,r)` excluye la
clase entera de residuos.

El recibo `RECIBO_FRONTERA_v3.1.json` contiene 32 primos
`3 ≤ p < 800`, con `ord_p(R)`, raíces de `f` y el mapa de residuos
excluidos. La cobertura comprobada es

\[
\forall n\ \text{par},\quad 2 \le n \le 1\,000\,000,\quad
\exists (p,r)\ \text{testigo}: \left(\frac{A_p}{p}\right)=-1.
\]

Esto certifica que no hay diagonal no trivial para `nR` en todo ese
rango; combinado con la §2, tampoco para `nR+T` (pares) y ningún impar
puede caer en la ventana. El rango `n>1_000_000` y la frontera global
de la cubierta de cuadrado siguen abiertos.

## 4. Protocolo operable

```sh
python3 -B hecke_m_frontera.py --self-test
python3 -B hecke_m_frontera.py --verificar
python3 -B hecke_m_frontera.py --json
python3 -B gen_frontera_v3_1.py
```

Los verificadores anteriores siguen intactos:

```sh
python3 -B hecke_m_operador.py --verificar
shasum -a 256 -c SHA256SUMS_v3.0.txt
```

`hecke_m_frontera.py --verificar` termina en
`TODO OK: RECIBO_FRONTERA_v3.1.json`.

## 5. Frontera abierta declarada

1. **`n > 1_000_000`** (la tabla de 32 primos cubre hasta `10^6`; más
   allá no se afirma nada).
2. **Saturación impar completa de `R`** en `E(Q)` (el descenso 2-isogenia
   prueba rango 1 y que `⟨R,T⟩` tiene índice impar; no se afirma índice
   igual a 1).
3. **Cubierta de cuadrado general:** no se afirma ausencia global de
   puntos racionales no triviales en la cubierta
   `β²=\frac{\alpha-x}{\alpha}` sobre `E`.
