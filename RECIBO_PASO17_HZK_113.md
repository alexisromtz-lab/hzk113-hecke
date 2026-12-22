# Recibo — Paso 17: diccionario completo en los dos puntos `0` y `4ℓ` (H_ZK_113)

Fecha: 2026-12-21
Script: `hzk113_paso17_diccionario.py`. Salida:
`salida_paso17_diccionario.txt`.
Los 75 hashes previos quedan intactos; se añaden tres lineas nuevas a
`SHA256SUMS.txt` (verificado con `shasum -a 256 -c`, manifiesto **78/78 OK**).
No se toca ningun repo de producto.

## 0. Resumen

1. **Cierre de H1.** El residuo unario de la fórmula general
   `α·2(A−q0) = (A−q0+B√Δ)^2` (para `α=A+B√Δ` con `Norm α=q0²`
   cuadrado racional) da una rama nueva cuando `q/p` es cuadrado:
   `r_{q/p} = 2(1−2ℓ s/p−√(q/p))`.
2. **Criterio completo de `t1` (y de `t_q`)** usando
   `G_Q=<[p],[Δ], r_p=[s−2√p] si p=p0²>` en `Q×/Q×²`:
   - `t_q ⇔ [q]∈G_Q`;
   - si `q=q0²`: `t1 ⇔ [s−8ℓ−2q0]∈G_Q`;
   - si `q` no es cuadrado pero `q/p=q_{p0}²`: `t1 ⇔ [2(1−2ℓ s/p−q_{p0})]∈G_Q`;
   - en otro caso: `t1=False` por obstrucción de norma.
   Verificación exacta: **0 fallos en `11 primos × 2852 pares = 31 372`
   casos**; en la caja de 6 primos, `t1` tiene **0 fallos en 17 112**
   casos (`q` cuadrado: 372; `q/p` cuadrado: 410; ninguna: 16 330).
3. **Resguardo de signo.** Cambiar `√q` por `−√q` multiplica el residuo
   por el conjugado; el producto de ambos es `4ΔB²`, es decir difieren por
   la clase `[Δ]`, que ya está en `G_Q`. Además el residuo no puede
   anularse: `2(A−q0)=0` forzaría `ΔB²=0`, imposible con `Δ` no cuadrado.
4. **La estabilización en 6 es falsa.** En la caja principal:
   `ell=11,13,17 → 6`; `19,23,29 → 5`; `31 → 6`; `37 → 4`; `41,43 → 5`.
   Lo que se conserva es un **esqueleto genérico de 4 estratos con `rv=2`**
   (`C2/ru0`, `C4/ru1`, `D4/ru2`, `V4/ru1`) más colisiones esporádicas
   con `rv=0` o `rv=1`.

## 1. Lema general del residuo unario

Sea `K_f=Q(√Δ)`, `Δ>0` no cuadrado, y `α=A+B√Δ∈K_f` con
`Norm(α)=A²−ΔB²=q0²` cuadrado racional (signo de `q0` arbitrario).
Entonces

```
α · 2(A − q0) = (A − q0 + B√Δ)^2 .
```

Comprobación: el lado derecho desarrolla
`(A−q0)^2 + ΔB² + 2B(A−q0)√Δ`; usando `ΔB²=A²−q0²` la parte racional es
`2A(A−q0)`, que es exactamente el lado izquierdo. Por tanto
`[α]=[2(A−q0)]` en `K_f×/K_f×²`. Si se cambia `q0→−q0`, se obtiene la
misma clase salvo `[Δ]` porque `2(A-q0)·2(A+q0)=4(A²-q0²)=4ΔB²`.

Aplicaciones:

- `u1=(s+√Δ)/2` (divide por 2: `A=s/2, B=1/2`);
  si `p=p0²`, `Norm u1=p`, el residuo representativo es
  `2(A−p0)=s−2p0 = r_p`.
- `d1=u1−4ℓ=(s−8ℓ+√Δ)/2` (`A=(s−8ℓ)/2, B=1/2`);
  si `q=q0²`, el residuo es `s−8ℓ−2q0`.
- `β=d1/u1=1−4ℓ/u1=1−2ℓ s/p+(2ℓ/p)√Δ`;
  si `q/p=q_{p0}²`, el residuo es
  `2(Aβ−q_{p0}) = 2(1−2ℓ s/p−q_{p0})`.

## 2. Criterio completo de colapso (Secciones A y B)

Sea `H=⟨[u1],[u2]⟩` en `K_f×/K_f×²`. Las clases racionales de `H` son las
generadas por `[p]=[u1][u2]` y, si `p=p0²`, por `[r_p]=[u1]`. Al levantar
a `Q×/Q×²` (núcleo `{1,[Δ]}`) se define

```
G_Q = < [p], [Δ], r_p si p es cuadrado racional >  ⊆ Q×/Q×².
```

Entonces, para `q=f(4ℓ)`, `d1=u1−4ℓ`:

- **`t_q`**: `q∈H ⇔ [q]∈G_Q`.
  (Es el criterio corregido del Paso 16, escrito uniformemente.)
- **`t1`**:
  - si `q=q0²`: `d1` tiene clase racional `s−8ℓ−2q0`, luego
    `d1∈H ⇔ [s−8ℓ−2q0]∈G_Q`;
  - si `q` no es cuadrado racional pero `q/p=q_{p0}²`: `β=d1/u1`
    tiene norma cuadrada y clase racional `r_β=2(1−2ℓ s/p−q_{p0})`;
    como `[u1]∈H`, `d1∈H ⇔ [r_β]∈G_Q`;
  - si ninguna de las dos condiciones se cumple: `t1=False`, porque si
    `d1=u1^a u2^b w²` entonces `Norm d1=q=p^{a+b}Norm(w)^2`, lo que exige
    `[q]∈{1,[p]}`.

Verificación exacta en `|s|<=25, |p|<=36` (`2852` pares por `ℓ`):

| `ℓ` | validos | `t_q` fallos | `t1` fallos | `q_sq` | `q/p_sq` | `none` |
| --- | --- | --- | --- | --- | --- | --- |
| 2 | 2852 | 0 | 0 | 89 | 125 | 2638 |
| 3 | 2852 | 0 | 0 | 90 | 124 | 2638 |
| 5 | 2852 | 0 | 0 | 82 | 102 | 2668 |
| 7 | 2852 | 0 | 0 | 59 | 26 | 2767 |
| 11 | 2852 | 0 | 0 | 29 | 17 | 2806 |
| 13 | 2852 | 0 | 0 | 23 | 16 | 2813 |
| 17 | 2852 | 0 | 0 | 18 | 10 | 2824 |
| 19 | 2852 | 0 | 0 | 13 | 6 | 2833 |
| 23 | 2852 | 0 | 0 | 9 | 7 | 2836 |
| 29 | 2852 | 0 | 0 | 8 | 5 | 2839 |
| 31 | 2852 | 0 | 0 | 6 | 3 | 2843 |

Totales: `31 372` casos; `t_q` fallos `0`; `t1` fallos `0`; ramas
`q_sq=426`, `q/p_sq=441`, `none=30 505`.

En la subcaja de 6 primos (`ℓ=2,3,5,7,11,13`, 17 112 casos), el detalle
pedido para H1 es:

- `q` cuadrado: `372` casos (ya cubiertos por la fórmula `r_q`);
- `q` no cuadrado: `74` con `t1=True`, `16 666` con `t1=False`;
- violaciones de la condición de norma `[q]∈{1,[p]}`: **0**.

Con esto el diccionario de dos puntos queda cerrado para `t_q` y `t1`, y
`rv=0/1/2` queda determinado por completo por clases racionales.

## 3. Estratificación en primos grandes (Sección C)

Caja principal `|s|<=12, |p|<=25` (792 validos por `ℓ`):

| `ℓ` | estratos | extra sobre el núcleo genérico de 4 |
| --- | --- | --- |
| 2 | 11 | C2/r1, C4/r0, C4/r1, D4/r0, D4/r1, V4/r0, V4/r1 |
| 3 | 9 | C2/r1, C4/r1, D4/r0, D4/r1, V4/r1 |
| 5 | 8 | C4/r0, D4/r0, D4/r1, V4/r1 |
| 7 | 7 | D4/r0, D4/r1, V4/r1 |
| 11 | 6 | C2/r1, D4/r1 |
| 13 | 6 | D4/r0, D4/r1 |
| 17 | 6 | D4/r0, D4/r1 |
| 19 | 5 | D4/r1 |
| 23 | 5 | V4/r1 |
| 29 | 5 | D4/r1 |
| 31 | 6 | D4/r1, V4/r1 |
| 37 | 4 | (solo núcleo genérico) |
| 41 | 5 | V4/r1 |
| 43 | 5 | D4/r1 |

El **núcleo genérico** está formado por los cuatro estratos con `rv=2`:
`C2/ru0`, `C4/ru1`, `D4/ru2`, `V4/ru1`. Los estratos extra son colisiones
`rv=0` (colapso total de `V`) o `rv=1` (colapso parcial), que aparecen y
desaparecen según las clases racionales de `p`, `q` y `q/p` en la caja.
La hipótesis de estabilización en `6` desde `ℓ=11` queda falsada por
`ℓ=19` (5), `ℓ=23` (5), `ℓ=29` (5), `ℓ=37` (4), `ℓ=41,43` (5).

## 4. Proyección a mayores dimensiones y conexiones

- **Grado `d` y morfismo `T→T+ℓ/T`.** En grado `d` hay `d` raíces `u_i`
  y `d` desplazamientos `d_i=u_i−4ℓ`; la norma deja de ser cuadrática y la
  condición `Norm(α)=cuadrado ⇒ clase racional` deja de valer en general.
  El residuo unario se convierte en una obstrucción en `H¹(G_K, μ₂)` o en
  el cociente de clases `Q× ∩ N_{K/Q}(K×)`. El cociclo `[c]` de `(-12,8)`
  es la versión no trivial de ese dato en grado 8.
- **Esqueleto genérico + colisiones.** La estratificación deja de pensarse
  como un catálogo fijo de 8 estratos: es un núcleo genérico de 4 estratos
  (`rv=2`) más loci de colisión definidos por ecuaciones de cuadrados
  racionales en las evaluaciones `0` y `4ℓ`. Es el análogo de una
  estratificación por codimensión en espacio de parámetros y es el marco
  para no chocar al subir dimensión.
- **Lectura externa.** `Y=T+ℓ/T` es el Joukowsky rescalado: `0` y `4ℓ`
  (`Y=±2√ℓ`) son el interior y los bordes de banda; sus residuos son las
  resonancias origen-borde. En Kummer/isogenias, la fórmula
  `α·2(A−q0)=(A−q0+B√Δ)^2` da un test exacto de pertenencia a cuadrados en
  extensiones cuadráticas sin factorizar ideales. En teoría espectral de
  grafos, la disociación soporte/frecuencia del Paso 15-16 es la misma
  dualidad que separa cociclo `H¹` de rango.
- **Frontera declarada.** Queda abierto: (i) la clasificación del cociclo
  `H¹` y de los perfiles de Chebotarev más alla del soporte; (ii) la
  generalizacion `d=2` a `ℓ` arbitrario; (iii) el análogo de `r_p` para
  `d≥3`. El teorema de dos rangos con el diccionario de dos puntos ya está
  listo para congelar `HZK_113` v1.0.

## 5. Archivos nuevos

- `hzk113_paso17_diccionario.py`
- `salida_paso17_diccionario.txt`
- `RECIBO_PASO17_HZK_113.md`

Se añaden sus SHA-256 a `SHA256SUMS.txt`; manifiesto **78/78 OK**.
