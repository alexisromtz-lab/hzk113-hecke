# Recibo — Paso 16: generalizacion `4ℓ`, falsadores y criterio corregido por residuo racional (H_ZK_113)

Fecha: 2026-12-21
Script: `hzk113_paso16_generalizacion.py`. Salida:
`salida_paso16_generalizacion.txt`.
Los 72 hashes previos quedan intactos; se añaden tres lineas nuevas a
`SHA256SUMS.txt` (verificado con `shasum -a 256 -c`, manifiesto **75/75 OK**).
No se toca ningun repo de producto.

## 0. Resumen

1. **Generalizacion `20 -> 4ℓ`.** Para todo primo `ℓ`, con
   `g(Y)=Y^4-sY^2+p`, `u_1,2=(s±sqrt(Delta))/2`, `d_i=u_i-4ℓ`,
   `q=f(4ℓ)=p-4ℓ s+16ℓ^2`, el polinomio plegado es
   `P_ℓ(T)=T^4 g(T+ℓ/T)` con
   `T^8+(4ℓ-s)T^6+(6ℓ^2-2sℓ+p)T^4+(4ℓ^3-sℓ^2)T^2+ℓ^4`.
   La torre de Kummer `L=K_f(sqrt(u1),sqrt(u2),sqrt(d1),sqrt(d2))` tiene
   `[L:K_f]=2^(ru+rv)`, y por tanto
   `|Gal(g)|=2^(1+ru)`, `|V|=2^rv`, `|Gal(P_8)|=2^(1+ru+rv)`
   **sin cambiar una linea**: la ley de orden es algebraica e independiente
   de `ℓ`; no se encontro ningun falsador de ella.
2. **El criterio racional simple `[q] ∈ <[p],[Delta]>` SI se falsa.**
   Contraejemplos explicitos (todos con `p` cuadrado racional y `t_q`
   verdadero, pero el span viejo falso) en
   `ℓ=2: (7,4)`, `ℓ=3: (51,576)`, `ℓ=5: (16,16)` y `(19,1)`,
   `ℓ=7: (23,36)`, `ℓ=13: (17,36)`.
   En todos ellos el criterio viejo predice `rv=2` (orden 16) y el exacto
   da `rv=1` (orden **8**); todos son `V4/ru=1`, `t=(False,True)`.
3. **Criterio corregido (residuo racional `r`).**
   Si `p` no es cuadrado racional: `q∈H <=> [q]∈<[p],[Delta]>`.
   Si `p=p0^2`: sea `r=s-2p0`; entonces `Delta=(s-2p0)(s+2p0)` y
   `u1*r=((r+sqrt(Delta))/2)^2`, luego `[u1]=[r]` en `K_f^x/K_f^x2`, y
   `q∈H <=> [q]∈<[r],[Delta]>`.
   **0 discrepancias en `6 × 2852 = 17112` casos** (caja `|s|<=25,|p|<=36`,
   `ℓ=2,3,5,7,11,13`); el criterio viejo falla en 5 de esos casos.
4. **Modelo exacto generalizado `ModelL` + Chebotarev con `P_ℓ`.**
   En `q<=1000` primos, `chi2<=4.74` en 5 casos de prueba; los falsadores
   en `ℓ=2,5,7` caen en `|Gal|=8` con soporte `{1^8,2^4,4^2}` (no en 16).
5. **Invariante nuevo y proyeccion.** El residuo `r=s-2sqrt(p)` es una
   clase racional **unaria** de `u1` que solo existe en la subfamilia
   `p=cuadrado`; el criterio del Paso 15 veia solo la clase binaria
   `[p]=[u1][u2]`. El invariante nuevo es `r`.

## 1. Generalizacion `4ℓ` y censo (Seccion A)

Para `T -> T+ℓ/T` los puntos de ramificacion son `Y^2=4ℓ`; los desplazamientos
son `d_i=u_i-4ℓ` y la norma es `q=f(4ℓ)=d1 d2`. La torre `L` que contiene
las 8 raices `T=(ε√u_i+η√d_i)/2` es la misma de siempre, solo cambia el
centro `20 -> 4ℓ`. En `L` se generan `U_i,D_i` desde las raices, luego
`K_f=L∩Q(sqrt(Delta))` y la formula de grados da

```
[K_f:Q] = 2,  [K_g:K_f] = 2^ru,  [L:K_g] = 2^rv
=> |Gal(g)| = 2^(1+ru), |V| = 2^rv, |Gal(P8)| = 2^(1+ru+rv).
```

Censo principal en `|s|<=12, |p|<=25` (792 pares validos por `ℓ`):

| `ℓ` | `4ℓ` | validos | estratos | fallos criterio viejo | fallos criterio corregido |
| --- | --- | --- | --- | --- | --- |
| 2 | 8 | 792 | 11 | 1 | 0 |
| 3 | 12 | 792 | 9 | 0 | 0 |
| 5 | 20 | 792 | 8 | 0 | 0 |
| 7 | 28 | 792 | 7 | 0 | 0 |
| 11 | 44 | 792 | 6 | 0 | 0 |
| 13 | 52 | 792 | 6 | 0 | 0 |

`ℓ=5` reproduce los 8 estratos del Paso 15; al cambiar `ℓ` cambian las clases
de `d_i=u_i-4ℓ` y con ellas el numero de estratos (11, 9, 8, 7, 6, 6).
El miembro `(23,107)` (`Delta=101`) queda en `D4/ru=2/rv=2`, orden 32, en
todos los `ℓ` probados (su `q` no cae en el colapso).

La afirmacion del Paso 15 "0 discrepancias en 792" era cierta **en esa caja**
(`ℓ=5`, `|s|<=12, |p|<=25`), pero no es universal: al ampliar `s` aparecen
falsadores incluso en `ℓ=5`, ver seccion 2.

## 2. Falsadores del criterio racional simple (Seccion B)

Caja `|s|<=25, |p|<=36` (2852 pares validos por `ℓ`):

| `ℓ` | validos | fallos criterio viejo | fallos criterio corregido |
| --- | --- | --- | --- |
| 2 | 2852 | 1 | 0 |
| 3 | 2852 | 0 | 0 |
| 5 | 2852 | 2 | 0 |
| 7 | 2852 | 1 | 0 |
| 11 | 2852 | 0 | 0 |
| 13 | 2852 | 1 | 0 |

Detalle de los cinco falsadores de la caja (todos `V4/ru=1`, `t_q=True`,
`t1=False`, `rv=1`; el criterio viejo daba `rv=2` y orden 16):

| `ℓ` | `s` | `p` | `Delta` | `q=f(4ℓ)` | `r` | `ru` | `rv` | tipo | orden | `old_span` | orden viejo |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| 2 | 7 | 4 | 33 | 12 | 3 | 1 | 1 | V4 | 8 | False | 16 |
| 5 | 16 | 16 | 192 | 96 | 2 | 1 | 1 | V4 | 8 | False | 16 |
| 5 | 19 | 1 | 357 | 21 | 17 | 1 | 1 | V4 | 8 | False | 16 |
| 7 | 23 | 36 | 385 | 176 | 11 | 1 | 1 | V4 | 8 | False | 16 |
| 13 | 17 | 36 | 145 | 1856 | 5 | 1 | 1 | V4 | 8 | False | 16 |

Busqueda dirigida (`s∈[-100,100]`, `p=p0^2`, `p0<=50`):

- `ℓ=3`: 6 falsadores; primeros
  `(51,576,Delta=297,q=108,r=3)`, `(59,676,777,112,r=7)`,
  `(63,625,1469,13,r=13)`, `(84,1296,1872,432,r=3)`, ...
- `ℓ=7`: 7 falsadores; primeros
  `(23,36,385,176,r=11)`, `(26,16,612,72,r=2)`,
  `(32,144,448,32,r=2)`, `(42,400,164,8,r=2)`, ...
- En `ℓ=5` tambien aparecen ampliando `p`: por ejemplo
  `(s,p)=(22,64)` (`Delta=228, q=f(20)=24, r=6`).

**Certificado algebraico en `ℓ=7`, `(s,p)=(23,36)`:**

```
Delta = 385 = (23-12)(23+12) = 11*35,  r = s-2*p0 = 11
u1 = (23 + sqrt(385))/2
u1 * 11 = ((11 + sqrt(385))/2)^2      => [u1] = [11] en K_f^x/K_f^x2
q = f(28) = 176 = 16*11               => [q] = [11] = [u1]  => q in H
pero [q] = 11 no esta en <[p]=[36]=1, [Delta]=[385]> = {1,385}
=> rv exacto = 1, |Gal(P8)| = 8; el criterio viejo daria 16.
```

Por que el viejo criterio falla justo aqui: `p=36` es cuadrado racional,
`[u1]` es una clase racional no trivial, y `q` cae en la misma clase; el
span `{[1],[Delta]}` solo mira las clases triviales modulo `Delta`.

## 3. Criterio corregido por el residuo racional (Seccion C)

Sea `K_f=Q(sqrt(Delta))`, `H=<[u1],[u2]> <= K_f^x/K_f^x2`, `q=f(4ℓ)`
racional, y `bar(q)` la clase de `q` en `K_f`.

- Si `p` no es cuadrado racional, `u1` no puede tener clase racional:
  si `u1 = r*w^2` con `r∈Q^x`, entonces `Norm(u1)=p=r^2 Norm(w)^2` seria
  cuadrado racional. Entonces las clases racionales de `H` son solo `0` y
  `[p]`, y `q∈H <=> [q]∈<[p],[Delta]>` en `Q^x/Q^x2`.
- Si `p=p0^2`, se define `r=s-2p0`. La identidad exacta
  `Delta=(s-2p0)(s+2p0)` da

  ```
  ((r+sqrt(Delta))/2)^2 = (r^2+Delta+2r sqrt(Delta))/4
                        = r(s+sqrt(Delta))/2 = r*u1,
  ```

  luego `[u1]=[r]` en `K_f^x/K_f^x2`. Ademas `[u2]=[p]+[u1]=[u1]`, de modo
  que `H={0,[r]}` y `q∈H <=> [q]∈<[r],[Delta]>` en `Q^x/Q^x2`.

Verificacion: `6 primos × 2852 pares = 17112` casos; el criterio viejo tiene
5 fallos, el corregido **0**. La ley de orden
`|Gal(P8)|=2^(1+ru+rv)` no se falsa: lo unico que se corrige es el atajo
para calcular `rv` cuando `p` es cuadrado racional. En los cinco falsadores
de la caja se pasa de `rv=2` a `rv=1`, y el orden de 16 baja a 8.

## 4. Modelo exacto generalizado y Chebotarev (Seccion D)

`ModelL(s,p,ℓ)` es la misma construccion de `L` sobre `K_f` que el Paso 15,
con `d_i=u_i-4ℓ` y `T=(ε√u_i+η√d_i)/2`. Se validan las permutaciones de las
8 raices de `P_ℓ` contra `factor_degrees_mod(P_ℓ,q)` para primos `q<=1000`:

| `(s,p)` | `ℓ` | tipo | `m` | orden | `chi2` | soporte pred = obs |
| --- | --- | --- | --- | --- | --- | --- |
| `(7,4)` | 2 | falsador V4 rv1 | 2 | 8 | 1.19 | `{1^8,2^4,4^2}` |
| `(16,16)` | 5 | falsador V4 rv1 | 2 | 8 | 0.83 | `{1^8,2^4,4^2}` |
| `(23,36)` | 7 | falsador V4 rv1 | 2 | 8 | 3.21 | `{1^8,2^4,4^2}` |
| `(23,107)` | 3 | generico D4 rv2 | 4 | 32 | 4.74 | `{1^8,2^2*1^4,2^4,4^2}` |
| `(23,107)` | 7 | generico D4 rv2 | 4 | 32 | 3.92 | `{1^8,2^2*1^4,2^4,4^2}` |

Frecuencias exactas del modelo para los falsadores (`|Gal|=8`):
`1^8:1/8, 2^4:5/8, 4^2:1/4`. El criterio viejo (`rv=2`, `|Gal|=16`) predice
un soporte con el tipo `2^2*1^4` ausente en los datos; el modelo exacto
coincide con los primos y confirma el orden 8.

## 5. Proyeccion, invariante nuevo y limites

- **Invariante nuevo (`r` unario).** Cuando `p=p0^2`, `Delta` se factoriza
  racionalmente como `(s-2p0)(s+2p0)`, y la clase `r=[s-2p0]` entra en `H`
  como la clase racional de `u1`. El criterio del Paso 15 solo veia la clase
  binaria `[p]=[u1][u2]`; la subfamilia `p=cuadrado` expone esta clase
  unaria que el atajo racional omitia. En el lenguaje de ramificacion,
  `r` es la clase de uno de los dos factores de `Delta` sobre `sqrt(p)`.
- **Lo que sobrevive y lo que cambia.** La ley de dos rangos
  `|Gal(P8)|=2^(1+ru+rv)` y la torre `4ℓ` se mantienen intactas (prueba
  por grados, sin falsadores). Cambia solo la formula cerrada de `t_q`
  cuando `p` es cuadrado racional: usar `<[r],[Delta]>` en lugar de
  `<[p],[Delta]>`.
- **Proyeccion editorial.** Para `HZK_113` v1.0 conviene reemplazar en el
  teorema de dos rangos el criterio viejo por el criterio corregido
  (o declararlo valido solo cuando `p` no es cuadrado racional / `r` es
  trivial modulo `Delta`), y añadir el falsador `(ℓ=7,s=23,p=36)` como
  testigo de la subfamilia `V4/rv=1`.
- **Limites.** El censo de la Seccion B es una caja (`|s|<=25,|p|<=36`,
  6 primos); la busqueda dirigida es `s∈[-100,100], p0<=50` para `ℓ=3,7`.
  La correccion del criterio se deduce con la identidad exacta de arriba y
  se verifica en los 17112 casos del censo; no se afirma que la caja agote
  todos los falsadores. La validacion Chebotarev es empirica en `q<=1000`;
  los ordenes de grupo y las identidades en `K_f` son exactos.

## 6. Archivos nuevos

- `hzk113_paso16_generalizacion.py`
- `salida_paso16_generalizacion.txt`
- `RECIBO_PASO16_HZK_113.md`

Se añaden sus SHA-256 a `SHA256SUMS.txt`; manifiesto **75/75 OK**.
