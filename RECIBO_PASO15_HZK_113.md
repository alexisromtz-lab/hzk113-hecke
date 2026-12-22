# Recibo — Paso 15: frontera Weil exhaustiva, familia de octicas pares y cociclo de signos (H_ZK_113)

Fecha: 2026-12-21
Script de certificados: `hzk113_paso15_familias.py` (Python puro; usa
`hzk113_paso6_final` y `hzk113_paso10_final` para factorizacion mod `q` y
la ley de dos caracteres). Salida: `salida_paso15_familias.txt`.
Los 69 hashes previos quedan intactos; se añaden tres lineas nuevas a
`SHA256SUMS.txt` (verificado con `shasum -a 256 -c`, manifiesto **72/72 OK**).
No se toca ningun repo de producto, ni `v0.4.0`, ni `TANDA_2`.

## 0. Resumen en cinco lineas

1. **Weil d=2 exhaustivo.** Los enteros `(a,c)` que pueden ser coeficientes
   de una cuadratica plegada `g(Y)=Y^2+aY+c` de un factor de Frobenius
   sobre `F_5` son exactamente **129**. Entre ellos la ley de dos caracteres
   predice **solo dos C4**: `(5,5)` y `(-5,5)` (ambos irreducibles mod 2,
   `[delta]=[N]=5`, `delta=5`, `N=125`). Son exactamente los dos testigos
   `H1,H2` del Paso 14; el resto de los 129 es V4 (47) o D4 (80).
2. **Familia de octicas pares `g(Y)=Y^4-sY^2+p`.** Con `Delta=s^2-4p`
   no cuadrado y `K_f=Q(sqrt(Delta))`, el grupo se controla por dos rangos:
   `ru = rango <[u1],[u2]>` y `rv = rango <[d1],[d2]> mod <u1,u2>`, con
   `d_i=u_i-20`. Entonces `|Gal(g)|=2^(1+ru)`, `|V|=2^rv` y
   `|Gal(P8)|=2^(1+ru+rv)`. El tipo de `Gal(g)` es C2 (ru=0), V4/C4 (ru=1,
   segun `[p]=1` o `[p]=[Delta]`) o D4 (ru=2).
3. **Criterio de colapso de `V`.** El colapso `t_q = [q in <u1,u2>]` con
   `q=f(20)=p-20s+400` equivale a `[q] in <[p],[Delta]>` en `Q^x/Q^x2`
   (0 discrepancias en los 792 pares del censo).
4. **Censo en `|s|<=12, |p|<=25`:** 792 pares validos, exactamente **8
   estratos** `(tipo, ru, rv)`; todos realizados. El miembro conocido
   `(s,p)=(23,107)` del Paso 14 cae en el estrato generico `D4/ru=2/rv=2`
   de orden 32.
5. **Modelo exacto y cociclo.** Se construye `L=K_f(sqrt(u1),sqrt(u2),
   sqrt(d1),sqrt(d2))=K_f(sqrt(beta_1),...,sqrt(beta_m))` con base de clases
   independiente y se enumera `Gal(L/Q)` como permutaciones de las 8 raices
   `T`: `|Gal(L/Q)|=2^(1+m)`. El modelo reproduce las frecuencias de
   Chebotarev (primos `q<=1000`) en un representante de cada estrato
   (`chi2<=3.24`). En `(-12,8)` aparece un cociclo no partido: `d1~u2`,
   `d2~u1`, por lo que la transposicion `1^2*2` de `Gal(g)` sube como `2^4`
   y no como `1^4*2^2`.

## 1. Frontera Weil exhaustiva en d=2 (Seccion A)

Cota de Weil para las raices `y_i` de `g(Y)=Y^2+aY+c`: `|y_i|<=2sqrt(5)`.
Ambas raices estan en ese intervalo si y solo si

```
a^2-4c >= 0,   |a| <= 4sqrt(5),   c+20 >= 2sqrt(5)|a|.
```

Censo entero exhaustivo (la cota acota `|a|<=8` y `|c|<=20`):

```
pares enteros admisibles: 129
tipos: V4 47, D4 80, C4 2
con certificado de irreducibilidad: V4 29, D4 52, C4 2
certificados: C4/mod 2, V4/Q_divisors 29, V4/None 18, D4/mod 52, D4/None 28
C4 admisibles: (-5,5) [delta=5,N=125,mod 2], (5,5) [delta=5,N=125,mod 2]
```

Los 46 sin certificado de irreducibilidad incluyen los casos de frontera
(`delta=0`: 9; `N=0`: 1) y polinomios reducibles; ninguno es C4 (la ley de
dos caracteres solo da C4 en los dos anteriores). Los cinco cuarticos del
Paso 10 estan todos en el censo:

| cuartico | `(a,c)` | `delta` | `N` | tipo |
| --- | --- | --- | --- | --- |
| `Q1` | `(0,-6)` | 24 | 196 | V4 |
| `Q2` | `(-4,2)` | 8 | 164 | D4 |
| `Q3` | `(0,-8)` | 32 | 144 | V4 |
| `Q4` | `(-1,-10)` | 41 | 80 | D4 |
| `Q5` | `(-2,-5)` | 24 | 145 | D4 |

Lectura: la frontera del Paso 14 ya no es solo "de los cuatro objetivos de
Pell, dos son admisibles". Es un teorema exhaustivo en `d=2`: **todo** factor
cuadratico plegado admisible sobre `F_5` cae en los 129 pares, y el estrato
`C4` realizable es exactamente `{(5,5),(-5,5)}` = `{H1,H2}`.

## 2. Familia de octicas pares: ley de dos rangos (Seccion B)

Familia `g(Y)=f(Y^2)`, `f(u)=u^2-su+p`, `Delta=s^2-4p>0` no cuadrado.
`u_1,2=(s+-sqrt(Delta))/2` en `K_f=Q(sqrt(Delta))`, `d_i=u_i-20`,
`q=f(20)=p-20s+400`. En `K_f^x/(K_f^x)^2`:

```
ru = dim <[u1],[u2]>
rv = dim <[d1],[d2]> / (<[u1],[u2]> inter ...)  ==  rango de <[d1],[d2]> mod <u1,u2>
m = ru + rv = dim <[u1],[u2],[d1],[d2]>
```

Resultados exactos (por grados de cuerpo):

```
[K_f:Q] = 2
[K_g:K_f] = 2^ru  (K_g = splitting de g = K_f(sqrt u1, sqrt u2))
[L:K_g] = 2^rv    (L = splitting de P8 = K_g(sqrt d1, sqrt d2))
=> |Gal(g)| = 2^(1+ru),  |V| = 2^rv,  |Gal(P8)| = 2^(1+ru+rv).
```

Tipo de `Gal(g)`:

- `ru=0` (equivale `u1,u2` cuadrados en `K_f`): **C2**.
- `ru=1` (equivale `p` cuadrado en `K_f`): **V4** si `[p]=1` en
  `Q^x/Q^x2`; **C4** si `[p]=[Delta]`.
- `ru=2` (equivale `p` no cuadrado en `K_f`): **D4**.

Colapso del nucleo `V` (se comprueba `t1=t2` en todo el censo):

- `t_q = [q in <u1,u2>]`, y `rv=2` si `t_q` es falso;
- `rv=1` si `t_q` verdadero y `d1` no esta en `H=<u1,u2>`;
- `rv=0` si `d1` esta en `H`.

Censo `|s|<=12, |p|<=25`: **792 pares validos, 8 estratos**:

| estrato (tipo,ru,rv) | `|Gal(g)|` | `|V|` | `|Gal(P8)|` | cuenta | representante | `t=(t1,tq)` |
| --- | --- | --- | --- | --- | --- | --- |
| `C4,1,0` | 4 | 1 | 4 | 1 | `(-10,5)` | `(T,T)` |
| `C2,0,2` | 2 | 4 | 8 | 10 | `(3,1)` | `(F,F)` |
| `D4,2,0` | 8 | 1 | 8 | 6 | `(-12,8)` | `(T,T)` |
| `V4,1,1` | 4 | 2 | 8 | 2 | `(11,16)` | `(F,T)` |
| `C4,1,2` | 4 | 4 | 16 | 11 | `(-12,18)` | `(F,F)` |
| `D4,2,1` | 8 | 2 | 16 | 24 | `(-12,-15)` | `(F,T)` |
| `V4,1,2` | 4 | 4 | 16 | 42 | `(-12,1)` | `(F,F)` |
| `D4,2,2` | 8 | 4 | 32 | 696 | `(-12,-25)` | `(F,F)` |

`t_q` coincide con `[q] in <[p],[Delta]>` en `Q^x/Q^x2` en los 792 casos
(span `{1,[p],[Delta],[[p][Delta]]}`): 0 discrepancias.

El miembro `(s,p)=(23,107)` (`Delta=101`) cae en `D4,2,2`: `|V|=4`,
`|Gal(P8)|=32`, exactamente el resultado del Paso 14.

## 3. Modelo exacto de `L` y validacion Chebotarev (Seccion C)

Se elige una base de clases independientes `beta_1..beta_m` en
`K_f^x/(K_f^x)^2` y se representa `L=K_f(sqrt(beta_1),...,sqrt(beta_m))`.
Las 8 raices `T=(eps*U_i+eta*D_i)/2` se escriben en la base de monomios
`M_v=prod beta_k^{v_k/2}`; se actua por los `2^m` cambios de signo de las
`B_k=sqrt(beta_k)` y por una elevacion `tau_0` de la conjugacion
`sqrt(Delta) -> -sqrt(Delta)`. Se verifican `2^(m+1)` permutaciones de las
8 raices (igual al grado de `L/Q`).

Validacion frente a `factor_degrees_mod(P8,q)` para primos `q<=1000`
(`n ~ 163-165` primos squarefree por representante):

| estrato | rep | `m` | `|Gal|` | `chi2` | soporte pred = obs |
| --- | --- | --- | --- | --- | --- |
| `C2,0,2` | `(3,1)` | 2 | 8 | 1.34 | `{1^8, 2^2*1^4, 2^4, 4^2}` |
| `C4,1,0` | `(-10,5)` | 1 | 4 | 0.75 | `{1^8, 2^4, 4^2}` |
| `C4,1,2` | `(-12,18)` | 3 | 16 | 1.50 | `{1^8, 2^2*1^4, 2^4, 4^2}` |
| `D4,2,0` | `(-12,8)` | 2 | 8 | 2.40 | `{1^8, 2^4, 4^2}` |
| `D4,2,1` | `(-12,-15)` | 3 | 16 | 1.04 | `{1^8, 2^2*1^4, 2^4, 4^2}` |
| `D4,2,2` | `(23,107)` | 4 | 32 | 3.24 | `{1^8, 2^2*1^4, 2^4, 4^2}` |
| `V4,1,1` | `(11,16)` | 2 | 8 | 0.11 | `{1^8, 2^4}` |
| `V4,1,2` | `(-12,1)` | 3 | 16 | 1.54 | `{1^8, 2^2*1^4, 2^4, 4^2}` |

Frecuencias exactas del modelo (Chebotarev) para los representantes (las
mismas que salen en `salida_paso15_familias.txt`):

- `C4,1,0`: `1^8:1/4, 2^4:1/4, 4^2:1/2` (orden 4)
- `D4,2,0`: `1^8:1/8, 2^4:5/8, 4^2:1/4` (orden 8)
- `V4,1,1`: `1^8:1/8, 2^4:7/8`
- `D4,2,1`: `1^8:1/16, 2^2*1^4:1/8, 2^4:9/16, 4^2:1/4`
- `D4,2,2`: `1^8:1/32, 2^2*1^4:3/16, 2^4:13/32, 4^2:3/8`
- `C2,0,2`: `1^8:1/8, 2^2*1^4:1/4, 2^4:3/8, 4^2:1/4`
- `C4,1,2`: `1^8:1/16, 2^2*1^4:1/8, 2^4:5/16, 4^2:1/2`
- `V4,1,2`: `1^8:1/16, 2^2*1^4:1/8, 2^4:9/16, 4^2:1/4`

**Colision de soporte (ley transversal, ahora dentro de una familia):**
`C4,1,0` (orden 4) y `D4,2,0` (orden 8) tienen el **mismo soporte**
`{1^8,2^4,4^2}`; las frecuencias (`1/4,1/4,1/2` vs `1/8,5/8,1/4`) y el orden
los separan. Los otros seis estratos comparten el soporte de cuatro tipos.
Volver a la leccion del Paso 14: el soporte de tipos no basta; la frecuencia
y la estructura de cuerpo deciden.

**Cociclo de signos.** En `(-12,8)` (`D4, rv=0`, `|Gal|=8`), las clases
`d1,d2` caen en `H=<u1,u2>` con exponentes:

```
d1 en H con (u1^a u2^b): [(0,1)]   => d1 ~ u2
d2 en H con (u1^a u2^b): [(1,0)]   => d2 ~ u1
```

Por tanto el subgrupo de `W(C_4)` que actua sobre las 8 raices no es el
producto partido `D4 x <1>`: la transposicion `1^2*2` de `Gal(g)` (que
cambia el signo de `U1`) cambia simultaneamente el signo de `D2`, y su
levantamiento tiene tipo `2^4`, no `1^4*2^2`. El modelo partido predecia
`2^2*1^4` con frecuencia 1/4; el modelo exacto de `L` y los primos dan 0.
El cociclo es un invariante nuevo, invisible al orden del grupo, que se lee
en la clase de `d_i` dentro de `<[u1],[u2]>`.

## 4. Conexiones y proyeccion

- **Mismo punto de ramificacion `20=(2sqrt(5))^2`.** El mapa de Joukowsky
  `T -> Y=T+5/T` tiene puntos de ramificacion `Y=+-2sqrt(5)`; los caracteres
  son `sqrt(Y^2-20)`. En `d=2`, la admisibilidad Weil es exactamente la
  condicion de que las raices `y_i` de `g` vivan en la imagen real del
  intervalo; en la familia par, `d_i=u_i-20` y `q=f(20)=d1*d2`. El mismo
  `20` gobierna la frontera Weil (Seccion A) y los dos rangos de la familia
  (Seccion B). Es la conexion que faltaba entre los dos frentes.
- **Proyeccion de dos rangos.** La descomposicion del espacio de Kummer
  `span([u1],[u2],[d1],[d2])` en `(ru,rv)` es una proyeccion natural:
  `ru` es la parte visible en `g` (`Gal(g)`), `rv` la parte relativa del
  nucleo `V`. El orden total se factoriza `2^(1+ru+rv)`, y cada estrato se
  lee por `(tipo de Gal(g), rv)`. Los conteos del censo son proyecciones
  de la misma ley; no hay leyes nuevas por estrato.
- **Proyeccion editorial (`HZK_113`).** El teorema `d=2` se refuerza con la
  frontera Weil exhaustiva (129 pares, 2 C4 = H1/H2) y la familia de
  octicas pares da una seccion `d=4` con ley exacta de grupos (8 estratos,
  orden `2^(1+ru+rv)`), colision de soportes y cociclo de signos. Queda
  declarado como abierto: el cociclo general `H^1` para `d>4`, la
  generalizacion `g=f(Y^k)`, y el recuento de densidades fuera de la caja
  del censo.

## 5. Limites declarados

- El censo de la familia cubre `Delta>0` no cuadrado (raices plegadas
  reales) y la caja `|s|<=12, |p|<=25`; los conteos son conteos de caja,
  no densidades. La ley de rangos se prueba por grados de cuerpo para todo
  `Delta` no cuadrado; no se afirma para `Delta` cuadrado.
- La validacion Chebotarev es empirica en primos `q<=1000`; el modelo de
  permutaciones y los ordenes de grupo son exactos en `K_f`.
- La equivalencia `t_q` con `[q] in <[p],[Delta]>` se verifico en los 792
  pares del censo (0 fallos); su prueba general se deja como linea corta.
- El censo Weil `d=2` usa la cota de Weil necesaria; los 129 pares son
  admisibles por desigualdades, no se afirma que los 129 aparezcan todos
  en una curva del corpus (solo los cinco Q1..Q5 y los dos C4 H1,H2 estan
  realizados).

## 6. Archivos nuevos

- `hzk113_paso15_familias.py`
- `salida_paso15_familias.txt`
- `RECIBO_PASO15_HZK_113.md`

Se añaden sus SHA-256 a `SHA256SUMS.txt`; manifiesto **72/72 OK**.
