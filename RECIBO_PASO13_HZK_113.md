# Recibo — Paso 13: cierre quirúrgico (H_ZK_113)

Fecha: 2026-12-21
Script: `hzk113_paso13_cierre.py` (Python puro + SymPy para factorizar y
`galois_group`). Salida: `salida_paso13_cierre.txt`.
Se añaden tres líneas a `SHA256SUMS.txt`; el manifiesto queda en **62/62 OK**.
No se toca ningún repo de producto, `v0.4.0`, `TANDA_2`, Show HN ni las 59
huellas previas.

## 0. Dos correcciones de precisión

1. **`a_encadenadas` no es `S_3×C_2`.** La tabla compacta del Paso 11 la
   marcaba como `<1>` (orden 12), pero la salida completa
   (`salida_paso11_C_full.txt`, líneas 34–45) dice:

   ```
   perfil: {'6':6,'1^2*4':5,'2*4':3,'3^2':3,'1^2*2^2':4,'2^3':2}
   0/<1>/sum0: contiene_observado=False
   full: contiene_observado=True  ->  orden 48
   ```

   Es `W(C_3)` completa. La **séxtica excepcional** es `sweep_23_2->3`
   (`[1,2,3,12,15,50,125]`, `g=[-8,-12,2,1]`, `N=-256`, `<1>`/12). Las dos
   comparten `N=-256`; la norma no las distingue.

2. **`V=0` en la óctica par no está demostrado.** El perfil
   `{4^2:8, 2^4:12, 1^4*2^2:2}` es exactamente el conjunto de tipos de
   `D4` (orden 8) **y** de `D4×C_2` (orden 16): la acción sobre las 8 raíces
   es la misma, así que el perfil no separa `V=0` de `V=C_2`. Que
   `Gal(P_8)` coincida con `Gal(g)=D4` es plausible, pero para afirmarlo
   hace falta un resolvente de grado 8 o factorizar sobre el cuerpo de
   escisión de `g`. Lo que sí es forzoso es `N=f(20)^2`.

## 1. Paridad: por qué `N=2209` era inevitable (Sección A)

Si `g(Y)=f(Y^2)` con `f` de grado `d`, entonces

```
N_d = Res(g, Y^2-20) = ∏_{i=1}^{d} (u_i-20)^2 = f(20)^2.
```

Para `g=Y^4-23Y^2+107`, `f(u)=u^2-23u+107` y `f(20)=47`, luego
`N_4=47^2=2209`. **No es `sum0`**: es el artefacto de paridad de `g`.

Filtro refinado de `sum0`:

> `Gal(g)=S_d`, **`g` no par**, `N_d` cuadrado y **sin** split `[d,d]`
> sobre ningún `Q(√c)`.

Resultado sobre los 30 factores de grado 6/8 del corpus y del barrido liso:

| factor | `N` | `g` par | `Gal(g)` | twist | categoría |
| --- | --- | --- | --- | --- | --- |
| `sweep_6_3->2` | 4096 | no | 24 | -1 | `S_4×C_2` |
| `sweep_2_2->4` | 2209 | **sí** | 8 | — | paridad (excluido) |
| `sweep_21_2->1` | 4096 | no | 24 | -3 | `S_4×C_2` |

**0 candidatos `sum0` verdaderos.** El falsador sigue abierto.

## 2. `H_TWIST_2POT`: sobrevive, pero la 2-potencia no es suficiente (Sección B)

| caso | `d` | `N` | factorización | twist | grupo |
| --- | --- | --- | --- | --- | --- |
| séxtica `sweep_23_2->3` | 3 | -256 | `-2^8` | **-1** | `<1>`/12 |
| óctica `sweep_6_3->2` | 4 | 4096 | `2^12` | **-1** | `<1>`/48 |
| óctica `sweep_21_2->1` | 4 | 4096 | `2^12` | **-3** | `<1>`/48 |
| séxtica `a_encadenadas` | 3 | -256 | `-2^8` | — | **full/48** |
| séxtica `c_ciclo` | 3 | -1024 | `-2^10` | — | **full/48** |
| óctica `sweep_1_4->1` | 4 | 720 | `2^4·3^2·5` | — | **full/384** |
| óctica `sweep_8_4->3` | 4 | 2000 | `2^4·5^3` | — | **full/384** |

Lectura:

- Los **3/3** `S_d×C_2` cumplen `N=±2^{4d-4}` y `c∈{-1,-3}`. La hipótesis
  **no se refuta** en el corpus.
- `a_encadenadas` (`N=-256`) y `c_ciclo` (`N=-1024`) son `W(C_3)`
  completas: **la 2-potencia no implica `S_d×C_2`**. La misma norma `-256`
  aparece en una excepcional y en una genérica; el perfil y la clase
  constante son los que deciden.
- Las ócticas `N=720` y `N=2000` son `W(C_4)` completas, con primos 3 y 5;
  no son `S_4×C_2`, así que no refutan la hipótesis en su forma de una sola
  dirección. El exponente exacto `4d-4` es empírico (3 casos), no una ley.
- **Falsador pendiente:** un `S_d×C_2` con `N` divisible por un primo
  `p≥7`, o con split `[d,d]` sobre un `c∉{-1,-3}`.

## 3. `C4` de Pell: exacto a nivel `P_1` (Sección C)

`P_1(T)=T^4+aT^3+(c+10)T^2+5aT+25`, con `δ=a^2-4c` y
`N=(c+20)^2-20a^2`:

| `(a,c)` | `δ` | `[δ]` | `N` | `[N]` | `Gal(P_1)` | `P_1` |
| --- | --- | --- | --- | --- | --- | --- |
| `(-15,49)` | 29 | 29 | 261 | 29 | **C4** | `[25,-75,59,-15,1]` |
| `(-30,184)` | 164 | 41 | 23616 | 41 | **C4** | `[25,-150,194,-30,1]` |
| `(5,5)` | 5 | 5 | 125 | 5 | **C4** | `[25,25,15,5,1]` |
| `(-5,5)` | 5 | 5 | 125 | 5 | **C4** | `[25,-25,15,-5,1]` |

Los cuatro cumplen `[N]=[δ]≠1`; `sympy.galois_group` devuelve orden 4 (C4)
en los cuatro. Son la primera construcción **diseñada** de `C4` en la
familia, no encontrada por barrido.

**Frontera declarada:** son `C4` exactos a nivel `P_1`, pero **no** están en
los 13 miembros ni en el barrido liso; no son todavía curvas lisas del árbol
base. La realización (ajustar `c33` y reconstruir) es la única pieza abierta
del `C4`.

## 4. Recomendación estratégica (Paso 14)

No ampliar el barrido indefinidamente. Tres frentes, en este orden:

1. **Realizar el `C4` de Pell como curva lisa.** Es el resultado más
   concreto y el que cierra la caza del `C4` con un teorema de existencia
   constructivo. Usar la reconstrucción de `P_1` desde los 32 parámetros y
   `c33` como perilla; verificar lisitud con Buchberger antes de aceptar.
2. **Buscar el `sum0` verdadero** con el filtro refinado:
   `Gal(g)=S_d`, `g` no par, `N_d` cuadrado, sin split `[d,d]`. Si aparece,
   el grupo tendrá orden 24 (`d=3`) o 192 (`d=4`) y tipos extra frente a
   `S_d×C_2`. Es el falsador de grado alto que falta.
3. **Decidir `V` de la óctica par** (0 o `C_2`) con un resolvente de grado 8
   o factorizando sobre el cuerpo de escisión de `g`. Es una precisión, no
   un estrato nuevo; no debe bloquear la publicación.

Publicación (`HZK_113`, Salida 3): mantener el guion acotado.

- **Teorema `d=2`:** clasificación exacta por `([δ],[N])`, 557/557 sin
  discrepancias. Añadir los `C4` de Pell como ejemplos constructivos
  (con la frontera de lisitud declarada).
- **Sección `d=3,4`:** criterio dual corregido (`sum0` vs `S_d×C_2` vía
  clase constante `c`), tres twists verificados en `Q(i)` y `Q(√-3)`, y la
  óctica par `D4` como **proyección pequeña** (`V=0` o `C_2`, explícitamente
  abierto). La corrección de `a_encadenadas` debe entrar en la tabla.
- **Lo exploratorio** (`H_TWIST_2POT`, exponente `4d-4`, `V`) va marcado
  como conjetura con falsador, no como teorema.

## 5. Archivos nuevos

- `hzk113_paso13_cierre.py`
- `salida_paso13_cierre.txt`
- `RECIBO_PASO13_HZK_113.md`
