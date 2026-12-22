# Recibo — Paso 12: twist constante, norma y la tercera categoría (H_ZK_113)

Fecha: 2026-12-21
Script: `hzk113_paso12_twist.py` (Python puro + SymPy para factorizar sobre
cuerpos cuadráticos). Salida: `salida_paso12_twist.txt`.
Los 56 hashes del Paso 11 quedan intactos; se añaden las líneas nuevas a
`SHA256SUMS.txt` (verificado con `sha256sum -c`).

## 0. Corrección que cierra el `-256`

La lectura del Paso 11 mezclaba dos condiciones **duales** sobre
`D_i = Y_i^2 - 20` en `K_g` (cuerpo de escisión de `g`):

| condición | subgrupo que mata | grupo resultante (si `Gal(g)=S_d`) | órdenes `d=3,4` |
| --- | --- | --- | --- |
| `N_d = ∏D_i ∈ (K_g^×)^2` | la suma `Σ ε_i = 0` | `V_0 ⋊ S_d` (`sum0`) | **24, 192** |
| `D_1 ≡ … ≡ D_d ≡ c` mod cuadrados | el cociente por `⟨U⟩` | `⟨U⟩ × S_d = S_d×C_2` | **12, 48** |

La paridad de `d` explica el `-256` sin misterio:

- `d=3` (impar): si todas las `D_i ≡ c`, entonces `N_3 ≡ c^3 ≡ c`. Con
  `c=-1`, `N_3=-256=(-1)·16^2`, **no cuadrado**; el grupo es `S_3×C_2` (12).
- `d=4` (par): `N_4 ≡ c^4`, **siempre cuadrado**. Por eso las dos ócticas
  excepcionales tienen `N_4=4096=64^2` sin que eso diga nada sobre `c`:
  `4096` oculta el twist real, que hay que leer factorizando sobre `Q(√c)`.

## 1. Factorizaciones explícitas (Sección A)

| factor | grado | `N_d` | twist `c` | factorización sobre `Q(√c)` |
| --- | --- | --- | --- | --- |
| séxtica `[1,2,3,12,15,50,125]` | 6 | `-256` | **-1** | dos cúbicas conjugadas sobre `Q(i)` |
| óctica `[1,-2,5,-6,-4,-30,125,-250,625]` | 8 | `4096` | **-1** | dos cuárticas conjugadas sobre `Q(i)` |
| óctica `[1,4,11,28,64,140,275,500,625]` | 8 | `4096` | **-3** | dos cuárticas conjugadas sobre `Q(√-3)` |

Las tres factorizaciones son exactas y conjugadas: los coeficientes cambian
de signo en la parte imaginaria (o en `√3·i`). Esto confirma que los tres
factores son `S_d×C_2` con clase constante racional `c ∈ {-1,-3}`.

## 2. La tercera categoría: proyección pequeña (Sección D)

El barrido también produjo una óctica **par**:

```
P_8(T) = 625 T^8 - 75 T^6 + 27 T^4 - 3 T^2 + 1
g(Y)   = Y^4 - 23 Y^2 + 107
Gal(g) = D4 (orden 8, generado por (0123) y (03)(12))
N_4    = 2209 = 47^2
```

No se parte en dos cuárticas sobre ningún `Q(√c)` con `|c|≤100`. Su perfil
mod `q` es

```
{4^2: 8, 2^4: 12, 1^4*2^2: 2}
```

que es **exactamente** el conjunto de tipos no identidad de `D4` (orden 8)
actuando sobre las 8 raíces (el mismo conjunto que `D4×C2`, orden 16). No es
`W(C_4)`, no es `S_4×C_2` y **no es `sum0`**: es una **proyección pequeña**,
porque `Gal(g)=D4`, no `S_4`.

Esto refina la dicotomía del Paso 11: el grupo de grado alto no solo depende
de si `U` se realiza; depende primero de `Gal(g)`. La ley completa es una
extensión:

```
Gal(P_{2d}) = extensión de Gal(g) por un subgrupo Gal(g)-invariante
              V ⊆ (Z/2)^d.
```

| caso | `Gal(g)` | `V` | grupo | órdenes `d=3,4` |
| --- | --- | --- | --- | --- |
| genérico | `S_d` | full | `W(C_d)` | 48, 384 |
| signo global | `S_d` | `⟨U⟩` | `S_d×C_2` | 12, 48 |
| suma | `S_d` | `sum0` | `V_0 ⋊ S_d` | 24, 192 |
| proyección pequeña | `D4`, `V4`, … | 0 o pequeño | grupo pequeño | 8–16 (ejemplo) |

## 3. Filtro de norma y caza de `sum0` (Sección C)

De todos los factores de grado 6/8 del corpus y del barrido liso, solo **3**
tienen `N_d` cuadrado:

| factor | `N_d` | twist | `Gal(g)` | categoría |
| --- | --- | --- | --- | --- |
| `sweep_6_3->2` | 4096 | -1 | 24 | `S_4×C_2` |
| `sweep_2_2->4` | 2209 | — | 8 | proyección pequeña (`D4`) |
| `sweep_21_2->1` | 4096 | -3 | 24 | `S_4×C_2` |

**0 candidatos `sum0`**: los dos `S_4×C_2` tienen twist racional; el tercero
tiene `Gal(g)=D4`, así que no cumple la hipótesis `Gal(g)=S_d` del `sum0`.
El verdadero falsador `sum0` sigue siendo:

> `Gal(g)=S_d`, `N_d` cuadrado, y **ninguna** clase constante `c` (ningún
> split `[d,d]` sobre `Q(√c)`).

No apareció en el corpus. Es el objetivo del próximo barrido.

## 4. Clases de los cuadráticos en `[2,2,6]` vs `[2,2,2,4]` (Sección B)

| caso | cuadráticos | `Y` | `D=Y^2-20` | clases |
| --- | --- | --- | --- | --- |
| `22: 4→2` `[2,2,6]` | `[1,-2,5]`, `[1,0,5]` | 2, 0 | -16, -20 | `-1`, `-5` |
| `23: 2→3` `[2,2,6]` | `[1,1,5]`, `[1,3,5]` | -1, -3 | -19, -11 | `-19`, `-11` |
| `20: 3→4` `[2,2,6]` | `[1,1,5]`, `[1,4,5]` | -1, -4 | -19, -4 | `-19`, `-1` |
| `22: 4→3` **`[2,2,2,4]`** | `[1,1,5]`, `[1,2,5]`, `[1,4,5]` | -1, -2, -4 | -19, -16, -4 | `-19`, **`-1`**, **`-1`** |

Ninguno de los tres `[2,2,6]` tiene un par de cuadráticos con la misma clase.
El colapso a `Q(i)` (dos clases `-1`) es **exclusivo** de `c33: 4→3`. Es una
alineación parcial: dos de los tres cuadráticos comparten `-1`; el tercero
(`-19`) y el cuártico (`D4`, `δ=17`, `N=236`) no. No es un twist constante
global.

## 5. Lectura estratégica

1. **La norma sola no clasifica.** Para `d` par, `N_d` cuadrado es automático
   si las `D_i` comparten clase; para `d` impar, `N_d ≡ c` y el signo de `c`
   importa. El discriminante real es el **split sobre `Q(√c)`** más `Gal(g)`.
2. **El twist es un invariante barato y legible.** `c=-1` y `c=-3` se leen en
   segundos factorizando `P_{2d}` sobre `Q(i)` o `Q(√-3)`. Es el análogo, en
   grado alto, de la clase cuadrática con signo del Paso 10.
3. **La tercera categoría es real.** `Gal(g)` puede ser `D4` aunque el factor
   sea de grado 8; entonces el grupo es pequeño (8–16), no una torre
   hiperoctaédrica. La clasificación debe empezar por `Gal(g)`, no por `N_d`.
4. **`sum0` sigue siendo el falsador pendiente.** La condición `N_d` cuadrado
   con `Gal(g)=S_d` y sin clase constante no apareció. Si se encuentra, el
   grupo sería de orden 24 (`d=3`) o 192 (`d=4`), y el perfil tendría tipos
   que no están en `S_d×C_2` (por ejemplo, 4-ciclos/8-ciclos adicionales).
5. **La perilla `c33` alinea signos, pero no globalmente.** El `[2,2,2,4]`
   comparte `-1` en dos cuadráticos; los `[2,2,6]` no. Eso sugiere que `c33`
   controla una **simetría parcial** del bloque 8, no una clase constante
   única. Es una dirección experimental para el Paso 13.

## 6. Archivos nuevos

- `hzk113_paso12_twist.py`
- `salida_paso12_twist.txt`
- `RECIBO_PASO12_HZK_113.md`
