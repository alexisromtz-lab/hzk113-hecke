# Recibo — Paso 8: origen del refinamiento `8 → 6+2` y ley de escisión mod `q` de los cuárticos (H_ZK_113)

Fecha: 2026-12-18
Todo en `scratchpad/`, Python puro (`int`/`Fraction`), sin dependencias externas.
Script final: `hzk113_paso8_final.py`; salida: `salida_paso8_final.txt`.
Los recibos y archivos sellados de Paso 5, 6 y 7 quedan intactos; solo se añaden
líneas nuevas a `SHA256SUMS.txt` (verificadas con `sha256sum -c`).

## 1. Origen del refinamiento `8 → 6+2` en la variante C

### 1.1 Subespacios invariantes de `H^0(K_C)` bajo la involución residual `σ`

En las cuatro curvas (base, A, B, C) el grafo de signos es `(4,1)` y la variable
`x4` (coordenadas plantilla) está aislada: solo aparece como `x4^2` en `Q1,Q2,Q3`.
Por tanto `σ = diag(1,1,1,1,-1)` es automorfismo de la curva, `det(σ) = -1`, y la
matriz inducida en el espacio generado por `(Q1,Q2,Q3)` es `I` (`det = 1`).

Con la identificación canónica `K_C ≅ O_C(1)` vía residuos:

```
omega_i = x_i · Res(Omega / (Q1 Q2 Q3)),   i = 0..4
```

la transformación es `σ^*(omega_i) = -ε_i · ω_i` (el signo global `-1` viene de
`det(σ) = -1` y de que las `Q_j` se conservan individualmente). Por tanto:

- `H^0(K_C)^+` (invariante) = `span{ω_4}`, dimensión **1**;
- `H^0(K_C)^-` (anti-invariante) = `span{ω_0, ω_1, ω_2, ω_3}`, dimensión **4**.

Estos son los bloques `2s_j` de la partición gruesa `(2, 8)`:
- bloque `2` (`s=1`) ↔ subespacio invariante dim 1 ↔ cociente `E = C/σ` (género 1);
- bloque `8` (`s=4`) ↔ subespacio anti-invariante dim 4 ↔ Prym de `C → E`.

Como Frobenius está definido sobre `F_5` y `σ` también, ambos conmutan:
`P_1(T) = P_inv(T) · P_anti(T)` con `deg P_inv = 2·1 = 2` y `deg P_anti = 2·4 = 8`.

### 1.2 Cálculo directo de `P_inv`: cociente elíptico `E = C/σ`

Eliminando `z = x4^2` de las tres cuádricas (que son lineales en `z`) se obtiene
`E` como intersección de dos cuádricas en `P^3` (coordenadas `x0..x3`). Conteo
directo de puntos y reconstrucción:

| Caso | `|E(F5)|` | `|E(F25)|` | traza `a_E` | `P_E = P_inv(T)` |
| --- | --- | --- | --- | --- |
| base | 7 | 35 | -1 | `1 + T + 5T^2` |
| A | 8 | 32 | -2 | `1 + 2T + 5T^2` |
| B | 7 | 35 | -1 | `1 + T + 5T^2` |
| C | 8 | 32 | -2 | `1 + 2T + 5T^2` |

(`N_2(E) = 25 + 1 - (a_E^2 - 10)` se cumple exactamente en los cuatro casos.)

### 1.3 Recálculo de `P_1(T)` y descomposición por bloques

Se recalcularon `N_1..N_5` y `P_1(T)` en los cuatro casos (coinciden con Paso 7):

| Caso | `N_1..N_5` | `P_inv` (bloque 2) | `P_anti` (bloque 8) | Grados de factores en `P_anti` |
| --- | --- | --- | --- | --- |
| base | `[4, 42, 94, 654, 3344]` | `1+T+5T^2` | octica `1-3T+8T^2-21T^3+58T^4-105T^5+200T^6-375T^7+625T^8` | `[8]` |
| A | `[4, 34, 76, 686, 3364]` | `1+2T+5T^2` | octica `1-4T+9T^2-24T^3+68T^4-120T^5+225T^6-500T^7+625T^8` | `[8]` |
| B | `[4, 42, 94, 654, 3344]` | `1+T+5T^2` | octica (idéntica a base) | `[8]` |
| C | `[2, 24, 92, 656, 3052]` | `1+2T+5T^2` | **`(1-4T+5T^2) · (1-2T+T^2-2T^3+5T^4-50T^5+125T^6)`** | **`[2, 6]`** |

En C, `P_anti = [1, -6, 14, -16, 18, -80, 350, -750, 625]` y se factoriza
exactamente como `(1 - 4T + 5T^2)·(sextica)`. Certificados de irreducibilidad en
`Q` verificados: `[1,-4,5]` mod 3, `[1,2,5]` mod 3, séxtica mod 47 (y los factores
de base/A/B por los certificados de Paso 7).

**Identificación exacta del bloque que se parte:** en los cuatro miembros el bloque
`2` (`s=1`, invariante, `E`) queda irreducible (grado 2). En la variante C el bloque
`8` (`s=4`, anti-invariante = Prym) se refina exactamente en `2 + 6`: dentro del
Prym (dim 4 en `H^0`) aparece un sumando racional de dimensión **1** (factor de
grado 2) y otro de dimensión **3** (factor de grado 6). En dimensión de `H^0`:
`4 → 1 + 3`; en bloques `2s_j`: `8 → 2 + 6`.

### 1.4 ¿De dónde viene el refinamiento?

Se enumeraron las 3840 permutaciones firmadas de `W(C_5)` y se comprobó que en los
cuatro miembros el estabilizador monomial del espacio generado por `(Q1,Q2,Q3)` es
solo `{id, σ}` (2 elementos módulo `±I`). Es decir, **no hay una simetría nueva de
coordenadas en la variante C**. El refinamiento `8 → 6+2` es una escisión de
isogenias dentro del Prym (sumando elíptico + variedad abeliana de dimensión 3),
no la consecuencia de un automorfismo monomial adicional de la curva.

Observación de los factores de grado 2 (solo dato, sin extrapolar): el factor que
sale del bloque 8 en C, `1-4T+5T^2`, tiene traza 4 y discriminante `16-20 = -4`
(cuerpo CM `Q(i)`); el factor de `E` en A y C, `1+2T+5T^2`, tiene traza -2 y
discriminante `4-20 = -16 = -4·2^2` (también cuerpo CM `Q(i)`, orden de conductor 2);
en base/B el cociente `E` tiene factor `1+T+5T^2`, discriminante `1-20 = -19`.

## 2. Escisión mod `q` de los cuárticos `25T^4 + cT^2 + 1`

### 2.1 Estructura exacta de los dos cuárticos

Ambos son bicuadráticos con una factorización sobre un cuerpo biquadrático:

- `f1 = 1 + 4T^2 + 25T^4`
  ```
  f1 = (5T^2 + sqrt(6) T + 1)(5T^2 - sqrt(6) T + 1)
  ```
  discriminante de cada cuadrática: `6 - 20 = -14`. Campo de escisión
  `Q(sqrt(6), sqrt(-14))` (biquadrático de grado 4; `6`, `-14`, `-84` no son
  cuadrados en `Q`). `Gal(f1/Q) = V4 = (Z/2)^2`, que actúa regularmente sobre las
  4 raíces. `disc(f1) = 2^8 · 3^2 · 5^2 · 7^2` (primos excluidos `2,3,5,7`).

- `f2 = 1 + 2T^2 + 25T^4`
  ```
  f2 = (5T^2 + sqrt(8) T + 1)(5T^2 - sqrt(8) T + 1)
  ```
  (`sqrt(8) = 2 sqrt(2)`). Discriminante de cada cuadrática: `8 - 20 = -12`.
  Campo de escisión `Q(sqrt(2), sqrt(-3))` (biquadrático de grado 4).
  `Gal(f2/Q) = V4`. `disc(f2) = 2^14 · 3^2 · 5^2` (primos excluidos `2,3,5`).

### 2.2 Ley de residuos cuadráticos (verificada para todo `q ≤ 100` squarefree)

Sobre `q ≤ 100` se factorizaron ambos cuárticos con el DDF de Paso 6. Los únicos
patrones observados son `1^4` y `2^2` (nunca irreducibles de grado 4 ni `1^2·2`):

| Cuártico | Primos `q ≤ 100` squarefree | Patrones | Ley exacta |
| --- | --- | --- | --- |
| `f1 = 1+4T^2+25T^4` | 21 (`q ≠ 2,3,5,7`) | `1^4`: 3 (`19, 23, 71`); `2^2`: 18 (p.ej. `q=11 → 2^2`) | `1^4 ⇔ (6/q)=+1` y `(-14/q)=+1`; si no, `2^2` |
| `f2 = 1+2T^2+25T^4` | 22 (`q ≠ 2,3,5`) | `1^4`: 5 (`7, 31, 73, 79, 97`); `2^2`: 17 (p.ej. `q=11 → 2^2`) | `1^4 ⇔ (2/q)=+1` y `(-3/q)=+1`; si no, `2^2` |

La verificación fue exacta para todas las filas (sin excepciones).

### 2.3 Opinión sobre “residuos bicuadráticos” y subgrupo de `W(C_5)`

- La ley local **no** depende de residuos bicuadráticos/cuartiles: es el producto de
  **dos caracteres cuadráticos independientes** (símbolos de Legendre) ligados a los
  dos generadores del grupo de Galois biquadrático `V4`. No existe una condición
  del tipo “`q ≡ r mod N`” sola que determine el patrón; el patrón es `1^4` si y
  solo si ambos símbolos son `+1`, y `2^2` en los otros tres casos.
- Embeber `V4` en `W(C_2) ≤ W(C_5)` (pares recíprocos `α ↔ 1/(5α)` y su
  permutación): `V4 = { (0,0), (1,1) } × S_2 ⊆ (Z/2)^2 ⋊ S_2` — vectores de signos **diagonales**
  (el elemento central `(1,1)` invierte simultáneamente ambos pares recíprocos, es
  decir actúa escalarmente en los dos pares) junto con el intercambio de pares.
  Los tres elementos no identidad tienen tipo de ciclo `2^2` sobre las 4 raíces.
  El subgrupo “solo signos” `(Z/2)^2` (que contiene inversiones de un solo par)
  produce tipo `1^2·2`; ese patrón **no aparece en ningún primo observado**, por lo
  que los datos seleccionan al subgrupo diagonal (escalar) frente al subgrupo
  completo de signos.
- Conclusión: la escisión sistemática de estos cuárticos en `q = 7, 11` y hasta
  `q = 100` no es una anomalía ni un efecto de multiplicación compleja por sí sola:
  es la consecuencia exacta de que su cuerpo de raíces es biquadrático (abeliano
  de exponente 2), con Frobenius cuya imagen en `W(C_2)` es el subgrupo `V4` de
  signos diagonales × `S_2`, y por tanto su patrón local se lee con dos símbolos
  de Legendre.

## 3. Síntesis de Paso 8

1. **Bloque que se parte:** la partición gruesa `(2s_j) = (2, 8)` se rompe en
   `(2, 2, 6)`: el bloque `8` (`s=4`, anti-invariante/Prym) se refina en `2+6`
   (sumando de `H^0` de dimensiones 1 y 3) en la variante C; el bloque `2` (`s=1`,
   invariante, cociente elíptico `E = C/σ`) permanece irreducible en los cuatro
   miembros. No hay simetría monomial nueva: es una escisión de isogenias del Prym.
2. **Cuárticos:** `1+4T^2+25T^4` y `1+2T^2+25T^4` tienen `Gal = V4` biquadrático
   (`Q(√6,√-14)` y `Q(√2,√-3)`); su escisión mod `q` sigue una ley fija de dos
   símbolos de Legendre (`1^4` frente a `2^2`), realizando el subgrupo de signos
   diagonales-escalares × `S_2` dentro de `W(C_2) ≤ W(C_5)`.

## 4. Archivos nuevos sellados (se añaden a `SHA256SUMS.txt`)

- `hzk113_paso8_final.py` (Python puro)
- `salida_paso8_final.txt`
- `RECIBO_PASO8_HZK_113.md`
