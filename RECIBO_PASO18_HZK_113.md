# Recibo — Paso 18: clasificación del cociclo en las dos ramas (H_ZK_113)

Fecha: 2026-12-21
Script: `hzk113_paso18_cociclo.py`. Salida:
`salida_paso18_cociclo.txt`.
Se añaden sus SHA-256 a `SHA256SUMS.txt`; manifiesto **81/81 OK**.

## 1. Hipótesis `H_COCICLO_QP` confirmada

Para `d1∈H` con `H=<[u1],[u2]>` en `K_f×/K_f×²`, las relaciones no
triviales en el caso `D4` (`u1,u2` independientes) son:

- diagonal `(1,0)`: `d1~u1`, exige `Norm(d1/u1)=q/p` cuadrado;
- cruzada `(0,1)`: `d1~u2`, exige `Norm(d1·u2)=q·p=p²(q/p)` cuadrado;
- central `(1,1)`: `d1~u1u2=p`, exige `Norm(d1·p)=q·p²` cuadrado,
  es decir `q` cuadrado.

Por tanto **todo cociclo cruzado `d1~u2` (y su conjugado `d2~u1`) vive en
la rama `q/p=q0²`**. Testigo `(-12,8)` con `ell=5`:

```
Delta=112, q=f(20)=648, q/p=81=9^2
tq=True, t1=True, ru=2, rv=0, tipo=D4, |Gal(P8)|=8
rel(d1)={(0,1)}, rel(d2)={(1,0)}, rel(q)={(1,1)}
```

es decir `d1~u2`, `d2~u1`, `q~u1u2`: cociclo cruzado puro.

## 2. Verificación exacta (11 primos × 2852 = 31 372 casos)

Totales por rama:
`valid=31 372`, `q_sq=426`, `q/p_sq=441`, `none=30 505`, `rv0=123`.
**0 fallos** de orientación, simetría `rel(d2)=swap(rel(d1))` y pertenencia.

### Rama `q` no cuadrado, `q/p=q0²` (441 casos)

| tipo | `t1` | relación `rel(d1)` | casos |
| --- | --- | --- | --- |
| D4 | True | `{(1,0)}` diagonal | 44 |
| D4 | True | `{(0,1)}` cruzada | 36 |
| D4 | False | `∅` | 351 |
| C4 | True | `{(1,0),(0,1)}` (u1~u2) | 2 |
| C4 | False | `∅` | 8 |

La orientación diagonal/cruzada en `D4` la decide el residuo
`r_β=2(1−2ℓs/p−√(q/p))` módulo `<[Δ]>`:

- `r_β∈{1,[Δ]}` → `(1,0)` (`d1~u1`);
- `r_β∈{[p],[pΔ]}` → `(0,1)` (`d1~u2`);
- `r_β∉G_Q` → sin relación (`t1=False`).

0 discrepancias. En `C4` se degenera porque `u1~u2` (`p~Δ`), y solo se
distingue pertenencia/no pertenencia.

### Rama `q` cuadrado (426 casos)

| tipo | `ru` | `rv` | relación `rel(d1)` | casos |
| --- | --- | --- | --- | --- |
| D4 | 2 | 0 | `{(1,1)}` central `d1~p` | 37 |
| V4 | 1 | 0 | `{(1,0),(0,1)}` (u1~u2) | 4 |
| D4 | 2 | 1 | `∅` | 323 |
| V4 | 1 | 1 | `∅` | 49 |
| C2 | 0 | 1 | `∅` | 10 |
| C4 | 1 | 1 | `∅` | 3 |

Aquí aparece la **tercera geometría**: el cociclo central `d1~p=u1u2`,
que no estaba en la dicotomía diagonal/cruzada. `V4 rv0` tiene ambas
relaciones porque `p` es cuadrado racional y `u1~u2`; `C4 rv0` ocurre en
la rama `q/p_sq` (`p~Δ`) y también identifica `u1~u2`.

## 3. Unificación y lectura de familia

1. **No hay una obstrucción de cociclo separada** del diccionario de dos
   puntos: las tres relaciones no triviales de `H` (`u1`, `u2`, `p=u1u2`)
   corresponden a las tres direcciones no nulas y quedan decididas por la
   rama de residuos (`q` cuadrado vs `q/p` cuadrado) y por `r_β` módulo
   `<[Δ]>`.
2. **Dos ramas = dos geometrías de cociclo:**
   - `q/p=q0²` → caracteres distinguidos `u1` vs `u2`: diagonal/cruzada;
   - `q=q0²` → caracter central `p=u1u2`: `d_i~p`.
3. **`rv=0` total:** `123` casos = `82` en `q/p_sq` + `41` en `q_sq`.
   Los `rv=0` restantes de `C4`/`V4` son las degeneraciones `u1~u2`.
4. **Proyección a `d≥3`:** las relaciones pasan a un subespacio de
   `F_2^d`; las tres geometrías no nulas de `d=2` son el análogo de las
   líneas/planos del cociclo. Las colisiones de la estratificación son
   las cuádricas `q=c²`, `q/p=c²`, `p=c²`; el esqueleto genérico de
   `4` estratos `rv=2` es lo que sobrevive fuera de ellas.
5. **Estrategia:** con esto `Paso 15–18` queda unificado. Candidatos de
   continuación: (a) `d=2` con `ℓ=3,7` y ley de dos caracteres general;
   (b) perfiles de Chebotarev asociados a las tres orientaciones
   (diagonal, cruzada, central) y su clase en `H¹`; (c) `d≥3`, donde la
   norma deja de ser cuadrática y el residuo pasa a `H¹(G,μ₂)`.

## 4. Archivos nuevos

- `hzk113_paso18_cociclo.py`
- `salida_paso18_cociclo.txt`
- `RECIBO_PASO18_HZK_113.md`

Hashes añadidos a `SHA256SUMS.txt`; verificación `shasum -a 256 -c`:
**81/81 OK**.
