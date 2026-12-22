# Recibo — Paso 19: firma espectral `(P8, g_d)` de las tres geometrías de cociclo (H_ZK_113)

Fecha: 2026-12-21
Script: `hzk113_paso19_firma_cociclo.py`. Salida:
`salida_paso19_firma_cociclo.txt`.
Exploratorio; no toca `SHA256SUMS.txt` (queda en 81/81 OK) ni ningún repo de
producto.

## 0. Predicción preregistrada (antes de correr)

En `D4/ru2/rv0` (orden 8), las tres orientaciones `rel(d1) ∈ {(1,0),(0,1),(1,1)}`
se separan con el par `(P8, g_d)`:

- **Diagonal `(1,0)`**: `P8` reducible en `Q+·Q-`; perfil no regular
  `{1^8:1/8, 2^2·1^4:2/8, 2^4:3/8, 4^2:2/8}`; `Gal(g_d)=D4` (orden 8).
- **Cruzada `(0,1)` y Central `(1,1)`**: `P8` irreducible, perfil regular
  `{1^8:1/8, 2^4:5/8, 4^2:2/8}` (idéntico); `Gal(g_d)=D4` (cruzada) vs
  `V4` (central).

`g_d(Z) = f(Z^2+4ℓ) = Z^4 - (s-8ℓ)Z^2 + q`, raíces `±√d1, ±√d2`.

## 1. Representantes y factorización exacta (ℓ=5)

| orientación | `(s,p)` | `rel(d1)` | `P8` sobre `Q` | `g_d` sobre `Q` | `Gal(g_d)` |
| --- | --- | --- | --- | --- | --- |
| Cruzada | `(-24,2)` | `{(0,1)}` | irreducible `T^8+44T^6+392T^4+1100T^2+625` | irreducible `Z^4+64Z^2+882` | **D4 (8)** |
| Cruzada (testigo) | `(-12,8)` | `{(0,1)}` | irreducible `T^8+32T^6+278T^4+800T^2+625` | irreducible `Z^4+52Z^2+648` | **D4 (8)** |
| Diagonal | `(-22,5)` | `{(1,0)}` | **`(T^4+7T^2+5)(T^4+35T^2+125)`** | irreducible `Z^4+62Z^2+845` | **D4 (8)** |
| Diagonal (pred.) | `(20,-80)` | `{(1,0)}` | **`(T^4-125)(T^4-5)`** | irreducible `Z^4+20Z^2-80` | **D4 (8)** |
| Central | `(-20,-16)` | `{(1,1)}` | irreducible `T^8+40T^6+334T^4+1000T^2+625` | irreducible `Z^4+60Z^2+784` | **V4 (4)** |

`(20,-80)` reproduce exactamente el testigo de la predicción:
`P8 = T^8-130T^4+625 = (T^4-125)(T^4-5)`, `q=-80`, `q/p=1`.

## 2. Chebotarev (primos `q<=2000`, ~300 primos squarefree por caso)

| orientación | `P8` predicho = observado | `χ²` | `g_d` predicho = observado | `χ²` |
| --- | --- | --- | --- | --- |
| Cruzada `(-24,2)` | `1^8:1/8, 2^4:5/8, 4^2:2/8` | 1.52 | `1^4:1/8, 1^2·2:2/8, 2^2:3/8, 4:2/8` | 1.78 |
| Cruzada `(-12,8)` | `1^8:1/8, 2^4:5/8, 4^2:2/8` | 0.91 | `1^4:1/8, 1^2·2:2/8, 2^2:3/8, 4:2/8` | 1.04 |
| Diagonal `(-22,5)` | `1^8:1/8, 2^2·1^4:2/8, 2^4:3/8, 4^2:2/8` | 1.50 | `1^4:1/8, 1^2·2:2/8, 2^2:3/8, 4:2/8` | 1.50 |
| Diagonal `(20,-80)` | idem | 0.94 | idem | 0.94 |
| Central `(-20,-16)` | `1^8:1/8, 2^4:5/8, 4^2:2/8` | 1.26 | `1^4:1/4, 2^2:3/4` | 0.64 |

## 3. Veredicto

1. `P8` reducible en diagonal e irreducible en cruzada/central: **OK**.
2. Marginal de `P8` cruzada == central (modelo exacto idéntico): **OK**.
3. Perfil diagonal != regular: **OK**.
4. `Gal(g_d)`: diagonal D4, cruzada D4, central V4: **OK** (`8, 8, 4`).

Contrastes de dos muestras (`P8`, primos `<=2000`):

- Cruzada vs Central: `χ² = 0.85` (df 2) — **indistinguibles**.
- Cruzada `(-24,2)` vs testigo `(-12,8)`: `χ² = 1.89` (df 2) — mismo perfil.
- Central vs testigo cruzado: `χ² = 0.50` (df 2) — misma marginal.
- Diagonal vs Cruzada: `χ² = 88.39` (df 3) — **separadas**.

## 4. Lectura

- El par `(P8,g_d)` es un holograma exacto de la extensión `L/K_f`: `P8` ve la
  representación regular de `D4` en 8 raíces; `g_d` ve el cociente por el bloque
  `{±√d1, ±√d2}`. Diagonal pierde transitividad en `P8`; central pierde orden en
  `g_d`; cruzada conserva ambos.
- El perfil de `P8` en diagonal es **estable** aunque la factorización concreta
  cambie (`(-22,5)` vs `(20,-80)`): el invariante es la orientación, no el par
  de cuárticas.
- La dicotomía diagonal/cruzada no es una simetría del polinomio: es la
  alineación `d1~u1` (diagonal) vs `d1~u2` (cruzada). En diagonal
  `K_f(√u1)=K_f(√d1)`, y `P8` desciende a dos cuárticas sobre `Q`; en cruzada
  las dos mitades están cruzadas y solo el producto está definido sobre `Q`.

## 5. Frontera

- `d=2` cerrado en `ℓ=5` con las tres geometrías y su separación espectral.
- Siguiente: repetir `(P8,g_d)` en `ℓ=3,7` (frontera de `v1.1`) y `d>=3`, donde
  `H` pasa a subespacio de `F_2^d` y la orientación a `H/(1+ρ)H`.

## 6. Archivos nuevos (sin hash en manifiesto todavía)

- `hzk113_paso19_firma_cociclo.py`
- `salida_paso19_firma_cociclo.txt`
- `RECIBO_PASO19_HZK_113.md`
