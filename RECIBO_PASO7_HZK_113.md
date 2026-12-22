# Recibo — Paso 7: rigidez de la partición `2s_j` y sensibilidad por cuádrica (H_ZK_113)

Fecha: 2026-12-18
Todo en `scratchpad/`, Python puro (`int`/`Fraction`), sin dependencias externas en el
script final. Los recibos y hashes de Paso 5 y Paso 6 quedan intactos; solo se añaden
líneas nuevas a `SHA256SUMS.txt`.

**Aclaración de la cota de Galois:** `3840 = |W(C_5)| = 2^5 · 5! = 32 · 120` es el orden
completo del grupo genérico (el tope superior), no una cota estricta menor. La cota de
Paso 6 es `240 | |Gal(P_1)| ≤ 3840`. El script de Paso 7 repite esta nota en su salida.

## 1. Rigidez vs. refinamiento de la partición `(2s_j)`

Se recalcularon y verificaron los cuatro representantes de Paso 6 y un caso nuevo con
**1 término cruzado y soporte no triangular**. Todos son lisos sobre `F_5bar` (Buchberger:
`x_i^5` en el ideal jacobiano), con `F_5`/`F_25` validados por enumeración directa,
ecuación funcional y RH exacta.

| Caso | Componentes `s` | Bloques gruesos `2s_j` | Grados reales de `P_1` | Relación | Factores irreducibles en Q |
| --- | --- | --- | --- | --- | --- |
| a) 2 disjuntas | 2,2,1 | 2,4,4 | 2,4,4 | exacta | 3/3 sí (mod 3, mod 3, prueba exacta div.) |
| a) 2 encadenadas | 3,1,1 | 2,2,6 | 2,2,6 | exacta | 3/3 sí (mod 3) |
| b) árbol parcial (base) | 4,1 | 2,8 | 2,8 | exacta | 2/2 sí (mod 2, mod 11) |
| c) ciclo+arista | 3,2 | 4,6 | 4,6 | exacta | 2/2 sí (mod 3) |
| d) 1 cruzado no triangular | 2,1,1,1 | 2,2,2,4 | 2,2,2,4 | exacta | 4/4 sí (mod 11, mod 3, mod 3, div.) |

**Conclusión de rigidez para los representantes:** no hay escisión sobre Q de ningún
factor de grado `2s_j`; los cinco casos realizan la partición gruesa de forma exacta y
cada factor tiene certificado de irreducibilidad sobre Q.

### Caso nuevo d): 1 término cruzado con soporte no triangular

`PARAMS` (plantilla) = `(2, 1, 4, 0, 0, 0, 1, 2, 3, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 2, 4, 2, 4, 4, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0)`

- Arista original: `(x_0 x_1)` (plantilla `e12`); componentes `(2,1,1,1)`;
  residual `(Z/2)^3`; bloques gruesos `2,2,2,4`.
- Soporte: `x_0,x_1` en `Q_2,Q_3`; `x_2,x_3,x_4` en `Q_1,Q_2,Q_3` (no triangular).
- Buchberger: `len(G)=24`, `11` pasos, `x_i^5` en el ideal; `F_5`: 12=12;
  `F_25`: 40=40, 0 singulares.
- `N_1..N_5 = [12, 40, 108, 696, 3132]`; `S_r = [-6, -14, 18, -70, -6]`.
- `P_1(T) = [1, 6, 25, 72, 186, 420, 930, 1800, 3125, 3750, 3125]`
  (ascendente).
- Factorización exacta:
  `(1 + 5T^2)(1 + 2T + 5T^2)(1 + 4T + 5T^2)(1 + 2T^2 + 25T^4)`.
  Grados `[2,2,2,4] = 2·(2,1,1,1)`.
  Certificados: mod 11, mod 3, mod 3 y prueba exacta por divisores para
  `1+2T^2+25T^4` (irreducible en Q).
- RH: `A_sf` grado 4, 4 raíces reales, 4 en `[0,20]` (raíz repetida en `A`) OK.

### Nota sobre reducción mod `p`

La reducción mod `p` puede escindirse sin que el factor se escinda sobre Q. Ejemplos
medidos con `q ≤ 100` squarefree:

- `1 + 4T² + 25T⁴` (disjuntas, deg 4): irreducible en Q por prueba exacta de divisores;
  reducción irreducible en `0/21` primos, escinde en todos los demás (p.ej. `q=11: 2^2`).
- `1 + 2T² + 25T⁴` (1 cruzado, deg 4): irreducible en Q por divisores;
  `0/22` irreducibles mod `q≤100`, p.ej. `q=7: 1^4`.
- Octica `625T^8 -500T^7 +225T^6 -120T^5 +68T^4 -24T^3 +9T^2 -4T +1`
  (varA, abajo): irreducible en Q mod 3; `6/20` irreducibles mod `q≤100`, p.ej. `q=11: 2*6`.

Por tanto, escisión mod `p` no equivale a refinamiento racional; el test de rigidez se
hace sobre Q (certificado mod `p` irreducible o prueba exacta de divisores).

## 2. Sensibilidad: mover una arista entre cuádricas con el mismo grafo `(4,1)`

Se conserva el mismo grafo de signos de 3 aristas
`{(x_0x_1),(x_1x_2),(x_2x_3)}` y la partición `(4,1)` (bloques gruesos `8+2`). Se mueven
aristas entre cuádricas manteniendo soporte no triangular, lisitud y RH.

| Variante | Movimiento | `N_1..N_5` | `P_1(T)` | Grados | Resultado |
| --- | --- | --- | --- | --- | --- |
| base | todo en `Q_2` | 4,42,94,654,3344 | `[1,-2,10,-28,77,-152,385,-700,1250,-1250,3125]` | 2,8 | base |
| A | `(0,3)` `Q_2→Q_1` (`d03→q03`) | 4,34,76,686,3364 | `[1,-2,6,-26,65,-104,325,-650,750,-1250,3125]` | 2,8 | **8×2 se mantiene; isogenia cambia** |
| B | `(0,2)` `Q_2→Q_3` (`e02→c02`) | 4,42,94,654,3344 | idéntico a base | 2,8 | **8×2 se mantiene; misma clase de isogenia** |
| C | A y B a la vez | 2,24,92,656,3052 | `[1,-4,7,-18,56,-124,280,-450,875,-2500,3125]` | 2,2,6 | **bloque 8 se REFINA en 6+2** |

Detalle de las variantes:

### Variante A: `(0,3)` de `Q_2` a `Q_1`
`PARAMS` = `(3, 4, 2, 1, 0, 0, 3, 2, 4, 0, 0, 0, 0, 0, 0, 4, 0, 0, 4, 4, 3, 2, 4, 2, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0)`
- Buchberger `len(G)=29`, `16` pasos; `F_5` 4=4, `F_25` 34=34 (0 singulares); RH OK.
- `P_1` factoriza `8×2`:
  `(1+2T+5T^2)(1-4T+9T^2-24T^3+68T^4-120T^5+225T^6-500T^7+625T^8)`.
  Certificados en Q: mod 3 y mod 3.
- Conclusión: la factorización `8×2` es robusta al cambio de cuádrica, pero la clase de
  isogenia sí cambia (`P_1` diferente).

### Variante B: `(0,2)` de `Q_2` a `Q_3`
`PARAMS` = `(3, 4, 2, 0, 0, 0, 3, 2, 4, 1, 0, 0, 0, 0, 0, 0, 0, 0, 4, 4, 3, 2, 4, 2, 0, 4, 0, 0, 0, 0, 0, 0, 0, 0)`
- Buchberger `len(G)=27`, `14` pasos; `F_5` 4=4, `F_25` 42=42; RH OK.
- `P_1` y factores son **exactamente iguales** al caso base
  `(1+T+5T^2)(1-3T+8T^2-21T^3+58T^4-105T^5+200T^6-375T^7+625T^8)`.
- Conclusión: este movimiento concreto no cambia la clase de isogenia (coincide todo
  `P_1`).

### Variante C: los dos movimientos a la vez
`PARAMS` = `(3, 4, 2, 1, 0, 0, 3, 2, 4, 0, 0, 0, 0, 0, 0, 0, 0, 0, 4, 4, 3, 2, 4, 2, 0, 4, 0, 0, 0, 0, 0, 0, 0, 0)`
- Buchberger `len(G)=27`, `14` pasos; `F_5` 2=2, `F_25` 24=24; RH OK.
- `P_1` factoriza exactamente:
  `(1-4T+5T^2)(1+2T+5T^2)(1-2T+T^2-2T^3+5T^4-50T^5+125T^6)`.
  Grados `[2,2,6]`: el bloque grueso `8` se refina como `6+2` (el `2` singleton sigue).
  Certificados: mod 3, mod 3 y mod 47.
- Conclusión: **la partición `2s_j` es una restricción coarse (cota inferior de bloques),
  no siempre exacta para todo miembro liso del mismo grafo.** El grafo fija las
  componentes `(4,1)` y obliga a que `8+2` sea agrupación de factores, pero la posición de
  los términos cruzados en las cuádricas y los coeficientes pueden refinar el bloque
  grande (`8 → 6+2`) y cambiar la isogenia.

## 3. Síntesis de los dos caminos abiertos

1. **Rigidez de `2s_j`:** en los cuatro representantes de Paso 6 y en el caso nuevo de
   1 cruzado no triangular, la partición `2s_j` es exacta y cada factor es irreducible
   sobre Q. Pero la variante C (mismo grafo `(4,1)`) muestra un refinamiento liso
   `8→6+2`; por tanto, en `g=5` la partición es una cota inferior forzada por los
   caracteres, y la exactitud no es universal: depende de endomorfismos/isogenias extra
   del miembro concreto.
2. **Sensibilidad a la cuádrica:** mover una sola arista puede preservar `8×2` cambiando
   o no la isogenia (varA cambia `P_1`, varB lo conserva idéntico); mover dos aristas
   puede refinar el bloque `8` en `6+2`. La topología del grafo manda en los bloques
   gruesos; la distribución por cuádricas y los coeficientes deciden la isogenia y el
   posible refinamiento.

## 4. Archivos nuevos sellados (se añaden a `SHA256SUMS.txt`)

- `hzk113_paso7_explora.py` (búsqueda exploratoria con sympy; no forma parte del script final)
- `hzk113_paso7_final.py` (Python puro)
- `salida_paso7_final.txt`
- `RECIBO_PASO7_HZK_113.md`
