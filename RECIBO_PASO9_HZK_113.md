# Recibo — Paso 9: familia de soportes del grafo `(4,1)`, refinamientos e invariantes de Galois de los cuárticos (H_ZK_113)

Fecha: 2026-12-18
Todo en `scratchpad/`, Python puro (`int`/`Fraction`), sin dependencias externas.
Script final: `hzk113_paso9_final.py`; salida: `salida_paso9_final.txt`.
Los archivos y hashes de Paso 5–8 quedan intactos; solo se añaden líneas nuevas a
`SHA256SUMS.txt` (verificadas con `sha256sum -c`).

## 1. Censo completo de la familia de emplazamientos del grafo `(4,1)`

Se fijan las 3 aristas plantilla del grafo `(4,1)`: `(0,3)`, `(0,2)`, `(1,2)`, y se
mueven entre las cuádricas que las admiten en la plantilla:
- `(0,3)` ∈ `{Q1, Q2, Q3}` (3 opciones), `(0,2)` ∈ `{Q2, Q3}` (2), `(1,2)` ∈ `{Q2, Q3}` (2)
→ **12 emplazamientos**. Todos conservan el grafo y los bloques gruesos `2s_j = [2, 8]`.

### 1.1 Lisitud y soporte

- **6/12 son lisos sobre `F_5bar`** (Buchberger jacobiano con potencias puras
  `x_i^5`): exactamente los que mantienen la arista `(1,2)` en `Q2`.
- **6/12 son singulares/excluidos**: al mover `(1,2)` a `Q3`, la variable `x1` queda
  en una sola cuádrica (soporte triangular) y falla el certificado de potencias puras.

### 1.2 Los 6 miembros lisos: rejilla `q03 × q02` (con `(1,2)` siempre en `Q2`)

| `q03 \ q02` | `q02 = Q2` | `q02 = Q3` |
| --- | --- | --- |
| **`q03 = Q1`** | **A** `[2,8]` exacta, `P_E=1+2T+5T²` | **C** `[2,2,6]` → **8 → 2+6**, `P_E=1+2T+5T²` |
| **`q03 = Q2`** | **base** `[2,8]` exacta, `P_E=1+T+5T²` | **B** `[2,8]` exacta, **`P_1` idéntico a base** |
| **`q03 = Q3`** | **U** `[2,4,4]` → **8 → 4+4**, `P_E=1+5T²` | **V** `[2,4,4]` → **8 → 4+4**, **`P_1` idéntico a U** |

Tabla de datos exactos (recalculados; `N_1..N_5`, `P_1(T)` y `RH` exacta verificados):

| Miembro | `(q03,q02,q12)` | `N_1..N_5` | `P_E` | Grados `P_anti` | Refinamiento |
| --- | --- | --- | --- | --- | --- |
| A | `(1,2,2)` | `[4,34,76,686,3364]` | `1+2T+5T²` | `[8]` | exacta `[2,8]` |
| C | `(1,3,2)` | `[2,24,92,656,3052]` | `1+2T+5T²` | `[2,6]` | **8 → 2+6** |
| base | `(2,2,2)` | `[4,42,94,654,3344]` | `1+T+5T²` | `[8]` | exacta `[2,8]` |
| B | `(2,3,2)` | `[4,42,94,654,3344]` | `1+T+5T²` | `[8]` | exacta `[2,8]` |
| U | `(3,2,2)` | `[4,46,118,702,3344]` | `1+5T²` | `[4,4]` | **8 → 4+4** |
| V | `(3,3,2)` | `[4,46,118,702,3344]` | `1+5T²` | `[4,4]` | **8 → 4+4** |

Polinomios `P_1(T)` (ascendentes):
- A: `[1,-2,6,-26,65,-104,325,-650,750,-1250,3125]`
- C: `[1,-4,7,-18,56,-124,280,-450,875,-2500,3125]`
- base = B: `[1,-2,10,-28,77,-152,385,-700,1250,-1250,3125]`
- U = V: `[1,-2,12,-24,95,-140,475,-600,1500,-1250,3125]`

Factorización exacta de `P_1` en cada miembro (todos los certificados verificados):
- A: `[1,2,5]` (mod 3) × octica `[1,-4,9,-24,68,-120,225,-500,625]` (mod 3).
- C: `[1,-4,5]` (mod 3) × `[1,2,5]` (mod 3) × séxtica `[1,-2,1,-2,5,-50,125]` (mod 47).
- base/B: `[1,1,5]` (mod 2) × octica `[1,-3,8,-21,58,-105,200,-375,625]` (mod 11).
- U/V: `[1,0,5]` (mod 11) × `[1,-2,5,-10,25]` (mod 7) × `[1,0,2,0,25]` (exacta por divisores).

Método nuevo de factorización exacta en Python puro: `P_1(T) = T^5 R(5T+1/T)` con
`R` monico de grado 5; se factoriza `R` sobre `Q` (raíces enteras + divisor
cuadrático) y cada `g(Y)` monocromo de grado `d` levanta a `G(T)=T^d g(5T+1/T)`,
factor irreducible de `P_1` de grado `2d`. Producto exacto y certificados
`mod q` / prueba exacta de divisores verificados.

### 1.3 Invariantes que se forman en la familia

1. **Tres tipos de refinamiento conviven en el mismo grafo `(4,1)`:** exacta `[2,8]`
   (base, A, B), **`8 → 2+6`** (C) y **`8 → 4+4`** (U, V). El bloque grueso es
   siempre `[2,8]`; el tipo de escisión depende del soporte fino.
2. **Interferencia de soporte en la rejilla:**
   - Mover `(0,2)` de `Q2` a `Q3` **no cambia `P_1`** si `q03 ∈ {Q2,Q3}` (base=B, U=V),
     pero sí cambia la isogenia y refina `8 → 2+6` si `q03 = Q1` (A→C).
   - Mover `(0,3)` a `Q3` produce `8 → 4+4` (U,V) independientemente de `(0,2)`;
     moverlo a `Q1` solo cambia la isogenia (A) y al combinarlo con `q02=Q3` refina
     `8 → 2+6` (C).
   - Dos movimientos que por separado no refinan pueden refinar al combinarse
     (C): las clases gruesas se conservan, la fibra guarda el refinamiento.
3. **Colapsos de isogenia sin simetría monomial:** `P_1(base)=P_1(B)` y `P_1(U)=P_1(V)`;
   se comprobó que **no** existe equivalencia monomial de redes (0 de 3840
   transformaciones firmadas) para esos pares. La coincidencia es a nivel de clase
   de isogenia (mismo `P_1`), no de una simetría de coordenadas firmada; el
   isomorfismo general queda abierto.
4. **Recurrencia de factores entre estratos (Paso 6–9):**
   - `[1,0,2,0,25]` y `[1,0,5]` aparecen en `d_1_cruzado` y en U/V;
   - `[1,2,5]` aparece en `d`, A y C;
   - `[1,-2,5]` en a_disjuntas y a_encadenadas; `[1,4,5]` en a_encadenadas y d;
   - `[1,1,5]` y la octica de base coinciden en base, B y b_arbol_parcial.
   (La recurrencia d ↔ U/V conecta el estrato de 1 cruce con el refinamiento `4+4`
   del grafo `(4,1)`.)

## 2. Invariantes de Galois de los 5 cuárticos de la familia

Cuárticos irreducibles que aparecen en Paso 6–9: origen y datos.

| Etiqueta | Cuártico (asc) | Origen | `T→-T` | `Q_Y(Y)` en `P=T²Q_Y(5T+1/T)` | Gal | mod `q≤100` |
| --- | --- | --- | --- | --- | --- | --- |
| Q1 | `[1,0,4,0,25]` | a_disjuntas; bloque 4 | sí | `Y²-6`, disc 24 | **V4** | 0/21 irr (`1⁴`:3, `2²`:18) |
| Q2 | `[1,-4,12,-20,25]` | a_disjuntas; bloque 4 | no | `Y²-4Y+2`, disc 8 | **D4** | 7/22 irr (`4`:7, `1²2`:7, `1⁴`:3, `2²`:5) |
| Q3 | `[1,0,2,0,25]` | d y U/V; bloque 4 | sí | `Y²-8`, disc 32 | **V4** | 0/22 irr (`1⁴`:5, `2²`:17) |
| Q4 | `[1,-1,0,-5,25]` | c_ciclo+arista; bloque 4 | no | `Y²-Y-10`, disc 41 | **D4** | 8/22 irr (`4`:8, `2²`:8, `1²2`:5, `1⁴`:1) |
| Q5 | `[1,-2,5,-10,25]` | U/V; sumando 4 del bloque 8 | no | `Y²-2Y-5`, disc 24 | **D4** | 9/21 irr (`4`:9, `2²`:4, `1²2`:4, `1⁴`:4) |

Estructura común e invariante de familia:
- **Los 5 son autorecíprocos** `P(T)=25 T^4 P(1/(5T))` (equivale a `c4=25 c0`,
  `c3=5 c1`). Por tanto sus raíces se emparejan por `T ↦ 1/(5T)` y
  `Gal ⊆ D4` (centralizador de la doble transposición `(12)(34)` en `S4`).
- **Paridad `T→-T` (es decir `c1=0`) decide el salto V4/D4:**
  - **V4 (Q1, Q3):** `c1=0`, discriminante cuadrado
    (`Q1: 2^8·3^2·5^2·7^2`, `Q3: 2^14·3^2·5^2`) y resolvente cúbica totalmente
    escindida (`Q1` raíces `-2/5, 4/25, 2/5`; `Q3` `-2/5, 2/25, 2/5`). Patrones mod
    `q` solo `1⁴` y `2²`, **0 primos irreducibles** (trampa modular máxima). Leyes
    de Legendre verificadas: `Q1`: `1⁴ ⇔ (6/q)=(-14/q)=+1`; `Q3`: `(2/q)=(-3/q)=+1`.
  - **D4 (Q2, Q4, Q5):** `c1≠0`, discriminante no cuadrado; resolvente cúbica =
    `(y-2/5) × cuadrática irreducible`; patrones mod `q` incluyen `4` y `1²·2`
    (reflexiones), con irreducibles mod `q≤100` en 7/22, 8/22 y 9/21. Invariante
    adicional: el campo cuadrático del discriminante coincide con el del factor
    cuadrático del resolvente (`disc/quad_disc` es cuadrado en Q): Q2 campo de
    clase 41, Q4 campo de clase 5, Q5 campo de clase 145 (`5·29`).
- **Lectura de familia:** el mismo grafo `(2,2,1)` produce un cuártico V4 (Q1) y uno
  D4 (Q2): el grafo grueso no decide el tipo de Galois; el soporte fino/paridad sí.
  En U/V el bloque `8` se parte en dos cuárticos de **tipos de Galois distintos**:
  `Q3` (V4) y `Q5` (D4).

## 3. Conexiones transversales abiertas

- La rejilla `q03 × q02` completa el fenómeno de interferencia de soporte: la
  no-conmutatividad observada entre A, B y C en Paso 7–8 se sistematiza con las dos
  nuevas aristas del patrón (`U/V` con `8→4+4` y los colapsos `base=B`, `U=V`).
- La recurrencia d ↔ U/V (`[1,0,5]` y `[1,0,2,0,25]`) conecta dos estratos de grafo
  distintos (1 arista vs 4 aristas refinadas), un camino nuevo entre familias.
- Los cuárticos muestran un contraste limpio: V4 (nunca irreducibles mod q, trampa
  modular) frente a D4 (irreducibles positivos y campo cuadrático compartido entre
  discriminante y resolvente).

## 4. Archivos nuevos sellados (se añaden a `SHA256SUMS.txt`)

- `hzk113_paso9_final.py` (Python puro)
- `salida_paso9_final.txt`
- `RECIBO_PASO9_HZK_113.md`
