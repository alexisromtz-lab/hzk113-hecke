# hzk113-hecke — `H_HECKE_M v3.0`

Álgebra centralizadora de Hecke, cociclos de Kummer y certificados exactos
para la línea `HZK_112 / HZK_113 / HZK_114`. **Python puro en el verificador
(solo stdlib, cero floats, cero red, cero reloj).**

## Qué es

La línea estudia extensiones de Kummer asociadas a un polinomio irreducible
`f` de grado `d`, raíces `u_i` y traslación `d_i = u_i − 4ℓ`:

- `g_d(Z) = f(Z² + 4ℓ)` y `P_{4d}(T) = T^{2d} f((T + ℓ/T)²)`;
- `U = ⟨[u_i]⟩`, `D = ⟨[d_i]⟩` en `K×/K×2`;
- `W = U + V + D`, con `V` un complemento de `U` en `U+D`;
- invariante `H_HECKE_M = (G, r(G), ru, rv, rd, dim(D∩U), dim(D∩V),
  M sobre W, órbita en H_G, clase en H²(G, D∨))`.

`TEOREMA_H_HECKE_M.md` contiene el enunciado vigente y la tabla de los ocho
casos certificados; `RECIBO_H_HECKE_M.json` guarda las raíces cuadradas
explícitas y los testigos primos de no-cuadrado; `hecke_m_operador.py` es el
operador y verificador.

## Verificación rápida (desde la raíz del repositorio)

```sh
python3 -B hecke_m_operador.py --self-test
python3 -B hecke_m_operador.py --verificar
python3 -B hecke_m_operador.py --listar
python3 -B hecke_m_operador.py --caso s3_cruzada
shasum -a 256 -c SHA256SUMS.txt          # histórico: 81/81 OK
shasum -a 256 -c SHA256SUMS_v2.1.txt     # Paso 32
shasum -a 256 -c SHA256SUMS_v3.0.txt     # H_HECKE_M v3.0
```

`--verificar` termina en `TODO OK: RECIBO_H_HECKE_M.json`.

`INDICE.md` conserva la ruta de staging `cd scratchpad/hzk113_hecke` del
repositorio de origen; en este release aislado todos los archivos están en la
raíz y los comandos se ejecutan tal como aparecen arriba.

## Los ocho casos certificados

| id | `G` | `ru` | `rv` | `rd` | `dimW` | `M_W` | clase |
| --- | --- | --- | --- | --- | --- | --- | --- |
| `s3_cruzada` | `S3` | 3 | 3 | 3 | 6 | `[8,16,32]` | `cruzada_en_W_D_disjunta` |
| `s3_central` | `S3` | 3 | 0 | 1 | 3 | `[7,7,7]` | `central` |
| `s3_cuarta_orbita` | `S3` | 3 | 0 | 2 | 3 | `[6,5,3]` | `cuarta_orbita_S3_J-I` |
| `s3_delta_neg` | `S3` | 0 | 3 | 3 | 3 | `[1,2,4]` | `diagonal_O_U0_MW_identidad` |
| `c3_diagonal` | `C3` | 2 | 0 | 2 | 2 | `[1,2,3]` | `diagonal_E` |
| `c3_cuarta_orbita` | `C3` | 3 | 0 | 2 | 3 | `[5,3,6]` | `cuarta_orbita_C3_I+sigma` |
| `c4_central` | `C4` | 3 | 1 | 1 | 4 | `[8,8,8,8]` | `central` |
| `v4_mixta` | `V4` | 2 | 2 | 4 | 4 | `[4,8,6,9]` | `mixta_U_sub_D_D_igual_W` |

## Frontera `d=4`: estado declarado

- La reducción a la curva elíptica de norma
  `E: Y² = (X−32)(X²−512)`, generador `R=(16,64)`, torsión `T=(32,0)`,
  está certificada.
- Los puntos `nR` se verifican en el recibo para **`n = 0..10`**.
  Dentro de la ventana de signos caen `n=2,4,6,8,10`; en todos ellos el
  testigo modular prueba que `(α−x)/α` no es cuadrado en `K`.
- **Verificada hasta `n=10`; abierta en general** para `n>10` y para todo
  punto racional de la cubierta de cuadrado. No se afirma ausencia global de
  diagonal en `d=4`.

## Licencias

- **Código** (`*.py`, `*.c`): **GPL-3.0-only** — ver `LICENSE`.
- **Documentación, teorema, índice, recibos y manifiestos** (`*.md`, `*.json`,
  `*.txt`, `*.cff`, `*.jsonl`): **CC BY 4.0** — ver `LICENSE-DOCS.md` y
  `LICENSE-CC-BY-4.0.txt`.

## Cita y depósito

- `CITATION.cff` describe la versión `3.0.0` con el DOI de versión
  **10.5281/zenodo.25538171**.
- El DOI de concepto (blanco de atribución) es
  **10.5281/zenodo.25538170**.
- Registro Zenodo: `25538171` (ídem `25538170`). El detalle está en
  `DEPOSITO_ZENODO.md` y `.zenodo.json`.

## Procedencia

El contenido sellado proviene de
`alexisromtz-lab/sintesis-corpus-b2b`, línea `scratchpad/hzk113_hecke`
(commit `849cc67`). Los tres manifiestos históricos se conservan intactos y
se verifican. El detalle de la extracción y la única normalización de rutas
en una salida histórica no sellada están en `ADENDA_v3.0.0.md`.
