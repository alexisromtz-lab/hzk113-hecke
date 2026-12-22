# hzk113-hecke — `H_HECKE_M v3.1` (release `3.1.1`)

Álgebra centralizadora de Hecke, cociclos de Kummer y certificados exactos
para la línea `HZK_112 / HZK_113 / HZK_114`. **Python puro en los
verificadores (solo stdlib, cero floats, cero red, cero reloj).**

## Qué es

La línea estudia extensiones de Kummer asociadas a un polinomio irreducible
`f` de grado `d`, raíces `u_i` y traslación `d_i = u_i − 4ℓ`:

- `g_d(Z) = f(Z² + 4ℓ)` y `P_{4d}(T) = T^{2d} f((T + ℓ/T)²)`;
- `U = ⟨[u_i]⟩`, `D = ⟨[d_i]⟩` en `K×/K×2`;
- `W = U + V + D`, con `V` un complemento de `U` en `U+D`;
- invariante `H_HECKE_M = (G, r(G), ru, rv, rd, dim(D∩U), dim(D∩V),
  M sobre W, órbita en H_G, clase en H²(G, D∨))`.

`TEOREMA_H_HECKE_M.md` contiene el enunciado v3.0 y la tabla de los ocho
casos certificados; `RECIBO_H_HECKE_M.json` guarda las raíces cuadradas
explícitas y los testigos primos de no-cuadrado; `hecke_m_operador.py` es el
operador y verificador. `TEOREMA_FRONTERA_D4_v3.1.md`,
`RECIBO_FRONTERA_v3.1.json` y `hecke_m_frontera.py` amplían la frontera
`d=4` sin modificar ningún archivo sellado de v3.0.

## Verificación rápida (desde la raíz del repositorio)

```sh
python3 -B hecke_m_operador.py --self-test
python3 -B hecke_m_operador.py --verificar
python3 -B hecke_m_operador.py --listar
python3 -B hecke_m_operador.py --caso s3_cruzada
python3 -B hecke_m_frontera.py --self-test
python3 -B hecke_m_frontera.py --verificar
python3 -B hecke_m_frontera.py --json
shasum -a 256 -c SHA256SUMS.txt          # histórico: 81/81 OK
shasum -a 256 -c SHA256SUMS_v2.1.txt     # Paso 32
shasum -a 256 -c SHA256SUMS_v3.0.txt     # H_HECKE_M v3.0
shasum -a 256 -c SHA256SUMS_v3.1.txt     # refuerzo frontera d=4 v3.1
```

`hecke_m_operador.py --verificar` termina en
`TODO OK: RECIBO_H_HECKE_M.json`.
`hecke_m_frontera.py --verificar` termina en
`TODO OK: RECIBO_FRONTERA_v3.1.json`.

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

## Frontera `d=4`: estado declarado (v3.1)

- La reducción a la curva elíptica de norma
  `E: Y² = (X−32)(X²−512)`, `R=(16,64)`, torsión `T=(32,0)`, está
  certificada.
- **Rango y torsión:** `rango(E(Q)) = 1` y torsión `Z/2` por descenso de
  2-isogenia; `⟨R,T⟩` tiene índice impar en `E(Q)`.
- **Ventana de signos = componente identidad:** los `n` impares caen en la
  oval (`|x|>α₁`) y los pares en la identidad (`|x|<α₃`); la torsión `T`
  sólo aporta la diagonal trivial `ℓ=0`.
- **Cribado modular:** 32 primos buenos certifican todos los `n` pares
  `2 ≤ n ≤ 1_000_000` por clases `n mod ord_p(R)`; en cada clase el testigo
  prueba que `(α−x)/α` no es cuadrado en `K`.
- **Verificada hasta `n=1_000_000` (pares) y `n=10` exacto; abierta en
  general** para `n>1_000_000`, para la saturación impar completa de `R` y
  para todo punto racional de la cubierta de cuadrado. No se afirma ausencia
  global de diagonal en `d=4`.

## Licencias

- **Código** (`*.py`, `*.c`): **GPL-3.0-only** — ver `LICENSE`.
- **Documentación, teorema, índice, recibos y manifiestos** (`*.md`, `*.json`,
  `*.txt`, `*.cff`, `*.jsonl`): **CC BY 4.0** — ver `LICENSE-DOCS.md` y
  `LICENSE-CC-BY-4.0.txt`.

## Cita y depósito

- `CITATION.cff` describe la versión `3.1.1` con el DOI de versión
  **10.5281/zenodo.25543228**.
- El DOI de concepto (blanco de atribución) es
  **10.5281/zenodo.25538170**.
- Registro Zenodo vigente: `25543228` (`v3.1.1`, paquete limpio). Registros
  anteriores: `25543091` (`v3.1.0`; su depósito Zenodo heredó archivos del
  borrador anterior) y `25538171` (`v3.0.0`). El detalle está en
  `DEPOSITO_ZENODO.md`, `ADENDA_v3.1.1.md` y `.zenodo.json`.

## Procedencia

El contenido sellado v3.0 proviene de
`alexisromtz-lab/sintesis-corpus-b2b`, línea `scratchpad/hzk113_hecke`
(commit `849cc67`). Los tres manifiestos históricos se conservan intactos y
se verifican. El detalle de la extracción está en `ADENDA_v3.0.0.md`; el
refuerzo v3.1 y sus sellos nuevos están en `ADENDA_v3.1.0.md`.
