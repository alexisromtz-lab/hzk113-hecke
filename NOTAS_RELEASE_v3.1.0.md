# hzk113-hecke v3.1.0 — H_HECKE_M · refuerzo de la frontera `d=4`

Extiende `v3.0.0` sin modificar ningún archivo sellado por
`SHA256SUMS_v3.0.txt` ni los manifiestos históricos.

## Qué entra

- `TEOREMA_FRONTERA_D4_v3.1.md`: rango `1` y torsión `Z/2` de
  `E: Y²=(X−32)(X²−512)` por 2-isogenia; ventana de signos = componente
  identidad; reducción a `n` par positivo; cribado modular.
- `RECIBO_FRONTERA_v3.1.json`: 32 primos buenos, `ord_p(R)`, raíces de
  `f` y clases de residuos excluidas. Certifica todos los `n` pares
  `2 ≤ n ≤ 1_000_000` (testigo modular de no-cuadrado en `K`).
- `hecke_m_frontera.py`: verificador Python puro (stdlib, sin
  floats/red/reloj); `--self-test`, `--verificar`, `--json`.
- `gen_frontera_v3_1.py`: generador determinista del recibo.
- Actualización de README, `CITATION.cff`, `.zenodo.json`,
  `DEPOSITO_ZENODO.md`, `ADENDA_v3.1.0.md`, `SHA256SUMS_v3.1.txt`.

## Verificación

```sh
python3 -B hecke_m_frontera.py --self-test
python3 -B hecke_m_frontera.py --verificar
python3 -B hecke_m_operador.py --verificar
python3 -B gen_frontera_v3_1.py
shasum -a 256 -c SHA256SUMS.txt
shasum -a 256 -c SHA256SUMS_v2.1.txt
shasum -a 256 -c SHA256SUMS_v3.0.txt
shasum -a 256 -c SHA256SUMS_v3.1.txt
```

## Frontera declarada

- Rango `1`, torsión `Z/2`; `⟨R,T⟩` tiene índice impar.
- `n` impar: fuera de la ventana de signos (componente oval).
- `n` par: dentro de la ventana; `T` traslada a `x→±x` y `T` da la
  diagonal trivial `ℓ=0`.
- **Verificada para todos los `n` pares hasta `1_000_000`; abierta en
  general** para `n > 1_000_000`, la saturación impar completa y la
  cubierta de cuadrado. No se afirma ausencia global de diagonal.

## DOI

- Versión `v3.1.0`: `10.5281/zenodo.25543091`
- Concepto: `10.5281/zenodo.25538170`
- Versión anterior `v3.0.0`: `10.5281/zenodo.25538171`
