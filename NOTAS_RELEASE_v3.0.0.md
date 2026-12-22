# hzk113-hecke v3.0.0 — H_HECKE_M

Release aislado de la línea `HZK_112 / HZK_113 / HZK_114` (extraído de
`alexisromtz-lab/sintesis-corpus-b2b`, `scratchpad/hzk113_hecke`, commit
`849cc67`).

## Qué entra

- `TEOREMA_H_HECKE_M.md`: álgebra centralizadora `H_G=End_{F2[G]}(F2[X])`,
  tupla invariante, cociclo en `H²(G,D∨)`, resolución de `S3 cruzada`, cuarta
  órbita, `C8` no escindido en `C4` y frontera `d=4`.
- `RECIBO_H_HECKE_M.json`: 8 casos certificados con raíces cuadradas
  explícitas y testigos primos de no-cuadrado.
- `hecke_m_operador.py`: operador/verificador exacto en Python puro (stdlib,
  cero floats/red/reloj). `--verificar` termina `TODO OK`.
- Histórico completo (pasos 1–32) y sellos intactos:
  `SHA256SUMS.txt` (81/81), `SHA256SUMS_v2.1.txt`, `SHA256SUMS_v3.0.txt`.

## Verificación

```sh
python3 -B hecke_m_operador.py --self-test
python3 -B hecke_m_operador.py --verificar
shasum -a 256 -c SHA256SUMS.txt
shasum -a 256 -c SHA256SUMS_v2.1.txt
shasum -a 256 -c SHA256SUMS_v3.0.txt
```

## Frontera declarada

`d=4`: reducción a `E: Y²=(X−32)(X²−512)`; puntos `nR` verificados para
**`n=0..10`**; los de la ventana de signos (`n=2,4,6,8,10`) fallan el test
exacto de cuadrado en `K`. **Verificada hasta `n=10`, abierta en general**
(`n>10` y todo punto racional de la cubierta de cuadrado).

## Licencias

Código: GPL-3.0-only (`LICENSE`). Documentación, notas y recibos: CC BY 4.0
(`LICENSE-DOCS.md`, `LICENSE-CC-BY-4.0.txt`).

## DOI

- Versión `v3.0.0`: 10.5281/zenodo.25538171
- Concepto: 10.5281/zenodo.25538170
