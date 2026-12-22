# hzk113-hecke v3.1.1 — H_HECKE_M · corrección de empaquetado

`v3.1.1` publica el mismo contenido científico que `v3.1.0` con el registro
Zenodo limpio (solo el tarball `v3.1.1` y su manifiesto de assets; sin
archivos heredados de versiones anteriores).

## Qué entra / qué cambia

- Contenido científico de `v3.1.0` sin cambios: rango `1` y torsión `Z/2`
  por 2-isogenia; ventana de signos = componente identidad; cribado modular
  de 32 primos para todos los `n` pares `2 ≤ n ≤ 1_000_000`.
- `RECIBO_FRONTERA_v3.1.json`, `hecke_m_frontera.py`,
  `gen_frontera_v3_1.py`, `TEOREMA_FRONTERA_D4_v3.1.md` y
  `salida_frontera_v3.1.txt` conservan exactamente sus hashes de
  `SHA256SUMS_v3.1.txt`.
- Corrección de empaquetado: el registro Zenodo `v3.1.0` (`25543091`)
  había heredado archivos de `v3.0.0` en el borrador; `v3.1.1` (`25543228`)
  borra los heredados y publica solo:
  - `hzk113-hecke-v3.1.1.tar.gz`
  - `SHA256SUMS_ASSETS.txt` (SHA-256 del tarball `v3.1.1`)
- Actualización de README, `CITATION.cff`, `.zenodo.json`,
  `DEPOSITO_ZENODO.md`, `ADENDA_v3.1.1.md`, `SHA256SUMS_RELEASE.txt`.

## Verificación

```sh
python3 -B hecke_m_frontera.py --self-test
python3 -B hecke_m_frontera.py --verificar
python3 -B hecke_m_operador.py --verificar
shasum -a 256 -c SHA256SUMS.txt
shasum -a 256 -c SHA256SUMS_v2.1.txt
shasum -a 256 -c SHA256SUMS_v3.0.txt
shasum -a 256 -c SHA256SUMS_v3.1.txt
```

## Frontera declarada

**Verificada para todos los `n` pares hasta `1_000_000`; abierta en general**
para `n > 1_000_000`, la saturación impar completa de `R` y la cubierta de
cuadrado general. No se afirma ausencia global de diagonal.

## DOI

- Versión `v3.1.1`: `10.5281/zenodo.25543228` (registro `25543228`)
- Concepto: `10.5281/zenodo.25538170`
- Versión científica `v3.1.0`: `10.5281/zenodo.25543091`
- Versión anterior `v3.0.0`: `10.5281/zenodo.25538171`
