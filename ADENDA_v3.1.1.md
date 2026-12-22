# Adenda v3.1.1 — corrección de empaquetado del depósito Zenodo

`v3.1.1` no cambia el contenido científico de `v3.1.0`. Corrige únicamente
el empaquetado del depósito Zenodo:

- Al abrir la nueva versión Zenodo de `v3.1.0`, el borrador heredó los
  archivos de la versión anterior (`hzk113-hecke-v3.0.0.tar.gz` y un
  `SHA256SUMS_ASSETS.txt` correspondiente a `v3.0.0`).
- La versión correctiva `v3.1.1` elimina todos los archivos heredados del
  borrador y publica **solo** `hzk113-hecke-v3.1.1.tar.gz` y su
  `SHA256SUMS_ASSETS.txt` en el registro `25543228`.
- Los archivos científicos sellados por `SHA256SUMS_v3.1.txt` no cambian:
  `gen_frontera_v3_1.py`, `hecke_m_frontera.py`,
  `RECIBO_FRONTERA_v3.1.json`, `TEOREMA_FRONTERA_D4_v3.1.md` y
  `salida_frontera_v3.1.txt` tienen los mismos hashes.
- Los sellos históricos `SHA256SUMS.txt`, `SHA256SUMS_v2.1.txt` y
  `SHA256SUMS_v3.0.txt` siguen verificando; ningún archivo sellado de
  `v3.0.0` fue modificado.

## Sellos del release

- Versión `v3.1.1`: DOI `10.5281/zenodo.25543228`, registro `25543228`.
- Concepto: DOI `10.5281/zenodo.25538170`, registro `25538170`.
- Versión científica `v3.1.0`: DOI `10.5281/zenodo.25543091`, registro
  `25543091` (el registro Zenodo conserva archivos heredados; se conserva
  como histórico).
- Versión anterior `v3.0.0`: DOI `10.5281/zenodo.25538171`, registro
  `25538171`.
