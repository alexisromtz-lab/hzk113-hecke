# Adenda de release `v3.0.0` — `hzk113-hecke`

## 1. Procedencia y extracción

- Origen: `alexisromtz-lab/sintesis-corpus-b2b`, directorio
  `scratchpad/hzk113_hecke` (commit `849cc67`).
- Este repositorio es un release aislado: no se empuja la rama `main` de
  `sintesis-corpus-b2b` ni se expone el resto de ese repositorio privado.
- Los archivos sellados por `SHA256SUMS.txt` (81/81), `SHA256SUMS_v2.1.txt` y
  `SHA256SUMS_v3.0.txt` se copiaron byte a byte sin modificar su contenido.
  Verificación desde la raíz:
  `shasum -a 256 -c SHA256SUMS.txt`, `-c SHA256SUMS_v2.1.txt`, `-c SHA256SUMS_v3.0.txt`.

## 2. Única normalización de una salida no sellada

`salida_paso23_s3_scan.txt` (no incluida en ninguno de los tres manifiestos)
contenía un traceback con rutas absolutas locales del entorno de ejecución.
En este release se normalizaron esas rutas a nombres relativos
(`hzk113_paso23_s3_scan.py` y `sympy/core/expr.py`). El resto de archivos
históricos no fue alterado.

## 3. Aclaraciones operativas del release aislado

- `INDICE.md` conserva `cd scratchpad/hzk113_hecke` como rastro del staging;
  en este repositorio todos los archivos viven en la raíz. Ejecutar desde la
  raíz: `python3 -B hecke_m_operador.py --verificar`.
- Frontera `d=4`: **verificada hasta `n=10`** (puntos `nR` de
  `E: Y²=(X−32)(X²−512)`, con testigos modulares para los que caen en la
  ventana de signos); **abierta en general** para `n>10` y para todo punto
  racional de la cubierta de cuadrado. No se afirma ausencia global.
- Licencias: código GPL-3.0-only (`LICENSE`); documentación, notas y recibos
  CC BY 4.0 (`LICENSE-DOCS.md`, `LICENSE-CC-BY-4.0.txt`).

## 4. Sello del release

Los metadatos `CITATION.cff`, `.zenodo.json` y `DEPOSITO_ZENODO.md` describen
la versión `3.0.0` (fecha 2026-12-22). Depósito Zenodo publicado:
registro `25538171`, DOI de versión `10.5281/zenodo.25538171`, DOI de
concepto `10.5281/zenodo.25538170`.
