# Depósito Zenodo — hoja operativa `hzk113-hecke`

**Estado:** versión `v3.1.0` publicada en Zenodo el 2026-12-22.
**Registro vigente:** `25543091` (concepto `25538170`).
**Registro anterior (`v3.0.0`):** `25538171` (mismo concepto).

| versión | DOI | uso | enlace |
| --- | --- | --- | --- |
| `v3.1.0` | `10.5281/zenodo.25543091` | versión vigente (en `CITATION.cff`) | https://doi.org/10.5281/zenodo.25543091 |
| concepto | `10.5281/zenodo.25538170` | atribución / resuelve a la última versión | https://doi.org/10.5281/zenodo.25538170 |
| `v3.0.0` | `10.5281/zenodo.25538171` | versión anterior sellada | https://doi.org/10.5281/zenodo.25538171 |

## 1. Objeto depositado (`v3.1.0`)

Repositorio `https://github.com/alexisromtz-lab/hzk113-hecke`, release
`v3.1.0` (tag y commit `v3.1.0`), paquete fuente
`hzk113-hecke-v3.1.0.tar.gz` y manifiesto `SHA256SUMS_ASSETS.txt`.

Verificación de integridad:

```sh
python3 -B hecke_m_operador.py --self-test
python3 -B hecke_m_operador.py --verificar
python3 -B hecke_m_frontera.py --self-test
python3 -B hecke_m_frontera.py --verificar
shasum -a 256 -c SHA256SUMS.txt
shasum -a 256 -c SHA256SUMS_v2.1.txt
shasum -a 256 -c SHA256SUMS_v3.0.txt
shasum -a 256 -c SHA256SUMS_v3.1.txt
```

## 2. Metadatos usados

- **Título:** `H_HECKE_M v3.1: centralizer algebra, Kummer cocycles and exact certificates for HZK_113`
- **Autor:** `Roman, Alexis` — ORCID `0009-0001-9116-075X`
- **Tipo:** `Software` · **Versión:** `3.1.0` · **Fecha:** `2026-12-22`
- **Idioma:** `spa`
- **Licencia Zenodo:** `gpl-3.0-only` (código); documentación/recibos `CC BY 4.0`
  declarada en la descripción y en `LICENSE-DOCS.md`.
- **Palabras clave:** `Galois cohomology; Kummer extensions; Hecke algebra;
  centralizer algebra; exact arithmetic; reproducible certificates; number fields;
  elliptic curve descent; modular sieve`
- **Identificador relacionado:**
  `isSupplementTo https://github.com/alexisromtz-lab/hzk113-hecke/releases/tag/v3.1.0`

Los metadatos completos están en `.zenodo.json`.

## 3. Verificación en Zenodo

- Registro: https://zenodo.org/records/25543091
- DOI de versión: https://doi.org/10.5281/zenodo.25543091
- DOI de concepto: https://doi.org/10.5281/zenodo.25538170
- Versión anterior: https://doi.org/10.5281/zenodo.25538171

## 4. Alcance

El depósito no modifica los manifiestos históricos sellados ni los archivos
sellados de `v3.0.0`. La frontera `d=4` queda declarada como:

- rango `1` y torsión `Z/2` por 2-isogenia;
- ventana de signos = componente identidad;
- **verificada para todos los `n` pares `2 ≤ n ≤ 1_000_000`** por cribado
  modular, con `n = 0..10` exacto en el recibo v3.0;
- **abierta en general** para `n > 1_000_000`, la saturación impar completa de
  `R` y la cubierta de cuadrado general.
