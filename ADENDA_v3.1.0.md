# Adenda v3.1.0 — refuerzo de la frontera `d=4` (`H_HECKE_M`)

## 1. Qué añade v3.1.0

- `TEOREMA_FRONTERA_D4_v3.1.md`: enunciado y pruebas de:
  - `rango(E(Q))=1`, torsión `Z/2` por descenso de 2-isogenia;
  - identificación de la ventana de signos con la componente identidad de
    `E(R)` mediante dos identidades exactas en `Q(√2)`;
  - reducción de la frontera no trivial a `n` par positivo y cribado
    modular por clases `n mod ord_p(R)`.
- `RECIBO_FRONTERA_v3.1.json`: certificado exacto con 32 primos
  (`p < 800`), órdenes de `R`, raíces de `f` y residuos excluidos; cubre
  todos los `n` pares `2 ≤ n ≤ 1_000_000`.
- `hecke_m_frontera.py`: verificador en Python puro (stdlib, sin
  floats/red/reloj). `--verificar` termina en
  `TODO OK: RECIBO_FRONTERA_v3.1.json`.
- `gen_frontera_v3_1.py`: generador determinista del recibo.
- `salida_frontera_v3.1.txt`: transcripción de la última verificación.
- `SHA256SUMS_v3.1.txt`: sello de los archivos científicos nuevos de v3.1
  (verificador, generador, recibo, teorema y salida).
- `NOTAS_RELEASE_v3.1.0.md` y actualización de README/CITATION/`.zenodo.json`.

## 2. Qué se conserva intacto

Los archivos sellados por `SHA256SUMS_v3.0.txt` no se modifican:

- `hecke_m_operador.py`
- `RECIBO_H_HECKE_M.json`
- `gen_certificados_hecke.py`
- `TEOREMA_H_HECKE_M.md`
- `INDICE.md`
- `salida_hecke_m.txt`

Los manifiestos históricos `SHA256SUMS.txt` (81/81), `SHA256SUMS_v2.1.txt`
y `SHA256SUMS_v3.0.txt` siguen verificando. La normalización de una salida
no sellada de v3.0 se describe en `ADENDA_v3.0.0.md`.

## 3. Estado declarado

`d=4` queda **verificada para todos los `n` pares hasta `1_000_000`**, con
`n=0..10` exacto en el recibo v3.0. Sigue **abierta en general** para:

- `n > 1_000_000`;
- la saturación impar completa de `R` en `E(Q)` (el índice de `⟨R,T⟩` sólo
  se sabe impar);
- la cubierta de cuadrado general.

## 4. Sello del release

Los metadatos describen la versión `3.1.0` (fecha 2026-12-22). Depósito
Zenodo publicado: registro `25543091`, DOI de versión `10.5281/zenodo.25543091`,
DOI de concepto `10.5281/zenodo.25538170`; versión anterior `v3.0.0`:
registro `25538171`, DOI `10.5281/zenodo.25538171`.
