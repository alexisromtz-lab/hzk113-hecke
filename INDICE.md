# INDICE.md — línea `hzk113_hecke` (HZK_112/113/114 → H_HECKE_M v3.0)

Guía operativa de la línea matemática `HZK_113` integrada al corpus.
Estado: cierre Paso 32 / `H_HECKE_M v3.0`, con certificado exacto
re-verificable en Python puro.

## 1. Núcleo vigente (leer en este orden)

1. **`TEOREMA_H_HECKE_M.md`** — formulación vigente: Kummer, álgebra
   centralizadora `H_G = End_{F₂[G]}(F₂[X])`, tupla invariante
   `(G, r(G), ru, rv, rd, dim(D∩U), dim(D∩V), M en W=U+V+D, órbita,
   cociclo en H²)`, resolución de `S3 cruzada`, cuarta órbita, `C8` de
   `C4`, frontera diagonal `d=4`.
2. **`RECIBO_H_HECKE_M.json`** — recibo certificado: 8 casos, raíces
   cuadradas explícitas, testigos primos de no-cuadrado, cociclo `C4` y
   puntos `nR` de la curva elíptica de norma.
3. **`hecke_m_operador.py`** — operador y verificador exacto (solo
   stdlib; cero floats/red/reloj). CLI:
   `--verificar`, `--listar`, `--caso ID`, `--json`, `--self-test`.
4. **`RECIBO_PASO32_HZK_113_v2_1.md`** + **`hzk113_v21.py`** +
   **`salida_v21.txt`** — auditoría simbólica que motivó v3.0: alarma
   `S3 cruzada` resuelta, `C3 diagonal` con máscaras de 2 bits, `C4`
   `Gal=C8` no escindido, obstrucción de clase en `d=4`, `S3 Δ<0`,
   testigos `J₃−I₃` y `I+σ`.
5. **`gen_certificados_hecke.py`** — procedencia del JSON (usa
   sympy/mpmath únicamente para descubrir raíces; el verificador no los
   necesita).
6. **`TEOREMA_HOLOGRAMA_HZK_113.md`** y recibos Pasos 1–31 — historia
   completa; la formulación "tres patas" queda **superada** por
   `TEOREMA_H_HECKE_M.md`.

## 2. Verificación

```sh
cd scratchpad/hzk113_hecke
python3 -B hecke_m_operador.py --self-test
python3 -B hecke_m_operador.py --verificar
python3 -B hecke_m_operador.py --listar
shasum -a 256 -c SHA256SUMS.txt          # manifiesto histórico 81/81
shasum -a 256 -c SHA256SUMS_v2.1.txt     # Paso 32
shasum -a 256 -c SHA256SUMS_v3.0.txt     # H_HECKE_M v3.0
```

`--verificar` termina con `TODO OK: RECIBO_H_HECKE_M.json`.

## 3. Casos certificados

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

El detalle exacto (matrices `M_U`, bases, `D∩U`, `D∩V`, testigos) está
en `RECIBO_H_HECKE_M.json`, accesible con
`python3 -B hecke_m_operador.py --caso ID`.

## 4. Qué quedó cerrado

- `S3 cruzada`: no hay anomalía de rango; `D∩U=0`, `W=U⊕D`, el rango 3
  es la inclusión `D↪W`; `End_{F2[S3]}(F2³)` tiene dimensión 2.
- `C3 diagonal`: `M=[1,2,3]=01,10,11` sobre base de `ru=2`.
- Primer cociclo no escindido: `C4`, `f=x⁴−4x²+2`, `ℓ=1/2`,
  `Gal(g_d/Q)≅C8`, clase no nula en `H²(C4,F2)≅Z/2`.
- Cuarta órbita: `S3` con `J₃−I₃` (`x³−21x−2`, `ℓ=1/2`) y `C3` con
  `I+σ` (`x³+5x²−8x+1`, `ℓ=1/4`).
- `V4` mixto (`ℓ=1/4`): `D=W`, `U⊂D`; `M` vive en `W=U+V+D`, no en
  `Hom(D,U)`.
- `S3` con `Δ<0`: `ru=0`, `W=D`, `M=I_D`, `P=R(T)R(−T)`.

## 5. Frontera abierta

1. Probar que la cubierta de cuadrado `(α−x)/α ∈ K²` sobre la curva de
   norma elíptica `E: Y²=(X−32)(X²−512)` no tiene puntos racionales
   no triviales (o hallar el primero): el certificado verifica los
   múltiplos `nR`, `n=2,4,6,8,10` dentro de la ventana de signos y todos
   fallan en `K`.
2. Extender el operador a `f,ℓ` arbitrarios (generador exacto sin
   sympy/mpmath): el cuello es la factorización en `K_f`.
3. Cierre del estrato `d=5` cuando el cuerpo de descomposición sea
   tratable; la ley de Kummer no depende de `d`.

## 6. Sellar

Cualquier cambio en `RECIBO_H_HECKE_M.json`, `hecke_m_operador.py` o
`TEOREMA_H_HECKE_M.md` exige regenerar `SHA256SUMS_v3.0.txt` y volver a
correr `--verificar`. Los manifiestos históricos (`SHA256SUMS.txt`) y los
recibos anteriores no se editan.
