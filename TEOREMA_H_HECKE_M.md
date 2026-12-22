# Teorema `H_HECKE_M` (HZK_113 v3.0)

> Sustituye, para el estado vigente, la formulación "tres patas" de
> `TEOREMA_HOLOGRAMA_HZK_113.md`. El viejo documento se conserva como
> antecedente histórico. Todo lo que aquí se afirma está certificado en
> `RECIBO_H_HECKE_M.json` y re-verificado por `hecke_m_operador.py`
> (Python puro, sin floats).

## 0. Péndulo: de "tres órbitas de M" a `H_HECKE_M`

El objeto no es una lista de tres patas, sino la tupla:

```text
H_HECKE_M(f, ell) = (G, r(G), U, D, ru, rv, rd, dim(D∩U), dim(D∩V),
                     matriz M sobre W = U+V+D, órbita en H_G,
                     clase de extensión en H²(G, D∨))
```

donde `V` es un complemento de `U` en `W = U+D` (se elige por extensión
codiciosa; en los casos disjuntos `V = D`), y `H_G` es el álgebra
centralizadora de Hecke:

\[
\mathcal H_G = \operatorname{End}_{\mathbb F_2[G]}(\mathbb F_2[X]),
\qquad \dim_{\mathbb F_2}\mathcal H_G = r(G)=|G\backslash(X\times X)|.
\]

## 1. Ley de Kummer (ya demostrada)

Sea `f ∈ Q[x]` irreducible de grado `d`, raíces `u_i`, cuerpo de
descomposición `K`, `G = Gal(K/Q)`, `d_i = u_i − 4ℓ`. Entonces

\[
\mathrm{Split}(g_d)=K(\sqrt{d_1},\dots,\sqrt{d_d}),\qquad
\mathrm{Split}(P_{4d})=K(\sqrt{u_1},\dots,\sqrt{u_d},\sqrt{d_1},\dots,\sqrt{d_d}),
\]

y, por Kummer con `μ₂ ⊂ K`,

\[
|\mathrm{Gal}(g_d)| = |G|\cdot 2^{rd},\qquad
|\mathrm{Gal}(P_{4d})| = |G|\cdot 2^{ru+rv}.
\]

La extensión `1 → D∨ → Gal(g_d/Q) → G → 1` tiene una clase en
`H²(G, D∨)`. El orden no determina el isomorfismo: el tipo vive en esa
clase de cohomología.

## 2. `H_HECKE_M` en los casos certificados

| id | `G` | `r(G)` | `ru` | `rv` | `rd` | `dimW` | `D∩U` | `D∩V` | `M_W` | clase |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| `s3_cruzada` | `S3` | 2 | 3 | 3 | 3 | 6 | 0 | 3 | `[8,16,32]` | `cruzada_en_W_D_disjunta` |
| `s3_central` | `S3` | 2 | 3 | 0 | 1 | 3 | 1 | 0 | `[7,7,7]` | `central` |
| `s3_cuarta_orbita` | `S3` | 2 | 3 | 0 | 2 | 3 | 2 | 0 | `[6,5,3]` | `cuarta_orbita_S3_J-I` |
| `s3_delta_neg` | `S3` | 2 | 0 | 3 | 3 | 3 | 0 | 3 | `[1,2,4]` | `diagonal_O_U0_MW_identidad` |
| `c3_diagonal` | `C3` | 3 | 2 | 0 | 2 | 2 | 2 | 0 | `[1,2,3]` | `diagonal_E` |
| `c3_cuarta_orbita` | `C3` | 3 | 3 | 0 | 2 | 3 | 2 | 0 | `[5,3,6]` | `cuarta_orbita_C3_I+sigma` |
| `c4_central` | `C4` | 4 | 3 | 1 | 1 | 4 | 0 | 1 | `[8,8,8,8]` | `central` |
| `v4_mixta` | `V4` | 4 | 2 | 2 | 4 | 4 | 2 | 2 | `[4,8,6,9]` | `mixta_U_sub_D_D_igual_W` |

Las máscaras se leen en la base codiciosa de `W = U ⊕ V`; en `M_U` el
`None` significa que la clase individual `[d_i]` no vive en `U`.

### 2.1 Resolución de la alarma `S3 cruzada`

En `f=x³−4x+1`, `ℓ=2`: `ru=rd=3` y `D∩U=0`, `W=U⊕D` de dimensión 6.
`M_U` **no existe** (`None`); la matriz de rango 3 es la inclusión
`D ↪ W`, con bloque `[0|I₃]`. No hay endomorfismo de `U` de rango 3
fuera de `I₃`: `End_{F2[S3]}(F2³)=span{I, J₃−I₃}` tiene dimensión
`r(S3)=2` y sus únicas matrices son `0, I₃ (r3), J₃−I₃ (r2), J₃ (r1)`.
Las acciones de `τ=(12)` y `σ=(123)` son idénticas en `[u_i]` y
`[d_i]`; ambos espacios de relaciones son triviales.

### 2.2 Diagonal y cuarta órbita

- `c3_diagonal`: `M=[1,2,3]=01,10,11` sobre base de `ru=2`:
  `[d₁]=[u₁]`, `[d₂]=[u₂]`, `[d₃]=[u₁]+[u₂]=[u₃]`. El testigo de
  alineación `[d_i]=[u_i]` es exacto y la clase es `diagonal_E`.
- Cuarta órbita (fuera de `{I, permutación, J}`):
  - `S3`: `M=[6,5,3]=110,101,011` = `J₃−I₃` (co-diagonal, rango 2),
    en `f=x³−21x−2`, `ℓ=1/2`, orden de `G` 6 y `|Gal(g_d)|=24`.
  - `C3`: `M=[5,3,6]=101,011,110` = `I+σ` (rango 2),
    en `f=x³+5x²−8x+1`, `ℓ=1/4`, orden de `G` 3 y `|Gal(g_d)|=12`.
- `v4_mixta` (`f=x⁴−4x²+1`, `ℓ=1/4`): `D=W` de dimensión 4 y `U ⊂ D`
  con `interUD=2`, `interDV=2`; `M_U=[None,None,None,None]` y
  `M_W=[4,8,6,9]`. Confirma que `M` no puede vivir forzada en
  `Hom(D,U)`: su lugar natural es `W = U+V+D`.

### 2.3 `S3` con `Δ<0` (diagonal tipo O)

`f=x³−8x−9`, `Δ=−139`, `ℓ=1`: los `u_i` son cuadrados en `K`
(`u₁=θ=(6+2θ−θ²)²`), por lo que `ru=0`. Entonces `W=D`, `M_W` es la
identidad `[1,2,4]`, y `P_{12}=R(T)R(−T)` con
`R(T)=T⁶−2T⁵+5T⁴−7T³+5T²−2T+1`; `|Gal(g_d)|=48`. La clase es la
diagonal tipo O, distinta de `Q₁(T²)`.

## 3. Cociclo no escindido en `C4` (`f=x⁴−4x²+2`, `ℓ=1/2`)

- `d_i = u_i−2`, `r_d=1`, luego `[d₁]=[d₂]=[d₃]=[d₄]` en `K×/K×2`.
- `g_d(Z)=Z⁸+8Z⁶+20Z⁴+16Z²+2`, irreducible, y es el polinomio mínimo de
  `β=ζ₃₂−ζ₃₂⁻¹`:
  `β²=d₁`, `g_d(β)=0`, y en `Q[z]/(z¹⁶+1)` se tiene `β=z+z¹⁵`.
- El estabilizador de `β` en `(Z/32Z)^×` es exactamente `{1,15}`; el
  cociente tiene orden 8 y la clase de `5` tiene orden 8, luego
  `Gal(L/Q) ≅ (Z/32Z)^×/{1,15} ≅ C₈`.
- La extensión `1→C₂→C₈→C₄→1` no escinde: el único subgrupo de orden 4
  de `C₈` es `{0,2,4,6}` e intersecta al núcleo `{0,4}`; por tanto la
  clase en `H²(C₄,F₂)≅Z/2` es **no nula**.

## 4. Frontera diagonal `d=4`

`f=x⁴−4x²+2`, raíces `±α₁, ±α₃` con `α₁=√(2+√2)≈1.848`,
`α₃=√(2−√2)≈0.765`:

- filtro de signos exacto: `−α₃ < 4ℓ < α₃` (`|4ℓ|<0.7654`). El barrido
  `ℓ=k/2≥1/2` quedaba fuera (`4ℓ≥2`);
- ecuación de norma: `y²=f(4ℓ)/2 = 128ℓ⁴−32ℓ²+1`;
- curva elíptica birracional:
  `E: Y² = X³−32X²−512X+16384 = (X−32)(X²−512)`,
  con generador `R=(16,64)` y torsión `T=(32,0)`;
  la inversa es `ℓ = 2Y/(X²−512)` y el punto `nR` da
  `x=4ℓ`, `y=Xℓ²/2−1`.
- El certificado verifica `n=0..10`: dentro de la ventana de signos caen
  `n=2,4,6,8,10` y en todos ellos el testigo modular prueba que
  `(α−x)/α` no es cuadrado en `K`. No hay diagonal en esa ventana para
  estos puntos; el candidato de norma de menor altura es `ℓ=±1/7`
  (`n=2`), que ya falla el test exacto de cuadrado en `K`.

La obstrucción no es de signo ni de norma: es una obstrucción de clase
en `K×/K×2`. La frontera queda acotada en una curva de género 1.

## 5. Protocolo operable

```sh
python3 -B hecke_m_operador.py --verificar
python3 -B hecke_m_operador.py --listar
python3 -B hecke_m_operador.py --caso s3_cruzada
python3 -B hecke_m_operador.py --json
python3 -B hecke_m_operador.py --self-test
```

`hecke_m_operador.py` sólo usa `json`, `os`, `sys` y `fractions` (cero
floats, cero red, cero reloj). Verifica:

1. que cada raíz `u_i` y `d_i` satisface el polinomio y la traslación;
2. que cada máscara de `square_roots` tiene raíz exacta verificada por
   multiplicación en el cuerpo;
3. que cada máscara de `nonsquare_witnesses` tiene un homomorfismo
   módulo un primo no ramificado que da un residuo no cuadrado;
4. que de ahí se recomputan `ru,rv,rd,dimW,intersecciones,M,clase`;
5. que `G` tiene el orden y rango de permutación declarados y preserva
   el espacio de relaciones;
6. el cociclo `C4` (ciclotómico + `C8` no escindido) y los puntos `nR`
   de la frontera elíptica.
