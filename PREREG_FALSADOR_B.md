# Pre-registro — Falsador B (H_ZK_112 rama no diagonal)

Fecha: 2026-12-18
Curva: intersección en P^4 sobre F_5 definida por
- Q1 = x0^2 + x1^2 - x2^2 + lambda*x0*x1, con lambda = 1 (fijo)
- Q2 = x1^2 + x2^2 - x3^2
- Q3 = x2^2 + x3^2 - x4^2

## Verificación de lisa (previa)
Enumeración sobre P^4(F_5): 0 puntos singulares racionales para lambda=1
(y para lambda=4). (lambda=2,3 tienen 4 puntos singulares racionales.)

## Predicción estructural (antes del cálculo de P_1(T))
- El término cruzado x0*x1 rompe la simetría (Z/2)^4 reduciéndola a H'=(Z/2)^3
  (flips de x2,x3,x4; el flip de x0 y x1 simultáneo es equivalente al global).
- Caracteres de H' en H^0(K_C)≅H^0(O_C(1)) con el twist det:
  si elegimos lift con eps0=eps1=1, det=eps2*eps3*eps4, y
    chi_0 = chi_1 = det*1 = eps2*eps3*eps4   (multiplicidad 2)
    chi_2 = det*eps2 = eps3*eps4              (multiplicidad 1)
    chi_3 = eps2*eps4                          (multiplicidad 1)
    chi_4 = eps2*eps3                          (multiplicidad 1)
  => multiplicidades (2,1,1,1).
- Por Kani–Rosen, sobre F_5:
    J(C) ~ A_2 × E_2 × E_3 × E_4   (dimensiones 2+1+1+1 = 5).
  Por tanto, el polinomio de Weil P_1(T) de grado 10 debe factorizar
  como (cuártica) × (tres cuadráticas), NO como irreducible de grado 10.
- La cuártica es el factor de Weil de A_2:
    - si es irreducible sobre Q => A_2 es simple (no isógena a producto de elípticas);
    - si se parte en dos cuadráticas => A_2 es isógena a E×E' (isogenia extra).
  En ningún caso debe aparecer un factor irreducible de grado > 4.

## Predicción del método de conteo
Para lambda=1, con q=5^r y chi el carácter cuadrático de F_q:
  #afín = sum_{x2,x3 in F_q} (1+chi(x3^2-x2^2)) * (1+chi(Delta)) * (1+chi(x2^2+x3^2)),
  Delta = 2*(x2^2+x3^2)  (en F_5: -3 ≡ 7 ≡ 2).
  N_r = (#afín - 1)/(q-1).
Como chi(2) = (-1)^r en F_{5^r}, para r impar se cancela todo salvo C=0:
  predicción pre-registrada: N_r = 0 para r = 1,3,5;
  y N_2, N_4 se calculan exactamente (r=2: q=25; r=4: q=625).
(Verificación local previa para r=1 por fuerza bruta: N_1=0.)

## Criterios de falsación
1. N_1,N_3,N_5 distintos de 0, o fallo de la ecuación funcional de P_1(T)
   tras reconstruirlo por Newton con S_r=5^r+1-N_r (r=1..5).
2. P_1(T) con un factor irreducible de grado > 4.
3. P_1(T) sin factorización cuártica × 3 cuadráticas (por ejemplo irreducible
   de grado 10, que correspondería a que la simetría (Z/2)^3 no actúa como
   predice la tabla de caracteres).
4. P_1(T) que no cumpla RH (cotas de Hasse en los factores cuadráticos; y
   comprobación de la cuártica).
