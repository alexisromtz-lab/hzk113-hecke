# Enmienda al pre-registro — Falsador B v2

Fecha: 2026-12-18

## Resultado del pre-registro v1 (lambda=1, Q1 + x0*x1)
El pre-registro v1 falló en su **verificación de lisitud previa**: aunque no hay
puntos singulares racionales en F_5, la curva es **singular sobre F_25**:
se hallaron 4 puntos singulares (por ejemplo [1:3:8:11:0] y sus conjugados),
y el mismo fenómeno ocurre para todo lambda en F_5^* (lambda=2,3 ya tienen
singulares racionales en F_5; lambda=1,4 tienen 4 singulares en F_25).
La enumeración directa sobre F_25 confirmó el conteo N_2=60 del contador O(q^2),
pero la curva no tiene género 5 liso (el polinomio de Weil reconstruido no
debe factorizar como 3 cuadráticas × cuartica). Se descarta lambda=1 con
+x0*x1 como falsador válido y se conserva este registro del fallo.

## Falsador B v2 (pre-registrado antes del cálculo de P_1(T))
Curva sobre F_5:
- Q1 = x0^2 + x1^2 - x2^2 + lambda*x2*x3, con lambda = 2 fijo
- Q2 = x1^2 + x2^2 - x3^2
- Q3 = x2^2 + x3^2 - x4^2

### Lisitud
- Enumeración en P^4(F_25): 0 puntos singulares para lambda=2 y lambda=3
  (lambda=1,4 tienen 4 singulares en F_25).
- Análisis de los menores 3x3 del Jacobiano: para lambda=2 (y 3) no hay
  soluciones singulares en la clausura algebraica; las condiciones de
  rango < 3 en las cartas x2=0, x2=1, x0=0, x4=0 exigen lambda = +-1
  (o raíces de x3^2=3 incompatibles con lambda en F_5). Por tanto C es lisa
  de género 5.

### Predicción estructural (antes del cálculo)
- Simetría residual: H' = {eps : eps2*eps3=1} / {global -1} ≅ (Z/2)^3.
- Representación en H^0(K_C) ≅ H^0(O_C(1)) con twist det. Con representante
  eps2=eps3=1: det = eps0*eps1*eps4, y los caracteres son
    chi_0 = eps1*eps4           (mult 1)
    chi_1 = eps0*eps4           (mult 1)
    chi_2 = chi_3 = eps0*eps1*eps4 (mult 2)
    chi_4 = eps0*eps1           (mult 1)
  => multiplicidades (1,1,2,1). El carácter doble corresponde a las variables
  x2,x3 del término cruzado.
- Por Kani–Rosen sobre F_5:
    J(C) ~ A_2 × E_0 × E_1 × E_4   (2+1+1+1 = 5).
- P_1(T) de grado 10 debería ser (cuártica de A_2) × (tres cuadráticas
  elípticas de trazas enteras a con |a| <= 2*sqrt(5)).
  - Cuártica irreducible sobre Q => A_2 simple.
  - Cuártica partida en dos cuadráticas => A_2 isógena a E×E'.
  - Ningún factor irreducible de grado > 4.

### Contador exacto para lambda=2 (derivado, O(q))
Con q = 5^r y chi el carácter cuadrático de F_q:
  N_r = 8 + sum_{t in F_q} (1+chi(t^2-1)) (1+chi(t^2+1)) (1+chi(2-t^2-lambda*t)).
Justificación: x2=0 aporta 8 puntos proyectivos (x3=0 contribuye 1 afín y
x3!=0 aporta 8(q-1) porque -1 es cuadrado en toda extensión de F_5);
para x2!=0, poner t=x3/x2 y usar chi(x2^2)=1; B=x3^2-x2^2=x2^2(t^2-1),
C=x3^2+x2^2=x2^2(t^2+1), D=2x2^2-x3^2-lambda*x2*x3=x2^2(2-t^2-lambda*t).

### Criterios de falsación
1. Cualquier factor irreducible de P_1(T) de grado > 4.
2. Ausencia de exactamente 3 factores cuadráticos elípticos (1-aT+5T^2)
   y resto cuártico.
3. Fallo de la ecuación funcional o de RH en los factores.
4. Inconsistencia entre el contador O(q) y enumeración directa en r=1,2.
