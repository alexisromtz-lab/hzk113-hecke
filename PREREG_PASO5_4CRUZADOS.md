# Pre-registro — Paso 5: H_ZK_113, régimen sin simetrías de signo

Fecha: 2026-12-18

## Corrección de conteo de términos cruzados
En P^4 hay 5 coordenadas; el grupo de cambios de signo es (Z/2)^5 / {global}
≅ (Z/2)^4 (4 generadores). Cada término cruzado x_i*x_j impone una condición
ε_i ε_j = 1 (una ecuación sobre F_2). Por tanto **3 términos cruzados dejan,
como mínimo, un (Z/2) residual**. Para romper todas las simetrías de signo
hacen falta **4 términos cruzados** que formen un árbol generador sobre las
5 coordenadas. Se usa la cadena:
x0-x1 (en Q1), x1-x2 (en Q1), x2-x3 (en Q2), x3-x4 (en Q3).

## Curva pre-registrada (p = 5)
Sobre F_5, con coeficientes (a,b,c,d) = (1,1,2,2):
```
Q1 = x0^2 + x1^2 - x2^2 + x0*x1 + x1*x2
Q2 = x1^2 + x2^2 - x3^2 + 2*x2*x3
Q3 = x2^2 + x3^2 - x4^2 + 2*x3*x4
```

### Lisitud sobre la clausura algebraica (antes del conteo)
- Barrido en P^4(F_5) y P^4(F_25): 0 puntos singulares
  (N_1=20, N_2=36 en ese barrido de lisitud).
- Análisis algebraico de los menores 3x3 del Jacobiano (dependencia lineal de
  las 3 filas del gradiente):
  - Si 2x0+x1 != 0: la independencia de la columna x0 obliga a que las filas
    r2,r3 sean proporcionales; eso exige x1=0 y conduce a una contradicción
    (x2=-x3 junto con x2^2=3x3^2 => x3=0 => punto cero).
  - Si 2x0+x1 = 0 (=> x1=3x0): las filas reducidas dan (A,B)=(2x0+x2,3x0-2x2)
    != (0,0), y los menores obligan a D*G = (x2-x3)(x3-x4)=0.
    * D=0 (x2=x3): los menores exigen x2^2=2x0^2 y Q's dan x0(x0+3x2)=0,
      imposible salvo el punto cero.
    * G=0 (x4=x3): las Q's se reducen (con x0 != 0, x0=1) a
      u^2=3v^2, v^2=1+u, u(1+v)=2, lo que implica v^4+1=0 y
      v^3+v^2-v-3=0; su gcd sobre F_5 es 1 (resto 2), sin solución.
  => no hay singulares en \bar{F}_5; C es lisa de género 5.

## Predicción estructural (antes del cálculo de P_1(T))
- Grupo residual de signos: trivial => sin bloques de caracteres de signo.
- Predicción falsable de H_ZK_113:
  1. P_1(T) de grado 10 debe dejar de tener factores cuadráticos/cuárticos
     forzados; debe aparecer un factor irreducible de grado 10
     (equivalente: J(C) simple sobre F_5), salvo isogenia accidental.
  2. Debe perderse la paridad en T observada en v2/H6: deben aparecer
     coeficientes impares no nulos (c_1,c_3,c_5,c_7,c_9 != 0 en general).
- Contador exacto O(q) (homogeneidad en (x2,x3)):
  con q=5^r, chi carácter cuadrático, fijando (x2=1,x3=t) y (x2=0,x3=1):
  ```
  B = x3^2 - x2^2 - c*x2*x3              (Q2: x1^2 = B)
  Δ4 = d^2*x3^2 + 4*(x2^2 + x3^2)        (Q3 en x4)
  Δ0 = (a^2-4)*B + 4*x2^2 - 4*b*x1*x2    (Q1 en x0)
  w(x2,x3) = (1+chi(Δ4)) * sum_{x1^2=B} (1+chi(Δ0))
  N_r = sum_{t in F_q} w(1,t) + w(0,1)
  ```
  Se usará una tabla de raíces cuadradas precomputada (O(q)) para evaluar
  los dos x1=±sqrt(B) cuando chi(B)=1.
- Verificación independiente: el contador O(q) debe coincidir con la
  enumeración directa ya usada en el barrido de lisitud para r=1 (N_1=20) y
  r=2 (N_2=36).

## Criterios de falsación
- Aparición de factor cuadrático/cuártico (fracaso de la ruptura completa).
- Coeficientes impares todos nulos (persistencia de paridad).
- Fallo de ecuación funcional / RH.
- Discrepancia con enumeración directa en r=1 o r=2.
