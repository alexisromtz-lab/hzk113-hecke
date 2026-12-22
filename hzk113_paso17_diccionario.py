"""H_ZK_113 / Paso 17: diccionario completo de residuos en los dos puntos
criticos 0 y 4*ell.

Cierre de H1:
  Para alpha=A+B*sqrt(Delta) en K_f=Q(sqrt(Delta)) con Norm(alpha)=q0^2
  cuadrado racional, se cumple [alpha]=[2(A-q0)] en K_f^x/K_f^x2.
  Esto da el residuo unario de:
    - u1 (Norm p=f(0)): r_p = s-2*sqrt(p) si p=p0^2;
    - d1=u1-4ell (Norm q=f(4ell)): si q=q0^2,
      r_q = s-8ell-2*q0;
    - beta=d1/u1 = 1-4ell/u1 (Norm q/p): si q/p=qp0^2,
      A_beta=1-2ell*s/p, r_beta=2*(A_beta-qp0).

Criterio unificado para G_Q = <[p],[Delta], r_p si p cuadrado> en Q^x/Q^x2:
  t_q (q in H) <=> [q] in G_Q.
  t1 (d1 in H):
      si q cuadrado:              [r_q] in G_Q;
      si q/p cuadrado (q no sq):  [r_beta] in G_Q;
      en otro caso:               falso (obstruccion de norma).
Se verifica 0 discrepancias en 11 primos x 2852 pares = 31372 casos.

Ademas se mide la estratificacion en |s|<=12,|p|<=25 para primos hasta 43:
la hipotesis de estabilizacion en 6 es falsa; hay un esqueleto generico de
4 estratos (rv=2) y estratos de colision esporadicos (rv=0 o rv=1).
"""

from fractions import Fraction
from math import isqrt

import hzk113_paso16_generalizacion as P16
import hzk113_paso15_familias as P15
import hzk113_paso10_final as P10

mulc = P15.mul_class


def sqclass_int(n):
    return P10.sqclass_signed(n)


def sqclass_frac(fr):
    return sqclass_int(fr.numerator * fr.denominator)


def in_span(val, gens, is_frac=False):
    v = sqclass_frac(val) if is_frac else sqclass_int(val)
    span = {1}
    for g in gens:
        span |= {mulc(x, g) for x in list(span)}
    return v in span


def frac_sqrt(fr):
    if fr < 0:
        return None
    n = isqrt(fr.numerator)
    d = isqrt(fr.denominator)
    if n * n == fr.numerator and d * d == fr.denominator:
        return Fraction(n, d)
    return None


def gens_Q(s, p, Delta):
    gens = [p, Delta]
    if p > 0 and isqrt(p) ** 2 == p:
        gens.append(s - 2 * isqrt(p))
    return gens


def prediccion_dos_puntos(s, p, ell, a):
    """Devuelve (tq_pred, t1_pred, rama_t1, residuo_t1)."""
    Delta = a["Delta"]
    q = a["q0"]
    G = gens_Q(s, p, Delta)
    tq_pred = in_span(Fraction(q), G, True)

    q0 = frac_sqrt(Fraction(q))
    if q0 is not None:
        branch = "q_sq"
        residuo = Fraction(s - 8 * ell) - 2 * q0
        t1_pred = in_span(residuo, G, True)
    else:
        qp0 = frac_sqrt(Fraction(q, p))
        if qp0 is not None:
            branch = "q/p_sq"
            A_beta = Fraction(1) - Fraction(2 * ell * s, p)
            residuo = 2 * (A_beta - qp0)
            t1_pred = in_span(residuo, G, True)
        else:
            branch = "none"
            residuo = None
            t1_pred = False
    return tq_pred, t1_pred, branch, residuo


def seccion_A():
    print("=" * 78)
    print("SECCION A - diccionario completo en 0 y 4*ell (11 primos)")
    print("=" * 78)
    print("Lema: alpha=A+B*sqrt(Delta), Norm(alpha)=q0^2 =>")
    print("      [alpha]=[2(A-q0)] en K_f^x/K_f^x2.")
    print("G_Q = <[p], [Delta], r_p=[s-2sqrt(p)] si p es cuadrado> en Q^x/Q^x2")
    print("t_q: [q] in G_Q")
    print("t1 : si q=q0^2 -> [s-8ell-2q0] in G_Q;")
    print("     si q/p=qp0^2 (q no cuadrado) ->")
    print("        [2(1-2ell*s/p-qp0)] in G_Q; si no, falso.")
    print()
    ells = [2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31]
    totals = {"valid": 0, "tq_fail": 0, "t1_fail": 0,
              "q_sq": 0, "q/p_sq": 0, "none": 0}
    print(f"{'ell':>3s} {'valid':>6s} {'tq_fail':>7s} {'t1_fail':>7s} "
          f"{'q_sq':>6s} {'q/p_sq':>6s} {'none':>6s}")
    for ell in ells:
        cnt = {"valid": 0, "tq_fail": 0, "t1_fail": 0,
               "q_sq": 0, "q/p_sq": 0, "none": 0}
        for s in range(-25, 26):
            for p in range(-36, 37):
                a = P16.kummer_l(s, p, ell)
                if a is None:
                    continue
                cnt["valid"] += 1
                tq_pred, t1_pred, branch, _ = prediccion_dos_puntos(s, p, ell, a)
                cnt["tq_fail"] += int(tq_pred != a["tq"])
                cnt["t1_fail"] += int(t1_pred != a["t1"])
                cnt[branch] += 1
        for k in totals:
            totals[k] += cnt[k]
        assert cnt["valid"] == 2852
        assert cnt["tq_fail"] == 0 and cnt["t1_fail"] == 0
        print(f"{ell:3d} {cnt['valid']:6d} {cnt['tq_fail']:7d} "
              f"{cnt['t1_fail']:7d} {cnt['q_sq']:6d} "
              f"{cnt['q/p_sq']:6d} {cnt['none']:6d}")
    print()
    print(f"TOTAL: valid={totals['valid']} tq_fail={totals['tq_fail']} "
          f"t1_fail={totals['t1_fail']}")
    print(f"ramas t1: q_sq={totals['q_sq']} q/p_sq={totals['q/p_sq']} "
          f"none={totals['none']}")
    assert totals["valid"] == 11 * 2852
    assert totals["tq_fail"] == 0 and totals["t1_fail"] == 0
    print("=> 0 discrepancias en", totals["valid"], "casos exactos.")


def seccion_B():
    print("\n" + "=" * 78)
    print("SECCION B - H1: rama q/p cuadrado y resguardo de signo")
    print("=" * 78)
    ells6 = [2, 3, 5, 7, 11, 13]
    cnt = {"q_sq": 0, "q/p_sq": 0, "none": 0,
           "q_nsq_t1T": 0, "q_nsq_t1F": 0, "norm_viol": 0,
           "t1_fail": 0, "tq_fail": 0}
    for ell in ells6:
        for s in range(-25, 26):
            for p in range(-36, 37):
                a = P16.kummer_l(s, p, ell)
                if a is None:
                    continue
                tq_pred, t1_pred, branch, _ = prediccion_dos_puntos(s, p, ell, a)
                cnt["tq_fail"] += int(tq_pred != a["tq"])
                cnt["t1_fail"] += int(t1_pred != a["t1"])
                cnt[branch] += 1
                q_sq = frac_sqrt(Fraction(a["q0"])) is not None
                if not q_sq:
                    if a["t1"]:
                        cnt["q_nsq_t1T"] += 1
                        sqq = sqclass_int(a["q0"])
                        sqp = sqclass_int(p)
                        if not (sqq == 1 or sqq == sqp):
                            cnt["norm_viol"] += 1
                    else:
                        cnt["q_nsq_t1F"] += 1
    print("caja |s|<=25, |p|<=36, ell in {2,3,5,7,11,13} (17112 casos):")
    print(" ", cnt)
    assert cnt["tq_fail"] == 0 and cnt["t1_fail"] == 0
    assert cnt["norm_viol"] == 0
    print()
    print("Resguardo de signo: cambiar q0 por -q0 cambia el residuo")
    print("2(A-q0) por 2(A+q0); su producto es 4(A^2-q0^2)=4*Delta*B^2,")
    print("es decir difieren por [Delta], que ya esta en G_Q. Ademas")
    print("A-2q0=0 implicaria Norm=q0^2 y Delta=0, excluido (Delta no")
    print("cuadrado); el signo nunca anula el criterio.")


def seccion_C():
    print("\n" + "=" * 78)
    print("SECCION C - estratos para primos grandes: 6 no se estabiliza")
    print("=" * 78)
    ells = [2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43]
    print(f"{'ell':>3s} {'estratos':>8s} {'extra':>4s}")
    print("(caja principal |s|<=12, |p|<=25, 792 validos por ell)")
    for ell in ells:
        strata = {}
        for s in range(-12, 13):
            for p in range(-25, 26):
                a = P16.kummer_l(s, p, ell)
                if a is None:
                    continue
                key = (a["gtype"], a["ru"], a["rv"])
                strata[key] = strata.get(key, 0) + 1
        core = [("C2", 0, 2), ("C4", 1, 2), ("D4", 2, 2), ("V4", 1, 2)]
        present_core = all(k in strata for k in core)
        extra = sorted(k for k in strata if k not in core)
        extra_str = ",".join(f"{k[0]}/r{k[2]}" for k in extra)
        print(f"{ell:3d} {len(strata):8d} {len(extra):4d} "
              f"{'core4' if present_core else 'CORE?'}  {extra_str}")
    print()
    print("Hipotesis '6 estable desde ell=11' falsada:")
    print("11,13,17 -> 6; 19,23,29 -> 5; 31 -> 6; 37 -> 4; 41,43 -> 5.")
    print("Lo estable es el esqueleto generico de 4 estratos con rv=2")
    print("(C2/ru0, C4/ru1, D4/ru2, V4/ru1); los estratos extra son")
    print("colisiones rv=0 o rv=1 que entran y salen segun las clases")
    print("de q, q/p y p en la caja.")


def seccion_D():
    print("\n" + "=" * 78)
    print("RESUMEN PASO 17 Y PROYECCION")
    print("=" * 78)
    print("1. Diccionario de dos puntos cerrado:")
    print("   r_p/p, r_q, r_beta con G_Q determinan t_q y t1.")
    print("   0 fallos en 11*2852=31372 casos; H1 con 0 fallos en 17112.")
    print("2. El criterio no depende del signo de sqrt: la ambiguedad")
    print("   es multiplicar por [Delta], ya incluida en G_Q.")
    print("3. Estratificacion: esqueleto generico de 4 estratos (rv=2)")
    print("   + colisiones esporadicas; no hay estabilizacion en 6.")
    print("4. Proyeccion a dimension d:")
    print("   el morfismo T->T+ell/T tiene 2 puntos criticos 0 y 4ell;")
    print("   en grado d la norma deja de ser cuadratica y el residuo")
    print("   unario pasa a una clase en H1(G,mu2) / cociente de normas.")
    print("   El cociclo [c] de (-12,8) es la version no trivial de ese")
    print("   mismo dato; el esqueleto generico y las colisiones esporadicas")
    print("   son el modelo de estratificacion a proyectar.")
    print("\nPASO 17 COMPLETO.")


if __name__ == "__main__":
    seccion_A()
    seccion_B()
    seccion_C()
    seccion_D()
