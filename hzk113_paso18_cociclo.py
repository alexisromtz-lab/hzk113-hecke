"""H_ZK_113 / Paso 18: clasificacion exacta de las relaciones de cociclo
(d1,d2) dentro de H en las dos ramas del diccionario de dos puntos.

H_COCICLO_QP:
  Si d1*u1^a*u2^b es cuadrado en K_f, tomando Norm:
     Norm(d1*u1^a*u2^b) = q * p^(a+b).
  Para relaciones no triviales con p no cuadrado en K (D4):
     (1,0) diagonal: Norm=q/p  -> exige q/p cuadrado;
     (0,1) cruzada : Norm=q*p  -> exige q/p cuadrado;
     (1,1) central : Norm=q*p^2 -> exige q cuadrado.
  Por tanto el cociclo cruzado d1~u2 (testigo (-12,8)) vive
  exactamente en la rama q/p=q0^2 (q no cuadrado).

Resultados verificados en 11 primos x 2852 = 31372 casos:
  - (-12,8) ell=5: q=648, q/p=81=9^2, rel(d1)={(0,1)}, rel(d2)={(1,0)},
    q~u1u2; es D4/ru2/rv0 (>= 8 ciclos, cociclo cruzado).
  - Rama q no cuadrado, q/p cuadrado: 441 casos; D4 431 (diagonal 44,
    cruzada 36, ninguna 351) y C4 10 (ambas 2, ninguna 8).
    El residuo r_beta=2(1-2ell*s/p-sqrt(q/p)) separa diagonal/cruzada
    modulo <[Delta]>: r_beta en {1,Delta} -> (1,0); en {p,pDelta}->(0,1);
    fuera de G_Q -> sin relacion. 0 fallos.
  - Rama q cuadrado: D4 rv0 con relacion central (1,1) 37 casos;
    V4 rv0 con ambas (1,0),(0,1) 4 casos (u1~u2 por p cuadrado);
    el resto rv=1 sin relacion. 0 fallos.
  - Simetria de conjugacion rel(d2)=swap(rel(d1)): 0 fallos.
  - Total rv=0: 123 casos = q/p_sq 82 + q_sq 41.

No hay una obstruccion de cociclo separada del diccionario de dos puntos:
las tres geometrias no triviales (diagonal, cruzada, central) son las
tres direcciones no nulas de <u1,u2> y las decide la rama de residuos.
"""

from fractions import Fraction
from collections import Counter

import hzk113_paso16_generalizacion as P16
import hzk113_paso17_diccionario as P17
import hzk113_paso10_final as P10


def relations(K, d, u1, u2):
    out = []
    for a in (0, 1):
        for b in (0, 1):
            e = d
            if a:
                e = K.mul(e, u1)
            if b:
                e = K.mul(e, u2)
            if K.sqrt(e) is not None:
                out.append((a, b))
    return tuple(out)


def sqclass_fraction(fr):
    return P10.sqclass_signed(fr.numerator * fr.denominator)


def seccion_A():
    print("=" * 78)
    print("SECCION A - testigo (-12,8), ell=5")
    print("=" * 78)
    a = P16.kummer_l(-12, 8, 5)
    assert a is not None and a["q0"] == 648 and Fraction(648, 8) == 81
    K, u1, u2, d1, d2 = a["K"], a["u1"], a["u2"], a["d1"], a["d2"]
    rel1 = relations(K, d1, u1, u2)
    rel2 = relations(K, d2, u1, u2)
    relq = relations(K, (Fraction(a["q0"]), Fraction(0)), u1, u2)
    print(f"s={-12}, p=8, ell=5, Delta={a['Delta']}, q=f(20)={a['q0']}")
    print(f"q/p = {Fraction(a['q0'], 8)} = 9^2  (rama q/p cuadrado)")
    print(f"tq={a['tq']}, t1={a['t1']}, ru={a['ru']}, rv={a['rv']}, "
          f"tipo={a['gtype']}, orden Gal(P8)={a['total']}")
    print(f"rel(d1)={rel1}, rel(d2)={rel2}, rel(q)={relq}")
    assert rel1 == ((0, 1),) and rel2 == ((1, 0),) and relq == ((1, 1),)
    print("=> cociclo cruzado puro: d1~u2, d2~u1, q~u1u2 (p).")


def seccion_B():
    print("\n" + "=" * 78)
    print("SECCION B - H_COCICLO_QP en 11 primos x 2852 = 31372 casos")
    print("=" * 78)
    ells = [2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31]
    qpsq = Counter()
    qsq = Counter()
    fails = []
    totals = Counter()
    for ell in ells:
        for s in range(-25, 26):
            for p in range(-36, 37):
                a = P16.kummer_l(s, p, ell)
                if a is None:
                    continue
                totals["valid"] += 1
                q = Fraction(a["q0"])
                q0 = P17.frac_sqrt(q)
                if q0 is None:
                    qp0 = P17.frac_sqrt(q / p)
                    if qp0 is not None:
                        totals["q/p_sq"] += 1
                        K, u1, u2, d1, d2 = (
                            a["K"], a["u1"], a["u2"], a["d1"], a["d2"])
                        rel1 = relations(K, d1, u1, u2)
                        rel2 = relations(K, d2, u1, u2)
                        if rel2 != tuple(sorted((b, aa) for aa, b in rel1)):
                            fails.append(("sym", ell, s, p, rel1, rel2))
                        qpsq[(a["gtype"], a["t1"], rel1)] += 1
                        if a["gtype"] == "D4":
                            A = Fraction(1) - Fraction(2 * ell * s, p)
                            rb = 2 * (A - qp0)
                            cl = sqclass_fraction(rb)
                            pcl = P10.sqclass_signed(p)
                            Dcl = P10.sqclass_signed(a["Delta"])
                            if cl in (1, Dcl):
                                pred = ((1, 0),)
                            elif cl in (pcl, P10.sqclass_signed(p * a["Delta"])):
                                pred = ((0, 1),)
                            else:
                                pred = ()
                            if pred != rel1:
                                fails.append(("orient", ell, s, p, rel1, pred, cl))
                        else:
                            tq_pred, t1_pred, _, _ = P17.prediccion_dos_puntos(
                                s, p, ell, a)
                            if t1_pred != (rel1 != ()):
                                fails.append(("c4", ell, s, p, rel1, t1_pred))
                    else:
                        totals["none"] += 1
                        continue
                else:
                    totals["q_sq"] += 1
                    K, u1, u2, d1, d2 = (
                        a["K"], a["u1"], a["u2"], a["d1"], a["d2"])
                    rel1 = relations(K, d1, u1, u2)
                    rel2 = relations(K, d2, u1, u2)
                    if rel2 != tuple(sorted((b, aa) for aa, b in rel1)):
                        fails.append(("sym", ell, s, p, rel1, rel2))
                    qsq[(a["gtype"], a["ru"], a["rv"], a["t1"], rel1)] += 1
                    tq_pred, t1_pred, _, _ = P17.prediccion_dos_puntos(
                        s, p, ell, a)
                    if t1_pred != (rel1 != ()):
                        fails.append(("q_sq_mem", ell, s, p, rel1, t1_pred))
                if a["rv"] == 0:
                    totals["rv0"] += 1

    print("Totales por rama:")
    print(" ", dict(totals))
    assert totals["valid"] == 31372
    assert totals["rv0"] == 123

    print("\nRama q no cuadrado, q/p cuadrado (441 casos):")
    for k in sorted(qpsq, key=str):
        print(f"  tipo={k[0]} t1={k[1]} rel={k[2]}: {qpsq[k]}")
    assert qpsq[("D4", True, ((1, 0),))] == 44
    assert qpsq[("D4", True, ((0, 1),))] == 36
    assert qpsq[("D4", False, ())] == 351
    assert qpsq[("C4", True, ((0, 1), (1, 0)))] == 2
    assert qpsq[("C4", False, ())] == 8

    print("\nRama q cuadrado (426 casos):")
    for k in sorted(qsq, key=str):
        print(f"  tipo={k[0]} ru={k[1]} rv={k[2]} t1={k[3]} rel={k[4]}: {qsq[k]}")
    assert qsq[("D4", 2, 0, True, ((1, 1),))] == 37
    assert qsq[("V4", 1, 0, True, ((0, 1), (1, 0)))] == 4

    print("\nFallos de orientacion, simetria o pertenencia:", len(fails))
    assert len(fails) == 0
    print("Separacion diagonal/cruzada por r_beta modulo <[Delta]>: 0 fallos.")
    print("Simetria rel(d2)=swap(rel(d1)): 0 fallos.")


def seccion_C():
    print("\n" + "=" * 78)
    print("SECCION C - dicotomia de geometrias y proyeccion")
    print("=" * 78)
    print("rv=0: 123 casos = 82 en rama q/p_sq + 41 en rama q_sq.")
    print("Relaciones no triviales en H=<u1,u2> (D4, u1,u2 independientes):")
    print("  (1,0) diagonal d1~u1     : 44  (rama q/p_sq)")
    print("  (0,1) cruzada  d1~u2     : 36  (rama q/p_sq; testigo (-12,8))")
    print("  (1,1) central  d1~p=u1u2 : 37  (rama q_sq)")
    print("Cuando ru=1 (u1~u2, p cuadrado en K), ambas relaciones coinciden:")
    print("  V4 rv0 (p cuadrado racional): 4  en rama q_sq)")
    print("  C4 rv0 (p~Delta): 2  en rama q/p_sq)")

    print("\nLectura de familia:")
    print("  * Las dos ramas de residuos corresponden a dos geometrias de cociclo:")
    print("    q/p cuadrado -> caracteres distinguidos u1 vs u2 (diagonal/cruzado);")
    print("    q cuadrado   -> caracter central p=u1u2 (d1~p).")
    print("  * No hay obstruccion de cociclo fuera del diccionario de dos puntos:")
    print("    el misma residuo r_beta decide la orientacion modulo <[Delta]>.")
    print("  * En grado d>=3 las relaciones forman un subespacio de F_2^d;")
    print("    las tres geometrias de d=2 son las tres direcciones no nulas.")
    print("  * Estratificacion: esqueleto generico de 4 estratos rv=2 +")
    print("    colisiones en las cuadricas q=c^2, q/p=c^2 y p=c^2.")
    print("  * Siguiente frente natural (Paso 19): d=2 con ell=3,7 y ley de")
    print("    dos caracteres general; despues d>=3 con obstruccion en H^1.")
    print("\nPASO 18 COMPLETO.")


if __name__ == "__main__":
    seccion_A()
    seccion_B()
    seccion_C()
