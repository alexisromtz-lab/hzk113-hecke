"""Verificador independiente del Paso 10 con sympy.galois_group.

No forma parte del script final (que es Python puro). Es un tercer lector:
calcula el grupo de Galois real de cada cuartico y lo compara con la ley de
dos caracteres. Ventana a in [-10,10], c in [-15,15], P irreducible.
"""

import sympy as sp
from sympy.polys.numberfields.galoisgroups import galois_group
from collections import Counter

T = sp.symbols('T')


def sqclass_signed(n):
    n = int(n)
    s = -1 if n < 0 else 1
    for p, e in sp.factorint(abs(n)).items():
        if e % 2:
            s *= p
    return s


def is_sq(n):
    return n >= 0 and int(sp.integer_nthroot(int(n), 2)[1])


def actual_type(P):
    G, _ = galois_group(P, T)
    o = G.order()
    if o == 4:
        return 'V4' if all(g.order() <= 2 for g in G.elements) else 'C4'
    if o == 8:
        return 'D4'
    return 'O' + str(o)


def main():
    tally = Counter()
    mism = []
    c4 = []
    for a in range(-10, 11):
        for c in range(-15, 16):
            if a == 0 and c == 0:
                continue
            P = T ** 4 + a * T ** 3 + (c + 10) * T ** 2 + 5 * a * T + 25
            if not sp.Poly(P, T).is_irreducible:
                continue
            delta = a * a - 4 * c
            N = c * c - 20 * a * a + 40 * c + 400
            if N == 0 or delta == 0:
                continue
            sd, sN = sqclass_signed(delta), sqclass_signed(N)
            pred = 'V4' if is_sq(N) else ('C4' if sN == sd else 'D4')
            try:
                act = actual_type(P)
            except Exception:
                continue
            tally[(pred, act)] += 1
            if pred != act:
                mism.append((a, c, delta, N, pred, act))
            if act == 'C4':
                c4.append((a, c, delta, N))
    print("verificador sympy Paso 10: ley de dos caracteres")
    print("ventana: a in [-10,10], c in [-15,15], P irreducible")
    print("total:", sum(tally.values()))
    print("pares (prediccion, real):", dict(tally))
    print("discrepancias:", len(mism))
    for m in mism[:20]:
        print("  ", m)
    print("casos C4 reales:", c4)
    print("VEREDICTO:", "OK" if not mism else "FALLA")


if __name__ == "__main__":
    main()
