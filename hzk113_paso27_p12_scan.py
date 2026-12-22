"""Paso 27: ?es P12 siempre irreducible para f cubico irreducible?"""
import sympy as sp
from collections import Counter
T, X = sp.symbols("T x")


def p12(f, ell):
    return sp.expand(T ** 6 * f.subs(X, (T + sp.Rational(ell) / T) ** 2))


def scan(pvals, qvals, ells):
    red = []
    tot = 0
    kind = Counter()
    for p in pvals:
        for q in qvals:
            D = -4 * p ** 3 - 27 * q ** 2
            if D == 0:
                continue
            f = X ** 3 + p * X + q
            if not sp.Poly(f, X).is_irreducible:
                continue
            sq = int(round(abs(D) ** 0.5)) ** 2 == abs(D)
            for ell in ells:
                tot += 1
                fac = sp.factor_list(p12(f, ell), T)
                if len(fac[1]) > 1:
                    red.append((p, q, D, sq, ell,
                                sorted([m for _, m in fac[1]], reverse=True)))
                kind[(sq, len(fac[1]) > 1)] += 1
    print(f"casos: {tot}; P12 reducibles: {len(red)}; por tipo: {dict(kind)}")
    for r in red[:60]:
        print("  RED", r)
    return red


if __name__ == "__main__":
    scan(range(-12, 0), range(-10, 11), range(1, 9))
