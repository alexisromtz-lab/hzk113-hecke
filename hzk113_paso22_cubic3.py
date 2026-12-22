"""Paso 22 (H_BLOQUE_RANGO, d=3): cociclo en el cubico mas simple.

f_n(x) = x^3 - n x^2 - (n+3)x - 1,  Gal(f)=C3, u1u2u3=1.
H = <[u1],[u2],[u3]> <= K^x/K^x2, d_i = u_i - 4*ell, rv = dim<H,d>/dim H.
M = matriz 3x2 de coordenadas [d_i] en una base de H.
"""
import itertools
from fractions import Fraction
import sympy as sp

from hzk113_paso21_cubic import Cubic, f2_rank, f2_span


def square_masks(K, gens):
    n = len(gens)
    L = []
    for mask in range(1 << n):
        e = (Fraction(1), Fraction(0), Fraction(0))
        for i in range(n):
            if mask >> i & 1:
                e = K.mul(e, gens[i])
        if K.is_square(e)[0]:
            L.append(mask)
    return L


def in_span(K, el, basis):
    for mask in range(1 << len(basis)):
        e = el
        for i, b in enumerate(basis):
            if mask >> i & 1:
                e = K.mul(e, b)
        if K.is_square(e)[0]:
            return mask
    return None


def h_basis(K, us):
    basis = []
    for u in us:
        if in_span(K, u, basis) is None:
            basis.append(u)
    return basis


def analyze3(K, us, ell):
    L3 = square_masks(K, us)
    ru = 3 - f2_rank(L3)
    basis = h_basis(K, us)
    assert len(basis) == ru, (len(basis), ru)
    ds = []
    for u in us:
        ds.append(tuple(u[j] + (Fraction(4 * ell) if j == 0 else Fraction(0))
                        for j in range(3)))
    gens6 = list(us) + ds
    L6 = square_masks(K, gens6)
    dim6 = 6 - f2_rank(L6)
    rv = dim6 - ru
    M = []
    for d in ds:
        M.append(in_span(K, d, basis))
    return dict(ru=ru, rv=rv, basis=basis, ds=ds, M=M,
                q=K.f.subs(sp.symbols("x"), 4 * ell))


def word(M):
    return tuple("None" if m is None else format(m, "02b") for m in M)


def main():
    print("== barrido de cubicos mas simples y ell ==")
    rv0 = []
    for n in range(1, 13):
        K = Cubic(n, -(n + 3), 1)
        u1, u2, u3 = K.units_roots()
        us = (u1, u2, u3)
        for ell in range(1, 9):
            a = analyze3(K, us, ell)
            if a["rv"] == 0:
                rv0.append((n, ell, a))
    print(f"casos rv=0: {len(rv0)}")
    for n, ell, a in rv0[:40]:
        q = a["q"]
        print(f"  n={n:2d} ell={ell} ru={a['ru']} q={q:5d} "
              f"M={word(a['M'])}")
    return rv0


if __name__ == "__main__":
    main()
