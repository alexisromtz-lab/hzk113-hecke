"""Paso 28 (d=4): f=x^4-4x^2+1, Gal=V4, K_f=Q(sqrt2,sqrt3).

Base 1,a,b,c con a^2=2,b^2=3,c^2=6, ab=c.
Test de cuadrados exacto por 4 embebimientos y 16 patrones de signo.
"""
import itertools
from fractions import Fraction
import mpmath as mp
import sympy as sp

mp.mp.dps = 80
X = sp.symbols("x")
s2, s3 = mp.sqrt(2), mp.sqrt(3)
EMB = [(s2, s3, s2 * s3), (s2, -s3, -s2 * s3),
       (-s2, s3, -s2 * s3), (-s2, -s3, s2 * s3)]


def mul(u, v):
    x0, x1, x2, x3 = u
    y0, y1, y2, y3 = v
    return (x0 * y0 + 2 * x1 * y1 + 3 * x2 * y2 + 6 * x3 * y3,
            x0 * y1 + x1 * y0 + 3 * x2 * y3 + 3 * x3 * y2,
            x0 * y2 + x2 * y0 + 2 * x1 * y3 + 2 * x3 * y1,
            x0 * y3 + x3 * y0 + x1 * y2 + x2 * y1)


def ev(u, emb):
    a, b, c = emb
    return u[0] + u[1] * a + u[2] * b + u[3] * c


def is_square(u):
    vals = [ev(u, e) for e in EMB]
    if any(v < 0 for v in vals):
        return False, None
    sq = [mp.sqrt(v) for v in vals]
    for signs in itertools.product([1, -1], repeat=4):
        y = [signs[i] * sq[i] for i in range(4)]
        M = mp.matrix(4, 4)
        for i, e in enumerate(EMB):
            a, b, c = e
            M[i, 0], M[i, 1], M[i, 2], M[i, 3] = 1, a, b, c
        rhs = mp.matrix(y)
        try:
            sol = mp.lu_solve(M, rhs)
        except Exception:
            continue
        br = tuple(Fraction(float(sol[j])).limit_denominator(10 ** 6)
                   for j in range(4))
        if mul(br, br) == tuple(Fraction(z) for z in u):
            return True, br
    return False, None


def f2_basis(masks):
    piv = {}
    for m in masks:
        v = m
        while v:
            p = v.bit_length() - 1
            if p in piv:
                v ^= piv[p]
            else:
                piv[p] = v
                break
    return list(piv.values())


def f2_rank(masks):
    return len(f2_basis(masks))


def square_masks(gens):
    L = []
    for mask in range(1 << len(gens)):
        e = (Fraction(1), Fraction(0), Fraction(0), Fraction(0))
        for i in range(len(gens)):
            if mask >> i & 1:
                e = mul(e, gens[i])
        if is_square(e)[0]:
            L.append(mask)
    return L


def in_span(el, basis):
    for mask in range(1 << len(basis)):
        e = el
        for i, b in enumerate(basis):
            if mask >> i & 1:
                e = mul(e, b)
        if is_square(e)[0]:
            return mask
    return None


def h_basis(us):
    B = []
    for u in us:
        if in_span(u, B) is None:
            B.append(u)
    return B


def analyze(ell):
    h = Fraction(1, 2)
    z = Fraction(0)
    us = [(z, h, z, h), (z, -h, z, -h),
          (z, -h, z, h), (z, h, z, -h)]
    ds = [tuple(u[j] - (4 * ell if j == 0 else 0) for j in range(4)) for u in us]
    L4 = square_masks(us); ru = 4 - f2_rank(L4)
    B = h_basis(us)
    L8 = square_masks(us + ds); dim8 = 8 - f2_rank(L8)
    rv = dim8 - ru
    rd = 4 - f2_rank(square_masks(ds))
    M = [in_span(d, B) for d in ds]
    return dict(us=us, ds=ds, ru=ru, rv=rv, rd=rd, M=M, B=B)


if __name__ == "__main__":
    f = X ** 4 - 4 * X ** 2 + 1
    print("f =", f, " disc =", sp.discriminant(f, X))
    # verificar que las raices son correctas
    h = Fraction(1, 2); z = Fraction(0)
    for u in [(z, h, z, h), (z, -h, z, -h), (z, -h, z, h), (z, h, z, -h)]:
        u2 = mul(u, u); u4 = mul(u2, u2)
        val = tuple(u4[j] - 4 * u2[j] + (1 if j == 0 else 0) for j in range(4))
        assert val == (0, 0, 0, 0), (u, val)
    print("raices verificadas; f(4*ell) y firmas:")
    T = sp.symbols("T")
    for ell in range(1, 7):
        a = analyze(ell)
        Q = int(sp.expand(f.subs(X, 4 * ell)))
        r = int(round(abs(Q) ** 0.5))
        gd = sp.expand(f.subs(X, sp.symbols("Z") ** 2 + 4 * ell))
        fg = sp.factor_list(gd, sp.symbols("Z"))
        gdegs = sorted([sp.degree(fa, sp.symbols("Z")) for fa, _ in fg[1]],
                       reverse=True)
        P16 = sp.expand(T ** 8 * f.subs(X, (T + sp.Rational(ell) / T) ** 2))
        fac = sp.factor_list(P16, T)
        pdegs = sorted([sp.degree(fa, T) for fa, _ in fac[1]], reverse=True)
        print(f"  ell={ell} Q={Q:>9} Qsq={r*r==abs(Q)} ru={a['ru']} rv={a['rv']}"
              f" rd={a['rd']} M={a['M']} |Gal(g_d)|=4*2^{a['rd']}={4*2**a['rd']}"
              f" |Gal(P16)|=4*2^{a['ru']+a['rv']}={4*2**(a['ru']+a['rv'])}")
        print(f"       gd degs={gdegs}  P16 degs={pdegs}")
