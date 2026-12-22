"""Paso 25: ru, rv y matriz M en K_f=S3 (grado 6) y correlacion con Gal(g_d)."""
from fractions import Fraction
import sympy as sp
from sympy.polys.numberfields.galoisgroups import galois_group
from hzk113_paso24_s3field import S3Field
from hzk113_paso21_cubic import f2_rank

T, Z, X = sp.symbols("T Z x")


def square_masks(K, gens):
    L = []
    for mask in range(1 << len(gens)):
        e = (Fraction(1),) + (Fraction(0),) * 5
        for i in range(len(gens)):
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


def analyze(K, us, ell):
    L3 = square_masks(K, us)
    ru = 3 - f2_rank(L3)
    basis = h_basis(K, us)
    ds = [tuple(u[j] - (Fraction(4 * ell) if j == 0 else Fraction(0))
                for j in range(6)) for u in us]
    L6 = square_masks(K, list(us) + ds)
    dim6 = 6 - f2_rank(L6)
    rv = dim6 - ru
    rd = 3 - f2_rank(square_masks(K, ds))
    M = [in_span(K, d, basis) for d in ds]
    return dict(ru=ru, rv=rv, rd=rd, basis=basis, M=M, ds=ds,
                Q=sp.expand(K.f.subs(X, 4 * ell)))


def gd_info(K, ell):
    gd = sp.expand(K.f.subs(X, Z ** 2 + 4 * ell))
    fac = sp.factor_list(gd, Z)
    gal = None
    if len(fac[1]) == 1:
        try:
            G, _ = galois_group(sp.Poly(gd, Z))
            gal = G.order()
        except Exception:
            pass
    P12 = sp.expand(T ** 6 * K.f.subs(X, (T + sp.Rational(ell) / T) ** 2))
    f12 = sp.factor_list(P12, T)
    return gd, fac, gal, sorted([m for _, m in f12[1]], reverse=True)


def run(p, q, ells):
    K = S3Field(p, q)
    us = K.roots_us()
    print(f"### f = {K.f}  D = {K.D}  roots={[round(float(r),4) for r in K.roots]}")
    for ell in ells:
        a = analyze(K, us, ell)
        gd, fac, gal, degs = gd_info(K, ell)
        Q = int(a["Q"])
        r = int(round(abs(int(Q)) ** 0.5))
        Qs = r * r == abs(int(Q))
        print(f"  ell={ell:2d} Q={Q:>10} q=-Q={-Q:>11} Qsq={Qs}  ru={a['ru']} rv={a['rv']} rd={a['rd']}"
              f"  M={a['M']}  Gal(g_d)={gal}  P12degs={degs}")
        print(f"       gd={gd}  fac={fac}")


if __name__ == "__main__":
    run(-4, 1, range(1, 9))
