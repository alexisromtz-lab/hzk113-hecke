"""Paso 23: barrido d=3 en cubicos S3 (disco no cuadrado, 3 raices reales).

Para cada (f,ell): factor(P12) sobre Q, factor(g_d), Gal(g_d) (sympy sextico),
y flags Q=cuadrado, Q/Delta=cuadrado.
Busca la trichotomia: diagonal (P12 reducible, g_d completo),
central (P12 irreducible, g_d baja), cruzada (ambos completos).
"""
import sympy as sp
from math import isqrt
from collections import Counter, defaultdict
from sympy.polys.numberfields.galoisgroups import galois_group

T, Z, x = sp.symbols("T Z x")


def build(p, q, ell):
    f = x ** 3 + p * x + q           # a=0,b=p,c=-q
    D = -4 * p ** 3 - 27 * q ** 2
    if D <= 0:
        return None
    if isqrt(D) ** 2 == D:            # C3, ya estudiado
        return None
    if not sp.Poly(f, x).is_irreducible:
        return None
    Q = sp.expand(f.subs(x, 4 * ell))
    if Q == 0:
        return None
    P12 = sp.expand(T ** 6 * f.subs(x, (T + sp.Rational(ell) / T) ** 2))
    gd = sp.expand(f.subs(x, Z ** 2 + 4 * ell))
    fac12 = sp.factor_list(P12, T)
    degs = sorted([m for _, m in fac12[1]], reverse=True)
    P12_red = len(fac12[1]) > 1
    facg = sp.factor_list(gd, Z)
    g_red = len(facg[1]) > 1
    gal = None
    if not g_red:
        try:
            G, _ = galois_group(sp.Poly(gd, Z))
            gal = G.order()
        except Exception:
            gal = None
    Qs = isqrt(abs(int(Q))) ** 2 == abs(int(Q))
    Qd = None
    if D > 0 and int(Q) > 0:
        r = int(Q) * 1
        # Q/Delta cuadrado racional
        num, den = int(Q), int(D)
        # comprobar num*den cuadrado (Q/D = num*den/den^2)
        v = num * den
        Qd = isqrt(v) ** 2 == v
    return dict(f=f, p=p, qq=q, D=D, ell=ell, Q=Q, P12=P12, degs=degs,
                P12_red=P12_red, gd=gd, facg=facg, g_red=g_red,
                gal=gal, Qsq=Qs, QoverD=Qd)


def main():
    rows = []
    for p in range(-12, -1):
        for q in range(-12, 13):
            for ell in range(1, 13):
                r = build(p, q, ell)
                if r:
                    rows.append(r)
    print(f"casos S3 validos: {len(rows)}")
    c = Counter((r["P12_red"], r["g_red"], r["gal"], r["Qsq"], r["QoverD"])
                for r in rows)
    print("(P12_red, g_red, |Gal g_d|, Qsq, Q/D sq): cuenta")
    for k, v in sorted(c.items(), key=lambda z: -z[1]):
        print("  ", k, v)
    print("\n-- P12 REDUCIBLES --")
    for r in rows:
        if r["P12_red"]:
            print(f"  p={r['p']:3d} q={r['qq']:3d} ell={r['ell']:2d} D={r['D']:5d}"
                  f" Q={r['Q']:8d} Qsq={r['Qsq']} Q/D={r['QoverD']}"
                  f" degs={r['degs']} gal={r['gal']} gfac={r['facg']}")
    print("\n-- q CUADRADO (central-like) --")
    k = 0
    for r in rows:
        if r["Qsq"]:
            print(f"  p={r['p']:3d} q={r['qq']:3d} ell={r['ell']:2d} Q={r['Q']:8d}"
                  f" degs={r['degs']} gal={r['gal']}")
            k += 1
            if k >= 20:
                break


if __name__ == "__main__":
    main()
