"""Paso 26: buscar la pata diagonal en d=3 (S3): d_i ~ u_j y factor(P12)."""
import sympy as sp
from sympy.polys.numberfields.galoisgroups import galois_group
from hzk113_paso24_s3field import S3Field

T, Z, X = sp.symbols("T Z x")


def gd_order(K, ell):
    gd = sp.expand(K.f.subs(X, Z ** 2 + 4 * ell))
    if len(sp.factor_list(gd, Z)[1]) > 1:
        return None
    try:
        return galois_group(sp.Poly(gd, Z))[0].order()
    except Exception:
        return None


def scan(pvals, qvals, ells):
    hits = []
    total = 0
    for p in pvals:
        for q in qvals:
            D = -4 * p ** 3 - 27 * q ** 2
            if D <= 0 or int(round(D ** 0.5)) ** 2 == D:
                continue
            if not sp.Poly(X ** 3 + p * X + q, X).is_irreducible:
                continue
            try:
                K = S3Field(p, q)
            except Exception:
                continue
            us = K.roots_us()
            for ell in ells:
                ds = [tuple(u[j] - (4 * ell if j == 0 else 0) for j in range(6))
                      for u in us]
                total += 1
                aligns = []
                for i in range(3):
                    for j in range(3):
                        if K.is_square(K.mul(ds[i], us[j]))[0]:
                            aligns.append((i, j))
                P12 = sp.expand(T ** 6 * K.f.subs(X, (T + sp.Rational(ell) / T) ** 2))
                fac = sp.factor_list(P12, T)
                degs = sorted([m for _, m in fac[1]], reverse=True)
                if aligns or len(fac[1]) > 1:
                    Q = int(sp.expand(K.f.subs(X, 4 * ell)))
                    gal = gd_order(K, ell)
                    hits.append(dict(p=p, q=q, D=D, ell=ell, Q=Q, aligns=aligns,
                                     degs=degs, gal=gal))
    print(f"casos escaneados: {total}; hits (alineacion o P12 reducible): {len(hits)}")
    for h in hits:
        Q = h["Q"]
        Qs = int(round(abs(Q) ** 0.5)) ** 2 == abs(Q)
        print(f"  p={h['p']:3d} q={h['q']:3d} D={h['D']:5d} ell={h['ell']:2d}"
              f" Q={Q:>9} Qsq={Qs} aligns={h['aligns']} P12degs={h['degs']}"
              f" Gal(g_d)={h['gal']}")
    return hits


if __name__ == "__main__":
    scan(range(-8, -1), range(-5, 6), range(1, 7))
