from fractions import Fraction
from itertools import combinations

import hzk112b_falsador_b as base
import hzk113_paso5_4cruzados as H
import hzk113_paso5_lib2 as L2

P = 5

# Candidato final (orden de parametros de hzk113_paso5_lib2.unpack34):
PARAMS = (
    3, 3, 2, 3, 2, 4,          # Q1: q00,q33,q44,q03,q04,q34
    1, 4, 2, 4, 1, 1, 3, 1, 2, 4, 3, 3,  # Q2: d.., e01,e13,e14,e02,e23,e24
    4,                          # e12 (termino x1*x2 en Q2)
    1, 2, 4, 2, 3, 4, 2, 3, 1, 2, 3, 2, 1, 2, 2,  # Q3: c00..c34
)


# ---------- certificado de lisitud sobre la clausura algebraica ----------
def key(e):
    return (sum(e), -e[4], -e[3], -e[2], -e[1], -e[0])


def lead(p):
    return max(p, key=key)


def norm(p):
    if not p:
        return {}
    lm = lead(p)
    inv = pow(p[lm] % P, -1, P)
    return {e: (c * inv) % P for e, c in p.items() if c % P}


def padd(a, b, sign=1):
    r = dict(a)
    for e, c in b.items():
        v = (r.get(e, 0) + sign * c) % P
        if v:
            r[e] = v
        elif e in r:
            del r[e]
    return r


def pmul_mon(p, shift, coef):
    return {tuple(e[i] + shift[i] for i in range(5)): (c * coef) % P
            for e, c in p.items() if (c * coef) % P}


def reduce_poly(p, G):
    f = {e: c % P for e, c in p.items() if c % P}
    r = {}
    while f:
        lm = lead(f)
        lc = f[lm]
        red = False
        for g in G:
            lg = lead(g)
            if all(lm[i] >= lg[i] for i in range(5)):
                shift = tuple(lm[i] - lg[i] for i in range(5))
                f = padd(f, pmul_mon(g, shift, lc), -1)
                red = True
                break
        if not red:
            r[lm] = lc
            del f[lm]
    return r


def s_poly(f, g):
    lf = lead(f)
    lg = lead(g)
    lcm = tuple(max(lf[i], lg[i]) for i in range(5))
    sf = tuple(lcm[i] - lf[i] for i in range(5))
    sg = tuple(lcm[i] - lg[i] for i in range(5))
    return padd(pmul_mon(f, sf, 1), pmul_mon(g, sg, 1), -1)


def qpoly(sq, cr):
    p = {}
    for i, c in sq:
        e = [0] * 5
        e[i] = 2
        p = padd(p, {tuple(e): c % P})
    for i, j, c in cr:
        e = [0] * 5
        e[i] += 1
        e[j] += 1
        p = padd(p, {tuple(e): c % P})
    return p


def deriv(p, var):
    r = {}
    for e, c in p.items():
        if e[var]:
            ne = list(e)
            ne[var] -= 1
            ne = tuple(ne)
            v = (r.get(ne, 0) + e[var] * c) % P
            if v:
                r[ne] = v
            elif ne in r:
                del r[ne]
    return r


def pmul(a, b):
    r = {}
    for ea, ca in a.items():
        for eb, cb in b.items():
            e = tuple(ea[i] + eb[i] for i in range(5))
            v = (r.get(e, 0) + ca * cb) % P
            if v:
                r[e] = v
            elif e in r:
                del r[e]
    return r


def verify_smooth_closure(params):
    (q00, q33, q44, q03, q04, q34,
     d00, d33, d44, d03, d04, d34, e01, e13, e14, e02, e23, e24, e12,
     c00, c11, c22, c33, c44, c01, c02, c03, c04, c12, c13, c14, c23, c24, c34) = params
    Q1 = qpoly([(0, q00), (3, q33), (4, q44)], [(0, 3, q03), (0, 4, q04), (3, 4, q34)])
    Q2 = qpoly([(0, d00), (3, d33), (4, d44)],
               [(0, 3, d03), (0, 4, d04), (3, 4, d34),
                (0, 1, e01), (1, 3, e13), (1, 4, e14),
                (0, 2, e02), (2, 3, e23), (2, 4, e24), (1, 2, e12)])
    Q3 = qpoly([(0, c00), (1, c11), (2, c22), (3, c33), (4, c44)],
               [(0, 1, c01), (0, 2, c02), (0, 3, c03), (0, 4, c04),
                (1, 2, c12), (1, 3, c13), (1, 4, c14),
                (2, 3, c23), (2, 4, c24), (3, 4, c34)])
    Qs = [Q1, Q2, Q3]
    Jrows = [[deriv(Q, var) for var in range(5)] for Q in Qs]
    gens = [Q1, Q2, Q3]
    perms = [((0, 1, 2), 1), ((0, 2, 1), -1), ((1, 0, 2), -1),
             ((1, 2, 0), 1), ((2, 0, 1), 1), ((2, 1, 0), -1)]
    for cols in combinations(range(5), 3):
        det = {}
        for perm, sgn in perms:
            prod = {tuple([0] * 5): 1}
            for row, ci in enumerate(perm):
                prod = pmul(prod, Jrows[row][cols[ci]])
            det = padd(det, prod, sgn)
        if det:
            gens.append(det)
    G = []
    for p in gens:
        r = reduce_poly(p, G)
        if r:
            G.append(norm(r))
    pairs = [(i, j) for i in range(len(G)) for j in range(i)]
    steps = 0
    while pairs:
        i, j = pairs.pop(0)
        s = s_poly(G[i], G[j])
        r = reduce_poly(s, G)
        if r:
            G.append(norm(r))
            pairs += [(k, len(G) - 1) for k in range(len(G) - 1)]
            steps += 1
    # Unique affine zero = origin => no projective singular points.
    powers = {}
    for v in range(5):
        for k in range(1, 9):
            e = [0] * 5
            e[v] = k
            if not reduce_poly({tuple(e): 1}, G):
                powers[v] = k
                break
        else:
            raise AssertionError(f"no pure power for x{v}")
    return len(G), steps, powers


def main():
    print("=== H_ZK_113 / Paso 5 final: 4 terminos cruzados + familia generica ===")
    print("PARAMS =", PARAMS)

    FIELDS = {r: base.F5q(r) for r in range(1, 6)}
    TABS = {r: L2.L.bsqrt(FIELDS[r]) for r in range(1, 6)}

    # Lisitud sobre la clausura algebraica via ideal jacobiano (Buchberger puro)
    glen, steps, powers = verify_smooth_closure(PARAMS)
    print(f"Jacobiano: Groebner puro len={glen}, pasos S={steps}")
    print("potencias puras en el ideal jacobiano:", powers)
    print("=> unico punto singular afin = origen => curva lisa sobre F5bar")
    assert all(powers.get(v) == 5 for v in range(5))

    # Chequeo F25 rapido (puntos generados)
    n25, sing25 = L2.check_smooth(FIELDS[2], PARAMS)
    assert sing25 == 0 and n25 == L2.count_N_loop(FIELDS[2], PARAMS, TABS[2])
    print(f"chequeo F25: |C(F25)|={n25}, singulares={sing25}")

    # Conteos N1..N5
    Ns = []
    for r in range(1, 6):
        Nr = L2.count_N_loop(FIELDS[r], PARAMS, TABS[r])
        Ns.append(Nr)
        print(f"r={r}: q=5^{r}, |C(F_q)| = {Nr}")
    print("Ns =", Ns)
    assert Ns == [3, 21, 102, 641, 3043]

    S = [5 ** r + 1 - Ns[r - 1] for r in range(1, 6)]
    print("S_r = 5^r+1-N_r =", S)

    c, _, e = L2.reconstruct_P1(Ns, 5)
    print("e_1..e_5 =", e[1:])
    print("P_1(T) grado =", len(c) - 1)
    print("P_1(T) coeffs asc =", c)
    assert c == [1, -3, 2, -5, 23, -44, 115, -125, 250, -1875, 3125]
    for m in range(0, 6):
        assert c[10 - m] == c[m] * (5 ** (5 - m)), m
    print("ecuacion funcional P_1(T)=5^5 T^10 P_1(1/(5T)): OK")

    odd = [c[k] for k in range(1, 10, 2)]
    print("coeficientes impares c_1,3,5,7,9 =", odd)
    assert all(v != 0 for v in odd)
    print("=> paridad en T completamente rota (todos los impares no nulos)")

    tr, rd = L2.ell_factors(c)
    print("factores cuadraticos elipticos:", tr, "; grado resto:", rd)
    assert tr == [] and rd == 10

    irr_pr = None
    for pr in [2, 3, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53]:
        if H.irreducible_mod(c, pr):
            irr_pr = pr
            break
    print("P_1(T) irreducible mod", irr_pr, "=> irreducible sobre Q (grado 10)")
    assert irr_pr == 23

    deg_sf, nreal, nband, A, Asf = H.check_rh_genus5(c, 5)
    print("RH: A_sf grado =", deg_sf, "; raices reales =", nreal,
          "; en [0,20] =", nband)
    assert nreal == deg_sf == nband == 5
    print("=> RH OK exacta")

    print("RESUMEN: P_1(T) = 1 -3T +2T^2 -5T^3 +23T^4 -44T^5 +115T^6 -125T^7 +250T^8 -1875T^9 +3125T^10")
    print("         irreducible grado 10, RH OK, paridad rota, lisitud en F5bar certificada.")


if __name__ == "__main__":
    main()
