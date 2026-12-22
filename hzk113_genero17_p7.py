from fractions import Fraction
from itertools import combinations, product

import hzk112b_falsador_b as base

P = 7
# 6 linear forms u_i(s,t) = a_i*s + b_i*t on L (from 4 diagonal quadrics chain in P^5)
U = [(-1, 1), (1, 0), (0, 1), (1, 1), (1, 2), (2, 3)]


def leg(a):
    a %= P
    if a == 0:
        return 0
    return 1 if pow(a, (P - 1) // 2, P) == 1 else -1


def count_double_cover_F7(indices):
    N = 0
    for s in range(P):
        val = 1
        for i in indices:
            a, b = U[i]
            val = val * ((a * s + b) % P) % P
        N += 1 + leg(val)
    val = 1
    for i in indices:
        a, b = U[i]
        val = val * a % P
    N += 1 + leg(val)
    return N


# ---------- F_49 = F_7[i]/(i^2+1) ----------
Q49 = 49


def enc(a, b):
    return (a % 7) + 7 * (b % 7)


def dec(x):
    return x % 7, x // 7


def add49(x, y):
    a, b = dec(x)
    c, d = dec(y)
    return enc(a + c, b + d)


def neg49(x):
    a, b = dec(x)
    return enc(-a, -b)


def mul49(x, y):
    a, b = dec(x)
    c, d = dec(y)
    return enc(a * c - b * d, a * d + b * c)


MUL49 = [[mul49(x, y) for y in range(Q49)] for x in range(Q49)]
SQ49 = [MUL49[x][x] for x in range(Q49)]
ONE = enc(1, 0)
CHI49 = [0] * Q49
for x in range(1, Q49):
    v = ONE
    for _ in range(24):
        v = MUL49[v][x]
    CHI49[x] = 1 if v == ONE else -1


def scalar49(x, c):
    a, b = dec(x)
    return enc(a * c, b * c)


def count_H6_F49():
    N = 0
    for s in range(Q49):
        val = ONE
        for a, b in U:
            lin = add49(scalar49(s, a % 7), enc(b, 0))
            val = MUL49[val][lin]
        N += 1 + CHI49[val]
    # point at infinity: F(1,0)=prod a_i = 0 (a_2=0) -> one point
    val_inf = 1
    for a, b in U:
        val_inf = val_inf * a % P
    N += 1 + (1 if val_inf != 0 and pow(val_inf, 3, 7) == 1 else (-1 if val_inf != 0 else 0))
    return N


def direct_count_and_smooth_F7():
    cnt = 0
    sing = 0
    for v in product(range(P), repeat=6):
        first = next((x for x in v if x != 0), None)
        if first != 1:
            continue
        x0, x1, x2, x3, x4, x5 = v
        Q1 = (x0 * x0 + x1 * x1 - x2 * x2) % P
        Q2 = (x1 * x1 + x2 * x2 - x3 * x3) % P
        Q3 = (x2 * x2 + x3 * x3 - x4 * x4) % P
        Q4 = (x3 * x3 + x4 * x4 - x5 * x5) % P
        if Q1 or Q2 or Q3 or Q4:
            continue
        cnt += 1
        # Jacobian rows (4x6), factors 2 invertible mod7
        rows = [
            [x0, x1, -x2, 0, 0, 0],
            [0, x1, x2, -x3, 0, 0],
            [0, 0, x2, x3, -x4, 0],
            [0, 0, 0, x3, x4, -x5],
        ]
        # rank mod 7
        rows = [[a % P for a in row] for row in rows]
        r = 0
        for c in range(6):
            piv = None
            for i in range(r, 4):
                if rows[i][c] % P:
                    piv = i
                    break
            if piv is None:
                continue
            rows[r], rows[piv] = rows[piv], rows[r]
            inv = pow(rows[r][c], -1, P)
            rows[r] = [(a * inv) % P for a in rows[r]]
            for i in range(4):
                if i != r and rows[i][c] % P:
                    f = rows[i][c]
                    rows[i] = [(a - f * b) % P for a, b in zip(rows[i], rows[r])]
            r += 1
        if r < 4:
            sing += 1
    return cnt, sing


def main():
    print("=== H_ZK_112 / Genero 17 diagonal en p=7: prediccion por caracteres ===")
    # Branch points on P^1 for (s,t)->z=s/t
    pts = []
    for i, (a, b) in enumerate(U):
        if a == 0:
            pts.append(("u%d" % i, "inf"))
        else:
            z = (-b * pow(a, -1, P)) % P
            pts.append(("u%d" % i, z))
    print("puntos de ramificacion (u_i=0):", pts)
    zeros = [z for _, z in pts if z != "inf"]
    assert len(set(zeros)) == 5 and zeros.count("inf") == 0
    assert set(zeros) == {0, 1, 2, 5, 6}, zeros
    print("=> B = {0,1,2,5,6,inf} (6 puntos distintos en p=7; en p=5 colisionan)")

    # 15 size-4 subsets -> elliptic double covers
    traces = []
    factors = []
    for S in combinations(range(6), 4):
        N = count_double_cover_F7(S)
        a = P + 1 - N
        traces.append(a)
        factors.append([Fraction(1), Fraction(-a), Fraction(P)])
        print(f"S={S} (u indices): |E_S(F_7)|={N}, traza={a}")
        assert a * a <= 4 * P
    print("traces 15 elliptic =", traces)
    from collections import Counter
    print("multiplicity of elliptic traces:", dict(Counter(traces)))

    # Genus-2 curve H6: 2-covers branched at all 6 points
    N1H = count_double_cover_F7(range(6))
    N2H = count_H6_F49()
    print("H6: N_1(F_7) =", N1H, "; N_2(F_49) =", N2H)
    S1H = P + 1 - N1H
    S2H = P * P + 1 - N2H
    e2H = Fraction(S1H * S1H - S2H, 2)
    assert e2H.denominator == 1
    e2H = int(e2H)
    P4 = [1, -S1H, e2H, -P * S1H, P * P]
    print("S_1(H6) =", S1H, "; S_2(H6) =", S2H, "; e_2 =", e2H)
    print("P_H6(T) =", P4)
    # reciprocal check
    for m in range(0, 3):
        assert P4[4 - m] == P4[m] * (P ** (2 - m)), m
    print("ecuacion funcional de P_H6: OK")
    # RH check on quartic H6
    deg_sf, n_real, n_band, A, A_sf = base.check_rh_quartic(P, P4)
    print("RH H6: A_sf grado=", deg_sf, "raices reales=", n_real, "en [0,28]=", n_band)
    assert n_real == deg_sf and n_band == deg_sf
    # irreducibility / factorization of H6 quartic over Q
    found_ell = []
    curH = [Fraction(x) for x in P4]
    for _ in range(2):
        got = False
        for a in range(-5, 6):
            qp = base.poly_div_exact_q(curH, [Fraction(1), Fraction(-a), Fraction(7)])
            if qp is not None:
                found_ell.append(a)
                curH = qp
                got = True
                break
        if not got:
            break
    assert len(curH) == 1
    print("P_H6 se factoriza completamente en F_7; trazas elipticas =", found_ell)
    assert found_ell == [-4, 4], found_ell
    facH = [Fraction(1)]
    for a in found_ell:
        facH = base.qmul(facH, [Fraction(1), Fraction(-a), Fraction(7)])
    assert facH == [Fraction(x) for x in P4]

    # Full predicted P_1(T) degree 34 = product of 15 quadratics * P_H6
    all_traces = traces + found_ell
    from collections import Counter
    mult_all = Counter(all_traces)
    print("traces totales (15 elipticas + 2 de H6):", all_traces)
    print("multiplicidades totales de trazas:", dict(mult_all))
    assert len(all_traces) == 17
    assert sum(all_traces) == sum(traces) + S1H
    # simplified form: (1+7T^2)^9 (1-4T+7T^2)^5 (1+4T+7T^2)^3
    simp = [Fraction(1)]
    for a, m in mult_all.items():
        for _ in range(m):
            simp = base.qmul(simp, [Fraction(1), Fraction(-a), Fraction(7)])
    assert len(simp) == 35
    full = simp
    full_int = [int(x) for x in full]
    assert full_int[0] == 1 and full_int[34] == P ** 17, full_int[34]
    for m in range(0, 18):
        assert full_int[34 - m] == full_int[m] * (P ** (17 - m)), m
    print("P_1(T) = (1+7T^2)^9 (1-4T+7T^2)^5 (1+4T+7T^2)^3")
    print("P_1(T) grado 34 coefs asc:")
    print(full_int)
    print("ecuacion funcional P_1(T)=7^17 T^34 P_1(1/(7T)): OK")
    print("=> 17 factores cuadraticos (Jacobiano totalmente escindido en elipticas sobre F_7)")

    # Direct count over F_7 on the original genus-17 curve (only 19608 projective points)
    Ndirect, sing = direct_count_and_smooth_F7()
    Stotal = sum(traces) + S1H
    Npred = P + 1 - Stotal
    print("Conteo directo P^5(F_7): |C(F_7)| =", Ndirect, "; singulares F_7 =", sing)
    print("N_1 predicho por los factores = 7+1-sum(trazas+traza_H6) =", Npred)
    assert Ndirect == Npred, (Ndirect, Npred)
    assert sing == 0
    print("=> coincidencia exacta N_1 y lisitud en F_7; prediccion de grado 34 sellada")


if __name__ == "__main__":
    main()
