from fractions import Fraction
from itertools import product

import hzk112b_falsador_b as base

P = 5
COEFFS = (1, 1, 2, 2)  # (a,b,c,d): Q1+=a x0x1 + b x1x2; Q2+=c x2x3; Q3+=d x3x4


def build_sqrt(F):
    sq = F.sq
    tab = [None] * F.q
    for x in range(F.q):
        s = sq[x]
        if tab[s] is None:
            tab[s] = x
    return tab


def w_aff(F, x2, x3, sqrt_tab, coeffs=COEFFS):
    a, b, c, d = coeffs
    sq, chi = F.sq, F.chi
    add, neg, mul = F.add_enc, F.neg, F.mul
    x2s = sq[x2]
    x3s = sq[x3]
    prod23 = mul(x2, x3)
    B = add(add(x3s, neg[x2s]), neg[mul(c, prod23)])
    Csum = add(x2s, x3s)
    D4 = add(mul((d * d) % 5, x3s), mul(4, Csum))
    e4 = 1 + chi[D4]
    if e4 == 0:
        return 0
    if B == 0:
        roots = [0]
    elif chi[B] == 1:
        r = sqrt_tab[B]
        roots = [r, neg[r]]
    else:
        roots = []
    if not roots:
        return 0
    k1 = (a * a - 4) % 5
    root_sum = 0
    for x1 in roots:
        D0 = add(add(mul(k1, B), mul(4, x2s)),
                 neg[mul((4 * b) % 5, mul(x1, x2))])
        root_sum += 1 + chi[D0]
    return e4 * root_sum


def count_N(F, coeffs=COEFFS):
    sqrt_tab = build_sqrt(F)
    q = F.q
    total = 0
    for t in range(q):
        total += w_aff(F, 1, t, sqrt_tab, coeffs)
    total += w_aff(F, 0, 1, sqrt_tab, coeffs)
    return total


def brute_p4_count(coeffs=COEFFS):
    a, b, c, d = coeffs
    cnt = 0
    for v in product(range(P), repeat=5):
        first = next((x for x in v if x != 0), None)
        if first != 1:
            continue
        x0, x1, x2, x3, x4 = v
        q1 = (x0 * x0 + x1 * x1 - x2 * x2 + a * x0 * x1 + b * x1 * x2) % P
        q2 = (x1 * x1 + x2 * x2 - x3 * x3 + c * x2 * x3) % P
        q3 = (x2 * x2 + x3 * x3 - x4 * x4 + d * x3 * x4) % P
        if q1 == 0 and q2 == 0 and q3 == 0:
            cnt += 1
    return cnt


# ---------- generic mod-ell polynomial irreducibility ----------
def trim_ell(a, ell):
    a = [x % ell for x in a]
    while a and a[-1] == 0:
        a.pop()
    return a


def divmod_ell(a, b, ell):
    a = trim_ell(a, ell)
    b = trim_ell(b, ell)
    db = len(b) - 1
    inv = pow(b[-1], ell - 2, ell)
    q = [0] * max(0, len(a) - len(b) + 1)
    while len(a) - 1 >= db:
        coef = a[-1] * inv % ell
        shift = len(a) - 1 - db
        q[shift] = coef
        for i in range(db + 1):
            a[i + shift] = (a[i + shift] - coef * b[i]) % ell
        a = trim_ell(a, ell)
    return trim_ell(q, ell), a


def mulmod_ell(a, b, f, ell):
    if not a or not b:
        return []
    c = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            c[i + j] = (c[i + j] + x * y) % ell
    return divmod_ell(c, f, ell)[1]


def powmod_ell(a, e, f, ell):
    res = [1]
    basep = divmod_ell(a, f, ell)[1]
    while e:
        if e & 1:
            res = mulmod_ell(res, basep, f, ell)
        basep = mulmod_ell(basep, basep, f, ell)
        e //= 2
    return res


def sub_ell(a, b, ell):
    m = max(len(a), len(b))
    out = [((a[i] if i < len(a) else 0) - (b[i] if i < len(b) else 0)) % ell for i in range(m)]
    return trim_ell(out, ell)


def gcd_ell(a, b, ell):
    a = trim_ell(a, ell)
    b = trim_ell(b, ell)
    while b:
        _, r = divmod_ell(a, b, ell)
        a, b = b, r
    return a


def irreducible_mod(f, ell):
    f = trim_ell(f, ell)
    n = len(f) - 1
    if n <= 0:
        return False
    x = [0, 1]
    if divmod_ell(powmod_ell(x, ell ** n, f, ell), f, ell)[1] != divmod_ell(x, f, ell)[1]:
        return False
    # prime divisors of n
    divs = set()
    tmp = n
    q = 2
    while q * q <= tmp:
        while tmp % q == 0:
            divs.add(q)
            tmp //= q
        q += 1
    if tmp > 1:
        divs.add(tmp)
    for q in divs:
        xp = powmod_ell(x, ell ** (n // q), f, ell)
        g = gcd_ell(sub_ell(xp, x, ell), f, ell)
        if len(g) > 1:
            return False
    return True


# ---------- RH for degree-10 reciprocal Weil polynomial (g=5) ----------
def check_rh_genus5(coeffs, p):
    # P(T)=sum c_k T^k asc, len 11
    c = [Fraction(x) for x in coeffs]
    assert len(c) == 11 and c[0] == 1 and c[10] == p ** 5
    # F(x)=x^10 P(1/x), ascending coeffs index degree 0..10
    Fx = [c[10 - j] for j in range(11)]
    # Solve F(x)=x^5 R(x+p/x), R monic degree5, ascending r[0..5]
    r = [Fraction(0)] * 6
    r[5] = Fraction(1)
    from math import comb
    for k in range(1, 6):
        D = 10 - k
        m_unknown = 5 - k
        known = Fraction(0)
        for m in range(m_unknown + 1, 6):
            base_deg = 5 - m
            if D - base_deg >= 0 and (D - base_deg) % 2 == 0:
                j = (D - base_deg) // 2
                if 0 <= j <= m:
                    known += r[m] * comb(m, j) * (p ** (m - j))
        r[m_unknown] = Fx[D] - known
    # e_k of w_i: R(u)=prod(u-w_i)=sum (-1)^k e_k u^{5-k}
    e = [Fraction(1)]
    for k in range(1, 6):
        e.append(((-1) ** k) * r[5 - k])
    # Newton power sums of w_i up to p10
    ps = [Fraction(5)]
    for k in range(1, 11):
        val = Fraction(0)
        for i in range(1, min(k, 5) + 1):
            if i == k:
                continue
            val += ((-1) ** (i - 1)) * e[i] * ps[k - i]
        if k <= 5:
            val += ((-1) ** (k - 1)) * k * e[k]
        ps.append(val)
    # Q_k = sum (w_i^2)^k = ps[2k], k=1..5
    Qv = [Fraction(0)] + [ps[2 * k] for k in range(1, 6)]
    # elementary f_k of w_i^2 via Newton
    f = [Fraction(1)]
    for k in range(1, 6):
        s = Fraction(0)
        for i in range(1, k + 1):
            s += ((-1) ** (i - 1)) * f[k - i] * Qv[i]
        f.append(s / k)
    # A(y)=prod(y-w_i^2)=y^5 - f1 y4 + f2 y3 - f3 y2 + f4 y - f5
    A = [((-1) ** (5 - deg)) * f[5 - deg] if False else 0 for deg in range(6)]
    # fill ascending: coeff y^{5-k} = (-1)^k f_k
    A = [Fraction(0)] * 6
    for k in range(0, 6):
        # k=0 gives coeff y^5 = f0=1
        A[5 - k] = ((-1) ** k) * f[k]
    g = base.sturm_gcd(A, base.qderiv(A))
    if len(g) > 1:
        A_sf, rem = base.qdivmod(A, g)
        assert not rem
    else:
        A_sf = A
    seq = base.sturm_seq(A_sf)
    deg_sf = len(A_sf) - 1
    n_real = base.sturm_v_inf(seq, False) - base.sturm_v_inf(seq, True)
    v_lo = base.sturm_v_at(seq, Fraction(-1, 2))
    v_hi = base.sturm_v_at(seq, Fraction(4 * p) + Fraction(1, 2))
    n_band = v_lo - v_hi
    return deg_sf, n_real, n_band, A, A_sf


def main():
    print("=== H_ZK_113 / Paso 5: 4 terminos cruzados (simetria de signos trivial), p=5 ===")
    print("Q1=x0^2+x1^2-x2^2+x0x1+x1x2")
    print("Q2=x1^2+x2^2-x3^2+2x2x3")
    print("Q3=x2^2+x3^2-x4^2+2x3x4")

    Ns = []
    for r in range(1, 6):
        F = base.F5q(r)
        Nr = count_N(F, COEFFS)
        Ns.append(Nr)
        print(f"r={r}: q=5^{r}, |C(F_q)| = {Nr}")
    print("Ns =", Ns)
    assert Ns[0] == 12 and brute_p4_count(COEFFS) == 12
    print("r=1: contador O(q) = enumeracion directa P^4(F_5) = 12 OK")
    assert Ns[1] == 36
    print("r=2: N_2=36 coincide con el barrido directo previo en P^4(F_25)")

    S = [5 ** r + 1 - Ns[r - 1] for r in range(1, 6)]
    print("S_r = 5^r + 1 - N_r =", S)

    e = [1]
    for k in range(1, 6):
        val = Fraction(0)
        for i in range(1, k + 1):
            val += ((-1) ** (i - 1)) * Fraction(e[k - i]) * Fraction(S[i - 1])
        ek = val / k
        assert ek.denominator == 1
        e.append(int(ek))
    print("e_1..e_5 =", e[1:])

    c = [None] * 11
    c[0] = 1
    for k in range(1, 6):
        c[k] = ((-1) ** k) * e[k]
    for k in range(0, 5):
        c[10 - k] = c[k] * (5 ** (5 - k))
    print("P_1(T) grado =", max(i for i in range(11) if c[i] != 0))
    print("P_1(T) coeffs asc c_0..c_10 =", c)
    for m in range(0, 6):
        assert c[10 - m] == c[m] * (5 ** (5 - m)), m
    print("ecuacion funcional P_1(T)=5^5 T^10 P_1(1/(5T)): OK")

    odd = [k for k in range(1, 10, 2) if c[k] != 0]
    print("coeficientes impares no nulos en indices:", odd)
    print("c_impares =", [c[k] for k in range(1, 10, 2)])
    assert len(odd) > 0, "persistio paridad en T"

    # Search for any rational elliptic quadratic factors 1-aT+5T^2 (a in [-4,4])
    cur = [Fraction(x) for x in c]
    ell_traces = []
    for _ in range(5):
        got = False
        for a in range(-4, 5):
            qp = base.poly_div_exact_q(cur, [Fraction(1), Fraction(-a), Fraction(5)])
            if qp is not None:
                ell_traces.append(a)
                cur = qp
                got = True
                break
        if not got:
            break
    print("factores cuadraticos elipticos hallados:", ell_traces)
    print("grado del resto tras extraer cuadraticas:", len(cur) - 1)
    assert len(ell_traces) == 0, ell_traces
    print("=> ningun factor cuadratico eliptico (sin bloque 1+1 de caracteres)")

    # Check irreducibility mod a prime
    irr_pr = None
    for pr in [2, 3, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53]:
        res = irreducible_mod(c, pr)
        if res:
            irr_pr = pr
            print(f"P_1(T) irreducible mod {pr} => irreducible sobre Q (grado 10)")
            break
    if irr_pr is None:
        print("P_1(T): no irreducible mod primos probados (revisar factorizacion)")

    # RH check
    deg_sf, n_real, n_band, A, A_sf = check_rh_genus5(c, 5)
    print("RH: A_sf grado =", deg_sf, "; raices reales =", n_real,
          "; en [0,20] =", n_band)
    print("A_sf asc =", [str(x) for x in A_sf])
    assert n_real == deg_sf and n_band == deg_sf
    print("=> todas las w_i^2 reales en [0,20] => RH OK")

    print("=> regimen 3/4 cruzados: factor irreducible de grado 10 =", irr_pr is not None,
          "; paridad en T rota =", len(odd) > 0)


if __name__ == "__main__":
    main()
