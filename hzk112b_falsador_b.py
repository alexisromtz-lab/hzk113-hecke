from fractions import Fraction
from itertools import product

P = 5


# ---------- finite field F_{5^r} ----------
def trim(a):
    while a and a[-1] % P == 0:
        a.pop()
    return a


def poly_mod(a, f):
    a = [x % P for x in a]
    df = len(f) - 1
    while len(a) - 1 >= df:
        coef = a[-1] % P
        shift = len(a) - 1 - df
        for i in range(df + 1):
            a[i + shift] = (a[i + shift] - coef * f[i]) % P
        while a and a[-1] == 0:
            a.pop()
    return a


def poly_mulmod(a, b, f):
    if not a or not b:
        return []
    c = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            c[i + j] = (c[i + j] + x * y) % P
    return poly_mod(c, f)


def poly_powmod(a, e, f):
    res = [1]
    base = poly_mod(a, f)
    while e:
        if e & 1:
            res = poly_mulmod(res, base, f)
        base = poly_mulmod(base, base, f)
        e //= 2
    return res


def poly_sub(a, b):
    m = max(len(a), len(b))
    out = [((a[i] if i < len(a) else 0) - (b[i] if i < len(b) else 0)) % P for i in range(m)]
    return trim(out)


def poly_divmod(a, b):
    a = [x % P for x in a]
    b = [x % P for x in b]
    trim(a)
    trim(b)
    db = len(b) - 1
    inv = pow(b[-1], P - 2, P)
    q = [0] * max(0, len(a) - len(b) + 1)
    while len(a) - 1 >= db:
        coef = a[-1] * inv % P
        shift = len(a) - 1 - db
        q[shift] = coef
        for i in range(db + 1):
            a[i + shift] = (a[i + shift] - coef * b[i]) % P
        trim(a)
    return trim(q), trim(a)


def poly_gcd(a, b):
    a = trim([x % P for x in a])
    b = trim([x % P for x in b])
    while b:
        _, r = poly_divmod(a, b)
        a, b = b, r
    if a:
        inv = pow(a[-1], P - 2, P)
        a = [(x * inv) % P for x in a]
    return a


def is_irreducible(f, d):
    if d == 1:
        return True
    x = [0, 1]
    if poly_powmod(x, P ** d, f) != x:
        return False
    for ell in range(2, d + 1):
        if d % ell == 0 and all(ell % q != 0 for q in range(2, ell)):
            xp = poly_powmod(x, P ** (d // ell), f)
            if len(poly_gcd(poly_sub(xp, x), f)) > 1:
                return False
    return True


def find_irreducible(d):
    if d == 1:
        return [0, 1]
    for coeffs in product(range(P), repeat=d):
        if coeffs[0] == 0:
            continue
        f = list(coeffs) + [1]
        if is_irreducible(f, d):
            return f
    raise RuntimeError("no irreducible found")


def int_to_poly(x, d):
    return trim([x % P] + [(x // (P ** i)) % P for i in range(1, d)])


def poly_to_int(a, d):
    return sum((a[i] if i < len(a) else 0) * (P ** i) for i in range(d))


class F5q:
    def __init__(self, d):
        self.d = d
        self.q = P ** d
        self.f = find_irreducible(d)
        n = self.q - 1
        fac = []
        ell = 2
        while ell * ell <= n:
            if n % ell == 0:
                fac.append(ell)
                while n % ell == 0:
                    n //= ell
            ell += 1
        if n > 1:
            fac.append(n)
        dloc, floc = d, self.f

        def mul_enc(a, b):
            return poly_to_int(poly_mulmod(int_to_poly(a, dloc), int_to_poly(b, dloc), floc), dloc)

        self.mul_enc = mul_enc
        g = None
        for cand in range(2, self.q):
            ok = True
            for ell in fac:
                res = 1
                base = cand
                e = (self.q - 1) // ell
                while e:
                    if e & 1:
                        res = mul_enc(res, base)
                    base = mul_enc(base, base)
                    e //= 2
                if res == 1:
                    ok = False
                    break
            if ok:
                g = cand
                break
        self.generator = g
        self.log = [-1] * self.q
        self.powtab = [0] * (self.q - 1)
        val = 1
        for k in range(self.q - 1):
            self.powtab[k] = val
            self.log[val] = k
            val = mul_enc(val, g)
        self.sq = [self.mul(x, x) for x in range(self.q)]
        self.m2 = [self.mul(2, x) for x in range(self.q)]
        self.chi = [0 if x == 0 else (1 if self.log[x] % 2 == 0 else -1) for x in range(self.q)]
        self.neg = [self._neg_enc(x) for x in range(self.q)]
        self._add_tab = None

    def mul(self, a, b):
        if a == 0 or b == 0:
            return 0
        return self.powtab[(self.log[a] + self.log[b]) % (self.q - 1)]

    def _neg_enc(self, a):
        res, place, x = 0, 1, a
        for _ in range(self.d):
            res += ((-(x % P)) % P) * place
            x //= P
            place *= P
        return res

    def add_enc(self, a, b):
        res, place = 0, 1
        for _ in range(self.d):
            res += ((a % P + b % P) % P) * place
            a //= P
            b //= P
            place *= P
        return res

    def add_table(self):
        if self._add_tab is None:
            q = self.q
            self._add_tab = [self.add_enc(a, b) for a in range(q) for b in range(q)]
        return self._add_tab


def affine_direct(F, lam=1):
    q = F.q
    at = F.add_table()
    sq, chi, neg, m2 = F.sq, F.chi, F.neg, F.m2
    total = 0
    for x2 in range(q):
        x2s = sq[x2]
        nx2s = neg[x2s]
        base_neg = nx2s
        base_pos = x2s
        for x3 in range(q):
            x3s = sq[x3]
            B = at[x3s * q + base_neg]
            C = at[x3s * q + base_pos]
            # lambda=1: Delta = 2*C in F_5
            D = m2[C]
            total += (1 + chi[B]) * (1 + chi[C]) * (1 + chi[D])
    return total


def affine_reduced_odd(F, lam=1):
    """For r odd in F_{5^r}: chi(2)=-1, so
    (1+chi(C))(1+chi(2C)) = 1 if C=0 else 0.
    Sum only pairs C=x2^2+x3^2=0, which are x3=+-i*x2, i=2 (2^2=-1).
    """
    assert F.chi[2] == -1
    q = F.q
    sq, chi, neg = F.sq, F.chi, F.neg
    i_elem = 2  # sqrt(-1) in F_5 and every F_{5^r}
    total = 0
    # x2 = 0 -> x3 = 0
    # all x2: x3 = i*x2 and x3 = -i*x2 (same when x2=0)
    for x2 in range(q):
        x2s = sq[x2]
        if x2 == 0:
            x3s_list = [0]
        else:
            x3a = F.mul(i_elem, x2)
            x3b = F.mul(P - 2, x2)  # -2 mod 5 = 3
            x3s_list = [sq[x3a], sq[x3b]]
        for x3s in x3s_list:
            C = F.add_enc(x3s, x2s)
            assert C == 0
            B = F.add_enc(x3s, neg[x2s])
            total += (1 + chi[B])  # eC=eDelta=1 since C=Delta=0
    return total


def count_N(F, lam=1, direct=True):
    q = F.q
    if F.chi[2] == -1:
        if direct and q <= 125:
            aff_d = affine_direct(F, lam)
            aff_r = affine_reduced_odd(F, lam)
            assert aff_d == aff_r, (q, aff_d, aff_r)
            aff = aff_d
        else:
            aff = affine_reduced_odd(F, lam)
    else:
        aff = affine_direct(F, lam)
    assert (aff - 1) % (q - 1) == 0, (aff, q)
    return (aff - 1) // (q - 1)


# ---------- Fraction polynomial helpers ----------
def qtrim(a):
    a = list(a)
    while a and a[-1] == 0:
        a.pop()
    return a


def qdivmod(a, b):
    a = qtrim(a)
    b = qtrim(b)
    db = len(b) - 1
    q = [Fraction(0)] * max(0, len(a) - len(b) + 1)
    while a and len(a) - 1 >= db:
        coef = a[-1] / b[-1]
        shift = len(a) - 1 - db
        q[shift] = coef
        for i in range(db + 1):
            a[i + shift] -= coef * b[i]
        a = qtrim(a)
    return qtrim(q), a


def qmul(a, b):
    out = [Fraction(0)] * (len(a) + len(b) - 1 if a and b else 0)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            out[i + j] += x * y
    return qtrim(out)


def qscale(a, s):
    return qtrim([Fraction(s) * x for x in a])


def qderiv(a):
    return qtrim([Fraction(i) * a[i] for i in range(1, len(a))])


def eval_q(a, x):
    val = Fraction(0)
    for c in reversed(a):
        val = val * x + c
    return val


def sign_variations(signs):
    seq = [s for s in signs if s != 0]
    return sum(1 for i in range(len(seq) - 1) if seq[i] * seq[i + 1] < 0)


def sturm_seq(A):
    p0 = qtrim(A)
    p1 = qderiv(p0)
    seq = [p0, p1]
    while p1:
        _, r = qdivmod(p0, p1)
        if not r:
            break
        seq.append(qscale(r, -1))
        p0, p1 = p1, seq[-1]
    return seq


def sturm_v_at(seq, x):
    return sign_variations([eval_q(p, x) for p in seq])


def sturm_v_inf(seq, plus):
    signs = []
    for p in seq:
        lc = p[-1]
        deg = len(p) - 1
        s = 1 if lc > 0 else -1
        if not plus and deg % 2 == 1:
            s = -s
        signs.append(s)
    return sign_variations(signs)


def check_rh_quartic(p, coeffs):
    """Check a reciprocal degree-4 Weil polynomial P(T)=1+aT+bT^2+p*a*T^3+p^2*T^4.
    Tests that w1^2,w2^2 are in [0,4p] via Sturm on A(y).
    """
    Pc = [Fraction(x) for x in coeffs]
    assert len(Pc) == 5 and Pc[4] == p * p and Pc[3] == p * Pc[1], Pc
    a = Pc[1]
    b = Pc[2]
    # w1+w2=-a, w1*w2=b-2p
    # A(y)=(y-w1^2)(y-w2^2)
    s1 = a * a - 2 * (b - 2 * p)
    s2 = (b - 2 * p) ** 2
    A = qtrim([s2, -s1, Fraction(1)])
    # squarefree part
    g = sturm_gcd(A, qderiv(A))
    if len(g) > 1:
        A_sf, rem = qdivmod(A, g)
        assert not rem
    else:
        A_sf = A
    seq = sturm_seq(A_sf)
    n_real = sturm_v_inf(seq, False) - sturm_v_inf(seq, True)
    # interval [-1/2, 4p+1/2] includes endpoints 0 and 4p
    v_lo = sturm_v_at(seq, Fraction(-1, 2))
    v_hi = sturm_v_at(seq, Fraction(4 * p) + Fraction(1, 2))
    n_band = v_lo - v_hi
    return (len(A_sf) - 1, n_real, n_band, A, A_sf)


def sturm_gcd(a, b):
    a = qtrim(a)
    b = qtrim(b)
    while b:
        _, r = qdivmod(a, b)
        a, b = b, r
    return qscale(a, 1 / a[-1]) if a else a


# ---------- irreducibility over Q via reduction mod a prime ----------
def trim_mod(a, p):
    a = [x % p for x in a]
    while a and a[-1] == 0:
        a.pop()
    return a


def divmod_mod(a, b, p):
    a = trim_mod(a, p)
    b = trim_mod(b, p)
    if not b:
        raise ZeroDivisionError
    db = len(b) - 1
    inv = pow(b[-1], p - 2, p)
    q = [0] * max(0, len(a) - len(b) + 1)
    while len(a) - 1 >= db:
        coef = a[-1] * inv % p
        shift = len(a) - 1 - db
        q[shift] = coef
        for i in range(db + 1):
            a[i + shift] = (a[i + shift] - coef * b[i]) % p
        a = trim_mod(a, p)
    return trim_mod(q, p), a


def quartic_irreducible_mod(f, p):
    f = trim_mod(f, p)
    if len(f) - 1 != 4:
        return None
    # monic normalization not needed for remainder-zero tests
    for x in range(p):
        val = 0
        for c in reversed(f):
            val = (val * x + c) % p
        if val == 0:
            return False
    for b in range(p):
        for c in range(p):
            div = [c, b, 1]
            _, r = divmod_mod(f, div, p)
            if not r:
                return False
    return True


def poly_div_exact_q(a, b):
    q, r = qdivmod(a, b)
    if r:
        return None
    return q


def main():
    print("=== H_ZK_112 / Falsador B: un termino cruzado lambda=1, p=5 ===")
    Ns = []
    for r in range(1, 6):
        F = F5q(r)
        Nr = count_N(F, lam=1, direct=True)
        Ns.append(Nr)
        print(f"r={r}: q=5^{r}, |C(F_q)| = {Nr}")
    assert Ns[0] == 0 and Ns[2] == 0 and Ns[4] == 0, Ns
    print("N_1,A,B odd r = 0 verificado/pre-registrado; Ns =", Ns)

    S = [5 ** r + 1 - Ns[r - 1] for r in range(1, 6)]
    print("S_r = 5^r + 1 - N_r =", S)

    # Newton identities -> P_1(T)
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

    # Extract Weil elliptic quadratic factors (traces a in [-4,4]) and residual quartic.
    cur = [Fraction(x) for x in c]
    ell_traces = []
    for _ in range(5):
        found = False
        for a in range(-4, 5):
            f = [Fraction(1), Fraction(-a), Fraction(5)]
            qpoly = poly_div_exact_q(cur, f)
            if qpoly is not None:
                ell_traces.append(a)
                cur = qpoly
                found = True
                break
        if not found:
            break
    print("factores cuadraticos elipticos hallados (trazas a):", ell_traces)
    print("grado del resto =", len(cur) - 1)
    print("resto asc =", [str(x) for x in cur])
    assert len(ell_traces) == 3, ell_traces
    assert len(cur) == 5, cur
    assert all(x.denominator == 1 for x in cur)
    qint = [int(x) for x in cur]
    print("cuadraticas:", [f"1-{a}T+5T^2" for a in ell_traces])
    print("cuartica resto =", qint)

    # Check reciprocal shape of quartic
    assert qint[4] == 25 and qint[3] == 5 * qint[1], qint
    print("cuartica reciproca: 1 + aT + bT^2 + 5aT^3 + 25T^4 con a,b =", qint[1], qint[2])

    # Irreducibility mod some prime -> irreducible over Q
    irr_prime = None
    for pr in [2, 3, 7, 11, 13, 17, 19, 23, 29, 31]:
        res = quartic_irreducible_mod(qint, pr)
        if res:
            irr_prime = pr
            print(f"cuartica irreducible mod {pr} => irreducible sobre Q")
            break
    if irr_prime is None:
        print("cuartica: no se hallo primo pequeno con irreducibilidad mod p (revisar)")
    else:
        print("=> A_2 es simple (no isogena a producto de elipticas)")

    # RH check on all factors
    for a in ell_traces:
        assert a * a <= 4 * 5
    print("cotas Hasse en las 3 cuadraticas: OK")
    deg_sf, n_real, n_band, A, A_sf = check_rh_quartic(5, qint)
    print("cuartica RH: A_sf grado =", deg_sf, "; raices reales =", n_real,
          "; en [0,20] =", n_band, "; A_sf =", [str(x) for x in A_sf])
    assert n_real == deg_sf and n_band == deg_sf
    print("=> todas las raices de A_sf en [0,4*5=20] => RH OK en A_2")

    # Verify product exactly reconstructs P_1(T)
    prod = [Fraction(1)]
    for a in ell_traces:
        prod = qmul(prod, [Fraction(1), Fraction(-a), Fraction(5)])
    prod = qmul(prod, [Fraction(x) for x in qint])
    assert prod == [Fraction(x) for x in c]
    print("P_1(T) = (cuartica) * prod(1-{a}T+5T^2) verificado exactamente")
    print("=> la simetria residual (Z/2)^3 impone bloque 2+1+1+1; NO hay grado 10 irreducible.")


if __name__ == "__main__":
    main()
