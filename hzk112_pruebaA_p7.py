from fractions import Fraction
from itertools import product

P = 7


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
    out = [0] * m
    for i in range(m):
        out[i] = ((a[i] if i < len(a) else 0) - (b[i] if i < len(b) else 0)) % P
    return trim(out)


def poly_divmod(a, b):
    a = [x % P for x in a]
    b = [x % P for x in b]
    trim(a)
    trim(b)
    if not b:
        raise ZeroDivisionError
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


class Fq:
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
        dloc = d
        floc = self.f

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

    def mul(self, a, b):
        if a == 0 or b == 0:
            return 0
        return self.powtab[(self.log[a] + self.log[b]) % (self.q - 1)]

    def chi(self, a):
        if a == 0:
            return 0
        return 1 if self.log[a] % 2 == 0 else -1

    def add_const(self, a, c):
        c %= P
        return ((a % P + c) % P) + (a // P) * P


def count_projective_field(F):
    q = F.q
    cnt = 4 * (1 + F.chi(2))
    for t in range(q):
        sq = F.mul(t, t)
        r1 = F.add_const(sq, -1)
        r2 = F.add_const(sq, 1)
        r3 = F.add_const(F.mul(2, sq), 1)
        cnt += (1 + F.chi(r1)) * (1 + F.chi(r2)) * (1 + F.chi(r3))
    return cnt


def qtrim(a):
    a = list(a)
    while a and a[-1] == 0:
        a.pop()
    return a


def qadd(a, b):
    m = max(len(a), len(b))
    return qtrim([(a[i] if i < len(a) else Fraction(0)) + (b[i] if i < len(b) else Fraction(0)) for i in range(m)])


def qscale(a, s):
    return qtrim([Fraction(s) * x for x in a])


def qmul(a, b):
    out = [Fraction(0)] * (len(a) + len(b) - 1 if a and b else 0)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            out[i + j] += x * y
    return qtrim(out)


def leg_int(a, p):
    a %= p
    if a == 0:
        return 0
    return 1 if pow(a, (p - 1) // 2, p) == 1 else -1


def count_elliptic_quartic(u, skip, p):
    # double cover of P^1: Y^2 = prod_{j != skip} (a_j*s + b_j*t)
    N = 0
    n = len(u)
    for s in range(p):
        val = 1
        for j in range(n):
            if j == skip:
                continue
            a, b = u[j]
            val = val * ((a * s + b) % p) % p
        N += 1 + leg_int(val, p)
    # point at infinity [s:t]=[1:0]
    val = 1
    for j in range(n):
        if j == skip:
            continue
        a, b = u[j]
        val = val * a % p
    N += 1 + leg_int(val, p)
    return N


def main():
    print("=== H_ZK_112 / Prueba A: genero 5 diagonal, p = 7 ===")
    F = Fq(1)
    N1 = count_projective_field(F)
    print("F_7: generador g =", F.generator, "; |C(F_7)| =", N1)
    assert N1 == 8

    Ns = []
    for r in range(1, 6):
        Fr = Fq(r)
        Nr = count_projective_field(Fr)
        Ns.append(Nr)
        print(f"r={r}: q=7^{r}, |C(F_q)| = {Nr}")
    assert Ns == [8, 88, 344, 2296, 16808], Ns

    S = [7 ** r + 1 - Ns[r - 1] for r in range(1, 6)]
    print("S_r = p^r + 1 - N_r =", S)
    assert S == [0, -38, 0, 106, 0]

    # Newton identities for e_1..e_5 of the 10 Frobenius roots
    e = [1]
    for k in range(1, 6):
        val = Fraction(0)
        for i in range(1, k + 1):
            val += ((-1) ** (i - 1)) * Fraction(e[k - i]) * Fraction(S[i - 1])
        ek = val / k
        assert ek.denominator == 1
        e.append(int(ek))
    print("e_1..e_5 =", e[1:])

    # P_1(T) = prod(1 - alpha_i T) = sum c_k T^k
    c = [None] * 11
    c[0] = 1
    for k in range(1, 6):
        c[k] = ((-1) ** k) * e[k]
    for k in range(0, 5):
        c[10 - k] = c[k] * (7 ** (5 - k))
    print("P_1(T) grado =", max(i for i in range(11) if c[i] != 0))
    print("P_1(T) coeffs asc c_0..c_10 =", c)
    for m in range(0, 6):
        assert c[10 - m] == c[m] * (7 ** (5 - m)), m
    print("ecuacion funcional P_1(T) = 7^5 T^10 P_1(1/(7T)): OK")

    # Explicit elliptic factors from the Humbert/Kani-Rosen decomposition:
    # u = (t-s, s, t, s+t, s+2t), branch set B = {1,0,inf,-1,-2}.
    # In (s,t) coefficients for u_i = a_i*s + b_i*t:
    u = [(-1, 1), (1, 0), (0, 1), (1, 1), (1, 2)]
    traces = []
    for i in range(5):
        Ne = count_elliptic_quartic(u, i, 7)
        a = 7 + 1 - Ne
        traces.append(a)
        print(f"E_{i}: |E_i(F_7)| = {Ne}, traza a_7(E_{i}) = {a}")
    print("trazas E_i =", traces)
    assert traces == [0, -4, 0, 4, 0], traces
    assert all(a * a <= 4 * 7 for a in traces)

    # Predicted P_1(T) = prod_i (1 - a_i T + 7 T^2)
    Ppred = [Fraction(1)]
    for a in traces:
        Ppred = qmul(Ppred, [Fraction(1), Fraction(-a), Fraction(7)])
    assert Ppred == [Fraction(x) for x in c], (Ppred, c)
    print("P_1(T) = (1+7T^2)^3 (1-4T+7T^2) (1+4T+7T^2): verificado")

    # Multiplicities and RH (all factors elliptic, |a| <= 2 sqrt(7))
    mult = {}
    for a in traces:
        mult[a] = mult.get(a, 0) + 1
    print("multiplicidades de trazas:", mult)
    print("=> 3 curvas distintas de traza 0 (misma clase de isogenia sobre F_7),")
    print("   una de traza +4 y una de traza -4; todas |a_7| <= 2 sqrt(7) => RH OK")

    # Cross-check the power sums S_r reconstructed from the traces match N_r.
    sp = []
    for r in range(1, 6):
        sr = 0
        for a in traces:
            s = Fraction(2 if r == 0 else a)
            if r == 1:
                sr += s
            else:
                # recurrence for alpha^r + beta^r with trace a, product 7
                s0, s1 = Fraction(2), Fraction(a)
                if r == 2:
                    sr += s1 * s1 - 2 * 7
                else:
                    for _ in range(2, r + 1):
                        s0, s1 = s1, Fraction(a) * s1 - 7 * s0
                    sr += s1
        sp.append(sr)
    print("S_r desde las 5 trazas =", [str(x) for x in sp])
    assert [int(x) for x in sp] == S
    print("Coinciden S_r => N_r predichos =", [7 ** r + 1 - int(sp[r - 1]) for r in range(1, 6)])


if __name__ == "__main__":
    main()
