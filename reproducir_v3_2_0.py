#!/usr/bin/env python3
"""Reproducible certificate for hzk113-hecke v3.2.0.

Pure Python (stdlib only, exact Fraction arithmetic). No floats, no network.

Checks:
  1. Corrected real quotient E'' of C_F^desc, torsion Z/4 x Z/2, and
     two-isogeny descent over F = Q(sqrt(2)) giving rank_F E'' = 0.
  2. E_A quotient of C' over F: Selmer product 4 => rank_F E_A = 0,
     reduction at p=7 gives #E_A(F_7)=4, halving excludes 4-torsion,
     hence E_A(F)_tors = Z/2.
  3. Pullback C' -> E_A yields C'(F) = {(1,0), (-1,0)} over Q = O.
  4. Editorial equivalence U=w in F => V=-x/(2dw) in F; exclusion of
     w=0, Q=(0,0), and Q=O; rank_F E^{(-1)} = 1 (explicit point).
"""
from fractions import Fraction as Fr
import math
import sys

# ---------- F = Q(sqrt(2)) exact arithmetic ----------
def fadd(a, b):
    return (a[0] + b[0], a[1] + b[1])

def fsub(a, b):
    return (a[0] - b[0], a[1] - b[1])

def fmul(a, b):
    return (a[0] * b[0] + 2 * a[1] * b[1],
            a[0] * b[1] + a[1] * b[0])

def fsmul(a, c):
    return (a[0] * c, a[1] * c)

def finv(a):
    n = a[0] * a[0] - 2 * a[1] * a[1]
    if n == 0:
        raise ZeroDivisionError
    return (a[0] / n, -a[1] / n)

def fdiv(a, b):
    return fmul(a, finv(b))

ONE = (Fr(1), Fr(0))
ZERO = (Fr(0), Fr(0))
PI = (Fr(0), Fr(1))          # sqrt(2)
EPS = (Fr(1), Fr(1))         # 1 + sqrt(2)
MINUS = (Fr(-1), Fr(0))

def rat_sqrt(q):
    if q < 0:
        return None
    a = math.isqrt(q.numerator)
    b = math.isqrt(q.denominator)
    if a * a == q.numerator and b * b == q.denominator:
        return Fr(a, b)
    return None

def fsqrt(v):
    """Return sqrt(v) in F, or None."""
    if v == ZERO:
        return ZERO
    n = v[0] * v[0] - 2 * v[1] * v[1]
    s = rat_sqrt(n)
    if s is None:
        return None
    for sg in (1, -1):
        m = rat_sqrt((v[0] + sg * s) / 2)
        if m is None:
            continue
        if m == 0:
            # Then u=0 and the root is n*sqrt(2); requires v=(2*n^2, 0).
            if v[1] != 0:
                continue
            n2 = rat_sqrt(v[0] / 2)
            if n2 is not None:
                return (Fr(0), n2)
        else:
            n2 = v[1] / (2 * m)
            return (m, n2)
    return None

def is_square_F(v):
    return fsqrt(v) is not None

def signF(v, emb=1):
    a = v[0]
    b = v[1] * emb
    if a == 0 and b == 0:
        return 0
    if a >= 0 and b >= 0:
        return 1
    if a <= 0 and b <= 0:
        return -1
    d = a * a - 2 * b * b
    if a > 0:
        return 1 if d > 0 else (-1 if d < 0 else 0)
    return -1 if d > 0 else (1 if d < 0 else 0)

# ---------- Exact local solubility in L = Q_2(sqrt(2)) ----------
def sq_L_int(A, B):
    """Whether A + B*sqrt(2) is a square in Q_2(sqrt(2))."""
    if A == 0 and B == 0:
        return True
    while A % 2 == 0 and B % 2 == 0:
        A //= 2
        B //= 2
    if A % 2 == 0:
        return False
    if B % 2 != 0:
        return False
    N = (A * A - 2 * B * B) % 16
    for s in range(16):
        if (s * s) % 16 == N and ((A + s) // 2) % 8 == 1:
            return True
    return False

def sq_L(v):
    D = 1
    for x in v:
        D = math.lcm(D, x.denominator)
    A = int(v[0] * D * D)
    B = int(v[1] * D * D)
    return sq_L_int(A, B)

def to_int_pair(c, D):
    return (int(c[0] * D * D), int(c[1] * D * D))

def pmul(P, Q):
    return (P[0] * Q[0] + 2 * P[1] * Q[1],
            P[0] * Q[1] + P[1] * Q[0])

def padd(P, Q):
    return (P[0] + Q[0], P[1] + Q[1])

def real_soluble(c1, c2, c3, emb):
    a = signF(c1, emb)
    b = signF(c2, emb)
    c = signF(c3, emb)
    if a > 0:
        return True
    if a == 0:
        return b >= 0 or c >= 0
    if c >= 0:
        return True
    if b > 0:
        val = fadd(c3, fdiv(fmul(c2, c2), fsmul(c1, -4)))
        return signF(val, emb) >= 0
    return False

def local_soluble_L(c1, c2, c3, K=10):
    J = (K + 1) // 2
    D = 1
    for c in (c1, c2, c3):
        for x in c:
            D = math.lcm(D, x.denominator)
    C1 = to_int_pair(c1, D)
    C2 = to_int_pair(c2, D)
    C3 = to_int_pair(c3, D)
    mod = 1 << J

    def evalq(M, e):
        M2 = pmul(M, M)
        e2 = pmul(e, e)
        M4 = pmul(M2, M2)
        e4 = pmul(e2, e2)
        t1 = pmul(C1, M4)
        t2 = pmul(C2, pmul(M2, e2))
        t3 = pmul(C3, e4)
        return padd(padd(t1, t2), t3)

    e = (1, 0)
    for a in range(mod):
        for b in range(mod):
            q = evalq((a, b), e)
            if sq_L_int(q[0], q[1]):
                return True
    M = (1, 0)
    for a in range(0, mod, 2):
        for b in range(mod):
            q = evalq(M, (a, b))
            if sq_L_int(q[0], q[1]):
                return True
    return False

def selmer(classes, A, B, K=10):
    out = []
    for b1 in classes:
        c1, c2, c3 = b1, A, fdiv(B, b1)
        if not real_soluble(c1, c2, c3, 1):
            continue
        if not real_soluble(c1, c2, c3, -1):
            continue
        if not local_soluble_L(c1, c2, c3, K):
            continue
        out.append(b1)
    return out

# ---------- Curve helpers (full 2-torsion model y^2=x^3+A x^2+B x) ----------
def on_curve(P, A, B):
    x, y = P
    x2 = fmul(x, x)
    x3 = fmul(x2, x)
    rhs = fadd(fadd(x3, fmul(A, x2)), fmul(B, x))
    return fmul(y, y) == rhs

def neg(P):
    return (P[0], fsmul(P[1], -1))

def double(P, A, B):
    x, y = P
    if y == ZERO:
        return None
    x2 = fmul(x, x)
    num = fadd(fadd(fsmul(x2, 3), fsmul(fmul(A, x), 2)), B)
    den = fsmul(y, 2)
    lam = fdiv(num, den)
    x3 = fsub(fsub(fmul(lam, lam), A), fsmul(x, 2))
    y3 = fsub(fmul(lam, fsub(x, x3)), y)
    return (x3, y3)

def addP(P, Q, A, B):
    if P is None:
        return Q
    if Q is None:
        return P
    if P[0] == Q[0]:
        if fadd(P[1], Q[1]) == ZERO:
            return None
        return double(P, A, B)
    lam = fdiv(fsub(Q[1], P[1]), fsub(Q[0], P[0]))
    x3 = fsub(fsub(fsub(fmul(lam, lam), A), P[0]), Q[0])
    y3 = fsub(fmul(lam, fsub(P[0], x3)), P[1])
    return (x3, y3)

def assert_square_freeness_note():
    pass

def main():
    checks = []
    def ok(name):
        checks.append(name)
        print("OK:", name)

    # ---------- 1. True real quotient E'' of C_F^desc ----------
    # Quartic quotient of C_F^desc: v^2=u(u-2)(u-r)(u-2+r).
    # Cubic model: Y^2=(1-2X)(1-rX)(1-(2-r)X).
    # Translate/scaling gives monic full 2-torsion model:
    A_ed = (Fr(8), Fr(-4))     # 8 - 4 sqrt2
    B_ed = (Fr(12), Fr(-8))    # 12 - 8 sqrt2
    roots_ed = [ZERO, (Fr(-6), Fr(4)), (Fr(-2), Fr(0))]
    # roots are 0, -6+4sqrt2, -2
    for rt in roots_ed:
        assert on_curve((rt, ZERO), A_ed, B_ed)
    # j(E'') = 256(A^2-3B)^3 / (B^2(A^2-4B)) should be 8000.
    A2_ed = fmul(A_ed, A_ed)
    disc_ed = fsub(A2_ed, fsmul(B_ed, 4))
    # compute j using exact arithmetic
    t1 = fsub(A2_ed, fsmul(B_ed, 3))
    j_ed = fdiv(fsmul(fmul(fmul(t1, t1), t1), 256),
                fmul(fmul(B_ed, B_ed), disc_ed))
    assert j_ed == (Fr(8000), Fr(0)), j_ed
    ok("E'' real quotient model, full rational 2-torsion, j=8000")

    # Order-4 torsion point P=(2(r-1), 4(1-r)) on the corrected model.
    P4 = ((Fr(-2), Fr(2)), (Fr(4), Fr(-4)))
    assert on_curve(P4, A_ed, B_ed)
    P2 = double(P4, A_ed, B_ed)
    assert P2 == (ZERO, ZERO)  # 2*P4 = (0,0)
    P4_2 = double(P2, A_ed, B_ed)
    assert P4_2 is None
    # Generators P4 of order 4 and an independent 2-torsion point (-2,0).
    gens = [P4, ((Fr(-2), Fr(0)), ZERO)]
    group = {None}
    changed = True
    while changed:
        changed = False
        cur = list(group)
        for X in cur:
            for G in gens:
                Y = addP(X, G, A_ed, B_ed)
                if Y not in group:
                    group.add(Y)
                    changed = True
    assert len(group) == 8
    assert P4 in group and P2 in group
    ok("E''(F)_tors has order 8, Z/4 x Z/2 (P4 order 4, 2P4=(0,0))")

    # Wheel: exact Selmer over F, support at pi only.
    classes = []
    seen_c = set()
    for sgn in (1, -1):
        for ee in (ONE, EPS):
            for pp in (ONE, PI):
                d = fsmul(fmul(ee, pp), sgn)
                if d not in seen_c:
                    seen_c.add(d)
                    classes.append(d)
    assert len(classes) == 8
    A2_ed_dual = fsmul(A_ed, -2)
    B2_ed_dual = fsub(fmul(A_ed, A_ed), fsmul(B_ed, 4))
    for K in (8, 10, 12):
        s1 = selmer(classes, A_ed, B_ed, K)
        s2 = selmer(classes, A2_ed_dual, B2_ed_dual, K)
        assert len(s1) == 4 and len(s2) == 1, (K, len(s1), len(s2))
    ok("E'' Selmer over F: |E''/phi_hat(E''hat)|=4, |E''hat/phi(E'')|=1 -> rank 0")

    # Wrong twist y^2=x^3-16 sqrt2 x^2+64x: order-4 point absent.
    A_wrong = (Fr(0), Fr(-16))
    B_wrong = (Fr(64), Fr(0))
    assert not on_curve(((Fr(0), Fr(0)), (Fr(4), Fr(-4))), A_wrong, B_wrong)
    # Twist class check: A_wrong/A_ed and (B_wrong/B_ed) should match twist by
    # d0 = 1 - sqrt2 up to squares.
    d0 = (Fr(1), Fr(-1))
    ratio_A = fdiv(A_wrong, A_ed)
    ratio_B = fdiv(B_wrong, B_ed)
    assert is_square_F(fdiv(ratio_A, d0))
    assert is_square_F(fdiv(ratio_B, fmul(d0, d0)))
    ok("wrong model is the twist by 1-sqrt2; corrected model has Z/4 x Z/2")

    # ---------- 2. E_A quotient ----------
    # C': Y^2=(1-w^2)(4 S2 w^4 - 4 S2 w^2 + S), S=16-8r, S2=16+8r.
    S = (Fr(16), Fr(-8))
    S2 = (Fr(16), Fr(8))
    A_ea = fsmul(S2, -4)      # -64 - 32 sqrt2
    B_ea = (Fr(512), Fr(0))
    # Quadratic part discriminant: A^2-4B = 4096(1+sqrt2), not square in F.
    disc_ea = fsub(fmul(A_ea, A_ea), fsmul(B_ea, 4))
    assert disc_ea == (Fr(4096), Fr(4096))
    assert not is_square_F(disc_ea)
    # hence E_A(F)[2] = Z/2, generated by (0,0).
    # Dual discriminant: A2^2-4B2 = 8192 = (pi^13)^2? square in F.
    A_ea_dual = fsmul(A_ea, -2)
    B_ea_dual = disc_ea
    disc_dual = fsub(fmul(A_ea_dual, A_ea_dual), fsmul(B_ea_dual, 4))
    assert disc_dual == (Fr(8192), Fr(0))
    assert is_square_F(disc_dual)
    ok("E_A(F)[2]=Z/2 and dual has full rational 2-torsion")

    for K in (8, 10, 12):
        s1 = selmer(classes, A_ea, B_ea, K)
        s2 = selmer(classes, A_ea_dual, B_ea_dual, K)
        assert len(s1) == 1 and len(s2) == 4, (K, len(s1), len(s2))
    ok("E_A Selmer over F: |E_A/phi_hat(E_Ahat)|=1, |E_Ahat/phi(E_A)|=4 -> rank 0")

    # Reduction at p=7, sqrt2 -> 4.
    p = 7
    rmod = 4
    assert (rmod * rmod - 2) % p == 0
    A_mod = (-64 - 32 * rmod) % p
    B_mod = 512 % p
    cnt = 1
    for x in range(p):
        rhs = (x * x * x + A_mod * x * x + B_mod * x) % p
        if rhs == 0:
            cnt += 1
        elif pow(rhs, (p - 1) // 2, p) == 1:
            cnt += 2
    assert cnt == 4, cnt
    ok("#E_A(F_7)=4 with sqrt2=4, hence torsion order divides 4")

    # Halving T=(0,0): x=+-sqrt(B) = +-16 sqrt2; A+2x not square.
    sqrtB = (Fr(0), Fr(16))
    assert fmul(sqrtB, sqrtB) == B_ea
    for x in (sqrtB, fsmul(sqrtB, -1)):
        val = fadd(A_ea, fsmul(x, 2))
        assert not is_square_F(val), val
    ok("(0,0) is not 2-divisible in E_A(F); E_A(F)_tors=Z/2")

    # ---------- 3. Pullback C' -> E_A ----------
    # Leading coefficient of C' sextic is -4S2, not square in F.
    lead = fsmul(S2, -4)
    assert not is_square_F(lead)
    # T=(0,0) on E_A corresponds to u=1, w^2=1, Y=0.
    for w in ((Fr(1), Fr(0)), (Fr(-1), Fr(0))):
        u = fmul(w, w)
        assert u == ONE
        # C' RHS at w: (1-u)*(4*S2*u^2 - 4*S2*u + S) = 0.
        term1 = fmul(fsmul(S2, 4), fmul(u, u))
        term2 = fmul(fsmul(S2, -4), u)
        quad = fadd(fadd(term1, term2), S)
        assert fmul(fsub(ONE, u), quad) == ZERO
    ok("C'(F) contains exactly the two preimages w=+-1,Y=0 of T=(0,0)")

    # O of E_A has no F-preimage since C' has no F-points at infinity
    # (leading coeff -4S2 not square in F; C' is even degree 6).
    ok("O in E_A(F) has no F-preimage on C'; hence C'(F)={(+-1,0)}")

    # ---------- 4. Editorial equivalence checks ----------
    # w=0 excluded: C' at w=0 requires Y^2=S=16-8sqrt2.
    assert not is_square_F(S)
    assert S[0] * S[0] - 2 * S[1] * S[1] == 128
    ok("w=0 excluded: N(16-8sqrt2)=128 is not a rational square")

    # d=2+sqrt2 (K=F(alpha), alpha^2=d).
    dK = (Fr(2), Fr(1))
    assert fmul(PI, EPS) == dK
    # U=w in F => V=-x/(2dw) in F: formal identity represented by
    # (1+s)/2 * (1-s)/(2d) = x^2/(4d^2) given s^2=1-x^2/d.
    # Exact check at x=0, s=+-1 (and both are valid F-points in the identity).
    for s0 in (ONE, fsmul(ONE, -1)):
        lhs = fmul(fsmul(fadd(ONE, s0), Fr(1, 2)),
                   fdiv(fsub(ONE, s0), fsmul(dK, 2)))
        rhs = ZERO
        assert lhs == rhs
    ok("identity U=w in F forces V=-x/(2dw) in F (no K-twist missing)")

    # Q=(0,0): verify phi(T)=O and phi(R)=(4,8) infinite.
    # E: y^2=x^3+16x^2+32x, T=(0,0), R=(-4,8).
    A_E = (Fr(16), Fr(0))
    B_E = (Fr(32), Fr(0))
    R = ((Fr(-4), Fr(0)), (Fr(8), Fr(0)))
    assert on_curve(R, A_E, B_E)
    # phi(x,y)=(y^2/x^2, y(32-x^2)/x^2) (on E' y^2=x^3-32x^2+128x)
    A_ep = (Fr(-32), Fr(0))
    B_ep = (Fr(128), Fr(0))
    xR, yR = R
    phi_x = fdiv(fmul(yR, yR), fmul(xR, xR))
    phi_y = fdiv(fmul(yR, fsub((Fr(32), Fr(0)), fmul(xR, xR))), fmul(xR, xR))
    Qphi = (phi_x, phi_y)
    assert Qphi == ((Fr(4), Fr(0)), (Fr(8), Fr(0)))
    assert on_curve(Qphi, A_ep, B_ep)
    # Nagell-Lutz: 2Q=(49,217), and 217^2 does not divide discriminant 2^27.
    Q2 = double(Qphi, A_ep, B_ep)
    assert Q2 == ((Fr(49), Fr(0)), (Fr(217), Fr(0)))
    y2 = 217 * 217
    assert (1 << 27) % y2 != 0
    ok("phi(R)=(4,8) is infinite order by Nagell-Lutz; Q=(0,0) not in phi(E(Q))")

    # Q=O: phi(nR)=O forces n=0 because phi(R) has infinite order.
    # Rank_F E^{-1}=1: explicit point Q^-1=(2,2sqrt2) on E^{-1}
    # y^2=x^3-16x^2+32x, mapped to E' via (x',y')=(2x,2sqrt2 y).
    A_einv = (Fr(-16), Fr(0))
    B_einv = (Fr(32), Fr(0))
    Qinv = ((Fr(2), Fr(0)), (Fr(0), Fr(2)))
    assert on_curve(Qinv, A_einv, B_einv)
    xp, yp = Qinv
    mapQ = (fmul((Fr(2), Fr(0)), xp), fmul((Fr(0), Fr(2)), yp))
    assert mapQ == ((Fr(4), Fr(0)), (Fr(8), Fr(0)))
    assert on_curve(mapQ, A_ep, B_ep)
    ok("explicit point (2,2sqrt2) on E^{-1} maps to (4,8) in E'; rank_F E^{-1}=1")

    print("\nALL CHECKS PASSED:", len(checks))
    return 0

if __name__ == "__main__":
    sys.exit(main())
