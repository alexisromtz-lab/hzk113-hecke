"""Paso 6 H_ZK_113 - herramientas de conteo rapido y familias con grafo de signos.

Python puro (int/Fraction), sin dependencias externas.
Reutiliza hzk112b_falsador_b (campo F_5^r) y hzk113_paso5_lib (solve_quad).
"""

import hzk112b_falsador_b as base
import hzk113_paso5_lib as L

P = 5


def sc(F, v, k):
    return F.mul(k % P, v)


def invF(F, a):
    return L.invF(F, a)


# ---------- polinomios sobre F_q = F_{5^r} (coeficientes enteros codificados) ----------
def ptrim(a):
    a = list(a)
    while a and a[-1] == 0:
        a.pop()
    return a


def padd(F, a, b):
    add = F.add_enc
    n = max(len(a), len(b))
    out = [0] * n
    for i in range(n):
        x = a[i] if i < len(a) else 0
        y = b[i] if i < len(b) else 0
        out[i] = add(x, y)
    return ptrim(out)


def psub(F, a, b):
    add, neg = F.add_enc, F.neg
    n = max(len(a), len(b))
    out = [0] * n
    for i in range(n):
        x = a[i] if i < len(a) else 0
        y = b[i] if i < len(b) else 0
        out[i] = add(x, neg[y])
    return ptrim(out)


def pscale(F, a, c):
    mul = F.mul
    return ptrim([mul(c, x) for x in a])


def pmul(F, a, b):
    if not a or not b:
        return []
    mul, add = F.mul, F.add_enc
    out = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x == 0:
            continue
        for j, y in enumerate(b):
            if y == 0:
                continue
            out[i + j] = add(out[i + j], mul(x, y))
    return ptrim(out)


def pdivmod(F, a, b):
    a = ptrim(a)
    b = ptrim(b)
    if not b:
        raise ZeroDivisionError
    db = len(b) - 1
    inv_lead = invF(F, b[-1])
    q = [0] * max(0, len(a) - len(b) + 1)
    sub, mul = psub, F.mul
    bnorm = [mul(inv_lead, x) for x in b]
    while a and len(a) - 1 >= db:
        coef = a[-1]
        shift = len(a) - 1 - db
        q[shift] = coef
        # subtract coef * x^shift * bnorm
        prod = [0] * shift + [mul(coef, x) for x in bnorm]
        a = psub(F, a, prod)
    return ptrim(q), a


def pgcd(F, a, b):
    a, b = ptrim(a), ptrim(b)
    while b:
        _, r = pdivmod(F, a, b)
        a, b = b, r
    if a:
        inv_lead = invF(F, a[-1])
        a = [F.mul(inv_lead, x) for x in a]
    return a


def peval(F, a, x):
    val = 0
    for c in reversed(a):
        val = F.add_enc(F.mul(val, x), c)
    return val


def ppowmod(F, basep, e, modp):
    res = [1]
    b = pdivmod(F, basep, modp)[1]
    while e:
        if e & 1:
            res = pdivmod(F, pmul(F, res, b), modp)[1]
        b = pdivmod(F, pmul(F, b, b), modp)[1]
        e //= 2
    return res


def count_roots_Fq(F, poly):
    """Numero de raices distintas en F_q de poly.
    Si poly es identicamente cero devuelve F.q."""
    poly = ptrim(poly)
    if not poly:
        return F.q
    if len(poly) == 1:
        return 0
    if len(poly) == 2:
        # linear ax+b -> one root
        return 1
    x = [0, 1]
    xq = ppowmod(F, x, F.q, poly)
    g = pgcd(F, psub(F, xq, x), poly)
    return max(0, len(g) - 1)


def count_quad_roots(F, A, B, C):
    return L.count_quad_roots(F, A, B, C)


# ---------- contador rapido O(q) usando cuarticos por (x3,x4) ----------
def count_w_fast(F, x3, x4, tab, params):
    (q00, q33, q44, q03, q04, q34,
     d00, d33, d44, d03, d04, d34, e01, e13, e14, e02, e23, e24, e12,
     c00, c11, c22, c33, c44, c01, c02, c03, c04, c12, c13, c14, c23, c24, c34) = params
    q = F.q
    add, neg, mul, sq = F.add_enc, F.neg, F.mul, F.sq
    x3s = sq[x3]
    x4s = sq[x4]
    x34 = mul(x3, x4)

    # Q1 = 0 para x0
    B0 = add(sc(F, x3, q03), sc(F, x4, q04))
    C0 = add(add(sc(F, x3s, q33), sc(F, x4s, q44)), sc(F, x34, q34))
    roots0 = L.solve_quad(F, q00, B0, C0, tab)
    if roots0 is None:
        roots0 = list(range(q))
    if not roots0:
        return 0

    total = 0
    for x0 in roots0:
        x0s = sq[x0]
        x03 = mul(x0, x3)
        x04 = mul(x0, x4)
        A1 = add(add(sc(F, x0, e01), sc(F, x3, e13)), sc(F, x4, e14))
        B1 = add(add(sc(F, x0, e02), sc(F, x3, e23)), sc(F, x4, e24))
        C1 = add(add(sc(F, x0s, d00), sc(F, x3s, d33)),
                 add(sc(F, x4s, d44), add(sc(F, x03, d03), add(sc(F, x04, d04), sc(F, x34, d34)))))

        # Q3 = R2*x1^2 + R1(x2)*x1 + R0(x2)
        L1 = add(add(sc(F, x0, c01), sc(F, x3, c13)), sc(F, x4, c14))
        L2 = add(add(sc(F, x0, c02), sc(F, x3, c23)), sc(F, x4, c24))
        K0 = add(add(sc(F, x0s, c00), sc(F, x3s, c33)),
                 add(sc(F, x4s, c44), add(sc(F, x03, c03), add(sc(F, x04, c04), sc(F, x34, c34)))))

        def qquad(x2):
            # devuelve (R2, R1, R0) para x2 dado
            x2s = sq[x2]
            R2v = c11 % P
            R1v = add(L1, sc(F, x2, c12))
            R0v = add(add(add(K0, sc(F, x2s, c22)), mul(L2, x2)), 0)
            return R2v, R1v, R0v

        def build_poly_constA(A1v):
            # x1 = -(B1*x2 + C1)/A1v ; F(x2) = R2*N^2 - R1*N*A1v + R0*A1v^2
            # coeficientes dispersos en potencias de x2 (deg <=2 para e12=0)
            # N = C1 + B1*x2 -> [C1, B1]
            N = [C1, B1]
            R1c = [L1, c12 % P]  # L1 + c12*x2
            R0c = [K0, L2, c22 % P]  # K0 + L2*x2 + c22*x2^2
            term1 = pscale(F, pmul(F, N, N), c11 % P)
            term2 = pscale(F, pmul(F, pmul(F, R1c, N), [A1v]), -1 if False else P - 1)
            # pscale by negative A1v: multiply by (-A1v)
            term2 = pmul(F, pmul(F, R1c, N), [neg[A1v]])
            term3 = pscale(F, R0c, sq[A1v])
            return padd(F, padd(F, term1, term2), term3)

        if e12 % P != 0:
            # D = A1 + e12*x2 ; N = C1 + B1*x2
            Dlin = [A1, e12 % P]
            Nlin = [C1, B1]
            R1c = [L1, c12 % P]
            R0c = [K0, L2, c22 % P]
            t1 = pscale(F, pmul(F, Nlin, Nlin), c11 % P)
            t2 = pmul(F, pmul(F, R1c, Nlin), pscale(F, Dlin, P - 1))
            t3 = pmul(F, R0c, pmul(F, Dlin, Dlin))
            polyF = padd(F, padd(F, t1, t2), t3)
            # raiz de D
            rD = mul(neg[A1], invF(F, e12 % P))
            # quitar rD del conteo de raices de F si aparece
            cnt = count_roots_Fq(F, polyF)
            if peval(F, ptrim(polyF), rD) == 0:
                cnt -= 1
            # en x2=rD, si N(rD)=0 -> x1 libre satisfaciendo Q3
            NrD = add(mul(B1, rD), C1)
            if NrD == 0:
                R2v, R1v, R0v = qquad(rD)
                cnt += count_quad_roots(F, R2v, R1v, R0v)
            total += cnt
        else:
            # Q2 = A1*x1 + B1*x2 + C1 = 0
            if A1 != 0:
                polyF = build_poly_constA(A1)
                total += count_roots_Fq(F, polyF)
            elif B1 != 0:
                # x2 unico, x1 libre
                x2v = mul(neg[C1], invF(F, B1))
                R2v, R1v, R0v = qquad(x2v)
                total += count_quad_roots(F, R2v, R1v, R0v)
            else:
                if C1 != 0:
                    continue
                # Q2 identicamente 0 para (x1,x2): iterar x1 y contar x2
                # (caso degenerado raro; O(q))
                for x1 in range(q):
                    x1s = sq[x1]
                    # Q3 = c22 x2^2 + (c12 x1 + L2)x2 + (c11 x1^2 + R1*x1... )
                    A2 = c22 % P
                    B2 = add(sc(F, x1, c12), L2)
                    C2 = add(add(add(K0, sc(F, x1s, c11)), mul(add(sc(F, x1, c01), add(sc(F, x3, c13), sc(F, x4, c14))), x1)), 0)
                    # Wait: R1 for x1 = c01 x0 + c13 x3 + c14 x4 = L1; Q3 terms x1*L1 included below
                    C2 = add(add(K0, sc(F, x1s, c11)), mul(L1, x1))
                    total += count_quad_roots(F, A2, B2, C2)
    return total


def count_N_fast(F, params, tab=None):
    if tab is None:
        tab = L.bsqrt(F)
    q = F.q
    total = sum(count_w_fast(F, 1, t, tab, params) for t in range(q))
    total += count_w_fast(F, 0, 1, tab, params)
    # locus x3=x4=0
    e12, c11, c22, c12 = params[18], params[19], params[21], params[28]
    if e12 % P != 0:
        M = (1 if c11 % P == 0 else 0) + (1 if c22 % P == 0 else 0)
    else:
        a, b, c = c11 % P, c12 % P, c22 % P
        if a == 0 and b == 0 and c == 0:
            M = q + 1
        elif a != 0:
            D = (b * b - 4 * a * c) % P
            M = 1 + F.chi[D]
        else:
            M = 1 + (1 if b != 0 else 0)
    return total + M


if __name__ == "__main__":
    import time
    import hzk113_paso5_lib2 as L2
    PARAMS5 = (3, 3, 2, 3, 2, 4, 1, 4, 2, 4, 1, 1, 3, 1, 2, 4, 3, 3, 4, 1, 2, 4, 2, 3, 4, 2, 3, 1, 2, 3, 2, 1, 2, 2)
    for r in [1, 2, 3, 4, 5]:
        F = base.F5q(r)
        tab = L.bsqrt(F)
        t = time.time()
        nf = count_N_fast(F, PARAMS5, tab)
        dt = time.time() - t
        msg = f"r={r}: fast={nf} ({dt:.2f}s)"
        if r <= 4:
            t2 = time.time()
            ns = L2.count_N_loop(F, PARAMS5, tab)
            msg += f" slow={ns} ({time.time()-t2:.2f}s)"
            assert nf == ns
        print(msg)
