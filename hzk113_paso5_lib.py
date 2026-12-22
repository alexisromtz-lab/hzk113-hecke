from fractions import Fraction

import hzk112b_falsador_b as base
import hzk113_paso5_4cruzados as H

P = 5


def sc(F, v, k):
    return F.mul(k % P, v)


def bsqrt(F):
    t = [None] * F.q
    for x in range(F.q):
        s = F.sq[x]
        if t[s] is None:
            t[s] = x
    return t


def invF(F, a):
    if a == 0:
        return None
    return F.powtab[(F.q - 1 - F.log[a]) % (F.q - 1)]


def solve_quad(F, A, B, C, tab):
    """Roots of A*x^2 + B*x + C over F_q. Returns list, or None if all q roots."""
    sq, chi = F.sq, F.chi
    add, neg, mul = F.add_enc, F.neg, F.mul
    if A != 0:
        D = add(sq[B], neg[mul(4, mul(A, C))])
        inv2A = mul(3, invF(F, A))  # inv(2)=3 mod5
        if D == 0:
            return [mul(neg[B], inv2A)]
        if chi[D] == -1:
            return []
        r = tab[D]
        return [mul(add(neg[B], r), inv2A), mul(add(neg[B], neg[r]), inv2A)]
    if B != 0:
        return [mul(neg[C], invF(F, B))]
    if C == 0:
        return None
    return []


def count_quad_roots(F, A, B, C):
    sq, chi = F.sq, F.chi
    add, neg, mul = F.add_enc, F.neg, F.mul
    if A != 0:
        D = add(sq[B], neg[mul(4, mul(A, C))])
        return 1 + chi[D]
    if B != 0:
        return 1
    if C == 0:
        return F.q
    return 0


def unpack(params):
    (q00, q33, q44, q03, q04, q34) = params[:6]
    (d00, d33, d44, d03, d04, d34, e01, e13, e14, e02, e23, e24) = params[6:18]
    (c00, c11, c22, c33, c44, c01, c02, c03, c04, c12, c13, c14, c23, c24, c34) = params[18:]
    return (q00, q33, q44, q03, q04, q34,
            d00, d33, d44, d03, d04, d34, e01, e13, e14, e02, e23, e24,
            c00, c11, c22, c33, c44, c01, c02, c03, c04, c12, c13, c14, c23, c24, c34)


def count_w(F, x3, x4, tab, params):
    (q00, q33, q44, q03, q04, q34,
     d00, d33, d44, d03, d04, d34, e01, e13, e14, e02, e23, e24,
     c00, c11, c22, c33, c44, c01, c02, c03, c04, c12, c13, c14, c23, c24, c34) = unpack(params)
    sq, chi = F.sq, F.chi
    add, neg, mul = F.add_enc, F.neg, F.mul
    x3s = sq[x3]
    x4s = sq[x4]
    x34 = mul(x3, x4)
    A0 = q00 % P
    B0 = add(sc(F, x3, q03), sc(F, x4, q04))
    C0 = add(add(sc(F, x3s, q33), sc(F, x4s, q44)), sc(F, x34, q34))
    roots0 = solve_quad(F, A0, B0, C0, tab)
    if roots0 is None:
        roots0 = list(range(F.q))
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
        D1l = add(add(sc(F, x0, c01), sc(F, x3, c13)), sc(F, x4, c14))
        D2l = add(add(sc(F, x0, c02), sc(F, x3, c23)), sc(F, x4, c24))
        C0q = add(add(sc(F, x0s, c00), sc(F, x3s, c33)),
                  add(sc(F, x4s, c44), add(sc(F, x03, c03), add(sc(F, x04, c04), sc(F, x34, c34)))))
        if B1 != 0:
            invB = invF(F, B1)
            u = mul(neg[A1], invB)
            v = mul(neg[C1], invB)
            uv = mul(u, v)
            A = add(add(c11 % P, sc(F, u, c12)), sc(F, sq[u], c22))
            B = add(add(sc(F, v, c12), sc(F, uv, (2 * c22) % P)), add(D1l, mul(D2l, u)))
            Cc = add(add(sc(F, sq[v], c22), mul(D2l, v)), C0q)
            total += count_quad_roots(F, A, B, Cc)
        elif A1 != 0:
            x1 = mul(neg[C1], invF(F, A1))
            A = c22 % P
            B = add(D2l, sc(F, x1, c12))
            Cc = add(add(sc(F, sq[x1], c11), mul(D1l, x1)), C0q)
            total += count_quad_roots(F, A, B, Cc)
        else:
            if C1 != 0:
                continue
            for x1 in range(F.q):
                A = c22 % P
                B = add(D2l, sc(F, x1, c12))
                Cc = add(add(sc(F, sq[x1], c11), mul(D1l, x1)), C0q)
                total += count_quad_roots(F, A, B, Cc)
    return total


def binary_roots_count_F(F, params):
    (q00, q33, q44, q03, q04, q34,
     d00, d33, d44, d03, d04, d34, e01, e13, e14, e02, e23, e24,
     c00, c11, c22, c33, c44, c01, c02, c03, c04, c12, c13, c14, c23, c24, c34) = unpack(params)
    a, b, c = c11 % P, c12 % P, c22 % P
    if a == 0 and b == 0 and c == 0:
        return F.q + 1
    if a != 0:
        D = (b * b - 4 * a * c) % P
        return 1 + F.chi[D]
    # a==0
    cnt = 1  # infinity [1:0]
    if b != 0:
        cnt += 1
    return cnt


def count_N(F, params, tab=None):
    if tab is None:
        tab = bsqrt(F)
    q = F.q
    total = sum(count_w(F, 1, t, tab, params) for t in range(q))
    total += count_w(F, 0, 1, tab, params)
    total += binary_roots_count_F(F, params)
    return total


def enumerate_points(F, params):
    (q00, q33, q44, q03, q04, q34,
     d00, d33, d44, d03, d04, d34, e01, e13, e14, e02, e23, e24,
     c00, c11, c22, c33, c44, c01, c02, c03, c04, c12, c13, c14, c23, c24, c34) = unpack(params)
    q = F.q
    tab = bsqrt(F)
    sq, add, neg, mul = F.sq, F.add_enc, F.neg, F.mul
    pts = set()
    for x3 in range(q):
        x3s = sq[x3]
        for x4 in range(q):
            x4s = sq[x4]
            x34 = mul(x3, x4)
            B0 = add(sc(F, x3, q03), sc(F, x4, q04))
            C0 = add(add(sc(F, x3s, q33), sc(F, x4s, q44)), sc(F, x34, q34))
            roots0 = solve_quad(F, q00, B0, C0, tab)
            if roots0 is None:
                roots0 = list(range(q))
            for x0 in roots0:
                x0s = sq[x0]
                x03 = mul(x0, x3)
                x04 = mul(x0, x4)
                A1 = add(add(sc(F, x0, e01), sc(F, x3, e13)), sc(F, x4, e14))
                B1 = add(add(sc(F, x0, e02), sc(F, x3, e23)), sc(F, x4, e24))
                C1 = add(add(sc(F, x0s, d00), sc(F, x3s, d33)),
                         add(sc(F, x4s, d44), add(sc(F, x03, d03), add(sc(F, x04, d04), sc(F, x34, d34)))))
                D1l = add(add(sc(F, x0, c01), sc(F, x3, c13)), sc(F, x4, c14))
                D2l = add(add(sc(F, x0, c02), sc(F, x3, c23)), sc(F, x4, c24))
                C0q = add(add(sc(F, x0s, c00), sc(F, x3s, c33)),
                          add(sc(F, x4s, c44), add(sc(F, x03, c03), add(sc(F, x04, c04), sc(F, x34, c34)))))
                pairs = []
                if B1 != 0:
                    invB = invF(F, B1)
                    u = mul(neg[A1], invB)
                    v = mul(neg[C1], invB)
                    uv = mul(u, v)
                    A = add(add(c11 % P, sc(F, u, c12)), sc(F, sq[u], c22))
                    B = add(add(sc(F, v, c12), sc(F, uv, (2 * c22) % P)), add(D1l, mul(D2l, u)))
                    Cc = add(add(sc(F, sq[v], c22), mul(D2l, v)), C0q)
                    roots1 = solve_quad(F, A, B, Cc, tab)
                    if roots1 is None:
                        roots1 = list(range(q))
                    for x1 in roots1:
                        pairs.append((x1, add(mul(u, x1), v)))
                elif A1 != 0:
                    x1 = mul(neg[C1], invF(F, A1))
                    A = c22 % P
                    B = add(D2l, sc(F, x1, c12))
                    Cc = add(add(sc(F, sq[x1], c11), mul(D1l, x1)), C0q)
                    roots2 = solve_quad(F, A, B, Cc, tab)
                    if roots2 is None:
                        roots2 = list(range(q))
                    for x2 in roots2:
                        pairs.append((x1, x2))
                else:
                    if C1 == 0:
                        for x1 in range(q):
                            A = c22 % P
                            B = add(D2l, sc(F, x1, c12))
                            Cc = add(add(sc(F, sq[x1], c11), mul(D1l, x1)), C0q)
                            roots2 = solve_quad(F, A, B, Cc, tab)
                            if roots2 is None:
                                roots2 = list(range(q))
                            for x2 in roots2:
                                pairs.append((x1, x2))
                for x1, x2 in pairs:
                    vals = [x0, x1, x2, x3, x4]
                    if all(v == 0 for v in vals):
                        continue
                    first = next(v for v in vals if v != 0)
                    iv = invF(F, first)
                    pts.add(tuple(mul(v, iv) for v in vals))
    return pts


def check_smooth(F, params):
    (q00, q33, q44, q03, q04, q34,
     d00, d33, d44, d03, d04, d34, e01, e13, e14, e02, e23, e24,
     c00, c11, c22, c33, c44, c01, c02, c03, c04, c12, c13, c14, c23, c24, c34) = unpack(params)
    pts = enumerate_points(F, params)
    sq, add, neg, mul = F.sq, F.add_enc, F.neg, F.mul

    def rank(rows):
        rows = [r[:] for r in rows]
        r = 0
        for col in range(5):
            piv = next((i for i in range(r, 3) if rows[i][col] != 0), None)
            if piv is None:
                continue
            rows[r], rows[piv] = rows[piv], rows[r]
            iv = invF(F, rows[r][col])
            rows[r] = [mul(iv, z) for z in rows[r]]
            for i in range(3):
                if i != r and rows[i][col] != 0:
                    f = rows[i][col]
                    rows[i] = [add(x, neg[mul(f, y)]) for x, y in zip(rows[i], rows[r])]
            r += 1
        return r

    sing = 0
    for x0, x1, x2, x3, x4 in pts:
        g1 = [0, 0, 0, 0, 0]
        g1[0] = add(sc(F, x0, 2 * q00 % P), add(sc(F, x3, q03), sc(F, x4, q04)))
        g1[3] = add(sc(F, x3, 2 * q33 % P), add(sc(F, x0, q03), sc(F, x4, q34)))
        g1[4] = add(sc(F, x4, 2 * q44 % P), add(sc(F, x0, q04), sc(F, x3, q34)))
        g2 = [0, 0, 0, 0, 0]
        g2[0] = add(sc(F, x0, 2 * d00 % P), add(add(sc(F, x3, d03), sc(F, x4, d04)), add(sc(F, x1, e01), sc(F, x2, e02))))
        g2[1] = add(add(sc(F, x0, e01), sc(F, x3, e13)), sc(F, x4, e14))
        g2[2] = add(add(sc(F, x0, e02), sc(F, x3, e23)), sc(F, x4, e24))
        g2[3] = add(sc(F, x3, 2 * d33 % P), add(add(sc(F, x0, d03), sc(F, x4, d34)), add(sc(F, x1, e13), sc(F, x2, e23))))
        g2[4] = add(sc(F, x4, 2 * d44 % P), add(add(sc(F, x0, d04), sc(F, x3, d34)), add(sc(F, x1, e14), sc(F, x2, e24))))
        g3 = [
            add(sc(F, x0, 2 * c00 % P), add(add(sc(F, x1, c01), sc(F, x2, c02)), add(sc(F, x3, c03), sc(F, x4, c04)))),
            add(sc(F, x1, 2 * c11 % P), add(add(sc(F, x0, c01), sc(F, x2, c12)), add(sc(F, x3, c13), sc(F, x4, c14)))),
            add(sc(F, x2, 2 * c22 % P), add(add(sc(F, x0, c02), sc(F, x1, c12)), add(sc(F, x3, c23), sc(F, x4, c24)))),
            add(sc(F, x3, 2 * c33 % P), add(add(sc(F, x0, c03), sc(F, x1, c13)), add(sc(F, x2, c23), sc(F, x4, c34)))),
            add(sc(F, x4, 2 * c44 % P), add(add(sc(F, x0, c04), sc(F, x1, c14)), add(sc(F, x2, c24), sc(F, x3, c34)))),
        ]
        if rank([g1, g2, g3]) < 3:
            sing += 1
    return len(pts), sing


def reconstruct_P1(Ns, p=5):
    S = [p ** r + 1 - Ns[r - 1] for r in range(1, 6)]
    e = [1]
    for k in range(1, 6):
        val = sum(((-1) ** (i - 1)) * Fraction(e[k - i]) * Fraction(S[i - 1]) for i in range(1, k + 1)) / k
        if val.denominator != 1:
            return None, S, e + [val]
        e.append(int(val))
    c = [None] * 11
    c[0] = 1
    for k in range(1, 6):
        c[k] = ((-1) ** k) * e[k]
    for k in range(0, 5):
        c[10 - k] = c[k] * (p ** (5 - k))
    return c, S, e
