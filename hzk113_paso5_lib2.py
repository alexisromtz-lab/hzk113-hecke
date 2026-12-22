from fractions import Fraction

import hzk112b_falsador_b as base
import hzk113_paso5_lib as L
import hzk113_paso5_4cruzados as H

P = 5


def unpack34(params):
    (q00, q33, q44, q03, q04, q34,
     d00, d33, d44, d03, d04, d34, e01, e13, e14, e02, e23, e24,
     e12,
     c00, c11, c22, c33, c44, c01, c02, c03, c04, c12, c13, c14, c23, c24, c34) = params
    return (q00, q33, q44, q03, q04, q34,
            d00, d33, d44, d03, d04, d34, e01, e13, e14, e02, e23, e24, e12,
            c00, c11, c22, c33, c44, c01, c02, c03, c04, c12, c13, c14, c23, c24, c34)


def sc(F, v, k):
    return F.mul(k % P, v)


def count_N_loop(F, params, tab=None):
    if tab is None:
        tab = L.bsqrt(F)
    q = F.q
    (q00, q33, q44, q03, q04, q34,
     d00, d33, d44, d03, d04, d34, e01, e13, e14, e02, e23, e24, e12,
     c00, c11, c22, c33, c44, c01, c02, c03, c04, c12, c13, c14, c23, c24, c34) = unpack34(params)
    sq, add, neg, mul = F.sq, F.add_enc, F.neg, F.mul

    def w(x3, x4):
        x3s = sq[x3]
        x4s = sq[x4]
        x34 = mul(x3, x4)
        B0 = add(sc(F, x3, q03), sc(F, x4, q04))
        C0 = add(add(sc(F, x3s, q33), sc(F, x4s, q44)), sc(F, x34, q34))
        r0 = L.solve_quad(F, q00, B0, C0, tab)
        if r0 is None:
            r0 = list(range(q))
        if not r0:
            return 0
        tot = 0
        for x0 in r0:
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
            for x2 in range(q):
                den = add(A1, sc(F, x2, e12))
                num = add(mul(B1, x2), C1)
                if den != 0:
                    x1 = mul(neg[num], L.invF(F, den))
                    x1s = sq[x1]
                    x2s = sq[x2]
                    Q3 = add(add(add(sc(F, x0s, c00), sc(F, x1s, c11)),
                                 add(sc(F, x2s, c22), add(sc(F, x3s, c33), sc(F, x4s, c44)))),
                             add(add(sc(F, mul(x0, x1), c01),
                                     add(sc(F, mul(x0, x2), c02), add(sc(F, x03, c03), sc(F, x04, c04)))),
                                 add(add(sc(F, mul(x1, x2), c12),
                                         add(sc(F, mul(x1, x3), c13), sc(F, mul(x1, x4), c14))),
                                     add(sc(F, mul(x2, x3), c23),
                                         add(sc(F, mul(x2, x4), c24), sc(F, x34, c34))))))
                    if Q3 == 0:
                        tot += 1
                elif num == 0:
                    A = c11 % P
                    B = add(sc(F, x2, c12), D1l)
                    Cc = add(add(sc(F, sq[x2], c22), mul(D2l, x2)), C0q)
                    tot += L.count_quad_roots(F, A, B, Cc)
        return tot

    total = sum(w(1, t) for t in range(q)) + w(0, 1)
    if e12 % P != 0:
        M = (1 if c11 % P == 0 else 0) + (1 if c22 % P == 0 else 0)
    else:
        # fallback: Q3 binary roots in P1 (same as old family)
        a, b, c = c11 % P, c12 % P, c22 % P
        if a == 0 and b == 0 and c == 0:
            M = q + 1
        elif a != 0:
            D = (b * b - 4 * a * c) % P
            M = 1 + F.chi[D]
        else:
            M = 1 + (1 if b != 0 else 0)
    return total + M


def enumerate_points(F, params):
    q = F.q
    tab = L.bsqrt(F)
    (q00, q33, q44, q03, q04, q34,
     d00, d33, d44, d03, d04, d34, e01, e13, e14, e02, e23, e24, e12,
     c00, c11, c22, c33, c44, c01, c02, c03, c04, c12, c13, c14, c23, c24, c34) = unpack34(params)
    sq, add, neg, mul = F.sq, F.add_enc, F.neg, F.mul
    pts = set()
    for x3 in range(q):
        x3s = sq[x3]
        for x4 in range(q):
            x4s = sq[x4]
            x34 = mul(x3, x4)
            B0 = add(sc(F, x3, q03), sc(F, x4, q04))
            C0 = add(add(sc(F, x3s, q33), sc(F, x4s, q44)), sc(F, x34, q34))
            r0 = L.solve_quad(F, q00, B0, C0, tab)
            if r0 is None:
                r0 = list(range(q))
            for x0 in r0:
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
                for x2 in range(q):
                    den = add(A1, sc(F, x2, e12))
                    num = add(mul(B1, x2), C1)
                    if den != 0:
                        x1 = mul(neg[num], L.invF(F, den))
                        x1s = sq[x1]
                        x2s = sq[x2]
                        Q3 = add(add(add(sc(F, x0s, c00), sc(F, x1s, c11)),
                                     add(sc(F, x2s, c22), add(sc(F, x3s, c33), sc(F, x4s, c44)))),
                                 add(add(sc(F, mul(x0, x1), c01),
                                         add(sc(F, mul(x0, x2), c02), add(sc(F, x03, c03), sc(F, x04, c04)))),
                                     add(add(sc(F, mul(x1, x2), c12),
                                             add(sc(F, mul(x1, x3), c13), sc(F, mul(x1, x4), c14))),
                                         add(sc(F, mul(x2, x3), c23),
                                             add(sc(F, mul(x2, x4), c24), sc(F, x34, c34))))))
                        if Q3 == 0:
                            vals = [x0, x1, x2, x3, x4]
                            first = next(v for v in vals if v != 0)
                            iv = L.invF(F, first)
                            pts.add(tuple(mul(v, iv) for v in vals))
                    elif num == 0:
                        A = c11 % P
                        B = add(sc(F, x2, c12), D1l)
                        Cc = add(add(sc(F, sq[x2], c22), mul(D2l, x2)), C0q)
                        r1 = L.solve_quad(F, A, B, Cc, tab)
                        if r1 is None:
                            r1 = list(range(q))
                        for x1 in r1:
                            vals = [x0, x1, x2, x3, x4]
                            if all(v == 0 for v in vals):
                                continue
                            first = next(v for v in vals if v != 0)
                            iv = L.invF(F, first)
                            pts.add(tuple(mul(v, iv) for v in vals))
    return pts


def check_smooth(F, params):
    (q00, q33, q44, q03, q04, q34,
     d00, d33, d44, d03, d04, d34, e01, e13, e14, e02, e23, e24, e12,
     c00, c11, c22, c33, c44, c01, c02, c03, c04, c12, c13, c14, c23, c24, c34) = unpack34(params)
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
            iv = L.invF(F, rows[r][col])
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
        g2[1] = add(add(sc(F, x0, e01), sc(F, x3, e13)), add(sc(F, x4, e14), sc(F, x2, e12)))
        g2[2] = add(add(sc(F, x0, e02), sc(F, x3, e23)), add(sc(F, x4, e24), sc(F, x1, e12)))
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


def ell_factors(c):
    cur = [Fraction(x) for x in c]
    tr = []
    for _ in range(5):
        got = False
        for a in range(-4, 5):
            qp = base.poly_div_exact_q(cur, [Fraction(1), Fraction(-a), Fraction(5)])
            if qp is not None:
                tr.append(a)
                cur = qp
                got = True
                break
        if not got:
            break
    return tr, len(cur) - 1


def reconstruct_P1(Ns, p=5):
    return L.reconstruct_P1(Ns, p)
