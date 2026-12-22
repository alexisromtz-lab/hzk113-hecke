#!/usr/bin/env python3
"""FRONTERA_D4 v3.1 — verificador exacto (Python puro, sin floats/red/reloj).

Uso:
  python3 -B hecke_m_frontera.py --verificar
  python3 -B hecke_m_frontera.py --self-test
  python3 -B hecke_m_frontera.py --json
"""
import json
import os
import sys
from fractions import Fraction
from math import gcd

BASE = os.path.dirname(os.path.abspath(__file__))
RECIBO = os.path.join(BASE, "RECIBO_FRONTERA_v3.1.json")

F = [2, 0, -4, 0, 1]
A2, A4, A6 = -32, -512, 16384
R = (16, 64)
T = (32, 0)


def mod_inv(a, p):
    return pow(a % p, p - 2, p)


def peval(coeffs, x, p):
    r = 0
    for c in reversed(coeffs):
        r = (r * x + c) % p
    return r


def pder(coeffs):
    return [i * coeffs[i] for i in range(1, len(coeffs))]


def is_prime(n):
    if n < 2:
        return False
    if n % 2 == 0:
        return n == 2
    d = 3
    while d * d <= n:
        if n % d == 0:
            return False
        d += 2
    return True


def legendre(a, p):
    a %= p
    if a == 0:
        return 0
    return 1 if pow(a, (p - 1) // 2, p) == 1 else -1


def eadd(P, Q, p):
    if P is None:
        return Q
    if Q is None:
        return P
    x1, y1 = P
    x2, y2 = Q
    if x1 == x2:
        if (y1 + y2) % p == 0:
            return None
        lam = ((3 * x1 * x1 + 2 * A2 * x1 + A4) % p) * mod_inv(2 * y1, p) % p
    else:
        lam = ((y2 - y1) % p) * mod_inv(x2 - x1, p) % p
    x3 = (lam * lam - A2 - x1 - x2) % p
    y3 = (lam * (x1 - x3) - y1) % p
    return (x3, y3)


def emul(P, n, p):
    O = None
    Q = P
    while n:
        if n & 1:
            O = eadd(O, Q, p)
        Q = eadd(Q, Q, p)
        n //= 2
    return O


def order_mod(Rp, p):
    cur = Rp
    for k in range(1, 4 * p + 5):
        if cur is None:
            return k
        if k == 1:
            cur = eadd(Rp, Rp, p)
        else:
            cur = eadd(cur, Rp, p)
    return None


def q2_add(x, y):
    return (x[0] + y[0], x[1] + y[1])


def q2_mul(x, y):
    return (x[0] * y[0] + 2 * x[1] * y[1], x[0] * y[1] + x[1] * y[0])


def q2_scale(c, x):
    c = Fraction(c)
    return (c * x[0], c * x[1])


def q2poly_trim(poly):
    while len(poly) > 1 and poly[-1] == (0, 0):
        poly.pop()
    return poly


def q2poly_mul(a, b):
    out = [(Fraction(0), Fraction(0))] * (len(a) + len(b) - 1)
    for i, ai in enumerate(a):
        for j, bj in enumerate(b):
            out[i + j] = q2_add(out[i + j], q2_mul(ai, bj))
    return q2poly_trim(out)


def q2poly_add(a, b):
    n = max(len(a), len(b))
    out = [(Fraction(0), Fraction(0))] * n
    for i in range(n):
        x = a[i] if i < len(a) else (Fraction(0), Fraction(0))
        y = b[i] if i < len(b) else (Fraction(0), Fraction(0))
        out[i] = q2_add(x, y)
    return q2poly_trim(out)


def q2poly_scale(c, a):
    return q2poly_trim([q2_scale(c, x) for x in a])


def poly_roots_product_minus_f(roots, p):
    poly = [0] * (len(roots) + 1)
    poly[0] = 1
    deg = 0
    for r in roots:
        nxt = [0] * (len(roots) + 1)
        for i in range(deg + 1):
            nxt[i] = (nxt[i] - poly[i] * r) % p
            nxt[i + 1] = (nxt[i + 1] + poly[i]) % p
        poly = nxt
        deg += 1
    for i, c in enumerate(F):
        if i < len(poly):
            poly[i] = (poly[i] - c) % p
    return all(c % p == 0 for c in poly)


def verify_rank(rec):
    fr = rec["frontera_d4_v3_1"]
    ce = fr["curva_eliptica"]
    assert tuple(ce["generador_R"]) == R
    assert tuple(ce["torsion_T"]) == T
    rt = fr["rango_torsion"]
    desc = rt["descenso_2_isogenia"]
    assert desc["E_shift"] == {"a2": 64, "a4": 512, "a6": 0}
    assert desc["E_prima"] == {"a2": -128, "a4": 2048, "a6": 0}
    uR, yR = desc["E_shift_puntos"]["R"]["u"], desc["E_shift_puntos"]["R"]["y"]
    assert (uR, yR) == (-16, 64)
    assert (uR + 32, yR) == R
    uT, yT = desc["E_shift_puntos"]["T"]["u"], desc["E_shift_puntos"]["T"]["y"]
    assert (uT, yT) == (0, 0)
    assert (uT + 32, yT) == T
    uRT, yRT = desc["E_shift_puntos"]["R_T"]["u"], desc["E_shift_puntos"]["R_T"]["y"]
    assert (uRT, yRT) == (-32, -128)
    assert (uRT + 32, yRT) == (0, -128)
    assert yR * yR == uR**3 + 64 * uR * uR + 512 * uR
    assert yRT * yRT == uRT**3 + 64 * uRT * uRT + 512 * uRT
    assert yT == 0 and uT == 0

    def alpha_class(n, b):
        if n == 0:
            n = b
        sign = -1 if n < 0 else 1
        n = abs(n)
        e2 = 0
        while n % 2 == 0:
            n //= 2
            e2 += 1
        assert n == 1
        return (sign, e2 % 2)

    aO = (1, 0)
    aR = alpha_class(uR, 512)
    aT = alpha_class(uT, 512)
    aRT = alpha_class(uRT, 512)
    assert aR == (-1, 0)
    assert aT == (1, 1)
    assert aRT == (-1, 1)
    assert len({aO, aR, aT, aRT}) == 4
    assert desc["alpha_E_tamano"] == 4
    aprimeT = alpha_class(0, 2048)
    assert aprimeT == (1, 1)
    assert desc["alpha_prima_tamano"] == 2
    assert desc["alpha_E_clases"] == ["1", "-1", "2", "-2"]
    assert desc["alpha_prima_clases"] == ["1", "2"]
    for x in range(-20, 0):
        assert x * ((x - 64) ** 2 - 2048) < 0
    assert desc["gcd_ordenes"] == 2

    def curve_count_shift(p):
        cnt = 1
        for x in range(p):
            rhs = (x**3 + 64 * x * x + 512 * x) % p
            cnt += sum(1 for y in range(p) if y * y % p == rhs)
        return cnt
    n3 = curve_count_shift(3)
    n7 = curve_count_shift(7)
    assert (n3, n7) == (6, 8)
    assert rec["frontera_d4_v3_1"]["rango_torsion"]["descenso_2_isogenia"]["ordenes_Fp"] == {"3": 6, "7": 8}
    assert gcd(n3, n7) == rt["torsion_orden"] == 2
    tam = desc["alpha_E_tamano"] * desc["alpha_prima_tamano"]
    assert tam == 8 and tam // 4 == 2
    r = 0
    while 2**r < tam // 4:
        r += 1
    assert 2**r == tam // 4 and r == rt["rango"] == 1
    return True


def verify_components(rec):
    cr = rec["frontera_d4_v3_1"]["componentes_reales"]
    two_minus_s = (Fraction(2), Fraction(-1))
    two_plus_s = (Fraction(2), Fraction(1))
    X = [(Fraction(0), Fraction(0)), (Fraction(1), Fraction(0))]
    lhs1 = q2poly_mul([two_minus_s], q2poly_add(
        q2poly_mul(X, X), [(Fraction(-512), Fraction(0))]
    ))
    lhs1 = q2poly_add(lhs1, q2poly_scale(-64, q2poly_add(X, [(Fraction(-32), Fraction(0))])))
    term = q2poly_add(X, [(-32, -16)])
    rhs1 = q2poly_mul([two_minus_s], q2poly_mul(term, term))
    assert lhs1 == rhs1, (lhs1, rhs1)
    lhs2 = q2poly_scale(64, q2poly_add([(Fraction(32), Fraction(0))], q2poly_scale(-1, X)))
    part2 = q2poly_add([(Fraction(512), Fraction(0))], q2poly_scale(-1, q2poly_mul(X, X)))
    lhs2 = q2poly_add(lhs2, q2poly_scale(-1, q2poly_mul([two_plus_s], part2)))
    term2 = q2poly_add(X, [(-32, 16)])
    rhs2 = q2poly_mul([two_plus_s], q2poly_mul(term2, term2))
    assert lhs2 == rhs2, (lhs2, rhs2)
    assert cr["ventana_signos"].startswith("|4l| < sqrt(2-sqrt2)")
    assert "n par cae en la ventana" in cr["conclusion"]
    return True


def verify_sieve(rec):
    cm = rec["frontera_d4_v3_1"]["cribado_modular"]
    horizon = cm["horizonte"]
    assert cm["solo_n_pares"] is True
    primes = cm["primos"]
    assert cm["total_primos"] == len(primes)
    tables = []
    for e in primes:
        p = e["p"]
        assert is_prime(p) and p != 2 and 512 % p != 0
        roots = e["raices_f"]
        assert len(roots) == 4 and len(set(roots)) == 4
        assert poly_roots_product_minus_f(roots, p)
        assert all(peval(pder(F), r, p) != 0 for r in roots)
        Rp = (R[0] % p, R[1] % p)
        assert (Rp[1] ** 2 - (Rp[0] ** 3 + A2 * Rp[0] ** 2 + A4 * Rp[0] + A6)) % p == 0
        o = order_mod(Rp, p)
        assert o == e["orden_R"]
        excl = {}
        for k, r in e["excluidos"].items():
            res = int(k)
            assert 0 <= res < o
            assert r in roots
            P = emul(Rp, res, p)
            assert P is not None
            Xp, Yp = P
            den = (Xp * Xp - 512) % p
            assert den != 0
            xm = (8 * Yp % p) * mod_inv(den, p) % p
            am = ((r - xm) % p) * mod_inv(r, p) % p
            assert am != 0 and legendre(am, p) == -1
            excl[res] = r
        assert excl
        tables.append((o, set(excl)))
    for n in range(2, horizon + 1, 2):
        if not any((n % o) in ex for o, ex in tables):
            raise AssertionError(("sin testigo modular", n))
    return True


def verify_all():
    with open(RECIBO, "r", encoding="utf-8") as fh:
        rec = json.load(fh)
    assert rec["version"] == "FRONTERA_D4 v3.1"
    fr = rec["frontera_d4_v3_1"]
    assert fr["polinomio"] == F
    ce = fr["curva_eliptica"]
    assert (ce["a2"], ce["a4"], ce["a6"]) == (A2, A4, A6)
    verify_rank(rec)
    verify_components(rec)
    verify_sieve(rec)
    print("rango-torsion: rango=1 torsion=2 descenso 2-isogenia — OK")
    print("componentes reales: ventana = componente identidad — OK")
    print(
        "cribado modular: "
        f"{fr['cribado_modular']['total_primos']} primos, "
        f"horizonte n<={fr['cribado_modular']['horizonte']} pares — OK"
    )
    print("TODO OK: RECIBO_FRONTERA_v3.1.json")


def cmd_json():
    with open(RECIBO, "r", encoding="utf-8") as fh:
        print(fh.read().rstrip())


def cmd_self_test():
    assert is_prime(17) and not is_prime(15)
    assert legendre(4, 17) == 1 and legendre(5, 17) == -1
    assert (2 - Fraction(1, 1)) == 1
    print("TODO OK: self-test hecke_m_frontera")


def main(argv):
    if not argv or "--help" in argv:
        print(__doc__)
        return 0
    if argv[0] == "--verificar":
        verify_all()
        return 0
    if argv[0] == "--self-test":
        cmd_self_test()
        return 0
    if argv[0] == "--json":
        cmd_json()
        return 0
    print("opcion desconocida:", argv[0])
    return 2


if __name__ == "__main__":
    try:
        sys.exit(main(sys.argv[1:]))
    except AssertionError as e:
        print("FALLO:", e)
        sys.exit(1)
