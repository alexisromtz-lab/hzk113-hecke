#!/usr/bin/env python3
"""Genera RECIBO_FRONTERA_v3.1.json (Python puro, sin floats/red/reloj).

Amplia la frontera diagonal d=4 de H_HECKE_M v3.0:
  - rango 1 y torsion C2 de E: Y^2=(X-32)(X^2-512) por 2-isogenia;
  - componentes reales: ventana de signos = componente identidad;
  - cribado modular por clases n mod ord_p(R), horizonte n <= 1_000_000.
"""
import json
import os

BASE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(BASE, "RECIBO_FRONTERA_v3.1.json")

F = [2, 0, -4, 0, 1]
A2, A4, A6 = -32, -512, 16384
R = (16, 64)
T = (32, 0)
HORIZONTE = 1_000_000
PRIMES_LIMIT = 800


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


def roots_f(p):
    return [r for r in range(1, p) if peval(F, r, p) == 0]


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


def sieve_primes():
    out = []
    for p in range(3, PRIMES_LIMIT):
        if not is_prime(p) or 512 % p == 0:
            continue
        roots = roots_f(p)
        if len(roots) != 4 or len(set(roots)) != 4:
            continue
        Rp = (R[0] % p, R[1] % p)
        if (Rp[1] * Rp[1] - (Rp[0] ** 3 + A2 * Rp[0] ** 2 + A4 * Rp[0] + A6)) % p != 0:
            continue
        o = order_mod(Rp, p)
        if not o:
            continue
        excl = {}
        for res in range(o):
            P = emul(Rp, res, p)
            if P is None:
                continue
            X, Y = P
            den = (X * X - 512) % p
            if den == 0:
                continue
            xm = (8 * Y % p) * mod_inv(den, p) % p
            for r in roots:
                am = ((r - xm) % p) * mod_inv(r, p) % p
                if legendre(am, p) == -1:
                    excl[str(res)] = r
                    break
        if excl:
            out.append({
                "p": p,
                "orden_R": o,
                "raices_f": roots,
                "excluidos": excl,
            })
    return out


def main():
    primes = sieve_primes()
    missing = []
    for n in range(2, HORIZONTE + 1, 2):
        if not any(str(n % e["orden_R"]) in e["excluidos"] for e in primes):
            missing.append(n)
    if missing:
        raise SystemExit(f"faltan testigos para n: {missing[:20]}")
    rec = {
        "version": "FRONTERA_D4 v3.1",
        "frontera_d4_v3_1": {
            "polinomio": F,
            "curva_eliptica": {
                "a2": A2,
                "a4": A4,
                "a6": A6,
                "generador_R": list(R),
                "torsion_T": list(T),
            },
            "rango_torsion": {
                "rango": 1,
                "torsion_orden": 2,
                "descenso_2_isogenia": {
                    "E_shift": {"a2": 64, "a4": 512, "a6": 0},
                    "E_prima": {"a2": -128, "a4": 2048, "a6": 0},
                    "E_shift_puntos": {
                        "O": None,
                        "R": {"u": -16, "y": 64},
                        "T": {"u": 0, "y": 0},
                        "R_T": {"u": -32, "y": -128},
                    },
                    "alpha_E_clases": ["1", "-1", "2", "-2"],
                    "alpha_E_tamano": 4,
                    "alpha_prima_clases": ["1", "2"],
                    "alpha_prima_tamano": 2,
                    "formula": "2^r = |alpha(E)| * |alpha'(E')| / 4 = 4*2/4 = 2",
                    "prueba_E_prima_sin_x_negativa": (
                        "x(x^2-128x+2048)=x((x-64)^2-2048)<0 para todo x<0"
                    ),
                    "ordenes_Fp": {"3": 6, "7": 8},
                    "gcd_ordenes": 2,
                },
                "saturacion": "el subgrupo <R,T> tiene indice impar; saturacion impar completa queda abierta",
            },
            "componentes_reales": {
                "ventana_signos": "|4l| < sqrt(2-sqrt2) = alpha3",
                "identidad_componente_1": (
                    "(2-sqrt2)*(X^2-512) - 64*(X-32) "
                    "= (2-sqrt2)*(X-32-16*sqrt2)^2"
                ),
                "identidad_componente_2": (
                    "64*(32-X) - (2+sqrt2)*(512-X^2) "
                    "= (2+sqrt2)*(X-32+16*sqrt2)^2"
                ),
                "conclusion": (
                    "En X>=32 racional, |x|<alpha3; en la oval racional "
                    "(-16sqrt2,16sqrt2), |x|>alpha1. R esta en la oval, T en "
                    "la identidad: n par cae en la ventana, n impar no. "
                    "La traslacion por T lleva x a +-x y A(-x) es conjugado de "
                    "A(x); T (4l=0) da A=1 trivial."
                ),
            },
            "cribado_modular": {
                "horizonte": HORIZONTE,
                "solo_n_pares": True,
                "total_primos": len(primes),
                "primos": primes,
            },
            "abierto": (
                "n > 1_000_000; saturacion impar completa de R en E(Q); "
                "frontera general de la cubierta de cuadrado."
            ),
        },
    }
    with open(OUT, "w", encoding="utf-8") as fh:
        json.dump(rec, fh, ensure_ascii=False, indent=1)
        fh.write("\n")
    print(f"escrito {os.path.basename(OUT)}")
    print(f"primos={len(primes)} horizonte={HORIZONTE} sin_huecos={not missing}")


if __name__ == "__main__":
    main()
