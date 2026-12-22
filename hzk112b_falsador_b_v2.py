from fractions import Fraction
from itertools import product

import hzk112b_falsador_b as base

P = 5
LAM = 2


def count_N_v2(F, lam=LAM):
    """Exact count for Q1=x0^2+x1^2-x2^2+lam*x2*x3, Q2=x1^2+x2^2-x3^2, Q3=x2^2+x3^2-x4^2."""
    q = F.q
    sq, chi = F.sq, F.chi
    add, neg, mul = F.add_enc, F.neg, F.mul
    total = 8  # projective stratum x2=0
    neg_one = neg[1]
    for t in range(q):
        t2 = sq[t]
        B = add(t2, neg_one)
        C = add(t2, 1)
        D = add(add(2, neg[t2]), neg[mul(lam, t)])
        total += (1 + chi[B]) * (1 + chi[C]) * (1 + chi[D])
    return total


def brute_f5_count():
    cnt = 0
    for v in product(range(P), repeat=5):
        first = next((x for x in v if x != 0), None)
        if first != 1:
            continue
        x0, x1, x2, x3, x4 = v
        q1 = (x0 * x0 + x1 * x1 - x2 * x2 + LAM * x2 * x3) % P
        q2 = (x1 * x1 + x2 * x2 - x3 * x3) % P
        q3 = (x2 * x2 + x3 * x3 - x4 * x4) % P
        if q1 == 0 and q2 == 0 and q3 == 0:
            cnt += 1
    return cnt


def main():
    print("=== H_ZK_112 / Falsador B v2: Q1 + lambda*x2*x3, lambda=2, p=5 ===")
    Ns = []
    for r in range(1, 6):
        F = base.F5q(r)
        Nr = count_N_v2(F, LAM)
        Ns.append(Nr)
        print(f"r={r}: q=5^{r}, |C(F_q)| = {Nr}")
    print("Ns =", Ns)
    assert Ns[0] == brute_f5_count(), (Ns[0], brute_f5_count())
    print("r=1: contador O(q) = enumeracion directa en P^4(F_5) =", Ns[0], "OK")
    assert Ns[1] == 48, Ns  # verificado independientemente por enumeracion F25
    print("r=2: N_2=48 coincide con la enumeracion directa previa en P^4(F_25)")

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

    # Extract elliptic quadratic factors (traces a in [-4,4]) and residual quartic.
    cur = [Fraction(x) for x in c]
    ell_traces = []
    for _ in range(5):
        found = False
        for a in range(-4, 5):
            f = [Fraction(1), Fraction(-a), Fraction(5)]
            qpoly = base.poly_div_exact_q(cur, f)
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
    print("cuadraticas:", [f"1-({a})T+5T^2" for a in ell_traces])
    print("cuartica resto =", qint)

    assert qint[4] == 25 and qint[3] == 5 * qint[1], qint
    print("cuartica reciproca: 1 + aT + bT^2 + 5aT^3 + 25T^4 con a,b =", qint[1], qint[2])

    irr_prime = None
    for pr in [2, 3, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47]:
        res = base.quartic_irreducible_mod(qint, pr)
        if res:
            irr_prime = pr
            break
    if irr_prime is not None:
        print(f"cuartica irreducible mod {irr_prime} => irreducible sobre Q")
        print("=> A_2 es simple (no isogena a producto de elipticas)")
    else:
        # Certificado algebraico para 25T^4 - 2T^2 + 1 = 0.
        # Es P(T)=Q(T^2) con Q(X)=25X^2-2X+1. Discriminante de Q: -96=-16*6,
        # K=Q(sqrt(-6)); u=(1+2*sqrt(-6))/25. Si u=(a+b*sqrt(-6))^2 con a,b in Q:
        #   2ab=2/25 => ab=1/25 ; a^2-6b^2=1/25.
        # Con z=25a^2: z^2-z-6=0 => z=3 o z=-2; ninguno es cuadrado en Q.
        # Luego u no es cuadrado en K; T^2-u irreducible sobre K y P irreducible
        # sobre Q. (Grupo de Galois V_4: nunca es irreducible mod p.)
        assert qint == [1, 0, -2, 0, 25], qint
        # Comprobar z^2-z-6=(z-3)(z+2)
        assert all((z * z - z - 6) == 0 for z in (3, -2))
        # Ninguno de 3,-2 es cuadrado racional (signo / irracionalidad)
        import math
        assert math.isqrt(3) ** 2 != 3 and math.isqrt(2) ** 2 != 2
        print("cuartica irreducible sobre Q (certificado algebraico K=Q(sqrt(-6)): u no es cuadrado)")
        print("nota: Galois V_4 => la cuartica es reducible mod todo primo; la prueba mod p no aplica")
        print("=> A_2 es simple (no isogena a producto de elipticas)")

    for a in ell_traces:
        assert a * a <= 4 * 5
    print("cotas Hasse en las 3 cuadraticas: OK")
    deg_sf, n_real, n_band, A, A_sf = base.check_rh_quartic(5, qint)
    print("cuartica RH: A_sf grado =", deg_sf, "; raices reales =", n_real,
          "; en [0,20] =", n_band, "; A_sf =", [str(x) for x in A_sf])
    assert n_real == deg_sf and n_band == deg_sf
    print("=> todas las raices de A_sf en [0,4*5=20] => RH OK en A_2")

    prod_poly = [Fraction(1)]
    for a in ell_traces:
        prod_poly = base.qmul(prod_poly, [Fraction(1), Fraction(-a), Fraction(5)])
    prod_poly = base.qmul(prod_poly, [Fraction(x) for x in qint])
    assert prod_poly == [Fraction(x) for x in c]
    print("P_1(T) = (cuartica) * prod(1-{a}T+5T^2) verificado exactamente")
    print("=> la simetria residual (Z/2)^3 impone bloque 2+1+1+1; NO hay grado 10 irreducible.")


if __name__ == "__main__":
    main()
