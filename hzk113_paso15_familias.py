"""H_ZK_113 / Paso 15: frontera Weil exhaustiva, familia de octicas pares
y cociclo de signos.

A. Censo exhaustivo de cuadraticas plegadas g(Y)=Y^2+aY+c admisibles por
   la cota de Weil sobre F_5: 129 pares enteros; exactamente dos son C4,
   (a,c)=(5,5) y (-5,5), los dos testigos H1/H2 del Paso 14. Los cinco
   cuarticos Q1..Q5 del corpus son admisibles y caen en el censo.

B. Familia de octicas pares g(Y)=Y^4-sY^2+p (f(u)=u^2-su+p).
   En K_f=Q(sqrt(Delta)), Delta=s^2-4p no cuadrado, se calculan dos rangos:
     ru = rango de <[u1],[u2]> en K_f^x/(K_f^x)^2
     rv = rango de <[d1],[d2]> en K_f^x / (cuadrados * <u1,u2>),
   con d_i=u_i-20. Entonces |Gal(g)|=2^(1+ru), |V|=2^rv y
   |Gal(P8)|=2^(1+ru+rv). El tipo de Gal(g) es C2, V4, C4 o D4 segun ru y
   la clase de p. El colapso de V lo decide q=f(20)=p-20s+400:
   t_q=[q in <u1,u2>] equivale a [q] en <[p],[Delta]> en Q^x/Q^x2.
   Censo en |s|<=12, |p|<=25: 792 pares, exactamente 8 estratos.

C. Modelo exacto del cuerpo de escision L sobre K_f (clases independientes,
   raices en la base formal) y distribucion de Chebotarev de la accion de
   Gal(P8) sobre las 8 raices T. Validacion frente a factorizacion mod q
   para q<=1000 en un representante de cada estrato. El modelo captura el
   cociclo no partido: en (-12,8) se ve que D4/orden 8 tiene soporte
   {1^8,2^4,4^2} (sin 1^4*2^2), porque d1~u2 y d2~u1 en H.
"""

import math
from collections import Counter
from fractions import Fraction
from math import isqrt

import hzk113_paso10_final as P10
import hzk113_paso6_final as P6

P = 5


# ---------------------------------------------------------------------------
# Aritmetica exacta en K_f = Q(sqrt(D))
# ---------------------------------------------------------------------------
def frac_sqrt(q):
    if q < 0:
        return None
    if q == 0:
        return Fraction(0)
    rn, rd = isqrt(q.numerator), isqrt(q.denominator)
    if rn * rn == q.numerator and rd * rd == q.denominator:
        return Fraction(rn, rd)
    return None


def frac_square(q):
    return frac_sqrt(q) is not None


class KF:
    def __init__(self, D):
        self.D = D

    def add(self, x, y):
        return (x[0] + y[0], x[1] + y[1])

    def sub(self, x, y):
        return (x[0] - y[0], x[1] - y[1])

    def neg(self, x):
        return (-x[0], -x[1])

    def mul(self, x, y):
        return (x[0] * y[0] + self.D * x[1] * y[1],
                x[0] * y[1] + x[1] * y[0])

    def inv(self, x):
        A, B = x
        N = A * A - self.D * B * B
        return (A / N, -B / N)

    def tau(self, x):
        return (x[0], -x[1])

    def sqrt(self, x):
        A, B = x
        if B == 0:
            r = frac_sqrt(A)
            if r is not None:
                return (r, Fraction(0))
            r = frac_sqrt(A / self.D)
            if r is not None:
                return (Fraction(0), r)
            return None
        N = A * A - self.D * B * B
        n = frac_sqrt(N)
        if n is None:
            return None
        for sgn in (1, -1):
            r = sgn * n
            xx = (A + r) / 2
            yy = (A - r) / (2 * self.D)
            x0 = frac_sqrt(xx)
            y0 = frac_sqrt(yy)
            if x0 is not None and y0 is not None:
                if 2 * x0 * y0 != B:
                    y0 = -y0
                assert 2 * x0 * y0 == B
                return (x0, y0)
        return None


def mul_class(x, y):
    return P10.sqclass_signed(x * y)


def in_rational_span(q, p, delta):
    sp = P10.sqclass_signed(p)
    sd = P10.sqclass_signed(delta)
    sq = P10.sqclass_signed(q)
    return sq in {1, sp, sd, mul_class(sp, sd)}


# ---------------------------------------------------------------------------
# Seccion A: frontera Weil exhaustiva en d=2
# ---------------------------------------------------------------------------
def seccion_A():
    print("=" * 78)
    print("SECCION A - frontera Weil exhaustiva en d=2")
    print("=" * 78)
    lim = 2 * math.sqrt(5)
    adm = []
    for a in range(-9, 10):
        for c in range(-21, 22):
            delta = a * a - 4 * c
            if delta < 0:
                continue
            if abs(a) > 2 * lim + 1e-12:
                continue
            if c + 20 < lim * abs(a) - 1e-12:
                continue
            adm.append((a, c))
    assert len(adm) == 129
    print(f"cota Weil: |a| <= 2*2sqrt(5), c+20 >= 2sqrt(5)|a|, a^2-4c >= 0")
    print(f"pares enteros admisibles: {len(adm)}")

    tipos = Counter()
    tipos_irr = Counter()
    certificados = Counter()
    c4 = []
    for a, c in adm:
        law = P10.ley_dos_caracteres(a, c)
        f = [1, a, c + 10, 5 * a, 25]
        kind, val = P6.irreducible_factor_certificate(f)
        tipos[law["tipo"]] += 1
        certificados[(law["tipo"], kind)] += 1
        if kind is not None:
            tipos_irr[law["tipo"]] += 1
        if law["tipo"] == "C4":
            c4.append((a, c, law["delta"], law["N"], kind, val))
    print("tipos por ley de dos caracteres:", dict(tipos))
    print("con certificado de irreducibilidad:", dict(tipos_irr))
    print("certificado por tipo:", {f"{k[0]}/{k[1]}": v for k, v in sorted(
        certificados.items(), key=lambda kv: (str(kv[0][0]), str(kv[0][1])))})
    print("C4 admisibles:", c4)
    assert sorted(c4[i][:2] for i in range(len(c4))) == [(-5, 5), (5, 5)]
    assert len(c4) == 2 and all(x[4] is not None for x in c4)

    corpus = [
        ("Q1", (0, -6), "V4"),
        ("Q2", (-4, 2), "D4"),
        ("Q3", (0, -8), "V4"),
        ("Q4", (-1, -10), "D4"),
        ("Q5", (-2, -5), "D4"),
    ]
    print("\nCinco cuarticos del corpus P10 dentro del censo Weil:")
    for name, (a, c), esperado in corpus:
        assert (a, c) in adm
        law = P10.ley_dos_caracteres(a, c)
        assert law["tipo"] == esperado
        print(f"  {name}: (a,c)=({a:2d},{c:3d})  delta={law['delta']:2d} "
              f"N={law['N']:4d}  tipo={law['tipo']}")
    print("  => los 5 son admisibles; ninguno es C4.")
    print("Conclusion A: todo factor cuadratico plegado de Frobenius sobre F5")
    print("esta entre los 129 pares; el unico estrato C4 realizable es")
    print("(5,5),(-5,5), y esta realizado por H1,H2 del Paso 14.")


# ---------------------------------------------------------------------------
# Seccion B: ley de dos rangos de la familia de octicas pares
# ---------------------------------------------------------------------------
def kummer_data(s, p):
    Delta = s * s - 4 * p
    if Delta <= 0 or isqrt(Delta) ** 2 == Delta:
        return None
    K = KF(Delta)
    half = Fraction(1, 2)
    u1 = (Fraction(s) * half, half)
    u2 = (Fraction(s) * half, -half)
    d1 = K.sub(u1, (Fraction(20), Fraction(0)))
    d2 = K.sub(u2, (Fraction(20), Fraction(0)))
    q0 = p - 20 * s + 400
    if d1 == (0, 0) or d2 == (0, 0) or q0 == 0:
        return None

    u1sq = K.sqrt(u1) is not None
    u2sq = K.sqrt(u2) is not None
    pK = K.sqrt((Fraction(p), Fraction(0))) is not None
    assert u1sq == u2sq
    if u1sq:
        ru = 0
        gtype = "C2"
    elif pK:
        ru = 1
        sp = P10.sqclass_signed(p)
        sd = P10.sqclass_signed(Delta)
        if sp == 1:
            gtype = "V4"
        elif sp == sd:
            gtype = "C4"
        else:
            raise AssertionError((s, p, sp, sd))
    else:
        ru = 2
        gtype = "D4"

    def in_H(el):
        for a in (0, 1):
            for b in (0, 1):
                e = el
                if a:
                    e = K.mul(e, u1)
                if b:
                    e = K.mul(e, u2)
                if K.sqrt(e) is not None:
                    return True
        return False

    t1 = in_H(d1)
    t2 = in_H(d2)
    tq = in_H((Fraction(q0), Fraction(0)))
    assert t1 == t2
    assert not (t1 and not tq)
    rv = 2 if not tq else (1 if not t1 else 0)
    assert in_rational_span(q0, p, Delta) == tq
    return {
        "s": s, "p": p, "Delta": Delta, "ru": ru, "rv": rv,
        "gtype": gtype, "t": (t1, tq), "m": ru + rv,
        "Galg": 2 ** (1 + ru), "V": 2 ** rv, "total": 2 ** (1 + ru + rv),
        "q0": q0,
    }


def seccion_B():
    print("\n" + "=" * 78)
    print("SECCION B - familia de octicas pares g(Y)=Y^4-sY^2+p")
    print("=" * 78)
    print("g(Y)=f(Y^2), f(u)=u^2-su+p, Delta=s^2-4p no cuadrado, K_f=Q(sqrt(Delta))")
    print("u_i=(s+-sqrt(Delta))/2, d_i=u_i-20, q=f(20)=p-20s+400")
    print("ru = rango <[u1],[u2]> en K_f^x/cuadrados")
    print("rv = rango <[d1],[d2]> mod (cuadrados * <u1,u2>)")
    print("|Gal(g)|=2^(1+ru), |V|=2^rv, |Gal(P8)|=2^(1+ru+rv)")
    print()

    strata = Counter()
    reps = {}
    valid = 0
    for s in range(-12, 13):
        for p in range(-25, 26):
            a = kummer_data(s, p)
            if a is None:
                continue
            valid += 1
            key = (a["gtype"], a["ru"], a["rv"])
            strata[key] += 1
            reps.setdefault(key, (s, p))
    print(f"barrido |s|<=12, |p|<=25: {valid} pares validos")
    assert valid == 792
    assert len(strata) == 8
    print()
    print(f"{'estrato':>14s} {'ru':>2s} {'rv':>2s} {'|Gal(g)|':>8s} "
          f"{'|V|':>4s} {'|Gal(P8)|':>9s} {'cuenta':>7s} {'rep':>12s} {'t=(t1,tq)':>12s}")
    for key in sorted(strata, key=lambda k: (2 ** (1 + k[1] + k[2]),
                                              k[0], k[1], k[2])):
        gtype, ru, rv = key
        a = kummer_data(*reps[key])
        print(f"{gtype:>14s} {ru:2d} {rv:2d} {a['Galg']:8d} {a['V']:4d} "
              f"{a['total']:9d} {strata[key]:7d} "
              f"{str(reps[key]):>12s} {str(a['t']):>12s}")
    assert sum(strata.values()) == 792

    print("\nLey de los colapsos:")
    print("  ru=0: u1,u2 cuadrados en K_f (Gal(g)=C2)")
    print("  ru=1: p cuadrado en K_f; V4 si [p]=1 en Q^x/Q^x2, C4 si [p]=[Delta]")
    print("  ru=2: p no cuadrado en K_f (Gal(g)=D4)")
    print("  rv=2: q no en <[p],[Delta]>; rv=1: q en el subgrupo y d1 no en H;")
    print("  rv=0: d1 en H (y q en H). Criterio t_q con 0 discrepancias en 792.")
    print("\nMiembro conocido del Paso 14:")
    known = kummer_data(23, 107)
    print(f"  (s,p)=(23,107): Delta={known['Delta']} ru={known['ru']} rv={known['rv']} "
          f"tipo={known['gtype']} |V|={known['V']} |Gal(P8)|={known['total']}")
    assert known["gtype"] == "D4" and known["total"] == 32
    print("  => (23,107) cae en el estrato generico D4/rv=2 de orden 32.")


# ---------------------------------------------------------------------------
# Seccion C: modelo exacto de Gal(P8) y Chebotarev
# ---------------------------------------------------------------------------
def mul_basis(a, b, m, fac, K):
    ov = a & b
    coef = (Fraction(1), Fraction(0))
    for k in range(m):
        if (ov >> k) & 1:
            coef = K.mul(coef, fac[k])
    return coef, a ^ b


class Model:
    def __init__(self, s, p):
        self.s = s
        self.p = p
        self.D = s * s - 4 * p
        self.K = KF(self.D)
        K = self.K
        self.u1 = (Fraction(s, 2), Fraction(1, 2))
        self.u2 = (Fraction(s, 2), Fraction(-1, 2))
        self.d1 = K.sub(self.u1, (Fraction(20), Fraction(0)))
        self.d2 = K.sub(self.u2, (Fraction(20), Fraction(0)))
        self.gens = [self.u1, self.u2, self.d1, self.d2]
        self.fac = []
        self.g_bits = []
        self.g_coef = []
        for alpha in self.gens:
            found = None
            for bits in range(1 << len(self.fac)):
                prod = (Fraction(1), Fraction(0))
                for k in range(len(self.fac)):
                    if (bits >> k) & 1:
                        prod = K.mul(prod, self.fac[k])
                q = K.mul(alpha, prod)
                t = K.sqrt(q)
                if t is not None:
                    coef = K.mul(t, K.inv(prod))
                    found = (bits, coef)
                    break
            if found is None:
                bits = 1 << len(self.fac)
                self.fac.append(alpha)
                self.g_coef.append((Fraction(1), Fraction(0)))
                self.g_bits.append(bits)
            else:
                bits, coef = found
                self.g_bits.append(bits)
                self.g_coef.append(coef)
        self.m = len(self.fac)
        self.N = 1 << self.m

        self.roots = []
        self.root_index = {}
        for i in (0, 1):
            uidx = i
            didx = 2 + i
            for eps in (1, -1):
                for eta in (1, -1):
                    arr = [[Fraction(0), Fraction(0)] for _ in range(self.N)]
                    for which, sgn in ((uidx, eps), (didx, eta)):
                        bits = self.g_bits[which]
                        coef = self.g_coef[which]
                        arr[bits][0] += sgn * coef[0] / 2
                        arr[bits][1] += sgn * coef[1] / 2
                    v = tuple((a, b) for a, b in arr)
                    if v in self.root_index:
                        raise AssertionError("raices repetidas en el modelo")
                    self.root_index[v] = len(self.roots)
                    self.roots.append(v)

        self.tau_basis = []
        for beta in self.fac:
            tb = K.tau(beta)
            found = None
            for bits in range(1 << self.m):
                prod = (Fraction(1), Fraction(0))
                for k in range(self.m):
                    if (bits >> k) & 1:
                        prod = K.mul(prod, self.fac[k])
                q = K.mul(tb, prod)
                t = K.sqrt(q)
                if t is not None:
                    coef = K.mul(t, K.inv(prod))
                    found = (bits, coef)
                    break
            assert found is not None
            self.tau_basis.append(found)

        one = [(Fraction(0), Fraction(0))] * self.N
        one[0] = (Fraction(1), Fraction(0))
        self.tauM = [one]
        for v in range(1, self.N):
            arr = one[:]
            for k in range(self.m):
                if (v >> k) & 1:
                    bits, coef = self.tau_basis[k]
                    new = [(Fraction(0), Fraction(0))] * self.N
                    for idx, c in enumerate(arr):
                        if c == (Fraction(0), Fraction(0)):
                            continue
                        pb, pidx = mul_basis(idx, bits, self.m, self.fac, K)
                        val = K.mul(K.mul(c, coef), pb)
                        new[pidx] = K.add(new[pidx], val)
                    arr = new
            self.tauM.append(arr)

    def sign_root(self, root_idx, signbits):
        r = self.roots[root_idx]
        out = []
        for v, c in enumerate(r):
            if bin(v & signbits).count("1") & 1:
                out.append((-c[0], -c[1]))
            else:
                out.append(c)
        return tuple(out)

    def tau_root_vec(self, vec):
        K = self.K
        out = [(Fraction(0), Fraction(0))] * self.N
        for vi, c in enumerate(vec):
            if c == (Fraction(0), Fraction(0)):
                continue
            tc = K.tau(c)
            tm = self.tauM[vi]
            for j, cc in enumerate(tm):
                if cc == (Fraction(0), Fraction(0)):
                    continue
                out[j] = K.add(out[j], K.mul(tc, cc))
        return tuple(out)

    def group_perms(self):
        perms = []
        for e in (0, 1):
            for sgn in range(self.N):
                perm = []
                ok = True
                for ri in range(8):
                    v = self.sign_root(ri, sgn)
                    if e:
                        v = self.tau_root_vec(v)
                    j = self.root_index.get(v)
                    if j is None:
                        ok = False
                        break
                    perm.append(j)
                if ok:
                    perms.append(tuple(perm))
        return perms


def permutation_type(perm):
    seen = [False] * len(perm)
    parts = []
    for i in range(len(perm)):
        if seen[i]:
            continue
        l = 0
        j = i
        while not seen[j]:
            seen[j] = True
            j = perm[j]
            l += 1
        parts.append(l)
    return tuple(sorted(parts, reverse=True))


def label_parts(parts):
    c = Counter(parts)
    return "*".join(f"{k}^{v}" if v > 1 else str(k)
                    for k, v in sorted(c.items(), reverse=True))


def P8_poly(s, p):
    return [625, 0, 500 - 25 * s, 0, 150 - 10 * s + p, 0, 20 - s, 0, 1]


def seccion_C():
    print("\n" + "=" * 78)
    print("SECCION C - modelo exacto de Gal(P8) y validacion Chebotarev")
    print("=" * 78)
    print("L=K_f(sqrt(u1),sqrt(u2),sqrt(d1),sqrt(d2)) = K_f(sqrt(beta_k))")
    print("con m=largo de base independiente; |Gal(L/Q)|=2^(1+m)")
    print()

    reps = {
        ("C2", 2): (3, 1),
        ("C4", 0): (-10, 5),
        ("V4", 1): (11, 16),
        ("C4", 2): (-12, 18),
        ("V4", 2): (-12, 1),
        ("D4", 0): (-12, 8),
        ("D4", 1): (-12, -15),
        ("D4", 2): (23, 107),
    }
    primes = P6.primes_upto(1000)
    supports = {}
    for key, (s, p) in sorted(reps.items()):
        M = Model(s, p)
        perms = set(M.group_perms())
        assert len(perms) == 2 ** (1 + M.m)
        pred = Counter(permutation_type(pp) for pp in perms)
        npred = len(perms)
        obs = Counter()
        tot = 0
        for q in primes:
            degs = P6.factor_degrees_mod(P8_poly(s, p), q)
            if degs is None:
                continue
            tot += 1
            obs[label_parts(tuple(sorted(degs, reverse=True)))] += 1
        predl = {label_parts(k): v for k, v in pred.items()}
        assert set(predl) == set(obs)
        supports[key] = set(predl)
        chi = 0.0
        for k in set(predl) | set(obs):
            exp = tot * predl.get(k, 0) / npred
            if exp > 0:
                chi += (obs.get(k, 0) - exp) ** 2 / exp
            elif obs.get(k, 0) > 0:
                chi += 1e9
        print(f"estrato {str(key):>10s} rep=({s},{p}) m={M.m} |Gal|={npred}")
        print("  pred:", {k: round(v / npred, 4) for k, v in sorted(predl.items())})
        print("  obs :", {k: round(v / tot, 4) for k, v in sorted(obs.items())},
              f"(n={tot}, chi2={chi:.2f})")
        assert chi < 20.0

    print("\nColision de soporte:")
    print("  C4/rv=0 y D4/rv=0 comparten soporte {1^8, 2^4, 4^2}:")
    assert supports[("C4", 0)] == supports[("D4", 0)] == {"1^8", "2^4", "4^2"}
    print("  C4/rv=0: frec {1^8:1/4, 2^4:1/4, 4^2:1/2}, orden 4")
    print("  D4/rv=0: frec {1^8:1/8, 2^4:5/8, 4^2:1/4}, orden 8")
    print("  => el soporte no separa; la frecuencia y el orden si.")

    print("\nCociclo de signos en (-12,8) [D4, rv=0]:")
    M8 = Model(-12, 8)
    K = M8.K
    names = ["u1", "u2", "d1", "d2"]
    rels = {}
    for idx in (2, 3):
        for a in (0, 1):
            for b in (0, 1):
                prod = (Fraction(1), Fraction(0))
                if a:
                    prod = K.mul(prod, M8.u1)
                if b:
                    prod = K.mul(prod, M8.u2)
                t = K.sqrt(K.mul(M8.gens[idx], prod))
                if t is not None and (a, b) not in rels.get(idx, []):
                    rels.setdefault(idx, []).append((a, b))
    print("  d1 en H con (u1^a u2^b):", rels.get(2))
    print("  d2 en H con (u1^a u2^b):", rels.get(3))
    print("  => d1~u2 y d2~u1 (bits 10 y 01): la transposicion 1^2*2 de Gal(g)")
    print("  levanta como 2^4 en P8, no como 1^4*2^2 del modelo partido.")


# ---------------------------------------------------------------------------
# Seccion D: sintesis
# ---------------------------------------------------------------------------
def seccion_D():
    print("\n" + "=" * 78)
    print("RESUMEN PASO 15")
    print("=" * 78)
    print("1. Weil d=2 exhaustivo: 129 pares admisibles; solo (5,5),(-5,5)")
    print("   son C4 (ambos irreducibles mod 2); H1/H2 agotan el estrato.")
    print("   Los cinco cuarticos Q1..Q5 del corpus estan en el censo.")
    print("2. Familia de octicas pares: 8 estratos en 792 pares;")
    print("   |Gal(g)|=2^(1+ru), |V|=2^rv, |Gal(P8)|=2^(1+ru+rv).")
    print("   El tipo C4/V4/D4 se separa por ru y [p]; C2 es ru=0.")
    print("3. t_q=[q in H] <=> [q] en <[p],[Delta]> en Q^x/Q^x2 (0 fallos).")
    print("4. Modelo exacto de L da Chebotarev validado en los 8 representantes.")
    print("   C4/rv=0 y D4/rv=0 comparten soporte {1^8,2^4,4^2}: frecuencia")
    print("   y orden los separan.")
    print("5. El cociclo de signos (d1~u2, d2~u1) en (-12,8) explica que")
    print("   la transposicion de Gal(g) de 1^2*2 suba como 2^4 y no 1^4*2^2.")
    print("\nPASO 15 COMPLETO.")


if __name__ == "__main__":
    seccion_A()
    seccion_B()
    seccion_C()
    seccion_D()
