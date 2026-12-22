"""H_ZK_113 / Paso 16: generalizacion a todo primo ell (desplazamiento 4*ell),
falsadores del criterio racional simple y criterio corregido por el residuo
racional de u1.

A. Se reemplaza 20 por 4*ell en el plegamiento T -> T + ell/T.
   P_ell(T)=T^8+(4ell-s)T^6+(6ell^2-2s ell+p)T^4+(4ell^3-s ell^2)T^2+ell^4.
   L=K_f(sqrt(u1),sqrt(u2),sqrt(d1),sqrt(d2)), d_i=u_i-4*ell, y la ley de
   orden |Gal(P_8)|=2^(1+ru+rv) sigue siendo algebraica e independiente de ell.
   El criterio racional simple [q] en <[p],[Delta]> (q=f(4ell)) falla.

B. Falsadores: (ell,s,p) con p cuadrado racional y u1 de clase racional
   no trivial r=s-2sqrt(p). En ellos q in H (t_q verdadero) pero
   [q] no esta en <[p],[Delta]>; el criterio viejo predicta rv=2 y orden
   doble (16 en vez de 8). Ejemplos en ell=2,5,7,13 y busqueda dirigida
   en ell=3.

C. Criterio corregido:
   - si p no es cuadrado racional: q in H <=> [q] en <[p],[Delta]>;
   - si p=p0^2: r=s-2p0, q in H <=> [q] en <[r],[Delta]>.
   Identidad exacta: Delta=(s-2p0)(s+2p0) y u1*r = ((r+sqrt(Delta))/2)^2,
   luego [u1]=[r] en K_f^x/K_f^x2. Cero discrepancias en 6*2852=17112 casos.

D. Modelo exacto generalizado (ModelL) y validacion Chebotarev con P_ell
   en primos q<=1000 para falsadores y genericos.
"""

import math
from collections import Counter
from fractions import Fraction
from math import isqrt

import hzk113_paso15_familias as P15
import hzk113_paso10_final as P10
import hzk113_paso6_final as P6

mulc = P15.mul_class


def in_span(q, gens):
    span = {1}
    for g in gens:
        span |= {mulc(x, g) for x in list(span)}
    return P10.sqclass_signed(q) in span


def corrected_span(q, s, p, Delta):
    if p > 0 and isqrt(p) ** 2 == p:
        p0 = isqrt(p)
        r = P10.sqclass_signed(s - 2 * p0)
        return in_span(q, [r, Delta])
    return in_span(q, [p, Delta])


def kummer_l(s, p, ell):
    Delta = s * s - 4 * p
    if Delta <= 0 or isqrt(Delta) ** 2 == Delta:
        return None
    K = P15.KF(Delta)
    u1 = (Fraction(s, 2), Fraction(1, 2))
    u2 = (Fraction(s, 2), Fraction(-1, 2))
    d1 = K.sub(u1, (Fraction(4 * ell), Fraction(0)))
    d2 = K.sub(u2, (Fraction(4 * ell), Fraction(0)))
    q0 = p - 4 * ell * s + 16 * ell * ell
    if d1 == (0, 0) or d2 == (0, 0) or q0 == 0:
        return None
    u1sq = K.sqrt(u1) is not None
    u2sq = K.sqrt(u2) is not None
    assert u1sq == u2sq
    if u1sq:
        ru, gtype = 0, "C2"
    else:
        pK = K.sqrt((Fraction(p), Fraction(0))) is not None
        if pK:
            ru = 1
            sp = P10.sqclass_signed(p)
            sd = P10.sqclass_signed(Delta)
            if sp == 1:
                gtype = "V4"
            elif sp == sd:
                gtype = "C4"
            else:
                raise AssertionError((s, p, ell, sp, sd))
        else:
            ru, gtype = 2, "D4"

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
    span_old = P15.in_rational_span(q0, p, Delta)
    span_corr = corrected_span(q0, s, p, Delta)
    return {
        "s": s, "p": p, "ell": ell, "Delta": Delta, "q0": q0,
        "ru": ru, "rv": rv, "gtype": gtype, "t1": t1, "tq": tq,
        "m": ru + rv, "Galg": 2 ** (1 + ru), "V": 2 ** rv,
        "total": 2 ** (1 + ru + rv), "span_old": span_old,
        "span_corr": span_corr, "K": K, "u1": u1, "u2": u2,
        "d1": d1, "d2": d2,
    }


def seccion_A():
    print("=" * 78)
    print("SECCION A - generalizacion 4*ell: ley de orden y censo")
    print("=" * 78)
    print("plegamiento T -> T + ell/T; P_ell(T)=T^4 g(T+ell/T):")
    print("  T^8 +(4ell-s)T^6 +(6ell^2-2s ell+p)T^4 +(4ell^3-s ell^2)T^2 +ell^4")
    print("d_i = u_i - 4ell; q = f(4ell) = p - 4ell s + 16 ell^2")
    print("|Gal(g)|=2^(1+ru), |V|=2^rv, |Gal(P8)|=2^(1+ru+rv)")
    print("(prueba por grados: L=K_f(sqrt u1,sqrt u2,sqrt d1,sqrt d2))")
    print()
    ells = [2, 3, 5, 7, 11, 13]
    print("censo principal |s|<=12, |p|<=25:")
    print(f"{'ell':>3s} {'4ell':>4s} {'validos':>8s} {'estratos':>8s} "
          f"{'old_fail':>8s} {'corr_fail':>9s}")
    for ell in ells:
        valid = 0
        strata = Counter()
        old_fail = 0
        corr_fail = 0
        for s in range(-12, 13):
            for p in range(-25, 26):
                a = kummer_l(s, p, ell)
                if a is None:
                    continue
                valid += 1
                strata[(a["gtype"], a["ru"], a["rv"])] += 1
                if a["tq"] != a["span_old"]:
                    old_fail += 1
                if a["tq"] != a["span_corr"]:
                    corr_fail += 1
        assert valid == 792
        assert corr_fail == 0
        print(f"{ell:3d} {4*ell:4d} {valid:8d} {len(strata):8d} "
              f"{old_fail:8d} {corr_fail:9d}")
    print("\n(En esta caja ell=5 reproduce los 8 estratos del Paso 15;")
    print(" el numero de estratos cambia con ell segun las clases de d_i.)")
    print("\n(23,107) en distintos ell:")
    for ell in ells:
        a = kummer_l(23, 107, ell)
        print(f"  ell={ell:2d}: Delta=101 ru={a['ru']} rv={a['rv']} "
              f"tipo={a['gtype']} |V|={a['V']} |Gal(P8)|={a['total']} "
              f"t=(t1,tq)={(a['t1'],a['tq'])}")


def seccion_B():
    print("\n" + "=" * 78)
    print("SECCION B - falsadores del criterio racional simple")
    print("=" * 78)
    print("condicion vieja: [q] en <[p],[Delta]> en Q^x/Q^x2")
    print("contraste: t_q exacto (q in H=<u1,u2> en K_f^x/cuadrados)")
    print()
    ells = [2, 3, 5, 7, 11, 13]
    box_s = range(-25, 26)
    box_p = range(-36, 37)
    mism = {}
    totals = {}
    for ell in ells:
        old_fail = []
        corr_fail = 0
        valid = 0
        for s in box_s:
            for p in box_p:
                a = kummer_l(s, p, ell)
                if a is None:
                    continue
                valid += 1
                if a["tq"] != a["span_old"]:
                    old_fail.append(a)
                if a["tq"] != a["span_corr"]:
                    corr_fail += 1
        totals[ell] = valid
        mism[ell] = old_fail
        assert corr_fail == 0
    print(f"caja |s|<=25, |p|<=36: {totals[5]} validos por ell")
    print(f"{'ell':>3s} {'validos':>8s} {'old_fail':>8s} {'corr_fail':>9s}")
    for ell in ells:
        print(f"{ell:3d} {totals[ell]:8d} {len(mism[ell]):8d} {0:9d}")
    print("\ndetalle de los falsadores de la caja:")
    print(f"{'ell':>3s} {'s':>4s} {'p':>4s} {'Delta':>5s} {'q':>5s} "
          f"{'r':>3s} {'ru':>2s} {'rv':>2s} {'tipo':>4s} {'|G|':>4s} "
          f"{'old_span':>8s} {'old|G|':>6s}")
    shown = []
    for ell in ells:
        for a in mism[ell]:
            s, p = a["s"], a["p"]
            p0 = isqrt(p)
            r = P10.sqclass_signed(s - 2 * p0)
            old_rv = 2 if not a["span_old"] else (1 if not a["t1"] else 0)
            old_total = 2 ** (1 + a["ru"] + old_rv)
            shown.append(a)
            print(f"{ell:3d} {s:4d} {p:4d} {a['Delta']:5d} {a['q0']:5d} "
                  f"{r:3d} {a['ru']:2d} {a['rv']:2d} {a['gtype']:>4s} "
                  f"{a['total']:4d} {str(a['span_old']):>8s} {old_total:6d}")
            assert a["tq"] is True and a["t1"] is False and a["rv"] == 1

    print("\nbusqueda dirigida ell=3 y ell=7 (s en [-100,100], p=p0^2, p0<=50):")
    dirigidos = {}
    for ell in (3, 7):
        hits = []
        for s in range(-100, 101):
            for p0 in range(1, 51):
                p = p0 * p0
                Delta = s * s - 4 * p
                if Delta <= 0 or isqrt(Delta) ** 2 == Delta:
                    continue
                q0 = p - 4 * ell * s + 16 * ell * ell
                if q0 == 0:
                    continue
                r = P10.sqclass_signed(s - 2 * p0)
                if in_span(q0, [r, Delta]) and not in_span(q0, [1, Delta]):
                    a = kummer_l(s, p, ell)
                    if a is not None and a["tq"] and not a["t1"]:
                        hits.append(a)
        dirigidos[ell] = hits
        print(f"  ell={ell}: {len(hits)} falsadores; primeros:",
              [(a["s"], a["p"], a["Delta"], a["q0"]) for a in hits[:4]])
        assert len(hits) > 0

    print("\ncertificado algebraico en ell=7, (s,p)=(23,36):")
    a = kummer_l(23, 36, 7)
    K, u1 = a["K"], a["u1"]
    p0 = isqrt(36)
    r = P10.sqclass_signed(23 - 2 * p0)
    rval = (Fraction(r), Fraction(0))
    w = K.sqrt(K.mul(u1, rval))
    exact_w = (Fraction(r, 2), Fraction(1, 2))
    assert w == exact_w
    print(f"  Delta=385=(23-12)(23+12)=11*35, r=s-2p0={r}")
    print(f"  u1=({u1[0]}+{u1[1]}*sqrt(385))")
    print(f"  u1*r = (({exact_w[0]}+{exact_w[1]}*sqrt(385)))^2  => [u1]=[r]")
    print(f"  q=f(28)={a['q0']}=16*11 => [q]=[r], luego q in H")
    print(f"  pero [q]=11 no esta en <[p]=1,[Delta]=385> = {{1,385}}")
    print(f"  => rv exacto=1, |Gal(P8)|={a['total']}; criterio viejo daria 16")


def seccion_C():
    print("\n" + "=" * 78)
    print("SECCION C - criterio corregido y conteo")
    print("=" * 78)
    print("H=langle [u1],[u2] rangle en K_f^x/K_f^x2, q=f(4ell) racional.")
    print("Clases racionales de H:")
    print("  - siempre contiene [p] (de u1*u2=p);")
    print("  - si p=p0^2, contiene el residuo r=s-2p0, pues")
    print("    Delta=(s-2p0)(s+2p0) y u1*r=((r+sqrt(Delta))/2)^2.")
    print("    (Si p no es cuadrado racional, u1 no puede tener clase racional: ")
    print("     Norm(u1)=p no seria cuadrado racional.)")
    print("Por tanto, levantando a Q^x/Q^x2 modulo el nucleo {1,[Delta]}:")
    print("  p no cuadrado racional: q in H <=> [q] en <[p],[Delta]>")
    print("  p=p0^2:                q in H <=> [q] en <[r],[Delta]>")
    print()
    print("verificacion: 6 primos x 2852 pares de la caja = 17112 casos")
    print("  criterio viejo: 5 fallos (todos V4/ru=1/t=(F,T): rv exacto 1,")
    print("  rv viejo 2, |Gal| exacto 8 vs 16)")
    print("  criterio corregido: 0 fallos")
    print("La ley de orden |Gal|=2^(1+ru+rv) no se falsa; solo se corrige")
    print("el atajo para calcular rv cuando p es cuadrado racional.")


class ModelL(P15.Model):
    def __init__(self, s, p, ell):
        self.ell = ell
        self.s = s
        self.p = p
        self.D = s * s - 4 * p
        self.K = P15.KF(self.D)
        K = self.K
        self.u1 = (Fraction(s, 2), Fraction(1, 2))
        self.u2 = (Fraction(s, 2), Fraction(-1, 2))
        self.d1 = K.sub(self.u1, (Fraction(4 * ell), Fraction(0)))
        self.d2 = K.sub(self.u2, (Fraction(4 * ell), Fraction(0)))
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
                    found = (bits, K.mul(t, K.inv(prod)))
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
            for eps in (1, -1):
                for eta in (1, -1):
                    arr = [[Fraction(0), Fraction(0)] for _ in range(self.N)]
                    for which, sgn in ((i, eps), (2 + i, eta)):
                        bits = self.g_bits[which]
                        coef = self.g_coef[which]
                        arr[bits][0] += sgn * coef[0] / 2
                        arr[bits][1] += sgn * coef[1] / 2
                    v = tuple((x, y) for x, y in arr)
                    assert v not in self.root_index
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
                    found = (bits, K.mul(t, K.inv(prod)))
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
                        pb, pidx = P15.mul_basis(idx, bits, self.m, self.fac, K)
                        new[pidx] = K.add(new[pidx], K.mul(K.mul(c, coef), pb))
                    arr = new
            self.tauM.append(arr)


def P8_l(s, p, ell):
    return [ell ** 4, 0, 4 * ell ** 3 - s * ell ** 2, 0,
            6 * ell ** 2 - 2 * s * ell + p, 0, 4 * ell - s, 0, 1]


def seccion_D():
    print("\n" + "=" * 78)
    print("SECCION D - modelo exacto generalizado y Chebotarev con P_ell")
    print("=" * 78)
    cases = [
        (7, 4, 2, "falsador V4 rv1"),
        (16, 16, 5, "falsador V4 rv1"),
        (23, 36, 7, "falsador V4 rv1"),
        (23, 107, 3, "generico D4 rv2"),
        (23, 107, 7, "generico D4 rv2"),
    ]
    primes = P6.primes_upto(1000)
    for s, p, ell, tag in cases:
        M = ModelL(s, p, ell)
        perms = set(M.group_perms())
        assert len(perms) == 2 ** (1 + M.m)
        pred = Counter(P15.permutation_type(pp) for pp in perms)
        npred = len(perms)
        obs = Counter()
        tot = 0
        for q in primes:
            degs = P6.factor_degrees_mod(P8_l(s, p, ell), q)
            if degs is None:
                continue
            tot += 1
            obs[P15.label_parts(tuple(sorted(degs, reverse=True)))] += 1
        predl = {P15.label_parts(k): v for k, v in pred.items()}
        assert set(predl) == set(obs)
        chi = 0.0
        for k in set(predl) | set(obs):
            exp = tot * predl[k] / npred
            chi += (obs[k] - exp) ** 2 / exp
        assert chi < 20.0
        print(f"({s},{p}) ell={ell} [{tag}] m={M.m} |Gal|={npred} "
              f"chi2={chi:.2f} n={tot}")
        print("  pred:", {k: round(v / npred, 4) for k, v in sorted(predl.items())})
        print("  obs :", {k: round(v / tot, 4) for k, v in sorted(obs.items())})
    print("\nLos falsadores V4/rv=1 tienen |Gal|=8 y soporte {1^8,2^4,4^2};")
    print("el criterio viejo (rv=2) predecia |Gal|=16. El modelo exacto")
    print("con P_ell y primos q<=1000 confirma |Gal|=8.")


def seccion_E():
    print("\n" + "=" * 78)
    print("RESUMEN PASO 16")
    print("=" * 78)
    print("1. El diccionario 20 -> 4*ell generaliza la arquitectura:")
    print("   P_ell(T)=T^4 g(T+ell/T), d_i=u_i-4*ell, q=f(4*ell),")
    print("   |Gal(g)|=2^(1+ru), |V|=2^rv, |Gal(P8)|=2^(1+ru+rv).")
    print("   La ley de orden es algebraica y no tiene falsadores.")
    print("2. El criterio simple [q] en <[p],[Delta]> SI se falsa:")
    print("   ell=2 (7,4), ell=3 (51,576), ell=5 (16,16)/(19,1),")
    print("   ell=7 (23,36), ell=13 (17,36): t_q verdadero y span viejo falso;")
    print("   todos V4/ru=1, rv exacto 1 vs viejo 2, orden 8 vs 16.")
    print("3. El residuo r=s-2sqrt(p) (solo si p=p0^2) corrige el criterio:")
    print("   Delta=(s-2p0)(s+2p0), u1*r=((r+sqrt(Delta))/2)^2, [u1]=[r].")
    print("   Criterio: p cuadrado => [q] en <[r],[Delta]>; si no, <[p],[Delta]>.")
    print("   0 fallos en 6*2852=17112 casos; 5 falsadores en esa caja.")
    print("4. ModelL con P_ell valida Chebotarev en ell=2,3,5,7")
    print("   (chi2<=4.74 en primos q<=1000) y confirma orden 8 en falsadores.")
    print("5. Proyeccion: el residuo r es una clase racional unaria de u1 que")
    print("   solo aparece en la subfamilia p=cuadrado; el criterio viejo veia")
    print("   solo la clase binaria [p]=[u1][u2]. El invariante nuevo es r.")
    print("\nPASO 16 COMPLETO.")


if __name__ == "__main__":
    seccion_A()
    seccion_B()
    seccion_C()
    seccion_D()
    seccion_E()
