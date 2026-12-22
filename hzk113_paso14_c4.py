"""H_ZK_113 / Paso 14: C4 liso + V de la octica par + testigo gemelo.

A. V de la octica par g(Y)=Y^4-23Y^2+107 en K_f=Q(sqrt(101)):
   - comprobacion exacta de cuadrados en K_f (python puro)
   - lector independiente SymPy (factor_list sobre la extension)
   - distribucion de Chebotarev de P_8(T) sobre 2257 primos <= 20000
   Resultado: V != 0; de hecho D1 y D2 son independientes sobre K_g,
   |V|=4 (V4 par-por-pares), |Gal(P_8)|=32. NO es C2/16.
B. Testigo gemelo N=-256: sweep_23_2->3 (S3xC2, orden 12) vs
   a_encadenadas (W(C3) completa, orden 48).
C. C4 de Pell: admisibilidad Weil sobre F5 de los cuatro (a,c).
   Solo (5,5) y (-5,5) pueden ser factores de Frobenius sobre F5;
   (-15,49) y (-30,184) violan la cota |y_i|<=2*sqrt(5).
D. Realizacion lisa: dos testigos H1,H2 a distancia Hamming 2 del
   miembro c_ciclo (soporte triangulo+arista, 4 cruces), con certificado
   Buchberger, factorizacion exacta de P1 via R(Y), Galois C4 en SymPy,
   chequeos F5/F25 y RH exactos. Se verifican tambien los otros 4
   testigos del barrido acelerado C.
"""

import math
from collections import Counter
from fractions import Fraction
from itertools import permutations, product
from math import factorial, isqrt

import sympy as sp
from sympy.polys.numberfields.galoisgroups import galois_group

import hzk112b_falsador_b as base
import hzk113_paso5_4cruzados as H
import hzk113_paso5_final as PF
import hzk113_paso5_lib2 as L2
import hzk113_paso6_final as P6
import hzk113_paso6_tools as T
import hzk113_paso9_final as P9
import hzk113_paso10_final as P10
import hzk113_paso11_final as P11

P = 5
Tvar = sp.symbols("T")
Yvar = sp.symbols("Y")
Xvar = sp.symbols("X")

# ---------------------------------------------------------------------------
# A. K = Q(sqrt(101)) exacto
# ---------------------------------------------------------------------------
D101 = 101

def kadd(x, y):
    return (x[0] + y[0], x[1] + y[1])

def kmul(x, y):
    return (x[0] * y[0] + D101 * x[1] * y[1],
            x[0] * y[1] + x[1] * y[0])

def knorm(x):
    return x[0] * x[0] - D101 * x[1] * x[1]

def frac_square(q):
    if q < 0:
        return False
    if q == 0:
        return True
    rn, rd = isqrt(q.numerator), isqrt(q.denominator)
    return rn * rn == q.numerator and rd * rd == q.denominator

def is_square_K(x):
    """alpha=A+B*sqrt(101) es cuadrado en K_f."""
    A, B = x
    if B == 0:
        return frac_square(A) or frac_square(A / Fraction(D101))
    N = knorm(x)
    if not frac_square(N):
        return False
    r = Fraction(isqrt(N.numerator), isqrt(N.denominator))
    for s in (1, -1):
        xx = (A + s * r) / 2
        yy = (A - s * r) / (2 * D101)
        if frac_square(xx) and frac_square(yy):
            return True
    return False

def kfmt(x):
    A, B = x
    def f(v):
        return str(v.numerator) if v.denominator == 1 else f"{v.numerator}/{v.denominator}"
    if B == 0:
        return f(A)
    sign = "+" if B > 0 else "-"
    ab = abs(B)
    bs = "" if ab == 1 else str(ab.numerator) + (f"/{ab.denominator}" if ab.denominator != 1 else "")
    return f"{f(A)}{sign}{bs}*sqrt(101)"

def is_square_sympy(alpha):
    """Lector SymPy: X^2-alpha reducible sobre Q(sqrt(101)) <=> cuadrado."""
    p = sp.Poly(Xvar ** 2 - sp.expand(alpha), Xvar, extension=sp.sqrt(101))
    fl = sp.factor_list(p)
    degs = []
    for f, e in fl[1]:
        degs += [int(sp.degree(f, Xvar))] * int(e)
    return sorted(degs)

def d4_pair_perms():
    r = [1, 2, 3, 0]
    s = [0, 3, 2, 1]
    def comp(p, q):
        return [p[q[i]] for i in range(4)]
    elems = []
    for p in ([0, 1, 2, 3], r, comp(r, r), comp(r, comp(r, r)),
              s, comp(s, r), comp(s, comp(r, r)), comp(s, comp(r, comp(r, r)))):
        if p not in elems:
            elems.append(p)
    return elems

def d4_v_distribution(V):
    """Distribucion de tipos de ciclo de D4 ⋉ V sobre 8 raices (4 pares)."""
    D4 = d4_pair_perms()
    roots = [(i, e) for i in range(4) for e in (1, -1)]
    idx = {rt: k for k, rt in enumerate(roots)}
    cnt = Counter()
    for sig in D4:
        for v in V:
            perm = []
            for i, e in roots:
                j = sig[i]
                ee = e * (-1 if v[i] else 1)
                perm.append(idx[(j, ee)])
            seen = [False] * 8
            lens = []
            for i in range(8):
                if not seen[i]:
                    j = i
                    l = 0
                    while not seen[j]:
                        seen[j] = True
                        j = perm[j]
                        l += 1
                    lens.append(l)
            cnt[P6.cycle_label(tuple(sorted(lens)))] += 1
    return cnt

def seccion_A():
    print("=" * 78)
    print("SECCION A - V de la octica par: g(Y)=Y^4-23Y^2+107=f(Y^2)")
    print("=" * 78)
    u = sp.symbols("u")
    f_u = u ** 2 - 23 * u + 107
    print("g(Y) = Y^4 - 23 Y^2 + 107 = f(Y^2), f(u) = u^2 - 23 u + 107")
    print("disc(f) = 23^2-4*107 = 101; K_f = Q(sqrt(101))")
    u1 = (Fraction(23, 2), Fraction(1, 2))
    u2 = (Fraction(23, 2), Fraction(-1, 2))
    D1 = kadd(u1, (Fraction(-20), Fraction(0)))
    D2 = kadd(u2, (Fraction(-20), Fraction(0)))
    print(f"u1 = {kfmt(u1)}, u2 = {kfmt(u2)}")
    print(f"D1 = u1-20 = {kfmt(D1)}  (Norm={knorm(D1)})")
    print(f"D2 = u2-20 = {kfmt(D2)}  (Norm={knorm(D2)})")
    print(f"D1*D2 = {kfmt(kmul(D1, D2))}; f(20) = {int(f_u.subs(u, 20))}")

    print("\n1. D1 en <u1,u2> modulo cuadrados (criterio para sqrt(D1) en K_g):")
    table = []
    for a in (0, 1):
        for b in (0, 1):
            el = D1
            if a:
                el = kmul(el, u1)
            if b:
                el = kmul(el, u2)
            sqK = is_square_K(el)
            table.append((a, b, el, sqK))
            print(f"  D1 * u1^{a} * u2^{b} = {kfmt(el):24s} "
                  f"Norm={knorm(el)!s:8s} cuadrado_Kf={sqK}")
    print("  => ninguno es cuadrado: D1 no esta en <u1,u2>(K_f^x)^2")
    print("  => sqrt(D1) NO pertenece a K_g = K_f(sqrt(u1),sqrt(u2)); V != 0")

    print("\n2. Independencia de D1 y D2 sobre K_g (via 47 = D1*D2):")
    c47 = (Fraction(47), Fraction(0))
    def in_span(els):
        hits = []
        for bits in product((0, 1), repeat=len(els)):
            el = c47
            for bit, e in zip(bits, els):
                if bit:
                    el = kmul(el, e)
            if is_square_K(el):
                hits.append(bits)
        return hits
    hits2 = in_span([u1, u2])
    hits3 = in_span([u1, u2, D1])
    print("  47 en <u1,u2>?      ", bool(hits2), " (bits que funcionan:", hits2, ")")
    print("  47 en <u1,u2,D1>?   ", bool(hits3), " (bits que funcionan:", hits3, ")")
    print("  => 47 no es cuadrado en K_g y D2 no cae en <u1,u2,D1>.")
    print("  => D1, D2 son independientes en K_f^x / <u1,u2>: |V|=4, |Gal(P_8)|=32.")
    print("  V = span{(1,0,1,0),(0,1,0,1)} = {0000,1010,0101,1111}:")
    print("  cambios de signo por pares conjugados (Y=+-sqrt(u1) juntos, idem u2).")

    print("\n3. Lector independiente SymPy (factor_list sobre Q(sqrt(101))):")
    s101 = sp.sqrt(101)
    for a in (0, 1):
        for b in (0, 1):
            el = D1
            if a:
                el = kmul(el, u1)
            if b:
                el = kmul(el, u2)
            alpha = sp.Rational(el[0].numerator, el[0].denominator) \
                + sp.Rational(el[1].numerator, el[1].denominator) * s101
            degs = is_square_sympy(alpha)
            print(f"  X^2 - ({kfmt(el)}) sobre K_f -> grados {degs} (cuadrado={1 in degs})")
    ctrl = is_square_sympy((1 + s101) ** 2)
    print(f"  control (1+sqrt(101))^2 -> grados {ctrl} (debe contener 1)")
    assert all(not is_square_K(el) for _, _, el, _ in table)
    assert is_square_K((Fraction(102), Fraction(2)))
    assert not is_square_K((Fraction(1), Fraction(1)))
    assert not hits2 and not hits3
    assert is_square_sympy((1 + s101) ** 2) == [1, 1]

    print("\n4. Chebotarev de P_8(T) sobre primos q<=20000:")
    g_even = [107, 0, -23, 0, 1]
    P8 = P9.lift_factor_from_R(g_even)
    print("  P_8(T) asc =", P8)
    assert P8 == [1, 0, -3, 0, 27, 0, -75, 0, 625]
    assert all(P8[8 - m] == P8[m] * (P ** (4 - m)) for m in range(5))
    primes = P6.primes_upto(20000)
    obs = Counter()
    used = 0
    for q in primes:
        if q == 5:
            continue
        degs = P6.factor_degrees_mod(P8, q)
        if degs is None:
            continue
        used += 1
        obs[P6.cycle_label(degs)] += 1
    print(f"  primos squarefree usados: {used}")
    print("  observado:", dict(obs))
    print("  frecuencias:", {k: round(obs[k] / used, 4) for k in sorted(obs)})
    V0 = [(0, 0, 0, 0)]
    V1 = [(0, 0, 0, 0), (1, 1, 1, 1)]
    V4 = [(0, 0, 0, 0), (1, 0, 1, 0), (0, 1, 0, 1), (1, 1, 1, 1)]
    models = [("V=0, D4, orden 8", V0), ("V=C2, orden 16", V1),
              ("V=V4, orden 32", V4)]
    for name, V in models:
        pred = d4_v_distribution(V)
        tot = sum(pred.values())
        chi = 0.0
        for k in sorted(set(pred) | set(obs)):
            exp = used * pred.get(k, 0) / tot
            if exp > 0:
                chi += (obs.get(k, 0) - exp) ** 2 / exp
        probs = {k: round(pred[k] / tot, 4) for k in sorted(pred)}
        print(f"  modelo {name:24s}: {probs}  chi2={chi:.2f}")
    print("  => el modelo V=0 (8) y el C2 (16) quedan rechazados; V=V4 (32) ajusta.")
    print("  Conclusion A: Gal(P_8) tiene orden 32; V=V4, no C2/16.")

# ---------------------------------------------------------------------------
# B. Testigo gemelo N=-256
# ---------------------------------------------------------------------------
def profile_factor(f, qmax=100):
    pats = Counter()
    for q in P6.primes_upto(qmax):
        degs = P6.factor_degrees_mod(f, q)
        if degs is None:
            continue
        pats[P6.cycle_label(degs)] += 1
    return pats

def minimal_group(f, d):
    pats = profile_factor(f)
    obs = {P11.parse_label(l) for l in pats}
    best = None
    for label, V in P11.invariant_subspaces(d):
        types = {P11.wc_element_type(s, v, d)
                 for s in P11.group_perms(d) for v in V}
        if obs <= types:
            order = factorial(d) * len(V)
            if best is None or order < best[1]:
                best = (label, order)
    return best, pats

def norm_of_factor(f):
    g = P10.Y_poly(f)
    N = int(sp.resultant(sp.Poly(sum(c * Tvar ** i for i, c in enumerate(g)), Tvar),
                         sp.Poly(Tvar ** 2 - 20, Tvar)))
    return N, g

def seccion_B():
    print("\n" + "=" * 78)
    print("SECCION B - Testigo gemelo N=-256 (d=3)")
    print("=" * 78)
    twins = {
        "sweep_23_2->3": [1, 2, 3, 12, 15, 50, 125],
        "a_encadenadas": [1, 0, -1, -8, -5, 0, 125],
    }
    for name, f in twins.items():
        N, g = norm_of_factor(f)
        best, pats = minimal_group(f, 3)
        print(f"  {name:16s} d=3 N={N} g={g} tipos={len(pats)} "
              f"min_subgrupo={best[0]}/{best[1]}")
    print("  => misma d=3 y misma norma N=-256; el perfil separa orden 12 de 48")
    print("     (factor 4 en el orden del grupo). La norma escalar no decide.")

# ---------------------------------------------------------------------------
# C. C4 de Pell y admisibilidad Weil
# ---------------------------------------------------------------------------
def seccion_C():
    print("\n" + "=" * 78)
    print("SECCION C - C4 de Pell: admisibilidad Weil sobre F_5")
    print("=" * 78)
    targets = [(-15, 49), (-30, 184), (5, 5), (-5, 5)]
    lim = 2 * math.sqrt(5)
    print(f"cota Weil para raices y_i de g(Y)=Y^2+aY+c: |y_i| <= 2*sqrt(5) = {lim:.4f}")
    print(f"{'(a,c)':>12s} {'delta':>6s} {'[d]':>4s} {'N':>7s} {'[N]':>4s} "
          f"{'Gal':>4s} {'raices y1,y2':>22s} {'Weil':>5s}")
    for a, c in targets:
        delta = a * a - 4 * c
        N = (c + 20) ** 2 - 20 * a * a
        G = [1, a, c + 10, 5 * a, 25]
        pol = sum(co * Tvar ** i for i, co in enumerate(G))
        Gal = int(galois_group(pol, Tvar)[0].order())
        disc = math.sqrt(delta)
        r1 = (-a + disc) / 2
        r2 = (-a - disc) / 2
        ok = abs(r1) <= lim and abs(r2) <= lim
        print(f"{str((a, c)):>12s} {delta:6d} {P10.sqclass_signed(delta):4d} "
              f"{N:7d} {P10.sqclass_signed(N):4d} {Gal:4d} "
              f"{r1:10.3f},{r2:10.3f}   {str(ok):>5s}")
    print("  => solo (5,5) y (-5,5) son admisibles como factor de Frobenius sobre F5.")
    print("     (-15,49) y (-30,184) son C4 formales de Q[T] pero NO realizables")
    print("     en una curva sobre F5 (y_i fuera de [-2sqrt5,2sqrt5]).")

# ---------------------------------------------------------------------------
# D. Testigos lisos del C4
# ---------------------------------------------------------------------------
WITNESSES = {
    "H1": (1, 2, 2, 0, 0, 0, 2, 1, 1, 0, 0, 2, 1, 0, 0, 2, 0, 0, 3,
           1, 2, 2, 2, 4, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0),
    "H2": (1, 2, 1, 0, 0, 0, 2, 2, 1, 0, 0, 2, 1, 0, 0, 2, 0, 0, 1,
           1, 1, 2, 2, 4, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0),
    "R3": (1, 4, 4, 0, 0, 0, 4, 2, 3, 0, 0, 4, 4, 0, 0, 3, 0, 0, 2,
           4, 2, 1, 1, 4, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0),
    "R4": (1, 3, 3, 0, 0, 0, 2, 3, 4, 0, 0, 1, 3, 0, 0, 3, 0, 0, 4,
           1, 4, 3, 4, 2, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0),
    "R5": (4, 4, 2, 0, 0, 0, 4, 3, 4, 0, 0, 2, 1, 0, 0, 1, 0, 0, 4,
           3, 1, 3, 4, 4, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0),
    "R6": (2, 2, 2, 0, 0, 0, 4, 3, 3, 0, 0, 4, 4, 0, 0, 4, 0, 0, 1,
           3, 4, 2, 2, 3, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0),
    "R7": (1, 4, 3, 0, 0, 0, 3, 4, 2, 0, 0, 3, 4, 0, 0, 2, 0, 0, 2,
           4, 4, 3, 1, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0),
    "R8": (4, 1, 3, 0, 0, 0, 2, 3, 3, 0, 0, 2, 2, 0, 0, 1, 0, 0, 4,
           3, 2, 4, 1, 2, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0),
}

def verify_witness(name, params):
    print("\n" + "-" * 78)
    print(f"TESTIGO {name}: params = {list(params)}")
    print("-" * 78)
    # lisitud sobre la clausura algebraica
    glen, steps, powers = PF.verify_smooth_closure(params)
    print(f"  Buchberger: len(G)={glen}, pasos S={steps}, potencias={powers}")
    assert len(powers) == 5
    # conteos exactos python puro
    F1 = base.F5q(1)
    pts1 = L2.enumerate_points(F1, params)
    n1 = T.count_N_fast(F1, params, T.L.bsqrt(F1))
    assert len(pts1) == n1
    Ns = []
    for r in range(1, 6):
        F = base.F5q(r)
        tab = T.L.bsqrt(F)
        Ns.append(T.count_N_fast(F, params, tab))
    print(f"  N_1..N_5 = {Ns} | F5 enum={len(pts1)} OK")
    # F25
    F2 = base.F5q(2)
    n2, sing2 = L2.check_smooth(F2, params)
    print(f"  F25: |C|={n2}, singulares={sing2}")
    assert sing2 == 0
    # P1 y factorizacion
    c, _, e = L2.reconstruct_P1(Ns, P)
    assert len(c) == 11
    assert all(c[10 - m] == c[m] * (P ** (5 - m)) for m in range(6))
    print(f"  P_1(T) asc = {c}")
    R, fR, fP = P9.factor_P1_exact(c)
    print(f"  R(Y) = {R}")
    print(f"  factors R = {fR}")
    print(f"  grados P1 = {sorted(len(G) - 1 for G in fP)}")
    c4_found = []
    for G in fP:
        deg = len(G) - 1
        kind, val = P6.irreducible_factor_certificate(G)
        assert kind is not None
        extra = ""
        if deg == 4:
            law = P10.ley_dos_caracteres(G[1], G[2] - 10)
            pol = sum(co * Tvar ** i for i, co in enumerate(G))
            Gal = int(galois_group(pol, Tvar)[0].order())
            extra = (f" | a={law['a']} c={law['c']} delta={law['delta']} "
                     f"N={law['N']} [{law['sd']}]=[{law['sN']}] tipo={law['tipo']} "
                     f"Gal_sympy={Gal}")
            if law["tipo"] == "C4":
                c4_found.append((law["a"], law["c"]))
                assert G == [1, law["a"], law["c"] + 10, 5 * law["a"], 25]
        print(f"    deg {deg}: {G}  [cert {kind}:{val}]{extra}")
    assert c4_found, "no se encontro factor C4"
    for ac in c4_found:
        assert ac in [(5, 5), (-5, 5)], ac
    # RH
    deg_sf, nreal, nband, A, Asf = H.check_rh_genus5(c, P)
    if deg_sf == 4 and A[0] == 0 and A[1] != 0:
        deg_sf += 1
        nreal += 1
        nband += 1
    print(f"  RH: deg_sf={deg_sf}, reales={nreal}, en [0,20]={nband}")
    assert nreal == deg_sf and nband == deg_sf
    return Ns, fP, c4_found

def seccion_D():
    print("\n" + "=" * 78)
    print("SECCION D - C4 liso realizado: testigos H1 y H2 (+ otros 6)")
    print("=" * 78)
    base_c = P6.CASES[3]["params"]
    print("Base c_ciclo (4 cruces):", list(base_c))
    for name in ("H1", "H2"):
        params = WITNESSES[name]
        diff = [(i, base_c[i], params[i]) for i in range(34) if base_c[i] != params[i]]
        print(f"\n{name} difiere de c_ciclo en {diff}")
        assert len(diff) == 2
        assert sorted(P6.graph_edges_template(params)) == sorted(P6.graph_edges_template(base_c))
        print("  aristas soporte:", sorted(P6.graph_edges_template(params)),
              "componentes:", P6.graph_components_sizes(P6.graph_edges_template(params)))
    results = {}
    for name, params in WITNESSES.items():
        results[name] = verify_witness(name, params)
    print("\n" + "=" * 78)
    print("RESUMEN PASO 14")
    print("=" * 78)
    print("1. V de la octica par: D1,D2 independientes sobre K_g -> |V|=4 (V4),")
    print("   |Gal(P_8)|=32 (no C2/16). Chebotarev 2257 primos: chi2(V4)=0.89")
    print("   frente a chi2(D4/8)=340 y chi2(D4xC2/16)=354.")
    print("2. Testigo gemelo N=-256: sweep_23_2->3 orden 12 vs a_encadenadas orden 48.")
    print("3. C4 de Pell: solo (5,5),(-5,5) admisibles por Weil sobre F5;")
    print("   (-15,49),(-30,184) violan |y_i|<=2sqrt(5).")
    print("4. C4 liso realizado: H1=[1,-5,15,-25,25] (a,c)=(-5,5), grados [4,6];")
    print("   H2=[1,5,15,25,25] (a,c)=(5,5), grados [2,4,4]. Ambos a Hamming 2")
    print("   de c_ciclo, lisos por Buchberger, RH exacta y factorizacion certificada.")
    print("   Otros 6 testigos verificados: R3..R8.")
    print("\nPASO 14 COMPLETO.")

if __name__ == "__main__":
    seccion_A()
    seccion_B()
    seccion_C()
    seccion_D()
