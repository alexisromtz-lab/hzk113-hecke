"""H_ZK_113 / Paso 6: niveles intermedios del diagrama de fases y test de Galois.

Python puro (int/Fraction), sin dependencias externas.
Mantiene intactos los scripts de Paso 5; solo importa sus funciones.
"""

from fractions import Fraction
from itertools import permutations, product
from math import comb, isqrt

import hzk112b_falsador_b as base
import hzk113_paso5_4cruzados as H
import hzk113_paso5_final as PF
import hzk113_paso5_lib2 as L2
import hzk113_paso6_tools as T

P = 5

# Reetiquetado usado para el contador triangular:
#   indice_template -> etiqueta_original
#   new0=old2, new1=old0, new2=old1, new3=old3, new4=old4
# Con esto, el par (1,2) del template contiene siempre una arista del grafo
# solicitado, lo que evita el plano singular {x0,x3,x4=0}.
TEMPLATE_TO_ORIG = {0: 2, 1: 0, 2: 1, 3: 3, 4: 4}

CASES = [
    {
        "name": "a_disjuntas_2",
        "desc": "2 aristas disjuntas (x0x1, x2x3) -> residual (Z/2)^2, componentes (2,2,1)",
        "edges_orig": [(0, 1), (2, 3)],
        "params": (3, 4, 1, 0, 0, 0, 2, 2, 4, 4, 0, 0, 0, 0, 0, 0, 0, 0, 2, 2, 2, 4, 4, 2, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0),
        "factors": [[1, -2, 5], [1, -4, 12, -20, 25], [1, 0, 4, 0, 25]],
    },
    {
        "name": "a_encadenadas_2",
        "desc": "2 aristas encadenadas (x0x1, x1x2) -> residual (Z/2)^2, componentes (3,1,1)",
        "edges_orig": [(0, 1), (1, 2)],
        "params": (1, 4, 1, 0, 0, 0, 3, 2, 2, 0, 0, 0, 0, 0, 0, 4, 0, 0, 2, 4, 4, 2, 2, 4, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0),
        "factors": [[1, -2, 5], [1, 4, 5], [1, 0, -1, -8, -5, 0, 125]],
    },
    {
        "name": "b_arbol_parcial_3",
        "desc": "3 aristas en camino parcial (x0x1, x1x2, x2x3) -> residual Z/2, componentes (4,1)",
        "edges_orig": [(0, 1), (1, 2), (2, 3)],
        "params": (3, 4, 2, 0, 0, 0, 3, 2, 4, 1, 0, 0, 0, 0, 0, 4, 0, 0, 4, 4, 3, 2, 4, 2, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0),
        "factors": [[1, 1, 5], [1, -3, 8, -21, 58, -105, 200, -375, 625]],
    },
    {
        "name": "c_ciclo_triangulo_mas_arista_4",
        "desc": "4 aristas con ciclo (x0x1, x1x2, x0x2, x3x4) -> residual Z/2, componentes (3,2)",
        "edges_orig": [(0, 1), (1, 2), (0, 2), (3, 4)],
        "params": (1, 2, 1, 0, 0, 0, 2, 1, 1, 0, 0, 2, 1, 0, 0, 2, 0, 0, 1, 1, 2, 2, 2, 4, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0),
        "factors": [[1, -1, 0, -5, 25], [1, 1, 3, 6, 15, 25, 125]],
    },
]

# Polinomio de pares reciprocas U_i = alpha_i + 5/alpha_i:
# P_1(T) = T^5 R(5T + 1/T), R(Y)=Y^5-3Y^4-23Y^3+55Y^2+118Y-144.
R_PAIRS = [-144, 118, 55, -23, -3, 1]


# ---------- utilidades polinomiales enteras ----------
def poly_mul_int(a, b):
    out = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            out[i + j] += x * y
    return out


def poly_deriv_int(a):
    return [i * a[i] for i in range(1, len(a))]


def positives_divisors(n):
    n = abs(n)
    out = []
    for d in range(1, n + 1):
        if n % d == 0:
            out.append(d)
    return out


def has_rational_root_int_quartic(f):
    c0, c1, c2, c3, c4 = f
    if c0 == 0:
        return True
    for num in positives_divisors(c0):
        for s in (1, -1):
            p = s * num
            for den in positives_divisors(c4):
                for sd in (1, -1):
                    q = sd * den
                    # eval f(p/q)*q^4
                    val = (c0 * q**4 + c1 * p * q**3 + c2 * p**2 * q**2
                           + c3 * p**3 * q + c4 * p**4)
                    if val == 0:
                        return True
    return False


def has_quadratic_integer_factor_quartic(f):
    """Busca factores enteros (a1 T^2 + b1 T + c1)(a2 T^2 + b2 T + c2)."""
    c0, c1, c2, c3, c4 = f
    if c4 == 0 or c0 == 0:
        return True
    for a1 in positives_divisors(c4):
        a2 = c4 // a1
        for pc1 in positives_divisors(c0):
            for s1 in (1, -1):
                c1f = s1 * pc1
                if c0 % c1f != 0:
                    continue
                c2f = c0 // c1f
                # a2*b1 + a1*b2 = c3 ; c2f*b1 + c1f*b2 = c1
                det = a2 * c1f - a1 * c2f
                if det != 0:
                    b1_num = c3 * c1f - a1 * c1
                    b2_num = a2 * c1 - c2f * c3
                    if b1_num % det == 0 and b2_num % det == 0:
                        b1 = b1_num // det
                        b2 = b2_num // det
                        if a1 * c2f + b1 * b2 + c1f * a2 == c2:
                            return True
                else:
                    # sistema lineal dependiente: b2 = (c3 - a2*b1)/a1
                    # ecuacion T^2: a2*b1^2 - c3*b1 + a1*(c2 - a1*c2f - c1f*a2) = 0
                    const = c2 - a1 * c2f - c1f * a2
                    A = a2
                    B = -c3
                    C = a1 * const
                    disc = B * B - 4 * A * C
                    if disc < 0:
                        continue
                    r = isqrt(disc)
                    if r * r != disc:
                        continue
                    for num in (c3 + r, c3 - r):
                        den = 2 * a2
                        if num % den == 0:
                            b1 = num // den
                            num2 = c3 - a2 * b1
                            if num2 % a1 == 0:
                                b2 = num2 // a1
                                if c2f * b1 + c1f * b2 == c1:
                                    return True
    return False


def irreducible_quartic_over_Q(f):
    assert len(f) == 5
    if has_rational_root_int_quartic(f):
        return False
    return not has_quadratic_integer_factor_quartic(f)


# ---------- estructura de la curva ----------
def unpack(params):
    return L2.unpack34(params)


def quadrics_terms(params):
    (q00, q33, q44, q03, q04, q34,
     d00, d33, d44, d03, d04, d34, e01, e13, e14, e02, e23, e24, e12,
     c00, c11, c22, c33, c44, c01, c02, c03, c04, c12, c13, c14, c23, c24, c34) = params
    Q1 = [(0, 0, q00), (3, 3, q33), (4, 4, q44),
          (0, 3, q03), (0, 4, q04), (3, 4, q34)]
    Q2 = [(0, 0, d00), (3, 3, d33), (4, 4, d44),
          (0, 3, d03), (0, 4, d04), (3, 4, d34),
          (0, 1, e01), (1, 3, e13), (1, 4, e14),
          (0, 2, e02), (2, 3, e23), (2, 4, e24), (1, 2, e12)]
    Q3 = [(0, 0, c00), (1, 1, c11), (2, 2, c22), (3, 3, c33), (4, 4, c44),
          (0, 1, c01), (0, 2, c02), (0, 3, c03), (0, 4, c04),
          (1, 2, c12), (1, 3, c13), (1, 4, c14),
          (2, 3, c23), (2, 4, c24), (3, 4, c34)]
    return [Q1, Q2, Q3]


def support_per_quadric_and_var(params):
    Qs = quadrics_terms(params)
    support_q = []
    for terms in Qs:
        xs = set()
        for i, j, c in terms:
            if c % P != 0:
                xs.add(i)
                xs.add(j)
        support_q.append(sorted(xs))
    support_var = [0] * 5
    for qx in support_q:
        for i in qx:
            support_var[i] += 1
    return support_q, support_var


def graph_edges_template(params):
    """Aristas del grafo de signos (pares con algun termino cruzado no nulo)."""
    (q00, q33, q44, q03, q04, q34,
     d00, d33, d44, d03, d04, d34, e01, e13, e14, e02, e23, e24, e12,
     c00, c11, c22, c33, c44, c01, c02, c03, c04, c12, c13, c14, c23, c24, c34) = params
    E = set()
    pairs = [(0, 3, q03), (0, 4, q04), (3, 4, q34),
             (0, 3, d03), (0, 4, d04), (3, 4, d34),
             (0, 1, e01), (1, 3, e13), (1, 4, e14), (0, 2, e02),
             (2, 3, e23), (2, 4, e24), (1, 2, e12),
             (0, 1, c01), (0, 2, c02), (0, 3, c03), (0, 4, c04),
             (1, 2, c12), (1, 3, c13), (1, 4, c14),
             (2, 3, c23), (2, 4, c24), (3, 4, c34)]
    for i, j, c in pairs:
        if c % P != 0:
            E.add((min(i, j), max(i, j)))
    return E


def graph_components_sizes(edges, n=5):
    adj = {i: set() for i in range(n)}
    for a, b in edges:
        adj[a].add(b)
        adj[b].add(a)
    seen = set()
    sizes = []
    for s in range(n):
        if s in seen:
            continue
        stack = [s]
        seen.add(s)
        cnt = 0
        while stack:
            v = stack.pop()
            cnt += 1
            for w in adj[v]:
                if w not in seen:
                    seen.add(w)
                    stack.append(w)
        sizes.append(cnt)
    return sorted(sizes, reverse=True)


def relabel_edges(edges, mapping):
    out = set()
    for a, b in edges:
        u, v = mapping[a], mapping[b]
        out.add((min(u, v), max(u, v)))
    return sorted(out)


# ---------- certificados de irreducibilidad ----------
MOD_PRIMES = [2, 3, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47,
              53, 59, 61, 67, 71, 73, 79, 83, 89, 97]


def irreducible_factor_certificate(f):
    deg = len(f) - 1
    for q in MOD_PRIMES:
        ff = H.trim_ell(f, q)
        if len(ff) - 1 != deg:
            continue
        if H.irreducible_mod(f, q):
            return ("mod", q)
    if deg == 4 and irreducible_quartic_over_Q(f):
        return ("Q_divisors", None)
    return (None, None)


def factor_degrees_mod(fint, q):
    """DDF: devuelve multiconjunto de grados de factores irreducibles mod q.
    Devuelve None si f no es squarefree o su grado baja mod q."""
    f = H.trim_ell(fint, q)
    if len(f) - 1 != len(fint) - 1:
        return None
    fp = H.trim_ell([i * f[i] % q for i in range(1, len(f))], q)
    if not fp:
        return None
    g = H.gcd_ell(f, fp, q)
    if len(g) - 1 > 0:
        return None
    # normalizar f monico
    lead_inv = pow(f[-1], q - 2, q)
    rem = [(c * lead_inv) % q for c in f]
    rem = H.trim_ell(rem, q)
    x = [0, 1]
    degs = []
    d = 1
    while 2 * d <= len(rem) - 1:
        h = H.powmod_ell(x, q ** d, rem, q)
        g = H.gcd_ell(H.sub_ell(h, x, q), rem, q)
        dg = len(g) - 1
        if dg > 0:
            # normalizar g monico
            inv = pow(g[-1], q - 2, q)
            gm = [(c * inv) % q for c in g]
            if dg % d:
                return None
            degs.extend([d] * (dg // d))
            rem = H.divmod_ell(rem, gm, q)[0]
            rem = H.trim_ell(rem, q)
        d += 1
    if len(rem) - 1 > 0:
        degs.append(len(rem) - 1)
    return tuple(sorted(degs))


def primes_upto(n):
    out = []
    for k in range(2, n + 1):
        ok = True
        d = 2
        while d * d <= k:
            if k % d == 0:
                ok = False
                break
            d += 1
        if ok:
            out.append(k)
    return out


def cycle_label(degs):
    cnt = {}
    for d in degs:
        cnt[d] = cnt.get(d, 0) + 1
    return "*".join(str(d) if m == 1 else f"{d}^{m}" for d, m in sorted(cnt.items()))


def w_c5_cycle_types():
    """Tipos de ciclo de W(C5)=(Z/2)^5 ⋊ S5 actuando sobre 10 raices emparejadas."""
    def cyc_type(perm):
        seen = [False] * len(perm)
        lens = []
        for i in range(len(perm)):
            if not seen[i]:
                j = i
                l = 0
                while not seen[j]:
                    seen[j] = True
                    j = perm[j]
                    l += 1
                lens.append(l)
        return tuple(sorted(lens))

    cnt = {}
    for sig in permutations(range(5)):
        for signs in product((0, 1), repeat=5):
            perm = [0] * 10
            for i in range(5):
                for s in range(2):
                    perm[2 * i + s] = 2 * sig[i] + (s ^ signs[i])
            ct = cyc_type(perm)
            cnt[ct] = cnt.get(ct, 0) + 1
    return cnt


# ---------- verificacion por familia ----------
def check_case(case):
    name = case["name"]
    params = case["params"]
    expected_factors = case["factors"]
    print("\n" + "=" * 78)
    print(f"CASO {name}: {case['desc']}")
    print("=" * 78)
    print("PARAMS (plantilla) =", params)

    # soporte no triangular
    sq, sv = support_per_quadric_and_var(params)
    print("variables por cuadrica (Q1,Q2,Q3; indices plantilla) =", sq)
    print("apariciones por variable =", sv)
    assert min(sv) >= 2, "hay una variable en una sola cuadrica (soporte triangular)"
    print("=> cada variable aparece en >=2 cuadricas (soporte no triangular) OK")

    # grafo de signos y componentes
    et = graph_edges_template(params)
    eo = relabel_edges(et, TEMPLATE_TO_ORIG)
    comps = graph_components_sizes(et)
    print("aristas grafo (plantilla) =", sorted(et))
    print("aristas grafo (etiquetas originales pedidas) =", eo)
    print("tamanos de componentes =", comps)
    assert eo == sorted(tuple(e) for e in case["edges_orig"])
    pred_degrees = sorted([2 * s for s in comps])
    print("prediccion de grados de factores por caracteres (2 * componentes) =", pred_degrees)

    # lisitud sobre F_5bar
    glen, steps, powers = PF.verify_smooth_closure(params)
    print(f"Buchberger jacobiano: len(G)={glen}, pasos S={steps}, potencias puras={powers}")
    assert len(powers) == 5
    print("=> unico punto singular afin = origen => curva lisa sobre F5bar OK")

    # conteos
    F1 = base.F5q(1)
    F2 = base.F5q(2)
    tab1 = T.L.bsqrt(F1)
    tab2 = T.L.bsqrt(F2)
    n1_fast = T.count_N_fast(F1, params, tab1)
    pts1 = L2.enumerate_points(F1, params)
    assert n1_fast == len(pts1)
    print(f"chequeo F5: contador={n1_fast}, enumeracion directa={len(pts1)} OK")
    n2_enum, sing2 = L2.check_smooth(F2, params)
    n2_fast = T.count_N_fast(F2, params, tab2)
    assert sing2 == 0 and n2_fast == n2_enum
    print(f"chequeo F25: contador={n2_fast}, enumeracion={n2_enum}, singulares={sing2} OK")

    Ns = []
    for r in range(1, 6):
        F = base.F5q(r)
        tab = T.L.bsqrt(F)
        Nr = T.count_N_fast(F, params, tab)
        Ns.append(Nr)
        print(f"r={r}: q=5^{r}, |C(F_q)| = {Nr}")
    print("Ns =", Ns)

    S = [5 ** r + 1 - Ns[r - 1] for r in range(1, 6)]
    print("S_r = 5^r+1-N_r =", S)
    c, _, e = L2.reconstruct_P1(Ns, P)
    print("e_1..e_5 =", e[1:])
    print("P_1(T) grado =", len(c) - 1)
    print("P_1(T) coeffs asc =", c)
    for m in range(0, 6):
        assert c[10 - m] == c[m] * (P ** (5 - m)), m
    print("ecuacion funcional P_1(T)=5^5 T^10 P_1(1/(5T)): OK")

    # factorizacion exacta y certificados
    prod = [1]
    fac_degs = []
    for f in expected_factors:
        prod = poly_mul_int(prod, f)
        fac_degs.append(len(f) - 1)
        kind, val = irreducible_factor_certificate(f)
        assert kind is not None, f"sin certificado para {f}"
        if kind == "mod":
            print(f"factor deg {len(f)-1}: {f} irreducible mod {val} => irreducible en Q")
        else:
            print(f"factor deg {len(f)-1}: {f} irreducible en Q (prueba exacta por divisores)")
    assert prod == c, (prod, c)
    print("producto exacto de factores = P_1(T) OK")
    print("grados de factores =", sorted(fac_degs))
    assert sorted(fac_degs) == pred_degrees
    print("=> coinciden con la prediccion 2 * tamanos de componentes OK")

    # RH
    deg_sf, nreal, nband, A, Asf = H.check_rh_genus5(c, P)
    print(f"RH: A_sf grado={deg_sf}, raices reales={nreal}, en [0,20]={nband}")
    assert nreal == deg_sf and nband == deg_sf
    print("=> todas las raices de A_sf reales en [0,20] => RH OK")

    return c, comps, eo


def galois_test():
    print("\n" + "=" * 78)
    print("TEST DE GALOIS: P_1(T) (grado 10) y R(Y)=Y^5-3Y^4-23Y^3+55Y^2+118Y-144")
    print("=" * 78)
    c5 = [1, -3, 2, -5, 23, -44, 115, -125, 250, -1875, 3125]
    # identidad P_1(T) = T^5 * R(5T + 1/T)
    laurent = {}
    for i, ri in enumerate(R_PAIRS):
        for j in range(i + 1):
            coef = ri * comb(i, j) * (5 ** j)
            e = 5 + 2 * j - i
            laurent[e] = laurent.get(e, 0) + coef
    assert all(laurent.get(k, 0) == c5[k] for k in range(11))
    print("identidad P_1(T) = T^5 R(5T + 1/T) verificada exactamente")
    print("R(Y) coeffs asc =", R_PAIRS)
    primes = [q for q in primes_upto(100) if q != 5]
    rows = []
    for q in primes:
        degs = factor_degrees_mod(c5, q)
        if degs is None:
            print(f"q={q:2d}: P_1 no squarefree mod q (q divide el discriminante; se excluye)")
            continue
        degs_r = factor_degrees_mod(R_PAIRS, q)
        assert degs_r is not None, (q, degs_r)
        rows.append((q, degs, degs_r))
        print(f"q={q:2d}: P_1 factor degs={list(degs)!s:18s} ciclo={cycle_label(degs):10s} | "
              f"R factor degs={list(degs_r)!s:14s} ciclo={cycle_label(degs_r)}")

    print(f"\nfirmas squarefree de P_1 con q<=100: {len(rows)} primos")
    p_cycle_counts = {}
    r_cycle_counts = {}
    for q, degs, degs_r in rows:
        p_cycle_counts[degs] = p_cycle_counts.get(degs, 0) + 1
        r_cycle_counts[degs_r] = r_cycle_counts.get(degs_r, 0) + 1
    print("distribucion de ciclos de P_1:")
    for ct, n in sorted(p_cycle_counts.items(), key=lambda kv: (-kv[1], kv[0])):
        print(f"  {cycle_label(ct):18s}: {n}")
    print("distribucion de ciclos de R (proyeccion sobre pares):")
    for ct, n in sorted(r_cycle_counts.items(), key=lambda kv: (-kv[1], kv[0])):
        print(f"  {cycle_label(ct):14s}: {n}")

    allowed = w_c5_cycle_types()
    bad = [ct for ct in p_cycle_counts if ct not in allowed]
    print(f"W(C5) tiene {len(allowed)} clases de ciclo sobre las 10 raices; "
          f"tipos observados fuera de W(C5): {bad}")
    assert not bad

    # certificados para la proyeccion S5 y para el elemento U
    r_types = set(r_cycle_counts)
    assert (5,) in r_types, "falta 5-ciclo en R"
    assert (1, 4) in r_types, "falta 4-ciclo en R"
    assert any(3 in ct for ct in r_types), "falta 3-ciclo en R"
    print("R mod q contiene tipos 5, 4+1 y 3+... => Gal(R/Q)=S5 "
          "(transitivo con 5-ciclo, 3-ciclo y permutacion impar 4-ciclo)")

    assert (10,) in p_cycle_counts
    print("P_1 mod q contiene 10-ciclos (q=23,43): un 10-ciclo g en W(C5) tiene")
    print("  g^5 = producto de 5 transposiciones = U (cambio de signo global de los 5 pares).")
    print("  Por tanto U pertenece a Gal; con proyeccion S5: 240 | |Gal| <= 3840.")
    print("=> Gal(P_1/Q) embebido en W(C5)=(Z/2)^5 ⋊ S5, compatible con el generico;")
    print("   todos los tipos observados estan en W(C5), sin patron de simetria oculta.")

    # resumen de primos con 10-ciclo y 5-ciclo para el recibo
    print("\nprimos con P_1 10-ciclo:", [q for q, d, _ in rows if d == (10,)])
    print("primos con P_1 5+5:", [q for q, d, _ in rows if d == (5, 5)])
    print("primos con R splits-completo (identidad):",
          [q for q, _, dr in rows if dr == (1, 1, 1, 1, 1)])


def main():
    print("=== H_ZK_113 / Paso 6: diagrama de fases intermedio + Galois ===")
    for case in CASES:
        check_case(case)
    galois_test()
    print("\nPASO 6 COMPLETO.")


if __name__ == "__main__":
    main()
