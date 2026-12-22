"""H_ZK_113 / Paso 9: censo de la familia de soportes del grafo (4,1),
tipos de refinamiento e invariantes de Galois de los bloques cuarticos.

Python puro (int/Fraction), sin dependencias externas.
Los archivos sellados de Paso 5, 6, 7 y 8 se importan pero no se modifican.
"""

from fractions import Fraction
from itertools import permutations, product
from math import comb, isqrt
from functools import reduce

import hzk112b_falsador_b as base
import hzk113_paso5_final as PF
import hzk113_paso5_4cruzados as H
import hzk113_paso5_lib2 as L2
import hzk113_paso6_final as P6
import hzk113_paso6_tools as T
import hzk113_paso7_final as P7
import hzk113_paso8_final as P8

P = 5


# ---------------------------------------------------------------------------
# utilidades polinomiales exactas (Python puro)
# ---------------------------------------------------------------------------
def poly_mul_int(a, b):
    out = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            out[i + j] += x * y
    return out


def poly_div_exact(a, b):
    a = [Fraction(x) for x in a]
    b = [Fraction(x) for x in b]
    while len(b) > 1 and b[-1] == 0:
        b.pop()
    if len(a) < len(b):
        return [Fraction(0)], a
    q = [Fraction(0)] * (len(a) - len(b) + 1)
    r = a[:]
    for k in range(len(q) - 1, -1, -1):
        coef = r[k + len(b) - 1] / b[-1]
        q[k] = coef
        for j in range(len(b)):
            r[k + j] -= coef * b[j]
    return q, r


def solve_linear_exact(A, b):
    m = len(A)
    n = len(A[0])
    M = [[Fraction(A[i][j]) for j in range(n)] + [Fraction(b[i])] for i in range(m)]
    r = 0
    pivots = []
    for col in range(n):
        pivrow = None
        for i in range(r, m):
            if M[i][col] != 0:
                pivrow = i
                break
        if pivrow is None:
            continue
        M[r], M[pivrow] = M[pivrow], M[r]
        inv = M[r][col]
        M[r] = [x / inv for x in M[r]]
        for i in range(m):
            if i != r and M[i][col] != 0:
                f = M[i][col]
                M[i] = [M[i][j] - f * M[r][j] for j in range(n + 1)]
        pivots.append(col)
        r += 1
        if r == n:
            break
    for i in range(r, m):
        if all(M[i][j] == 0 for j in range(n)) and M[i][n] != 0:
            raise ValueError("sistema lineal inconsistente")
    assert len(pivots) == n, pivots
    sol = [Fraction(0)] * n
    for i, col in enumerate(pivots):
        sol[col] = M[i][n]
    return sol


def R_from_P(c):
    """P(T) = T^5 R(5T + 1/T), R monico de grado 5 (coeffs asc)."""
    M = []
    b = []
    for m in range(11):
        row = []
        for k in range(6):
            num = m - 5 + k
            if num % 2 == 0 and 0 <= num // 2 <= k:
                j = num // 2
                val = comb(k, j) * (5 ** j)
            else:
                val = 0
            row.append(val)
        M.append(row)
        b.append(c[m])
    sol = solve_linear_exact(M, b)
    assert all(x.denominator == 1 for x in sol), sol
    return [int(x) for x in sol]


def divisors_pos(n):
    n = abs(n)
    if n == 0:
        return []
    out = set()
    d = 1
    while d * d <= n:
        if n % d == 0:
            out.add(d)
            out.add(n // d)
        d += 1
    return sorted(out)


def factor_monic_int_small(f):
    """Factoriza exacto un polinomio monico entero de grado <= 5."""
    f = list(f)
    while len(f) > 1 and f[-1] == 0:
        f.pop()
    facs = []
    while len(f) > 2:
        c0 = f[0]
        if c0 == 0:
            facs.append([0, 1])
            f = f[1:]
            continue
        roots = []
        for d in divisors_pos(c0):
            for r in (d, -d):
                val = 0
                for co in reversed(f):
                    val = val * r + co
                if val == 0:
                    roots.append(r)
        if roots:
            r = roots[0]
            q, rem = poly_div_exact(f, [-r, 1])
            assert all(x == 0 for x in rem)
            facs.append([-r, 1])
            f = [int(x) for x in q]
            continue
        break
    if len(f) <= 1:
        return facs
    if len(f) == 2 or len(f) == 3:
        facs.append(f)
        return facs
    # grado 4 o 5 sin raices racionales: buscar divisor cuadratico x^2 + a x + b
    B = 2 * (1 + max(abs(x) for x in f))
    const = f[0]
    bs = sorted(set(divisors_pos(const) + [-d for d in divisors_pos(const)]))
    for bcoef in bs:
        for acoef in range(-B, B + 1):
            q, rem = poly_div_exact(f, [bcoef, acoef, 1])
            if all(x == 0 for x in rem):
                facs.append([bcoef, acoef, 1])
                facs.extend(factor_monic_int_small([int(x) for x in q]))
                return facs
    facs.append(f)
    return facs


def lift_factor_from_R(g):
    """Dado g(Y) monico de grado d, devuelve G(T)=T^d g(5T+1/T)."""
    d = len(g) - 1
    out = [0] * (2 * d + 1)
    for k, gk in enumerate(g):
        for j in range(k + 1):
            coef = gk * comb(k, j) * (5 ** j)
            exp = (d - k) + 2 * j
            out[exp] += coef
    assert out[-1] > 0
    return out


def factor_P1_exact(c):
    """Factorizacion exacta de P_1(T) via R(Y); devuelve (R, factores_R, factores_P1)."""
    R = R_from_P(c)
    assert R[-1] == 1
    facs_R = factor_monic_int_small(R)
    prod_R = [1]
    for g in facs_R:
        prod_R = poly_mul_int(prod_R, g)
    assert prod_R == R
    facs_P = [lift_factor_from_R(g) for g in facs_R]
    prod_P = [1]
    for G in facs_P:
        prod_P = poly_mul_int(prod_P, G)
    assert prod_P == c
    facs_P = sorted(facs_P, key=lambda g: (len(g), g))
    return R, facs_R, facs_P


# ---------------------------------------------------------------------------
# familia de soportes: 3 aristas del grafo (4,1) en cuadricas
# ---------------------------------------------------------------------------
BASE_TREE = list(P6.CASES[2]["params"])
EDGE_POS = {
    (0, 3): {1: 3, 2: 9, 3: 26},   # q03, d03, c03
    (0, 2): {2: 15, 3: 25},        # e02, c02
    (1, 2): {2: 18, 3: 28},        # e12, c12
}
BASE_VAL = {(0, 3): 1, (0, 2): 4, (1, 2): 4}
EDGES = [(0, 3), (0, 2), (1, 2)]


def make_params(choice):
    """choice = (q03, q02, q12): cuadrica (1/2/3) que contiene cada arista."""
    p = list(BASE_TREE)
    for e, qd in zip(EDGES, choice):
        for qq, idx in EDGE_POS[e].items():
            p[idx] = 0
        p[EDGE_POS[e][qd]] = BASE_VAL[e]
    return tuple(p)


PAIRS15 = [(i, j) for i in range(5) for j in range(i, 5)]
IDX15 = {pr: k for k, pr in enumerate(PAIRS15)}


def quad_vectors_15(params):
    out = []
    for terms in P6.quadrics_terms(params):
        v = [0] * 15
        for i, j, c in terms:
            if i > j:
                i, j = j, i
            v[IDX15[(i, j)]] = (v[IDX15[(i, j)]] + c) % P
        out.append(v)
    return out


def rref_mod5(rows):
    rows = [list(r) for r in rows]
    r = 0
    piv = []
    for col in range(len(rows[0])):
        q = None
        for i in range(r, len(rows)):
            if rows[i][col] % P:
                q = i
                break
        if q is None:
            continue
        rows[r], rows[q] = rows[q], rows[r]
        inv = pow(rows[r][col] % P, 3, P)
        rows[r] = [(x * inv) % P for x in rows[r]]
        for i in range(len(rows)):
            if i != r and rows[i][col] % P:
                f = rows[i][col] % P
                rows[i] = [(x - f * y) % P for x, y in zip(rows[i], rows[r])]
        piv.append(col)
        r += 1
        if r == len(rows):
            break
    return rows[:r], piv


def in_rowspace_mod5(v, rr, piv):
    v = [x % P for x in v]
    for row, col in zip(rr, piv):
        if v[col]:
            f = v[col]
            v = [(x - f * y) % P for x, y in zip(v, row)]
    return all(x == 0 for x in v)


def transform_quad_monomial(v, perm, signs):
    out = [0] * 15
    for k, (i, j) in enumerate(PAIRS15):
        c = v[k]
        if not c:
            continue
        a, b = perm[i], perm[j]
        fac = signs[i] * signs[j]
        if a > b:
            a, b = b, a
        out[IDX15[(a, b)]] = (out[IDX15[(a, b)]] + c * fac) % P
    return out


def monomial_net_equivalent_count(p1, p2):
    v1 = quad_vectors_15(p1)
    rr, piv = rref_mod5(quad_vectors_15(p2))
    assert len(rr) == 3
    hits = 0
    for perm in permutations(range(5)):
        for signs in product((1, 4), repeat=5):
            if all(in_rowspace_mod5(transform_quad_monomial(v, perm, signs), rr, piv) for v in v1):
                hits += 1
    return hits


# ---------------------------------------------------------------------------
# SECCION 1: censo de la familia de soportes (4,1)
# ---------------------------------------------------------------------------
GRID_NAMES = {
    (2, 2): "base",
    (1, 2): "A",
    (2, 3): "B",
    (1, 3): "C",
    (3, 2): "U",
    (3, 3): "V",
}


def section1():
    print("=" * 78)
    print("SECCION 1 — censo de emplazamientos de aristas del grafo (4,1)")
    print("=" * 78)
    print("Aristas plantilla fijas: (0,3), (0,2), (1,2).")
    print("Cuadricas permitidas: (0,3) in {Q1,Q2,Q3}; (0,2) in {Q2,Q3}; (1,2) in {Q2,Q3}.")
    print("Total de emplazamientos: 3*2*2 = 12.\n")

    all_choices = list(product([1, 2, 3], [2, 3], [2, 3]))
    census = []
    print("choice=(q03,q02,q12) | soporte | liso_F5bar | nota")
    for ch in all_choices:
        p = make_params(ch)
        _, sv = P6.support_per_quadric_and_var(p)
        et = sorted(P6.graph_edges_template(p))
        comps = sorted(P6.graph_components_sizes(et), reverse=True)
        ok_sup = min(sv) >= 2
        try:
            glen, steps, powers = PF.verify_smooth_closure(p)
            smooth = len(powers) == 5
            nota = f"G={glen} pasos={steps}" if smooth else "sin potencias puras"
        except AssertionError as e:
            glen = steps = None
            smooth = False
            nota = str(e)
        assert et == [(0, 2), (0, 3), (1, 2)] and comps == [4, 1]
        census.append({
            "choice": ch, "params": p, "sup": ok_sup, "smooth": smooth,
            "glen": glen, "steps": steps, "nota": nota,
        })
        print(f"  {str(ch):14s} | {str(ok_sup):7s} | {str(smooth):10s} | {nota}")

    n_smooth = sum(1 for r in census if r["smooth"])
    assert n_smooth == 6
    for r in census:
        # la arista (1,2) debe quedar en Q2: si pasa a Q3, x1 aparece en una sola cuadrica
        assert r["smooth"] == (r["choice"][2] == 2)
        if not r["smooth"]:
            assert r["sup"] is False
    print(f"\nEmplazamientos lisos: {n_smooth}/12 (exactamente los que mantienen (1,2) en Q2).")
    print("Los 6 restantes tienen soporte triangular (x1 en una sola cuadrica) y son singulares.\n")

    results = {}
    print("=" * 78)
    print("LOS 6 MIEMBROS LISOS DE LA FAMILIA")
    print("=" * 78)
    for r in census:
        if not r["smooth"]:
            continue
        ch = r["choice"]
        q03, q02, q12 = ch
        assert q12 == 2
        name = GRID_NAMES[(q03, q02)]
        p = r["params"]
        print("\n" + "-" * 78)
        print(f"MIEMBRO {name}: (q03,q02,q12) = {ch}  |  arista (1,2) en Q2")
        print("-" * 78)

        # conteos y P1
        F1 = base.F5q(1)
        pts1 = L2.enumerate_points(F1, p)
        n1_fast = T.count_N_fast(F1, p, T.L.bsqrt(F1))
        assert n1_fast == len(pts1)
        Ns = []
        for rr in range(1, 6):
            F = base.F5q(rr)
            tab = T.L.bsqrt(F)
            Ns.append(T.count_N_fast(F, p, tab))
        c, _, e = L2.reconstruct_P1(Ns, P)
        for m in range(0, 6):
            assert c[10 - m] == c[m] * (P ** (5 - m)), m
        print("Ns =", Ns)
        print("P_1(T) =", c, " | ecuacion funcional OK | F5 enum =", len(pts1))

        # RH
        deg_sf, nreal, nband, A_RH, _ = H.check_rh_genus5(c, P)
        if deg_sf == 4 and A_RH[0] == 0 and A_RH[1] != 0:
            # raiz simple w=0 (factor 1+5T^2 de traza 0): check_rh_genus5 la quita
            deg_sf += 1
            nreal += 1
            nband += 1
        assert nreal == deg_sf and nband == deg_sf and deg_sf == 5
        print(f"RH exacta: deg_sf={deg_sf}, reales={nreal}, en [0,20]={nband} OK")

        # factorizacion exacta via R(Y)
        R, facs_R, facs_P = factor_P1_exact(c)
        print("R(Y) =", R)
        print("factores de R:", facs_R)
        print("factores de P_1 (irreducibles en Q):")
        for G in facs_P:
            kind, val = P6.irreducible_factor_certificate(G)
            assert kind is not None, G
            cert = f"mod {val}" if kind == "mod" else "Q (prueba exacta por divisores)"
            print(f"  deg {len(G)-1}: {G}   [{cert}]")
        fac_degs = sorted(len(G) - 1 for G in facs_P)
        assert fac_degs in ([2, 8], [2, 2, 6], [2, 4, 4]), fac_degs

        # cociente E = C/sigma y bloque 2
        Rq1, Rq2 = P8.quotient_model(p)
        Fq1, Fq2 = base.F5q(1), base.F5q(2)
        n1E = P8.count_curve_points([Rq1, Rq2], Fq1)
        n2E = P8.count_curve_points([Rq1, Rq2], Fq2)
        aE = 6 - n1E
        assert 25 + 1 - n2E == aE * aE - 10
        PE = [1, -aE, 5]
        assert PE in facs_P
        P_anti = P8.poly_div_exact_low(c, PE)
        rest = [G for G in facs_P if G != PE]
        prod_rest = [1]
        for G in rest:
            prod_rest = poly_mul_int(prod_rest, G)
        assert prod_rest == P_anti
        anti_degs = sorted(len(G) - 1 for G in rest)
        print(f"E = C/sigma: |E(F5)|={n1E}, |E(F25)|={n2E}, traza={aE}, P_E={PE}")

        # bloques gruesos y refinamiento
        comps = sorted(P6.graph_components_sizes(P6.graph_edges_template(p)), reverse=True)
        coarse = sorted(2 * s for s in comps)
        assert coarse == [2, 8]
        assert P7.can_group_into(fac_degs, coarse)
        if fac_degs == [2, 8]:
            rel = "exacta [2,8]"
        elif fac_degs == [2, 2, 6]:
            rel = "bloque 8 -> 2+6"
        elif fac_degs == [2, 4, 4]:
            rel = "bloque 8 -> 4+4"
        else:
            raise AssertionError(fac_degs)
        print(f"bloques gruesos 2s_j = {coarse} | grados P_anti = {anti_degs} | {rel}")

        # simetria monomial
        stab, _ = P8.monomial_net_stabilizer(p)
        assert len(stab) == 2
        print(f"Aut(C) ∩ W(C_5) = {len(stab)} elementos (solo {{id, sigma}})")

        results[(q03, q02)] = {
            "name": name, "choice": ch, "params": p, "Ns": Ns, "P1": c,
            "R": R, "factors": facs_P, "fac_degs": fac_degs,
            "PE": PE, "anti_degs": anti_degs, "relation": rel,
        }

    # resumen en rejilla (filas q03, columnas q02)
    print("\n" + "=" * 78)
    print("RESUMEN DE LA FAMILIA (rejilla q03 x q02; arista (1,2) siempre en Q2)")
    print("=" * 78)
    print("q03 \\ q02 | q02=Q2 (Q2)                 | q02=Q3 (Q3)")
    print("----------+-----------------------------+-----------------------------")
    grid_lines = []
    for q03 in (1, 2, 3):
        cells = []
        for q02 in (2, 3):
            res = results[(q03, q02)]
            cells.append(f"{res['name']}: {res['fac_degs']} {res['relation']} P_E={res['PE']}")
        print(f"  Q{q03}     | {cells[0]:27s} | {cells[1]}")
    print("\nClases de isogenia (P_1 identico):")
    byP1 = {}
    for k, res in results.items():
        byP1.setdefault(tuple(res["P1"]), []).append(res["name"])
    for p1, names in byP1.items():
        if len(names) > 1:
            print(f"  P_1 identico: {sorted(names)}  (P1={list(p1)})")
    for pair in [((2, 2), (2, 3)), ((3, 2), (3, 3))]:
        r1, r2 = results[pair[0]], results[pair[1]]
        assert r1["P1"] == r2["P1"]
    # A != C; B=P1(base); V=P1(U)
    assert results[(1, 2)]["P1"] != results[(1, 3)]["P1"]
    assert results[(2, 2)]["P1"] == results[(2, 3)]["P1"]
    assert results[(3, 2)]["P1"] == results[(3, 3)]["P1"]

    # colapso de isogenia: comprobar que no viene de una permutacion firmada
    print("\nChequeo de equivalencia monomial de redes (3840 transformaciones firmadas):")
    for a, b in [((2, 2), (2, 3)), ((3, 2), (3, 3))]:
        hits = monomial_net_equivalent_count(results[a]["params"], results[b]["params"])
        print(f"  {results[a]['name']} ~ {results[b]['name']}: {hits} equivalencias monomiales")
        assert hits == 0
    print("=> los colapsos base=B y U=V son coincidencias de clase de isogenia (P1 identico),")
    print("   no simetrias de coordenadas firmadas (isomorfismo general queda abierto).")

    # recurrencia de factores entre estratos ya calculados y los 6 miembros
    print("\nFactores irreducibles compartidos entre estratos (Paso 6-9):")
    occ = {}
    def add_occ(label, factors):
        for f in factors:
            occ.setdefault(tuple(f), set()).add(label)
    for case in P6.CASES:
        add_occ(case["name"], case["factors"])
    add_occ(P7.ONE_CROSS["name"], P7.ONE_CROSS["factors"])
    for k, res in results.items():
        add_occ(f"grid_{res['name']}", res["factors"])
    repeated = [(f, sorted(labels)) for f, labels in occ.items() if len(labels) > 1]
    repeated.sort(key=lambda x: (len(x[0]), x[0]))
    for f, labels in repeated:
        print(f"  {list(f)} -> {labels}")
    # coincidencias esperadas (control)
    occ_rev = {tuple(f): set(labels) for f, labels in repeated}
    assert {"grid_U", "grid_V", "d_1_cruzado_no_triangular"} <= occ_rev[(1, 0, 2, 0, 25)]
    assert {"grid_U", "grid_V", "d_1_cruzado_no_triangular"} <= occ_rev[(1, 0, 5)]
    assert {"grid_A", "grid_C"} <= occ_rev[(1, 2, 5)]
    print("=> recurrencias atendidas: [1,0,2,0,25] y [1,0,5] en d y U/V; [1,2,5] en A y C.")

    return results


# ---------------------------------------------------------------------------
# SECCION 2: invariantes de Galois de los cuarticos de la familia
# ---------------------------------------------------------------------------
def legendre(a, q):
    a %= q
    if a == 0:
        return 0
    v = pow(a, (q - 1) // 2, q)
    return 1 if v == 1 else -1


def is_rational_square(x):
    x = Fraction(x)
    if x < 0:
        return False
    num, den = x.numerator, x.denominator
    rn, rd = isqrt(num), isqrt(den)
    return rn * rn == num and rd * rd == den


def factor_int(n):
    n = abs(int(n))
    out = {}
    d = 2
    while d * d <= n:
        while n % d == 0:
            out[d] = out.get(d, 0) + 1
            n //= d
        d += 1 if d == 2 else 2
    if n > 1:
        out[n] = out.get(n, 0) + 1
    return out


def fmt_factor_int(n):
    fs = factor_int(n)
    if not fs:
        return "1"
    return " * ".join(f"{p}^{e}" if e > 1 else str(p) for p, e in sorted(fs.items()))


def disc_monic_quartic(b, c, d, e):
    return (256 * e ** 3 - 192 * b * d * e ** 2 - 128 * c ** 2 * e ** 2
            + 144 * c * d ** 2 * e - 27 * d ** 4 + 144 * b ** 2 * c * e ** 2
            - 6 * b ** 2 * d ** 2 * e - 80 * b * c ** 2 * d * e + 18 * b * c * d ** 3
            + 16 * c ** 4 * e - 4 * c ** 3 * d ** 2 - 27 * b ** 4 * e ** 2
            + 18 * b ** 3 * c * d * e - 4 * b ** 3 * d ** 3 - 4 * b ** 2 * c ** 3 * e
            + b ** 2 * c ** 2 * d ** 2)


def frac_poly_eval(coeffs, x):
    val = Fraction(0)
    for c in reversed(coeffs):
        val = val * x + c
    return val


def div_linear_frac(coeffs, r):
    """Divide un polinomio (asc) por (x - r), exacto en Q."""
    q, rem = poly_div_exact(coeffs, [-r, 1])
    assert all(x == 0 for x in rem)
    while len(q) > 1 and q[-1] == 0:
        q.pop()
    return q


def rational_roots_cubic(coeffs):
    """Todos los racionales r con P(r)=0 (coeffs asc, grado 3, Fractions)."""
    # lcm de denominadores
    den = 1
    for x in coeffs:
        a, b = den, x.denominator
        while b:
            a, b = b, a % b
        den = den // a * x.denominator
    ints = [int(x * den) for x in coeffs]
    while ints and ints[-1] == 0:
        ints.pop()
    assert ints and len(ints) - 1 == 3
    lead = ints[-1]
    const = ints[0]
    roots = set()
    if const == 0:
        roots.add(Fraction(0))
        return roots
    for pdiv in divisors_pos(const):
        for qdiv in divisors_pos(lead):
            for sp in (1, -1):
                r = Fraction(sp * pdiv, qdiv)
                if r in roots:
                    continue
                if frac_poly_eval(ints, r) == 0:
                    roots.add(r)
    return roots


def cubic_factor_type(coeffs):
    """Devuelve (tipo, raices, discriminante_cuadratica_residual) para cubica monica."""
    roots = rational_roots_cubic(coeffs)
    R = list(coeffs)
    for r in sorted(roots):
        while len(R) > 1 and frac_poly_eval(R, r) == 0:
            R = div_linear_frac(R, r)
    if len(R) - 1 == 0:
        return "split3", sorted(roots), None
    if len(R) - 1 == 2:
        # R asc [q0,q1,q2]
        disc_q = R[1] * R[1] - 4 * R[0] * R[2]
        return "lin_quad", sorted(roots), disc_q
    if len(R) - 1 == 3:
        return "irreducible", sorted(roots), None
    raise AssertionError(("cubic_factor_type", R, roots))


def section2():
    print("\n" + "=" * 78)
    print("SECCION 2 — invariantes de Galois de los 5 cuarticos de la familia")
    print("=" * 78)
    print("Cuarticos irreducibles que aparecen en Paso 6-9:")
    QUARTS = [
        ("Q1", [1, 0, 4, 0, 25], "a_disjuntas; bloque 4", [(6, -14)]),
        ("Q2", [1, -4, 12, -20, 25], "a_disjuntas; bloque 4", None),
        ("Q3", [1, 0, 2, 0, 25], "d_1_cruzado y U/V; bloque 4", [(2, -3)]),
        ("Q4", [1, -1, 0, -5, 25], "c_ciclo+arista; bloque 4", None),
        ("Q5", [1, -2, 5, -10, 25], "U/V; sumando 4 dentro del bloque 8", None),
    ]

    summary = []
    for label, f, origin, laws in QUARTS:
        print("\n" + "-" * 78)
        print(f"{label} = {f}   ({origin})")
        print("-" * 78)
        assert len(f) == 5 and f[4] == 25 and f[0] == 1
        kind_cert, val_cert = P6.irreducible_factor_certificate(f)
        assert kind_cert is not None
        cert = f"mod {val_cert}" if kind_cert == "mod" else "Q (prueba exacta por divisores)"
        print("irreducible en Q:", cert)

        # autoreciproco bajo T -> 1/(5T): c4=25 c0, c3=5 c1
        assert f[4] == 25 * f[0] and f[3] == 5 * f[1]
        print("autoreciproco: c4 = 25*c0 y c3 = 5*c1  => Gal <= D4 (centralizador de (12)(34))")

        # P(T) = T^2 * QY(5T + 1/T)
        c1, c2 = f[1], f[2]
        QY = [c2 - 10, c1, 1]
        disc_QY = c1 * c1 - 4 * (c2 - 10)
        assert QY[2] == 1
        assert disc_QY > 0 and not is_rational_square(Fraction(disc_QY))
        print(f"factorizacion T^2 QY(5T+1/T): QY(Y) = Y^2 + ({c1})Y + ({c2-10}), disc(QY) = {disc_QY}")

        # monica
        b = Fraction(f[3], 25)
        c = Fraction(f[2], 25)
        d = Fraction(f[1], 25)
        e = Fraction(f[0], 25)
        disc = disc_monic_quartic(b, c, d, e)
        sq_disc = is_rational_square(disc)
        disc_int = disc * (25 ** 6)
        assert disc_int.denominator == 1
        disc_int = int(disc_int)
        print(f"disc(monica) = {disc} = {fmt_factor_int(disc.numerator)} / {fmt_factor_int(disc.denominator)}")
        print(f"disc(entera, quartic original) = {disc_int} = {fmt_factor_int(disc_int)}")
        print("disc cuadrado en Q:", sq_disc)

        # resolvente cubica: y^3 - c y^2 + (bd-4e)y - (b^2 e + d^2 - 4ce)
        R = [-(b * b * e + d * d - 4 * c * e),
             b * d - 4 * e,
             -c,
             Fraction(1)]
        rtype, roots, quad_disc = cubic_factor_type(R)
        print("resolvente cubica (asc):", [str(x) for x in R], "=>", rtype, "raices racionales:", [str(r) for r in roots])
        if quad_disc is not None:
            print("  discriminante del factor cuadratico del resolvente:", quad_disc,
                  "| cuadrado?", is_rational_square(quad_disc))

        # perfil mod q <= 100
        patterns = {}
        irr = 0
        total = 0
        rows = []
        for q in P6.primes_upto(100):
            degs = P6.factor_degrees_mod(f, q)
            if degs is None:
                continue
            total += 1
            lab = P6.cycle_label(degs)
            patterns[lab] = patterns.get(lab, 0) + 1
            if len(degs) == 1 and degs[0] == 4:
                irr += 1
            rows.append((q, lab))

        if sq_disc:
            # V4: resolvente totalmente escindido; solo 1^4 y 2^2; nunca irreducible mod q
            assert rtype == "split3"
            assert set(patterns) <= {"1^4", "2^2"}
            assert irr == 0
            assert laws is not None
            for q, lab in rows:
                pred = "1^4" if all(legendre(a, q) == 1 and legendre(b2, q) == 1 for a, b2 in laws) else "2^2"
                assert lab == pred, (q, lab, pred)
            gal = "V4"
            print("ley de Legendre verificada para todo q squarefree <= 100:",
                  "1^4 <=>", " y ".join(f"({a}/q)=+1 y ({b2}/q)=+1" for a, b2 in laws), "; si no 2^2")
        else:
            # D4: resolvente lineal x cuadratica irred; aparecen 4 y 1^2*2
            assert rtype == "lin_quad" and quad_disc is not None
            assert "4" in patterns and "1^2*2" in patterns
            assert set(patterns) <= {"1^4", "2^2", "4", "1^2*2"}
            assert irr > 0
            assert is_rational_square(disc / quad_disc)
            gal = "D4"
            print("disc y resolvente-cuadratica definen el MISMO campo cuadratico:",
                  "disc/quad_disc es cuadrado en Q")
        print(f"mod q<=100: {irr}/{total} irreducibles | patrones: {patterns}")
        print("=> Gal =", gal)
        summary.append((label, f, gal, patterns, irr, total, sq_disc))

    print("\n" + "=" * 78)
    print("RESUMEN SECCION 2")
    print("=" * 78)
    for label, f, gal, patterns, irr, total, sq in summary:
        even = (f[1] == 0 and f[3] == 0)
        print(f"{label}: {f} | par(T->-T)={even} | Gal={gal} | mod q<=100: {irr}/{total} irr | {patterns}")
    print("\nLectura de familia:")
    print("- Los 5 cuarticos son autoreciprocos => Gal <= D4.")
    print("- Pares (T->-T simetrico, c1=0): Gal=V4; 0 primos irreducibles mod q<=100 (trampa modular).")
    print("- No pares (c1!=0): Gal=D4; aparecen patrones 4 y 1^2*2; positivo en irreducibles mod q.")
    print("- El mismo grafo (2,2,1) produce un cuartico V4 (Q1) y uno D4 (Q2):")
    print("  el grafo grueso no decide el tipo de Galois; el soporte fino si.")
    print("- En U/V el bloque 8 se parte en dos cuarticos de tipos distintos: Q3 (V4) y Q5 (D4).")


def main():
    print("PASO 9 HZK_113: familia de soportes (4,1), refinamientos e invariantes de Galois")
    section1()
    section2()
    print("\nPASO 9 COMPLETO.")


if __name__ == "__main__":
    main()
