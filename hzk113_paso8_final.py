"""H_ZK_113 / Paso 8: origen del refinamiento 8 -> 6+2 y ley de escision mod q.

Python puro (int/Fraction), sin dependencias externas.
Los archivos sellados de Paso 5, 6 y 7 se importan pero no se modifican.
"""

from fractions import Fraction
from itertools import permutations, product
from math import isqrt

import hzk112b_falsador_b as base
import hzk113_paso5_lib2 as L2
import hzk113_paso6_final as P6
import hzk113_paso6_tools as T

P = 5
PAIRS = [(i, j) for i in range(5) for j in range(i, 5)]


# ---------- utilidades polinomiales ----------
def poly_div_exact_low(a, b):
    """Division exacta de polinomios ascendentes; b[0] != 0."""
    assert b[0] != 0
    af = [Fraction(x) for x in a]
    bf = [Fraction(x) for x in b]
    n, m = len(af) - 1, len(bf) - 1
    assert n >= m
    q = [Fraction(0)] * (n - m + 1)
    r = af[:]
    for k in range(n - m + 1):
        coef = r[k] / bf[0]
        q[k] = coef
        for j in range(m + 1):
            r[k + j] -= coef * bf[j]
    assert all(x == 0 for x in r), r
    assert all(x.denominator == 1 for x in q), q
    return [int(x) for x in q]


def legendre(a, q):
    a %= q
    if a == 0:
        return 0
    return 1 if pow(a, (q - 1) // 2, q) == 1 else -1


def not_square_int(n):
    if n < 0:
        return True
    r = isqrt(n)
    return r * r != n


# ---------- simetrias monomiales en W(C_5) ----------
def quad_vectors(params):
    """Cada cuadrica como vector de 15 coeficientes monomiales x_i x_j (i<=j)."""
    out = []
    for terms in P6.quadrics_terms(params):
        d = {p: 0 for p in PAIRS}
        for i, j, c in terms:
            c %= P
            if c == 0:
                continue
            key = (min(i, j), max(i, j))
            d[key] = (d[key] + c) % P
        out.append(tuple(d[p] for p in PAIRS))
    return out


def rref_basis_15(rows):
    rows = [list(r) for r in rows]
    r = 0
    pivots = []
    for col in range(15):
        piv = None
        for i in range(r, len(rows)):
            if rows[i][col] % P:
                piv = i
                break
        if piv is None:
            continue
        rows[r], rows[piv] = rows[piv], rows[r]
        inv = pow(rows[r][col] % P, P - 2, P)
        rows[r] = [(x * inv) % P for x in rows[r]]
        for i in range(len(rows)):
            if i != r and rows[i][col] % P:
                f = rows[i][col] % P
                rows[i] = [(x - f * y) % P for x, y in zip(rows[i], rows[r])]
        pivots.append(col)
        r += 1
        if r == len(rows):
            break
    return rows[:r], pivots


def in_rowspace_15(v, rref_rows, pivots):
    v = [x % P for x in v]
    for row, piv in zip(rref_rows, pivots):
        if v[piv]:
            f = v[piv]
            v = [(x - f * y) % P for x, y in zip(v, row)]
    return all(x == 0 for x in v)


def transform_quad_vector(v, perm, signs):
    """Q(Px) con (Px)_i = signs[i] * x_{perm[i]}."""
    d = {p: 0 for p in PAIRS}
    for idx, p in enumerate(PAIRS):
        c = v[idx]
        if c == 0:
            continue
        i, j = p
        pi, pj = perm[i], perm[j]
        a, b = min(pi, pj), max(pi, pj)
        sgn = 1 if i == j else (signs[i] * signs[j]) % P
        key = (a, b)
        d[key] = (d[key] + c * sgn) % P
    return tuple(d[p] for p in PAIRS)


def monomial_net_stabilizer(params):
    """Simetrias firmadas de coordenadas que preservan span(Q1,Q2,Q3)."""
    qv = quad_vectors(params)
    rref, pivots = rref_basis_15(list(qv))
    assert len(rref) == 3
    found = {}
    for perm in permutations(range(5)):
        for signs in product((1, 4), repeat=5):  # 1 y -1 mod 5
            Pm = [[0] * 5 for _ in range(5)]
            for i in range(5):
                Pm[i][perm[i]] = signs[i]
            ok = True
            for v in qv:
                if not in_rowspace_15(transform_quad_vector(v, perm, signs),
                                      rref, pivots):
                    ok = False
                    break
            if ok:
                key = tuple(tuple(row) for row in Pm)
                negkey = tuple(tuple((-x) % P for x in row) for row in Pm)
                canon = min(key, negkey)
                found[canon] = (perm, signs)
    return found, qv


# ---------- cociente E = C/sigma (x4 -> -x4) ----------
def quotient_model(params):
    """Elimina z = x4^2 de las tres cuadricas; devuelve 2 cuadricas en x0..x3."""
    Qs = P6.quadrics_terms(params)
    A, zc = [], []
    for terms in Qs:
        co, z = {}, 0
        for i, j, c in terms:
            c %= P
            if c == 0:
                continue
            if i == 4 or j == 4:
                assert i == j == 4, (i, j, c)
                z = c
            else:
                key = (min(i, j), max(i, j))
                co[key] = (co.get(key, 0) + c) % P
        A.append({k: v for k, v in co.items() if v % P})
        zc.append(z % P)
    assert zc[0] != 0 and zc[1] != 0 and zc[2] != 0

    def comb(t1, c1, t2, c2):
        r = {}
        for k, v in t1.items():
            r[k] = (r.get(k, 0) + c1 * v) % P
        for k, v in t2.items():
            r[k] = (r.get(k, 0) + c2 * v) % P
        return {k: v for k, v in r.items() if v % P}

    # z = -A1/zc0 ; zc0*A2 - zc1*A1 = 0 y zc0*A3 - zc2*A1 = 0
    R1 = comb(A[1], zc[0], A[0], -zc[1])
    R2 = comb(A[2], zc[0], A[0], -zc[2])
    return R1, R2


def eval_form4(F, R, x):
    add, mul, sq = F.add_enc, F.mul, F.sq
    tot = 0
    for (i, j), c in R.items():
        if i == j:
            term = mul(c % P, sq[x[i]])
        else:
            term = mul(c % P, mul(x[i], x[j]))
        tot = add(tot, term)
    return tot


def count_curve_points(Rs, F):
    q = F.q
    cnt = 0
    for k0 in range(4):
        x = [0, 0, 0, 0]
        x[k0] = 1
        for tail in product(range(q), repeat=3 - k0):
            for idx, v in enumerate(tail):
                x[k0 + 1 + idx] = v
            if all(eval_form4(F, R, x) == 0 for R in Rs):
                cnt += 1
    return cnt


# ---------- datos de las cuatro curvas ----------
BASE_TREE = P6.CASES[2]["params"]
_vA = list(BASE_TREE)
_vA[3] = 1
_vA[9] = 0
_vB = list(BASE_TREE)
_vB[25] = 4
_vB[15] = 0
_vC = list(BASE_TREE)
_vC[3] = 1
_vC[9] = 0
_vC[25] = 4
_vC[15] = 0

F_OCT_BASE = [1, -3, 8, -21, 58, -105, 200, -375, 625]
F_OCT_A = [1, -4, 9, -24, 68, -120, 225, -500, 625]
F_SEXT_C = [1, -2, 1, -2, 5, -50, 125]

CASES_P8 = [
    ("base", tuple(BASE_TREE),
     [[1, 1, 5], F_OCT_BASE],
     [1, -2, 10, -28, 77, -152, 385, -700, 1250, -1250, 3125]),
    ("A", tuple(_vA),
     [[1, 2, 5], F_OCT_A],
     [1, -2, 6, -26, 65, -104, 325, -650, 750, -1250, 3125]),
    ("B", tuple(_vB),
     [[1, 1, 5], F_OCT_BASE],
     [1, -2, 10, -28, 77, -152, 385, -700, 1250, -1250, 3125]),
    ("C", tuple(_vC),
     [[1, -4, 5], [1, 2, 5], F_SEXT_C],
     [1, -4, 7, -18, 56, -124, 280, -450, 875, -2500, 3125]),
]


def section1():
    print("=" * 78)
    print("SECCION 1 — H^0(K_C), accion del grupo residual y bloques 2s_j")
    print("=" * 78)
    print("Para cada curva: Q_i se leen en coordenadas plantilla; x4 es la")
    print("variable aislada del grafo (4,1) y sigma = diag(1,1,1,1,-1).")
    print("Residuo: omega_i = x_i Res(Omega/(Q1 Q2 Q3)); sigma^*(omega_i) =")
    print("-eps_i * det(sigma) * omega_i = -eps_i * omega_i (det sigma = -1,")
    print("matriz inducida en las Q = I). Asi dim H^0(K_C)^+ = 1 (omega_4)")
    print("y dim H^0(K_C)^- = 4 (omega_0..omega_3); bloques 2s_j = (2, 8).")
    print()

    summary = {}
    for name, params, factors, p1_expected in CASES_P8:
        print("-" * 78)
        print(f"CASO {name}")
        print("-" * 78)

        # a) estructura de la curva desde las cuadricas
        Qs = P6.quadrics_terms(params)
        z4 = [(i, j, c) for terms in Qs for (i, j, c) in terms
              if c % P and (i == 4 or j == 4)]
        assert z4 and all(i == j == 4 for i, j, _ in z4)
        Qs_no4 = [[(i, j, c) for (i, j, c) in terms if c % P and i != 4 and j != 4]
                  for terms in Qs]
        print("x4 aparece solo en x4^2 en Q1,Q2,Q3 => sigma = diag(1,1,1,1,-1) OK")

        et = P6.graph_edges_template(params)
        eo = P6.relabel_edges(et, P6.TEMPLATE_TO_ORIG)
        comps = sorted(P6.graph_components_sizes(et), reverse=True)
        assert comps == [4, 1], comps
        print("aristas plantilla =", sorted(et),
              "| originales =", eo, "| componentes =", comps)

        # b) simetrias monomiales
        stab, _ = monomial_net_stabilizer(params)
        print(f"Aut(C) ∩ W(C_5) (matrices mod +-I): {len(stab)} elementos")
        ident = tuple(tuple(1 if i == j else 0 for j in range(5))
                      for i in range(5))
        sigma_mat = tuple(tuple(4 if i == j == 4 else (1 if i == j else 0)
                                for j in range(5)) for i in range(5))
        for key in stab:
            if key != ident:
                print("   no trivial:", [list(r) for r in key])
        assert len(stab) == 2
        nontriv = [k for k in stab if k != ident]
        assert len(nontriv) == 1
        assert nontriv[0] == sigma_mat, nontriv[0]
        print("   => solo {id, sigma}: sin simetria de coordenadas adicional")
        print()

        # c) recalculo de P_1(T) por conteo de puntos
        Ns = []
        for r in range(1, 6):
            F = base.F5q(r)
            tab = T.L.bsqrt(F)
            Ns.append(T.count_N_fast(F, params, tab))
        c, S, e = L2.reconstruct_P1(Ns, P)
        assert c == p1_expected, (name, c)
        for m in range(6):
            assert c[10 - m] == c[m] * (P ** (5 - m))
        print("Ns =", Ns)
        print("S_r =", S)
        print("P_1(T) =", c)

        # d) certificados de los factores y producto exacto
        prod = [1]
        for f in factors:
            prod = P6.poly_mul_int(prod, f)
            cert = P6.irreducible_factor_certificate(f)
            assert cert[0] is not None, (name, f, cert)
        assert prod == c
        fd = sorted(len(f) - 1 for f in factors)
        print("factores (ascendentes):")
        for f in factors:
            cert = P6.irreducible_factor_certificate(f)
            lab = f"mod {cert[1]}" if cert[0] == "mod" else "Q (divisores)"
            print(f"   deg {len(f)-1}: {f}   [irreducible: {lab}]")
        print("grados de factores reales =", fd,
              "| bloques gruesos 2s_j = [2, 8]")

        # e) cociente E = C/sigma: P_inv (grado 2) por conteo directo
        R1, R2 = quotient_model(params)
        F1, F2 = base.F5q(1), base.F5q(2)
        N1E = count_curve_points([R1, R2], F1)
        N2E = count_curve_points([R1, R2], F2)
        aE = P + 1 - N1E
        assert P * P + 1 - N2E == aE * aE - 2 * P
        PE = [1, -aE, P]
        print("E = C/sigma (interseccion de 2 cuadricas en P^3):")
        print("   |E(F5)| =", N1E, "| |E(F25)| =", N2E,
              "| traza =", aE, "| P_E =", PE)
        PP = poly_div_exact_low(c, PE)
        # comprobar que PE es exactamente uno de los factores
        assert PE in factors, (name, PE, factors)
        rem = [f for f in factors if f != PE]
        prod_rem = [1]
        for f in rem:
            prod_rem = P6.poly_mul_int(prod_rem, f)
        assert prod_rem == PP
        rem_degs = sorted(len(f) - 1 for f in rem)
        print("P_inv  = P_E                 =", PE, " (grado 2, bloque 2 = s=1)")
        print("P_anti = P_1 / P_E           =", PP)
        print("         factores en P_anti  :",
              [(len(f) - 1, f) for f in rem])
        print("         grados P_anti       =", rem_degs)

        split_block = None
        if rem_degs == [8]:
            outcome = "bloque 8 exacto (irreducible)"
        else:
            assert rem_degs == [2, 6], rem_degs
            outcome = "bloque 8 REFINA en 2 + 6"
            split_block = "8 -> 2+6"
        print("=> resultado:", outcome)
        if split_block:
            print("   el 2 que sale del bloque 8 es",
                  [f for f in rem if len(f) - 1 == 2][0],
                  "(traza =", -([f for f in rem if len(f) - 1 == 2][0][1]), ")")
        summary[name] = (PE, rem_degs, outcome)

    print()
    print("=" * 78)
    print("RESUMEN SECCION 1")
    print("=" * 78)
    print("caso | bloque 2 = s=1 (inv, E=C/sigma) | bloque 8 = s=4 (anti, Prym) | resultado")
    for name, _, _, _ in CASES_P8:
        PE, rem_degs, outcome = summary[name]
        print(f"{name:4s} | P_E={PE}                | grados(P_anti)={rem_degs}        | {outcome}")
    for name in ("base", "A", "B"):
        assert summary[name][1] == [8]
    assert summary["C"][1] == [2, 6]
    print()
    print("Conclusion: en los cuatro miembros el bloque 2 (s=1, subespacio")
    print("invariante dim 1 = span{omega_4}, cociente E=C/sigma) queda")
    print("irreducible. En C el bloque 8 (s=4, subespacio anti-invariante")
    print("dim 4 = span{omega_0..omega_3}, Prym) se parte exactamente en 2+6:")
    print("dentro del Prym hay un sumando racional de dimension 1 (factor")
    print("deg 2) y otro de dimension 3 (factor deg 6). No aparece simetria")
    print("monomial adicional: el refinamiento es una escision de isogenias")
    print("del Prym, no un nuevo automorfismo de coordenadas en W(C_5).")


def section2():
    print()
    print("=" * 78)
    print("SECCION 2 — escision mod q de los cuarticos 25T^4 + c T^2 + 1")
    print("=" * 78)
    quartics = [
        ("f1 = 1 + 4T^2 + 25T^4", [1, 0, 4, 0, 25], 6, -14, (6, -14)),
        ("f2 = 1 + 2T^2 + 25T^4", [1, 0, 2, 0, 25], 8, -12, (2, -3)),
    ]
    for label, f, a2, disc, chars in quartics:
        print("-" * 78)
        print(label)
        print("-" * 78)
        # identidad (5T^2)^2 + cT^2 + 1 = (5T^2 + sqrt(a2) T + 1)(5T^2 - sqrt(a2) T + 1)
        ccoef = f[2]
        assert 10 - a2 == ccoef
        print(f"identidad: (5T^2 + sqrt({a2})T + 1)(5T^2 - sqrt({a2})T + 1)")
        print(f"           = 25T^4 + (10 - {a2})T^2 + 1 = {label}")
        print(f"discriminante de cada cuadratica = {a2}-20 = {a2-20} ({disc})")
        # campo de escision biquadratico
        if label.startswith("f1"):
            q1, q2 = 6, -14
            assert not_square_int(q1) and not_square_int(q2) and not_square_int(q1 * q2)
            print("campo de escision = Q(sqrt(6), sqrt(-14))  (biquadratico, grado 4)")
        else:
            q1, q2 = 2, -3
            assert not_square_int(q1) and not_square_int(q2) and not_square_int(q1 * q2)
            print("campo de escision = Q(sqrt(2), sqrt(-3))   (biquadratico, grado 4)")
        print("Gal(f/Q) = V4 = (Z/2)^2, regular sobre las 4 raices.")
        print("Sobre pares reciprocas (alpha -> 1/(5 alpha)) y signo (T->-T):")
        print("  V4 = { (0,0), (1,1) } (signos diagonales = escalares) x S2")
        print("  elementos no identidad con tipo de ciclo 2^2; nunca 4 ni 1^2*2")
        print("  (el subgrupo de signos (Z/2)^2 daria 1^2*2 y queda EXCLUIDO)")
        print()

        # verificacion para q <= 100
        rows = []
        excluded = []
        for q in P6.primes_upto(100):
            degs = P6.factor_degrees_mod(f, q)
            if degs is None:
                excluded.append(q)
                continue
            ch = tuple(legendre(a, q) for a in chars)
            pred = (1, 1, 1, 1) if all(v == 1 for v in ch) else (2, 2)
            ok = (degs == pred)
            assert ok, (label, q, degs, ch, pred)
            rows.append((q, degs, ch))
        from collections import Counter
        cnt = Counter(P6.cycle_label(d) for _, d, _ in rows)
        print("q <= 100: excluidos (primo divide disc/lider):", excluded)
        print("q squarefree verificados:", len(rows),
              "| patrones:", dict(cnt))
        assert set(cnt) <= {"1^4", "2^2"}, cnt
        print("primos con escision completa 1^4:",
              [q for q, d, _ in rows if d == (1, 1, 1, 1)])
        print("ejemplo de 2^2:", [q for q, d, _ in rows if d == (2, 2)][0],
              "| ejemplo de 1^4:", [q for q, d, _ in rows if d == (1, 1, 1, 1)][0])
        law = " y ".join(f"({a}/q)=+1" for a in chars)
        print(f"ley: 1^4 <=> {law}; en otro caso 2^2 (nunca 4 ni 1^2*2)")
        # comprobar que todas las filas cuadran con la ley
        assert all((d == (1, 1, 1, 1)) == all(v == 1 for v in ch)
                   for _, d, ch in rows)
        print("=> ley de residuos cuadraticos verificada para todo q squarefree <= 100")
        print()

    print("=" * 78)
    print("RESUMEN SECCION 2")
    print("=" * 78)
    print("Los dos cuarticos son bicuadraticos con Gal = V4 y escision gobernada")
    print("por DOS caracteres cuadraticos independientes (Ley de Legendre).")
    print("No hay ley de residuos bicuadraticos/cuartiles: V4 tiene exponente 2.")
    print("V4 se realiza dentro de W(C_2) <= W(C_5) como el subgrupo de signos")
    print("diagonales (escalares) x S2; el subgrupo de los cuatro signos queda")
    print("descartado por los datos (no aparece 1^2*2 en ningun primo).")


def main():
    print("PASO 8 HZK_113: origen de 8->6+2 y escision mod q de los cuarticos")
    section1()
    section2()
    print("\nPASO 8 COMPLETO.")


if __name__ == "__main__":
    main()
