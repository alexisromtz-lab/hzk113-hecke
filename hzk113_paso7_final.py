"""H_ZK_113 / Paso 7: rigidez de la particion 2s_j y sensibilidad por cuadrica.

Python puro (int/Fraction), sin dependencias externas.
Los archivos sellados de Paso 5 y Paso 6 se importan pero no se modifican.
"""

from fractions import Fraction

import hzk112b_falsador_b as base
import hzk113_paso5_4cruzados as H
import hzk113_paso5_final as PF
import hzk113_paso5_lib2 as L2
import hzk113_paso6_final as P6
import hzk113_paso6_tools as T

P = 5


def poly_mul_int(a, b):
    out = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            out[i + j] += x * y
    return out


def can_group_into(fac_degs, blocks):
    fac = list(fac_degs)
    blocks = sorted(blocks, reverse=True)

    def subset_indices(rem, target):
        n = len(rem)
        for mask in range(1, 1 << n):
            s = 0
            idx = []
            for i in range(n):
                if (mask >> i) & 1:
                    s += rem[i]
                    idx.append(i)
            if s == target:
                return idx
        return None

    def bt(bi, rem):
        if bi == len(blocks):
            return not rem
        target = blocks[bi]
        idx = subset_indices(rem, target)
        if idx is None:
            return False
        # probar todos los subconjuntos de esa suma (no solo el primero)
        n = len(rem)
        for mask in range(1, 1 << n):
            s = 0
            chosen = []
            for i in range(n):
                if (mask >> i) & 1:
                    s += rem[i]
                    chosen.append(i)
            if s != target:
                continue
            newrem = [rem[i] for i in range(n) if i not in chosen]
            if bt(bi + 1, newrem):
                return True
        return False

    return bt(0, fac)


def mod_profile(f):
    """Perfil de reduccion mod q para q <= 100 (solo q squarefree, sin bajar grado)."""
    deg = len(f) - 1
    total = 0
    irr = 0
    split_example = None
    split_count = 0
    for q in P6.primes_upto(100):
        degs = P6.factor_degrees_mod(f, q)
        if degs is None:
            continue
        total += 1
        if len(degs) == 1 and degs[0] == deg:
            irr += 1
        else:
            split_count += 1
            if split_example is None:
                split_example = (q, P6.cycle_label(degs))
    return total, irr, split_count, split_example


def analyze_curve(name, desc, params, factors_expect, edges_orig=None):
    print("\n" + "=" * 78)
    print(f"CASO {name}: {desc}")
    print("=" * 78)
    print("PARAMS (plantilla) =", params)

    sq, sv = P6.support_per_quadric_and_var(params)
    print("variables por cuadrica (Q1,Q2,Q3; indices plantilla) =", sq)
    print("apariciones por variable =", sv)
    assert min(sv) >= 2
    print("=> soporte no triangular (cada variable en >=2 cuadricas) OK")

    et = P6.graph_edges_template(params)
    eo = P6.relabel_edges(et, P6.TEMPLATE_TO_ORIG)
    comps = sorted(P6.graph_components_sizes(et), reverse=True)
    print("aristas plantilla =", sorted(et))
    print("aristas etiquetas originales =", eo)
    if edges_orig is not None:
        assert eo == sorted(tuple(e) for e in edges_orig)
    print("componentes =", comps)
    coarse = sorted(2 * s for s in comps)
    print("bloques gruesos por caracteres 2s_j =", coarse)

    glen, steps, powers = PF.verify_smooth_closure(params)
    print(f"Buchberger: len(G)={glen}, pasos={steps}, potencias={powers}")
    assert len(powers) == 5
    print("=> lisa sobre F5bar OK")

    F1, F2 = base.F5q(1), base.F5q(2)
    tab1, tab2 = T.L.bsqrt(F1), T.L.bsqrt(F2)
    n1_fast = T.count_N_fast(F1, params, tab1)
    pts1 = L2.enumerate_points(F1, params)
    assert n1_fast == len(pts1)
    print(f"F5: contador={n1_fast}, enumeracion={len(pts1)} OK")
    n2_enum, sing2 = L2.check_smooth(F2, params)
    n2_fast = T.count_N_fast(F2, params, tab2)
    assert sing2 == 0 and n2_fast == n2_enum
    print(f"F25: contador={n2_fast}, enumeracion={n2_enum}, singulares={sing2} OK")

    Ns = []
    for r in range(1, 6):
        F = base.F5q(r)
        tab = T.L.bsqrt(F)
        Ns.append(T.count_N_fast(F, params, tab))
    print("Ns =", Ns)
    S = [5 ** r + 1 - Ns[r - 1] for r in range(1, 6)]
    print("S_r =", S)
    c, _, e = L2.reconstruct_P1(Ns, P)
    print("e_1..e_5 =", e[1:])
    print("P_1(T) =", c)
    for m in range(0, 6):
        assert c[10 - m] == c[m] * (P ** (5 - m)), m
    print("ecuacion funcional OK")

    prod = [1]
    fac_degs = []
    print("factores:")
    for f in factors_expect:
        prod = poly_mul_int(prod, f)
        fac_degs.append(len(f) - 1)
        kind, val = P6.irreducible_factor_certificate(f)
        assert kind is not None, f"factor sin certificado de irreducibilidad: {f}"
        cert = f"mod {val}" if kind == "mod" else "Q (prueba exacta por divisores)"
        total, irr, split_count, split_ex = mod_profile(f)
        ex = f"{split_ex[0]}:{split_ex[1]}" if split_ex else "ninguno"
        print(f"  deg {len(f)-1}: {f}")
        print(f"    irreducibilidad en Q: {cert}")
        print(f"    reduccion mod q<=100 squarefree: {irr}/{total} irreducibles, {split_count} escindidos; ej {ex}")
    assert prod == c, (prod, c)
    print("producto exacto de factores = P_1(T) OK")
    fac_degs_sorted = sorted(fac_degs)
    print("grados de factores =", fac_degs_sorted)
    for f in factors_expect:
        assert len(f) > 0
    if fac_degs_sorted == coarse:
        print("=> particion EXACTA, igual a 2s_j OK")
        relation = "exacta"
    else:
        assert can_group_into(fac_degs, coarse), (fac_degs_sorted, coarse)
        print("=> REFINAMIENTO de los bloques gruesos 2s_j (cada bloque grueso es suma de factores) OK")
        relation = "refinamiento"

    deg_sf, nreal, nband, A, Asf = H.check_rh_genus5(c, P)
    print(f"RH: A_sf grado={deg_sf}, reales={nreal}, en [0,20]={nband}")
    assert nreal == deg_sf and nband == deg_sf
    print("=> RH exacta OK")

    return {
        "name": name,
        "params": params,
        "edges_orig": eo,
        "comps": comps,
        "coarse": coarse,
        "fac_degs": fac_degs_sorted,
        "relation": relation,
        "Ns": Ns,
        "P1": c,
        "factors": factors_expect,
    }


ONE_CROSS = {
    "name": "d_1_cruzado_no_triangular",
    "desc": "1 arista (x0x1) con soporte no triangular -> residual (Z/2)^3, componentes (2,1,1,1)",
    "edges_orig": [(0, 1)],
    "params": (2, 1, 4, 0, 0, 0, 1, 2, 3, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 2, 4, 2, 4, 4, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0),
    "factors": [[1, 0, 5], [1, 2, 5], [1, 4, 5], [1, 0, 2, 0, 25]],
}

BASE_TREE_PARAMS = P6.CASES[2]["params"]
VARIANTS = [
    {
        "name": "varA_arista_03_Q2aQ1",
        "desc": "mismo grafo (4,1): (0,3) movida de Q2 a Q1 (d03->q03)",
        "params": (3, 4, 2, 1, 0, 0, 3, 2, 4, 0, 0, 0, 0, 0, 0, 4, 0, 0, 4, 4, 3, 2, 4, 2, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0),
        "factors": [[1, 2, 5], [1, -4, 9, -24, 68, -120, 225, -500, 625]],
    },
    {
        "name": "varB_arista_02_Q2aQ3",
        "desc": "mismo grafo (4,1): (0,2) movida de Q2 a Q3 (e02->c02)",
        "params": (3, 4, 2, 0, 0, 0, 3, 2, 4, 1, 0, 0, 0, 0, 0, 0, 0, 0, 4, 4, 3, 2, 4, 2, 0, 4, 0, 0, 0, 0, 0, 0, 0, 0),
        "factors": P6.CASES[2]["factors"],
    },
    {
        "name": "varC_aristas_03y02",
        "desc": "mismo grafo (4,1): (0,3)->Q1 y (0,2)->Q3 simultaneamente",
        "params": (3, 4, 2, 1, 0, 0, 3, 2, 4, 0, 0, 0, 0, 0, 0, 0, 0, 0, 4, 4, 3, 2, 4, 2, 0, 4, 0, 0, 0, 0, 0, 0, 0, 0),
        "factors": [[1, -4, 5], [1, 2, 5], [1, -2, 1, -2, 5, -50, 125]],
    },
]


def main():
    print("PASO 7 HZK_113: rigidez de bloques 2s_j y sensibilidad por cuadrica")
    print("Nota: |W(C5)| = 2^5 * 5! = 32 * 120 = 3840 (order completo del grupo generico).")

    results = {}
    # 1) cuatro representantes de Paso 6 (recalculados y verificados)
    for case in P6.CASES:
        res = analyze_curve(case["name"], case["desc"], case["params"],
                            case["factors"], case["edges_orig"])
        results[case["name"]] = res

    # 2) caso nuevo de 1 termino cruzado no triangular
    res = analyze_curve(ONE_CROSS["name"], ONE_CROSS["desc"], ONE_CROSS["params"],
                        ONE_CROSS["factors"], ONE_CROSS["edges_orig"])
    results[ONE_CROSS["name"]] = res

    # 3) rigidez resumen
    print("\n" + "#" * 78)
    print("RESUMEN RIGIDEZ vs REFINAMIENTO (todos los factores irreducibles en Q)")
    print("#" * 78)
    for res in results.values():
        print(f"{res['name']}: comps={res['comps']} bloques_2s={res['coarse']} "
              f"grados_reales={res['fac_degs']} -> {res['relation']}")

    # 4) sensibilidad: mover aristas entre cuadricas con mismo grafo (4,1)
    base = results["b_arbol_parcial_3"]
    vres = {}
    for v in VARIANTS:
        r = analyze_curve(v["name"], v["desc"], v["params"], v["factors"])
        assert r["edges_orig"] == base["edges_orig"]
        assert r["comps"] == base["comps"] == [4, 1]
        vres[v["name"]] = r

    print("\n" + "#" * 78)
    print("SENSIBILIDAD A LA CUADRICA QUE CONTIENE LAS ARISTAS (mismo grafo (4,1))")
    print("#" * 78)
    print("base (todo Q2):      P1 =", base["P1"], "grados =", base["fac_degs"])
    for v in VARIANTS:
        r = vres[v["name"]]
        print(f"{v['name']}: P1 = {r['P1']} grados = {r['fac_degs']}")
    assert vres["varA_arista_03_Q2aQ1"]["P1"] != base["P1"]
    assert vres["varB_arista_02_Q2aQ3"]["P1"] == base["P1"]
    assert vres["varC_aristas_03y02"]["P1"] != base["P1"]
    assert vres["varA_arista_03_Q2aQ1"]["fac_degs"] == [2, 8]
    assert vres["varB_arista_02_Q2aQ3"]["fac_degs"] == [2, 8]
    assert vres["varC_aristas_03y02"]["fac_degs"] == [2, 2, 6]
    print("=> varA: 8x2 se mantiene, isogenia (P1) cambia")
    print("=> varB: 8x2 se mantiene y P1 es identico al base (misma clase de isogenia)")
    print("=> varC: el bloque 8 se REFINA en 6+2 (perfil 6x2x2); el bloque grueso 8+2 sigue")
    print("\nPASO 7 COMPLETO.")


if __name__ == "__main__":
    main()
