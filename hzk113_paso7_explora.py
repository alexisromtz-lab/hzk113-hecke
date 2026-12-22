import random
import hzk113_paso6_final as P6
import hzk113_paso6_tools as T
import hzk113_paso5_final as PF
import hzk113_paso5_lib2 as L2
import hzk112b_falsador_b as base
import sympy as sp

BASE_TREE = (3, 4, 2, 0, 0, 0, 3, 2, 4, 1, 0, 0, 0, 0, 0, 4, 0, 0, 4, 4, 3, 2, 4, 2, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0)

def variant_params():
    out = {}
    vA = list(BASE_TREE); vA[3] = 1; vA[9] = 0
    out["A_03_Q2toQ1"] = tuple(vA)
    vB = list(BASE_TREE); vB[25] = 4; vB[15] = 0
    out["B_02_Q2toQ3"] = tuple(vB)
    vC = list(BASE_TREE); vC[3] = 1; vC[9] = 0; vC[25] = 4; vC[15] = 0
    out["C_03y02"] = tuple(vC)
    return out

def analyze(label, params, verify_closure=False):
    print("\n===", label, "===")
    print("PARAMS=", params)
    sq, sv = P6.support_per_quadric_and_var(params)
    print("supports:", sq, sv)
    edges = P6.graph_edges_template(params)
    print("edges template:", sorted(edges), "orig:", P6.relabel_edges(edges, P6.TEMPLATE_TO_ORIG),
          "comps:", P6.graph_components_sizes(edges))
    F2 = base.F5q(2)
    n2, sing2 = L2.check_smooth(F2, params)
    print("F25 n", n2, "sing", sing2)
    if sing2:
        return None
    if verify_closure:
        glen, steps, powers = PF.verify_smooth_closure(params)
        print("Buchberger len", glen, "steps", steps, "powers", powers)
    Ns = []
    for r in range(1, 6):
        F = base.F5q(r); tab = T.L.bsqrt(F)
        Ns.append(T.count_N_fast(F, params, tab))
    c, _, e = L2.reconstruct_P1(Ns, 5)
    print("Ns=", Ns)
    print("P1=", c)
    x = sp.symbols('x')
    poly = sum(c[i]*x**i for i in range(len(c)))
    fac = sp.factor_list(poly, modulus=None)
    print("sympy factors:", fac)
    return c

def search_one_cross(seed=0, max_tries=500):
    rng = random.Random(seed)
    for it in range(max_tries):
        params = [0]*34
        for idx in [0,1,2,6,7,8,19,21,22,23]:  # q00,q33,q44,d00,d33,d44 and c diag later
            params[idx] = rng.randint(1,4)
        params[20] = rng.randint(1,4)  # c11
        params[18] = rng.randint(1,4)  # e12 only cross
        params = tuple(params)
        if min(P6.support_per_quadric_and_var(params)[1]) < 2:
            continue
        F2 = base.F5q(2)
        n2, sing2 = L2.check_smooth(F2, params)
        if sing2:
            continue
        try:
            glen, steps, powers = PF.verify_smooth_closure(params)
        except Exception:
            continue
        if len(powers) != 5:
            continue
        Ns = []
        for r in range(1, 6):
            F = base.F5q(r); tab = T.L.bsqrt(F)
            Ns.append(T.count_N_fast(F, params, tab))
        c, _, e = L2.reconstruct_P1(Ns, 5)
        x = sp.symbols('x')
        poly = sum(c[i]*x**i for i in range(len(c)))
        fac = sp.factor_list(poly, modulus=None)
        degs = []
        ok = True
        for f, mult in fac[1]:
            deg = sp.degree(f, x)
            degs += [deg]*mult
            if mult != 1:
                ok = True
            coeffs = [int(sp.Poly(f, x).nth(i)) for i in range(deg+1)]
            # primitive normalization irrelevant for cert? leading maybe negative; take abs/sign
            if coeffs[-1] < 0:
                coeffs = [-cc for cc in coeffs]
            cert = P6.irreducible_factor_certificate(coeffs)
            print("  candidate it", it, "deg", deg, "cert", cert, "coeffs", coeffs)
        print("candidate it", it, "degs", sorted(degs))
        print("Ns=", Ns)
        print("P1=", c)
        print("PARAMS_one=", params)
        if sorted(degs) == [2,2,2,4]:
            print("FOUND one-cross candidate")
            break

if __name__ == "__main__":
    for name, prm in variant_params().items():
        analyze(name, prm, verify_closure=True)
    print("\n--- search one cross ---")
    search_one_cross(seed=7, max_tries=300)
