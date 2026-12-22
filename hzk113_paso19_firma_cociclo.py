"""H_ZK_113 / Paso 19: firma espectral de las tres geometrias de cociclo.

Prediccion preregistrada (PASO 19):
  D4/ru2/rv0 se parte en tres orientaciones segun rel(d1) in {(1,0),(0,1),(1,1)}.
  - Diagonal (1,0): P8 reducible en Q+*Q-, perfil de P8 NO regular.
  - Cruzada (0,1) y Central (1,1): P8 irreducible, perfil regular de D4
    {1^8:1/8, 2^4:5/8, 4^2:2/8} (misma marginal).
  - g_d(Z)=f(Z^2+4ell)=Z^4-(s-8ell)Z^2+q:
      Diagonal/Cruzada -> Gal(g_d)=D4 (orden 8, hay 4-ciclos);
      Central          -> Gal(g_d)=V4 (orden 4, solo 1^4 y 2^2).

Mide: factor(P8), factor(g_d), Gal(g_d) exacto (sympy) y Chebotarev de
ambos polinomios sobre primos q<=N, comparado con la prediccion del modelo
exacto (ModelL para P8, grupo de sympy para g_d).
"""
from collections import Counter
from fractions import Fraction
import sympy as sp

import hzk113_paso16_generalizacion as P16
import hzk113_paso18_cociclo as P18
import hzk113_paso6_final as P6
import hzk113_paso15_familias as P15

ELL = 5
NPRIMES = 2000
BOX_S = range(-25, 26)
BOX_P = range(-36, 37)


def find_reps():
    found = {}
    for s in BOX_S:
        for p in BOX_P:
            a = P16.kummer_l(s, p, ELL)
            if a is None or a["gtype"] != "D4" or a["rv"] != 0:
                continue
            rel = P18.relations(a["K"], a["d1"], a["u1"], a["u2"])
            if rel not in found:
                found[rel] = (s, p, a)
    return found


def P8_asc(s, p):
    return P16.P8_l(s, p, ELL)


def gd_asc(s, p):
    return [p - 4 * ELL * s + 16 * ELL * ELL, 0, -(s - 8 * ELL), 0, 1]


def as_expr(coeffs_asc, x):
    return sum(c * x ** i for i, c in enumerate(coeffs_asc))


def cycle_label(degs):
    return P15.label_parts(tuple(sorted(degs, reverse=True)))


def tally(coeffs, primes):
    obs = Counter()
    tot = 0
    for q in primes:
        degs = P6.factor_degrees_mod(coeffs, q)
        if degs is None:
            continue
        tot += 1
        obs[cycle_label(degs)] += 1
    return obs, tot


def predicted_p8(s, p):
    M = P16.ModelL(s, p, ELL)
    perms = set(M.group_perms())
    c = Counter(P15.permutation_type(pp) for pp in perms)
    return {P15.label_parts(k): v for k, v in c.items()}, len(perms)


def predicted_gd(s, p):
    Z = sp.symbols("Z")
    try:
        G, _ = __import__(
            "sympy.polys.numberfields.galoisgroups",
            fromlist=["galois_group"]).galois_group(
                sp.Poly(as_expr(gd_asc(s, p), Z), Z))
    except Exception as exc:
        return None, None, f"{type(exc).__name__}: {exc}"
    c = Counter(P15.permutation_type(tuple(p)) for p in G.elements)
    return {P15.label_parts(k): v for k, v in c.items()}, G.order(), None


def chi2(obs, tot, pred, npred):
    keys = set(obs) | set(pred)
    val = 0.0
    for k in keys:
        exp = tot * pred.get(k, 0) / npred
        o = obs.get(k, 0)
        if exp > 0:
            val += (o - exp) ** 2 / exp
        elif o > 0:
            val = float("inf")
    return val


def show(tag, s, p, a, rel, primes):
    q = a["q0"]
    qp = Fraction(q, p) if p else None
    Z, T = sp.symbols("Z"), sp.symbols("T")
    print("=" * 78)
    print(f"{tag}: (s,p)=({s},{p}) ell={ELL} Delta={a['Delta']} q={q} "
          f"q/p={qp} ru={a['ru']} rv={a['rv']} |Gal(P8)|={a['total']}")
    qs = int(round(q ** 0.5)) if q >= 0 else -1
    r = q / p if p else -1
    qps = int(round(r ** 0.5)) if r >= 0 else -1
    rama = ("q_sq" if qs >= 0 and qs * qs == q else
            "q/p_sq" if qps >= 0 and qps * qps * p == q else "none")
    print(f"  rel(d1)={rel}  rama={rama}")
    print(f"  P8 = {sp.factor_list(as_expr(P8_asc(s, p), T))}")
    print(f"  g_d= {sp.factor_list(as_expr(gd_asc(s, p), Z))}")

    predP8, nP8 = predicted_p8(s, p)
    obsP8, totP8 = tally(P8_asc(s, p), primes)
    print(f"  P8  |Gal|={nP8} chi2={chi2(obsP8, totP8, predP8, nP8):.2f} n={totP8}")
    print(f"    pred: {dict(sorted(predP8.items()))}")
    print(f"    obs : {dict(sorted(obsP8.items()))}")

    predG, nG, err = predicted_gd(s, p)
    obsG, totG = tally(gd_asc(s, p), primes)
    if err:
        print(f"  g_d Gal: ERROR {err}")
    else:
        print(f"  g_d |Gal|={nG} chi2={chi2(obsG, totG, predG, nG):.2f} n={totG}")
        print(f"    pred: {dict(sorted(predG.items()))}")
        print(f"    obs : {dict(sorted(obsG.items()))}")
    return obsP8, totP8, obsG, totG, nG


def pooled_chi(a, b):
    (oa, ta), (ob, tb) = a, b
    n = ta + tb
    val = 0.0
    for k in set(oa) | set(ob):
        pooled = (oa.get(k, 0) + ob.get(k, 0)) / n
        for o, t in ((oa, ta), (ob, tb)):
            e = pooled * t
            if e > 0:
                val += (o.get(k, 0) - e) ** 2 / e
    return val


def main():
    reps = find_reps()
    print("representantes hallados para D4/ru2/rv0 (ell=%d):" % ELL)
    for rel, (s, p, a) in sorted(reps.items()):
        print(f"  rel={rel} -> ({s},{p})")
    primes = P6.primes_upto(NPRIMES)
    names = {(1, 0): "DIAGONAL", (0, 1): "CRUZADA", (1, 1): "CENTRAL"}
    out = {}
    for rel, (s, p, a) in sorted(reps.items()):
        out[rel] = show(names.get(rel, str(rel)), s, p, a, rel, primes)
    a = P16.kummer_l(-12, 8, ELL)
    out[("testigo", -12, 8)] = show(
        "TESTIGO CRUZADO (-12,8)", -12, 8, a,
        P18.relations(a["K"], a["d1"], a["u1"], a["u2"]), primes)
    a = P16.kummer_l(20, -80, ELL)
    out[("testigo", 20, -80)] = show(
        "TESTIGO DIAGONAL (20,-80)", 20, -80, a,
        P18.relations(a["K"], a["d1"], a["u1"], a["u2"]), primes)

    diag, cru, cen = out[((1, 0),)], out[((0, 1),)], out[((1, 1),)]
    pp = {rel: predicted_p8(*spv)[0] for rel, spv in
          ((((1, 0),), (-22, 5)), (((0, 1),), (-24, 2)),
           (((1, 1),), (-20, -16)))}
    print("\n" + "=" * 78)
    print("VEREDICTO PREREGISTRADO")
    print("=" * 78)
    print("1. P8 diagonal reducible y cruzada/central irreducibles:",
          "OK" if diag[0] and cru[0] and cen[0] else "REVISAR")
    print("2. P8 marginal cruzada == central (modelo exacto):",
          "OK" if pp[((0, 1),)] == pp[((1, 1),)] else "DIFIEREN")
    print("   pred cruzada:", pp[((0, 1),)])
    print("   pred central:", pp[((1, 1),)])
    print("3. P8 diagonal != regular:",
          "OK" if pp[((1, 0),)] != pp[((0, 1),)] else "COLISION")
    print("   pred diagonal:", pp[((1, 0),)])
    print("4. g_d Gal: diagonal D4, cruzada D4, central V4:",
          f"diag={diag[4]} cruz={cru[4]} cent={cen[4]}")
    print("5. dos muestras P8 cruzada vs central: chi2=%.2f (df=2)" %
          pooled_chi(cru[0:2], cen[0:2]))
    print("6. dos muestras P8 diagonal vs cruzada: chi2=%.2f (df=3)" %
          pooled_chi(diag[0:2], cru[0:2]))
    print("7. dos muestras P8 cruzada(-24,2) vs testigo(-12,8): chi2=%.2f (df=2)" %
          pooled_chi(cru[0:2], out[("testigo", -12, 8)][0:2]))
    print("8. dos muestras P8 central vs testigo cruzado: chi2=%.2f (df=2)" %
          pooled_chi(cen[0:2], out[("testigo", -12, 8)][0:2]))


if __name__ == "__main__":
    main()
