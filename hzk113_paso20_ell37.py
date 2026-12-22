"""Paso 20 (H_PROYECTIVA P1): el Paso 19 en ell=3,5,7.

Prediccion P1: los tres perfiles y Gal(g_d)=8/8/4 no dependen de ell;
solo cambian los censos de las tres orientaciones en D4/ru2/rv0.
"""
from collections import Counter
from fractions import Fraction
import sympy as sp

import hzk113_paso16_generalizacion as P16
import hzk113_paso18_cociclo as P18
import hzk113_paso6_final as P6
import hzk113_paso15_familias as P15

NPRIMES = 1000
BOX_S = range(-25, 26)
BOX_P = range(-36, 37)


def census(ell):
    reps, counts = {}, Counter()
    for s in BOX_S:
        for p in BOX_P:
            a = P16.kummer_l(s, p, ell)
            if a is None or a["gtype"] != "D4" or a["rv"] != 0:
                continue
            rel = P18.relations(a["K"], a["d1"], a["u1"], a["u2"])
            key = rel[0] if len(rel) == 1 else rel
            counts[key] += 1
            if key not in reps:
                reps[key] = (s, p, a)
    return reps, counts


def asc_P8(s, p, ell):
    return P16.P8_l(s, p, ell)


def asc_gd(s, p, ell):
    return [p - 4 * ell * s + 16 * ell * ell, 0, -(s - 8 * ell), 0, 1]


def expr(coeffs, x):
    return sum(c * x ** i for i, c in enumerate(coeffs))


def tally(coeffs, primes):
    obs = Counter()
    tot = 0
    for q in primes:
        degs = P6.factor_degrees_mod(coeffs, q)
        if degs is None:
            continue
        tot += 1
        obs[P15.label_parts(tuple(sorted(degs, reverse=True)))] += 1
    return obs, tot


def pred_p8(s, p, ell):
    perms = set(P16.ModelL(s, p, ell).group_perms())
    c = Counter(P15.permutation_type(pp) for pp in perms)
    return {P15.label_parts(k): v for k, v in c.items()}, len(perms)


def pred_gd(s, p, ell, sym=sp.symbols("Z")):
    from sympy.polys.numberfields.galoisgroups import galois_group
    G, _ = galois_group(sp.Poly(expr(asc_gd(s, p, ell), sym), sym))
    c = Counter(P15.permutation_type(tuple(pp)) for pp in G.elements)
    return {P15.label_parts(k): v for k, v in c.items()}, G.order()


def chi2(obs, tot, pred, npred):
    val = 0.0
    for k in set(obs) | set(pred):
        e = tot * pred.get(k, 0) / npred
        if e > 0:
            val += (obs.get(k, 0) - e) ** 2 / e
        elif obs.get(k, 0):
            val = float("inf")
    return val


def run(ell, primes):
    reps, counts = census(ell)
    print("#" * 78)
    print(f"ell={ell}  censo en D4/ru2/rv0: " +
          ", ".join(f"{k}:{v}" for k, v in sorted(counts.items())) +
          f"  (total {sum(counts.values())})")
    if not reps:
        print("  sin representantes en la caja")
        return None
    Z, T = sp.symbols("Z"), sp.symbols("T")
    names = {(1, 0): "DIAGONAL", (0, 1): "CRUZADA", (1, 1): "CENTRAL"}
    res = {}
    for rel, (s, p, a) in sorted(reps.items()):
        pp8, n8 = pred_p8(s, p, ell)
        op8, t8 = tally(asc_P8(s, p, ell), primes)
        pg, ng = pred_gd(s, p, ell)
        og, tg = tally(asc_gd(s, p, ell), primes)
        fac8 = sp.factor_list(expr(asc_P8(s, p, ell), T))
        facg = sp.factor_list(expr(asc_gd(s, p, ell), Z))
        red8 = len(fac8[1]) > 1
        res[rel] = dict(s=s, p=p, a=a, pp8=pp8, op8=op8, t8=t8, n8=n8,
                        chi8=chi2(op8, t8, pp8, n8), pg=pg, og=og, ngg=ng,
                        chig=chi2(og, tg, pg, ng), ng=ng, red8=red8,
                        fac8=fac8, facg=facg)
        r = res[rel]
        print(f"  {names.get(rel, rel):8s} ({s:3d},{p:3d})  P8 {'RED' if red8 else 'IRR'}"
              f"  chi2(P8)={r['chi8']:.2f}  |Gal g_d|={ng}"
              f"  chi2(g_d)={r['chig']:.2f}")
        print(f"      P8: {fac8}")
        print(f"      gd: {facg}")
    # veredicto P1
    keys = [(1, 0), (0, 1), (1, 1)]
    have = all(k in res for k in keys)
    if not have:
        print("  (falta alguna orientacion en la caja)")
        return res
    d, c, e = res[(1, 0)], res[(0, 1)], res[(1, 1)]
    print("  P1 -> P8 diag RED:", d["red8"],
          "| cruz/cent IRR:", not c["red8"], not e["red8"],
          "| marginal cruz==cent (modelo):", c["pp8"] == e["pp8"],
          "| Gal g_d 8/8/4:", (c["ng"], e["ng"], d["ng"]) == (8, 4, 8))
    return res


def main():
    primes = P6.primes_upto(NPRIMES)
    allres = {}
    for ell in (3, 5, 7):
        allres[ell] = run(ell, primes)
    print("\n" + "=" * 78)
    print("RESUMEN P1 (ell-rigidez de la firma (P8,g_d))")
    for ell, res in allres.items():
        if not res:
            print(f"  ell={ell}: sin reps")
            continue
        row = []
        for k in ((1, 0), (0, 1), (1, 1)):
            if k not in res:
                row.append("--")
                continue
            r = res[k]
            row.append(("RED" if r["red8"] else "IRR") + f"/{r['ng']}")
        print(f"  ell={ell}: diag={row[0]} cruz={row[1]} cent={row[2]}")


if __name__ == "__main__":
    main()
