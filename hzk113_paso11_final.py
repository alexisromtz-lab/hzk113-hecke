"""H_ZK_113 / Paso 11: caza de C4 en la familia, clasificacion W(C_d)
y complejo de incidencia extendido.

Python puro para el barrido y la estructura. SymPy se usa solo como tercer
lector para el grupo de Galois de los polinomios plegados g de grado 3 y 4.
"""

import argparse
import glob
import json
import signal
import time
from collections import Counter
from fractions import Fraction
from itertools import permutations, product
from math import isqrt

import hzk112b_falsador_b as base
import hzk113_paso5_lib2 as L2
import hzk113_paso6_final as P6
import hzk113_paso6_tools as T
import hzk113_paso9_final as P9
import hzk113_paso10_final as P10

P = 5
BASE_TREE = list(P6.CASES[2]["params"])


class _Timeout(Exception):
    pass


def _alarm_handler(signum, frame):
    raise _Timeout()


# ---------------------------------------------------------------------------
# utilidades
# ---------------------------------------------------------------------------
def is_square_int(n):
    if n < 0:
        return False
    r = isqrt(int(n))
    return r * r == int(n)


def candidates():
    """Variaciones de un coeficiente no nulo del arbol base, preservando el soporte."""
    out = []
    for i, v in enumerate(BASE_TREE):
        if v % P == 0:
            continue
        for w in range(1, P):
            if w == v % P:
                continue
            q = list(BASE_TREE)
            q[i] = w
            out.append((i, v % P, w, tuple(q)))
    return out


def p1_for(params):
    Ns = []
    for r in range(1, 6):
        F = base.F5q(r)
        tab = T.L.bsqrt(F)
        Ns.append(T.count_N_fast(F, params, tab))
    c, _, _ = L2.reconstruct_P1(Ns, P)
    if len(c) != 11:
        return None, Ns
    if not all(c[10 - m] == c[m] * (P ** (5 - m)) for m in range(6)):
        return None, Ns
    return c, Ns


def quartic_info(G):
    a, c = G[1], G[2] - 10
    law = P10.ley_dos_caracteres(a, c)
    pats, irr, total, _ = P10.firma_local(G, 100)
    if law["delta"] <= 0:
        tipo, ok = "delta<=0", None
    else:
        tipo, ok = law["tipo"], P10.check_firma(law["tipo"], pats, irr)
    return {
        "G": list(G), "a": a, "c": c, "delta": law["delta"], "N": law["N"],
        "sd": law["sd"], "sN": law["sN"], "tipo": tipo,
        "sig_ok": ok, "irr": irr, "total": total, "patrones": dict(pats),
    }


# ---------------------------------------------------------------------------
# Seccion A: barrido de coeficientes de las tres cuadricas
# ---------------------------------------------------------------------------
def section_A(chunk=None):
    cands = candidates()
    if chunk is not None:
        k, n = chunk
        cands = [c for idx, c in enumerate(cands) if idx % n == k]
        path = f"sweep_paso11_chunk_{k}.jsonl"
    else:
        path = "sweep_paso11_all.jsonl"
    print("=" * 78)
    print("SECCION A — barrido de coeficientes no nulos del arbol base")
    print(f"candidatos: {len(cands)} | salida: {path}")
    print("=" * 78, flush=True)
    with open(path, "w", encoding="utf-8") as fh:
        for idx, (i, v, w, q) in enumerate(cands, 1):
            t0 = time.time()
            rec = {"pos": i, "old": v, "new": w, "Ns": []}
            try:
                signal.signal(signal.SIGALRM, _alarm_handler)
                signal.alarm(45)
                c, Ns = p1_for(q)
                signal.alarm(0)
                rec["Ns"] = Ns
            except _Timeout:
                signal.alarm(0)
                c = None
                rec["nota"] = "timeout 45s"
            if c is None:
                rec["ok"] = False
                rec.setdefault("nota", "P1 no reconstruye ecuacion funcional")
                print(f"[{idx}/{len(cands)}] pos {i}: {v}->{w} | {rec['nota']}", flush=True)
            else:
                try:
                    R, fR, fP = P9.factor_P1_exact(c)
                    degs = sorted(len(g) - 1 for g in fP)
                    quart = [quartic_info(G) for G in fP if len(G) == 5]
                    rec.update({
                        "ok": True, "P1": list(c), "degrees": degs,
                        "factors": [[list(G), 1] for G in fP],
                        "quartics": quart,
                        "c4": any(x["tipo"] == "C4" for x in quart),
                        "refuta": any(x["sig_ok"] is False for x in quart),
                    })
                    extra = ""
                    if quart:
                        extra = " | " + "; ".join(
                            f"({x['a']},{x['c']}) {x['tipo']} sig={x['sig_ok']}"
                            for x in quart)
                    print(f"[{idx}/{len(cands)}] pos {i}: {v}->{w} | {degs}{extra} "
                          f"({time.time()-t0:.1f}s)", flush=True)
                except Exception as e:
                    rec.update({"ok": False, "nota": f"factorizacion: {type(e).__name__}: {e}"})
                    print(f"[{idx}/{len(cands)}] pos {i}: {v}->{w} | FALLA {e}", flush=True)
            fh.write(json.dumps(rec, ensure_ascii=False) + "\n")
            fh.flush()
    print("SECCION A COMPLETA", flush=True)


def load_sweep(only_smooth=True):
    import os
    files = (["sweep_paso11_smooth.jsonl"] if os.path.exists("sweep_paso11_smooth.jsonl")
             else sorted(glob.glob("sweep_paso11_chunk_*.jsonl")))
    recs = []
    for path in files:
        with open(path, encoding="utf-8") as fh:
            for line in fh:
                line = line.strip()
                if line:
                    rec = json.loads(line)
                    if only_smooth and not rec.get("smooth", True):
                        continue
                    recs.append(rec)
    return recs


def section_A_summary():
    recs = load_sweep()
    valid = [r for r in recs if r.get("ok")]
    print("=" * 78)
    print("SECCION A — resumen del barrido")
    print("=" * 78)
    print("registros:", len(recs), "| validos:", len(valid),
          "| invalidos:", len(recs) - len(valid))
    print("patrones de grados:", dict(Counter(tuple(r["degrees"]) for r in valid)))
    c4 = [r for r in valid if r.get("c4")]
    ref = [r for r in valid if r.get("refuta")]
    print("miembros con C4:", len(c4), "| refutaciones de firma:", len(ref))
    for r in c4:
        print("  C4:", r["pos"], f'{r["old"]}->{r["new"]}', r["degrees"],
              [(x["a"], x["c"], x["delta"], x["N"], x["sd"], x["sN"]) for x in r["quartics"]])
    for r in ref:
        print("  REFUTA:", r["pos"], f'{r["old"]}->{r["new"]}', r["degrees"],
              [(x["a"], x["c"], x["tipo"], x["patrones"]) for x in r["quartics"]])
    # P1s nuevos y clases C4 halladas
    seen = {}
    for r in valid:
        seen.setdefault(tuple(r["P1"]), []).append((r["pos"], r["old"], r["new"]))
    print("P1 distintos en el barrido:", len(seen))
    for p1, who in sorted(seen.items(), key=lambda kv: kv[0]):
        degs = sorted(len(g) - 1 for g, _ in next(
            (tuple((tuple(f), 1) for f in r["factors"]) for r in valid if tuple(r["P1"]) == p1), ()))
        if len(who) > 1:
            print("  P1 repetido:", who)
    # clases [N]=[delta] y divisibilidad por 5
    cls = Counter()
    for r in valid:
        for x in r["quartics"]:
            if x["tipo"] == "C4":
                cls[abs(x["sd"])] += 1
    print("clases C4 en el barrido:", dict(cls))
    print("  divisibles por 5:", sum(n for c, n in cls.items() if c % 5 == 0))
    print("  coprimas con 5:", sum(n for c, n in cls.items() if c % 5 != 0))


# ---------------------------------------------------------------------------
# Seccion B: censo C4 en el espacio de cuarticos y estructura de Pell
# ---------------------------------------------------------------------------
def section_B(limit=200):
    print("=" * 78)
    print("SECCION B — censo C4 en el espacio de cuarticos (Pell)")
    print("=" * 78)
    hits = []
    for a in range(-limit, limit + 1):
        for c in range(-limit, limit + 1):
            delta = a * a - 4 * c
            N = (c + 20) ** 2 - 20 * a * a
            if delta <= 0 or N <= 0:
                continue
            if not is_square_int(N * delta):
                continue
            sd, sN = P10.sqclass_signed(delta), P10.sqclass_signed(N)
            if sd != sN or sd == 1:
                continue
            f = [1, a, c + 10, 5 * a, 25]
            kind, val = P6.irreducible_factor_certificate(f)
            if kind is None:
                continue
            hits.append({"a": a, "c": c, "delta": delta, "N": N,
                         "clase": sd, "cert": f"{kind}:{val}"})
    print(f"ventana a,c in [-{limit},{limit}]: {len(hits)} casos C4 certificados")
    cls = Counter(abs(h["clase"]) for h in hits)
    print("clases:", dict(cls))
    print("  divisibles por 5:", sum(n for c, n in cls.items() if c % 5 == 0))
    print("  coprimas con 5:", sum(n for c, n in cls.items() if c % 5 != 0))
    print("ejemplos:")
    for h in hits[:40]:
        print("  ", h)
    # rama minimal s=5: N = 25 delta  <=>  a^2 - 5m^2 = -100
    print("\nRama minimal s=5 (N=25*delta):")
    for h in hits:
        if h["N"] == 25 * h["delta"]:
            print("  ", h)
    print("\nLectura: la rama con [N]=5 es la solucion minima de una ecuacion de Pell;")
    print("el estrato C4 no esta confinado a 5: aparecen clases coprimas (29, 41, ...).")


# ---------------------------------------------------------------------------
# Seccion C: diccionario Y y ubicacion en W(C_d)
# ---------------------------------------------------------------------------
def cyc_type(perm):
    n = len(perm)
    seen = [False] * n
    parts = []
    for i in range(n):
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


def wc_element_type(sigma, v, d):
    roots = [(i, e) for i in range(d) for e in (1, -1)]
    idx = {r: k for k, r in enumerate(roots)}
    perm = []
    for i, e in roots:
        perm.append(idx[(sigma[i], e * (-1 if v[i] else 1))])
    return cyc_type(perm)


def parse_label(lab):
    parts = []
    for tok in lab.split("*"):
        if "^" in tok:
            b, e = tok.split("^")
            parts += [int(b)] * int(e)
        else:
            parts.append(int(tok))
    return tuple(sorted(parts, reverse=True))


def invariant_subspaces(d):
    full = list(product((0, 1), repeat=d))
    zero = [(0,) * d]
    ones = [(0,) * d, (1,) * d]
    even = [v for v in full if sum(v) % 2 == 0]
    return [("0", zero), ("<1>", ones), ("sum0", even), ("full", full)]


def group_perms(d):
    if d == 3:
        return list(permutations(range(3)))
    if d == 4:
        return list(permutations(range(4)))
    raise ValueError(d)


def symmetry_cubic(g):
    facs = P9.factor_monic_int_small(g)
    degs = sorted(len(f) - 1 for f in facs)
    if degs == [1, 1, 1]:
        return 1, degs
    if degs == [1, 2]:
        return 2, degs
    if degs == [3]:
        b, c, dd = g[2], g[1], g[0]
        disc = b * b * c * c - 4 * c ** 3 - 4 * b ** 3 * dd - 27 * dd * dd + 18 * b * c * dd
        return (3 if is_square_int(disc) else 6), degs
    return None, degs


def sympy_group_order(g):
    try:
        import sympy as sp
        from sympy.polys.numberfields.galoisgroups import galois_group
        T = sp.symbols("T")
        G, _ = galois_group(sum(co * T ** i for i, co in enumerate(g)), T)
        return int(G.order())
    except Exception:
        return None


def section_C():
    print("=" * 78)
    print("SECCION C — diccionario Y y ubicacion en W(C_d)")
    print("=" * 78)
    uniq = {}
    for name, facs in P10.MIEMBROS.items():
        for f, m in facs:
            uniq.setdefault(tuple(f), []).append(name)
    for r in load_sweep():
        for G, _ in r.get("factors", []):
            uniq.setdefault(tuple(G), []).append(
                f'sweep_{r["pos"]}_{r["old"]}->{r["new"]}')
    for f, names in sorted(uniq.items(), key=lambda kv: (len(kv[0]), kv[0])):
        deg = len(f) - 1
        if deg not in (6, 8):
            continue
        g = P10.Y_poly(f)
        d = deg // 2
        print("\n" + "-" * 78)
        print(f"factor grado {deg} en {sorted(set(names))}")
        print("  G(T) =", list(f))
        print("  g(Y) =", g)
        if d == 3:
            order_g, facs_g = symmetry_cubic(g)
            print("  g factoriza en grados", facs_g, "| Gal(g) orden", order_g)
        else:
            order_g = sympy_group_order(g)
            print("  Gal(g) orden (sympy, tercer lector):", order_g)
        pats = Counter()
        for q in P6.primes_upto(100):
            degs = P6.factor_degrees_mod(f, q)
            if degs is None:
                continue
            pats[P6.cycle_label(degs)] += 1
        obs = {parse_label(lab) for lab in pats}
        print("  perfil mod q<=100:", dict(pats))
        print("  %d primos squarefree, %d tipos de ciclo" % (sum(pats.values()), len(obs)))
        print("  subespacios invariantes y tipos de ciclo:")
        best = None
        for label, V in invariant_subspaces(d):
            types = set()
            for sigma in group_perms(d):
                for v in V:
                    types.add(wc_element_type(sigma, v, d))
            contains = obs <= types
            orden = (order_g or 0) * len(V)
            print(f"    {label:5s} |V|={len(V):2d} orden={orden:4d} "
                  f"contiene_observado={contains}")
            if contains and (best is None or len(V) < best[1]):
                best = (label, len(V), orden)
        if best:
            print(f"  => subgrupo minimo compatible: {best[0]} "
                  f"orden {best[2]} dentro de W(C_{d}) (orden {2**d * __import__('math').factorial(d)})")
        else:
            print("  => ningun subgrupo de la forma S_d ⋉ V contiene el perfil observado")


# ---------------------------------------------------------------------------
# Seccion D: complejo de incidencia extendido
# ---------------------------------------------------------------------------
def rank_fraction(M):
    M = [[Fraction(x) for x in row] for row in M]
    rows = len(M)
    cols = len(M[0]) if rows else 0
    r = 0
    for c in range(cols):
        piv = None
        for i in range(r, rows):
            if M[i][c] != 0:
                piv = i
                break
        if piv is None:
            continue
        M[r], M[piv] = M[piv], M[r]
        pv = M[r][c]
        M[r] = [x / pv for x in M[r]]
        for i in range(rows):
            if i != r and M[i][c] != 0:
                fac = M[i][c]
                M[i] = [M[i][j] - fac * M[r][j] for j in range(cols)]
        r += 1
        if r == rows:
            break
    return r


def incidence_report(members, title):
    print("\n" + "=" * 78)
    print(title)
    print("=" * 78)
    factors = sorted({f for facs in members.values() for f, _ in facs},
                     key=lambda t: (len(t), t))
    idx = {f: j for j, f in enumerate(factors)}
    rows = sorted(members)
    M = [[0] * len(factors) for _ in rows]
    for i, name in enumerate(rows):
        for f, m in members[name]:
            M[i][idx[f]] = m
    rank = rank_fraction(M)
    print(f"miembros: {len(rows)} | factores: {len(factors)} | rango: {rank}")
    print(f"nulidad por filas (relaciones entre miembros): {len(rows) - rank}")
    print(f"nulidad por columnas (relaciones entre factores): {len(factors) - rank}")
    # componentes conexas del bipartito
    parent = list(range(len(rows) + len(factors)))
    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x
    def union(x, y):
        rx, ry = find(x), find(y)
        if rx != ry:
            parent[rx] = ry
    for i, name in enumerate(rows):
        for f, m in members[name]:
            if m:
                union(i, len(rows) + idx[f])
    comps = {}
    for i, name in enumerate(rows):
        comps.setdefault(find(i), []).append(name)
    print("componentes conexas:", len(comps))
    for k, (root, ms) in enumerate(sorted(comps.items()), 1):
        fs = sorted({f for name in ms for f, _ in members[name]})
        print(f"  C{k}: {len(ms)} miembros, {len(fs)} factores -> {ms}")
    shared = [(f, sorted({name for name in rows for g, m in members[name] if g == f and m}))
              for f in factors]
    shared = [(f, ns) for f, ns in shared if len(ns) >= 2]
    print("factores compartidos por >=2 miembros:")
    for f, ns in shared:
        print(f"  deg {len(f)-1}: {f} -> {ns}")
    return {"rows": rows, "factors": factors, "rank": rank,
            "row_nullity": len(rows) - rank, "col_nullity": len(factors) - rank,
            "components": len(comps)}


def section_D():
    base_members = {name: list(facs) for name, facs in P10.MIEMBROS.items()}
    print("=" * 78)
    print("SECCION D — complejo de incidencia extendido")
    print("=" * 78)
    incidence_report(base_members, "Base Paso 10 (13 miembros)")
    recs = [r for r in load_sweep() if r.get("ok")]
    seen = {}
    for r in recs:
        p1 = tuple(r["P1"])
        if p1 not in seen:
            seen[p1] = r
    base_sigs = {tuple(sorted((tuple(f), m) for f, m in facs))
                 for facs in base_members.values()}
    extra = {}
    for k, (p1, r) in enumerate(sorted(seen.items())):
        sig = tuple(sorted((tuple(G), m) for G, m in r["factors"]))
        if sig in base_sigs:
            continue
        extra[f"sweep_{k}"] = [(tuple(G), m) for G, m in r["factors"]]
    if not extra:
        print("\nNo hay P1 nuevos en el barrido: la matriz base no cambia.")
        return
    ext = dict(base_members)
    ext.update(extra)
    print(f"\nP1 nuevos anadidos: {len(extra)}")
    incidence_report(ext, "Extension con P1 nuevos del barrido")


# ---------------------------------------------------------------------------
# main
# ---------------------------------------------------------------------------
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--section", default="all",
                    choices=["A", "Asum", "B", "C", "D", "all"])
    ap.add_argument("--chunk", default=None,
                    help="k/n para dividir el barrido en n chunks")
    args = ap.parse_args()
    if args.section == "A":
        chunk = None
        if args.chunk:
            k, n = args.chunk.split("/")
            chunk = (int(k), int(n))
        section_A(chunk)
    elif args.section == "Asum":
        section_A_summary()
    elif args.section == "B":
        section_B()
    elif args.section == "C":
        section_C()
    elif args.section == "D":
        section_D()
    else:
        section_B()
        section_C()
        section_A_summary()
        section_D()


if __name__ == "__main__":
    main()
