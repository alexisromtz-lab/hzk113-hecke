"""H_ZK_113 / Paso 12: twist constante, norma y subgrupos S_d x C2.

Corrige la lectura del Paso 11:
  - N_d cuadrado en Q  -> condicion de suma (subgrupo sum0, orden 24/192)
  - D_1 = ... = D_d = c mod cuadrados (clase constante)
                       -> subgrupo de signo global S_d x C2 (orden 12/48)

Identifica c factorizando P_{2d} sobre Q(sqrt(c)):
  - sextica excepcional: c = -1  (dos cubicas conjugadas)
  - octica (6,3,2):      c = -1  (dos cuarticas conjugadas)
  - octica (21,2,1):     c = -3  (dos cuarticas conjugadas)

Tambien revisa las clases cuadraticas de los factores cuadraticos en los
casos [2,2,6] y [2,2,2,4].
"""

import json
import sympy as sp
from collections import Counter

T = sp.symbols("T")
Y = sp.symbols("Y")

# Factores excepcionales localizados en el barrido del Paso 11.
CASOS = {
    "sextica_23_2->3": [1, 2, 3, 12, 15, 50, 125],
    "octica_6_3->2": [1, -2, 5, -6, -4, -30, 125, -250, 625],
    "octica_21_2->1": [1, 4, 11, 28, 64, 140, 275, 500, 625],
}


def poly(f):
    return sum(c * T ** i for i, c in enumerate(f))


def split_degrees(f, c):
    """Grados de los factores de f sobre Q(sqrt(c))."""
    try:
        _, fl = sp.factor_list(poly(f), extension=sp.sqrt(c))
    except Exception:
        return None
    degs = []
    for x, e in fl:
        degs += [int(sp.degree(x, T))] * e
    return sorted(degs)


def find_twist(f, d, limit=100):
    """Primer c squarefree con factorizacion [d,d] sobre Q(sqrt(c))."""
    order = [-1, -3] + [c for c in range(-limit, limit + 1) if c not in (-1, -3)]
    for c in order:
        if c in (0, 1):
            continue
        # libre de cuadrados
        n = abs(c)
        ok = True
        k = 2
        while k * k <= n:
            if n % (k * k) == 0:
                ok = False
                break
            k += 1
        if not ok:
            continue
        degs = split_degrees(f, c)
        if degs == [d, d]:
            return c, degs
    return None, None


def show_split(name, f, d, c):
    print(f"\n{name}: factorizacion sobre Q(sqrt({c}))")
    _, fl = sp.factor_list(poly(f), extension=sp.sqrt(c))
    for x, e in fl:
        print(f"  deg {int(sp.degree(x,T))}: {sp.expand(x)}")
    print("  grados:", sorted(int(sp.degree(x, T)) for x, e in fl for _ in range(e)))


def sqclass(n):
    """Clase con signo en Q*/Q*^2, como entero libre de cuadrados."""
    if n == 0:
        return 0
    s = -1 if n < 0 else 1
    n = abs(n)
    out = s
    d = 2
    while d * d <= n:
        while n % (d * d) == 0:
            n //= d * d
        if n % d == 0:
            n //= d
            out *= d
        d += 1
    return out * n


def load_sweep():
    return [json.loads(l) for l in open("sweep_paso11_smooth.jsonl", encoding="utf-8")
            if l.strip()]


def record(recs, pos, old, new):
    for r in recs:
        if r.get("ok") and r["pos"] == pos and r["old"] == old and r["new"] == new:
            return r
    return None


# ---------------------------------------------------------------------------
def seccion_A_twists():
    print("=" * 78)
    print("SECCION A — twist constante de los tres factores excepcionales")
    print("=" * 78)
    tests = [
        ("sextica excepcional (23: 2->3)", CASOS["sextica_23_2->3"], 3, -1),
        ("octica excepcional (6: 3->2)", CASOS["octica_6_3->2"], 4, -1),
        ("octica excepcional (21: 2->1)", CASOS["octica_21_2->1"], 4, -3),
    ]
    import hzk113_paso10_final as P10
    for name, f, d, c in tests:
        show_split(name, f, d, c)
        found, degs = find_twist(f, d, limit=100)
        print(f"  primer c racional con [{d},{d}]: {found} (grados {degs})")
        g = P10.Y_poly(f)
        N = int(sp.resultant(sp.Poly(sum(co * T ** i for i, co in enumerate(g)), T),
                             sp.Poly(T ** 2 - 20, T)))
        print(f"  N_d = Res(g,Y^2-20) = {N}")


# ---------------------------------------------------------------------------
def seccion_B_clases():
    print("\n" + "=" * 78)
    print("SECCION B — clases cuadraticas de los factores cuadraticos")
    print("=" * 78)
    recs = load_sweep()
    for key in [(22, 4, 2), (23, 2, 3), (20, 3, 4), (22, 4, 3)]:
        r = record(recs, *key)
        print(f"\ncaso {key} grados {r['degrees']}")
        clases = []
        for G, _ in r["factors"]:
            if len(G) == 3:
                c1 = G[1]
                Y = -c1
                D = Y * Y - 20
                cl = sqclass(D)
                clases.append(cl)
                print(f"  {G}  Y={Y:3d}  D={D:4d}  clase={cl}")
        print("  clases:", clases, "| hay par igual:",
              len(clases) != len(set(clases)))


# ---------------------------------------------------------------------------
def seccion_C_norma():
    print("\n" + "=" * 78)
    print("SECCION C — filtro de norma y caza de sum0")
    print("=" * 78)
    import hzk113_paso10_final as P10
    uniq = {}
    for name, facs in P10.MIEMBROS.items():
        for f, m in facs:
            if len(f) - 1 in (6, 8):
                uniq.setdefault(tuple(f), []).append(name)
    for r in load_sweep():
        for G, _ in r.get("factors", []):
            if len(G) - 1 in (6, 8):
                uniq.setdefault(tuple(G), []).append(f'sweep_{r["pos"]}_{r["old"]}->{r["new"]}')
    import hzk113_paso11_final as P11
    from math import factorial
    square = []
    for f, names in sorted(uniq.items(), key=lambda kv: (len(kv[0]), kv[0])):
        d = (len(f) - 1) // 2
        g = P10.Y_poly(f)
        N = int(sp.resultant(sp.Poly(sum(c * T ** i for i, c in enumerate(g)), T),
                             sp.Poly(T ** 2 - 20, T)))
        sq = N > 0 and int(sp.integer_nthroot(N, 2)[0]) ** 2 == N
        if not sq:
            continue
        c, degs = find_twist(f, d, limit=100)
        order_g = P11.sympy_group_order(g)
        if c is not None:
            categoria = "S_d x C2 (twist racional)"
        elif order_g is not None and order_g < factorial(d):
            categoria = f"proyeccion pequena (Gal(g)={order_g})"
        else:
            categoria = "candidato sum0"
        square.append((f, names, N, c, degs, order_g, categoria))
        print(f"  deg {2*d} N={N} cuadrado | c={c} | Gal(g)={order_g} | "
              f"{categoria} | {sorted(set(names))}")
    print(f"\nfactores con N_d cuadrado: {len(square)}")
    bycat = {}
    for s in square:
        bycat[s[6]] = bycat.get(s[6], 0) + 1
    for cat, n in sorted(bycat.items()):
        print(f"  {n} x {cat}")
    print("  lectura: para d par, N_d cuadrado es automatico si las D_i comparten clase;")
    print("  el discriminante real es el split sobre Q(sqrt(c)) y Gal(g), no la norma sola.")


# ---------------------------------------------------------------------------
def seccion_D_proyeccion_pequena():
    print("\n" + "=" * 78)
    print("SECCION D — tercera categoria: proyeccion pequena (octica par)")
    print("=" * 78)
    import hzk113_paso10_final as P10
    import hzk113_paso11_final as P11
    from collections import Counter
    import hzk113_paso6_final as P6
    f = [1, 0, -3, 0, 27, 0, -75, 0, 625]
    g = P10.Y_poly(f)
    print("octica par:", f)
    print("g(Y) =", g, "| factor g:", sp.factor(sum(c * Y ** i for i, c in enumerate(g))))
    order = P11.sympy_group_order(g)
    print("Gal(g) orden:", order, "(D4, no S4)")
    pats = Counter()
    for q in P6.primes_upto(100):
        d = P6.factor_degrees_mod(f, q)
        if d is None:
            continue
        pats[P6.cycle_label(d)] += 1
    obs = {P11.parse_label(l) for l in pats}
    print("perfil:", dict(pats))
    print("tipos observados:", sorted(obs))
    # D4 sobre 4 puntos, con y sin signo global
    def compose(p, q):
        return tuple(p[q[i]] for i in range(4))
    gens = [(1, 2, 3, 0), (3, 2, 1, 0)]
    D4 = {tuple(range(4))}
    frontier = [tuple(range(4))]
    while frontier:
        new = []
        for x in frontier:
            for h in gens:
                y = compose(h, x)
                if y not in D4:
                    D4.add(y)
                    new.append(y)
        frontier = new
    for name, V in [("D4", [(0, 0, 0, 0)]),
                    ("D4 x C2", [(0, 0, 0, 0), (1, 1, 1, 1)])]:
        T = {P11.wc_element_type(s, v, 4) for s in D4 for v in V}
        print(f"  {name} (orden {len(D4)*len(V)}): tipos {sorted(T)}")
        print(f"    observado contenido: {obs <= T}; faltan {sorted(obs - T)}")
    print("lectura: N=2209=47^2 NO es sum0; es una octica par con Gal(g)=D4.")
    print("El grupo de la octica es D4 (orden 8) o D4 x C2 (orden 16), no 48/192/384.")
    print("Es la tercera categoria: proyeccion pequena, nucleo de signo trivial o global.")


def main():
    print("PASO 12 HZK_113 — twist constante, norma y S_d x C2")
    seccion_A_twists()
    seccion_B_clases()
    seccion_C_norma()
    seccion_D_proyeccion_pequena()
    print("\nPASO 12 COMPLETO.")


if __name__ == "__main__":
    main()
