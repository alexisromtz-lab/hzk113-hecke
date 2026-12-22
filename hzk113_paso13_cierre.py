"""H_ZK_113 / Paso 13: cierre quirurgico.

Tres pruebas:
  A. Paridad: si g(Y)=f(Y^2), entonces N_d = Res(g,Y^2-20) = f(20)^2.
     Filtro refinado de sum0: Gal(g)=S_d, g NO par, N_d cuadrado,
     y sin split [d,d] sobre Q(sqrt(c)).
  B. H_TWIST_2POT: los S_d x C2 del corpus tienen N_d = +-2^(4d-4)
     y twist c en {-1,-3}. Se contrastan con los genericos que tambien
     tienen N de 2-potencia (a_encadenadas, c_ciclo) para mostrar que
     la 2-potencia NO es suficiente.
  C. C4 de Pell: P1(T)=T^4+aT^3+(c+10)T^2+5aT+25 con
     (a,c)=(-15,49),(-30,184),(+-5,5) da [N]=[delta] != 1 y Gal=C4.
     Se verifica con sympy; la lisitud de la curva completa queda abierta.
"""

import json
import sympy as sp
from collections import Counter
from math import factorial

import hzk113_paso10_final as P10
import hzk113_paso11_final as P11
import hzk113_paso6_final as P6

T = sp.symbols("T")
Y = sp.symbols("Y")


def poly(f):
    return sum(c * T ** i for i, c in enumerate(f))


def sqclass(n):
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


def norm_and_g(f):
    g = P10.Y_poly(f)
    N = int(sp.resultant(sp.Poly(sum(c * T ** i for i, c in enumerate(g)), T),
                         sp.Poly(T ** 2 - 20, T)))
    return N, g


def profile(f, qmax=100):
    pats = Counter()
    for q in P6.primes_upto(qmax):
        d = P6.factor_degrees_mod(f, q)
        if d is None:
            continue
        pats[P6.cycle_label(d)] += 1
    return pats


def minimal_group(f, d):
    pats = profile(f)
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


def split_degrees(f, c):
    try:
        _, fl = sp.factor_list(poly(f), extension=sp.sqrt(c))
    except Exception:
        return None
    degs = []
    for x, e in fl:
        degs += [int(sp.degree(x, T))] * e
    return sorted(degs)


def find_twist(f, d, limit=100):
    order = [-1, -3] + [c for c in range(-limit, limit + 1) if c not in (-1, -3)]
    for c in order:
        if c in (0, 1):
            continue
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
        if split_degrees(f, c) == [d, d]:
            return c
    return None


def collect_high_degree():
    uniq = {}
    for name, facs in P10.MIEMBROS.items():
        for f, _ in facs:
            if len(f) - 1 in (6, 8):
                uniq.setdefault(tuple(f), []).append(name)
    for r in [json.loads(l) for l in open("sweep_paso11_smooth.jsonl", encoding="utf-8")
              if l.strip()]:
        if not r.get("ok"):
            continue
        for G, _ in r.get("factors", []):
            if len(G) - 1 in (6, 8):
                uniq.setdefault(tuple(G), []).append(
                    f'sweep_{r["pos"]}_{r["old"]}->{r["new"]}')
    return uniq


# ---------------------------------------------------------------------------
def seccion_A_paridad():
    print("=" * 78)
    print("SECCION A — paridad de g y filtro refinado de sum0")
    print("=" * 78)
    f_even = [1, 0, -3, 0, 27, 0, -75, 0, 625]
    g = [107, 0, -23, 0, 1]
    fpoly = Y ** 4 - 23 * Y ** 2 + 107
    u = sp.symbols("u")
    f_u = u ** 2 - 23 * u + 107
    print("g(Y) =", fpoly, "= f(Y^2), f(u) =", f_u)
    print("f(20) =", f_u.subs(u, 20))
    N, _ = norm_and_g(f_even)
    print("N_4 = Res(g,Y^2-20) =", N, "= f(20)^2 =", int(f_u.subs(u, 20)) ** 2)
    print("=> para cualquier g par, N = f(20)^2 es forzoso; no es sum0.")

    uniq = collect_high_degree()
    print("\nfiltro refinado sobre todos los factores de grado 6/8:")
    counts = Counter()
    for f, names in sorted(uniq.items(), key=lambda kv: (len(kv[0]), kv[0])):
        d = (len(f) - 1) // 2
        N, g = norm_and_g(f)
        if N <= 0 or int(sp.integer_nthroot(N, 2)[0]) ** 2 != N:
            continue
        even = all(int(g[i]) == 0 for i in range(1, len(g), 2))
        order_g = P11.sympy_group_order(g)
        twist = None if even else find_twist(f, d, limit=100)
        if even:
            cat = "paridad (excluido)"
        elif order_g == factorial(d) and twist is None:
            cat = "candidato sum0"
        elif twist is not None:
            cat = f"S_d x C2 (c={twist})"
        else:
            cat = f"otro (Gal(g)={order_g})"
        counts[cat] += 1
        print(f"  deg {2*d} N={N} g_par={even} Gal(g)={order_g} "
              f"twist={twist} -> {cat} | {sorted(set(names))[:3]}")
    print("\nresumen:", dict(counts))
    print("sum0 verdaderos: 0. El unico N cuadrado con g par es el artefacto")
    print("de paridad; los otros dos son S4 x C2 con twist racional.")


# ---------------------------------------------------------------------------
def seccion_B_twist():
    print("\n" + "=" * 78)
    print("SECCION B — H_TWIST_2POT y contraejemplos de 2-potencia")
    print("=" * 78)
    cases = {
        "sextica S3xC2 (sweep_23_2->3)": [1, 2, 3, 12, 15, 50, 125],
        "octica S4xC2 (sweep_6_3->2)": [1, -2, 5, -6, -4, -30, 125, -250, 625],
        "octica S4xC2 (sweep_21_2->1)": [1, 4, 11, 28, 64, 140, 275, 500, 625],
        "sextica generica (a_encadenadas)": [1, 0, -1, -8, -5, 0, 125],
        "sextica generica (c_ciclo)": [1, 1, 3, 6, 15, 25, 125],
        "octica generica N=720 (sweep_1_4->1)": [1, -1, 2, -7, -10, -35, 50, -125, 625],
        "octica generica N=2000 (sweep_8_4->3)": [1, -3, 4, -5, 10, -25, 100, -375, 625],
    }
    print(f"{'caso':44s} {'d':>2s} {'N':>7s} {'fact(N)':>18s} {'c':>4s} {'grupo':>8s}")
    for name, f in cases.items():
        d = (len(f) - 1) // 2
        N, g = norm_and_g(f)
        fac = dict(sp.factorint(abs(N))) if N else {}
        twist = find_twist(f, d, limit=100)
        mg, _ = minimal_group(f, d)
        grupo = f"{mg[0]}/{mg[1]}" if mg else "?"
        print(f"{name:44s} {d:2d} {N:7d} {str(fac):>18s} {str(twist):>4s} {grupo:>8s}")
    print("\nlectura:")
    print("  - Los 3 S_d x C2 tienen N = +-2^(4d-4) y c en {-1,-3}.")
    print("  - a_encadenadas (N=-256) y c_ciclo (N=-1024) son W(C3) completas:")
    print("    la 2-potencia NO es suficiente; el perfil/la clase constante manda.")
    print("  - Las octicas N=720 y N=2000 son W(C4) completas (9 tipos):")
    print("    contienen 3 y 5, pero no son S4 x C2, asi que no refutan la")
    print("    hipotesis en su forma de una sola direccion.")
    print("  - H_TWIST_2POT sobrevive: 3/3 S_d x C2 con N 2-potencia y c=-1,-3.")
    print("    El exponente exacto 4d-4 es empirico; el falsador sigue siendo")
    print("    un S_d x C2 con N divisible por p>=7 o c fuera de {-1,-3}.")


# ---------------------------------------------------------------------------
def seccion_C_pell():
    print("\n" + "=" * 78)
    print("SECCION C — C4 de Pell a nivel P1")
    print("=" * 78)
    from sympy.polys.numberfields.galoisgroups import galois_group
    targets = [(-15, 49), (-30, 184), (5, 5), (-5, 5)]
    print(f"{'(a,c)':>12s} {'delta':>6s} {'[d]':>5s} {'N':>8s} {'[N]':>5s} "
          f"{'Gal':>4s}  P1")
    for a, c in targets:
        delta = a * a - 4 * c
        N = (c + 20) ** 2 - 20 * a * a
        f = [25, 5 * a, c + 10, a, 1]
        G = galois_group(poly(f), T)[0]
        print(f"{(a,c)!s:>12s} {delta:6d} {sqclass(delta):5d} {N:8d} "
              f"{sqclass(N):5d} {G.order():4d}  {f}")
    print("\nlos cuatro cumplen [N]=[delta]!=1 y Gal=C4 (orden 4).")
    # presencia en el corpus
    corpus = set()
    for name, facs in P10.MIEMBROS.items():
        for f, _ in facs:
            corpus.add(tuple(int(x) for x in f))
    for r in [json.loads(l) for l in open("sweep_paso11_smooth.jsonl", encoding="utf-8")
              if l.strip()]:
        if not r.get("ok"):
            continue
        for G, _ in r.get("factors", []):
            corpus.add(tuple(int(x) for x in G))
    print("\npresencia en corpus/barrido:")
    for a, c in targets:
        f = tuple([25, 5 * a, c + 10, a, 1])
        print(f"  P1={list(f)}: {'SI' if f in corpus else 'NO'}")
    print("=> son C4 exactos a nivel P1, pero aun no realizados como curva lisa")
    print("   del arbol base. La realizacion (ajustar c33 y reconstruir) queda")
    print("   como unica pieza abierta del C4.")


# ---------------------------------------------------------------------------
def seccion_D_resumen():
    print("\n" + "=" * 78)
    print("SECCION D — resumen del Paso 13")
    print("=" * 78)
    print("1. N=f(20)^2 para g par: confirmado; el 2209 no era sum0.")
    print("2. Filtro sum0 refinado: Gal(g)=S_d, g no par, N cuadrado, sin split.")
    print("   0 candidatos en el corpus; el falsador sigue abierto.")
    print("3. H_TWIST_2POT: 3/3 S_d x C2 con N=+-2^(4d-4) y c=-1,-3;")
    print("   la 2-potencia no es suficiente (a_encadenadas, c_ciclo).")
    print("4. C4 de Pell: (-15,49),(-30,184),(+-5,5) son C4 exactos a nivel P1;")
    print("   falta la realizacion como curva lisa.")
    print("5. Correccion: a_encadenadas es W(C3) completa, no S3 x C2;")
    print("   la sextica excepcional es sweep_23_2->3.")
    print("\nPASO 13 COMPLETO.")


def main():
    print("PASO 13 HZK_113 — cierre quirurgico")
    seccion_A_paridad()
    seccion_B_twist()
    seccion_C_pell()
    seccion_D_resumen()


if __name__ == "__main__":
    main()
