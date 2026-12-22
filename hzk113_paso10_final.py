"""H_ZK_113 / Paso 10: ley de dos caracteres para los cuarticos autoreciprocos,
estrato C4 predicho y complejo de incidencia de factores entre estratos.

Python puro (int/Fraction), sin dependencias externas en la parte de calculo.
La verificacion independiente con sympy.galois_group se hizo fuera de este
script (557 cuarticos, 0 discrepancias) y se cita en el recibo.

Convencion: P(T) = c0 + c1 T + c2 T^2 + c3 T^3 + c4 T^4, ascendente.
Autoreciproco bajo T -> 1/(5T): c4 = 25 c0 y c3 = 5 c1.
Con c0=1: P(T) = T^4 + a T^3 + (c+10) T^2 + 5a T + 25, con a=c1, c=c2-10.
"""

from fractions import Fraction
from math import isqrt
from collections import Counter, defaultdict

import hzk113_paso6_final as P6


# ---------------------------------------------------------------------------
# utilidades exactas
# ---------------------------------------------------------------------------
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


def sqclass_signed(n):
    """Clase de n en Q*/Q*^2, con signo: -1, o el producto de primos de exponente impar."""
    if isinstance(n, Fraction):
        n = n.numerator * n.denominator
    n = int(n)
    s = -1 if n < 0 else 1
    for p, e in factor_int(n).items():
        if e % 2:
            s *= p
    return s


def is_square_int(n):
    if n < 0:
        return False
    r = isqrt(int(n))
    return r * r == int(n)


def disc_monic_quartic(b, c, d, e):
    return (256 * e ** 3 - 192 * b * d * e ** 2 - 128 * c ** 2 * e ** 2
            + 144 * c * d ** 2 * e - 27 * d ** 4 + 144 * b ** 2 * c * e ** 2
            - 6 * b ** 2 * d ** 2 * e - 80 * b * c ** 2 * d * e + 18 * b * c * d ** 3
            + 16 * c ** 4 * e - 4 * c ** 3 * d ** 2 - 27 * b ** 4 * e ** 2
            + 18 * b ** 3 * c * d * e - 4 * b ** 3 * d ** 3 - 4 * b ** 2 * c ** 3 * e
            + b ** 2 * c ** 2 * d ** 2)


def disc_selfrecip(a, c):
    """disc(P) para P = T^4 + a T^3 + (c+10) T^2 + 5a T + 25, por la formula directa."""
    return disc_monic_quartic(a, c + 10, 5 * a, 25)


# ---------------------------------------------------------------------------
# LEY DE DOS CARACTERES
# ---------------------------------------------------------------------------
def ley_dos_caracteres(a, c):
    """Devuelve el tipo de Galois predicho para P(T)=T^4+aT^3+(c+10)T^2+5aT+25.

    delta = a^2 - 4c                 (discriminante de la cuadratica en Y)
    N     = (c+20)^2 - 20 a^2        = (Y_1^2-20)(Y_2^2-20)
    disc(P) = 25 * N * delta^2.

    Si P es irreducible y delta no es cuadrado:
      [N] = 1        -> V4
      [N] = [delta]  -> C4
      resto          -> D4
    donde [.] es la clase en Q*/Q*^2 con signo.
    """
    delta = a * a - 4 * c
    N = (c + 20) ** 2 - 20 * a * a
    sd, sN = sqclass_signed(delta), sqclass_signed(N)
    if is_square_int(N):
        tipo, razon = "V4", "[N]=1 (N cuadrado)"
    elif sN == sd:
        tipo, razon = "C4", "[N]=[delta] != 1"
    else:
        tipo, razon = "D4", "[N] != [delta]"
    return {
        "a": a, "c": c, "delta": delta, "N": N,
        "sd": sd, "sN": sN, "tipo": tipo, "razon": razon,
    }


FIRMAS = {
    "V4": {"permitidos": {"1^4", "2^2"}, "requiere_4": False, "requiere_1^2*2": False},
    "C4": {"permitidos": {"1^4", "2^2", "4"}, "requiere_4": True, "requiere_1^2*2": False},
    "D4": {"permitidos": {"1^4", "2^2", "4", "1^2*2"}, "requiere_4": True, "requiere_1^2*2": True},
}


def firma_local(f, qmax=100):
    patrones = Counter()
    irreducibles = 0
    total = 0
    filas = []
    for q in P6.primes_upto(qmax):
        degs = P6.factor_degrees_mod(f, q)
        if degs is None:
            continue
        total += 1
        lab = P6.cycle_label(degs)
        patrones[lab] += 1
        if len(degs) == 1 and degs[0] == 4:
            irreducibles += 1
        filas.append((q, lab))
    return patrones, irreducibles, total, filas


def check_firma(tipo, patrones, irreducibles):
    spec = FIRMAS[tipo]
    ok = set(patrones) <= spec["permitidos"]
    if spec["requiere_4"]:
        ok = ok and ("4" in patrones)
    else:
        ok = ok and ("4" not in patrones)
    if spec["requiere_1^2*2"]:
        ok = ok and ("1^2*2" in patrones)
    else:
        ok = ok and ("1^2*2" not in patrones)
    if tipo == "V4":
        ok = ok and irreducibles == 0
    return ok


# ---------------------------------------------------------------------------
# POLINOMIO EN Y: P(T) = T^d g(T + 5/T)
# ---------------------------------------------------------------------------
def Y_poly(P):
    """Interpola g de grado d con Pr(T)=T^d g(T+5/T), Pr el recíproco monico de P."""
    assert len(P) % 2 == 1
    P = list(reversed(P))
    d = (len(P) - 1) // 2
    pts = []
    # t y 5/t dan el mismo Y; para t entero el unico choque es {1,5}, se evita el 5.
    candidatos = [t for t in range(1, 4 * d + 5) if t != 5][:d + 1]
    for t in candidatos:
        t = Fraction(t)
        y = t + Fraction(5, 1) / t
        val = Fraction(0)
        for coef in reversed(P):
            val = val * t + coef
        val = val / (t ** d)
        pts.append((y, val))
    g = [Fraction(0)] * (d + 1)
    for i, (yi, vi) in enumerate(pts):
        num = [Fraction(1)]
        den = Fraction(1)
        for j, (yj, _) in enumerate(pts):
            if j == i:
                continue
            num = poly_mul_frac(num, [-yj, Fraction(1)])
            den *= (yi - yj)
        scale = vi / den
        for k, x in enumerate(num):
            g[k] += scale * x
    assert all(x.denominator == 1 for x in g), g
    g = [int(x) for x in g]
    while len(g) > 1 and g[-1] == 0:
        g.pop()
    return g


def poly_mul_frac(a, b):
    out = [Fraction(0)] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            out[i + j] += x * y
    return out


def resultant_quad(g):
    """Res(g(Y), Y^2-20) = prod_i (Y_i^2-20); d=1 da la traza, d=2 da N."""
    d = len(g) - 1
    if d == 1:
        y = Fraction(-g[0], g[1])
        return y * y - 20
    if d != 2:
        return None
    a, c = g[1], g[0]
    return (c + 20) ** 2 - 20 * a * a


# ---------------------------------------------------------------------------
# SECCION 1: los cinco cuarticos de la familia
# ---------------------------------------------------------------------------
QUARTS = [
    ("Q1", [1, 0, 4, 0, 25], "a_disjuntas; bloque 4"),
    ("Q2", [1, -4, 12, -20, 25], "a_disjuntas; bloque 4"),
    ("Q3", [1, 0, 2, 0, 25], "d_1_cruzado y U/V; bloque 4"),
    ("Q4", [1, -1, 0, -5, 25], "c_ciclo+arista; bloque 4"),
    ("Q5", [1, -2, 5, -10, 25], "U/V; sumando 4 dentro del bloque 8"),
]


def seccion1():
    print("=" * 78)
    print("SECCION 1 — ley de dos caracteres en los 5 cuarticos de la familia")
    print("=" * 78)
    print("P(T)=T^4+aT^3+(c+10)T^2+5aT+25;  delta=a^2-4c;  N=(c+20)^2-20a^2")
    print("disc(P)=25*N*delta^2;  [.] = clase en Q*/Q*^2 con signo")
    print()
    for label, f, origen in QUARTS:
        a, c = f[1], f[2] - 10
        L = ley_dos_caracteres(a, c)
        disc_directo = disc_selfrecip(a, c)
        disc_formula = 25 * L["N"] * L["delta"] ** 2
        assert disc_directo == disc_formula
        patrones, irr, total, _ = firma_local(f, 100)
        ok = check_firma(L["tipo"], patrones, irr)
        print(f"{label} = {f}   ({origen})")
        print(f"  a={a:3d} c={c:3d}  delta={L['delta']:4d} [delta]={L['sd']:4d}"
              f"  N={L['N']:5d} [N]={L['sN']:4d}")
        print(f"  disc(P)={disc_directo} = 25*N*delta^2  ({fmt_factor_int(disc_directo)})")
        print(f"  prediccion: {L['tipo']}  ({L['razon']})")
        print(f"  mod q<=100: {irr}/{total} irreducibles | {dict(patrones)} | firma OK={ok}")
        print()
    print("Lectura:")
    print("- [N] es exactamente el campo cuadratico que el Paso 9 leyo como")
    print("  'discriminante y resolvente comparten campo': Q(sqrt(N)).")
    print("- Q1 y Q5 comparten delta=24 (campo Q(sqrt(6))) pero difieren en [N]:")
    print("  [N]=1 para Q1 (V4) y [N]=145 para Q5 (D4). El campo del discriminante")
    print("  no decide el tipo; el segundo caracter N si.")
    print("- a=0 => N=(c+20)^2 es un cuadrado => V4. La implicacion 'c1=0 => V4'")
    print("  es correcta, pero su reciproca no: V4 tambien ocurre con a!=0.")
    print()


# ---------------------------------------------------------------------------
# SECCION 2: estrato C4 predicho (no visto en Paso 6-9)
# ---------------------------------------------------------------------------
def seccion2():
    print("=" * 78)
    print("SECCION 2 — estrato C4: [N]=[delta]!=1, N>0, delta>0")
    print("=" * 78)
    print("Prediccion: cuarticos con [N]=[delta]!=1 tienen Gal=C4.")
    print("Firma local esperada: aparece el ciclo 4; NO aparece 1^2*2.")
    print("(V4 no tiene 4; D4 tiene 4 y 1^2*2.)")
    print()
    ejemplos = []
    for a in range(-12, 13):
        for c in range(-20, 21):
            if a == 0:
                continue
            L = ley_dos_caracteres(a, c)
            if L["tipo"] != "C4" or L["N"] <= 0 or L["delta"] <= 0:
                continue
            f = [1, a, c + 10, 5 * a, 25]
            kind, val = P6.irreducible_factor_certificate(f)
            if kind is None:
                continue
            ejemplos.append((a, c, f, L, kind, val))
            if len(ejemplos) >= 6:
                break
        if len(ejemplos) >= 6:
            break
    if not ejemplos:
        print("No se encontro ningun C4 irreducible con certificado en la ventana.")
        return
    for a, c, f, L, kind, val in ejemplos:
        patrones, irr, total, _ = firma_local(f, 200)
        ok = check_firma("C4", patrones, irr)
        cert = f"mod {val}" if kind == "mod" else "Q (divisores)"
        print(f"a={a:3d} c={c:3d}  P={f}")
        print(f"  delta={L['delta']} [delta]={L['sd']}  N={L['N']} [N]={L['sN']}"
              f"  irreducible: {cert}")
        print(f"  prediccion C4 | mod q<=200: {irr}/{total} irr | {dict(patrones)}"
              f" | firma C4 OK={ok}")
        assert ok
        print()
    print(f"Total C4 certificados en la ventana: {len(ejemplos)} (se listan hasta 6).")
    print()


# ---------------------------------------------------------------------------
# SECCION 3: la proyeccion de paridad y sus falsos verdes
# ---------------------------------------------------------------------------
def seccion3():
    print("=" * 78)
    print("SECCION 3 — 'c1=0 vs c1!=0' es una proyeccion binaria, no la ley")
    print("=" * 78)
    print("La regla del Paso 9 (par => V4, no par => D4) colapsa 3 tipos en 2.")
    print("Contamos sus falsos verdes contra la ley de dos caracteres:")
    print()
    cuenta = Counter()
    falsos_v4 = []
    falsos_c4 = []
    for a in range(-12, 13):
        for c in range(-20, 21):
            if a == 0 and c == 0:
                continue
            L = ley_dos_caracteres(a, c)
            if L["delta"] == 0 or L["N"] == 0:
                continue
            f = [1, a, c + 10, 5 * a, 25]
            kind, _ = P6.irreducible_factor_certificate(f)
            if kind is None:
                continue
            pred_paridad = "V4" if a == 0 else "D4"
            cuenta[(L["tipo"], pred_paridad)] += 1
            if L["tipo"] == "V4" and pred_paridad == "D4" and len(falsos_v4) < 3:
                falsos_v4.append((a, c, L))
            if L["tipo"] == "C4" and pred_paridad == "D4" and len(falsos_c4) < 3:
                falsos_c4.append((a, c, L))
    print("  (tipo real, prediccion por paridad) -> conteo")
    for k in sorted(cuenta):
        print(f"    {k}: {cuenta[k]}")
    print()
    print("Falsos verdes 'V4 leido como D4' (a!=0, [N]=1):", len(falsos_v4), "ejemplos mostrados")
    for a, c, L in falsos_v4:
        print(f"    a={a} c={c}: delta={L['delta']} N={L['N']} (cuadrado), tipo real V4")
    print("Falsos verdes 'C4 leido como D4' (a!=0, [N]=[delta]):", len(falsos_c4), "ejemplos mostrados")
    for a, c, L in falsos_c4:
        print(f"    a={a} c={c}: delta={L['delta']} N={L['N']}, tipo real C4")
    print()
    print("La proyeccion es unidireccional: no produce falsos V4 (a=0 => V4),")
    print("pero sobre-llama D4 en todo el estrato C4 y en los V4 con a!=0.")
    print()


# ---------------------------------------------------------------------------
# SECCION 4: complejo de incidencia de factores entre estratos
# ---------------------------------------------------------------------------
MIEMBROS = {
    "paso5_final": [((1, -3, 2, -5, 23, -44, 115, -125, 250, -1875, 3125), 1)],
    "falsadorB_v2": [((1, 2, 5), 1), ((1, 0, 5), 2), ((1, 0, -2, 0, 25), 1)],
    "a_disjuntas": [((1, -2, 5), 1), ((1, -4, 12, -20, 25), 1), ((1, 0, 4, 0, 25), 1)],
    "a_encadenadas": [((1, -2, 5), 1), ((1, 4, 5), 1), ((1, 0, -1, -8, -5, 0, 125), 1)],
    "b_arbol": [((1, 1, 5), 1), ((1, -3, 8, -21, 58, -105, 200, -375, 625), 1)],
    "c_ciclo": [((1, -1, 0, -5, 25), 1), ((1, 1, 3, 6, 15, 25, 125), 1)],
    "d_1cruzado": [((1, 0, 5), 1), ((1, 2, 5), 1), ((1, 4, 5), 1), ((1, 0, 2, 0, 25), 1)],
    "A": [((1, 2, 5), 1), ((1, -4, 9, -24, 68, -120, 225, -500, 625), 1)],
    "C": [((1, -4, 5), 1), ((1, 2, 5), 1), ((1, -2, 1, -2, 5, -50, 125), 1)],
    "base": [((1, 1, 5), 1), ((1, -3, 8, -21, 58, -105, 200, -375, 625), 1)],
    "B": [((1, 1, 5), 1), ((1, -3, 8, -21, 58, -105, 200, -375, 625), 1)],
    "U": [((1, 0, 5), 1), ((1, -2, 5, -10, 25), 1), ((1, 0, 2, 0, 25), 1)],
    "V": [((1, 0, 5), 1), ((1, -2, 5, -10, 25), 1), ((1, 0, 2, 0, 25), 1)],
}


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
                f = M[i][c]
                M[i] = [M[i][j] - f * M[r][j] for j in range(cols)]
        r += 1
        if r == rows:
            break
    return r


def seccion4():
    print("=" * 78)
    print("SECCION 4 — complejo de incidencia de factores entre estratos")
    print("=" * 78)
    factores = sorted({f for fs in MIEMBROS.values() for f, _ in fs}, key=len)
    idx = {f: i for i, f in enumerate(factores)}
    nombres = list(MIEMBROS)
    M = [[0] * len(factores) for _ in nombres]
    for i, nom in enumerate(nombres):
        for f, mult in MIEMBROS[nom]:
            M[i][idx[f]] = mult

    print(f"miembros: {len(nombres)}   factores distintos: {len(factores)}")
    print("Factores compartidos por >=2 miembros:")
    for f in factores:
        donde = [nom for nom in nombres if any(ff == f for ff, _ in MIEMBROS[nom])]
        if len(donde) >= 2:
            print(f"  deg {len(f)-1}: {f}  ->  {donde}")
    print()
    rank = rank_fraction(M)
    nul_filas = len(nombres) - rank
    nul_cols = len(factores) - rank
    print(f"rango de la matriz de incidencia: {rank}")
    print(f"nulidad por filas (relaciones entre miembros): {nul_filas}")
    print(f"nulidad por columnas (relaciones entre factores): {nul_cols}")

    # componentes conexas del grafo bipartito
    parent = list(range(len(nombres) + len(factores)))
    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x
    def union(x, y):
        x, y = find(x), find(y)
        if x != y:
            parent[y] = x
    for i, nom in enumerate(nombres):
        for f, _ in MIEMBROS[nom]:
            union(i, len(nombres) + idx[f])
    comps = defaultdict(list)
    for i, nom in enumerate(nombres):
        comps[find(i)].append(nom)
    print(f"componentes conexas: {len(comps)}")
    for k, (root, ms) in enumerate(sorted(comps.items()), 1):
        fs = sorted({f for nom in ms for f, _ in MIEMBROS[nom]}, key=len)
        print(f"  C{k}: miembros={ms}  factores={len(fs)}")
    print()
    print("Lectura:")
    print("- b_arbol=base=B y U=V son aristas planas (P_1 identico); no son simetrias nuevas.")
    print("- A y C comparten [1,2,5] y P_E, pero el bloque 8 difiere: 8 (A) vs 2+6 (C).")
    print("- La componente grande conecta los estratos por factores atomicos recurrentes")
    print("  ([1,2,5], [1,4,5], [1,0,5], Q3, Q5); el complejo es el objeto global,")
    print("  no cada P_1 por separado.")
    print()


# ---------------------------------------------------------------------------
# SECCION 5: diccionario Y y sintesis
# ---------------------------------------------------------------------------
def seccion5():
    print("=" * 78)
    print("SECCION 5 — diccionario Y: todo factor es T^d g(T+5/T)")
    print("=" * 78)
    vistos = set()
    for nom, fs in MIEMBROS.items():
        for f, mult in fs:
            if f in vistos:
                continue
            vistos.add(f)
            g = Y_poly(list(f))
            norm = resultant_quad(g)
            extra = ""
            if len(g) == 3:
                L = ley_dos_caracteres(g[1], g[0])
                extra = f"  tipo={L['tipo']} [delta]={L['sd']} [N]={L['sN']}"
            if norm is not None:
                extra += f"  N={norm} [N]={sqclass_signed(norm)}"
            print(f"  deg {len(f)-1:2d}  g(Y)={g}  {extra}")
    print()
    print("El diccionario reduce el problema de factorizacion a:")
    print("  (1) factorizar g sobre Q (grado d), y")
    print("  (2) calcular los caracteres cuadraticos sqrt(Y_i^2-20).")
    print("Para d=1 (eliptica) queda un caracter; para d=2 (cuartico), dos;")
    print("para d=3 (sextica) y d=4 (octica), el grupo es un subgrupo de")
    print("(Z/2)^d semidirecto S_d y la clasificacion se hace por el cuerpo")
    print("de escision de g y la forma normica prod_i (Y_i^2-20).")
    print()


def main():
    print("PASO 10 HZK_113: ley de dos caracteres, estrato C4 y complejo de incidencia")
    print()
    seccion1()
    seccion2()
    seccion3()
    seccion4()
    seccion5()
    print("PASO 10 COMPLETO.")


if __name__ == "__main__":
    main()
