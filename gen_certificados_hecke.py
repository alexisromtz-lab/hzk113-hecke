#!/usr/bin/env python3
"""Genera RECIBO_H_HECKE_M.json: certificados exactos y reproducibles.

Usa sympy/mpmath solo para descubrir raices cuadradas y polinomios; todo
certificado queda como coeficientes racionales o ints verificables despues
por `hecke_m_operador.py` con stdlib puro (sin floats).
"""
import itertools, json, math, os, sys
from fractions import Fraction
import mpmath as mp
import sympy as sp

mp.mp.dps = 100
BASE = os.path.dirname(os.path.abspath(__file__))
PREFIX = open(os.path.join(BASE, "hzk113_v21.py")).read().split(
    "# ======================================================================\n# 1. AUDITORIA")[0]
ns = {}
exec(PREFIX, ns)
S3Real = ns["S3Real"]; S3Complex = ns["S3Complex"]
CubicC3 = ns["CubicC3"]; C4Field = ns["C4Field"]
f2_rank = ns["f2_rank"]


class V4Field:
    """f=x^4-4x^2+1, K=Q(a), a^4=4a^2-1; raices [a,-a,a^-1,-a^-1]."""
    def __init__(self):
        r1 = mp.sqrt(2 + mp.sqrt(3)); r2 = mp.sqrt(2 - mp.sqrt(3))
        self.EMB = [(1, r1, r1*r1, r1**3), (1, -r1, r1*r1, -(r1**3)),
                    (1, r2, r2*r2, r2**3), (1, -r2, r2*r2, -(r2**3))]
        self.cache = {}

    def mul(self, u, v):
        c = [Fraction(0)] * 7
        for i in range(4):
            for j in range(4):
                c[i + j] += u[i] * v[j]
        r = [c[0], c[1], c[2], c[3], 0, 0, 0]
        r[2] += 15 * c[6]; r[0] -= 4 * c[6]
        r[3] += 4 * c[5];  r[1] -= c[5]
        r[2] += 4 * c[4];  r[0] -= c[4]
        return tuple(r[:4])

    def ev(self, u, e):
        return sum(u[i] * e[i] for i in range(4))

    def is_square(self, u):
        key = tuple(u)
        if key in self.cache:
            return self.cache[key]
        vals = [self.ev(u, e) for e in self.EMB]
        ans = (False, None)
        if all(v >= -mp.mpf("1e-50") for v in vals):
            sq = [mp.sqrt(v) if v > 0 else mp.mpf(0) for v in vals]
            M = mp.matrix(4, 4)
            for i, e in enumerate(self.EMB):
                for j in range(4):
                    M[i, j] = e[j]
            for signs in itertools.product([1, -1], repeat=4):
                y = mp.matrix([signs[i] * sq[i] for i in range(4)])
                try:
                    sol = mp.lu_solve(M, y)
                except Exception:
                    continue
                r = tuple(Fraction(float(sol[j])).limit_denominator(10**7)
                          for j in range(4))
                if self.mul(r, r) == key:
                    ans = (True, r); break
        self.cache[key] = ans
        return ans

    def roots_us(self):
        z, o = Fraction(0), Fraction(1)
        return ((z, o, z, z), (z, -o, z, z),
                (z, 4 * o, z, -o), (z, -4 * o, z, o))


def ratstr(q):
    q = Fraction(q)
    return str(q)


def vecstr(v):
    return [ratstr(x) for x in v]


def prime_list(limit):
    sieve = [True] * (limit + 1)
    sieve[0] = sieve[1] = False
    for i in range(2, int(limit ** 0.5) + 1):
        if sieve[i]:
            for j in range(i * i, limit + 1, i):
                sieve[j] = False
    return [i for i in range(2, limit + 1) if sieve[i]]


def tonelli(n, p):
    n %= p
    if n == 0:
        return 0
    if p == 2:
        return n
    if pow(n, (p - 1) // 2, p) != 1:
        return None
    if p % 4 == 3:
        return pow(n, (p + 1) // 4, p)
    q = p - 1; s = 0
    while q % 2 == 0:
        s += 1; q //= 2
    z = 2
    while pow(z, (p - 1) // 2, p) != p - 1:
        z += 1
    m = s; c = pow(z, q, p); t = pow(n, q, p); r = pow(n, (q + 1) // 2, p)
    while t != 1:
        i = 1; tt = t * t % p
        while tt != 1:
            tt = tt * tt % p; i += 1
        b = pow(c, 1 << (m - i - 1), p)
        m = i; c = b * b % p; t = t * c % p; r = r * b % p
    return r


def roots_mod_poly(coeffs_int, p):
    out = []
    for r in range(p):
        v = 0
        for c in reversed(coeffs_int):
            v = (v * r + c) % p
        if v == 0:
            out.append(r)
    return out


def eval_poly_mod(coeffs_int, r, p):
    v = 0
    for c in reversed(coeffs_int):
        v = (v * r + c) % p
    return v


def basis_images_mod(field_type, params, p):
    """Imagenes de la base del campo en F_p para homomorfismos (theta->r,...)."""
    homs = []
    if field_type == "monic":
        f = params["f_int"]  # ascending ints, monic
        der = [i * f[i] for i in range(1, len(f))]
        rs = roots_mod_poly(f, p)
        for r in rs:
            if eval_poly_mod(der, r, p) == 0:
                continue
            homs.append(tuple(pow(r, i, p) for i in range(len(f) - 1)))
    elif field_type == "s3":
        pcoef, qcoef, D = params["p"], params["q"], params["D"]
        f = [qcoef, pcoef, 0, 1]
        der = [pcoef, 0, 3]
        if D % p == 0:
            return []
        s = tonelli(D, p)
        if s is None:
            return []
        for r in roots_mod_poly(f, p):
            if eval_poly_mod(der, r, p) == 0:
                continue
            for ss in ({s, (-s) % p} if s != 0 else {0}):
                homs.append((1 % p, r % p, pow(r, 2, p),
                             ss % p, ss * r % p, ss * r * r % p))
    return homs


def eval_vec_mod(vec, images, p):
    v = 0
    for co, im in zip(vec, images):
        q = Fraction(co)
        den = q.denominator
        if den % p == 0:
            return None
        num = (q.numerator % p) * pow(den % p, p - 2, p) % p
        v = (v + num * im) % p
    return v


def legendre(a, p):
    a %= p
    if a == 0:
        return 0
    return 1 if pow(a, (p - 1) // 2, p) == 1 else -1


def build_case(cid, K, dim, us, ds, grupo, f_coeffs_int, field_type,
               field_params, gen_homs_primes=6000, medido=None, extra=None):
    gens = list(us) + list(ds)
    n = len(gens)
    one = (Fraction(1),) + (Fraction(0),) * (dim - 1)
    prod = [None] * (1 << n)
    prod[0] = one
    for mask in range(1, 1 << n):
        lb = mask & -mask
        i = lb.bit_length() - 1
        prod[mask] = K.mul(prod[mask ^ lb], gens[i])
    # square masks & roots
    sq_roots = []
    nonsq_masks = []
    sq_masks = []
    for mask in range(1 << n):
        ok, r = K.is_square(prod[mask])
        if ok:
            sq_masks.append(mask)
            sq_roots.append([mask, vecstr(r if r is not None else
                                          ((1,) + (0,) * (dim - 1)))])
        else:
            nonsq_masks.append(mask)
    # prime witnesses for non-squares
    den_pr = set()
    for e in prod:
        for co in e:
            q = Fraction(co)
            for pr in prime_list(10):
                pass
            d = q.denominator
            k = 2
            while k * k <= d:
                if d % k == 0:
                    den_pr.add(k)
                    while d % k == 0: d //= k
                k += 1
            if d > 1: den_pr.add(d)
    remaining = set(nonsq_masks)
    witnesses = {}
    for p in prime_list(gen_homs_primes):
        if p == 2 or p in den_pr:
            continue
        homs = basis_images_mod(field_type, field_params, p)
        for images in homs:
            if not remaining:
                break
            for mask in list(remaining):
                val = eval_vec_mod(prod[mask], images, p)
                if val is None or val == 0:
                    continue
                if legendre(val, p) == -1:
                    if field_type == "monic":
                        hom_json = [int(x) for x in images]
                    else:
                        hom_json = [int(x) for x in images]
                    witnesses[mask] = (p, hom_json)
                    remaining.remove(mask)
            if not remaining:
                break
        if not remaining:
            break
    if remaining:
        raise RuntimeError(f"{cid}: sin testigos para {len(remaining)} mascaras")
    S = set(sq_masks)
    # invariantes from square mask set (same algorithm que el verificador)
    d = len(us)
    inv = invariants_from_square_set(d, S, grupo["nombre"])
    # comprobar que coincide con el campo
    info = ns["subspace_info"](K, us, ds, dim)
    for key in ("ru", "rv", "rd", "dimW", "interUD", "interDV", "rank_MW"):
        assert inv[key] == info[key], (cid, key, inv[key], info[key])
    assert inv["coords_W"] == info["coords_W"]
    assert inv["coords_U"] == info["coords_U"]
    # g_d = f(Z^2 + 4 ell) via polinomios simbólicos sobre listas
    ell = extra["ell"] if extra else None
    rec = {
        "id": cid,
        "grupo": grupo,
        "polinomio": [str(c) for c in f_coeffs_int],
        "campo": {"tipo": field_type, **field_params},
        "ell": str(ell) if ell is not None else None,
        "u": [vecstr(x) for x in us],
        "d": [vecstr(x) for x in ds],
        "square_roots": sq_roots,
        "nonsquare_witnesses": [[m, witnesses[m][0], witnesses[m][1]]
                                for m in sorted(witnesses)],
        "invariantes": inv,
        "orden_ley_g_d": grupo["orden"] * (2 ** inv["rd"]),
        "orden_ley_P": grupo["orden"] * (2 ** (inv["ru"] + inv["rv"])),
    }
    if medido is not None:
        rec["galois_g_d_medido"] = medido
    if extra:
        rec["extra"] = {k: v for k, v in extra.items() if k != "ell"}
    # g_d(Z) = f(Z^2 + 4*ell), coeficientes ascendentes en Z
    if ell is not None:
        rec["g_d"] = [str(c) for c in g_d_coeffs(f_coeffs_int, ell)]
    return rec


def _poly_mul(a, b):
    r = [Fraction(0)] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            r[i + j] += x * y
    return r


def g_d_coeffs(f_asc, ell):
    """Composición f(Z^2 + 4 ell), ascendente en Z."""
    c = Fraction(4) * Fraction(ell)
    comp = [Fraction(0)] * (2 * (len(f_asc) - 1) + 1)
    comp[0] = c
    comp[2] = Fraction(1)
    out = [Fraction(0)]
    powp = [Fraction(1)]
    for coef in f_asc:
        # sumar coef * powp
        if len(out) < len(powp):
            out += [Fraction(0)] * (len(powp) - len(out))
        for i, v in enumerate(powp):
            out[i] += Fraction(coef) * v
        powp = _poly_mul(powp, comp)
    while len(out) > 1 and out[-1] == 0:
        out.pop()
    return out


def invariants_from_square_set(d, S, grupo_nombre=""):
    S = set(S)
    low = (1 << d) - 1
    relU = [m for m in S if m <= low]
    relD = [m >> d for m in S if (m & low) == 0]
    ru = d - f2_rank(relU)
    rd = d - f2_rank(relD)
    rel_all = list(S)
    dimW = 2 * d - f2_rank(rel_all)
    rv = dimW - ru
    # base U (indices de u_i) por extension codiciosa
    B_U = []
    for i in range(d):
        in_span = False
        for m in range(1 << len(B_U)):
            combo = 0
            for j, bi in enumerate(B_U):
                if m >> j & 1:
                    combo ^= (1 << bi)
            if ((1 << i) ^ combo) in S:
                in_span = True; break
        if not in_span:
            B_U.append(i)
    assert len(B_U) == ru, (len(B_U), ru)
    # base W (indices 0..2d-1: 0..d-1=u, d..2d-1=d)
    B_W = []
    for g in range(2 * d):
        in_span = False
        for m in range(1 << len(B_W)):
            combo = 0
            for j, bi in enumerate(B_W):
                if m >> j & 1:
                    combo ^= (1 << bi)
            if ((1 << g) ^ combo) in S:
                in_span = True; break
        if not in_span:
            B_W.append(g)
    assert len(B_W) == dimW, (len(B_W), dimW)

    def coords_in(gen, B):
        for m in range(1 << len(B)):
            combo = 0
            for j, bi in enumerate(B):
                if m >> j & 1:
                    combo ^= (1 << bi)
            if ((1 << gen) ^ combo) in S:
                return m
        return None

    coords_W = [coords_in(d + i, B_W) for i in range(d)]
    coords_U = [coords_in(d + i, B_U) for i in range(d)]
    assert all(c is not None for c in coords_W)
    rank_MW = f2_rank(coords_W)
    rank_MU = None if any(c is None for c in coords_U) else f2_rank(coords_U)
    interUD = ru + rd - dimW
    V_coords = [1 << i for i in range(ru, dimW)]
    rank_DV = f2_rank([c for c in coords_W if c is not None] + V_coords)
    interDV = rd + rv - rank_DV
    # alineacion diagonal [d_i]=[u_i]
    aligned = all((((1 << i) ^ (1 << (d + i))) in S) for i in range(d))
    cls = classify(d, ru, rv, rd, dimW, interUD, interDV, rank_MW, rank_MU,
                   coords_W, coords_U, aligned, B_W, grupo_nombre)
    return {
        "ru": ru, "rv": rv, "rd": rd, "dimW": dimW,
        "dim_U_D": dimW, "interUD": interUD, "interDV": interDV,
        "rank_MW": rank_MW, "rank_MU": rank_MU,
        "B_U_idx": B_U, "B_W_idx": B_W,
        "coords_W": coords_W, "coords_U": coords_U,
        "aligned_diagonal": aligned, "clase": cls,
        "sq_masks": sorted(S),
    }


def classify(d, ru, rv, rd, dimW, interUD, interDV, rank_MW, rank_MU,
             coords_W, coords_U, aligned, B_W, grupo_nombre=""):
    if ru == 0:
        if rank_MW == rd:
            return "diagonal_O_U0_MW_identidad"
        return "U_trivial"
    if aligned:
        return "diagonal_E"
    if rd == 1:
        return "central"
    if all(c is not None for c in coords_U):
        if ru == d:
            masks = coords_U
            powers = all(m is not None and m > 0 and (m & (m - 1)) == 0
                         for m in masks)
            if powers and len(set(masks)) == d:
                return "cruzada_permutacion"
            if d == 3 and set(masks) == {3, 5, 6}:
                if grupo_nombre == "S3":
                    return "cuarta_orbita_S3_J-I"
                if grupo_nombre == "C3":
                    return "cuarta_orbita_C3_I+sigma"
                return "cuarta_orbita_rango2"
            return f"otra_hom_U_rango_{rank_MU}"
        return f"hom_U_rango_{rank_MU}"
    if ru == d and rv > 0 and interUD == 0:
        return "cruzada_en_W_D_disjunta"
    if rd == dimW and interUD > 0 and rv > 0:
        return "mixta_U_sub_D_D_igual_W"
    return "mixta_en_W"


def main():
    cases = []
    # 1. S3 cruzada, ell=2
    K = S3Real(-4, 1); us = list(K.roots_us()); ell = Fraction(2)
    ds = [tuple(u[j] - (4 * ell if j == 0 else 0) for j in range(6)) for u in us]
    g = {"nombre": "S3", "orden": 6, "d": 3, "r_perm": 2,
         "generadores": [[1, 0, 2], [1, 2, 0]]}
    cases.append(build_case("s3_cruzada", K, 6, us, ds, g,
                            [1, -4, 0, 1], "s3", {"p": -4, "q": 1, "D": 229},
                            medido={"orden": 48, "tipo": "orden 48 (Paso29)"},
                            extra={"ell": ell,
                                   "nota": "D∩U=0, W=U⊕D dim6; rango3 es inclusion D→W"}))
    # 2. S3 central, ell=1
    K = S3Real(-4, 1); us = list(K.roots_us()); ell = Fraction(1)
    ds = [tuple(u[j] - (4 * ell if j == 0 else 0) for j in range(6)) for u in us]
    cases.append(build_case("s3_central", K, 6, us, ds, g,
                            [1, -4, 0, 1], "s3", {"p": -4, "q": 1, "D": 229},
                            medido={"orden": 12, "tipo": "C6⋊C2 (Paso29)"},
                            extra={"ell": ell, "nota": "M=J3 rango1"}))
    # 3. S3 cuarta orbita, ell=1/2
    K = S3Real(-21, -2); us = list(K.roots_us()); ell = Fraction(1, 2)
    ds = [tuple(u[j] - (4 * ell if j == 0 else 0) for j in range(6)) for u in us]
    cases.append(build_case("s3_cuarta_orbita", K, 6, us, ds, g,
                            [-2, -21, 0, 1], "s3", {"p": -21, "q": -2, "D": 36936},
                            medido={"orden": 24, "tipo": "orden 24"},
                            extra={"ell": ell, "nota": "M=[6,5,3]=J3-I3, rango2"}))
    # 4. S3 Delta<0 diagonal O, ell=1
    K = S3Complex(-8, -9); us = list(K.roots_us()); ell = Fraction(1)
    ds = [tuple(u[j] - (4 * ell if j == 0 else 0) for j in range(6)) for u in us]
    cases.append(build_case("s3_delta_neg", K, 6, us, ds, g,
                            [-9, -8, 0, 1], "s3", {"p": -8, "q": -9, "D": -139},
                            medido={"orden": 48, "tipo": "orden 48"},
                            extra={"ell": ell, "nota": "U=0, W=D, M=I_D, P=R(T)R(-T)"}))
    Tsp = sp.symbols("T")
    f_sym = sp.Symbol("x")**3 - 8 * sp.Symbol("x") - 9
    P12 = sp.Poly(sp.expand(Tsp**6 * f_sym.subs(sp.Symbol("x"), (Tsp + 1/Tsp)**2)), Tsp)
    R6 = sp.Poly(Tsp**6 - 2*Tsp**5 + 5*Tsp**4 - 7*Tsp**3 + 5*Tsp**2 - 2*Tsp + 1, Tsp)
    cases[-1]["extra"]["P12_coeffs"] = [str(c) for c in P12.all_coeffs()[::-1]]
    cases[-1]["extra"]["R_coeffs"] = [str(c) for c in R6.all_coeffs()[::-1]]
    cases[-1]["extra"]["R_neg_coeffs"] = [str(c) for c in sp.Poly(R6.as_expr().subs(Tsp, -Tsp), Tsp).all_coeffs()[::-1]]
    # 5. C3 diagonal, ell=1
    K = CubicC3(3, -6, 1); us = list(K.units_roots()); ell = Fraction(1)
    ds = [tuple(u[j] - (4 * ell if j == 0 else 0) for j in range(3)) for u in us]
    gc = {"nombre": "C3", "orden": 3, "d": 3, "r_perm": 3,
          "generadores": [[1, 2, 0]]}
    cases.append(build_case("c3_diagonal", K, 3, us, ds, gc,
                            [-1, -6, -3, 1], "monic",
                            {"f_int": [-1, -6, -3, 1]},
                            medido={"orden": 12, "tipo": "C3⋉(Z/2)^2 (Paso29)"},
                            extra={"ell": ell, "nota": "M=[1,2,3] sobre ru=2"}))
    # 6. C3 cuarta orbita, ell=1/4
    K = CubicC3(-5, -8, -1); us = list(K.units_roots()); ell = Fraction(1, 4)
    ds = [tuple(u[j] - (4 * ell if j == 0 else 0) for j in range(3)) for u in us]
    cases.append(build_case("c3_cuarta_orbita", K, 3, us, ds, gc,
                            [1, -8, 5, 1], "monic",
                            {"f_int": [1, -8, 5, 1]},
                            medido={"orden": 12, "tipo": "orden 12"},
                            extra={"ell": ell, "nota": "M=[5,3,6]=I+sigma, rango2"}))
    # 7. C4 central, ell=1/2
    K = C4Field(); us = list(K.roots_us()); ell = Fraction(1, 2)
    ds = [tuple(u[j] - (4 * ell if j == 0 else 0) for j in range(4)) for u in us]
    gc4 = {"nombre": "C4", "orden": 4, "d": 4, "r_perm": 4,
           "generadores": [[2, 3, 1, 0]]}
    cases.append(build_case("c4_central", K, 4, us, ds, gc4,
                            [2, 0, -4, 0, 1], "monic",
                            {"f_int": [2, 0, -4, 0, 1]},
                            medido={"orden": 8, "tipo": "C8 (cociclo no escindido)"},
                            extra={"ell": ell, "nota": "rd=1, cociclo C8 no escindido"}))
    # 8. V4 mixta, ell=1/4
    K = V4Field(); us = list(K.roots_us()); ell = Fraction(1, 4)
    ds = [tuple(u[j] - (4 * ell if j == 0 else 0) for j in range(4)) for u in us]
    gv4 = {"nombre": "V4", "orden": 4, "d": 4, "r_perm": 4,
           "generadores": [[1, 0, 3, 2], [2, 3, 0, 1]]}
    cases.append(build_case("v4_mixta", K, 4, us, ds, gv4,
                            [1, 0, -4, 0, 1], "monic",
                            {"f_int": [1, 0, -4, 0, 1]},
                            extra={"ell": ell, "nota": "U⊂D=W; ru=2,rv=2,rd=4"}))

    # cocycle C4: datos verificables
    Zs = sp.symbols("z")
    gd4 = sp.Poly(sp.expand((sp.Symbol("Z")**2 + 2)**4 - 4*(sp.Symbol("Z")**2 + 2)**2 + 2),
                  sp.Symbol("Z"))
    gd_coeffs = [int(c) for c in gd4.all_coeffs()[::-1]]
    cocycle = {
        "descripcion": "C4, f=x^4-4x^2+2, ell=1/2: Gal(L/Q)=C8 no escindido",
        "g_d": [str(c) for c in gd_coeffs],
        "phi32": [str(c) for c in [1] + [0] * 15 + [1]],
        "estabilizador": [1, 15],
        "unidades_mod32": [a for a in range(1, 32, 2)],
        "generador_quociente": 5,
    }

    # frontera d=4: curva de norma y multiples de R
    # E: Y^2 = X^3 -32 X^2 -512 X + 16384, R=(16,64), T=(32,0)
    a2, a4, a6 = -32, -512, 16384

    def eadd(P, Q):
        if P is None: return Q
        if Q is None: return P
        x1, y1 = P; x2, y2 = Q
        if x1 == x2:
            if y1 + y2 == 0: return None
            m = (3 * x1 * x1 + 2 * a2 * x1 + a4) / (2 * y1)
        else:
            m = (y2 - y1) / (x2 - x1)
        x3 = m * m - a2 - x1 - x2
        y3 = -(y1 + m * (x3 - x1))
        return (x3, y3)

    def emul(P, n):
        if n < 0:
            return emul((P[0], -P[1]), -n)
        R0 = None; A = P
        while n:
            if n & 1: R0 = eadd(R0, A)
            A = eadd(A, A); n >>= 1
        return R0

    def ell_of(P):
        if P is None: return None
        X, Y = P
        return 2 * Y / (X * X - 512)

    R = (Fraction(16), Fraction(64))
    a3v = math.sqrt(2 - math.sqrt(2))
    K4 = C4Field()
    a1_elem = (Fraction(0), Fraction(1), Fraction(0), Fraction(0))
    # testigos de no-cuadrado para A=(alpha-x)/alpha en puntos dentro de ventana
    # usamos busqueda de primos con alpha -> r
    f4int = [2, 0, -4, 0, 1]
    primes_ft = prime_list(3000)
    puntos = []
    for n in range(0, 11):
        P = emul(R, n)
        if P is None:
            puntos.append({"n": n, "infinito": True})
            continue
        ell = ell_of(P)
        X, Y = P
        yq = X * ell * ell / 2 - 1
        x = 4 * ell
        # verificar cuartica y signo
        val = x**4 - 4*x**2 + 2
        assert yq * yq == val / 2, (n, ell, yq, val)
        inside = abs(float(x)) < a3v
        rec = {"n": n, "X": ratstr(X), "Y": ratstr(Y), "ell": ratstr(ell),
               "x": ratstr(x), "y": ratstr(yq), "en_ventana_signos": bool(inside)}
        if n > 0 and inside:
            # A = (alpha-x)/alpha = 1 - x/alpha. Buscar primo r con f(r)=0,
            # y que A(r) sea no residuo cuadratico.
            wit = None
            for p in primes_ft:
                if p == 2 or p in {2, 3, 5, 7}:
                    pass
                for r in roots_mod_poly(f4int, p):
                    der = eval_poly_mod([0, 0, -8, 0, 4], r, p)
                    if der == 0:
                        continue
                    # A(alpha=r) = (r - x)/r; x racional mod p
                    qx = Fraction(x)
                    if qx.denominator % p == 0:
                        continue
                    xm = (qx.numerator % p) * pow(qx.denominator % p, p - 2, p) % p
                    if r == 0:
                        continue
                    am = (r - xm) % p * pow(r, p - 2, p) % p
                    if am != 0 and legendre(am, p) == -1:
                        wit = [p, r]; break
                if wit: break
            assert wit is not None, (n, ell)
            rec["testigo_no_cuadrado_A"] = wit
            rec["A_es_cuadrado_en_K"] = False
        elif n > 0:
            rec["A_es_cuadrado_en_K"] = "fuera de ventana (signo falla)"
        puntos.append(rec)
    frontera = {
        "polinomio": [2, 0, -4, 0, 1],
        "ecuacion_norma": "y^2 = f(4*l)/2 = 128*l^4 - 32*l^2 + 1",
        "curva_eliptica": {"a2": a2, "a4": a4, "a6": a6,
                           "generador_R": [16, 64], "torsion_T": [32, 0]},
        "ventana_signos": "|4l| < sqrt(2-sqrt(2)) ~ 0.765366865",
        "puntos_nR": puntos,
    }

    recibo = {
        "version": "H_HECKE_M v3.0",
        "campos": ["monic", "s3"],
        "casos": cases,
        "cocycle_C4": cocycle,
        "frontera_d4": frontera,
    }
    outp = os.path.join(BASE, "RECIBO_H_HECKE_M.json")
    with open(outp, "w", encoding="utf-8") as fh:
        json.dump(recibo, fh, ensure_ascii=False, sort_keys=True, indent=1)
        fh.write("\n")
    print("escrito", outp, "casos:", len(cases))
    for c in cases:
        inv = c["invariantes"]
        print(c["id"], "ru", inv["ru"], "rv", inv["rv"], "rd", inv["rd"],
              "dimW", inv["dimW"], "clase", inv["clase"],
              "M_W", inv["coords_W"], "M_U", inv["coords_U"])


if __name__ == "__main__":
    main()
