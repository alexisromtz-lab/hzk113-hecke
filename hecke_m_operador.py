#!/usr/bin/env python3
"""H_HECKE_M v3.0 — operador exacto para HZK_113 (Python puro, sin floats).

Uso:
  python3 -B hecke_m_operador.py --verificar
  python3 -B hecke_m_operador.py --listar
  python3 -B hecke_m_operador.py --caso s3_cruzada
  python3 -B hecke_m_operador.py --json
  python3 -B hecke_m_operador.py --self-test

Verifica de forma exacta el recibo `RECIBO_H_HECKE_M.json`:
  - aritmetica de cuerpos (Q[x]/(f) y S3 con sqrt(D));
  - raices cuadradas explicitas y testigos de no-cuadrado modulo primos;
  - espacios U,D,W=U+D, intersecciones, matriz M_W/M_U y clase de orbita;
  - accion de G (rango de permutacion y estabilidad del espacio de relaciones);
  - cociclo C4: Gal(L/Q)=C8 no escindido;
  - frontera d=4: curva de norma eliptica y puntos nR en la ventana de signos.
"""
import json
import os
import sys
from fractions import Fraction

BASE = os.path.dirname(os.path.abspath(__file__))
RECIBO = os.path.join(BASE, "RECIBO_H_HECKE_M.json")


def rat(s):
    return Fraction(s)


def vec(lst):
    return tuple(Fraction(x) for x in lst)


def zero(dim):
    return (Fraction(0),) * dim


def is_zero(v):
    return all(x == 0 for x in v)


def add_scalar(v, c):
    r = list(v)
    r[0] += Fraction(c)
    return tuple(r)


# ----------------------------------------------------------------------
# Cuerpos exactos
# ----------------------------------------------------------------------
class MonicField:
    """K = Q[x]/(f), f monico de grado d con coeficientes racionales."""
    def __init__(self, f_asc):
        self.f = [Fraction(x) for x in f_asc]
        self.dim = len(self.f) - 1
        assert self.f[-1] == 1

    def mul(self, u, v):
        d = self.dim
        w = [Fraction(0)] * (2 * d - 1)
        for i in range(d):
            if u[i] == 0:
                continue
            for j in range(d):
                if v[j] != 0:
                    w[i + j] += u[i] * v[j]
        # reducir usando f monico
        for k in range(len(w) - 1, d - 1, -1):
            c = w[k]
            if c:
                w[k] = Fraction(0)
                for j in range(d):
                    if self.f[j] != 0:
                        w[k - d + j] -= c * self.f[j]
        return tuple(w[:d])

    def add(self, u, v):
        return tuple(u[i] + v[i] for i in range(self.dim))


class S3FieldMul:
    """K = Q(theta,y)/(theta^3+p*theta+q, y^2-D), base (1,th,th^2,y,yth,yth^2)."""
    def __init__(self, p, q, D):
        self.p = int(p); self.q = int(q); self.D = Fraction(D)
        self.dim = 6

    def _mul3(self, u, v):
        p, q = self.p, self.q
        a0, a1, a2 = u; b0, b1, b2 = v
        r = [Fraction(0)] * 5
        for i, x in enumerate(u):
            for j, y in enumerate(v):
                r[i + j] += x * y
        # x^3 = -p x - q ; x^4 = -p x^2 - q x
        r1 = [r[0], r[1], r[2]]
        # r3 x^3 -> r3*(-p x - q)
        r1[0] -= r[3] * q
        r1[1] -= r[3] * p
        # r4 x^4 -> r4*(-p x^2 - q x)
        r1[1] -= r[4] * q
        r1[2] -= r[4] * p
        return tuple(r1)

    def mul(self, u, v):
        Au, Bu = (u[0], u[1], u[2]), (u[3], u[4], u[5])
        Av, Bv = (v[0], v[1], v[2]), (v[3], v[4], v[5])
        AC = self._mul3(Au, Av)
        BD = self._mul3(Bu, Bv)
        AD = self._mul3(Au, Bv)
        BC = self._mul3(Bu, Av)
        D = self.D
        return tuple(AC[i] + D * BD[i] for i in range(3)) + \
               tuple(AD[i] + BC[i] for i in range(3))


def make_field(campo):
    if campo["tipo"] == "monic":
        return MonicField(campo["f_int"])
    if campo["tipo"] == "s3":
        return S3FieldMul(campo["p"], campo["q"], campo["D"])
    raise ValueError("campo desconocido")


# ----------------------------------------------------------------------
# F2 utilidades
# ----------------------------------------------------------------------
def f2_rank(masks):
    piv = {}
    for m in masks:
        v = m
        while v:
            p = v.bit_length() - 1
            if p in piv:
                v ^= piv[p]
            else:
                piv[p] = v
                break
    return len(piv)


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


def invariants_from_square_set(d, S, grupo_nombre=""):
    S = set(S)
    low = (1 << d) - 1
    relU = [m for m in S if m <= low]
    relD = [m >> d for m in S if (m & low) == 0]
    ru = d - f2_rank(relU)
    rd = d - f2_rank(relD)
    dimW = 2 * d - f2_rank(list(S))
    rv = dimW - ru
    B_U = []
    for i in range(d):
        in_span = False
        for m in range(1 << len(B_U)):
            combo = 0
            for j, bi in enumerate(B_U):
                if m >> j & 1:
                    combo ^= (1 << bi)
            if ((1 << i) ^ combo) in S:
                in_span = True
                break
        if not in_span:
            B_U.append(i)
    assert len(B_U) == ru
    B_W = []
    for g in range(2 * d):
        in_span = False
        for m in range(1 << len(B_W)):
            combo = 0
            for j, bi in enumerate(B_W):
                if m >> j & 1:
                    combo ^= (1 << bi)
            if ((1 << g) ^ combo) in S:
                in_span = True
                break
        if not in_span:
            B_W.append(g)
    assert len(B_W) == dimW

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


# ----------------------------------------------------------------------
# Aritmetica modular y testigos de no-cuadrado
# ----------------------------------------------------------------------
def is_prime(n):
    if n < 2:
        return False
    d = 2
    while d * d <= n:
        if n % d == 0:
            return False
        d += 1
    return True


def poly_trim(a):
    a = list(a)
    while a and a[-1] == 0:
        a.pop()
    return a


def poly_gcd_modp(a, b, p):
    a = [x % p for x in a]
    b = [x % p for x in b]
    a = poly_trim(a); b = poly_trim(b)
    while b:
        # a mod b
        inv_lc = pow(b[-1], p - 2, p)
        db = len(b) - 1
        while len(a) >= len(b):
            c = a[-1] * inv_lc % p
            shift = len(a) - len(b)
            for i in range(len(b)):
                a[shift + i] = (a[shift + i] - c * b[i]) % p
            a = poly_trim(a)
        a, b = b, a
    return a


def poly_derivative(a):
    return [i * a[i] for i in range(1, len(a))]


def eval_poly_mod(coeffs, r, p):
    v = 0
    for c in reversed(coeffs):
        v = (v * r + c) % p
    return v


def legendre(a, p):
    a %= p
    if a == 0:
        return 0
    return 1 if pow(a, (p - 1) // 2, p) == 1 else -1


def eval_vec_mod(v, images, p):
    out = 0
    for co, im in zip(v, images):
        q = Fraction(co)
        den = q.denominator
        if den % p == 0:
            return None
        num = (q.numerator % p) * pow(den % p, p - 2, p) % p
        out = (out + num * (im % p)) % p
    return out


def check_witness(field, campo, elem, p, images):
    assert is_prime(p) and p != 2
    images = [int(x) % p for x in images]
    if campo["tipo"] == "monic":
        f_int = [int(x) for x in campo["f_int"]]
        assert len(images) == field.dim
        assert images[0] == 1 % p
        r = images[1]
        for j in range(field.dim):
            assert images[j] == pow(r, j, p)
        assert eval_poly_mod(f_int, r, p) == 0
        der = poly_derivative(f_int)
        assert eval_poly_mod(der, r, p) != 0
        g = poly_gcd_modp(f_int, der, p)
        assert len(g) == 1 and g[0] % p != 0
    elif campo["tipo"] == "s3":
        p0, q0, D = int(campo["p"]), int(campo["q"]), int(campo["D"])
        f_int = [q0, p0, 0, 1]
        der = [p0, 0, 3]
        assert D % p != 0
        assert len(images) == 6
        r = images[1]; s = images[3]
        assert images[0] == 1 % p
        assert images[2] == r * r % p
        assert images[4] == s * r % p
        assert images[5] == s * r * r % p
        assert (s * s - D) % p == 0
        assert eval_poly_mod(f_int, r, p) == 0
        assert eval_poly_mod(der, r, p) != 0
        g = poly_gcd_modp(f_int, der, p)
        assert len(g) == 1 and g[0] % p != 0
    else:
        raise ValueError("campo")
    val = eval_vec_mod(elem, images, p)
    assert val is not None and val != 0
    assert legendre(val, p) == -1


# ----------------------------------------------------------------------
# Polinomios / ciclotonico / curva eliptica
# ----------------------------------------------------------------------
def poly_mul(a, b):
    r = [Fraction(0)] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            r[i + j] += x * y
    return r


def poly_add(a, b):
    n = max(len(a), len(b))
    r = [Fraction(0)] * n
    for i, x in enumerate(a):
        r[i] += x
    for i, y in enumerate(b):
        r[i] += y
    return r


def poly_pow(a, n):
    r = [Fraction(1)]
    b = list(a)
    while n:
        if n & 1:
            r = poly_mul(r, b)
        b = poly_mul(b, b); n >>= 1
    return r


def g_d_coeffs(f_asc, ell):
    c = Fraction(4) * Fraction(ell)
    comp = [Fraction(0)] * (2 * (len(f_asc) - 1) + 1)
    comp[0] = c; comp[2] = Fraction(1)
    out = [Fraction(0)]
    powp = [Fraction(1)]
    for coef in f_asc:
        if len(out) < len(powp):
            out += [Fraction(0)] * (len(powp) - len(out))
        for i, v in enumerate(powp):
            out[i] += Fraction(coef) * v
        powp = poly_mul(powp, comp)
    while len(out) > 1 and out[-1] == 0:
        out.pop()
    return out


def P_poly_coeffs(f_asc, ell, d):
    """P_{4d}(T) = T^{2d} f((T + ell/T)^2), coeficientes ascendentes."""
    ell = Fraction(ell)
    # y = (T^2 + ell)^2 / T^2; y^k = (T^2+ell)^{2k} / T^{2k}
    out = [Fraction(0)] * (4 * d + 1)
    for k, coef in enumerate(f_asc):
        if k > d:
            raise ValueError("f de grado insuficiente")
        if coef == 0:
            continue
        poly = poly_pow([ell, Fraction(0), Fraction(1)], 2 * k)  # (ell+T^2)^{2k}
        shift = 2 * d - 2 * k
        for i, v in enumerate(poly):
            out[shift + i] += Fraction(coef) * v
    # recortar al grado maximo
    while len(out) > 1 and out[-1] == 0:
        out.pop()
    return out


def mul_phi(a, b):
    """Producto en Z[z]/(z^16+1), vectores de longitud 16."""
    c = [0] * 31
    for i in range(16):
        if a[i] == 0:
            continue
        for j in range(16):
            if b[j] != 0:
                c[i + j] += a[i] * b[j]
    for k in range(30, 15, -1):
        c[k - 16] -= c[k]
    return [c[i] for i in range(16)]


def add_phi(a, b, sgn=1):
    return [a[i] + sgn * b[i] for i in range(16)]


def zpow_phi(m):
    m %= 32
    r = [0] * 16
    if m >= 16:
        r[m - 16] = -1
    else:
        r[m] = 1
    return r


def beta_phi(a):
    return add_phi(zpow_phi(a), zpow_phi((-a) % 32), -1)


def eval_phi_poly(coeffs_asc, xphi):
    r = [0] * 16
    for c in reversed(coeffs_asc):
        r = mul_phi(r, xphi)
        r[0] += int(c)
    return r


def eadd(P, Q, a2, a4):
    if P is None:
        return Q
    if Q is None:
        return P
    x1, y1 = P; x2, y2 = Q
    if x1 == x2:
        if y1 + y2 == 0:
            return None
        m = (3 * x1 * x1 + 2 * a2 * x1 + a4) / (2 * y1)
    else:
        m = (y2 - y1) / (x2 - x1)
    x3 = m * m - a2 - x1 - x2
    y3 = -(y1 + m * (x3 - x1))
    return (x3, y3)


def emul(P, n, a2, a4):
    if n < 0:
        return emul((P[0], -P[1]), -n, a2, a4)
    R = None; A = P
    while n:
        if n & 1:
            R = eadd(R, A, a2, a4)
        A = eadd(A, A, a2, a4)
        n >>= 1
    return R


def inside_sign_window(x):
    """|x| < sqrt(2-sqrt(2)) sin floats: x^2 < 2 y (2-x^2)^2 > 2."""
    x2 = x * x
    return x2 < 2 and (2 - x2) ** 2 > 2


# ----------------------------------------------------------------------
# Grupo de permutaciones
# ----------------------------------------------------------------------
def perm_group_closure(gens, d):
    ident = tuple(range(d))
    seen = {ident}
    stack = [ident]
    while stack:
        a = stack.pop()
        for g in gens:
            b = tuple(a[g[i]] for i in range(d))
            if b not in seen:
                seen.add(b)
                stack.append(b)
    return seen


def orbital_rank(group, d):
    pairs = [(i, j) for i in range(d) for j in range(d)]
    seen = set(); cnt = 0
    for p in pairs:
        if p in seen:
            continue
        cnt += 1
        stack = [p]
        seen.add(p)
        while stack:
            i, j = stack.pop()
            for g in group:
                q = (g[i], g[j])
                if q not in seen:
                    seen.add(q)
                    stack.append(q)
    return cnt


def permute_mask(mask, d, perm):
    out = 0
    for i in range(d):
        if mask >> i & 1:
            out |= 1 << perm[i]
        if mask >> (d + i) & 1:
            out |= 1 << (d + perm[i])
    return out


# ----------------------------------------------------------------------
# Verificacion de un caso
# ----------------------------------------------------------------------
def eval_poly_field(coeffs_asc, elem, field):
    res = zero(field.dim)
    for c in reversed(coeffs_asc):
        res = field.mul(res, elem)
        res = add_scalar(res, c)
    return res


def verify_case(case):
    cid = case["id"]
    campo = case["campo"]
    field = make_field(campo)
    dim = field.dim
    u = [vec(x) for x in case["u"]]
    dv = [vec(x) for x in case["d"]]
    d = len(u)
    assert len(dv) == d and d >= 2
    assert len(u[0]) == dim
    ell = rat(case["ell"])
    x = Fraction(4) * ell
    f_asc = [Fraction(c) for c in case["polinomio"]]
    # polinomio monico de grado d
    assert len(f_asc) == d + 1 and f_asc[-1] == 1
    if campo["tipo"] == "s3":
        assert int(campo["p"]) == int(f_asc[1])
        assert int(campo["q"]) == int(f_asc[0])
    # raices u_i y d_i = u_i - 4 ell
    for i in range(d):
        assert is_zero(eval_poly_field(f_asc, u[i], field)), (cid, "f(u_i)", i)
        expected_d = list(u[i]); expected_d[0] -= x
        assert tuple(expected_d) == dv[i], (cid, "d_i", i)
    # g_d coincidente
    gd_stored = [Fraction(c) for c in case["g_d"]]
    gd_calc = g_d_coeffs(f_asc, ell)
    while len(gd_calc) > 1 and gd_calc[-1] == 0:
        gd_calc.pop()
    assert gd_stored == gd_calc, (cid, "g_d")

    gens = u + dv
    n = 2 * d
    prod = [None] * (1 << n)
    prod[0] = (Fraction(1),) + (Fraction(0),) * (dim - 1)
    for mask in range(1, 1 << n):
        lb = mask & -mask
        i = lb.bit_length() - 1
        prod[mask] = field.mul(prod[mask ^ lb], gens[i])

    sq_roots = {int(m): vec(r) for m, r in case["square_roots"]}
    nonsq = {int(m): (int(p), [int(z) for z in im])
             for m, p, im in case["nonsquare_witnesses"]}
    allm = set(range(1 << n))
    assert set(sq_roots).isdisjoint(nonsq)
    assert set(sq_roots) | set(nonsq) == allm
    for m, r in sq_roots.items():
        assert field.mul(r, r) == prod[m], (cid, "cuadrado", m)
    for m, (p, im) in nonsq.items():
        check_witness(field, campo, prod[m], p, im)

    inv = invariants_from_square_set(d, set(sq_roots), case["grupo"]["nombre"])
    stored = case["invariantes"]
    for k, v in inv.items():
        assert stored[k] == v, (cid, "invariante", k, stored[k], v)

    # grupo: orden, rango de permutacion, estabilidad del espacio de relaciones
    grupo = case["grupo"]
    gens_perm = [tuple(g) for g in grupo["generadores"]]
    grp = perm_group_closure(gens_perm, d)
    assert len(grp) == grupo["orden"], (cid, "orden G", len(grp))
    assert orbital_rank(grp, d) == grupo["r_perm"], (cid, "r(G)")
    S = set(sq_roots)
    for g in gens_perm:
        for m in S:
            assert permute_mask(m, d, g) in S, (cid, "G-estabilidad", m, g)
    # leyes de orden
    assert case["orden_ley_g_d"] == grupo["orden"] * (2 ** inv["rd"])
    assert case["orden_ley_P"] == grupo["orden"] * (2 ** (inv["ru"] + inv["rv"]))

    # extras
    ex = case.get("extra", {})
    if cid == "s3_delta_neg":
        R = [Fraction(c) for c in ex["R_coeffs"]]
        Rn = [Fraction(c) for c in ex["R_neg_coeffs"]]
        P12 = [Fraction(c) for c in ex["P12_coeffs"]]
        calcP = P_poly_coeffs(f_asc, ell, d)
        while len(calcP) > 1 and calcP[-1] == 0:
            calcP.pop()
        assert calcP == P12, (cid, "P12 formula")
        prodR = poly_mul(R, Rn)
        assert prodR == P12, (cid, "R(T)R(-T)")
    return inv


def verify_cocycle(rec):
    cc = rec["cocycle_C4"]
    f_asc = [Fraction(c) for c in rec["casos"][[c["id"] for c in rec["casos"]]
                                        .index("c4_central")]["polinomio"]]
    ell = rat([c for c in rec["casos"]
               if c["id"] == "c4_central"][0]["ell"])
    gd = g_d_coeffs(f_asc, ell)
    gd_stored = [Fraction(c) for c in cc["g_d"]]
    assert gd == gd_stored
    phi = [int(c) for c in cc["phi32"]]
    assert phi == [1] + [0] * 15 + [1]
    beta = beta_phi(1)
    # g_d(beta)=0 en Z[z]/(z^16+1)
    val = eval_phi_poly([int(c) for c in cc["g_d"]], beta)
    assert val == [0] * 16, "g_d(beta) != 0"
    units = [int(a) for a in cc["unidades_mod32"]]
    assert units == [a for a in range(1, 32, 2)]
    stab = [a for a in units if beta_phi(a) == beta]
    assert stab == [int(x) for x in cc["estabilizador"]] == [1, 15]
    H = set(stab)
    # cosets y orden de 5 en (Z/32)^*/H
    cosets = []
    for a in units:
        co = frozenset((a * h) % 32 for h in H)
        if co not in cosets:
            cosets.append(co)
    assert len(cosets) == 8
    g = int(cc["generador_quociente"])
    k = 1; cur = g % 32
    while cur not in H:
        cur = cur * g % 32; k += 1
    assert k == 8, "orden de 5 en cociente"
    # C8: extension 1 -> C2 -> C8 -> C4 -> 1 no escindida.
    # Subgrupo unico de orden 4 = {0,2,4,6}; nucleo = {0,4}; interseccion no trivial.
    sub4 = {0, 2, 4, 6}
    kernel = {0, 4}
    assert len(sub4 & kernel) == 2
    # accion trivial sobre D: en c4_central rd=1 y todas las clases d_i coinciden
    c4 = [c for c in rec["casos"] if c["id"] == "c4_central"][0]
    S = set(c4["invariantes"]["sq_masks"])
    d = len(c4["u"])
    for i in range(d):
        for j in range(i + 1, d):
            assert ((1 << (d + i)) | (1 << (d + j))) in S, "d_i clases distintas"
    return True


def verify_frontera(rec):
    fr = rec["frontera_d4"]
    f_asc = [Fraction(c) for c in fr["polinomio"]]
    assert f_asc == [Fraction(2), Fraction(0), Fraction(-4), Fraction(0), Fraction(1)]
    ce = fr["curva_eliptica"]
    a2, a4, a6 = Fraction(ce["a2"]), Fraction(ce["a4"]), Fraction(ce["a6"])
    assert (a2, a4, a6) == (-32, -512, 16384)
    R = (Fraction(ce["generador_R"][0]), Fraction(ce["generador_R"][1]))
    T = (Fraction(ce["torsion_T"][0]), Fraction(ce["torsion_T"][1]))
    # R y T en la curva
    for P in (R, T):
        x, y = P
        assert y * y == x**3 + a2 * x**2 + a4 * x + a6
    assert eadd(T, T, a2, a4) is None  # T orden 2
    pts = fr["puntos_nR"]
    for recp in pts:
        n = int(recp["n"])
        P = emul(R, n, a2, a4)
        if recp.get("infinito"):
            assert n == 0 and P is None
            continue
        X = Fraction(recp["X"]); Y = Fraction(recp["Y"])
        assert P == (X, Y), ("nR", n)
        assert Y * Y == X**3 + a2 * X**2 + a4 * X + a6, ("E", n)
        ell = Fraction(2) * Y / (X * X - 512)
        assert ell == Fraction(recp["ell"])
        x = Fraction(4) * ell
        assert x == Fraction(recp["x"])
        yq = X * ell * ell / 2 - 1
        assert yq == Fraction(recp["y"])
        # yq^2 = f(4 ell)/2 = 128 ell^4 - 32 ell^2 + 1
        val = 128 * ell**4 - 32 * ell**2 + 1
        assert yq * yq == val, ("cuartica", n)
        inside = inside_sign_window(x)
        assert bool(recp["en_ventana_signos"]) == inside, ("ventana", n)
        if n > 0 and inside:
            p, r = recp["testigo_no_cuadrado_A"]
            assert is_prime(p) and p != 2
            assert eval_poly_mod([int(c) for c in f_asc], r, p) == 0
            der = poly_derivative([int(c) for c in f_asc])
            assert eval_poly_mod(der, r, p) != 0
            g = poly_gcd_modp([int(c) for c in f_asc], der, p)
            assert len(g) == 1 and g[0] % p != 0
            if Fraction(x).denominator % p == 0 or r % p == 0:
                raise AssertionError((n, p))
            xm = (Fraction(x).numerator % p) * pow(
                Fraction(x).denominator % p, p - 2, p) % p
            am = (r - xm) % p * pow(r % p, p - 2, p) % p
            assert am != 0 and legendre(am, p) == -1, ("A cuadrado?", n)
            assert recp["A_es_cuadrado_en_K"] is False
    return True


def load_receipt():
    with open(RECIBO, "r", encoding="utf-8") as fh:
        return json.load(fh)


def cmd_verificar():
    rec = load_receipt()
    invs = {}
    for case in rec["casos"]:
        inv = verify_case(case)
        invs[case["id"]] = inv
    verify_cocycle(rec)
    verify_frontera(rec)
    print("casos verificados:", len(rec["casos"]))
    for cid, inv in invs.items():
        print(f"  {cid:20s} ru={inv['ru']} rv={inv['rv']} rd={inv['rd']} "
              f"dimW={inv['dimW']} clase={inv['clase']} "
              f"M_W={inv['coords_W']} M_U={inv['coords_U']}")
    print("cociclo C4: Gal(L/Q)=C8 no escindido — OK")
    print("frontera d=4: curva eliptica y ventana de signos — OK")
    print("TODO OK: RECIBO_H_HECKE_M.json")


def cmd_listar():
    rec = load_receipt()
    for c in rec["casos"]:
        inv = c["invariantes"]
        print(f"{c['id']:20s} G={c['grupo']['nombre']:3s} "
              f"ru={inv['ru']} rv={inv['rv']} rd={inv['rd']} "
              f"dimW={inv['dimW']} clase={inv['clase']} "
              f"orden_ley(g_d)={c['orden_ley_g_d']} "
              f"orden_ley(P)={c['orden_ley_P']}")


def cmd_caso(cid):
    rec = load_receipt()
    for c in rec["casos"]:
        if c["id"] == cid:
            print(json.dumps(c, ensure_ascii=False, sort_keys=True, indent=1))
            return 0
    print("caso no encontrado:", cid)
    return 1


def cmd_json():
    rec = load_receipt()
    print(json.dumps(rec, ensure_ascii=False, sort_keys=True))


def cmd_self_test():
    # campo monico x^3 - 3x^2 - 6x - 1
    K = MonicField([-1, -6, -3, 1])
    th = (Fraction(0), Fraction(1), Fraction(0))
    th2 = K.mul(th, th); th3 = K.mul(th2, th)
    assert is_zero(tuple(th3[i] - 3 * th2[i] - 6 * th[i] +
                         (-1 if i == 0 else 0) for i in range(3)))
    # S3: theta^3 + p theta + q =0
    S = S3FieldMul(-4, 1, 229)
    t = (Fraction(0), Fraction(1), Fraction(0),
         Fraction(0), Fraction(0), Fraction(0))
    t2 = S.mul(t, t); t3 = S.mul(t2, t)
    assert is_zero(tuple(t3[i] - 4 * t[i] + (1 if i == 0 else 0)
                         for i in range(3)))
    # ciclotomico beta = z + z^15
    beta = beta_phi(1)
    assert beta_phi(15) == beta and beta_phi(3) != beta
    # ventana de signos
    assert inside_sign_window(Fraction(4, 7))
    assert not inside_sign_window(Fraction(2, 1))
    print("TODO OK: self-test hecke_m_operador")


def main(argv):
    if not argv or "--help" in argv:
        print(__doc__)
        return 0
    cmd = argv[0]
    if cmd == "--verificar":
        return cmd_verificar() or 0
    if cmd == "--listar":
        cmd_listar(); return 0
    if cmd == "--json":
        cmd_json(); return 0
    if cmd == "--self-test":
        cmd_self_test(); return 0
    if cmd == "--caso":
        if len(argv) < 2:
            print("falta id de caso")
            return 2
        return cmd_caso(argv[1])
    print("opcion desconocida:", cmd)
    return 2


if __name__ == "__main__":
    try:
        rc = main(sys.argv[1:])
    except AssertionError as e:
        print("FALLO:", e)
        rc = 1
    sys.exit(rc)
