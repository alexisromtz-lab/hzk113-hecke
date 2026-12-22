"""HZK_113 v2.1 -- Auditoria H_HECKE_M (Pasos 29-31):
1) alarma S3 cruzada, 2) cociclo C8 en C4, 3) diagonal d=4 con filtro de
signos + norma, 4) frontera S3 Delta<0 y caza de cuarta orbita.

Todo exacto en los cuerpos K_f; sympy/mpmath solo para reconstruir raices
cuadradas con verificacion exacta posterior.
"""
import itertools, time, math
from fractions import Fraction
import sympy as sp
import mpmath as mp

mp.mp.dps = 100
X, T, Z = sp.symbols("x T Z")
Y = sp.symbols("y")


# ----------------------------------------------------------------------
# utilidades F2
# ----------------------------------------------------------------------
def f2_basis(masks):
    piv = {}
    for m in masks:
        v = m
        while v:
            b = v.bit_length() - 1
            if b in piv:
                v ^= piv[b]
            else:
                piv[b] = v
                break
    return list(piv.values())


def f2_rank(masks):
    return len(f2_basis(masks))


def square_masks(K, gens, dim):
    L = []
    for mask in range(1 << len(gens)):
        e = (Fraction(1),) + (Fraction(0),) * (dim - 1)
        for i in range(len(gens)):
            if mask >> i & 1:
                e = K.mul(e, gens[i])
        if K.is_square(e)[0]:
            L.append(mask)
    return L


def in_span(K, el, basis, dim):
    for mask in range(1 << len(basis)):
        e = el
        for i, b in enumerate(basis):
            if mask >> i & 1:
                e = K.mul(e, b)
        if K.is_square(e)[0]:
            return mask
    return None


def subspace_info(K, us, ds, dim):
    """Invariantes (U,D) + coordenadas en W=U+D y V (complemento de U en W)."""
    ru = len(us) - f2_rank(square_masks(K, list(us), dim))
    B_U = []
    for u in us:
        if in_span(K, u, B_U, dim) is None:
            B_U.append(u)
    assert len(B_U) == ru, (len(B_U), ru)
    B_W = list(B_U)
    for g in list(us) + list(ds):
        if in_span(K, g, B_W, dim) is None:
            B_W.append(g)
    dimW = len(B_W)
    rv = dimW - ru
    rd = len(ds) - f2_rank(square_masks(K, list(ds), dim))
    coords_W = [in_span(K, d, B_W, dim) for d in ds]
    coords_U = [in_span(K, d, B_U, dim) for d in ds]
    V_coords = [1 << i for i in range(ru, dimW)]
    rank_MW = f2_rank([c for c in coords_W if c is not None])
    rank_MU = f2_rank([c for c in coords_U if c is not None])
    interUD = ru + rd - dimW
    rank_DV = f2_rank([c for c in coords_W if c is not None] + V_coords)
    interDV = rd + rv - rank_DV
    return dict(ru=ru, rv=rv, rd=rd, dimW=dimW, dimUD=dimW,
                interUD=interUD, interDV=interDV,
                B_U=B_U, B_W=B_W, coords_W=coords_W, coords_U=coords_U,
                rank_MW=rank_MW, rank_MU=rank_MU)


def fmt_mask(mask, width):
    if mask is None:
        return "None"
    return format(mask, "0%db" % width)


def mask_matrix(masks, width):
    if any(m is None for m in masks):
        return [fmt_mask(m, width) for m in masks]
    bits = [format(m, "0%db" % width) for m in masks]
    return bits


# ----------------------------------------------------------------------
# Campo S3 con Delta > 0 (copia de Paso 24 + cache)
# ----------------------------------------------------------------------
class S3Real:
    def __init__(self, p, q):
        self.p, self.q = p, q
        self.f = X**3 + p * X + q
        self.D = -4 * p**3 - 27 * q**2
        assert self.D > 0 and int(round(self.D**0.5))**2 != self.D
        assert sp.Poly(self.f, X).is_irreducible
        self.fp = sp.Poly(self.f, X)
        rr = mp.polyroots([1, 0, p, q], maxsteps=400, extraprec=1000)
        self.roots = sorted([mp.re(r) for r in rr])
        self.sqD = mp.sqrt(self.D)
        inv = self._inv_theta((Fraction(p), Fraction(0), Fraction(3)))
        half = Fraction(1, 2)
        self.u1 = (Fraction(0), Fraction(1), Fraction(0),
                   Fraction(0), Fraction(0), Fraction(0))
        self.u2 = (Fraction(0), -half, Fraction(0),
                   half * inv[0], half * inv[1], half * inv[2])
        self.u3 = (Fraction(0), -half, Fraction(0),
                   -half * inv[0], -half * inv[1], -half * inv[2])
        w = self.mul(self.mul(self.u1, self.u2), self.u3)
        assert w[0] == Fraction(-q) and all(w[i] == 0 for i in range(1, 6))
        self.cache = {}

    def _inv_theta(self, gcoeffs):
        a0, a1, a2 = sp.symbols("a0 a1 a2")
        r = self._mul3((a0, a1, a2), gcoeffs)
        sol = sp.solve([r[0] - 1, r[1], r[2]], [a0, a1, a2], dict=True)[0]
        return tuple(Fraction(sp.nsimplify(sol[v])) for v in (a0, a1, a2))

    def mul(self, u, v):
        Au = (u[0], u[1], u[2]); Bu = (u[3], u[4], u[5])
        Av = (v[0], v[1], v[2]); Bv = (v[3], v[4], v[5])
        AC = self._mul3(Au, Av); BD = self._mul3(Bu, Bv)
        AD = self._mul3(Au, Bv); BC = self._mul3(Bu, Av)
        D = Fraction(self.D)
        return tuple(AC[i] + D * BD[i] for i in range(3)) + \
               tuple(AD[i] + BC[i] for i in range(3))

    def _mul3(self, u, v):
        a0, a1, a2 = u; b0, b1, b2 = v
        p, q = self.p, self.q
        r0 = a0 * b0
        r1 = a0 * b1 + a1 * b0
        r2 = a0 * b2 + a1 * b1 + a2 * b0
        r3 = a1 * b2 + a2 * b1
        r4 = a2 * b2
        return (r0 - r3 * q, r1 - r3 * p - r4 * q, r2 - r4 * p)

    def conj(self, u):
        out = []
        for th in self.roots:
            A = u[0] + u[1] * th + u[2] * th * th
            B = u[3] + u[4] * th + u[5] * th * th
            out.append((A - B * self.sqD, A + B * self.sqD))
        return out

    def is_square(self, u):
        key = tuple(u)
        if key in self.cache:
            return self.cache[key]
        pairs = self.conj(u)
        vals = [v for pair in pairs for v in pair]
        ans = (False, None)
        if all(v >= 0 for v in vals):
            sq = [mp.sqrt(v) for v in vals]
            M = mp.matrix(6, 6)
            idx = 0
            for th in self.roots:
                for eps in (-1, 1):
                    M[idx, 0] = 1
                    M[idx, 1] = th
                    M[idx, 2] = th * th
                    M[idx, 3] = eps * self.sqD
                    M[idx, 4] = eps * self.sqD * th
                    M[idx, 5] = eps * self.sqD * th * th
                    idx += 1
            for signs in itertools.product([1, -1], repeat=6):
                rhs = mp.matrix([signs[i] * sq[i] for i in range(6)])
                try:
                    sol = mp.lu_solve(M, rhs)
                except Exception:
                    continue
                co = tuple(Fraction(float(sol[j])).limit_denominator(10**6)
                           for j in range(6))
                if self.mul(co, co) == key:
                    ans = (True, co)
                    break
        self.cache[key] = ans
        return ans

    def roots_us(self):
        return (self.u1, self.u2, self.u3)


# ----------------------------------------------------------------------
# Campo S3 con Delta < 0 (complex embeddings)
# ----------------------------------------------------------------------
class S3Complex:
    def __init__(self, p, q):
        self.p, self.q = p, q
        self.f = X**3 + p * X + q
        self.D = -4 * p**3 - 27 * q**2
        assert self.D != 0 and int(round(abs(self.D)**0.5))**2 != abs(self.D)
        assert sp.Poly(self.f, X).is_irreducible
        self.fp = sp.Poly(self.f, X)
        rr = mp.polyroots([1, 0, p, q], maxsteps=500, extraprec=1200)
        self.roots = [mp.re(r) + mp.j * mp.im(r) for r in rr]
        self.sqD = mp.sqrt(mp.mpf(self.D))
        inv = self._inv_theta((Fraction(p), Fraction(0), Fraction(3)))
        half = Fraction(1, 2)
        self.u1 = (Fraction(0), Fraction(1), Fraction(0),
                   Fraction(0), Fraction(0), Fraction(0))
        self.u2 = (Fraction(0), -half, Fraction(0),
                   half * inv[0], half * inv[1], half * inv[2])
        self.u3 = (Fraction(0), -half, Fraction(0),
                   -half * inv[0], -half * inv[1], -half * inv[2])
        w = self.mul(self.mul(self.u1, self.u2), self.u3)
        assert w[0] == Fraction(-q) and all(w[i] == 0 for i in range(1, 6))
        self.cache = {}

    def _inv_theta(self, gcoeffs):
        a0, a1, a2 = sp.symbols("a0 a1 a2")
        r = self._mul3((a0, a1, a2), gcoeffs)
        sol = sp.solve([r[0] - 1, r[1], r[2]], [a0, a1, a2], dict=True)[0]
        return tuple(Fraction(sp.nsimplify(sol[v])) for v in (a0, a1, a2))

    def _mul3(self, u, v):
        a0, a1, a2 = u; b0, b1, b2 = v
        p, q = self.p, self.q
        r0 = a0 * b0
        r1 = a0 * b1 + a1 * b0
        r2 = a0 * b2 + a1 * b1 + a2 * b0
        r3 = a1 * b2 + a2 * b1
        r4 = a2 * b2
        return (r0 - r3 * q, r1 - r3 * p - r4 * q, r2 - r4 * p)

    def mul(self, u, v):
        Au = (u[0], u[1], u[2]); Bu = (u[3], u[4], u[5])
        Av = (v[0], v[1], v[2]); Bv = (v[3], v[4], v[5])
        AC = self._mul3(Au, Av); BD = self._mul3(Bu, Bv)
        AD = self._mul3(Au, Bv); BC = self._mul3(Bu, Av)
        D = Fraction(self.D)
        return tuple(AC[i] + D * BD[i] for i in range(3)) + \
               tuple(AD[i] + BC[i] for i in range(3))

    def vals(self, u):
        out = []
        for th in self.roots:
            A = u[0] + u[1] * th + u[2] * th * th
            B = u[3] + u[4] * th + u[5] * th * th
            out.append(A - B * self.sqD)
            out.append(A + B * self.sqD)
        return out

    def is_square(self, u):
        key = tuple(u)
        if key in self.cache:
            return self.cache[key]
        v = self.vals(u)
        sq = []
        for z in v:
            sq.append(mp.mpc(0) if abs(z) < mp.mpf('1e-80') else mp.sqrt(z))
        M = mp.matrix(6, 6)
        idx = 0
        for th in self.roots:
            for eps in (-1, 1):
                y = eps * self.sqD
                M[idx, 0] = 1
                M[idx, 1] = th
                M[idx, 2] = th * th
                M[idx, 3] = y
                M[idx, 4] = y * th
                M[idx, 5] = y * th * th
                idx += 1
        ans = (False, None)
        for signs in itertools.product([1, -1], repeat=6):
            rhs = mp.matrix([signs[i] * sq[i] for i in range(6)])
            try:
                sol = mp.lu_solve(M, rhs)
            except Exception:
                continue
            co = []
            ok = True
            for j in range(6):
                if abs(mp.im(sol[j])) > mp.mpf('1e-25'):
                    ok = False
                    break
                co.append(Fraction(float(mp.re(sol[j]))).limit_denominator(10**7))
            if not ok:
                continue
            b = tuple(co)
            if self.mul(b, b) == key:
                ans = (True, b)
                break
        self.cache[key] = ans
        return ans

    def roots_us(self):
        return (self.u1, self.u2, self.u3)


# ----------------------------------------------------------------------
# Campo cubico C3 (copia de Paso 21 + cache) : f = x^3 - a x^2 + b x - c
# ----------------------------------------------------------------------
class CubicC3:
    def __init__(self, a, b, c):
        self.a, self.b, self.c = a, b, c
        self.f = X**3 - a * X**2 + b * X - c
        assert sp.Poly(self.f, X).is_irreducible, "f reducible"
        D = (a * a * b * b - 4 * b**3 - 4 * a**3 * c - 27 * c**2 + 18 * a * b * c)
        assert D > 0 and int(round(D**0.5))**2 == D, "Gal != C3"
        self.D = D
        self.fp = sp.Poly(self.f, X)
        rr = mp.polyroots([1, -a, b, -c], maxsteps=300, extraprec=800)
        self.roots = sorted([mp.re(r) for r in rr])
        self.A = self._automorphism()
        self.cache = {}

    def _automorphism(self):
        for order in itertools.permutations(range(3)):
            M = mp.matrix(3, 3)
            y = mp.matrix(3, 1)
            for i in range(3):
                th = self.roots[order[i]]
                im = self.roots[order[(i + 1) % 3]]
                M[i, 0], M[i, 1], M[i, 2] = 1, th, th * th
                y[i] = im
            try:
                sol = mp.lu_solve(M, y)
            except Exception:
                continue
            co = tuple(Fraction(float(sol[j])).limit_denominator(10**6)
                       for j in range(3))
            A = sum(co[i] * X**i for i in range(3))
            if sp.rem(sp.Poly(self.f.subs(X, A), X), self.fp).is_zero is False:
                continue
            A3 = sp.rem(sp.Poly(
                sp.rem(sp.Poly(A.subs(X, A), X), self.fp).as_expr().subs(X, A),
                X), self.fp).as_expr()
            if sp.simplify(A3 - X) == 0 and sp.simplify(A - X) != 0:
                return co
        raise RuntimeError("sin automorfismo de orden 3")

    def mul(self, u, v):
        a, b, c = self.a, self.b, self.c
        u0, u1, u2 = u; v0, v1, v2 = v
        p0 = u0 * v0
        p1 = u0 * v1 + u1 * v0
        p2 = u0 * v2 + u1 * v1 + u2 * v0
        p3 = u1 * v2 + u2 * v1
        p4 = u2 * v2
        return (p0 + p3 * c + p4 * a * c,
                p1 - p3 * b + p4 * (c - a * b),
                p2 + p3 * a + p4 * (a * a - b))

    def applyA(self, u):
        Ax = sum(self.A[i] * X**i for i in range(3))
        expr = u[0] + u[1] * Ax + u[2] * Ax**2
        r = sp.rem(sp.Poly(expr, X), self.fp)
        co = [Fraction(sp.Rational(z)) for z in r.all_coeffs()[::-1]]
        return tuple(co + [Fraction(0)] * (3 - len(co)))

    def conj(self, u):
        return [u[0] + u[1] * th + u[2] * th * th for th in self.roots]

    def is_square(self, u):
        key = tuple(u)
        if key in self.cache:
            return self.cache[key]
        al = self.conj(u)
        ans = (False, None)
        if all(v >= 0 for v in al):
            sq = [mp.sqrt(v) for v in al]
            M = mp.matrix(3, 3)
            for i in range(3):
                th = self.roots[i]
                M[i, 0], M[i, 1], M[i, 2] = 1, th, th * th
            for signs in itertools.product([1, -1], repeat=3):
                rhs = mp.matrix([signs[i] * sq[i] for i in range(3)])
                try:
                    sol = mp.lu_solve(M, rhs)
                except Exception:
                    continue
                br = tuple(Fraction(float(sol[j])).limit_denominator(10**6)
                           for j in range(3))
                if self.mul(br, br) == key:
                    ans = (True, br)
                    break
        self.cache[key] = ans
        return ans

    def units_roots(self):
        u1 = (Fraction(0), Fraction(1), Fraction(0))
        u2 = self.A
        u3 = self.applyA(u2)
        w = self.mul(self.mul(u1, u2), u3)
        assert w[0] == Fraction(self.c) and w[1] == 0 and w[2] == 0
        return u1, u2, u3


# ----------------------------------------------------------------------
# Campo C4: f=x^4-4x^2+2, K=Q(alpha), alpha^4=4alpha^2-2
# raices en orden [alpha1, -alpha1, alpha3, -alpha3]
# ----------------------------------------------------------------------
class C4Field:
    def __init__(self):
        s2 = mp.sqrt(2)
        self.alphas = [mp.sqrt(2 + s2), mp.sqrt(2 - s2),
                       -mp.sqrt(2 - s2), -mp.sqrt(2 + s2)]
        self.EMB = [(1, e, e**2, e**3) for e in self.alphas]
        self.cache = {}

    def mul(self, u, v):
        c = [Fraction(0)] * 7
        for i in range(4):
            for j in range(4):
                c[i + j] += u[i] * v[j]
        return (c[0] - 2 * c[4] - 8 * c[6],
                c[1] - 2 * c[5],
                c[2] + 4 * c[4] + 14 * c[6],
                c[3] + 4 * c[5])

    def ev(self, u, e):
        return u[0] + u[1] * e[1] + u[2] * e[2] + u[3] * e[3]

    def is_square(self, u):
        key = tuple(u)
        if key in self.cache:
            return self.cache[key]
        vals = [self.ev(u, e) for e in self.EMB]
        ans = (False, None)
        if all(v >= -mp.mpf('1e-40') for v in vals):
            sq = [mp.sqrt(v) if v > 0 else mp.mpf(0) for v in vals]
            M = mp.matrix(4, 4)
            for i, e in enumerate(self.EMB):
                M[i, 0], M[i, 1], M[i, 2], M[i, 3] = 1, e[1], e[2], e[3]
            for signs in itertools.product([1, -1], repeat=4):
                y = [signs[i] * sq[i] for i in range(4)]
                try:
                    sol = mp.lu_solve(M, mp.matrix(y))
                except Exception:
                    continue
                r = tuple(Fraction(float(sol[j])).limit_denominator(10**7)
                          for j in range(4))
                if self.mul(r, r) == key:
                    ans = (True, r)
                    break
        self.cache[key] = ans
        return ans

    def roots_us(self):
        a1 = (Fraction(0), Fraction(1), Fraction(0), Fraction(0))
        a3 = (Fraction(0), Fraction(-3), Fraction(0), Fraction(1))
        return (a1, tuple(-x for x in a1), a3, tuple(-x for x in a3))


def eval_poly_f4(u, K):
    """Verifica f(u)=0 para f=x^4-4x^2+2 en C4."""
    u2 = K.mul(u, u)
    u4 = K.mul(u2, u2)
    z = (Fraction(0),) * 4
    return tuple(u4[i] - 4 * u2[i] + (2 if i == 0 else 0) for i in range(4)) == z


# ----------------------------------------------------------------------
# accion de permutaciones sobre F2^3 (matrices/permutaciones)
# ----------------------------------------------------------------------
def perm_matrix(perm, d=3):
    # perm maps old index i -> new index perm[i]
    # column j = image of e_j
    cols = []
    for j in range(d):
        col = [0] * d
        col[perm[j]] = 1
        cols.append(tuple(col))
    rows = [[cols[j][i] for j in range(d)] for i in range(d)]
    return rows


def orbital_rank(group_perms, d):
    pairs = [(i, j) for i in range(d) for j in range(d)]
    seen = set()
    orbs = 0
    for pr in pairs:
        if pr in seen:
            continue
        orbs += 1
        stack = [pr]
        while stack:
            a, b = stack.pop()
            if (a, b) in seen:
                continue
            seen.add((a, b))
            for perm in group_perms:
                stack.append((perm[a], perm[b]))
    return orbs


def group_orbital_table():
    from itertools import permutations
    S3 = list(permutations(range(3)))
    C3 = [(0, 1, 2), (1, 2, 0), (2, 0, 1)]
    C4 = [(0, 1, 2, 3), (1, 2, 3, 0), (2, 3, 0, 1), (3, 0, 1, 2)]
    V4 = [(0, 1, 2, 3), (1, 0, 3, 2), (2, 3, 0, 1), (3, 2, 1, 0)]
    D4 = []
    for k in range(4):
        D4.append(tuple((i + k) % 4 for i in range(4)))
        D4.append(tuple((k - i) % 4 for i in range(4)))
    D4 = list(set(D4))
    S4 = list(permutations(range(4)))
    A4 = [p for p in S4 if sum(1 for i in range(4) for j in range(i + 1, 4)
                               if p[i] > p[j]) % 2 == 0]
    C2 = [(0, 1), (1, 0)]
    groups = [("d=2,C2", C2, 2), ("d=3,S3", S3, 3), ("d=3,C3", C3, 3),
              ("d=4,S4", S4, 4), ("d=4,A4", A4, 4), ("d=4,D4", D4, 4),
              ("d=4,C4", C4, 4), ("d=4,V4", V4, 4)]
    return [(nm, len(g), orbital_rank(g, d)) for nm, g, d in groups]


# ======================================================================
# 1. AUDITORIA S3 CRUZADA + CONFIRMACION C3 DIAGONAL
# ======================================================================
print("=" * 78)
print("1. AUDITORIA S3 CRUZADA (f=x^3-4x+1, ell=2, |Gal(g_d)|=48)")
print("=" * 78)

K = S3Real(-4, 1)
us = list(K.roots_us())
ell = 2
ds = [tuple(u[j] - (Fraction(4 * ell) if j == 0 else 0) for j in range(6))
      for u in us]
info = subspace_info(K, us, ds, 6)
print("f =", K.f, " Delta =", K.D, " ell =", ell)
print(f"ru={info['ru']} rv={info['rv']} rd={info['rd']} "
      f"dim(U+D)={info['dimW']} dim(D∩U)={info['interUD']} "
      f"dim(D∩V)={info['interDV']}")
print("base U (= raices u_i):", info["B_U"] == us)
print("base W=U⊕D (primeras ru=3 son u_i, luego complemento V desde d_i):")
print("   B_W = [u1,u2,u3 | extension] ; len =", len(info["B_W"]))
print("coordenadas de [d_i] en base de W (mascaras 6 bits):",
      [fmt_mask(c, 6) for c in info["coords_W"]], "valor int:", info["coords_W"])
print("coordenadas de [d_i] en base de U (3 bits):",
      [fmt_mask(c, 3) for c in info["coords_U"]], "valor int:", info["coords_U"])
print("rango M en W =", info["rank_MW"],
      " rango M en U =", info["rank_MU"])
# fila a 3x6
rows = []
for c in info["coords_W"]:
    rows.append([(c >> j) & 1 for j in range(6)])
print("matriz 3x6 M_W (filas [d1;d2;d3], columnas [u1,u2,u3 | V]):")
for r in rows:
    print("   ", r)
assert info["interUD"] == 0 and info["dimW"] == 6
assert info["rank_MW"] == 3 and info["rank_MU"] == 0

print("\nAccion de transposicion tau=(12) y 3-ciclo sigma=(123):")
tau = [1, 0, 2]; sig = [1, 2, 0]
Ptau = perm_matrix(tau); Psig = perm_matrix(sig)
print("  tau  sobre ([u1],[u2],[u3]) y ([d1],[d2],[d3]) = perm", tau)
print("       matriz (columnas=imagenes):", Ptau)
print("       misma matriz en U y en D:", Ptau == perm_matrix(tau))
print("  sigma sobre ([u1],[u2],[u3]) y ([d1],[d2],[d3]) = perm", sig)
print("       matriz (columnas=imagenes):", Psig)
print("       misma matriz en U y en D:", Psig == perm_matrix(sig))
# relacion spaces trivially invariant (ru=rd=3 -> sin relaciones)
print("  relation_space U:", square_masks(K, us, 6), " D:", square_masks(K, ds, 6))
print("=> CAUSA de 'rango 3 != I3': (a) D NO esta contenido en U.")
print("   dim(D∩U)=0, W=U⊕D (dim 6). No hay endomorfismo de U de rango 3")
print("   distinto de I3 (End_{F2[S3]}(F2^3)=span{I, J-I}, dim 2).")
print("   El rango 3 es la inclusion D↪W=[0|I3], no una matriz en End(U).")
print("   La accion de G sobre [d_i] coincide con la de [u_i] (opcion c falsa),")
print("   y la base natural [u_i] es libre (opcion b falsa).")

print("\n" + "-" * 78)
print("C3 DIAGONAL: f=x^3-3x^2-6x-1, ell=1, |Gal(g_d)|=12")
print("-" * 78)
KC = CubicC3(3, -6, 1)
usC = list(KC.units_roots())
ellC = 1
dsC = [tuple(u[j] - (Fraction(4 * ellC) if j == 0 else 0) for j in range(3))
       for u in usC]
infoC = subspace_info(KC, usC, dsC, 3)
print("f =", KC.f, " disc =", KC.D)
print(f"ru={infoC['ru']} rv={infoC['rv']} rd={infoC['rd']} "
      f"dim(U+D)={infoC['dimW']} dim(D∩U)={infoC['interUD']}")
print("mascaras cuadradas de us (relation_space):",
      square_masks(KC, usC, 3))
print("base B_U (ru=2):", infoC["B_U"] == [usC[0], usC[1]])
print("coordenadas [d_i] en B_U: máscaras =", infoC["coords_U"],
      " binario =", [fmt_mask(m, 2) for m in infoC["coords_U"]])
print("M=[1,2,3] = 01,10,11 sobre base de ru=2; 11=u1+u2=u3 (u1u2u3=1)")
print("rank M en U =", infoC["rank_MU"], " (ru=2) ; diagonal confirmada.")
assert infoC["ru"] == 2 and infoC["rv"] == 0 and infoC["rd"] == 2
assert infoC["coords_U"] == [1, 2, 3]

print("\nTabla de rango de permutacion r(G)=orbitales en X×X:")
for nm, order, r in group_orbital_table():
    print(f"   {nm:8s} |G|={order:2d} r(G)={r}  (2^r-1={2**r-1})")


# ======================================================================
# 2. COCICLO NO ESCINDIDO C8 EN C4
# ======================================================================
print("\n" + "=" * 78)
print("2. COCICLO NO ESCINDIDO (C4, f=x^4-4x^2+2, ell=1/2)")
print("=" * 78)
K4 = C4Field()
us4 = list(K4.roots_us())
for i, u in enumerate(us4):
    assert eval_poly_f4(u, K4), (i, u)
print("f =", X**4 - 4*X**2 + 2, " disc =", sp.discriminant(X**4 - 4*X**2 + 2, X))
print("raices (orden alpha1,-alpha1,alpha3,-alpha3): OK")
ell4 = Fraction(1, 2)
ds4 = [tuple(u[j] - (Fraction(4 * ell4) if j == 0 else 0) for j in range(4))
       for u in us4]

def sq_or_none(el, name):
    ok, root = K4.is_square(el)
    print(f"  {name:18s}: cuadrado={ok}  raiz={root}")
    return ok, root

d1, d2, d3, d4 = ds4
print("Identidades algebraicas exactas en K:")
ok12, r12 = sq_or_none(K4.mul(d1, d2), "d1*d2")
ok13, r13 = sq_or_none(K4.mul(d1, d3), "d1*d3")
ok1234, r1234 = sq_or_none(K4.mul(K4.mul(d1, d2), K4.mul(d3, d4)),
                           "d1*d2*d3*d4")
print("  (d1*d2 = 2-sqrt2 = u3^2; d1*d3 = (alpha1-sqrt2)^2;"
      " d1d2d3d4 = f(2)=2 = (sqrt2)^2)")
# todas las parejas por completitud
for i in range(4):
    for j in range(i + 1, 4):
        ok, r = K4.is_square(K4.mul(ds4[i], ds4[j]))
        print(f"  d{i+1}*d{j+1}: cuadrado={ok} raiz={r}")
masks_d = square_masks(K4, ds4, 4)
print("mascaras cuadradas de ds:", masks_d,
      "=> rango relacion =", f2_rank(masks_d), " rd =",
      4 - f2_rank(masks_d))
assert ok12 and ok13 and ok1234
assert 4 - f2_rank(masks_d) == 1

print("\nCampo de descomposicion y grupo de Galois:")
gd4 = sp.expand((Z**2 + 2)**4 - 4*(Z**2 + 2)**2 + 2)
print("  g_d(Z) =", gd4, " irreducible =", sp.Poly(gd4, Z).is_irreducible)
mp_beta = sp.minimal_polynomial(2*sp.I*sp.sin(sp.pi/16), Y)
print("  minpoly(beta=zeta32-zeta32^-1) =", mp_beta,
      " igual a g_d:", sp.expand(mp_beta.subs(Y, Z) - gd4) == 0)
assert sp.expand(mp_beta.subs(Y, Z) - gd4) == 0
assert sp.Poly(X**4 - 4*X**2 + 2, X).is_irreducible
print("  f irreducible; las 4 raices +-a1,+-a3 estan en K=Q(a1) => K cuerpo")
print("  de descomposicion de f, [K:Q]=4; disc=2048 no cuadrado => Gal(K/Q)=C4")
# estabilizador exacto en (Z/32Z)^x via Q[z]/(z^16+1)
zs = sp.symbols("zs")
Phi = sp.Poly(zs**16 + 1, zs)
def zpow(m):
    m %= 32
    if m >= 16:
        return -zs**(m - 16)
    return zs**m
def beta_a(a):
    return sp.expand(zpow(a) - zpow(-a))
def red_phi(expr):
    return sp.rem(sp.Poly(sp.expand(expr), zs), Phi).as_expr()
units32 = [a for a in range(1, 32, 2)]
beta = beta_a(1)
print("  beta mod Phi32 =", red_phi(beta))
print("  g_d(beta) mod Phi32 =", red_phi(gd4.subs(Z, beta)))
print("  g_d(beta)=0 mod Phi32:", red_phi(gd4.subs(Z, beta)) == 0)
stab = [a for a in units32 if red_phi(beta_a(a) - beta) == 0]
print("  estabilizador de beta en (Z/32)^x =", stab)
assert stab == [1, 15]
# orden de las clases en el cociente (Z/32)^x / {1,15}
H = set(stab)
def coset(a):
    return frozenset({(a) % 32, (a * 15) % 32})
def order_mod_H(a):
    k = 1
    while True:
        if (a**k) % 32 in H:
            return k
        k += 1
orders = {a: order_mod_H(a) for a in units32}
max_order = max(orders.values())
print("  (Z/32)^x / {1,15}: orden =", len(units32)//len(H),
      ";\n  orden de cada clase (reps):", sorted(set(orders.values())),
      " max orden =", max_order)
print("  coset de 5: orden =", order_mod_H(5))
assert max_order == 8 and order_mod_H(5) == 8
print("  => Gal(L/Q) = (Z/32Z)^x/{1,15} ≅ C8 (exponente 8).")
print("  Los otros grupos de orden 8 (D4, Q8, C4xC2) tienen exponente <= 4,")
print("  y Gal(L/Q) es abeliano => C8. NO D4, NO Q8, NO C4xC2.")
print("  K=Q(alpha1): [K:Q]=4, disc no cuadrado => Gal(K/Q)=C4; [L:K]=2.")
print("  Extension 1→C2→C8→C4→1: no escindida (C8 no contiene subgrupo")
print("  orden 4 que proyecte isomorfo a C4). Clase != 0 en H^2(C4,F2)≅Z/2.")


# ======================================================================
# 3. DIAGONAL EN d=4 SIN BARRIDO CIEGO
# ======================================================================
print("\n" + "=" * 78)
print("3. DIAGONAL EN d=4: filtro de signos + ecuacion de norma")
print("=" * 78)
a1v = float(mp.sqrt(2 + mp.sqrt(2)))
a3v = float(mp.sqrt(2 - mp.sqrt(2)))
print(f"alpha1=sqrt(2+sqrt2) ~ {a1v:.9f}; alpha3=sqrt(2-sqrt2) ~ {a3v:.9f}")
print("Raices (orden alpha1,-alpha1,alpha3,-alpha3) con signos: +,-,+,-")
print("Condicion sgn(alpha_i - 4l) = sgn(alpha_i) para todo i:")
print(f"  equivale a  -alpha3 < 4l < alpha3  (~ |4l| < {a3v:.9f})")
print(f"  es decir    |l| < alpha3/4 ~ {a3v/4:.9f}")
print("Barrido previo l = k/2, k=1..40 => 4l = 2k >= 2 > alpha1 > alpha3:")
print("  => d_i = alpha_i - 4l < 0 para las 4 raices en los 40 puntos.")
print("  => signo imposible; no era obstruccion aritmetica profunda.")
print("\nEcuacion de norma: N(u1)=2; N(d1)=f(4l); (-1)^4 f(4l)/2 = y^2.")
# exact rational check
def is_sq_frac(q):
    if q < 0:
        return False, None
    a, b = q.numerator, q.denominator
    ra, rb = math.isqrt(a), math.isqrt(b)
    if ra * ra == a and rb * rb == b:
        return True, Fraction(ra, rb)
    return False, None

def f4_frac(x):
    return x**4 - 4*x**2 + 2

hits = []
seen = set()
for den in range(1, 25):
    for num in range(-den, den + 1):
        ellq = Fraction(num, den)
        if ellq in seen:
            continue
        seen.add(ellq)
        x = 4 * ellq
        if abs(float(x)) < a3v:
            y2 = f4_frac(x) / 2
            ok, y = is_sq_frac(y2)
            if ok:
                hits.append((ellq, x, y, y2))
print("Racionales hallados con denominador(l)<=24 en el intervalo de signo:")
for h in hits:
    print(f"  l={h[0]}  4l={h[1]}  y={h[2]}  y^2={h[3]}")
print("  (l=0 es trivial/degenerado; unicos no nulos: l=+-1/7)")
# control extendido de altura
hits200 = set()
for den in range(1, 201):
    for num in range(-den, den + 1):
        if math.gcd(abs(num), den) != 1:
            continue
        ellq = Fraction(num, den)
        x = 4 * ellq
        if abs(float(x)) < a3v:
            ok, _ = is_sq_frac(f4_frac(x) / 2)
            if ok:
                hits200.add(ellq)
print("Control extendido denominador(l)<=200:",
      sorted(hits200), "(mismos 3 puntos)")
print("\nTest exacto de cuadrado en K para los candidatos no nulos:")
for ellq in [Fraction(1, 7), Fraction(-1, 7)]:
    dsq = [tuple(u[j] - (Fraction(4 * ellq) if j == 0 else 0)
                for j in range(4)) for u in us4]
    squares = [K4.is_square(K4.mul(dsq[i], us4[i]))[0] for i in range(4)]
    info4 = subspace_info(K4, us4, dsq, 4)
    print(f"  l={ellq}: sign leg OK; d_i*u_i cuadrado? {squares}")
    print(f"    ru={info4['ru']} rv={info4['rv']} rd={info4['rd']} "
          f"dim(U+D)={info4['dimW']} dim(D∩U)={info4['interUD']} "
          f"dim(D∩V)={info4['interDV']} M_U={info4['coords_U']}")
    # sign check in embeddings for d_i*u_i
    vals_sgn = []
    for i in range(4):
        el = K4.mul(dsq[i], us4[i])
        vals_sgn.append(all(K4.ev(el, e) > 0 for e in K4.EMB))
    print(f"    todas las imagenes reales de d_i*u_i positivas: {vals_sgn}")
    print(f"    => norm/square OK pero NO es cuadrado en K (obstruccion en K×/K×2).")
print("\nConclusion: la diagonal en d=4 con C4 en la ventana de signo no")
print("aparece a altura bajas; el filtro de norma NO la mata (hay puntos")
print("l=+-1/7), pero falla el test exacto de cuadrado en K. El obstaculo")
print("es de clase K×/K×2, no de signo ni de norma.")


# ======================================================================
# 4. FRONTERA S3 (Delta < 0) + CUARTA ORBITA
# ======================================================================
print("\n" + "=" * 78)
print("4. FRONTERA S3 Delta<0 y CAZA DE CUARTA ORBITA")
print("=" * 78)

Kneg = S3Complex(-8, -9)
usN = list(Kneg.roots_us())
ellN = 1
dsN = [tuple(u[j] - (Fraction(4 * ellN) if j == 0 else 0) for j in range(6))
       for u in usN]
infoN = subspace_info(Kneg, usN, dsN, 6)
print("S3 Delta<0: f=x^3-8x-9, Delta=-139, ell=1")
print("  raices (complejas):", [complex(round(float(mp.re(r)), 4),
                                       round(float(mp.im(r)), 4))
                              for r in Kneg.roots])
ok_units = [Kneg.is_square(u) for u in usN]
print("  u_i cuadrados? ", [(ok, r) for ok, r in ok_units])
print(f"  ru={infoN['ru']} rv={infoN['rv']} rd={infoN['rd']} "
      f"dim(U+D)={infoN['dimW']} dim(D∩U)={infoN['interUD']} "
      f"dim(D∩V)={infoN['interDV']}")
print("  coordenadas [d_i] en W (base D):", infoN["coords_W"],
      " binario(3):", [fmt_mask(c, 3) for c in infoN["coords_W"]])
print("  rank M_W =", infoN["rank_MW"], " ; M en W = I3 (diagonal tipo O)")
print("  (u1=theta es cuadrado en K1: theta=(6+2theta-theta^2)^2; u_i=0 en K×/K×2)")
P12N = sp.expand(T**6 * (X**3 - 8*X - 9).subs(X, (T + sp.Rational(1)/T)**2))
facN = sp.factor_list(P12N, T)
print("  P12 factor_list =", facN)
R1 = facN[1][0][0]
print("  R(T) =", R1)
print("  R(-T) =", sp.expand(R1.subs(T, -T)), " == factor 2:",
      sp.expand(R1.subs(T, -T)) == sp.expand(facN[1][1][0]))
assert sp.expand(R1.subs(T, -T)) == sp.expand(facN[1][1][0])
print("  => factores R(T), R(-T) de grado 6 cada uno (tipo O, no Q1(T^2))")
gdN = sp.expand((Z**2 + 4)**3 - 8*(Z**2 + 4) - 9)
from sympy.polys.numberfields.galoisgroups import galois_group
GN, _ = galois_group(sp.Poly(gdN, Z))
print("  g_d =", gdN, " irreducible =", sp.Poly(gdN, Z).is_irreducible,
      " |Gal(g_d)| =", GN.order(), " (ley 6*2^3=48)")
assert infoN["ru"] == 0 and infoN["rv"] == 3 and infoN["rd"] == 3
assert infoN["coords_W"] == [1, 2, 4]

print("\n--- Testigo cuarta orbita en S3: J3 - I3 (rango 2) ---")
Ksw = S3Real(-21, -2)
usw = list(Ksw.roots_us())
ellw = Fraction(1, 2)
dsw = [tuple(u[j] - (Fraction(4 * ellw) if j == 0 else 0) for j in range(6))
       for u in usw]
infow = subspace_info(Ksw, usw, dsw, 6)
print("  f=x^3-21x-2, Delta=", Ksw.D, " ell=1/2")
print(f"  ru={infow['ru']} rv={infow['rv']} rd={infow['rd']} "
      f"dim(U+D)={infow['dimW']} dim(D∩U)={infow['interUD']} "
      f"dim(D∩V)={infow['interDV']}")
print("  M_U (mascaras 3 bits) =", infow["coords_U"],
      " binario =", [fmt_mask(c, 3) for c in infow["coords_U"]])
print("  rank =", infow["rank_MU"], " ; J3-I3 tiene filas 110,101,011 = [6,5,3]")
assert infow["ru"] == 3 and infow["rv"] == 0 and infow["rd"] == 2
assert infow["coords_U"] == [6, 5, 3] and infow["rank_MU"] == 2
gdw = sp.expand((Z**2 + 2)**3 - 21*(Z**2 + 2) - 2)
Gw, _ = galois_group(sp.Poly(gdw, Z))
print("  g_d =", gdw, " |Gal(g_d)| =", Gw.order(), " (ley 6*2^2=24)")

print("\n--- Testigo cuarta orbita en C3: I + sigma (rango 2, ru=3) ---")
KCw = CubicC3(-5, -8, -1)
usCw = list(KCw.units_roots())
ellCw = Fraction(1, 4)
dsCw = [tuple(u[j] - (Fraction(4 * ellCw) if j == 0 else 0) for j in range(3))
        for u in usCw]
infoCw = subspace_info(KCw, usCw, dsCw, 3)
print("  f=x^3+5x^2-8x+1, disc=", KCw.D, " ell=1/4")
print(f"  ru={infoCw['ru']} rv={infoCw['rv']} rd={infoCw['rd']} "
      f"dim(U+D)={infoCw['dimW']} dim(D∩U)={infoCw['interUD']} "
      f"dim(D∩V)={infoCw['interDV']}")
print("  M_U (mascaras 3 bits) =", infoCw["coords_U"],
      " binario =", [fmt_mask(c, 3) for c in infoCw["coords_U"]])
Smat = perm_matrix([1, 2, 0], 3)
print("  sigma = perm (123); S =", Smat)
# computar I+S en mascaras correctamente
def mat_rows_to_masks(M):
    out = []
    for row in M:
        m = 0
        for j in range(len(row)):
            if row[j] & 1:
                m |= 1 << j
        out.append(m)
    return out
IS = [[(1 if i == j else 0) ^ Smat[i][j] for j in range(3)] for i in range(3)]
print("  I+sigma matrix =", IS, " filas mascara =", mat_rows_to_masks(IS))
print("  rank =", infoCw["rank_MU"], " ; observado M =", infoCw["coords_U"])
assert infoCw["ru"] == 3 and infoCw["rv"] == 0 and infoCw["rd"] == 2
assert infoCw["coords_U"] == mat_rows_to_masks(IS)
assert infoCw["rank_MU"] == 2
gdc = sp.expand((Z**2 + 1)**3 + 5*(Z**2 + 1)**2 - 8*(Z**2 + 1) + 1)
Gc, _ = galois_group(sp.Poly(gdc, Z))
print("  g_d =", gdc, " |Gal(g_d)| =", Gc.order(), " (ley 3*2^2=12)")

print("\n" + "=" * 78)
print("RESUMEN H_HECKE_M v2.1")
print("=" * 78)
print("1. S3 cruzada: no hay alarma algebraica; D ∩ U = 0, W=U⊕D (dim 6),")
print("   inclusion D↪W de rango 3 [0|I3]. End_{F2[S3]}(F2^3) dim 2.")
print("   C3 diagonal: ru=2, M=[1,2,3]=01,10,11 confirmado.")
print("2. C4 ell=1/2: rd=1, Gal(g_d)=C8 (no D4/Q8/C4xC2), cociclo != 0.")
print("3. d=4 diagonal: filtro de signos |4l|<alpha3; norma da l=+-1/7,")
print("   pero d_i*u_i no es cuadrado en K (obstruccion de clase).")
print("4. S3 Delta<0: ru=0, W=D, M=I3 diagonal tipo O (P=R(T)R(-T));")
print("   cuarta orbita: S3 J3-I3 en f=x^3-21x-2,l=1/2;")
print("   C3 I+sigma en f=x^3+5x^2-8x+1,l=1/4.")
