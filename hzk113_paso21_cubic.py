"""Maquinaria exacta minima para f cubico con Gal(f)=C3 (disco cuadrado).

K = Q(theta), theta raiz de f = x^3 - a x^2 + b x - c.
Elementos = (c0,c1,c2) en la base 1,theta,theta^2.
Test de cuadrado exacto: se reconstruye beta por Vandermonde sobre los 8
patrones de signo de las raices y se verifica B(theta)^2 = A(theta) mod f.
"""
import itertools
import mpmath as mp
from fractions import Fraction
import sympy as sp

mp.mp.dps = 100
X = sp.symbols("x")


class Cubic:
    def __init__(self, a, b, c):
        self.a, self.b, self.c = a, b, c
        self.f = X ** 3 - a * X ** 2 + b * X - c
        assert sp.Poly(self.f, X).is_irreducible, "f reducible"
        D = a * a * b * b - 4 * b ** 3 - 4 * a ** 3 * c - 27 * c ** 2 + 18 * a * b * c
        assert D > 0 and int(round(D ** 0.5)) ** 2 == D, "Gal != C3"
        self.D = D
        self.fp = sp.Poly(self.f, X)
        rr = mp.polyroots([1, -a, b, -c], maxsteps=300, extraprec=800)
        self.roots = sorted([mp.re(r) for r in rr])
        self.A = self._automorphism()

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
            co = tuple(Fraction(float(sol[j])).limit_denominator(10 ** 6)
                       for j in range(3))
            A = sum(co[i] * X ** i for i in range(3))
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
        u0, u1, u2 = u
        v0, v1, v2 = v
        p0 = u0 * v0
        p1 = u0 * v1 + u1 * v0
        p2 = u0 * v2 + u1 * v1 + u2 * v0
        p3 = u1 * v2 + u2 * v1
        p4 = u2 * v2
        return (p0 + p3 * c + p4 * a * c,
                p1 - p3 * b + p4 * (c - a * b),
                p2 + p3 * a + p4 * (a * a - b))

    def applyA(self, u):
        Ax = sum(self.A[i] * X ** i for i in range(3))
        expr = u[0] + u[1] * Ax + u[2] * Ax ** 2
        r = sp.rem(sp.Poly(expr, X), self.fp)
        co = [Fraction(sp.Rational(z)) for z in r.all_coeffs()[::-1]]
        return tuple(co + [Fraction(0)] * (3 - len(co)))

    def conj(self, u):
        return [u[0] + u[1] * th + u[2] * th * th for th in self.roots]

    def is_square(self, u):
        al = self.conj(u)
        if any(v < 0 for v in al):
            return False, None
        sq = [mp.sqrt(v) for v in al]
        for signs in itertools.product([1, -1], repeat=3):
            M = mp.matrix(3, 3)
            y = mp.matrix(3, 1)
            for i in range(3):
                th = self.roots[i]
                M[i, 0], M[i, 1], M[i, 2] = 1, th, th * th
                y[i] = signs[i] * sq[i]
            try:
                sol = mp.lu_solve(M, y)
            except Exception:
                continue
            br = tuple(Fraction(float(sol[j])).limit_denominator(10 ** 6)
                       for j in range(3))
            if self.mul(br, br) == tuple(Fraction(z) for z in u):
                return True, br
        return False, None

    def units_roots(self):
        u1 = (Fraction(0), Fraction(1), Fraction(0))
        u2 = self.A
        u3 = self.applyA(u2)
        assert self.mul(self.mul(u1, u2), u3) == (Fraction(self.c), Fraction(0), Fraction(0)), \
        (self.mul(self.mul(u1, u2), u3), self.c)
        return u1, u2, u3

    def relation_space(self, us):
        """Subespacio R <= F2^3 de subconjuntos cuyo producto es cuadrado."""
        R = []
        for mask in range(8):
            e = (Fraction(1), Fraction(0), Fraction(0))
            for i in range(3):
                if mask >> i & 1:
                    e = self.mul(e, us[i])
            ok, _ = self.is_square(e)
            if ok:
                R.append(mask)
        return R

    def coord_in_H(self, d, us, R):
        """Devuelve un mask v con [d]=prod us_i^v_i, o None si d no esta en H."""
        for mask in range(8):
            e = d
            for i in range(3):
                if mask >> i & 1:
                    e = self.mul(e, us[i])
            ok, _ = self.is_square(e)
            if ok:
                return mask
        return None


if __name__ == "__main__":
    import time
    t0 = time.time()
    K = Cubic(-5, 4, 5)
    print("f =", K.f, "D =", K.D, "A =", K.A, "t=%.2fs" % (time.time() - t0))
    u1, u2, u3 = K.units_roots()
    print("u1,u2,u3 =", u1, u2, u3)
    for nm, el in [("u1^2", K.mul(u1, u1)), ("u1", u1), ("u2", u2),
                   ("u1u2u3", K.mul(K.mul(u1, u2), u3)),
                   ("c=5", (Fraction(5), Fraction(0), Fraction(0)))]:
        t = time.time()
        ok, beta = K.is_square(el)
        print(f"  {nm:8s} square={ok} beta={beta} t={time.time()-t:.3f}s")
    t = time.time()
    R = K.relation_space((u1, u2, u3))
    print("R (masks cuadrados) =", R, "dim H =", 3 - len(R),
          "t=%.2fs" % (time.time() - t))


def f2_basis(masks):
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
    return list(piv.values())


def f2_rank(masks):
    return len(f2_basis(masks))


def f2_span(masks):
    out = {0}
    for b in f2_basis(masks):
        out |= {x ^ b for x in list(out)}
    return out


def analyze(K, us, ell):
    R = K.relation_space(us)
    ker = f2_span(R)
    ru = 3 - f2_rank(R)
    zero = (Fraction(4 * ell), Fraction(0), Fraction(0))
    ds = [tuple(K.mul(u, (-1, 0, 0))[j] + (zero[j] if j == 0 else 0)
              for j in range(3)) for u in us]
    ds = [K.mul(u, (Fraction(-1), Fraction(0), Fraction(0))) for u in us]
    ds = [tuple(ds[i][j] + (Fraction(4 * ell) if j == 0 else Fraction(0))
                for j in range(3)) for i in range(3)]
    reps = []
    for i, d in enumerate(ds):
        found = None
        for mask in range(8):
            e = d
            for j in range(3):
                if mask >> j & 1:
                    e = K.mul(e, us[j])
            if K.is_square(e)[0]:
                found = mask
                break
        reps.append(found)
    rv = sum(1 for r in reps if r is None)
    nonzero = [r for r in reps if r is not None]
    span_dim = f2_rank(nonzero) if nonzero else 0
    return dict(R=R, ker=ker, ru=ru, ds=ds, reps=reps, rv=rv,
                span_dim=span_dim, M=nonzero)


def poly_P12(K, ell):
    T = sp.symbols("T")
    expr = sp.expand(T ** 6 * K.f.subs(X, (T + ell / T) ** 2))
    p = sp.Poly(sp.expand(expr * T ** 0), T)
    return sp.expand(expr)


def poly_gd(K, ell, Z=None):
    Z = Z or sp.symbols("Z")
    return sp.expand(K.f.subs(X, Z ** 2 + 4 * ell))
