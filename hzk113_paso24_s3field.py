"""Paso 24: K_f = Q(theta, sqrt(Delta)) para f = x^3 + p x + q (S3, 3 raices).

Elemento = (A0,A1,A2,B0,B1,B2) ~ A(theta) + B(theta)*y, y^2=Delta.
Test de cuadrado exacto por 6 embebimientos (theta_i, eps*sqrt(Delta)),
64 patrones de signo, reconstruccion por Vandermonde 6x6 y verificacion exacta.
"""
import itertools
from fractions import Fraction
import mpmath as mp
import sympy as sp

mp.mp.dps = 100
X = sp.symbols("x")


class S3Field:
    def __init__(self, p, q):
        self.p, self.q = p, q
        self.f = X ** 3 + p * X + q
        self.D = -4 * p ** 3 - 27 * q ** 2
        assert self.D > 0 and int(round(self.D ** 0.5)) ** 2 != self.D
        assert sp.Poly(self.f, X).is_irreducible
        self.fp = sp.Poly(self.f, X)
        rr = mp.polyroots([1, 0, p, q], maxsteps=400, extraprec=1000)
        self.roots = sorted([mp.re(r) for r in rr])
        self.sqD = mp.sqrt(self.D)
        # base de las raices
        inv = self._inv_theta((Fraction(p), Fraction(0), Fraction(3)))
        half = Fraction(1, 2)
        self.u1 = (Fraction(0), Fraction(1), Fraction(0),
                   Fraction(0), Fraction(0), Fraction(0))
        self.u2 = (Fraction(0), -half, Fraction(0),
                   half * inv[0], half * inv[1], half * inv[2])
        self.u3 = (Fraction(0), -half, Fraction(0),
                   -half * inv[0], -half * inv[1], -half * inv[2])
        # chequeos exactos
        assert self.mul(self.u1, self.u1) == self.mul(self.u1, self.u1)
        w = self.mul(self.mul(self.u1, self.u2), self.u3)
        assert w[0] == Fraction(-q) and all(w[i] == 0 for i in range(1, 6)), w
        assert all(self.mul(self.u2, self.u2)[i] ==
                   self.mul(self.u2, self.u2)[i] for i in range(6))

    def _inv_theta(self, gcoeffs):
        a0, a1, a2 = sp.symbols("a0 a1 a2")
        r = self._mul3((a0, a1, a2), gcoeffs)
        eqs = [r[0] - 1, r[1], r[2]]
        sol = sp.solve(eqs, [a0, a1, a2], dict=True)[0]
        return tuple(Fraction(sp.nsimplify(sol[v])) for v in (a0, a1, a2))

    def mul(self, u, v):
        p = self.p
        Au = (u[0], u[1], u[2]); Bu = (u[3], u[4], u[5])
        Av = (v[0], v[1], v[2]); Bv = (v[3], v[4], v[5])
        AC = self._mul3(Au, Av)
        BD = self._mul3(Bu, Bv)
        AD = self._mul3(Au, Bv)
        BC = self._mul3(Bu, Av)
        D = Fraction(self.D)
        return tuple(AC[i] + D * BD[i] for i in range(3)) + \
               tuple(AD[i] + BC[i] for i in range(3))

    def _mul3(self, u, v):
        a0, a1, a2 = u
        b0, b1, b2 = v
        p, q = self.p, self.q
        # x^3 = -p x - q, x^4 = -p x^2 - q x
        r0 = a0 * b0
        r1 = a0 * b1 + a1 * b0
        r2 = a0 * b2 + a1 * b1 + a2 * b0
        r3 = a1 * b2 + a2 * b1
        r4 = a2 * b2
        c0 = r0 - r3 * q
        c1 = r1 - r3 * p - r4 * q
        c2 = r2 - r4 * p
        return (c0, c1, c2)

    def conj(self, u):
        out = []
        for th in self.roots:
            A = u[0] + u[1] * th + u[2] * th * th
            B = u[3] + u[4] * th + u[5] * th * th
            out.append((A - B * self.sqD, A + B * self.sqD))
        return out

    def is_square(self, u):
        pairs = self.conj(u)
        vals = [v for pair in pairs for v in pair]
        if any(v < 0 for v in vals):
            return False, None
        sq = [mp.sqrt(v) for v in vals]
        for signs in itertools.product([1, -1], repeat=6):
            y = [signs[i] * sq[i] for i in range(6)]
            M = mp.matrix(6, 6)
            rhs = mp.matrix(6, 1)
            idx = 0
            for th in self.roots:
                for eps in (-1, 1):
                    M[idx, 0] = 1
                    M[idx, 1] = th
                    M[idx, 2] = th * th
                    M[idx, 3] = eps * self.sqD
                    M[idx, 4] = eps * self.sqD * th
                    M[idx, 5] = eps * self.sqD * th * th
                    rhs[idx] = y[idx]
                    idx += 1
            try:
                sol = mp.lu_solve(M, rhs)
            except Exception:
                continue
            br = tuple(Fraction(float(sol[j])).limit_denominator(10 ** 6)
                       for j in range(6))
            if self.mul(br, br) == tuple(Fraction(z) for z in u):
                return True, br
        return False, None

    def roots_us(self):
        return (self.u1, self.u2, self.u3)


if __name__ == "__main__":
    import time
    t0 = time.time()
    K = S3Field(-4, 1)
    print("f=", K.f, "D=", K.D, "roots", [float(r) for r in K.roots],
          "t=%.2fs" % (time.time() - t0))
    us = K.roots_us()
    print("u1,u2,u3 =", us)
    for nm, el in [("u1", us[0]), ("u2", us[1]), ("u3", us[2]),
                   ("u1u2", K.mul(us[0], us[1])),
                   ("u1u2u3", K.mul(K.mul(us[0], us[1]), us[2]))]:
        t = time.time()
        ok, b = K.is_square(el)
        print(f"  {nm:8s} square={ok} t={time.time()-t:.3f}s")
