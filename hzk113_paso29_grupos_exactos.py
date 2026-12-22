"""Paso 29: grupos de Galois exactos de g_d en d=2 (grado 4) y d=3 (grado 6)."""
import sympy as sp
from sympy.polys.numberfields.galoisgroups import galois_group

Z = sp.symbols("Z")

def gd_from_quadratic(s, p, ell):
    return sp.Poly(sp.expand(Z**4 - (s - 8*ell)*Z**2 + (16*ell**2 - 4*s*ell + p)), Z)

def gd_from_cubic(coeffs, ell):
    # f monic cubic given by coefficients [a,b,c] for x^3+a x^2+b x+c
    a,b,c = coeffs
    f = sp.Poly(sp.expand(sp.Symbol("x")**3 + a*sp.Symbol("x")**2 + b*sp.Symbol("x") + c), sp.Symbol("x"))
    return sp.Poly(sp.expand(f.as_expr().subs(sp.Symbol("x"), Z**2 + 4*ell)), Z)

def report(label, poly, expected):
    try:
        G, alt = galois_group(poly)
        o = G.order()
        print(f"  {label}: deg={poly.degree()} order={o} expected={expected} "
              f"{'OK' if o==expected else 'MISMATCH'} group={G}")
        return G
    except Exception as e:
        print(f"  {label}: ERR {type(e).__name__} {str(e)[:100]}")
        return None

print("=== d=2: f=x^2-sx+p, g_d=Z^4-(s-8l)Z^2+q ===")
cases2 = [
    ("diagonal (20,-80,5)", 20, -80, 5, 8),
    ("diagonal (-22,5,5)", -22, 5, 5, 8),
    ("cruzada (-24,2,5)", -24, 2, 5, 8),
    ("cruzada (-12,8,5)", -12, 8, 5, 8),
    ("central (-20,-16,5)", -20, -16, 5, 4),
]
for label, s, p, ell, exp in cases2:
    g = gd_from_quadratic(s, p, ell)
    print(f"  {label}: g_d={g.as_expr()}  disc={sp.discriminant(g.as_expr(),Z)}")
    report(label, g, exp)

print("=== d=3: g_d=f(Z^2+4l), grado 6 ===")
cases3 = [
    ("C3 diagonal x^3-3x^2-6x-1, l=1", ( -3,-6,-1), 1, 12),
    ("S3 central x^3-4x+1, l=1",      ( 0,-4, 1), 1, 12),
    ("S3 cruzada x^3-4x+1, l=2",      ( 0,-4, 1), 2, 48),
]
for label, coeffs, ell, exp in cases3:
    g = gd_from_cubic(coeffs, ell)
    print(f"  {label}: g_d={g.as_expr()}  disc={sp.discriminant(g.as_expr(),Z)}")
    report(label, g, exp)
