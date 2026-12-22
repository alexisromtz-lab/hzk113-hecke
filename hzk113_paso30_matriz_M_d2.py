"""Paso 30: matriz etiquetada M en d=2, exacta en K=Q(sqrt(D)).

Elemento = (a,b) para a + b*sqrt(D). Test de cuadrados por 2 embebimientos.
"""
import itertools
from fractions import Fraction
import mpmath as mp

mp.mp.dps = 70

class Quad:
    def __init__(self, D):
        self.D = Fraction(D)
        self.sd = mp.sqrt(float(self.D))
        self.emb = [(Fraction(1), self.sd), (Fraction(1), -self.sd)]
    def mul(self, x, y):
        a,b = x; c,d = y
        return (a*c + b*d*self.D, a*d + b*c)
    def ev(self, x, e):
        return x[0] + x[1]*e[1]
    def is_square(self, x):
        vals = [self.ev(x,e) for e in self.emb]
        if any(v < 0 for v in vals):
            return False, None
        sq = [mp.sqrt(v) for v in vals]
        for s in itertools.product([1,-1], repeat=2):
            y = [s[i]*sq[i] for i in range(2)]
            M = mp.matrix(2,2)
            for i,e in enumerate(self.emb):
                M[i,0], M[i,1] = 1, e[1]
            try: sol = mp.lu_solve(M, mp.matrix(y))
            except Exception: continue
            r = tuple(Fraction(float(sol[j])).limit_denominator(10**6) for j in range(2))
            if self.mul(r,r) == (Fraction(x[0]), Fraction(x[1])):
                return True, r
        return False, None

def f2_rank(masks):
    piv={}
    for m in masks:
        v=m
        while v:
            p=v.bit_length()-1
            if p in piv: v^=piv[p]
            else: piv[p]=v; break
    return len(piv)

def square_masks(K, gens):
    L=[]
    for mask in range(1<<len(gens)):
        e=(Fraction(1),Fraction(0))
        for i in range(len(gens)):
            if mask>>i&1: e=K.mul(e,gens[i])
        if K.is_square(e)[0]: L.append(mask)
    return L

def in_span(K, el, basis):
    for mask in range(1<<len(basis)):
        e=el
        for i,b in enumerate(basis):
            if mask>>i&1: e=K.mul(e,b)
        if K.is_square(e)[0]: return mask
    return None

def analyze(s,p,ell):
    D = s*s-4*p
    K = Quad(D)
    u1 = (Fraction(s,2), Fraction(1,2))          # (s+sqrtD)/2
    u2 = (Fraction(s,2), Fraction(-1,2))         # (s-sqrtD)/2
    us=[u1,u2]
    ds=[(u[0]-4*ell, u[1]) for u in us]
    ru = 2 - f2_rank(square_masks(K,us))
    # base de U
    B=[]
    for u in us:
        if in_span(K,u,B) is None: B.append(u)
    M=[in_span(K,d,B) for d in ds]
    rd = 2 - f2_rank(square_masks(K,ds))
    return dict(D=D, us=us, ds=ds, ru=ru, rd=rd, M=M, B=B)

cases=[
 ("diagonal (20,-80,5)", 20,-80,5, [[1,0],[0,1]]),
 ("diagonal (-22,5,5)", -22,5,5, [[1,0],[0,1]]),
 ("cruzada (-24,2,5)", -24,2,5, [[0,1],[1,0]]),
 ("cruzada (-12,8,5)", -12,8,5, [[0,1],[1,0]]),
 ("central (-20,-16,5)", -20,-16,5, [[1,1],[1,1]]),
]
for label,s,p,ell,exp in cases:
    a=analyze(s,p,ell)
    print(f"{label}: D={a['D']} ru={a['ru']} rd={a['rd']} M={a['M']} esperado={exp}")
