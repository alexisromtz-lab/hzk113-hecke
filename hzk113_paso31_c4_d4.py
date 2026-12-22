"""Paso 31: d=4 con f=x^4-4x^2+2, Gal=C4, K=Q(alpha), alpha^4=4alpha^2-2.

Base 1,a,a^2,a^3. Reduccion: a^4=4a^2-2, a^5=4a^3-2a, a^6=14a^2-8.
"""
import itertools
from fractions import Fraction
import mpmath as mp
import sympy as sp

mp.mp.dps = 90
X, T, Z = sp.symbols("x T Z")
f = X**4 - 4*X**2 + 2

# embeddings reales de alpha
s2 = mp.sqrt(2)
alphas = [mp.sqrt(2+s2), mp.sqrt(2-s2), -mp.sqrt(2-s2), -mp.sqrt(2+s2)]
EMB = [(1, e, e**2, e**3) for e in alphas]

def mul(u, v):
    c = [Fraction(0)]*7
    for i in range(4):
        for j in range(4):
            c[i+j] += u[i]*v[j]
    return (c[0] - 2*c[4] - 8*c[6],
            c[1] - 2*c[5],
            c[2] + 4*c[4] + 14*c[6],
            c[3] + 4*c[5])

def ev(u, e):
    return u[0] + u[1]*e[1] + u[2]*e[2] + u[3]*e[3]

def is_square(u):
    vals = [ev(u,e) for e in EMB]
    if any(v < -mp.mpf('1e-40') for v in vals):
        return False, None
    sq = [mp.sqrt(v) if v > 0 else mp.mpf(0) for v in vals]
    for signs in itertools.product([1,-1], repeat=4):
        y = [signs[i]*sq[i] for i in range(4)]
        M = mp.matrix(4,4)
        for i,e in enumerate(EMB):
            M[i,0],M[i,1],M[i,2],M[i,3] = 1,e[1],e[2],e[3]
        try: sol = mp.lu_solve(M, mp.matrix(y))
        except Exception: continue
        r = tuple(Fraction(float(sol[j])).limit_denominator(10**7) for j in range(4))
        if mul(r,r) == tuple(Fraction(z) for z in u):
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

def square_masks(gens):
    L=[]
    for mask in range(1<<len(gens)):
        e=(Fraction(1),Fraction(0),Fraction(0),Fraction(0))
        for i in range(len(gens)):
            if mask>>i&1: e=mul(e,gens[i])
        if is_square(e)[0]: L.append(mask)
    return L

def in_span(el, basis):
    for mask in range(1<<len(basis)):
        e=el
        for i,b in enumerate(basis):
            if mask>>i&1: e=mul(e,b)
        if is_square(e)[0]: return mask
    return None

def h_basis(us):
    B=[]
    for u in us:
        if in_span(u,B) is None: B.append(u)
    return B

def analyze(ell):
    us=[(Fraction(0),Fraction(1),Fraction(0),Fraction(0)),  # alpha
        (Fraction(0),Fraction(0),Fraction(1),Fraction(0)),  # alpha^2
        (Fraction(0),Fraction(1),Fraction(0),Fraction(0)),  # placeholder
        (Fraction(0),Fraction(0),Fraction(1),Fraction(0))]  # placeholder
    # raices reales: alpha1, alpha2, -alpha2, -alpha1 expresadas en la base
    # alpha1 = a ; alpha2 = ?  En K=Q(a), alpha2 = sqrt(2)/a = (a^2-2)/a ?
    # a^2 = 2+sqrt2 -> sqrt2 = a^2-2 ; alpha2 = sqrt(2-sqrt2) = sqrt2/alpha1 = (a^2-2)/a
    # (a^2-2)/a = ? multiplicar por a: a^3-2a = (4a^2-2)-2a? no: a^3-2a
    # entonces alpha2 = (a^3-2a)/a^2 = ... mejor resolver numericamente y ajustar.
    # Usamos la relacion: alpha2 = a^3 - 3a? comprobemos.
    # a^3 = a*(2+sqrt2) = 2a + a*sqrt2 = 2a + a*(a^2-2) = a^3. trivial.
    # sqrt(2-sqrt2) = sqrt( (2-sqrt2) ) ; (2-sqrt2) = 2 - (a^2-2) = 4-a^2.
    # alpha2 = sqrt(4-a^2). En K, alpha2 = a^2 - 2? (a^2-2)^2 = a^4-4a^2+4 = (4a^2-2)-4a^2+4=2.
    # Eso da sqrt2, no alpha2. Probemos alpha2 = a^3 - 3a: (a^3-3a)^2 = a^6-6a^4+9a^2
    # = (14a^2-8) -6(4a^2-2)+9a^2 = 14a^2-8-24a^2+12+9a^2 = -a^2+4 = 4-a^2. Si!
    # luego alpha2 = a^3-3a.
    a1=(Fraction(0),Fraction(1),Fraction(0),Fraction(0))
    a2=(Fraction(0),Fraction(-3),Fraction(0),Fraction(1))
    us=[a1, a2, tuple(-x for x in a2), tuple(-x for x in a1)]
    ds=[(u[0]-4*ell,u[1],u[2],u[3]) for u in us]
    ru=4-f2_rank(square_masks(us))
    B=h_basis(us)
    rd=4-f2_rank(square_masks(ds))
    M=[in_span(d,B) for d in ds]
    return dict(us=us, ds=ds, ru=ru, rd=rd, M=M)

if __name__=="__main__":
    print("f =",f," disc =",sp.factor(sp.discriminant(f,X)))
    # verificar raices
    for u in [(Fraction(0),Fraction(1),Fraction(0),Fraction(0)),
              (Fraction(0),Fraction(-3),Fraction(0),Fraction(1))]:
        p2=mul(u,u); p4=mul(p2,p2)
        val=tuple(p4[i]-4*p2[i]+(2 if i==0 else 0) for i in range(4))
        print("  u=",u," f(u)=",val)
    print("barrido ell:")
    for num in range(1,41):
        ell=Fraction(num,2)
        a=analyze(ell)
        Q=int(sp.expand(f.subs(X,4*ell)))
        # alineacion diagonal d_i~u_i
        al=all(is_square(mul(a['ds'][i],a['us'][i]))[0] for i in range(4))
        if al or a['rd']<4:
            print(f"  ell={ell} Q={Q} ru={a['ru']} rd={a['rd']} M={a['M']} alineado={al}")
