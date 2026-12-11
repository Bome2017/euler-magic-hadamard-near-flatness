"""Plane cubic obtained by projecting E = {qD=qA=0} subset P^3 from e0; exact group law (chord-tangent)."""
from fractions import Fraction as Fr
from math import gcd
from functools import reduce
import itertools

def lcm(a, b): return a*b // gcd(a, b)

def cubic_from_forms(GD, GA):
    """Return f as dict {(e1,e2,e3): int coeff} for f(d) = qD(d) lA(d) - qA(d) lD(d), d in P^2 (coords a1,a2,a3)."""
    qD = [[GD[i+1][j+1] for j in range(3)] for i in range(3)]; qA = [[GA[i+1][j+1] for j in range(3)] for i in range(3)]
    lD = [2*GD[0][i+1] for i in range(3)]; lA = [2*GA[0][i+1] for i in range(3)]
    f = {}
    for i in range(3):
        for j in range(3):
            for k in range(3):
                e = [0, 0, 0]; e[i] += 1; e[j] += 1; e[k] += 1; e = tuple(e)
                f[e] = f.get(e, 0) + qD[i][j]*lA[k] - qA[i][j]*lD[k]
    den = reduce(lcm, [Fr(c).denominator for c in f.values()], 1)
    f = {e: int(Fr(c)*den) for e, c in f.items() if c != 0}
    if not f: return {}
    g = reduce(gcd, [abs(c) for c in f.values()])
    return {e: c//g for e, c in f.items()}

def ev(f, p):
    return sum(c * p[0]**e[0] * p[1]**e[1] * p[2]**e[2] for e, c in f.items())

def grad(f, p):
    g = [0, 0, 0]
    for e, c in f.items():
        for v in range(3):
            if e[v]:
                ee = list(e); ee[v] -= 1
                g[v] += c*e[v]*p[0]**ee[0]*p[1]**ee[1]*p[2]**ee[2]
    return g

def norm(p):
    p = [Fr(x) for x in p]
    den = reduce(lcm, [x.denominator for x in p], 1); q = [int(x*den) for x in p]
    g = reduce(gcd, [abs(x) for x in q]); q = [x//g for x in q]
    for x in q:
        if x != 0:
            if x < 0: q = [-y for y in q]
            break
    return tuple(q)

def cross(a, b): return [a[1]*b[2]-a[2]*b[1], a[2]*b[0]-a[0]*b[2], a[0]*b[1]-a[1]*b[0]]

def third(f, P, Q):
    """Third intersection of line PQ with the cubic (P, Q on f)."""
    P = norm(P); Q = norm(Q)
    if P != Q:
        g11 = ev(f, [P[i]+Q[i] for i in range(3)]); g1m = ev(f, [P[i]-Q[i] for i in range(3)])
        c1 = (g11 - g1m) // 2 if (g11 - g1m) % 2 == 0 else Fr(g11 - g1m, 2)
        c2 = Fr(g11 + g1m, 2)  # g(1,1)=c1+c2, g(1,-1)=-c1+c2  (g(u,v)=c1 u^2 v + c2 u v^2)
        c1 = Fr(g11 - g1m, 2)
        # g = uv(c1 u + c2 v) -> third root u:v = -c2 : c1
        if c1 == 0 and c2 == 0: raise ValueError('line in cubic')
        return norm([-c2*P[i] + c1*Q[i] for i in range(3)])
    gP = grad(f, P)
    if all(x == 0 for x in gP): raise ValueError('singular point')
    for e in ([1, 0, 0], [0, 1, 0], [0, 0, 1], [1, 2, 3]):
        T = cross(gP, e)
        if norm(T) != P and any(T): break
    h1 = ev(f, [P[i]+T[i] for i in range(3)]); hm = ev(f, [P[i]-T[i] for i in range(3)])
    c2 = Fr(h1 + hm, 2); c3 = Fr(h1 - hm, 2)   # h(t) = c2 t^2 + c3 t^3
    if c3 == 0:
        if c2 == 0: raise ValueError('tangent line in cubic')
        return norm(T)  # f(T) = 0: T is the third point
    t = -c2 / c3
    return norm([P[i] + t*T[i] for i in range(3)])

def add(f, O, P, Q): return third(f, O, third(f, P, Q))
