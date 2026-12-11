#!/usr/bin/env python3
"""Reconstruct three fixed Clifford conics, their exact tangent gaps and an archived point apiece."""
from fractions import Fraction as Q
from math import gcd, lcm
from pathlib import Path
import json
import random
import sys

DUET = Path(__file__).resolve().parents[1] / "sources/duet"
sys.dont_write_bytecode = True
sys.path.insert(0, str(DUET / "code"))
import clifford8 as upstream

# Matrix type, order parameter, column permutation seed, conjugation seed, tangent seed,
# exact Delta/F limit, and exact achieved-centered-window efficiency.
CASES = [
    ("sylvester", 3, 3, 1, 5, Q(1,5188), Q(63,1297)),
    ("sylvester", 4, 1, 0, 0, Q(857,289257912), Q(72845,12052413)),
    ("paley", 23, -1, 0, 0, Q(181371089,10762123593333500), Q(12514605141,107621235933335)),
]


def dot(v, w):
    return sum(x*y for x,y in zip(v,w,strict=True))


def combine(coefficients, rows):
    return [dot(coefficients,column) for column in zip(*rows,strict=True)]


def need(condition, what):
    if not condition:
        raise ValueError(what)


def check(kind, par, colseed, qseed, tseed, expected_gap_ratio, expected_eff):
    H0 = upstream.paley_skew(par) if kind == "paley" else upstream.sylvester(par)
    n = len(H0)
    columns = list(range(n))
    if colseed >= 0:
        random.Random(colseed).shuffle(columns)
    H = [[row[j] for j in columns] for row in H0]
    S = upstream.random_skew(n, random.Random(qseed), 0.15)
    _, linear_matrices, GD, GA = upstream.setup(H,upstream.cayley(S))

    ld,la = ([2*x for x in g[0][1:]] for g in (GD,GA))
    kernel = upstream.nullspace([ld,la],7)
    need(len(kernel)==5,"rank of the pair of diagonal forms")
    rng = random.Random(tseed)
    tau = combine([rng.randint(-9,9) for _ in kernel],kernel)
    need(dot(ld,tau)==dot(la,tau)==0,"common tangent")

    def quad(mat,y):
        return sum(y[i]*mat[i+1][j+1]*y[j] for i in range(7) for j in range(7))

    a,b = quad(GD,tau),quad(GA,tau)
    need(a!=0,"quadratic lift chart")
    fibre = upstream.nullspace([combine([b,-a],[ld,la])],7)
    need(len(fibre)==6,"fibre hyperplane")
    v1 = next(y for y in fibre if dot(ld,y))
    v2 = combine([rng.randint(-2,2) for _ in fibre],fibre)

    def g(y):
        return a*quad(GA,y)-b*quad(GD,y)

    def polar(p,q):
        return g(combine([1,1],[p,q]))-g(p)-g(q)

    c1,c2 = polar(tau,v1),polar(tau,v2)
    v,w = combine([c2,-c1],[v1,v2]),v1
    need(g(tau)==polar(tau,v)==0,"base and tangent line to conic")
    need(c1*dot(ld,v)*g(v)!=0,"nondegeneracy of the conic parametrization")

    slopes = []
    for i in range(n):
        for j in range(n):
            slopes.append(H[i][j]*dot(tau,[A[i][j] for A in linear_matrices[1:]]))
    ordered = sorted(slopes)
    gap = min(y-x for x,y in zip(ordered,ordered[1:]))
    maximum = max(map(abs,slopes))
    need(gap > 0, "separating tangent")
    ratio,eff = gap/(n*maximum), (n*n-1)*gap/(2*maximum)
    need((ratio,eff)==(expected_gap_ratio,expected_eff),"limits")

    # The homogeneous polynomial conic formula is used here, independent of the
    # affine division by ell in the archived producer.
    u = Q(1,100000)
    V = combine([1,u],[v,w])
    e = polar(tau,V)
    d = combine([e,-g(V)],[V,tau])
    need(g(d)==0 and b*dot(ld,d)==a*dot(la,d),"quadratic fibre")
    lifted = [-quad(GD,d), *[dot(ld,d)*y for y in d]]
    for mat in (GD,GA):
        need(sum(lifted[i]*mat[i][j]*lifted[j] for i in range(8) for j in range(8))==0,
             "original homogeneous quadrics")
    X = [[dot(lifted,[A[i][j] for A in linear_matrices]) for j in range(n)] for i in range(n)]
    D = lcm(*(v.denominator for row in X for v in row))
    ints = [[int(x*D) for x in row] for row in X]
    content = gcd(*(x for row in ints for x in row))
    primitive = [[v//content for v in row] for row in ints]
    path = DUET / f"certificates/clifford_{kind}{par}_u1_100000.json"
    stored = json.loads(path.read_text())
    need(stored["M"]==primitive,"all entries of archived primitive representative")
    print(f"n={n}, {n*n} distinct values, all conic conditions passed, "
          f"Delta/F -> {ratio}, Delta/U_n(F) -> {eff}, primitive sample reproduced")


if __name__ == "__main__":
    for case in CASES:
        check(*case)
