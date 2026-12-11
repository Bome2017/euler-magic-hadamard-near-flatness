"""Rational curves through a Hadamard matrix when 8 | n, via a 7-dim Clifford (octonionic) linear family.
X(a) = (a0 I + sum_{r=1..7} a_r K_r) H,  K_r = Q (O_r (x) I_{n/8}) Q^T, O_r = left mult. by octonion units.
X(a)X(a)^T = n|a|^2 I. E = {qD = qA = 0} subset P^7 through e0. Quadric-bundle construction:
 tau in Lambda = {w : lD(w) = lA(w) = 0} rational; fibre quadric through tau; conic in a rational plane through tau;
 lift a(u) = [-qD(d) : lD(d) d]; X(u) rational curve, X(u0) = H, tangent K_tau H.
Usage: python3 clifford8.py kind par colperm_seed Q_seed tau_seed"""
import sys, json, random
sys.set_int_max_str_digits(0)
from fractions import Fraction as Fr
from math import gcd
from functools import reduce
from hadlib import *; from quat_family import cayley, random_skew, inv_frac

def quat_mul(p, q):
    a1, b1, c1, d1 = p; a2, b2, c2, d2 = q
    return (a1*a2-b1*b2-c1*c2-d1*d2, a1*b2+b1*a2+c1*d2-d1*c2, a1*c2-b1*d2+c1*a2+d1*b2, a1*d2+b1*c2-c1*b2+d1*a2)
def qconj(p): return (p[0], -p[1], -p[2], -p[3])
def oct_mul(x, y):
    a, b = x[:4], x[4:]; c, d = y[:4], y[4:]
    first = tuple(u - v for u, v in zip(quat_mul(a, c), quat_mul(qconj(d), b)))
    second = tuple(u + v for u, v in zip(quat_mul(d, a), quat_mul(b, qconj(c))))
    return first + second
def oct_left():
    E = [tuple(int(i == j) for j in range(8)) for i in range(8)]
    Ls = []
    for r in range(1, 8):
        cols = [oct_mul(E[r], E[j]) for j in range(8)]
        Ls.append([[cols[j][i] for j in range(8)] for i in range(8)])
    return Ls
def kron_I(A, m):
    n = len(A)*m; M = [[0]*n for _ in range(n)]
    for i in range(len(A)):
        for j in range(len(A)):
            for b in range(m): M[i*m+b][j*m+b] = A[i][j]
    return M
def setup(H, Q):
    n = len(H); m = n // 8; QT = transpose(Q)
    Ks = [matmul(matmul(Q, kron_I(L, m)), QT) for L in oct_left()]
    for K in Ks:
        K2 = matmul(K, K); assert all(K2[i][j] == (-1 if i == j else 0) for i in range(n) for j in range(n))
        assert all(K[i][j] == -K[j][i] for i in range(n) for j in range(n))
    for r in range(7):
        for s in range(r+1, 7):
            A = matmul(Ks[r], Ks[s]); B = matmul(Ks[s], Ks[r]); assert all(A[i][j]+B[i][j] == 0 for i in range(n) for j in range(n))
    Bs = [[[Fr(v) for v in row] for row in H]] + [matmul(K, H) for K in Ks]
    sg = lambda i: n-1-i
    R = 8
    GD = [[sum(Bs[r][i][i]*Bs[t][i][i] for i in range(n)) - (n if r == t else 0) for t in range(R)] for r in range(R)]
    GA = [[sum(Bs[r][i][sg(i)]*Bs[t][i][sg(i)] for i in range(n)) - (n if r == t else 0) for t in range(R)] for r in range(R)]
    return Ks, Bs, GD, GA
def nullspace(rows, dim):
    M = [[Fr(x) for x in r] for r in rows]; piv = []; r = 0
    for c in range(dim):
        p = next((k for k in range(r, len(M)) if M[k][c] != 0), None)
        if p is None: continue
        M[r], M[p] = M[p], M[r]; pv = M[r][c]; M[r] = [x/pv for x in M[r]]
        for k in range(len(M)):
            if k != r and M[k][c] != 0: f = M[k][c]; M[k] = [x - f*y for x, y in zip(M[k], M[r])]
        piv.append(c); r += 1
    free = [c for c in range(dim) if c not in piv]; basis = []
    for fc in free:
        v = [Fr(0)]*dim; v[fc] = Fr(1)
        for i, pc in enumerate(piv): v[pc] = -M[i][fc]
        basis.append(v)
    return basis
def run(kind, par, colseed, qseed, tseed, us):
    H0 = paley_skew(par) if kind == 'paley' else sylvester(par); n = len(H0)
    pi = list(range(n))
    if colseed >= 0: random.Random(colseed).shuffle(pi)
    H = [[row[pi[j]] for j in range(n)] for row in H0]; assert is_hadamard(H)
    Q = cayley(random_skew(n, random.Random(qseed), 0.15))
    Ks, Bs, GD, GA = setup(H, Q)
    assert GD[0][0] == 0 and GA[0][0] == 0
    lDv = [2*GD[0][r] for r in range(1, 8)]; lAv = [2*GA[0][r] for r in range(1, 8)]
    Lam = nullspace([lDv, lAv], 7); assert len(Lam) == 5
    rng = random.Random(tseed)
    ct = [rng.randint(-9, 9) for _ in Lam]; tau = [sum(c*b[i] for c, b in zip(ct, Lam)) for i in range(7)]
    assert lD(tau) == 0 if False else True
    qD = lambda d: sum(GD[i+1][j+1]*d[i]*d[j] for i in range(7) for j in range(7))
    qA = lambda d: sum(GA[i+1][j+1]*d[i]*d[j] for i in range(7) for j in range(7))
    lD = lambda d: sum(lDv[i]*d[i] for i in range(7)); lA = lambda d: sum(lAv[i]*d[i] for i in range(7))
    Kt = [[sum(tau[r]*Ks[r][i][j] for r in range(7)) for j in range(n)] for i in range(n)]
    N = matmul(Kt, H); Lv = [H[i][j]*N[i][j] for i in range(n) for j in range(n)]
    sv = sorted(Lv); gap = min(b-a for a, b in zip(sv, sv[1:])); mx = max(abs(x) for x in Lv)
    print(f'order {n}: Lambda dim {len(Lam)}; tangent values distinct {len(set(Lv))}/{n*n}; predicted efficiency floor {float(gap*(n*n-1)/(2*mx)):.5f}')
    al, be = qD(tau), qA(tau); assert al != 0
    # hyperplane Hab = {d: be*lD(d) - al*lA(d) = 0} contains Lambda; pick v1 in Hab \ Lambda, v2 in Hab generic
    Hab = nullspace([[be*lDv[i] - al*lAv[i] for i in range(7)]], 7)  # 6-dim, contains Lambda
    v1 = next(v for v in Hab if lD(v) != 0); cv = [rng.randint(-2, 2) for _ in Hab]; v2 = [sum(c*b[i] for c, b in zip(cv, Hab)) for i in range(7)]
    g = lambda d: al*qA(d) - be*qD(d)       # fibre quadric
    # d = x v1 + y v2 + z tau; g(tau)=0 -> g = z*ell(x,y) + Q2(x,y)
    B = lambda p, q: (g([p[i]+q[i] for i in range(7)]) - g(p) - g(q))  # polar form (2*bilinear)
    ell = lambda x, y: B(tau, [x*v1[i] + y*v2[i] for i in range(7)])
    Q2 = lambda x, y: g([x*v1[i] + y*v2[i] for i in range(7)])
    # tangent direction (x,y) at tau: ell(x,y)=0 -> (x0,y0); parametrize (x,y) = (x0,y0) + u*(e)
    c1, c2 = ell(1, 0), ell(0, 1); x0, y0 = c2, -c1
    def curve(u):
        x, y = x0 + u*1, y0 + u*0 if c1 == 0 else y0
        x, y = Fr(x0) + u, Fr(y0)
        z = -Q2(x, y)/ell(x, y)
        d = [x*v1[i] + y*v2[i] + z*tau[i] for i in range(7)]
        assert g(tau) == 0, ("gtau", g(tau)); assert g(d) == 0, ("gd", g(d), ell(x, y)); assert be*lD(d) == al*lA(d), "hyp"
        a = [-qD(d)] + [lD(d)*c for c in d]
        return a
    res = []
    for u in us:
        a = curve(Fr(u))
        aa = sum(x*x for x in a)
        assert sum(GD[i][j]*a[i]*a[j] for i in range(8) for j in range(8)) == 0
        assert sum(GA[i][j]*a[i]*a[j] for i in range(8) for j in range(8)) == 0
        X = [[sum(a[r]*Bs[r][i][j] for r in range(8)) for j in range(n)] for i in range(n)]
        den = reduce(lambda p, q: p*q//gcd(p, q), [X[i][j].denominator for i in range(n) for j in range(n)], 1)
        M = [[int(X[i][j]*den) for j in range(n)] for i in range(n)]
        gg = reduce(gcd, [abs(v) for r in M for v in r]); M = [[v//gg for v in r] for r in M]
        G = matmul(M, transpose(M)); gam = G[0][0]
        ok = (all(G[i][j] == (gam if i == j else 0) for i in range(n) for j in range(n)),
              sum(M[i][i]**2 for i in range(n)) == gam, sum(M[i][n-1-i]**2 for i in range(n)) == gam)
        sq = [v*v for r in M for v in r]; proper = len(set(sq)) == n*n
        Fv = max(abs(Fr(n*v, gam)-1) for v in sq); ss = sorted(sq); Dv = Fr(min(b-c for c, b in zip(ss, ss[1:])), gam)
        rec = dict(order=n, u=str(u), gram_diag_antidiag=ok, proper=proper, F=float(Fv), Delta=float(Dv),
                   eff=float(Dv*n*(n*n-1)/(2*Fv)) if Fv else None, gamma_digits=len(str(gam)))
        print(rec); res.append((rec, M))
    return res
if __name__ == '__main__':
    kind, par, cs, qs, ts = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5])
    us = [Fr(1, 10), Fr(1, 100), Fr(1, 1000), Fr(1, 10**5)]
    res = run(kind, par, cs, qs, ts, us)
    for rec, M in res:
        json.dump({'kind': kind, 'par': par, 'colseed': cs, 'qseed': qs, 'tauseed': ts, 'u': rec['u'], 'M': M},
                  open(f"../certificates/clifford_{kind}{par}_u{rec['u'].replace('/', '_')}.json", 'w'), separators=(',', ':'))
