"""Order 12 rational curve through the Paley matrix H.
Q(t) = G(t) P0, P0 a signed permutation for which O is a flex of the plane cubic (so tau_0 = O_0), G(t) a product
of rational Givens rotations, G(0) = I. X(t) := lift of tau_t = (O_t * O_t) to E_t subset P^3, X(t) = sum a_r(t) K_r(t)H.
Every step is a rational operation in t, so t -> X(t) is a rational curve; X(t) -> H (projectively) as t -> 0.
This script evaluates the curve exactly at given rational t and certifies identities, properness, F, Delta.
Usage: python3 ratcurve12.py <config json>  (P0 perm/signs, givens planes) t1 t2 ..."""
import sys, json
sys.set_int_max_str_digits(0)
from fractions import Fraction as Fr
from math import gcd
from functools import reduce
from hadlib import *; from quat_family import *; from cubic import *

H = paley_skew(11); n = 12
def givens(p, q, t):
    c = (1 - t*t)/(1 + t*t); s = 2*t/(1 + t*t)
    G = [[Fr(int(i == j)) for j in range(n)] for i in range(n)]
    G[p][p] = c; G[q][q] = c; G[p][q] = -s; G[q][p] = s
    return G
def build(cfg, t):
    perm, sg = cfg['perm'], cfg['signs']
    Q = [[Fr(sg[i]) if perm[i] == j else Fr(0) for j in range(n)] for i in range(n)]
    for (p, q, mult) in cfg['planes']:
        Q = matmul(givens(p, q, Fr(mult)*t), Q)
    return Q
def point(cfg, t, verbose=False):
    Q = build(cfg, t)
    Ks, Bs = check_family(H, Q); GD, GA = quad_forms(Bs, n)
    w = cross(GD[0][1:], GA[0][1:]); f = cubic_from_forms(GD, GA); O = norm(w)
    if t == 0:
        return dict(flex=third(f, O, O) == O, O=O, qDO=sum(GD[i+1][j+1]*O[i]*O[j] for i in range(3) for j in range(3)))
    d = third(f, O, O)
    lD = 2*sum(GD[0][r+1]*d[r] for r in range(3))
    qDd = sum(GD[i+1][j+1]*d[i]*d[j] for i in range(3) for j in range(3))
    a = [-qDd] + [lD*c for c in d]           # projective lift [-qD(d) : lD(d) d]
    X = [[sum(a[r]*Bs[r][i][j] for r in range(4)) for j in range(n)] for i in range(n)]
    den = reduce(lambda x, y: x*y//gcd(x, y), [X[i][j].denominator for i in range(n) for j in range(n)], 1)
    M = [[int(X[i][j]*den) for j in range(n)] for i in range(n)]
    g = reduce(gcd, [abs(v) for r in M for v in r]); M = [[v//g for v in r] for r in M]
    if M[0][0] * H[0][0] < 0: M = [[-v for v in r] for r in M]
    G = matmul(M, transpose(M)); gam = G[0][0]
    rec = dict(t=str(t), gram=all(G[i][j] == (gam if i == j else 0) for i in range(n) for j in range(n)),
               diag=sum(M[i][i]**2 for i in range(n)) == gam, antidiag=sum(M[i][n-1-i]**2 for i in range(n)) == gam)
    sq = [v*v for r in M for v in r]; rec['proper'] = len(set(sq)) == n*n
    Fv = max(abs(Fr(n*v, gam) - 1) for v in sq); ss = sorted(sq); Dv = Fr(min(b-c for c, b in zip(ss, ss[1:])), gam)
    rec.update(F=float(Fv), Delta=float(Dv), eff=float(Dv*n*(n*n-1)/(2*Fv)), gamma_digits=len(str(gam)),
               max_entry_digits=max(len(str(abs(v))) for r in M for v in r),
               sign_pattern_equals_H=all((M[i][j] > 0) == (H[i][j] > 0) for i in range(n) for j in range(n)))
    return rec, M
if __name__ == '__main__':
    cfg = json.load(open(sys.argv[1]))
    print('t=0:', point(cfg, Fr(0)))
    for ts in sys.argv[2:]:
        rec, M = point(cfg, Fr(ts)); print(rec)
        json.dump({'config': cfg, 't': ts, 'M': M}, open(f"../certificates/order12_ratcurve_{cfg['name']}_t{ts.replace('/', '_')}.json", 'w'), separators=(',', ':'))
