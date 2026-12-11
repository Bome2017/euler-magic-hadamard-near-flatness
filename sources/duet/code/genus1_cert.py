"""Genus-1 route (rho(n) = 4): certify the hypotheses of the asymptotic linear-floor theorem (notes/05).
For Paley skew H of order n = q+1 (n = 4 mod 8) and Q = Cayley(random skew, seed):
 (1) E = {qD = qA = 0} in P^3 is smooth: binary quartic det(x GD - y GA) is squarefree of degree 4 (or the point at
     infinity handled), exact via sympy;
 (2) qD(O) != 0, so the inverse projection is defined and continuous at O, sending O to e0 (X = H);
 (3) first-order separation: the n^2 values L_ij = H_ij (K_w H)_ij, w = tangent at e0, are distinct (exact);
 (4) tau = O*O has infinite order in E(Q) with origin O: k tau != O for k = 1..12 (Mazur), exact group law.
Usage: python3 genus1_cert.py q seed [density]"""
import sys, random, json
sys.set_int_max_str_digits(0)
from fractions import Fraction as Fr
import sympy as sp
from hadlib import *; from quat_family import *; from cubic import *
q, seed = int(sys.argv[1]), int(sys.argv[2]); dens = float(sys.argv[3]) if len(sys.argv) > 3 else 0.3
H = paley_skew(q); n = q + 1
rng = random.Random(seed); S = random_skew(n, rng, dens); Q = cayley(S)
Ks, Bs = check_family(H, Q); GD, GA = quad_forms(Bs, n)
x, y = sp.symbols('x y')
M = sp.Matrix(4, 4, lambda i, j: x*sp.Rational(GD[i][j].numerator, GD[i][j].denominator) - y*sp.Rational(GA[i][j].numerator, GA[i][j].denominator))
quart = sp.Poly(sp.expand(M.det()), x, y)
qx = sp.Poly(quart.as_expr().subs(y, 1), x)
smooth = sp.degree(qx) >= 3 and sp.discriminant(qx) != 0 and (sp.degree(qx) == 4 or qx.LC() != 0)
res = {'q': q, 'n': n, 'seed': seed, 'density': dens, 'smooth': bool(smooth), 'quartic_deg_x': int(sp.degree(qx))}
w = cross(GD[0][1:], GA[0][1:]); O = norm(w)
res['qD_O'] = str(sum(GD[i+1][j+1]*O[i]*O[j] for i in range(3) for j in range(3)))
Kw = [[sum(Fr(w[r])*Ks[r][i][j] for r in range(3)) for j in range(n)] for i in range(n)]
N = matmul(Kw, H); L = [H[i][j]*N[i][j] for i in range(n) for j in range(n)]
srt = sorted(L); gap = min(b - a for a, b in zip(srt, srt[1:])); mx = max(abs(v) for v in L)
res['first_order_distinct'] = len(set(L)); res['tangent_eff'] = float(gap*(n*n-1)/(2*mx)) if gap else 0.0
f = cubic_from_forms(GD, GA)
tau = third(f, O, O); res['O_flex'] = (tau == O)
cur = tau; tors = (tau == O); digits = [max(len(str(abs(c))) for c in tau)]
for k in range(2, 13):
    cur = add(f, O, cur, tau); digits.append(max(len(str(abs(c))) for c in cur))
    if cur == O: tors = True; res['torsion_order'] = k; break
res['infinite_order'] = not tors; res['height_digits_k1_12'] = digits
res['hypotheses_hold'] = bool(smooth and res['qD_O'] != '0' and res['first_order_distinct'] == n*n and not tors)
print(res)
json.dump({'result': res, 'S': S, 'O': list(O), 'tau': [str(c) for c in tau], 'cubic': {str(k): str(v) for k, v in f.items()}},
          open(f'../certificates/genus1_q{q}_seed{seed}.json', 'w'))
