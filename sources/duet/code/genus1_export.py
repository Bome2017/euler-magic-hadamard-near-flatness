"""Export the explicit genus-1 model for Codex/independent checking:
H, rational orthogonal Q, K_1..K_3 (K_r = Q L_r Q^T), the matrix map X(a) = (a0 I + a1 K1 + a2 K2 + a3 K3) H,
the 4x4 Gram matrices G_D, G_A of the two quadrics (E = {a^T G_D a = 0 = a^T G_A a} in P^3; homogeneous form of
sum X_ii^2 - |a|^2 n = 0 and the antidiagonal analogue), the plane cubic f (projection from e0), O, tau.
Usage: python3 genus1_export.py q seed [density]"""
import sys, random, json
sys.set_int_max_str_digits(0)
from fractions import Fraction as Fr
from hadlib import *; from quat_family import *; from cubic import *
q, seed = int(sys.argv[1]), int(sys.argv[2]); dens = float(sys.argv[3]) if len(sys.argv) > 3 else 0.3
H = paley_skew(q); n = q + 1
rng = random.Random(seed); S = random_skew(n, rng, dens); Q = cayley(S)
Ks, Bs = check_family(H, Q); GD, GA = quad_forms(Bs, n)
# sanity: e0 on E, Gram identity of the map at a random rational point
a = [Fr(3), Fr(-2), Fr(5), Fr(7)]
X = [[sum(a[r]*Bs[r][i][j] for r in range(4)) for j in range(n)] for i in range(n)]
assert all(sum(X[i][k]*X[j][k] for k in range(n)) == (n*sum(c*c for c in a) if i == j else 0) for i in range(n) for j in range(n))
qD = lambda v: sum(GD[i][j]*v[i]*v[j] for i in range(4) for j in range(4))
qA = lambda v: sum(GA[i][j]*v[i]*v[j] for i in range(4) for j in range(4))
assert qD([1, 0, 0, 0]) == 0 and qA([1, 0, 0, 0]) == 0
assert qD(a) == sum(X[i][i]**2 for i in range(n)) - n*sum(c*c for c in a)
assert qA(a) == sum(X[i][n-1-i]**2 for i in range(n)) - n*sum(c*c for c in a)
f = cubic_from_forms(GD, GA); w = cross(GD[0][1:], GA[0][1:]); O = norm(w); tau = third(f, O, O)
sF = lambda M: [[str(x) for x in r] for r in M]
json.dump({'q': q, 'n': n, 'seed': seed, 'density': dens,
  'map': 'X(a) = (a0 I + a1 K1 + a2 K2 + a3 K3) H, X X^T = n |a|^2 I; Euler conditions qD(a) = qA(a) = 0',
  'qD_def': 'qD(a) = a^T GD a = sum_i X_ii^2 - n|a|^2', 'qA_def': 'qA(a) = a^T GA a = sum_i X_{i,n-1-i}^2 - n|a|^2',
  'cubic_def': 'f(d) = qD(0,d) lA(d) - qA(0,d) lD(d), lD(d) = 2 GD[0][1:].d, lA likewise; d in P^2 = coordinates a1..a3 after projecting from e0',
  'lift_def': 'd on f -> a = [-qD(0,d) : lD(d) d] on E', 'group_origin': 'O = GD[0][1:] x GA[0][1:] (image of e0)',
  'H': H, 'S_cayley_seed_skew': S, 'Q': sF(Q), 'K': [sF(K) for K in Ks], 'GD': sF(GD), 'GA': sF(GA),
  'cubic_monomials': {str(k): str(v) for k, v in f.items()}, 'O': list(O), 'tau': [str(c) for c in tau]},
  open(f'../certificates/genus1_model_q{q}_seed{seed}.json', 'w'), indent=1)
print('exported; checks passed')
