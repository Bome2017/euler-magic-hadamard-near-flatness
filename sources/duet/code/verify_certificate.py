"""Independent stdlib checker for an integer Euler magic certificate (JSON with key "M").
Checks M M^T = gamma I, both diagonal square sums = gamma, all n^2 squares distinct; reports F and Delta exactly."""
import sys, json
sys.set_int_max_str_digits(0)
from fractions import Fraction as Fr
for path in sys.argv[1:]:
    M = json.load(open(path))['M']; n = len(M)
    gam = sum(v*v for v in M[0])
    gram = all(sum(M[i][k]*M[j][k] for k in range(n)) == (gam if i == j else 0) for i in range(n) for j in range(i, n))
    dg = sum(M[i][i]**2 for i in range(n)) == gam; ad = sum(M[i][n-1-i]**2 for i in range(n)) == gam
    sq = sorted(v*v for r in M for v in r); proper = all(a < b for a, b in zip(sq, sq[1:]))
    F = max(abs(Fr(n*v, gam) - 1) for v in sq); D = Fr(min(b-a for a, b in zip(sq, sq[1:])), gam)
    print(f"{path.split('/')[-1]}: n={n} gram={gram} diag={dg} antidiag={ad} proper={proper} "
          f"F={float(F):.3e} Delta={float(D):.3e} Delta/ceiling={float(D*n*(n*n-1)/(2*F)):.3e} gamma_digits={len(str(gam))}")
