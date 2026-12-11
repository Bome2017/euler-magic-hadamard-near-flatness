"""Compute the first correction of the local implicit-function lift at the skew Paley point."""
from fractions import Fraction
from itertools import combinations
import json
from pathlib import Path

root = Path(__file__).resolve().parents[1]
cert = json.loads((root / 'differential/paley12_differential.json').read_text())
H = cert['hadamard']
A = cert['tangent_skew_matrix']
def multiply(A, B):
    return [[sum(x*y for x,y in zip(row,col)) for col in zip(*B)] for row in A]
AH = multiply(A,H)
AAH = multiply(A,AH)
n = len(H)
def coefficient(cols):
    return 4*sum(AH[i][j]**2 + H[i][j]*AAH[i][j] for i,j in enumerate(cols))
raw = [coefficient(range(n)), coefficient(reversed(range(n)))]
indices = cert['pivot_columns']
(a,b),(c,d) = [[row[j] for j in indices] for row in cert['energy_jacobian']]
det = a*d-b*c
u = Fraction(b*raw[1]-d*raw[0],det)
v = Fraction(c*raw[0]-a*raw[1],det)
assert raw[0]+a*u+b*v == raw[1]+c*u+d*v == 0
print(json.dumps(dict(original_quadratic_defects=raw,
                      correcting_generators=[cert['generators'][j] for j in indices],
                      correcting_t_squared_coefficients=[str(u),str(v)],
                      new_defect_coefficients_through_degree_two=[[0,0,0],[0,0,0]]),indent=2))
