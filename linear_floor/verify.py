#!/usr/bin/env python3
"""Independent exact check of the diagonal correction, its first jet and a rational sample."""

import argparse
import ast
from dataclasses import dataclass
from fractions import Fraction
from math import gcd, lcm
import json
from pathlib import Path


def require(condition, message):
    if not condition:
        raise ValueError(message)


@dataclass(frozen=True, eq=False)
class Dual:
    """A rational v + d ε modulo ε²; all field divisions have a nonzero constant part."""

    v: Fraction
    d: Fraction

    @staticmethod
    def lift(x):
        return x if isinstance(x, Dual) else Dual(Fraction(x), Fraction(0))

    def __eq__(self, other):
        b = Dual.lift(other)
        return (self.v, self.d) == (b.v, b.d)

    def __neg__(self):
        return Dual(-self.v, -self.d)

    def __add__(self, other):
        b = Dual.lift(other)
        return Dual(self.v+b.v, self.d+b.d)

    __radd__ = __add__

    def __sub__(self, other):
        return self + -Dual.lift(other)

    def __rsub__(self, other):
        return -self + other

    def __mul__(self, other):
        b = Dual.lift(other)
        return Dual(self.v*b.v, self.v*b.d+self.d*b.v)

    __rmul__ = __mul__

    def __truediv__(self, other):
        b = Dual.lift(other)
        c = Fraction(self.v, b.v)
        return Dual(c, (self.d-c*b.d)/b.v)

    def __rtruediv__(self, other):
        return Dual.lift(other) / self


def transpose(a):
    return list(map(list, zip(*a, strict=True)))


def dot(a, b):
    return sum(x*y for x, y in zip(a, b, strict=True) if x != 0 and y != 0)


def product(a, b):
    bt = transpose(b)
    return [[dot(row, col) for col in bt] for row in a]


def scalar_identity(n, gamma):
    return [[gamma if i == j else 0 for j in range(n)] for i in range(n)]


def assert_gram(a, gamma, label):
    goal = scalar_identity(len(a), gamma)
    require(product(a, transpose(a)) == goal, f"{label}: row Gram")
    require(product(transpose(a), a) == goal, f"{label}: column Gram")


def add_scaled(a, scalar, b):
    return [[x+scalar*y for x, y in zip(row, other, strict=True)]
            for row, other in zip(a, b, strict=True)]


def diagonal_products(a, b):
    n = len(a)
    return tuple(sum(a[i][j]*b[i][j] for i, j in enumerate(diagonal))
                 for diagonal in (range(n), reversed(range(n))))


def pair_order(pairs, n):
    require(len(pairs) == n//2 and all(len(pair) == 2 for pair in pairs), "Pair shape")
    order = [a for a, _ in pairs] + [b for _, b in reversed(pairs)]
    require(sorted(order) == list(range(n)), "Pair list fails to partition the indices")
    return order


def flat_data(c):
    n = c["order"]
    require(n in (12,20), "Expected order 12 or 20")
    p = n - 1
    rows, cols = (pair_order(c[key],n) for key in ("row_pairs", "column_pairs"))
    def paley(i,j):
        if i == 0 or i == j:
            return 1
        if j == 0:
            return -1
        return 1 if pow((j-i)%p, (p-1)//2, p) == 1 else -1
    h = [[paley(i,j) for j in cols] for i in rows]
    assert_gram(h, n, "permuted Paley")
    m = n//2
    adj = c["matched_blocks"]
    require(sorted([r[t] for r in adj for t in ("p","q")]) == list(range(m)), "Matching of row blocks")
    v = [[h[i][j]*h[i][n-1-j] for j in range(m)] for i in range(m)]
    for i in range(m):
        for j in range(m):
            require(h[i][j]*h[n-1-i][n-1-j] == h[n-1-i][j]*h[i][n-1-j], "Non-rank-one tile")
    for r in adj:
        i,j = r["p"],r["q"]
        require(all(v[i][k] == -v[j][k] for k in (i,j)), "Incompatible tile column signs")
    cyclic = list(zip(c["vertices"], c["vertices"][1:] + c["vertices"][:1]))
    orient = [h[i][n-1-i]*h[n-1-i][i] for i in range(m)]
    require(len(cyclic) == m and c["row_frequencies"] == [d+e for d,e in cyclic], "Row frequency")
    require(c["column_frequencies"] == [s*(e-d) for s,(d,e) in zip(orient,cyclic,strict=True)],
            "Oriented column frequency")
    return h, orient


def unit_arc(z):
    denominator = 1+z*z
    return (1-z*z)/denominator, 2*z/denominator


def multiply_units(u, v):
    c,s = u
    d,r = v
    return c*d - s*r, c*r + s*d


def rotation_block(unit):
    c,s = unit
    return [[c,s],[-s,c]]


def put_block(mat, source, destination, block):
    n = len(mat)
    for i, row in zip((source,n-1-source), block, strict=True):
        for j, value in zip((destination,n-1-destination), row, strict=True):
            mat[i][j] = value


def matrices_at(c, h, orient, t):
    n = c["order"]
    m = n//2
    units = [unit_arc(d*t) for d in c["vertices"]]
    L,R,K = ([[0]*n for _ in range(n)] for _ in range(3))
    for i, u in enumerate(units):
        w = units[(i+1)%m]
        put_block(L, i, i, rotation_block(multiply_units(u,w)))
        cosine,sine = multiply_units(w,(u[0],-u[1]))
        put_block(R, i, i, rotation_block((cosine,orient[i]*sine)))
    quarters = [(1,0),(0,1),(-1,0),(0,-1)]
    for r in c["matched_blocks"]:
        p,q = r["p"],r["q"]
        u = multiply_units(unit_arc(r["frequency"]*t),quarters[r["quarter_turns"]%4])
        o = rotation_block(u)
        put_block(K,p,q,o)
        put_block(K,q,p,[[-v for v in row] for row in transpose(o)])
    z = product(product(L,h),transpose(R))
    x = product(K,z)
    xm,xa = diagonal_products(x,x)
    bm,ba = diagonal_products(x,z)
    require(ba == -bm and bm != 0, "Diagonal cross identity or corrective denominator")
    require(xm+xa == 2*n, "Total diagonal energy of X")
    require(diagonal_products(z,z) == (n,n), "Magic diagonal identities of Z")
    require(all(K[i][j] == -K[j][i] for i in range(n) for j in range(n)), "K skew")
    assert_gram(K, 1, "matching operator")
    assert_gram(z,n,"Z")
    assert_gram(x,n,"X")
    cross = product(x,transpose(z))
    require(all(cross[i][j] == -cross[j][i] for i in range(n) for j in range(n)), "Cross Gram identity")
    lam = -(xm-n)/(2*bm)
    y = add_scaled(x,lam,z)
    g = n*(1+lam*lam)
    assert_gram(y,g,"corrected Y")
    require(diagonal_products(y,y) == (g,g), "Corrected magic diagonals")
    return x, y, bm, xm-n, lam


def leading_constants(raw):
    ordered = sorted(v for row in raw for v in row)
    n = len(raw)
    require(len(set(ordered)) == n*n, "Tied corrected slope")
    k = n*n-1
    gap = min(v-u for u,v in zip(ordered,ordered[1:]))
    flat = max(map(abs,ordered))
    return {"slope_gap_raw":gap, "flatness_leading":flat, "normalized_gap_leading":gap/n,
            "delta_over_F":gap/(n*flat), "span_efficiency":k*gap/(ordered[-1]-ordered[0]),
            "prescribed_epsilon_over_abs_t":flat+1,"prescribed_efficiency":k*gap/(2*(flat+1)),
            "centered_efficiency":k*gap/(2*flat)}


def exact(x):
    return Fraction(x)


def verify(c, t):
    # Read the two original matchings as literal data, without running the supplied code.
    source = Path(__file__).resolve().parents[1] / "sources/chatgpt/hadamard_euler_paired_cycles.py"
    syntax = ast.parse(source.read_bytes())
    pairings = next(ast.literal_eval(node.value) for node in syntax.body
                    if isinstance(node, ast.Assign) and any(
                        isinstance(name, ast.Name) and name.id == "PAIRINGS" for name in node.targets))
    n = c["order"]
    original_rows, original_columns = pairings[n]
    order = c["supplied_column_permutation"]
    require(sorted(order) == list(range(n//2)), "Supplied column permutation")
    require([list(pair) for pair in original_rows] == c["row_pairs"] and
            [list(original_columns[k]) for k in order] == c["column_pairs"],
            "Candidate pairings disagree with original source and stated permutation")
    h, orient = flat_data(c)
    x, y, b, defect, lam = matrices_at(c,h,orient,Dual(Fraction(0),Fraction(1)))
    require(Dual.lift(b).v == exact(c["B0"]) != 0, "Incorrect B0")
    require(defect == 0 and lam == 0, "The diagonal correction has a constant or linear term")
    require(all(Dual.lift(v).v in (-1,1) for row in x for v in row), "X(0) is not flat")
    require(x == y, "X and Y disagree to first order")
    raw = [[Dual.lift(v*v).d for v in row] for row in y]
    expected_slopes = [[exact(v) for v in row] for row in c["slopes"]]
    require(raw == expected_slopes, "Derived raw energy slopes do not match the candidate")
    constants = leading_constants(raw)
    for key,value in constants.items():
        if key == "centered_efficiency" and key not in c["asymptotic"]:
            continue
        require(exact(c["asymptotic"][key]) == value, f"Incorrect asymptotic constant {key}")
    _, sample, sample_B, _, parameter = matrices_at(c,h,orient,t)
    gamma = len(sample)*(1+parameter*parameter)
    energies = sorted(v*v/gamma for row in sample for v in row)
    require(energies[0] > 0 and len(set(energies)) == len(sample)**2, "Improper rational sample")
    F = max(abs(len(sample)*s-1) for s in energies)
    delta = min(b-a for a,b in zip(energies,energies[1:]))
    recorded = c["sample"]
    if t == exact(recorded["t"]):
        eps = constants["prescribed_epsilon_over_abs_t"] * abs(t)
        require(F < eps, "Sample violates the prescribed strict flatness window")
        d = lcm(*(v.denominator for row in sample for v in row))
        cleared = [[int(v*d) for v in row] for row in sample]
        content = gcd(*(v for row in cleared for v in row))
        primitive = [[v//content for v in row] for row in cleared]
        primitive_scalar = gamma*d*d/(content*content)
        require(primitive_scalar.denominator == 1, "Noninteger primitive scalar")
        require(primitive == [[int(v) for v in row] for row in recorded["primitive_matrix"]],
                "Incorrect primitive integer sample")
        assert_gram(primitive, primitive_scalar, "primitive matrix")
        require(diagonal_products(primitive,primitive) == (primitive_scalar,primitive_scalar),
                "Primitive diagonal identities")
        fields = {"epsilon": eps, "B": sample_B, "correction": parameter, "rational_gram": gamma,
                  "clearing_denominator": d, "content": content, "primitive_gram": primitive_scalar,
                  "flatness": F, "normalized_gap": delta,
                  "span_efficiency": (n*n-1)*delta/(energies[-1]-energies[0]),
                  "prescribed_efficiency": n*(n*n-1)*delta/(2*eps)}
        for key,value in fields.items():
            require(exact(recorded[key]) == value, f"Incorrect sample certificate field {key}")
    print(f"order={n} B0={b.v} B'(0)={b.d} D(0)=D'(0)=0 unique_slopes={len(energies)}")
    for key,value in constants.items():
        print(f"  {key}={value}")
    print(f"  t={t} rational_sample: both Grams, both diagonals, all entries nonzero, all squares distinct")
    if t == exact(recorded["t"]):
        print("  primitive integer witness and all recorded rational sample fields verified")
    return F,delta


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("certificates", nargs="*", type=Path)
    p.add_argument("--sample", type=Fraction, default=Fraction(1,10**7))
    args = p.parse_args()
    folder = Path(__file__).resolve().parent
    for path in args.certificates or [folder/"order12.json", folder/"order20.json"]:
        verify(json.loads(path.read_text()),args.sample)


if __name__ == "__main__":
    main()
