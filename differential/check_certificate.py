#!/usr/bin/env python3
"""Independently verify the Paley-12 local differential certificate with exact arithmetic."""

import argparse
from fractions import Fraction
from itertools import combinations, permutations
import json
from pathlib import Path
import sys

ORDER = 12
DEFAULT = Path(__file__).with_name("paley12_differential.json")


class InvalidCertificate(ValueError):
    pass


def require(condition, message):
    if not condition:
        raise InvalidCertificate(message)


def vector(values, size, label):
    require(isinstance(values, list) and len(values) == size
            and all(type(x) is int for x in values), f"Invalid {label} vector")


def matrix(values, rows, columns, label):
    require(isinstance(values, list) and len(values) == rows, f"Invalid {label} dimensions")
    for row in values:
        vector(row, columns, label)


def rank_q(rows):
    """Gaussian elimination over Q; handles rectangular matrices."""
    work = [list(map(Fraction, row)) for row in rows]
    rank = 0
    for col in range(len(work[0])):
        pivot = next((r for r in range(rank, len(work)) if work[r][col]), None)
        if pivot is None:
            continue
        work[rank], work[pivot] = work[pivot], work[rank]
        for r in range(rank + 1, len(work)):
            if work[r][col]:
                factor = work[r][col] / work[rank][col]
                for k in range(col, len(work[0])):
                    work[r][k] -= work[rank][k] * factor
        rank += 1
        if rank == len(work):
            break
    return rank


def inner(u, v):
    return sum(a * b for a, b in zip(u, v, strict=True))


def check_hadamard(h):
    n = ORDER
    matrix(h, n, n, "Hadamard")
    require(all(x in (-1, 1) for row in h for x in row), "Hadamard has non-sign entries")
    for i in range(n):
        for j in range(n):
            require(inner(h[i], h[j]) == (n if i == j else 0), "Hadamard Gram identity failed")
            if i == 0 or i == j:
                expected = 1
            elif j == 0:
                expected = -1
            else:
                expected = 1 if pow(j - i, 5, 11) == 1 else -1
            require(h[i][j] == expected, "Hadamard disagrees with the indexed Paley convention")
    require(sum(h[i][i]**2 for i in range(n)) == sum(h[i][n-1-i]**2 for i in range(n)) == n,
            "Energy defect at the base point")


def interpolated_forms(h, planes):
    """Recover derivatives by exact quartic interpolation on each entire Cayley plane curve."""
    n = ORDER
    entries = [[0] * len(planes) for _ in range(n * n)]
    for col, (a, b) in enumerate(planes):
        # P(t) = ((1+t^2) C(t E_ab) H)_ij^2. Its degree is at most four.
        # The derivative at 0 is identical before/after clearing this denominator.
        weighted = [0] * (n * n)
        for t, weight in [(-2, 1), (-1, -8), (1, 8), (2, -1)]:
            numer = [[(1 + t*t) * x for x in row] for row in h]
            numer[a] = [(1-t*t)*x + 2*t*y for x, y in zip(h[a], h[b], strict=True)]
            numer[b] = [(1-t*t)*y - 2*t*x for x, y in zip(h[a], h[b], strict=True)]
            for i, row in enumerate(numer):
                for j, value in enumerate(row):
                    weighted[n*i+j] += weight * value**2
        for cell, w in enumerate(weighted):
            require(w % 12 == 0, "Nonintegral interpolated derivative")
            entries[cell][col] = w // 12
    return entries


def determinant3(rows, cols):
    """Leibniz determinant for the ordered triple of columns in the certificate."""
    value = 0
    for perm in permutations(range(3)):
        sign = (-1) ** sum(perm[a] > perm[b] for a, b in combinations(range(3), 2))
        value += sign * rows[0][cols[perm[0]]] * rows[1][cols[perm[1]]] * rows[2][cols[perm[2]]]
    return value


def check(data):
    require(data.get("schema") == "paley12-differential-v1" and data.get("order") == ORDER,
            "Unexpected schema or order")
    n = ORDER
    h = data["hadamard"]
    check_hadamard(h)
    planes = list(combinations(range(n), 2))
    nplanes = len(planes)
    require(data["generators"] == [list(p) for p in planes], "Unexpected generators")
    cells = n * n
    forms = interpolated_forms(h, planes)
    matrix(data["entry_square_jacobian"], cells, nplanes, "entry square Jacobian")
    require(data["entry_square_jacobian"] == forms, "Entry square Jacobian disagrees with interpolation")
    jac = data["energy_jacobian"]
    matrix(jac, 2, nplanes, "energy Jacobian")
    require(data["rank"] == rank_q(jac) == 2, "Energy Jacobian has deficient rank")
    diagonals = (range(n), range(n-1, -1, -1))
    expected_jac = [[sum(forms[i*n + j][col] for i, j in enumerate(diagonal)) for col in range(nplanes)]
                    for diagonal in diagonals]
    require(jac == expected_jac, "Energy Jacobian disagrees with the two diagonal sums")
    vector(data["pivot_columns"], 2, "pivot")
    p, q = data["pivot_columns"]
    require(0 <= p < q < nplanes, "Invalid pivot columns")
    minor = jac[0][p]*jac[1][q] - jac[0][q]*jac[1][p]
    require(minor and minor == data["pivot_minor"], "Incorrect pivot minor")
    require(data["free_columns"] == [k for k in range(nplanes) if k not in (p,q)], "Incorrect free columns")
    dim = nplanes - 2
    basis = data["kernel_basis_rows"]
    matrix(basis, dim, nplanes, "kernel basis")
    require(all(inner(v, row) == 0 for v in basis for row in jac), "Basis vector outside kernel")
    require(data["kernel_dimension"] == rank_q(basis) == dim, "Incomplete kernel basis")
    alpha = data["tangent_generator_coordinates"]
    vector(alpha, nplanes, "tangent")
    require(all(inner(alpha, row) == 0 for row in jac), "Tangent outside kernel")
    skew = data["tangent_skew_matrix"]
    matrix(skew, n, n, "skew")
    require(all(skew[i][j] == -skew[j][i] for i in range(n) for j in range(n)), "Matrix is not skew")
    require([skew[a][b] for a, b in planes] == alpha, "Skew matrix disagrees with generator coordinates")
    # Differentiate (I-tA) M(t) = (I+tA) H at 0, giving M'(0)=2 A H.
    tangent_values = [4*h[i][j]*sum(skew[i][k]*h[k][j] for k in range(n))
                      for i in range(n) for j in range(n)]
    require(len(set(tangent_values)) == cells, "Nonseparating tangent")
    vector(data["entry_square_derivative_vector"], cells, "directional derivatives")
    require(data["entry_square_derivative_vector"] == tangent_values,
            "Incorrect directional derivative vector")
    weights = data["tangent_basis_coordinates"]
    vector(weights, dim, "basis coordinates")
    require([inner(col, weights) for col in zip(*basis)] == alpha, "Incorrect tangent basis coordinates")
    require([inner(f, alpha) for f in forms] == tangent_values,
            "Directional values disagree with interpolated entry derivatives")
    certs = data["unordered_pair_certificates"]
    matrix(certs, cells*(cells-1)//2, 5, "pair witnesses")
    for (a, b), item in zip(combinations(range(cells), 2), certs, strict=True):
        rowa, rowb, k, det, gap = item
        require((a, b) == (rowa, rowb) and 0 <= k < nplanes, "Incorrect comparison index")
        difference = [x-y for x, y in zip(forms[a], forms[b], strict=True)]
        require(det and determinant3([*jac, difference], [p,q,k]) == det, "Invalid comparison minor")
        require(gap and tangent_values[a]-tangent_values[b] == gap, "Invalid comparison gap")
    return {"order": n, "generators": nplanes, "rank": 2, "kernel_dimension": dim,
            "entries": cells, "comparisons": len(certs),
            "minimum_raw_gap": min(abs(item[-1]) for item in certs),
            "maximum_raw_gap": max(abs(item[-1]) for item in certs)}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("certificate", nargs="?", type=Path, default=DEFAULT)
    args = parser.parse_args()
    try:
        result = check(json.loads(args.certificate.read_text(encoding="utf-8")))
    except (ValueError, KeyError, TypeError, IndexError, OSError) as error:
        print(f"FAIL: {error}", file=sys.stderr)
        return 1
    print(json.dumps(result, indent=2))
    return 0


if __name__ == "__main__":
    sys.exit(main())
