#!/usr/bin/env python3
"""Generate the exact first-derivative certificate at the skew Paley matrix of order 12."""

import argparse
from itertools import combinations, count
import json
from math import gcd
from pathlib import Path

N = 12
DEFAULT = Path(__file__).with_name("paley12_differential.json")


def paley_matrix():
    squares = {i * i % 11 for i in range(1, 11)}
    return [
        [
            1 if i == j or i == 0
            else -1 if j == 0
            else 1 if (j - i) % 11 in squares
            else -1
            for j in range(N)
        ]
        for i in range(N)
    ]


def dot(x, y):
    return sum(a * b for a, b in zip(x, y, strict=True))


def minor(jac, i, j):
    return jac[0][i] * jac[1][j] - jac[0][j] * jac[1][i]


def first_available(forbidden):
    if 0 not in forbidden:
        return 0
    for k in count(1):
        if k not in forbidden:
            return k
        if -k not in forbidden:
            return -k


def generate():
    h = paley_matrix()
    planes = list(combinations(range(N), 2))
    cells = [(i, j) for i in range(N) for j in range(N)]
    forms = []
    for i, j in cells:
        row = []
        for a, b in planes:
            dh = h[b][j] if i == a else -h[a][j] if i == b else 0
            row.append(4 * h[i][j] * dh)
        forms.append(row)
    jac = [
        [sum(forms[i * N + (N - 1 - i if reverse else i)][k] for i in range(N))
         for k in range(len(planes))]
        for reverse in (False, True)
    ]
    p, q = next((i, j) for i, j in combinations(range(len(planes)), 2) if minor(jac, i, j))
    determinant = minor(jac, p, q)
    free = [i for i in range(len(planes)) if i not in (p, q)]
    basis = []
    for k in free:
        vector = [0] * len(planes)
        vector[p] = minor(jac, q, k)
        vector[q] = minor(jac, k, p)
        vector[k] = determinant
        divisor = gcd(*vector)
        sign = 1 if determinant > 0 else -1
        basis.append([sign * x // divisor for x in vector])
    restricted = [[dot(f, v) for v in basis] for f in forms]
    groups = [[] for _ in basis]
    certificates = []
    for a, b in combinations(range(len(cells)), 2):
        k = next((k for k in reversed(range(len(free))) if restricted[a][k] != restricted[b][k]), None)
        if k is None:
            raise ValueError(f"Comparison {a}, {b} vanishes on the tangent kernel")
        groups[k].append((a, b))
        col = free[k]
        # Determinant of [J_0; J_1; F_a-F_b] in columns [p,q,col].
        det3 = sum((forms[a][i] - forms[b][i]) * cofactor
                   for i, cofactor in ((p, minor(jac, q, col)),
                                       (q, minor(jac, col, p)), (col, determinant)))
        certificates.append([a, b, col, det3])
    weights = []
    deriv = [0] * len(cells)
    for k, group in enumerate(groups):
        forbidden = set()
        for a, b in group:
            slope = restricted[a][k] - restricted[b][k]
            intercept = deriv[a] - deriv[b]
            if intercept % slope == 0:
                forbidden.add(-intercept // slope)
        w = first_available(forbidden)
        weights.append(w)
        deriv = [d + w * v[k] for d, v in zip(deriv, restricted, strict=True)]
    tangent = [dot(column, weights) for column in zip(*basis)]
    skew = [[0] * N for _ in range(N)]
    for (a, b), x in zip(planes, tangent, strict=True):
        skew[a][b], skew[b][a] = x, -x
    for c in certificates:
        c.append(deriv[c[0]] - deriv[c[1]])
    assert all(v[3] and v[4] for v in certificates)
    assert len(set(deriv)) == N * N
    return {
        "schema": "paley12-differential-v1", "order": N,
        "coordinate_convention": "H[0] is the infinity row; finite index i represents residue i-1 modulo 11. Each generator E_ab has +1 at (a,b) and -1 at (b,a).",
        "derivative_convention": "d/dt at 0 of ((I+tA)(I-tA)^(-1)H)[i,j]^2; divide all squared-entry and energy derivatives by 12 for H/sqrt(12).",
        "entry_index": "12*i+j; rows and columns are zero-based",
        "energy_defects": ["sum_i M[i,i]^2-12", "sum_i M[i,11-i]^2-12"],
        "hadamard": h, "generators": planes, "entry_square_jacobian": forms,
        "energy_jacobian": jac, "rank": 2, "kernel_dimension": len(basis),
        "pivot_columns": [p, q], "pivot_minor": determinant,
        "free_columns": free, "kernel_basis_rows": basis, "tangent_basis_coordinates": weights,
        "tangent_generator_coordinates": tangent, "tangent_skew_matrix": skew,
        "entry_square_derivative_vector": deriv,
        "pair_columns": ["cell_a", "cell_b", "generator_k", "minor_J0_J1_Fa_minus_Fb_at_p_q_k", "derivative_a_minus_b"],
        "unordered_pair_certificates": certificates
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", nargs="?", type=Path, default=DEFAULT)
    path = parser.parse_args().output
    cert = generate()
    # Keep each vector on its own line, including each pair's checkable minor and gap.
    fields = []
    for key, value in cert.items():
        if isinstance(value, list) and value and isinstance(value[0], (list, tuple)):
            encoded = "[\n    " + ",\n    ".join(json.dumps(row) for row in value) + "\n  ]"
        else:
            encoded = json.dumps(value)
        fields.append("  " + json.dumps(key) + ": " + encoded)
    path.write_text("{\n" + ",\n".join(fields) + "\n}\n", encoding="utf-8")


if __name__ == "__main__":
    main()
