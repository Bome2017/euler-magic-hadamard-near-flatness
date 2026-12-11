"""Build and replay the matched-block rational Euler curves at orders 12 and 20."""
import argparse
from fractions import Fraction
from itertools import combinations
import json
from math import gcd, lcm
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from extensions.cyclic_curves import PAIRS, flat, circle, rotate_product
from constructions.paired_rotations import reorder


def matching_layouts(v, active, available):
    """Assign two eligible columns to each pair of matched row blocks."""
    if not active:
        yield []
        return
    p = min(active)
    for q in sorted(active - {p}):
        good = [j for j in sorted(available) if v[p][j] == -v[q][j]]
        for c, d in combinations(good, 2):
            for rest in matching_layouts(v, active - {p, q}, available - {c, d}):
                for ordered in ((c, d), (d, c)):
                    yield [(p, q, *ordered), *rest]


def quarter(vector, o):
    x, y = vector
    return ((x, y), (y, -x), (-x, -y), (-y, x))[o % 4]


def chosen_layout(n):
    original, _ = flat(n)
    rr, cc = PAIRS[n]
    m = n // 2
    right = [[original[i][j] * original[i][l] for j, l in cc] for i, _ in rr]
    for layout in matching_layouts(right, set(range(m)), set(range(m))):
        permutation = [None] * m
        for p, q, c, d in layout:
            permutation[p], permutation[q] = c, d
        cols = [cc[j] for j in permutation]
        H = [[original[i][j] for j in reorder(cols)] for i in reorder(rr)]
        match = []
        B0 = 0
        for p, q, _, _ in layout:
            k, l = n - 1 - p, n - 1 - q
            scores = []
            for o in range(4):
                f = quarter((H[q][p], H[l][p]), o)[0] * H[p][p]
                f += quarter((H[q][k], H[l][k]), o)[1] * H[k][k]
                f -= quarter((H[p][q], H[k][q]), -o)[0] * H[q][q]
                f -= quarter((H[p][l], H[k][l]), -o)[1] * H[l][l]
                scores.append(f)
            best = max(scores)
            B0 += best
            match.append(dict(p=p, q=q, quarter_turns=scores.index(best)))
        if B0:
            return H, rr, cols, permutation, match, B0
    raise ValueError('No matching with a nonzero correcting denominator')


def rates(H, vertices):
    n = len(H)
    nxt = vertices[1:] + vertices[:1]
    a = [u + v for u, v in zip(vertices, nxt)]
    b = [(y - x) * H[i][n - 1 - i] * H[n - 1 - i][i]
         for i, (x, y) in enumerate(zip(vertices, nxt))]
    return a, b


def derivative_Z(H, a, b):
    n = len(H)
    m = n // 2
    D = []
    for i in range(n):
        k = n - 1 - i
        row = []
        for j in range(n):
            l = n - 1 - j
            left = (1 if i < m else -1) * a[min(i, k)] * H[k][j]
            right = (1 if j < m else -1) * b[min(j, l)] * H[i][l]
            row.append(2 * (left + right))
        D.append(row)
    return D


def derivative_X(H, D, groups):
    n = len(H)
    X = [[0] * n for _ in range(n)]
    Xd = [[0] * n for _ in range(n)]
    for g in groups:
        p, q, o, h = (g[k] for k in ('p', 'q', 'quarter_turns', 'frequency'))
        for target, source, turn, rate, sign in ((p, q, o, h, 1), (q, p, -o, -h, -1)):
            r, s = n - 1 - target, n - 1 - source
            for j in range(n):
                x, y = quarter((H[source][j], H[s][j]), turn)
                u, v = quarter((D[source][j], D[s][j]), turn)
                X[target][j], X[r][j] = sign * x, sign * y
                Xd[target][j], Xd[r][j] = sign * (u + 2 * rate * y), sign * (v - 2 * rate * x)
    return X, Xd


def disjoint_group_rates(a, b, groups):
    """Greedily place each matched block's signed row/column slope sums."""
    occupied = set()
    cols = sorted({v for k in b for v in (k, -k)})
    for g in groups:
        for h in range(1, 10001):
            up, uq = a[g['q']] + h, a[g['p']] - h
            candidate = [u + v for u in (up, -up, uq, -uq) for v in cols]
            if len(set(candidate)) == len(candidate) and occupied.isdisjoint(candidate):
                occupied.update(candidate)
                g['frequency'] = h
                break
        else:
            return False
    return True


def select_rates(H, match):
    m = len(H) // 2
    # Distinct edge differences 1,...,m-1 and their closing sum.
    # A common offset leaves the column velocities fixed.
    for offset in range(1, 401):
        vertices = [offset + j * (j + 1) // 2 for j in range(m)]
        a, b = rates(H, vertices)
        groups = [g.copy() for g in match]
        # Equality of two opposite row signs in a matched pair is independent
        # of h if their sum of unsigned base row velocities is a column difference.
        differences = {u - v for x in b for y in b for u in (x, -x) for v in (y, -y)}
        if any(a[g['p']] + a[g['q']] in differences for g in groups):
            continue
        if disjoint_group_rates(a, b, groups):
            return vertices, a, b, groups
    raise ValueError('Integral velocity selection failed')


def rotate_vector(v, c, s):
    x, y = v
    return c*x + s*y, -s*x + c*y


def sample_point(H, vertices, groups, t, epsilon):
    n = len(H)
    m = n // 2
    alpha = [circle(d, t) for d in vertices]
    Z = [row.copy() for row in H]
    for i in range(m):
        k = n - 1 - i
        c, s = rotate_product(alpha[i], alpha[(i + 1) % m], 1)
        for j in range(n):
            Z[i][j], Z[k][j] = rotate_vector((Z[i][j], Z[k][j]), c, s)
    for j in range(m):
        l = n - 1 - j
        c, s = rotate_product(alpha[(j + 1) % m], alpha[j], -1)
        s *= H[j][l] * H[l][j]
        for row in Z:
            row[j], row[l] = rotate_vector((row[j], row[l]), c, s)
    X = [[0] * n for _ in range(n)]
    for g in groups:
        p, q, o, h = (g[k] for k in ('p', 'q', 'quarter_turns', 'frequency'))
        c, s = circle(h, t)
        for i, j, turn, sine, sign in ((p, q, o, s, 1), (q, p, -o, -s, -1)):
            k, l = n - 1 - i, n - 1 - j
            for b in range(n):
                u, v = rotate_vector(quarter((Z[j][b], Z[l][b]), turn), c, sine)
                X[i][b], X[k][b] = sign * u, sign * v
    main = [(i, i) for i in range(n)]
    anti = [(i, n - 1 - i) for i in range(n)]

    def diag(M, N, cells):
        return sum(M[i][j] * N[i][j] for i, j in cells)

    B = diag(X, Z, main)
    d = diag(X, X, main) - n
    assert diag(X, X, anti) == n - d
    assert diag(X, Z, anti) == -B and B
    assert diag(Z, Z, main) == diag(Z, Z, anti) == n
    z = -d / (2 * B)
    Y = [[x + z * v for x, v in zip(xr, zr)] for xr, zr in zip(X, Z)]
    gamma = n * (1 + z*z)
    den = lcm(*(e.denominator for row in Y for e in row))
    content = gcd(*(int(e * den) for row in Y for e in row))
    N = [[int(e * den) // content for e in row] for row in Y]
    g = gamma * Fraction(den, content)**2
    assert g.denominator == 1 and gcd(*(e for row in N for e in row)) == 1
    for A in (N, list(zip(*N))):
        for i in range(n):
            for k in range(i + 1):
                assert sum(x*y for x, y in zip(A[i], A[k])) == (g if i == k else 0)
    assert diag(N, N, main) == diag(N, N, anti) == g
    energies = sorted(Fraction(n * e*e, g) for row in N for e in row)
    gap = min(b-a for a, b in zip(energies, energies[1:]))
    F = max(1-energies[0], energies[-1]-1)
    assert gap > 0 and energies[0] > 0 and F < epsilon
    return dict(t=str(t), epsilon=str(epsilon), B=str(B), correction=str(z),
                rational_gram=str(gamma), clearing_denominator=str(den), content=str(content),
                primitive_matrix=[[str(e) for e in row] for row in N], primitive_gram=str(g),
                flatness=str(F), normalized_gap=str(gap/n),
                span_efficiency=str((n*n-1)*gap/(energies[-1]-energies[0])),
                prescribed_efficiency=str((n*n-1)*gap/(2*epsilon)))


def uniform_window(n, vertices, groups, B0, S, gap):
    """Bound normalized energies by their tangent lines with a common remainder."""
    d = max(map(abs, vertices))
    h = max(abs(g['frequency']) for g in groups)
    # At most four endpoint angle terms and one K-angle term enter each entry.
    L = 2*(4*d + h)
    for k in range(1, 30):
        r = Fraction(1, 10**k)
        T = 4*(4*d**3 + h**3)*r
        S1, S2 = 4*L, 4*(L*L + T)
        B_lower = B0 - 8*n*S1*r
        if B_lower <= 0:
            continue
        C = S1**2 + 4*S2
        z_bound = n*C/(2*B_lower)
        K = C + 32*z_bound + 32*z_bound**2*r**2
        if 2*K*r <= 1 and (S+1)*r < 1:
            return dict(radius=str(r), B_abs_lower=str(B_lower),
                        correction_over_t_squared_bound=str(z_bound),
                        energy_remainder_over_t_squared_bound=str(K),
                        prescribed_epsilon_over_abs_t=S+1,
                        normalized_gap_lower_over_abs_t=str(Fraction(gap-1, n)),
                        prescribed_efficiency_lower=str(Fraction((n*n-1)*(gap-1), 2*(S+1))))
    raise ValueError('No interval bound found')


def certificate(n):
    H, rr, cc, permutation, match, B0 = chosen_layout(n)
    m = n // 2
    assert all(H[i][j]*H[n-1-i][n-1-j] == H[i][n-1-j]*H[n-1-i][j]
               for i in range(m) for j in range(m))
    assert all(H[g['p']][j]*H[g['p']][n-1-j] == -H[g['q']][j]*H[g['q']][n-1-j]
               for g in match for j in (g['p'], g['q']))
    vertices, a, b, groups = select_rates(H, match)
    D = derivative_Z(H, a, b)
    X, Xd = derivative_X(H, D, groups)
    assert B0 == sum(X[i][i]*H[i][i] for i in range(n)) != 0
    slopes = [[2*x*y for x, y in zip(xr, dr)] for xr, dr in zip(X, Xd)]
    assert all(abs(x) == 1 for row in X for x in row)
    assert sum(slopes[i][i] for i in range(n)) == 0
    assert sum(slopes[i][n-1-i] for i in range(n)) == 0
    ordered = sorted(s for row in slopes for s in row)
    gap = min(b-a for a,b in zip(ordered, ordered[1:]))
    assert gap > 0
    lo, hi = ordered[0], ordered[-1]
    S = max(-lo, hi)
    k = n*n-1
    efficiency = dict(slope_gap_raw=gap, flatness_leading=S,
                      normalized_gap_leading=str(Fraction(gap,n)),
                      delta_over_F=str(Fraction(gap,n*S)),
                      span_efficiency=str(Fraction(k*gap,hi-lo)),
                      prescribed_epsilon_over_abs_t=S+1,
                      prescribed_efficiency=str(Fraction(k*gap,2*(S+1))))
    window = uniform_window(n, vertices, groups, B0, S, gap)
    t = Fraction(1, 10**7)
    sample = sample_point(H, vertices, groups, t, (S+1)*t)
    return dict(order=n, row_pairs=rr, column_pairs=cc, supplied_column_permutation=permutation,
                vertices=vertices, row_frequencies=a, column_frequencies=b, matched_blocks=groups,
                B0=B0, slopes=slopes, asymptotic=efficiency, uniform_window=window, sample=sample)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--write', action='store_true', help='regenerate the JSON fixtures')
    options = parser.parse_args()
    for n in (12, 20):
        data = certificate(n)
        path = Path(__file__).with_name(f'order{n}.json')
        content = (json.dumps(data, indent=2) + '\n').encode()
        if options.write:
            path.write_bytes(content)
        else:
            assert path.read_bytes() == content, path.name + ' differs from the generated certificate'
        print(n, 'B(0)', data['B0'], 'distinct slopes', n*n, 'slope gap',
              data['asymptotic']['slope_gap_raw'], 'certified radius', data['uniform_window']['radius'],
              't =', data['sample']['t'], 'primitive integer matrix verified')


if __name__ == '__main__':
    main()
