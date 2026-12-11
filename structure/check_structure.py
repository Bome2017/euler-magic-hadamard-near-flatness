"""Exact, fixed examples of the two Hadamard diagonal gradients.

Usage from the project root: python3 structure/check_structure.py
All coefficients printed or tested omit the common Cayley factor 4.
"""

import argparse
from collections import Counter
from itertools import combinations
import json


def transpose(matrix):
    return list(zip(*matrix))


def hadamard_check(matrix):
    n = len(matrix)
    if any(len(row) != n or any(v not in (-1, 1) for v in row) for row in matrix):
        raise ValueError('expected a square sign matrix')
    for i, j in combinations(range(n), 2):
        if sum(a*b for a, b in zip(matrix[i], matrix[j])) != 0:
            raise ValueError('nonorthogonal rows')


def skew_hadamard(matrix):
    return all(matrix[i][j] + matrix[j][i] == 2*(i == j)
               for i in range(len(matrix)) for j in range(len(matrix)))


def paley(prime):
    """Prime cases q congruent to 3 modulo 4. First off-diagonal row is +1."""
    if prime % 4 != 3 or any(prime % k == 0 for k in range(2, prime)):
        raise ValueError('expected a prime congruent to 3 modulo 4')
    squares = {x*x % prime for x in range(1, prime)}
    def finite_block(i, j):
        return 1 if i == j or (j-i) % prime in squares else -1
    return [[1]*(prime+1)] + [[-1] + [finite_block(i, j) for j in range(prime)]
                              for i in range(prime)]


def sylvester(bits):
    return [[(-1)**(bin(i & j).count('1')) for j in range(1 << bits)]
            for i in range(1 << bits)]


def symmetric_square(matrix):
    h = len(matrix)
    return [[matrix[i][ell]*matrix[k][j] for k in range(h) for ell in range(h)]
            for i in range(h) for j in range(h)]


def gradients(matrix, edges):
    n = len(matrix)
    def diagonal(perm):
        return [matrix[i][perm(i)]*matrix[k][perm(i)] -
                matrix[k][perm(k)]*matrix[i][perm(k)] for i, k in edges]
    return diagonal(lambda i: i), diagonal(lambda i: n-1-i)


def rank_and_pivots(f, g, indices):
    chosen = []
    for idx in indices:
        if not chosen:
            if f[idx] or g[idx]:
                chosen.append(idx)
        else:
            a = chosen[0]
            if f[a]*g[idx] != g[a]*f[idx]:
                chosen.append(idx)
                break
    return len(chosen), chosen


def proportional_or_zero(f, g, pivot):
    return all(f[k]*g[pivot] == f[pivot]*g[k] for k in range(len(f)))


def in_span(f, g, rank, pivots, d):
    if rank == 0:
        return not any(d)
    if rank == 1:
        a = pivots[0]
        return proportional_or_zero(f if f[a] else g, d, a)
    a, b = pivots
    determinant = f[a]*g[b] - f[b]*g[a]
    alpha = d[a]*g[b] - d[b]*g[a]
    beta = f[a]*d[b] - f[b]*d[a]
    return all(d[k]*determinant == alpha*f[k] + beta*g[k] for k in range(len(f)))


def cell_gradient(matrix, edges, i, j):
    return [matrix[i][j]*matrix[q][j] if p == i else
            -matrix[i][j]*matrix[p][j] if q == i else 0 for p, q in edges]


def profile(matrix, compare=False):
    hadamard_check(matrix)
    n = len(matrix)
    edges = list(combinations(range(n), 2))
    f, g = gradients(matrix, edges)
    rank, pivots = rank_and_pivots(f, g, range(len(edges)))
    ranks = Counter()
    first_failure = None
    for i, k in edges:
        kept = (m for m, (a, b) in enumerate(edges) if i not in (a,b) and k not in (a,b))
        restricted, _ = rank_and_pivots(f, g, kept)
        ranks[restricted] += 1
        if restricted < 2 and first_failure is None:
            first_failure = [i, k]
    result = dict(order=n, skew=skew_hadamard(matrix), global_rank=rank,
                  deleted_pair_ranks=dict(sorted(ranks.items())), first_deficient_pair=first_failure)
    if compare:
        entries = [(i, j) for i in range(n) for j in range(n)]
        vectors = [cell_gradient(matrix, edges, i, j) for i, j in entries]
        zero_count = contained_count = 0
        first_contained = None
        for a, b in combinations(range(len(entries)), 2):
            d = [u-v for u, v in zip(vectors[a], vectors[b])]
            zero_count += not any(d)
            if in_span(f, g, rank, pivots, d):
                contained_count += 1
                if first_contained is None:
                    first_contained = [entries[a], entries[b]]
        result.update(cell_pairs=n*n*(n*n-1)//2, zero_comparisons=zero_count,
                      comparisons_in_constraint_span=contained_count, first_contained=first_contained)
    return result


def controls():
    results = {}
    for q in (3, 7, 11, 19):
        h = paley(q)
        result = profile(h, compare=q <= 11)
        assert result['skew'] and result['global_rank'] == 2
        if q >= 7:
            assert list(result['deleted_pair_ranks']) == [2]
            if q <= 11:
                assert result['comparisons_in_constraint_span'] == 0
        results['skew_paley_'+str(q+1)] = result

    h = paley(7)
    h[0] = [-x for x in h[0]]
    result = profile(h, compare=True)
    assert not result['skew'] and list(result['deleted_pair_ranks']) == [2]
    results['ordinary_row_signed_paley_8'] = result

    for m in (3,4):
        h = sylvester(m)
        f, g = gradients(h, list(combinations(range(1 << m),2)))
        assert any(f) and all(x == -y for x,y in zip(f,g))
        results['ordinary_sylvester_'+str(1 << m)] = profile(h, compare=m == 3)

    h = symmetric_square(sylvester(2))
    result = profile(h, compare=False)
    assert not result['skew'] and result['global_rank'] == 0
    results['ordinary_constant_diagonal_16'] = result
    h[0], h[1] = h[1], h[0]
    result = profile(h, compare=True)
    assert result['global_rank'] == 2 and result['deleted_pair_ranks'] == {0: 1, 2: 119}
    assert result['first_deficient_pair'] == [0,1] and result['comparisons_in_constraint_span'] == 0
    results['ordinary_rows_0_1_swapped_16'] = result

    h = symmetric_square(paley(11))
    hadamard_check(h)
    assert all(h[i][i] == 1 for i in range(len(h))) and h == [list(row) for row in transpose(h)]
    f, g = gradients(h, list(combinations(range(len(h)), 2)))
    assert not any(f) and any(g)
    results['ordinary_constant_diagonal_144'] = dict(order=144, symmetric=True,
        diagonal_all_one=True, global_rank=1, main_gradient_zero=True)
    assert all(row.get('zero_comparisons',0) == 0 for row in results.values())
    return results


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', help='Write results as JSON. The default is standard output.')
    path = parser.parse_args().output
    data = json.dumps(controls(), indent=2, sort_keys=True) + '\n'
    if path:
        with open(path, 'w', encoding='utf-8') as handle:
            handle.write(data)
    else:
        print(data, end='')
