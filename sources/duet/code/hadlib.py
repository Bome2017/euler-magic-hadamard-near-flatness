"""Shared exact helpers for the Hadamard-Euler program. Integers/Fractions only."""
from fractions import Fraction as Fr
import itertools

def legendre(a, p):
    a %= p
    if a == 0: return 0
    return 1 if pow(a, (p - 1) // 2, p) == 1 else -1

def paley_skew(q):
    """Paley I skew-Hadamard H = I + S of order q+1, q prime = 3 mod 4. Index 0 = infinity, 1+x = x in GF(q)."""
    assert q % 4 == 3
    n = q + 1
    S = [[0]*n for _ in range(n)]
    for x in range(q):
        S[0][1+x] = 1; S[1+x][0] = -1
        for y in range(q):
            if x != y: S[1+x][1+y] = legendre(y - x, q)
    H = [[S[i][j] + (1 if i == j else 0) for j in range(n)] for i in range(n)]
    return H

def sylvester(k):
    H = [[1]]
    for _ in range(k):
        H = [r + r for r in H] + [r + [-v for v in r] for r in H]
    return H

def matmul(A, B):
    return [[sum(A[i][k]*B[k][j] for k in range(len(B))) for j in range(len(B[0]))] for i in range(len(A))]

def transpose(A): return [list(r) for r in zip(*A)]

def is_hadamard(H):
    n = len(H); G = matmul(H, transpose(H))
    return all(G[i][j] == (n if i == j else 0) for i in range(n) for j in range(n))

def pairs(n): return [(i, m) for i in range(n) for m in range(i+1, n)]

def phi(H, i, j, idx):
    """Linear functional K -> H_ij (KH)_ij on so(n), coordinates k_{im}=K_{im}, i<m."""
    n = len(H); v = [0]*len(idx)
    for m in range(n):
        if m == i: continue
        c = H[i][j]*H[m][j]
        if i < m: v[idx[(i, m)]] += c
        else: v[idx[(m, i)]] -= c
    return v

def rank_frac(rows):
    M = [[Fr(x) for x in r] for r in rows]
    r = 0; ncol = len(M[0]) if M else 0
    for c in range(ncol):
        piv = next((k for k in range(r, len(M)) if M[k][c] != 0), None)
        if piv is None: continue
        M[r], M[piv] = M[piv], M[r]
        for k in range(len(M)):
            if k != r and M[k][c] != 0:
                f = M[k][c] / M[r][c]
                M[k] = [a - f*b for a, b in zip(M[k], M[r])]
        r += 1
    return r
