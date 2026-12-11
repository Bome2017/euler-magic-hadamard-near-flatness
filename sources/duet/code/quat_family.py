"""Stage C mechanism at order n = 4m: a Hurwitz-Radon (quaternionic) linear family through a Hadamard H.
X(a) = (a0 I + a1 K1 + a2 K2 + a3 K3) H, K_r = Q L_r Q^T with L_r = left multiplication by i,j,k on H^m and
Q a rational orthogonal (Cayley) matrix. Then X(a)X(a)^T = n|a|^2 I identically.
Euler conditions: qD(a) = sum_i X_ii^2 - n|a|^2 = 0, qA(a) = sum_i X_{i,n-1-i}^2 - n|a|^2 = 0: two quadrics in P^3
through e0 = [1:0:0:0] (X = H). Exact Fractions throughout."""
from fractions import Fraction as Fr
import random
from hadlib import *

def quat_left(m):
    # left multiplication by i, j, k on R^4 basis (1,i,j,k), block-diagonal over m blocks
    Li = [[0,-1,0,0],[1,0,0,0],[0,0,0,-1],[0,0,1,0]]
    Lj = [[0,0,-1,0],[0,0,0,1],[1,0,0,0],[0,-1,0,0]]
    Lk = [[0,0,0,-1],[0,0,-1,0],[0,1,0,0],[1,0,0,0]]
    out = []
    for B in (Li, Lj, Lk):
        n = 4*m; M = [[0]*n for _ in range(n)]
        for b in range(m):
            for r in range(4):
                for c in range(4): M[4*b+r][4*b+c] = B[r][c]
        out.append(M)
    return out

def inv_frac(A):
    n = len(A); M = [[Fr(x) for x in r] + [Fr(int(i == j)) for j in range(n)] for i, r in enumerate(A)]
    for c in range(n):
        p = next(k for k in range(c, n) if M[k][c] != 0); M[c], M[p] = M[p], M[c]
        pv = M[c][c]; M[c] = [x / pv for x in M[c]]
        for k in range(n):
            if k != c and M[k][c] != 0:
                f = M[k][c]; M[k] = [x - f*y for x, y in zip(M[k], M[c])]
    return [r[n:] for r in M]

def cayley(S):
    n = len(S); I = [[int(i == j) for j in range(n)] for i in range(n)]
    A = [[I[i][j] - S[i][j] for j in range(n)] for i in range(n)]
    B = [[I[i][j] + S[i][j] for j in range(n)] for i in range(n)]
    return matmul(A, inv_frac(B))

def random_skew(n, rng, density=0.3, vals=(-1, 1)):
    S = [[0]*n for _ in range(n)]
    for i in range(n):
        for j in range(i+1, n):
            if rng.random() < density:
                v = rng.choice(vals); S[i][j] = v; S[j][i] = -v
    return S

def family(H, Q):
    n = len(H); m = n // 4
    Ls = quat_left(m); QT = transpose(Q)
    Ks = [matmul(matmul(Q, L), QT) for L in Ls]
    I = [[Fr(int(i == j)) for j in range(n)] for i in range(n)]
    Bs = [matmul(I, H)] + [matmul(K, H) for K in Ks]   # X(a) = sum a_r Bs[r]
    return Ks, Bs

def quad_forms(Bs, n):
    """Return symmetric 4x4 Gram-type matrices GD, GA with qD(a)=a^T GD a etc."""
    s = lambda i: n-1-i
    R = len(Bs)
    GD = [[sum(Bs[r][i][i]*Bs[t][i][i] for i in range(n)) - (n if r == t else 0) for t in range(R)] for r in range(R)]
    GA = [[sum(Bs[r][i][s(i)]*Bs[t][i][s(i)] for i in range(n)) - (n if r == t else 0) for t in range(R)] for r in range(R)]
    return GD, GA

def check_family(H, Q):
    n = len(H)
    Ks, Bs = family(H, Q)
    for K in Ks:  # skew, K^2 = -I
        assert all(K[i][j] == -K[j][i] for i in range(n) for j in range(n))
        K2 = matmul(K, K); assert all(K2[i][j] == (-1 if i == j else 0) for i in range(n) for j in range(n))
    for r in range(3):
        for t in range(r+1, 3):
            A = matmul(Ks[r], Ks[t]); B = matmul(Ks[t], Ks[r])
            assert all(A[i][j] + B[i][j] == 0 for i in range(n) for j in range(n))
    return Ks, Bs
