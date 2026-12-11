"""Prove the finite templates' rational-function identities by exact interpolation.

If m=n/2, P=prod_d(1+d²t²)² prod_h(1+h²t²) clears both X and Z
and has degree at most 5m. A cleared quadratic identity has degree at most
10m. Testing 10m+1 distinct integers proves its polynomial is identically zero.
The algorithm permits B=0 at test nodes. It never divides by the secant parameter.
"""
from fractions import Fraction
from math import prod
import json
from pathlib import Path

try:
    from .verify import flat_data
except ImportError:
    from verify import flat_data


def circle(k, t):
    u = k * t
    return Fraction(1 - u*u, 1 + u*u), Fraction(2*u, 1 + u*u)


def multiply(a, b):
    x, y = a
    z, w = b
    return x*z-y*w, x*w+y*z


def blocks(c, H, orient, t):
    n = len(H)
    m = n // 2
    units = [circle(k, t) for k in c['vertices']]
    left, right = [], []
    for j, u in enumerate(units):
        w = units[(j+1) % m]
        left.append(multiply(u,w))
        k,l = multiply(w,(u[0],-u[1]))
        right.append((k,orient[j]*l))
    Z = [[0]*n for _ in H]
    for i, (a,b) in enumerate(left):
        bi = n-1-i
        for j, (e,f) in enumerate(right):
            bj = n-1-j
            h = H[i][j]
            u = h*H[bi][j]
            v = h*H[i][bj]
            for row, p in ((i,a+u*b), (bi,-b+u*a)):
                Z[row][j], Z[row][bj] = h*p*(e+v*f), h*p*(-f+v*e)
    X = [[0]*n for _ in H]
    for pair in c['matched_blocks']:
        p, q = pair['p'], pair['q']
        quarter = ((1,0),(0,1),(-1,0),(0,-1))[pair['quarter_turns'] % 4]
        a,b = multiply(circle(pair['frequency'],t),quarter)
        bp,bq = n-1-p,n-1-q
        for j in range(n):
            X[p][j], X[bp][j] = a*Z[q][j]+b*Z[bq][j], -b*Z[q][j]+a*Z[bq][j]
            X[q][j], X[bq][j] = -a*Z[p][j]+b*Z[bp][j], -b*Z[p][j]-a*Z[bp][j]
    P = prod((1+(d*t)**2)**2 for d in c['vertices'])
    P *= prod(1+(r['frequency']*t)**2 for r in c['matched_blocks'])
    def clear(matrix):
        rows = []
        for row in matrix:
            scaled = [z*P for z in row]
            if any(v.denominator != 1 for v in scaled):
                raise ArithmeticError('Predicted common denominator failed')
            rows.append([v.numerator for v in scaled])
        return rows
    return clear(X), clear(Z), P


def dot(a,b):
    return sum(x*y for x,y in zip(a,b,strict=True))


def verify(c):
    H, orient = flat_data(c)
    n = len(H)
    m = n//2
    nodes = range(-5*m,5*m+1)
    for t in nodes:
        X,Z,P = blocks(c,H,orient,t)
        scalar = n*P*P
        for i in range(n):
            for j in range(i,n):
                target = scalar if i==j else 0
                if dot(X[i],X[j]) != target or dot(Z[i],Z[j]) != target:
                    raise ArithmeticError(f'Gram identity at {(n,t,i,j)}')
                if dot(X[i],Z[j])+dot(Z[i],X[j]) != 0:
                    raise ArithmeticError(f'Mixed Gram at {(n,t,i,j)}')
        def diagonals(a):
            return [a[i][i] for i in range(n)],[a[i][n-1-i] for i in range(n)]
        xm,xa = diagonals(X)
        zm,za = diagonals(Z)
        if dot(zm,zm)!=scalar or dot(za,za)!=scalar or dot(xm,xm)+dot(xa,xa)!=2*scalar:
            raise ArithmeticError(f'Diagonal norms at {(n,t)}')
        if dot(xm,zm)+dot(xa,za)!=0:
            raise ArithmeticError(f'Mixed diagonal at {(n,t)}')
    print(f'Order {n}: all base Gram, mixed Gram and diagonal polynomial identities; '
          f'degree <= {10*m}, {len(nodes)} exact interpolation nodes.')


if __name__=='__main__':
    for n in (12,20):
        path = Path(__file__).with_name(f'order{n}.json')
        verify(json.loads(path.read_text()))
