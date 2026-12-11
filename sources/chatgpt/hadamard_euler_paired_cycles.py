#!/usr/bin/env python3
"""Exact paired-cycle rational Euler constructions at orders 12 and 20.

Standalone stdlib checker for a proof by rational plane rotations.
The parametric identities follow from the rank-one blocks and the telescoping
sine-product identity; the finite exact proper witness proves that no squared
entry comparison is identically zero as a rational function of t.
This script is not a Lean proof or a literature/priority assessment.
"""
from fractions import Fraction as Q
from math import gcd, lcm
import argparse

PAIRINGS = {
    12: (
        [(0,1),(2,3),(4,5),(6,11),(7,10),(8,9)],
        [(8,11),(3,7),(0,9),(2,4),(1,5),(6,10)],
    ),
    20: (
        [(0,1),(2,5),(3,14),(4,17),(6,12),(7,16),(8,9),(10,15),(11,13),(18,19)],
        [(13,14),(16,19),(3,11),(9,15),(0,4),(7,18),(8,10),(5,12),(2,6),(1,17)],
    ),
}

def paley(n):
    p = n-1
    residues = {i*i % p for i in range(1,p)}
    return [[1 if i==0 or i==j else -1 if j==0 else
             1 if (j-i)%p in residues else -1
             for j in range(n)] for i in range(n)]

def gram(M, gamma):
    n = len(M)
    return all(sum(M[i][k]*M[j][k] for k in range(n)) ==
               (gamma if i==j else 0) for i in range(n) for j in range(n))

def magic(M, gamma):
    n = len(M)
    return (gamma > 0 and gram(M,gamma) and
            sum(M[i][i]**2 for i in range(n)) == gamma and
            sum(M[i][n-1-i]**2 for i in range(n)) == gamma)

def verify_pairing(H, rp, cp):
    n=len(H)
    assert sorted(x for pair in rp for x in pair)==list(range(n))
    assert sorted(x for pair in cp for x in pair)==list(range(n))
    assert all(H[a][c]*H[b][d]==H[a][d]*H[b][c]
               for a,b in rp for c,d in cp)

def add(a,b):
    c,s=a; d,e=b
    return c*d-s*e,s*d+c*e

def neg(a):
    return a[0],-a[1]

def cs(x):
    return (1-x*x)/(1+x*x), 2*x/(1+x*x)

def family(n,t):
    assert n in PAIRINGS
    t=Q(t); m=n//2; rp,cp=PAIRINGS[n]; H=paley(n)
    assert gram(H,n)
    assert all(H[i][j]+H[j][i]==2*(i==j) for i in range(n) for j in range(n))
    verify_pairing(H,rp,cp)
    rows=[a for a,b in rp]+[b for a,b in rp[::-1]]
    cols=[a for a,b in cp]+[b for a,b in cp[::-1]]
    A=[[Q(H[i][j]) for j in cols] for i in rows]
    X=[r[:] for r in A]
    alpha=[cs((i+1)*t) for i in range(m)]
    for i in range(m):
        j=n-1-i; c,s=add(alpha[i],alpha[(i+1)%m])
        X[i],X[j]=[c*x+s*y for x,y in zip(X[i],X[j])],[-s*x+c*y for x,y in zip(X[i],X[j])]
    for i in range(m):
        j=n-1-i; sign=A[i][i]*A[j][j]
        c,s=add(alpha[i],neg(alpha[(i+1)%m])); s*=sign
        for r in X:
            r[i],r[j]=c*r[i]+s*r[j],-s*r[i]+c*r[j]
    assert magic(X,n)
    return X

def primitive(X):
    n=len(X); D=lcm(*(x.denominator for r in X for x in r))
    M=[[int(x*D) for x in r] for r in X]
    g=gcd(*(x for r in M for x in r))
    M=[[x//g for x in r] for r in M]
    gamma=Q(n*D*D,g*g)
    assert gamma.denominator==1 and gcd(*(x for r in M for x in r))==1
    assert magic(M,int(gamma))
    return M,int(gamma)

def metrics(X):
    n=len(X); sq=sorted(x*x for r in X for x in r)
    assert sq[0]>0 and len(set(sq))==n*n
    F=max(abs(x-1) for x in sq)
    delta=min(b-a for a,b in zip(sq,sq[1:]))/n
    return F,delta

def main():
    ap=argparse.ArgumentParser();ap.add_argument('--denominators',nargs='+',type=int,default=[1000,100000,10000000]);args=ap.parse_args()
    for n in PAIRINGS:
        X0=family(n,0); assert all(x*x==1 for r in X0 for x in r)
        for q in args.denominators:
            assert q>0
            X=family(n,Q(1,q)); F,delta=metrics(X);M,gamma=primitive(X)
            assert len({x*x for r in M for x in r})==n*n and all(x for r in M for x in r)
            m=n//2; t=Q(1,q)
            # |sin 2theta| <= 4(2m-1)|t|, |sin 2phi| <= 4(m-1)|t|.
            u=4*(2*m-1)*t;v=4*(m-1)*t
            assert F<=u+v+u*v
            print(f'n={n}, q={q}: exact checks PASS; F={float(F):.12g}; Delta={float(delta):.12g}; max digits={len(str(max(abs(x) for r in M for x in r)))}')
        # Negative control: alter one entry of the exact matrix.
        X=family(n,Q(1,1000)); X[0][0]+=1
        assert not magic(X,n)
    print('ALL CHECKS PASSED (floating values are display-only).')

if __name__=='__main__':main()
