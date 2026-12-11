#!/usr/bin/env python3
"""Compact exact finite-field certificates for Hadamard--Euler genus-one models.

Reconstructs Duet's Paley/quaternion models from their stored integer skew seeds.
If a certificate directory is supplied, validates against genus1_q*_seed*.json
and compares the cubic and tau modulo p. Otherwise uses the documented Python
Random seeds and validates the independently reproduced modular coordinates.

The program certifies sufficient nonvanishing conditions, not a full Lean proof.
For p odd: invertible Cayley denominator and squarefree degree-four determinant
pencil give a smooth complete intersection of two quadrics over F_p. Projection
from the rational flat point gives the smooth plane cubic; q_D(O) != 0 certifies
its inverse chart at O. Distinct reduced slopes imply distinct rational slopes.
All first twelve multiples of tau being nonidentity, with good reduction,
exclude rational torsion by Mazur's theorem. A nontorsion real point generates
a dense cyclic subgroup after taking twice the point in the identity component.

Usage: python3 -B hadamard_euler_genus_one_modular.py [CERTIFICATE_DIRECTORY]
No dependencies beyond Python 3.10+.
"""
from itertools import permutations
from math import isqrt
from pathlib import Path
import json
import random
import sys

CASES = [
    # (Paley prime, RNG seed, reduction prime, q_D(O), O, tau)
    (43, 0, 10000019, 4850439, (1,2932615,9709106), (1,4587964,6464933)),
    (59, 0, 10000103, 9039410, (1,8523544,3196481), (1,1451305,6237651)),
    (67, 0, 10000141, 8560762, (1,4914675,3776318), (1,6248307,6321449)),
]
QUAT = (
    ((0,-1,0,0),(1,0,0,0),(0,0,0,-1),(0,0,1,0)),
    ((0,0,-1,0),(0,0,0,1),(1,0,0,0),(0,-1,0,0)),
    ((0,0,0,-1),(0,0,-1,0),(0,1,0,0),(1,0,0,0)),
)

def require(ok, label):
    if not ok:
        raise ValueError(label)


def isprime(p):
    return p > 1 and all(p % k for k in range(2,isqrt(p)+1))


def skew_seed(n, seed):
    rng = random.Random(seed)
    S = [[0]*n for _ in range(n)]
    for i in range(n):
        for j in range(i+1,n):
            if rng.random() < 0.3:
                S[i][j] = rng.choice((-1,1))
                S[j][i] = -S[i][j]
    return S


def verify(q, seed, p, expected_qD, expected_O, expected_tau, directory=None):
    require(isprime(q) and q % 4 == 3 and isprime(p) and p > 2, 'prime inputs')
    n = q+1
    S = skew_seed(n, seed)
    stored = None
    if directory is not None:
        stored = json.loads((directory/f'genus1_q{q}_seed{seed}.json').read_text())
        require(stored['S'] == S, 'stored seed disagrees with regenerated input')
    require(all(S[i][j] == -S[j][i] for i in range(n) for j in range(n)), 'seed skew')
    def dot(a,b): return sum(x*y for x,y in zip(a,b)) % p
    def tr(A): return list(zip(*A))
    def mul(A,B):
        BT=tr(B)
        return [[dot(r,c) for c in BT] for r in A]
    def inv(a):
        require(a % p != 0, 'zero denominator')
        return pow(a,-1,p)
    def cross(a,b):
        return [(a[1]*b[2]-a[2]*b[1])%p,(a[2]*b[0]-a[0]*b[2])%p,(a[0]*b[1]-a[1]*b[0])%p]
    def norm(a):
        a=[x%p for x in a]
        z=next((x for x in a if x),0)
        require(z!=0,'zero projective vector')
        return tuple(x*inv(z)%p for x in a)
    I=[[int(i==j) for j in range(n)] for i in range(n)]
    U=[[(x+S[i][j])%p for j,x in enumerate(r)]+r[:] for i,r in enumerate(I)]
    for j in range(n):
        k=next((i for i in range(j,n) if U[i][j]),None)
        require(k is not None, 'singular Cayley denominator')
        U[k],U[j]=U[j],U[k]
        z=inv(U[j][j]); U[j]=[x*z%p for x in U[j]]
        for k in range(n):
            if k!=j and U[k][j]:
                z=U[k][j]
                U[k]=[(a-z*b)%p for a,b in zip(U[k],U[j])]
    Q=mul([[(x-S[i][j])%p for j,x in enumerate(r)] for i,r in enumerate(I)],[r[n:] for r in U])
    require(mul(Q,tr(Q))==I,'Q orthogonal modulo p')
    residues={i*i%q for i in range(1,q)}
    H=[[1 if i==0 or i==j else -1 if j==0 else 1 if (j-i)%q in residues else -1 for j in range(n)] for i in range(n)]
    # Exact (integer) Hadamard check, not merely a modular test.
    require(all(sum(H[i][k]*H[j][k] for k in range(n))==(n if i==j else 0) for i in range(n) for j in range(n)),'Hadamard Gram')
    B=[H]
    for R in QUAT:
        L=[[R[i%4][j%4] if i//4==j//4 else 0 for j in range(n)] for i in range(n)]
        B.append(mul(mul(mul(Q,L),tr(Q)),H))
    D,A=([[(sum(B[i][k][n-1-k if rev else k]*B[j][k][n-1-k if rev else k] for k in range(n))-(n if i==j else 0))%p for j in range(4)] for i in range(4)] for rev in (False,True))
    O=norm(cross(D[0][1:],A[0][1:]))
    qD=dot(O,[dot(r[1:],O) for r in D[1:]])
    require(qD==expected_qD!=0 and O==expected_O, 'flat-point chart')
    slopes=[H[i][j]*dot(O,[R[i][j] for R in B[1:]])%p for i in range(n) for j in range(n)]
    require(len(set(slopes))==n*n,'reduced slopes collide')
    # Compute det(xD-A) in F_p[x].
    poly=[0]*5
    for perm in permutations(range(4)):
        sign=(-1)**sum(perm[i]>perm[j] for i in range(4) for j in range(i+1,4))
        a=[sign]
        for i,j in enumerate(perm):
            b=[0]*(len(a)+1)
            for k,v in enumerate(a):
                b[k]=(b[k]-A[i][j]*v)%p
                b[k+1]=(b[k+1]+D[i][j]*v)%p
            a=b
        poly=[(x+y)%p for x,y in zip(poly,a)]
    def trim(a):
        a=[x%p for x in a]
        while a and not a[-1]: a.pop()
        return a
    def rem(a,b):
        a=trim(a); z=inv(b[-1])
        while a and len(a)>=len(b):
            h=a[-1]*z%p; shift=len(a)-len(b)
            for i,v in enumerate(b): a[i+shift]=(a[i+shift]-h*v)%p
            a=trim(a)
        return a
    f=trim(poly); g=trim([(i+1)*v for i,v in enumerate(poly[1:])])
    require(len(f)==5,'degree-four determinant pencil')
    while g: f,g=g,rem(f,g)
    require(len(f)==1,'squarefree determinant pencil')
    cubic={}
    for i in range(3):
        for j in range(3):
            for k in range(3):
                e=[0]*3; e[i]+=1; e[j]+=1; e[k]+=1; e=tuple(e)
                cubic[e]=(cubic.get(e,0)+2*(D[i+1][j+1]*A[0][k+1]-A[i+1][j+1]*D[0][k+1]))%p
    def evaluate(x): return sum(c*x[0]**e[0]*x[1]**e[1]*x[2]**e[2] for e,c in cubic.items())%p
    def gradient(x):
        return [sum(c*e[i]*__import__('math').prod(x[j]**(e[j]-int(i==j)) for j in range(3)) for e,c in cubic.items() if e[i])%p for i in range(3)]
    def third(P,Q):
        P,Q=norm(P),norm(Q)
        require(evaluate(P)==evaluate(Q)==0,'point off cubic')
        if P!=Q:
            u=evaluate([a+b for a,b in zip(P,Q)]); v=evaluate([a-b for a,b in zip(P,Q)])
            R=[-(u+v)*a+(u-v)*b for a,b in zip(P,Q)]
        else:
            g=gradient(P); T=None
            for e in ((1,0,0),(0,1,0),(0,0,1)):
                t=cross(g,e)
                if any(t) and norm(t)!=P: T=t; break
            require(T is not None,'tangent direction')
            u=evaluate([a+b for a,b in zip(P,T)]); v=evaluate([a-b for a,b in zip(P,T)])
            R=[(u-v)*a-(u+v)*b for a,b in zip(P,T)]
        R=norm(R); require(evaluate(R)==0,'third intersection off cubic')
        return R
    tau=third(O,O)
    require(tau==expected_tau,'tau mismatch')
    if stored is not None:
        import ast
        archived={ast.literal_eval(k):int(v)%p for k,v in stored['cubic'].items()}
        e=next(k for k,v in archived.items() if v)
        require(cubic[e]!=0 and all(archived[k]*cubic[e]%p==v*archived[e]%p for k,v in cubic.items()),'archived cubic mismatch')
        require(norm([int(v) for v in stored['tau']])==tau,'archived tau mismatch')
    P=tau
    for k in range(1,13):
        require(P!=O, f'{k} tau is identity')
        if k<12: P=third(O,third(P,tau))
    print(f'n={n}, p={p}: exact Hadamard; invertible Cayley chart; squarefree quartic; qD(O)={qD}; {len(set(slopes))}/{n*n} distinct slopes; all first 12 multiples of tau nonidentity')
    print(f'  O={O}; tau={tau}; det pencil coefficients (ascending)={poly}')

if __name__=='__main__':
    directory=Path(sys.argv[1]) if len(sys.argv)>1 else None
    for case in CASES: verify(*case,directory=directory)
    print('PASS: all three compact modular certificates')
