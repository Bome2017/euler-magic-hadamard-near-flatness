"""Verify the paired Paley-12 family via exact Gaussian Laurent polynomials.

Run python3 -B constructions/independent.py from any working directory.
Only the Python standard library and the displayed row/column pairings are used.
"""

from collections import Counter
from fractions import Fraction as F
from itertools import combinations
from math import lcm
import json

ROW_PAIRS = ((0,1),(2,3),(4,5),(6,11),(7,10),(8,9))
COLUMN_PAIRS = ((0,9),(1,5),(2,4),(3,7),(6,10),(8,11))
ENDPOINTS = (1,5,8,7,2,9)
N = 12


def add(*polynomials):
    total = {}
    for polynomial in polynomials:
        for degree, (a,b) in polynomial.items():
            u,v = total.get(degree,(0,0))
            total[degree] = (u+a,v+b)
    return {d:c for d,c in total.items() if c != (0,0)}


def scale(polynomial, k):
    return {d:(k*a,k*b) for d,(a,b) in polynomial.items() if k}


def multiply(p,q):
    return add(*({j+k:(a*c-b*d,a*d+b*c)} for j,(a,b) in p.items() for k,(c,d) in q.items()))


def double_rotation(k):
    cosine = {k:(1,0), -k:(1,0)}
    sine = {k:(0,-1), -k:(0,1)}
    return [[cosine,sine],[scale(sine,-1),cosine]]


def order(pairs):
    return [i for i,j in pairs] + [j for i,j in pairs[::-1]]


def flat_matrix():
    residues = {x*x % 11 for x in range(1,11)}
    h = [[1]*12] + [[-1]+[1 if i==j or (j-i)%11 in residues else -1 for j in range(11)] for i in range(11)]
    rp,cp = order(ROW_PAIRS),order(COLUMN_PAIRS)
    assert sorted(rp) == sorted(cp) == list(range(N))
    h = [[h[i][j] for j in cp] for i in rp]
    assert all(sum(x*y for x,y in zip(h[i],h[j])) == N*(i==j) for i in range(N) for j in range(N))
    return h


def four_times_energy(a,b):
    """Explicit 4(1+sin(2a theta))(1+sin(2b theta)) in u=exp(2i theta)."""
    return multiply({0:(2,0),a:(0,-1),-a:(0,1)}, {0:(2,0),b:(0,-1),-b:(0,1)})


def family():
    h = flat_matrix()
    left,right = [],[]
    for p,v in enumerate(ENDPOINTS):
        w = ENDPOINTS[(p+1)%6]
        left.append(v+w)
        right.append((w-v)*h[11-p][p]*h[p][11-p])
    assert len(set(map(abs,left+right)))==12 and all(left+right)
    # Flatten the rational matrix as (4 M)(w), w=exp(i theta), built from actual rotations.
    four_m = [[None]*N for _ in range(N)]
    energies, signed = {}, {}
    for p,a in enumerate(left):
        for q,b in enumerate(right):
            rows,cols=(p,11-p),(q,11-q)
            block = [[h[i][j] for j in cols] for i in rows]
            assert block[0][0]*block[1][1] == block[1][0]*block[0][1]
            L,R = double_rotation(a),double_rotation(b)
            for e,i in enumerate(rows):
                for f,j in enumerate(cols):
                    poly = add(*(scale(multiply(L[e][k],R[f][l]),block[k][l])
                                 for k in range(2) for l in range(2)))
                    four_m[i][j] = poly
                    sq = multiply(poly,poly)
                    assert all(k%2==0 and x%4==0 and y%4==0 for k,(x,y) in sq.items())
                    energy = {k//2:(x//4,y//4) for k,(x,y) in sq.items()}
                    x = (-1)**e * a * block[0][0]*block[1][0]
                    y = (-1)**f * b * block[0][0]*block[0][1]
                    assert energy == four_times_energy(x,y)
                    energies[i,j], signed[i,j] = energy,(x,y)
    return four_m,energies,signed,left,right


def identities(four_m,energies):
    for i in range(N):
        for j in range(N):
            gram = add(*(multiply(four_m[i][k],four_m[j][k]) for k in range(N)))
            assert gram == ({0:(16*N,0)} if i==j else {})
    for perm in (lambda i:i,lambda i:11-i):
        assert add(*(energies[i,perm(i)] for i in range(N))) == {0:(4*N,0)}


def leading_checks(energies,signed):
    counts=Counter()
    near_zero=Counter()
    smallest={}
    assert len(set(signed.values()))==N*N
    assert all(polynomial[max(polynomial)] in ((1,0),(-1,0)) for polynomial in energies.values())
    for ij,kl in combinations(energies,2):
        d = add(energies[ij],scale(energies[kl],-1))
        assert d and max(d)>0
        c = d[max(d)]
        assert c in ((1,0),(-1,0),(2,0),(-2,0),(0,2),(0,-2),(0,4),(0,-4))
        counts[str(c)]+=1
        x,y=signed[ij]; v,w=signed[kl]
        linear=4*(x+y-v-w);quadratic=16*(x*y-v*w)
        assert linear or quadratic
        degree,coefficient=(1,abs(linear)) if linear else (2,abs(quadratic))
        near_zero[degree]+=1
        smallest[degree]=min(coefficient,smallest.get(degree,coefficient))
    return dict(counts),dict(near_zero),smallest


def at(four_m, t):
    """Evaluate Laurent coefficients at w=(1+i t)/(1-i t), via exact rational pairs."""
    u,v=(1-t*t)/(1+t*t), 2*t/(1+t*t)
    powers={0:(F(1),F(0))}
    largest=max(abs(k) for row in four_m for pol in row for k in pol)
    for k in range(1,largest+1):
        a,b=powers[k-1]
        powers[k]=(a*u-b*v,a*v+b*u)
        powers[-k]=(powers[k][0],-powers[k][1])
    def evaluate(poly):
        real=imag=F(0)
        for k,(a,b) in poly.items():
            c,d=powers[k]
            real+=a*c-b*d
            imag+=a*d+b*c
        assert imag==0
        return real/4
    return [[evaluate(pol) for pol in row] for row in four_m]


def sample(four_m,t):
    m=at(four_m,t)
    entries=sorted(v*v for row in m for v in row)
    assert len(set(entries))==144 and entries[0]>0
    assert all(sum(x*y for x,y in zip(m[i],m[j]))==12*(i==j) for i in range(12) for j in range(12))
    assert sum(m[i][i]**2 for i in range(12))==sum(m[i][11-i]**2 for i in range(12))==12
    return dict(parameter=str(t), common_denominator=str(lcm(*(v.denominator for row in m for v in row))),
                distinct_entry_squares=len(set(entries)), minimum_squared_gap=str(min(y-x for x,y in zip(entries,entries[1:]))),
                maximum_deviation_from_one=str(max(1-entries[0],entries[-1]-1)))


def certificate():
    four_m,energy,signed,left,right=family()
    identities(four_m,energy)
    lead,order_at_zero,smallest=leading_checks(energy,signed)
    for t in map(F,(-1,0,1)):
        assert {v*v for row in at(four_m,t) for v in row}=={1}
    return dict(rotation_frequencies=dict(left=left,right=right),
                gram_diagonal=12,first_magic_sum=12,second_magic_sum=12,rank_one_tiles=36,
                leading_coefficients_of_pairwise_differences=lead,
                orders_of_vanishing_pairwise_at_zero=order_at_zero,
                smallest_absolute_leading_t_coefficients=smallest,
                rational_exception_list=[-1,0,1], nonvanishing_at_rational_parameters=True,
                samples=[sample(four_m,F(1,2)),sample(four_m,F(1,1000))])


if __name__ == '__main__':
    print(json.dumps(certificate(),indent=2,sort_keys=True))
