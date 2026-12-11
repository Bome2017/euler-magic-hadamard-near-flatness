"""Paired rational rotations of sign Hadamard matrices and the order-12 certificate."""
from fractions import Fraction as Q
from itertools import combinations
from functools import reduce
from math import gcd, lcm
from pathlib import Path
import argparse
import json

ROW_PAIRS = [(0,1),(2,3),(4,5),(6,11),(7,10),(8,9)]
COL_PAIRS = [(0,9),(1,5),(2,4),(3,7),(6,10),(8,11)]
VERTICES = [1,5,8,7,2,9]

def paley():
    residues = {x*x % 11 for x in range(1,11)}
    return [[1 if i == j or i == 0 else -1 if j == 0 else
             (1 if (j-i)%11 in residues else -1)
             for j in range(12)] for i in range(12)]

def reorder(pairs):
    return [i for i,_ in pairs] + [j for _,j in reversed(pairs)]

def rotation_cs(k, t):
    """Real and imaginary parts of ((1+i*t)/(1-i*t))**k."""
    if not isinstance(t,(int,Q)):
        raise ValueError("Use an integer or a Fraction for t")
    t=Q(t)
    if k<0:
        c,s=rotation_cs(-k,t)
        return c,-s
    den=1+t*t
    c,s=(1-t*t)/den,2*t/den
    a,b=Q(1),Q(0)
    while k:
        if k%2:
            a,b=a*c-b*s,a*s+b*c
        k//=2
        if k:
            c,s=c*c-s*s,2*c*s
    return a,b

def paired_family(source,row_pairs,col_pairs,vertices=None):
    """Construct the reordered flat point, two rotations and signed cell coefficients."""
    n=len(source)
    m=n//2
    if n%2 or m<3 or any(len(row)!=n for row in source):
        raise ValueError("Expected an even square matrix with at least three pairs")
    if any(type(value) not in (int, Q) or value not in (-1,1)
           for row in source for value in row):
        raise ValueError("The Hadamard entries must be exact signs")
    rows,cols=reorder(row_pairs),reorder(col_pairs)
    if sorted(rows)!=list(range(n)) or sorted(cols)!=list(range(n)):
        raise ValueError("Each pair list must partition all indices")
    H=[[int(source[i][j]) for j in cols] for i in rows]
    if not all(sum(a*b for a,b in zip(H[i],H[j]))==n*(i==j)
               for i in range(n) for j in range(n)):
        raise ValueError("Hadamard Gram identity failed")
    if vertices is None:
        vertices=[m*(m-1)]
        for step in [*range(2,2*(m-1),2),2*m-3]:
            vertices.append(vertices[-1]+step)
    if len(vertices)!=m or not all(isinstance(k,int) for k in vertices):
        raise ValueError("One integral cyclic vertex is required per pair")
    edges=list(zip(vertices,vertices[1:]+vertices[:1]))
    a=[v+w for v,w in edges]
    b=[]
    for p,(v,w) in enumerate(edges):
        b.append((w-v)*H[n-1-p][p]*H[p][n-1-p])
    if 0 in a+b or len({abs(x) for x in a+b})!=n:
        raise ValueError("The rotation frequencies must have distinct nonzero magnitudes")
    jets={}
    for p in range(m):
        for q in range(m):
            i,k=p,n-1-p
            j,l=q,n-1-q
            if H[i][j]*H[k][l]!=H[i][l]*H[k][j]:
                raise ValueError(f"Tile {(p,q)} fails the rank-one test")
            u=H[i][j]*H[k][j]
            v=H[i][j]*H[i][l]
            for row,sign1 in [(i,u),(k,-u)]:
                for col,sign2 in [(j,v),(l,-v)]:
                    x,y=sign1*a[p],sign2*b[q]
                    jets[row,col]=(x,y,4*(x+y),16*x*y)
    assert len({jet[2:] for jet in jets.values()})==n*n
    return H,a,b,jets

def evaluate(H,a,b,t):
    X=[row[:] for row in H]
    for i,k in enumerate(a):
        j=len(H)-1-i
        c,s=rotation_cs(k,t)
        X[i],X[j]=([c*x+s*y for x,y in zip(X[i],X[j])],
                   [-s*x+c*y for x,y in zip(X[i],X[j])])
    for i,k in enumerate(b):
        j=len(H)-1-i
        c,s=rotation_cs(k,t)
        for row in X:
            x,y=row[i],row[j]
            row[i],row[j]=c*x+s*y,-s*x+c*y
    return X

def measure(X,jets,t,eps):
    if type(eps) not in (int,Q) or eps<=0:
        raise ValueError("Use a positive integer or Fraction for epsilon")
    eps=Q(eps)
    n=len(X)
    for i in range(n):
        for j in range(n):
            assert sum(x*y for x,y in zip(X[i],X[j]))==n*(i==j)
            assert sum(X[k][i]*X[k][j] for k in range(n))==n*(i==j)
    assert sum(X[i][i]**2 for i in range(n))==sum(X[i][n-1-i]**2 for i in range(n))==n
    for (i,j),(x,y,_,_) in jets.items():
        assert X[i][j]**2==(1+rotation_cs(2*x,t)[1])*(1+rotation_cs(2*y,t)[1])
    squares=sorted(x*x for row in X for x in row)
    width=squares[-1]-squares[0]
    gap=min(v-u for u,v in zip(squares,squares[1:]))
    flat=max(abs(x-1) for x in squares)
    den=lcm(*(x.denominator for row in X for x in row))
    raw=[[int(x*den) for x in row] for row in X]
    content=reduce(gcd,(abs(k) for row in raw for k in row))
    primitive=[[k//content for k in row] for row in raw]
    gamma=Q(n*den**2,content**2)
    assert gamma.denominator==1 and sum(k*k for k in primitive[0])==gamma
    return dict(t=str(t),distinct_squares=len(set(squares)),nonzero_entries=sum(x!=0 for x in squares),
                flatness=str(flat),delta=str(gap/n),prescribed_epsilon=str(eps),strict_window=flat<eps,
                packing_ceiling=str(2*eps/(n*(n*n-1))),
                prescribed_efficiency=str((n*n-1)*gap/(2*eps)),
                actual_span_efficiency=str((n*n-1)*gap/width) if width else None,
                raw_squared_span=str(width),common_denominator=str(den),integer_content=str(content),
                primitive_matrix=primitive,primitive_gram=int(gamma))

def certificate():
    H,a,b,jets=paired_family(paley(),ROW_PAIRS,COL_PAIRS,VERTICES)
    pairs=list(combinations(jets,2))
    ties=[(i,j) for i,j in pairs if jets[i][2]==jets[j][2]]
    k=min(abs(jets[i][3]-jets[j][3]) for i,j in ties)
    K=lambda m: Q(64*m**3+8*m,6)
    A,B=max(a),max(map(abs,b))
    cutoff=Q(1,100000)
    bound=K(A)+K(B)+4*(A*K(B)+B*K(A))*cutoff
    assert bound<50000 and 4-32*A*B*cutoff-100000*cutoff**2>1
    assert 4*(A+B)+16*A*B*cutoff<93 and k-100000*cutoff>=31
    t=Q(1,100001)
    metrics=measure(evaluate(H,a,b,t),jets,t,93*t)
    assert metrics['distinct_squares']==metrics['nonzero_entries']==144 and metrics['strict_window']
    assert Q(metrics['delta']) >= 31*t*t/12 and Q(metrics['flatness']) < 93*t
    return dict(row_pairs=ROW_PAIRS,column_pairs=COL_PAIRS,paley_row_order=reorder(ROW_PAIRS),
                paley_column_order=reorder(COL_PAIRS),flat_point=H,vertices=VERTICES,
                row_frequencies=a,signed_column_frequencies=b,cell_jets=[list(jets[i,j]) for i in range(12) for j in range(12)],
                jet_fields=['signed_a','signed_b','linear_coefficient','quadratic_coefficient'],
                comparisons=len(pairs),distinct_linear_coefficients=len({v[2] for v in jets.values()}),
                linear_ties=len(ties),least_quadratic_gap_among_linear_ties=k,
                extreme_slopes=[min(v[2] for v in jets.values()),max(v[2] for v in jets.values())],
                max_cubic_remainder_bound=str(bound),sample=metrics)

if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--write',action='store_true',help='write the versioned certificate instead of checking it')
    args=parser.parse_args()
    data=certificate()
    output=json.dumps(data,indent=2)+'\n'
    dest=Path(__file__).with_name('order12_curve.json')
    if args.write:dest.write_text(output)
    else:assert dest.read_text()==output
    print('144 cells;',data['comparisons'],'pairs;',data['linear_ties'],'linear ties; minimum second-coefficient gap',data['least_quadratic_gap_among_linear_ties'])
    s=data['sample']
    print('t =',s['t'],'proper;', 'F =',float(Q(s['flatness'])),'delta =',float(Q(s['delta'])), '(display rounded)')
