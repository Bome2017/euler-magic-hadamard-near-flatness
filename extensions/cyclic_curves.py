"""Exact reconstruction and comparison of fixed- and variable-endpoint paired cycles.

Python 3.10+ standard library. Run from any directory. --write regenerates
the two local JSON files. The supplied standalone checker is a separate file.
"""
import argparse
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations, product
import json
from math import comb, gcd, lcm
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT))
from constructions import paired_rotations as fixed

PAIRS = {
    12: ([(0,1),(2,3),(4,5),(6,11),(7,10),(8,9)],
         [(8,11),(3,7),(0,9),(2,4),(1,5),(6,10)]),
    20: ([(0,1),(2,5),(3,14),(4,17),(6,12),(7,16),(8,9),(10,15),(11,13),(18,19)],
         [(13,14),(16,19),(3,11),(9,15),(0,4),(7,18),(8,10),(5,12),(2,6),(1,17)]),
}


def poly_mul(a,b):
    out=[0]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b):
            out[i+j]+=x*y
    return out


def evaluate_poly(p,t):
    value=Q(0)
    for coefficient in reversed(p):
        value=value*t+coefficient
    return value


def endpoint_trig(k):
    # cos(2 alpha_k), sin(2 alpha_k), alpha_k=2 atan(k t).
    # Real and imaginary parts of (1+i k t)^4 over (1+k^2 t^2)^2.
    return [1,0,-6*k*k,0,k**4], [0,4*k,0,-4*k**3,0], [1,0,2*k*k,0,k**4]


def angle_factor(k,l,sign,outer_sign):
    ck,sk,dk=endpoint_trig(k);cl,sl,dl=endpoint_trig(l)
    d=poly_mul(dk,dl)
    p=poly_mul(sk,cl); q=poly_mul(ck,sl)
    # 1 + outer_sign*sin(2*(alpha_k + sign*alpha_l)).
    return [u + outer_sign*(v+sign*w) for u,v,w in zip(d,p,q)],d


def coefficients(numerator,denominator,degree):
    assert denominator[0]==1
    out=[]
    for k in range(degree+1):
        out.append((numerator[k] if k<len(numerator) else 0) -
                   sum(denominator[j]*out[k-j] for j in range(1,min(k,len(denominator)-1)+1)))
    return tuple(out)


def flat(n):
    prime=n-1
    sq={x*x%prime for x in range(1,prime)}
    h=[[1 if i==0 or i==j else -1 if j==0 else 1 if (j-i)%prime in sq else -1
        for j in range(n)] for i in range(n)]
    assert all(sum(x*y for x,y in zip(h[i],h[k]))==n*(i==k) for i in range(n) for k in range(n))
    assert all(h[i][j]+h[j][i]==2*(i==j) for i in range(n) for j in range(n))
    rows,columns=PAIRS[n]
    rr,cc=fixed.reorder(rows),fixed.reorder(columns)
    assert sorted(rr)==sorted(cc)==list(range(n))
    result=[[h[i][j] for j in cc] for i in rr]
    assert all(h[i][j]*h[k][l]==h[i][l]*h[k][j] for i,k in rows for j,l in columns)
    return h,result


def variable_energies(h):
    n=len(h);m=n//2;data={}
    for p,q in product(range(m),repeat=2):
        i,k=p,n-1-p;j,l=q,n-1-q
        row_sign=h[i][j]*h[k][j]
        col_sign=h[i][j]*h[i][l]*h[q][q]*h[n-1-q][n-1-q]
        for row,e in ((i,1),(k,-1)):
            for col,f in ((j,1),(l,-1)):
                a,b=angle_factor(p+1,(p+1)%m+1,1,e*row_sign)
                c,d=angle_factor(q+1,(q+1)%m+1,-1,f*col_sign)
                data[row,col]=(poly_mul(a,c),poly_mul(b,d))
    assert len(data)==n*n
    return data


def circle(k,t):
    kt=k*t
    return (1-kt*kt)/(1+kt*kt),2*kt/(1+kt*kt)


def rotate_product(u,v,sign):
    c,s=u;d,w=v
    return c*d-sign*s*w,s*d+sign*c*w


def variable_point(h,t):
    # Direct each rank-one tile as its factored row/column signed vectors.
    n=len(h);m=n//2
    x=[[None]*n for _ in range(n)]
    for p,q in product(range(m),repeat=2):
        i,k=p,n-1-p;j,l=q,n-1-q
        u=h[i][j]*h[k][j];v=h[i][j]*h[i][l]
        a,b=rotate_product(circle(p+1,t),circle((p+1)%m+1,t),1)
        c,d=rotate_product(circle(q+1,t),circle((q+1)%m+1,t),-1)
        d*=h[q][q]*h[n-1-q][n-1-q]
        for r,w in ((i,a+u*b),(k,-b+u*a)):
            for s,z in ((j,c+v*d),(l,-d+v*c)):
                x[r][s]=h[i][j]*w*z
    return x


def slope_summary(germs):
    degree_counts=Counter(); least={}; attaining={}
    for ij,kl in combinations(germs,2):
        a,b=germs[ij],germs[kl]
        k=next((k for k in range(1,len(a)) if a[k]!=b[k]),None)
        assert k is not None,'Energy functions agree to the full coefficient bound'
        coefficient=abs(a[k]-b[k]);degree_counts[k]+=1
        if k not in least or coefficient<least[k]:
            least[k]=coefficient;attaining[k]=[ij,kl]
    k=max(least)
    slopes=[row[1] for row in germs.values()]
    return dict(pair_order_counts=dict(sorted(degree_counts.items())),minimum_gap_degree=k,
                minimum_coefficients_by_degree=least,minimum_pair_by_degree=attaining,
                maximum_order_gap_raw=least[k],slopes=[min(slopes),max(slopes)],
                distinct_slopes=len(set(slopes)),linear_ties=sum(v for d,v in degree_counts.items() if d>1))


def point_record(x,t,eps,polynomials=None):
    n=len(x);e=sorted(z*z for row in x for z in row)
    assert len(set(e))==n*n and e[0]>0
    if polynomials:
        assert all(x[i][j]**2==evaluate_poly(a,t)/evaluate_poly(b,t) for (i,j),(a,b) in polynomials.items())
    den=lcm(*(z.denominator for row in x for z in row))
    raw=[[int(z*den) for z in row] for row in x]
    content=gcd(*(z for row in raw for z in row)); prim=[[z//content for z in row] for row in raw]
    gamma=Q(n*den**2,content**2);assert gamma.denominator==1 and gcd(*(z for row in prim for z in row))==1
    for M in (prim,list(zip(*prim))):
        assert all(sum(a*b for a,b in zip(M[i],M[j]))==gamma*(i==j) for i in range(n) for j in range(n))
    assert sum(prim[i][i]**2 for i in range(n))==sum(prim[i][n-1-i]**2 for i in range(n))==gamma
    gap=min(y-x for x,y in zip(e,e[1:])); span=e[-1]-e[0];F=max(1-e[0],e[-1]-1)
    assert F<eps
    return dict(t=str(t),epsilon=str(eps),gram_rational=n,flatness=str(F),normalized_gap=str(gap/n),
                prescribed_efficiency=str((n*n-1)*gap/(2*eps)),span_efficiency=str((n*n-1)*gap/span),
                distinct_squares=n*n,nonzero_entries=n*n,clearing_denominator=str(den),content=str(content),
                primitive_gram=str(gamma),primitive_matrix=[[str(z) for z in row] for row in prim])


def effective_cubic_gap(energies, germ_summary):
    # Bound E minus its cubic Taylor polynomial by K |t|^4 on a closed interval.
    radius=Q(1,10000000)
    remainders=[]
    sized=[0,0,0,0]
    for a,b in energies.values():
        jets=coefficients(a,b,3)
        residual=poly_mul(b,jets)
        for j,z in enumerate(a):
            residual[j]-=z
        assert all(z==0 for z in residual[:4])
        remainders.append(evaluate_poly([abs(z) for z in residual[4:]],radius))
        sized=[max(r,abs(z)) for r,z in zip(sized,jets)]
    K=max(remainders)
    # Denominators are products of (1+k²t²)^2 and thus >=1 on the real line.
    minima=germ_summary['minimum_coefficients_by_degree']
    assert set(minima)=={1,2,3}
    reduced=[]
    for k in (1,2,3):
        lower=minima[k] - 2*sum(sized[d]*radius**(d-k) for d in range(k+1,4)) - 2*K*radius**(4-k)
        assert lower>0
        reduced.append(lower/radius**(3-k))
    guaranteed=min(reduced).__floor__()
    assert guaranteed>0
    return dict(radius=str(radius),fourth_order_remainder_bound=str(K),raw_gap_lower_coefficient=guaranteed)


def effective_quadratic_gap(a,b,summary):
    radius=Q(1,10000000)
    u,v=max(map(abs,a)),max(map(abs,b))
    def truncation(k):
        return Q(64*k**3+8*k,6)
    K=truncation(u)+truncation(v)+4*(u*truncation(v)+v*truncation(u))*radius
    linear,quadratic=(summary['minimum_coefficients_by_degree'][j] for j in (1,2))
    first=linear-32*u*v*radius-2*K*radius**2
    second=quadratic-2*K*radius
    guaranteed=min(first/radius,second).__floor__()
    assert guaranteed>0
    return dict(radius=str(radius),third_order_remainder_bound=str(K),raw_gap_lower_coefficient=guaranteed)


def structural_ties(m):
    groups=Counter()
    for i,j,s,t in product(range(m),range(m),(-1,1),(-1,1)):
        v=[0]*m;v[i]+=s;v[(i+1)%m]+=s;v[j]-=t;v[(j+1)%m]+=t
        groups[tuple(v)]+=1
    return dict(total_cells=4*m*m,formal_slope_count=len(groups),multiplicities=dict(Counter(groups.values())),
                forced_pair_count=sum(comb(n,2) for n in groups.values()))


def asymptotic(summary,n):
    lo,hi=summary['slopes'];A=max(-lo,hi);C=summary['maximum_order_gap_raw'];k=summary['minimum_gap_degree']
    return dict(flatness_leading=A,normalized_gap_leading=str(Q(C,n)),gap_degree=k,
                epsilon_over_abs_t=A+1,efficiency_degree=k-1,
                prescribed_efficiency_leading=str(Q((n*n-1)*C,2*(A+1))),
                span_efficiency_leading=str(Q((n*n-1)*C,hi-lo)))


def build(n):
    original,h=flat(n);m=n//2;rr,cc=PAIRS[n]
    energies=variable_energies(h)
    variable=slope_summary({ij:coefficients(a,b,32) for ij,(a,b) in energies.items()})
    var_asym=asymptotic(variable,n)
    cubic_bound=effective_cubic_gap(energies,variable)
    t=Q(1,100000)
    xs=variable_point(h,t)
    var_record=point_record(xs,t,var_asym['epsilon_over_abs_t']*t,energies)
    # Fixed cyclic angular velocities are a different rational deformation.
    vertices=[5+i*(i+1)//2 for i in range(m)] if n==20 else fixed.VERTICES
    fh,a,b,jets=fixed.paired_family(original,rr,cc,vertices)
    assert fh==h
    fixed_summary=slope_summary({ij:(1,z[2],z[3]) for ij,z in jets.items()})
    fixed_asym=asymptotic(fixed_summary,n)
    quadratic_bound=effective_quadratic_gap(a,b,fixed_summary)
    fx=fixed.evaluate(fh,a,b,t)
    fixed_record=point_record(fx,t,fixed_asym['epsilon_over_abs_t']*t)
    return dict(order=n,row_pairs=rr,column_pairs=cc,rank_one_tiles=m*m,formal_tie_profile=structural_ties(m),
                variable_endpoint=dict(endpoint_parameters=list(range(1,m+1)),jets=variable,
                                       asymptotic=var_asym,uniform_gap_bound=cubic_bound,sample=var_record),
                fixed_endpoint=dict(vertices=vertices,row_frequencies=a,column_frequencies=b,jets=fixed_summary,
                                    asymptotic=fixed_asym,uniform_gap_bound=quadratic_bound,sample=fixed_record))


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--write',action='store_true',help='write JSON certificates; default compares them')
    parser.add_argument('--compare-supplied',type=Path,help='also compare all six original samples with the supplied standalone file')
    args=parser.parse_args()
    original=None
    if args.compare_supplied:
        import importlib.util
        spec=importlib.util.spec_from_file_location('supplied_paired_cycles',args.compare_supplied)
        original=importlib.util.module_from_spec(spec)
        spec.loader.exec_module(original)
    for n in (12,20):
        result=build(n)
        assert result['formal_tie_profile']['forced_pair_count']==4*(n//2)
        if original:
            assert original.PAIRINGS[n]==PAIRS[n]
            for denominator in (1000,100000,10000000):
                t=Q(1,denominator);supplied=original.family(n,t)
                assert supplied==variable_point(flat(n)[1],t)
                if denominator==100000:
                    s=result['variable_endpoint']['sample']
                    f,d=original.metrics(supplied)
                    primitive,gram=original.primitive(supplied)
                    assert (f,d)==(Q(s['flatness']),Q(s['normalized_gap']))
                    assert (primitive,gram)==([list(map(int,row)) for row in s['primitive_matrix']],int(s['primitive_gram']))
        path=Path(__file__).with_name(f'cyclic_order{n}.json')
        data=json.dumps(result,indent=2,sort_keys=True)+'\n'
        if args.write:path.write_text(data)
        else:assert path.read_bytes()==data.encode(),f'certificate mismatch: {path.name}'
        for kind in ('variable_endpoint','fixed_endpoint'):
            p=result[kind];s=p['sample']
            print(n,kind,'gap degree',p['asymptotic']['gap_degree'],'raw coefficient',p['jets']['maximum_order_gap_raw'],
                  'F',float(Q(s['flatness'])),'Delta',float(Q(s['normalized_gap'])))
