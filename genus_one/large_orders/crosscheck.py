"""Exact archived projection, tangent data and finite-field orbit for three fixed Duet seeds."""
from ast import literal_eval
from fractions import Fraction as Q
from hashlib import sha256
from itertools import product
import json
from math import gcd, lcm
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from genus_one.reduction_101 import cross, dot, evaluate, grad, monomials, project, projected_cubic, quad, third

# Rows of the three signed permutations on one quaternion block (one-based, signed).
LEFT = ((-2, 1, -4, 3), (-3, 4, 1, -2), (-4, -3, 2, 1))
CASES = ((43, 10000019), (59, 10000103), (67, 10000141))


def matmul(a, b):
    bt = list(zip(*b))
    return [[sum(x*y for x,y in zip(row,col)) for col in bt] for row in a]


def check_quaternions():
    unit = [[int(i == j) for j in range(4)] for i in range(4)]
    gens = [[[int(abs(k) == j+1) * (1 if k>0 else -1) for j in range(4)]
             for k in perm] for perm in LEFT]
    for i, a in enumerate(gens):
        assert a == [[-x for x in row] for row in zip(*a)]
        assert matmul(a,a) == [[-x for x in row] for row in unit]
        for b in gens[:i]:
            assert matmul(a,b) == [[-x for x in row] for row in matmul(b,a)]


def cayley(s):
    n = len(s)
    assert all(len(row) == n for row in s)
    assert all(s[i][j] == -s[j][i] for i,j in product(range(n),repeat=2))
    aug = [[int(i==j)+s[i][j] for j in range(n)] + [int(i==j) for j in range(n)] for i in range(n)]
    previous = 1
    for k in range(n):
        pivot = aug[k][k]
        assert pivot
        row = aug[k]
        for i in range(n):
            if i == k:
                continue
            factor = aug[i][k]
            vals = [pivot*x-factor*y for x,y in zip(aug[i],row)]
            assert all(v % previous == 0 for v in vals)
            aug[i] = [v//previous for v in vals]
        previous = pivot
    d = aug[0][0]
    assert d and all(aug[i][j] == d*(i==j) for i,j in product(range(n),repeat=2))
    c = [[2*aug[i][n+j] - d*(i==j) for j in range(n)] for i in range(n)]
    plus = [[(i==j) + s[i][j] for j in range(n)] for i in range(n)]
    assert matmul(plus,c) == [[d*((i==j) - s[i][j]) for j in range(n)] for i in range(n)]
    assert matmul(c,zip(*c)) == [[d*d*(i==j) for j in range(n)] for i in range(n)]
    return c,d


def forms_and_slopes(q, s):
    n = q+1
    assert len(s) == n
    denmat,d = cayley(s)
    squares = {i*i % q for i in range(1,q)}
    H = [[1 if i==0 or i==j else -1 if j==0 else 1 if (j-i)%q in squares else -1
          for j in range(n)] for i in range(n)]
    hscaled = [[u*d*d for u in row] for row in H]
    b = [hscaled]
    ch = matmul(zip(*denmat),H)
    for perm in LEFT:
        lch = [[(1 if k>0 else -1)*v for v in ch[base+abs(k)-1]]
               for base in range(0,n,4) for k in perm]
        b.append(matmul(denmat,lch))
    forms = []
    for rev in (False,True):
        coords = [[m[i][n-1-i if rev else i] for i in range(n)] for m in b]
        forms.append([[dot(u,v) - n*(d**4)*(i==j) for j,v in enumerate(coords)]
                      for i,u in enumerate(coords)])
    gd,ga = forms
    w = project(cross(gd[0][1:],ga[0][1:]),Q)
    # Use a single cleared integer tangent vector for sorting and exact efficiencies.
    den = lcm(*(v.denominator for v in w))
    wi = [int(v*den) for v in w]
    scores = sorted(H[i][j]*sum(wi[k]*b[k+1][i][j] for k in range(3))
                    for i,j in product(range(n),repeat=2))
    gap = min(v-u for u,v in zip(scores,scores[1:]))
    largest = max(-scores[0],scores[-1])
    width = scores[-1]-scores[0]
    assert gap>0
    return gd, ga, d, w, Q(gap,largest), Q(gap,width)


def smooth_cubic_rank(df, p):
    mons = monomials(4)
    matrix = []
    for g in df:
        for u in monomials(2):
            row = [0]*15
            for v,c in g.items():
                row[mons.index(tuple(a+b for a,b in zip(u,v)))] += c % p
            matrix.append([x%p for x in row])
    rank = 0
    for j in range(15):
        ix = next((i for i in range(rank,len(matrix)) if matrix[i][j]),None)
        if ix is None:
            continue
        matrix[rank],matrix[ix] = matrix[ix],matrix[rank]
        inv = pow(matrix[rank][j],-1,p)
        for i in range(rank+1,len(matrix)):
            c = inv*matrix[i][j]
            matrix[i] = [(u-c*v)%p for u,v in zip(matrix[i],matrix[rank])]
        rank += 1
    return rank


def finite_orbit(f, O, tau, p):
    def norm(x):
        first = next(a for a in x if a%p)
        return tuple(v*pow(first,-1,p)%p for v in x)
    df = grad(f)
    def star(a,b):
        assert evaluate(f,a)%p == evaluate(f,b)%p == 0
        ga = [evaluate(g,a)%p for g in df]
        if a != b:
            sa = sum(v*evaluate(g,b) for v,g in zip(a,df))
            sb = -dot(ga,b)
        else:
            for axis in ((1,0,0),(0,1,0),(0,0,1)):
                b = tuple(v%p for v in cross(ga,axis))
                if any(b) and norm(b)!=a:
                    break
            else:
                raise ValueError("Missing tangent direction")
            sa = evaluate(f,b)
            sb = -sum(v*evaluate(g,b) for v,g in zip(a,df))
        result = norm([sa*u+sb*v for u,v in zip(a,b)])
        assert evaluate(f,result)%p == 0
        return result
    origin, t = norm(O),norm(tau)
    assert star(origin,origin)==t
    points = [t]
    for _ in range(11):
        points.append(star(origin,star(points[-1],t)))
    assert len(set(points))==12 and origin not in points
    return origin,points


def replay(q, prime):
    file = ROOT / f"sources/duet/certificates/genus1_q{q}_seed0.json"
    raw = file.read_bytes()
    stored = json.loads(raw)
    n,r = q+1,stored['result']
    assert (r['q'],r['n'],r['seed'],r['density']) == (q,n,0,0.3)
    gd,ga,d,w,gap_max,gap_span = forms_and_slopes(q,stored['S'])
    assert d%prime and gd[0][0]==ga[0][0]==0
    f = {literal_eval(k):int(c) for k,c in stored['cubic'].items()}
    assert gcd(*f.values()) == 1
    reconstructed = projected_cubic(gd,ga)
    assert f.keys()==reconstructed.keys()
    assert project(reconstructed.values(),Q)==project((f[e] for e in reconstructed),Q)
    origin,tau = (tuple(map(int,stored[k])) for k in ['O','tau'])
    assert w==project(origin,Q)
    assert third(f,grad(f),w,w,Q)==project(tau,Q)
    vals = [0,*origin]
    assert dot(gd[0],vals)==dot(ga[0],vals)==0
    qD = Q(quad(gd,vals),d**4)
    assert qD==Q(r['qD_O'])!=0
    # Exact inverse projection at tau; at O the chart value is [-qD(O):0:0:0].
    vt = [0,*tau]
    ld = 2*dot(gd[0],vt)
    lift = [-quad(gd,vt),*(ld*x for x in tau)]
    assert ld and quad(gd,lift)==quad(ga,lift)==0
    assert project(lift[1:],Q) == project(tau,Q)
    rank = smooth_cubic_rank(grad(f),prime)
    assert rank==15
    o,orbit = finite_orbit(f,origin,tau,prime)
    eff = (n*n-1)*gap_max/2
    assert r['first_order_distinct']==n*n and r['tangent_eff']==float(eff)
    assert r['smooth'] and r['quartic_deg_x']==4 and r['infinite_order'] and r['hypotheses_hold']
    assert not r['O_flex'] and orbit[0]!=o
    chart = qD / origin[0]**2
    chart_mod = chart.numerator*pow(chart.denominator,-1,prime)%prime
    return dict(order=n, q=q, seed=0, prime=prime, file=file.name, sha256=sha256(raw).hexdigest(),
                chart_qD_mod_prime_at_first_coordinate_one=chart_mod,
                squarefree_quartic="verified in the separate supplied checker",
                smooth_cubic_gradient_rank=rank, distinct_slopes=n*n,
                limit_Delta_over_F=str(gap_max/n),
                centered_tangent_efficiency=str(eff), span_tangent_efficiency=str((n*n-1)*gap_span),
                origin_mod_p=o, multiples_1_through_12_mod_p=orbit)


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Run with assertions enabled')
    check_quaternions()
    print(json.dumps([replay(q,p) for q,p in CASES],indent=2))
