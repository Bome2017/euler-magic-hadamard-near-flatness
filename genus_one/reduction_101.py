"""Replay the two exported Duet cubics at the specified prime, using Python's standard library."""
from ast import literal_eval
from fractions import Fraction as Q
from hashlib import sha256
from itertools import permutations
import json
from math import prod
from pathlib import Path

P = 101
MODELS = Path(__file__).resolve().parents[1] / "sources/duet/certificates"


def mod(x):
    x = Q(x)
    return x.numerator * pow(x.denominator, -1, P) % P


def project(v, field):
    coords = [field(x) for x in v]
    first = next(x for x in coords if x)
    if field is Q:
        return tuple(x / first for x in coords)
    return tuple(x * pow(first, -1, P) % P for x in coords)


def dot(u, v):
    return sum(x*y for x, y in zip(u,v))


def cross(u, v):
    return tuple(u[(i+1)%3]*v[(i+2)%3] - u[(i+2)%3]*v[(i+1)%3] for i in range(3))


def evaluate(f, point):
    return sum(c * prod(x**e for x,e in zip(point, exponent)) for exponent,c in f.items())


def grad(f):
    result = []
    for i in range(3):
        form = {}
        for exponent,c in f.items():
            if exponent[i]:
                e = list(exponent)
                e[i] -= 1
                form[tuple(e)] = exponent[i]*c
        result.append(form)
    return result


def third(f, df, u, v, field):
    """Residual point on the line, or tangent line when u=v; first nonzero coordinate is 1."""
    assert field(evaluate(f,u)) == field(evaluate(f,v)) == 0
    gu = tuple(field(evaluate(d,u)) for d in df)
    if u == v:
        # Select another point on the tangent line; it need not be on the cubic.
        for unit in ((1,0,0), (0,1,0), (0,0,1)):
            direction = [field(x) for x in cross(gu,unit)]
            if any(direction) and any(field(x) for x in cross(direction,u)):
                v = direction
                break
        else:
            raise ValueError("missing tangent direction")
        # f(su+tv) = t²(s grad(f)(v).u + t f(v)).
        a = evaluate(f,v)
        b = -dot((evaluate(d,v) for d in df),u)
    else:
        # f(su+tv) = st(s grad(f)(u).v + t grad(f)(v).u).
        a = dot((evaluate(d,v) for d in df),u)
        b = -dot(gu,v)
    out = project((a*x+b*y for x,y in zip(u,v)),field)
    assert field(evaluate(f,out)) == 0
    return out


def projected_cubic(gd, ga):
    out = {}
    for i in range(3):
        for j in range(3):
            for k in range(3):
                e = tuple((i,j,k).count(a) for a in range(3))
                val = 2*(gd[1+i][1+j]*ga[0][1+k] - ga[1+i][1+j]*gd[0][1+k])
                out[e] = out.get(e,0) + val
    return out


def pencil_quartic(gd, ga):
    # Coefficients in ascending powers of x in det(x GD-GA).
    coeff = [0]*5
    for perm in permutations(range(4)):
        parity = sum(perm[i]>perm[j] for i in range(4) for j in range(i+1,4))
        row = [(-1)**parity]
        for i,j in enumerate(perm):
            dest = [0]*(len(row)+1)
            for k,c in enumerate(row):
                dest[k] -= ga[i][j]*c
                dest[k+1] += gd[i][j]*c
            row = dest
        coeff = [a+b for a,b in zip(coeff,row)]
    return [mod(c) for c in coeff]


def trimmed(poly):
    poly = [x % P for x in poly]
    while poly and poly[-1] == 0:
        poly.pop()
    return poly


def gcd_poly(a, b):
    while b:
        r = a.copy()
        while len(r) >= len(b):
            h = len(r)-len(b)
            c = r[-1] * pow(b[-1],-1,P)
            for j,x in enumerate(b):
                r[h+j] -= c*x
            r = trimmed(r)
        a,b = b,r
    return [x*pow(a[-1],-1,P)%P for x in a]


def monomials(degree):
    return [(a,b,degree-a-b) for a in range(degree+1) for b in range(degree+1-a)]


def smoothness_rank(df):
    # The three gradients times the six degree-two monomials span every
    # degree-four monomial iff the displayed 18x15 coefficient matrix has rank 15.
    basis = monomials(4)
    matrix = []
    for form in df:
        for u in monomials(2):
            row = [0]*len(basis)
            for v,c in form.items():
                e = tuple(a+b for a,b in zip(u,v))
                row[basis.index(e)] = mod(c)
            matrix.append(row)
    rank = 0
    for j in range(len(basis)):
        k = next((i for i in range(rank,len(matrix)) if matrix[i][j]), None)
        if k is None:
            continue
        matrix[rank],matrix[k] = matrix[k],matrix[rank]
        lead = pow(matrix[rank][j],-1,P)
        for i in range(rank+1,len(matrix)):
            scale = lead*matrix[i][j]
            matrix[i] = [(a-scale*b)%P for a,b in zip(matrix[i],matrix[rank])]
        rank += 1
    return rank


def quad(g, a):
    return sum(a[i]*dot(row,a) for i,row in enumerate(g))


def lift(d, gd, ga):
    p = [0,*d]
    ld = 2*dot(gd[0],p)
    a = project([-quad(gd,p), *(ld*x for x in d)],Q)
    assert quad(gd,a) == quad(ga,a) == 0
    return a


def replay(path):
    src = path.read_bytes()
    data = json.loads(src)
    gd, ga = ([[Q(x) for x in row] for row in data[k]] for k in ("GD","GA"))
    assert all(g[0][0] == 0 and g == list(map(list,zip(*g))) for g in (gd,ga))
    f = {literal_eval(k): int(v) for k,v in data["cubic_monomials"].items()}
    projected = projected_cubic(gd,ga)
    assert set(projected) == set(f)
    assert project(projected.values(),Q) == project((f[e] for e in projected),Q)
    df = grad(f)
    O = project(data["O"],Q)
    tau = project(data["tau"],Q)
    assert O == project(cross(gd[0][1:],ga[0][1:]),Q)
    assert tau == third(f,df,O,O,Q)
    assert lift(O,gd,ga) == (1,0,0,0)
    assert project(lift(tau,gd,ga)[1:],Q) == tau

    determinant = pencil_quartic(gd,ga)
    assert determinant[4] and gcd_poly(determinant,trimmed([i*x for i,x in enumerate(determinant)][1:])) == [1]
    rank = smoothness_rank(df)
    assert rank == 15
    o, t = project(data["O"],mod), project(data["tau"],mod)
    assert t == third(f,df,o,o,mod)
    orbit = [t]
    for _ in range(11):
        orbit.append(third(f,df,third(f,df,orbit[-1],t,mod),o,mod))
    assert len(set(orbit)) == 12 and o not in orbit
    return dict(model=path.name, sha256=sha256(src).hexdigest(),
                quartic_mod_101_low_to_high=determinant, quartic_derivative_gcd=[1],
                cubic_gradient_degree4_rank=rank, origin=o, tau=t,
                multiples_1_through_12=orbit, qD_at_exported_origin=str(quad(gd,[0,*data['O']])))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with Python assertions enabled")
    records = [replay(MODELS / f"genus1_model_q{q}_seed{seed}.json") for q,seed in [(11,3),(19,0)]]
    print(json.dumps(records, indent=2))
