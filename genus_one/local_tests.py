"""Exact affine-window tests for an explicitly supplied smooth genus-one model.

These calculations do not certify genus, global identities, projective boundary
points, or equality of two models. They consume rational functions on G(x,y)=0.
"""

import sympy as sp

from framework.family import flat_linear_asymptotics, measure_point


def _exact(expr):
    expr = sp.sympify(expr)
    if expr.has(sp.Float):
        raise ValueError("Supply exact rational coefficients")
    return expr


def _fraction(expr):
    return sp.fraction(sp.cancel(_exact(expr)))


def _evaluate(expr, at):
    a, b = _fraction(expr)
    num, den = a.subs(at), b.subs(at)
    if den == 0:
        raise ValueError("Rescaling or a regular local chart is required at this point")
    value = sp.cancel(num / den)
    if not value.is_Rational:
        raise ValueError("The specialization must be rational")
    return value


def affine_flat_points(G, X, x, y):
    """Exhaust rational flat points in the displayed regular affine chart.

    For each normalized flatness equation take the resultant of its numerator
    with G eliminating y. A simultaneous affine zero has x-coordinate a root
    of every nonzero resultant. Test every rational root of their gcd on the
    exact rational fiber. A shared entire component or a vertical fiber requires
    separate handling. Singular points are listed for normalization if flat.
    """
    G = _exact(G)
    X = sp.Matrix(X)
    n = X.rows
    if X.cols != n or n < 2:
        raise ValueError("Expected square matrix of order at least two")
    gram = sum(X[0, j] ** 2 for j in range(n))
    G = sp.Poly(G, y, x, domain=sp.QQ).as_expr()
    gcd = None
    for a in X:
        top, _ = _fraction(n * a**2 - gram)
        if top == 0:
            continue
        result = sp.Poly(sp.resultant(top, G, y), x, domain=sp.QQ)
        if not result.is_zero:
            gcd = result.monic() if gcd is None else gcd.gcd(result).monic()
            if gcd.degree() == 0:
                break
    if gcd is None:
        raise ValueError(
            "No nonzero elimination polynomial; examine components separately"
        )
    flat = []
    undefined = []
    for x0 in gcd.ground_roots():
        fiber = sp.Poly(G.subs(x, x0), y, domain=sp.QQ)
        if fiber.is_zero:
            raise ValueError(f"Vertical fiber at {x0}; requires a separate check")
        for y0 in fiber.ground_roots():
            at = {x: x0, y: y0}
            try:
                evaluated = X.applyfunc(lambda a: _evaluate(a, at))
            except ValueError:
                undefined.append((x0, y0))
                continue
            gg = sum(evaluated[0, j] ** 2 for j in range(n))
            if gg and all(n * a * a == gg for a in evaluated):
                result = measure_point(evaluated)
                assert result["F"] == 0
                smooth = any(sp.diff(G, v).subs(at) != 0 for v in (x, y))
                flat.append((x0, y0, bool(smooth)))
    return {
        "x_eliminant": gcd.as_expr(),
        "rational_points": flat,
        "undefined_candidates": undefined,
        "scope": "regular affine chart only",
    }


def point_jet(G, X, x, y, x0, y0, epsilon_slope=None):
    """Verify a rational flat point and its energy slopes on a smooth affine chart."""
    G = _exact(G)
    at = {x: _exact(x0), y: _exact(y0)}
    if not all(v.is_Rational for v in at.values()):
        raise ValueError("Point coordinates must be exact rationals")
    if G.subs(at) != 0:
        raise ValueError("Point is outside the curve")
    gx, gy = [sp.diff(G, v).subs(at) for v in (x, y)]
    if gy:
        name, dx, dy = x, sp.S.One, -gx / gy
    elif gx:
        name, dx, dy = y, -gy / gx, sp.S.One
    else:
        raise ValueError("Point is singular; use the normalization")
    X = sp.Matrix(X)
    xmat = X.applyfunc(lambda a: _evaluate(a, at))
    derivative = X.applyfunc(
        lambda a: _evaluate(dx * sp.diff(a, x) + dy * sp.diff(a, y), at)
    )
    result = flat_linear_asymptotics(xmat, derivative, epsilon_slope)
    result["uniformizer"] = name - at[name]
    return result
