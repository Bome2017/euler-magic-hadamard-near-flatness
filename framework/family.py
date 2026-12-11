"""Exact one-parameter Euler families over QQ(t); indices are zero-based."""

from collections import defaultdict
from functools import cached_property
from itertools import combinations
from math import gcd, lcm

import sympy as sp


def _rational(value):
    value = sp.sympify(value)
    if not isinstance(value, sp.Rational):
        raise ValueError(f"Expected an exact rational, got {value!r}")
    return value


def _poly(expr, t):
    expr = expr.as_expr() if isinstance(expr, sp.Poly) else sp.sympify(expr)
    if expr.has(sp.Float):
        raise ValueError("Floating-point coefficients are not accepted")
    return sp.Poly(expr, t, domain=sp.QQ)


def _fraction(expr, t):
    expr = expr.as_expr() if isinstance(expr, sp.Poly) else sp.sympify(expr)
    if expr.has(sp.Float):
        raise ValueError("Floating-point coefficients are not accepted")
    top, bottom = sp.fraction(sp.cancel(expr))
    return _poly(top, t), _poly(bottom, t)


def _box(poly, lo, hi):
    """Enclose a polynomial on [lo,hi] by Taylor terms about lo."""
    terms = poly.shift(lo).terms()
    low = high = sp.S.Zero
    width = hi - lo
    for (k,), c in terms:
        v = c * width**k
        if not k:
            low += c
            high += c
        else:
            low += min(v, 0)
            high += max(v, 0)
    return low, high


def _local_poly(poly, center, side):
    shifted = poly.shift(center)
    if side == 1:
        return shifted
    return shifted.compose(sp.Poly(-poly.gens[0], *poly.gens, domain=sp.QQ))


def _first(poly):
    """First nonzero power and coefficient, or (infinity, 0)."""
    if poly.is_zero:
        return sp.oo, sp.S.Zero
    (power,), coeff = poly.terms()[-1]
    return power, coeff


def _leading_ratio(a, b, multiplier=1):
    numerator_order, numerator = a
    denominator_order, denominator = b
    if not denominator:
        return None
    if not numerator or numerator_order > denominator_order:
        return sp.S.Zero
    if numerator_order < denominator_order:
        return sp.oo
    return multiplier * numerator / denominator


def measure_point(X, epsilon=None):
    """Check a single exact matrix, including both Gram identities and both diagonals.

    Use this entry point for products evaluated at a rational parameter before
    multiplication. Its cost is independent of the symbolic degree of a family.
    """
    m = sp.Matrix(X)
    n = m.rows
    if n < 2 or m.cols != n:
        raise ValueError("Expected a square matrix of order at least two")
    entries = list(map(_rational, m))
    denom = lcm(*(int(v.q) for v in entries))
    ints = [int(v * denom) for v in entries]
    content = gcd(*ints)
    if content == 0:
        raise ValueError("Zero matrix")
    prim = sp.Matrix(n, n, [v // content for v in ints])
    gamma = sum(prim[0, j] ** 2 for j in range(n))
    if (
        gamma == 0
        or prim * prim.T != gamma * sp.eye(n)
        or prim.T * prim != gamma * sp.eye(n)
    ):
        raise ValueError("Gram identity failed at this point")
    if any(
        sum(prim[i, j] ** 2 for i, j in enumerate(js)) != gamma
        for js in (range(n), reversed(range(n)))
    ):
        raise ValueError("Magic diagonal identity failed at this point")
    energies = sorted(v**2 / gamma for v in prim)
    width = energies[-1] - energies[0]
    gap = min(b - a for a, b in zip(energies, energies[1:]))
    flat = max(abs(n * energies[0] - 1), abs(n * energies[-1] - 1))
    k = n * n - 1
    eps = None if epsilon is None else _rational(epsilon)
    if eps is not None and eps <= 0:
        raise ValueError("The prescribed tolerance must be positive")
    return dict(
        gram=sp.Rational(content, denom) ** 2 * gamma,
        proper=bool(gap),
        nonzero=bool(energies[0]),
        F=flat,
        delta=gap,
        span=width,
        prescribed_epsilon=eps,
        in_prescribed_open_window=None if eps is None else flat < eps,
        prescribed_ratio=None if eps is None else n * k * gap / (2 * eps),
        realized_span_ratio=None if not width else k * gap / width,
        centered_ratio=None if not flat else n * k * gap / (2 * flat),
        clearing_denominator=denom,
        cleared_content=content,
        primitive=prim,
        primitive_gram=int(gamma),
    )


def flat_linear_asymptotics(X0, X1, epsilon_slope=None):
    """Exact first-order slopes at a flat, regular point, from X(0) and X'(0).

    Verifies the constant and linear identities. Any limit stated assumes an
    actual differentiable Euler family with these jets; jets alone do not give
    such an extension. Prescribed tolerance is epsilon_slope * |t| + o(|t|).
    """
    x, v = sp.Matrix(X0), sp.Matrix(X1)
    point = measure_point(x)
    if point["F"] != 0 or x.shape != v.shape:
        raise ValueError("Expected flat X0 and a derivative of the same dimensions")
    v = v.applyfunc(_rational)
    n, g = x.rows, point["gram"]
    linear = v * x.T + x * v.T
    dg = linear[0, 0]
    if linear != dg * sp.eye(n) or v.T * x + x.T * v != dg * sp.eye(n):
        raise ValueError("Linear Gram identity failed")
    if any(
        sum(2 * x[i, j] * v[i, j] for i, j in enumerate(js)) != dg
        for js in (range(n), reversed(range(n)))
    ):
        raise ValueError("Linear magic-diagonal identity failed")
    slopes = tuple((2 * a * b * g - a * a * dg) / g**2 for a, b in zip(x, v))
    ordered = sorted(slopes)
    cspan = ordered[-1] - ordered[0]
    cf = n * max(map(abs, slopes))
    cd = min(b - a for a, b in zip(ordered, ordered[1:]))
    k = n * n - 1
    result = dict(
        gram=g,
        gram_derivative=dg,
        energy_slopes=slopes,
        F_over_abs_t=cf,
        delta_over_abs_t=cd,
        span_over_abs_t=cspan,
        first_order_separation=bool(cd),
        realized_span_ratio_limit=None if not cspan else k * cd / cspan,
        centered_ratio_limit=None if not cf else n * k * cd / (2 * cf),
        conditional_on_family=True,
    )
    if epsilon_slope is not None:
        prescribed = _rational(epsilon_slope)
        if prescribed <= 0:
            raise ValueError("A positive prescribed epsilon slope is required")
        result["prescribed_ratio_limit"] = n * k * cd / (2 * prescribed)
        result["in_prescribed_open_window"] = (
            None if cf == prescribed else cf < prescribed
        )
    return result


class RationalFamily:
    """X(t) over QQ(t), optionally C(t)H with a Hadamard sign matrix H.

    A supplied denominator defines the original chart domain even if it cancels.
    Additional excluded polynomials describe chart-domain holes erased by algebraic
    simplification. An iterable of (rational) coefficient matrices is accepted
    by the from_coefficients constructor.
    """

    def __init__(self, t, X, denominator=1, hadamard=None, excluded=()):
        if not isinstance(t, sp.Symbol):
            raise ValueError("Supply one SymPy symbol")
        self.t = t
        m = sp.Matrix(X(t) if callable(X) else X)
        if m.rows != m.cols or m.rows < 2:
            raise ValueError("A square matrix of order at least two is required")
        if hadamard is not None:
            h = sp.Matrix(hadamard)
            if (
                h.shape != m.shape
                or any(x not in (-1, 1) for x in h)
                or h * h.T != h.rows * sp.eye(h.rows)
            ):
                raise ValueError("H must be a Hadamard sign matrix of the same order")
            m = m * h
        self.n = m.rows
        chart = _poly(denominator, t)
        extra = tuple(_poly(q, t) for q in excluded)
        if chart.is_zero or any(q.is_zero for q in extra):
            raise ValueError("A domain restriction vanishes identically")
        self.chart = (chart, *extra)
        fractions = [_fraction(v / chart.as_expr(), t) for v in m]
        common = chart.one
        for _, d in fractions:
            common = common.lcm(d)
        self.den = common
        self.a = tuple(p * common.exquo(d) for p, d in fractions)
        self.zero = chart.zero

    @classmethod
    def from_coefficients(cls, t, matrices, **kwargs):
        """Construct from [M0, M1, ...] in ascending power order."""
        matrices = [sp.Matrix(a) for a in matrices]
        if not matrices or len({a.shape for a in matrices}) != 1:
            raise ValueError(
                "Expected a nonempty list of equal-shape coefficient matrices"
            )
        X = sp.zeros(*matrices[0].shape)
        for a in reversed(matrices):
            X = X * t + a
        return cls(t, X, **kwargs)

    @classmethod
    def from_cayley(cls, t, A, hadamard, **kwargs):
        """Use C(t)=(I−tA)⁻¹(I+tA) for an exact constant rational skew matrix."""
        from sympy.polys.matrices import DomainMatrix

        a = sp.Matrix(A).applyfunc(_rational)
        if a.rows != a.cols or a != -a.T:
            raise ValueError("Cayley generator must be skew")
        i = sp.eye(a.rows)
        numerator, den = DomainMatrix.from_Matrix(i - t * a).inv_den()
        return cls(
            t,
            numerator.to_Matrix() * (i + t * a),
            denominator=numerator.domain.to_sympy(den),
            hadamard=hadamard,
            **kwargs,
        )

    @cached_property
    def _squares(self):
        return tuple(x * x for x in self.a)

    @cached_property
    def _scale(self):
        return sum(self._squares[: self.n], self.zero)

    def _cell(self, i):
        return divmod(i, self.n)

    def integer_polynomials(self):
        """Integer coefficient numerators A, denominator d, with joint coefficient gcd 1."""
        polys = [*self.a, self.den]
        den = lcm(*(int(c.q) for p in polys for c in p.coeffs()))
        coeffs = [int(c * den) for p in polys for c in p.coeffs()]
        content = gcd(*coeffs)
        multiplier = sp.Rational(den, content)
        return (
            sp.Matrix(self.n, self.n, [p.as_expr() * multiplier for p in self.a]),
            self.den.as_expr() * multiplier,
        )

    @cached_property
    def _identity_checks(self):
        n, a, s = self.n, self.a, self._scale
        residuals = {}
        for direction in ("row", "column"):
            for i in range(n):
                for j in range(i, n):
                    indices = (
                        (i * n + k, j * n + k)
                        if direction == "row"
                        else (k * n + i, k * n + j)
                        for k in range(n)
                    )
                    value = sum((a[u] * a[v] for u, v in indices), self.zero) - (
                        s if i == j else self.zero
                    )
                    if not value.is_zero:
                        residuals[(direction, i, j)] = value
        for name, indices in [
            ("main", (i * n + i for i in range(n))),
            ("reverse", (i * n + n - 1 - i for i in range(n))),
        ]:
            value = sum((self._squares[i] for i in indices), self.zero) - s
            if not value.is_zero:
                residuals[(name,)] = value
        pivot = next((i for i, p in enumerate(a) if not p.is_zero), None)
        witness = None
        if pivot is not None:
            p = a[pivot]
            for j, q in enumerate(a):
                cross = p * q.diff() - q * p.diff()
                if not cross.is_zero:
                    witness = (self._cell(pivot), self._cell(j), cross.as_expr())
                    break
        return residuals, witness

    def identities(self, expected_gram=None):
        """Exact polynomial identities. Residuals are after clearing the common denominator squared."""
        res, witness = self._identity_checks
        scale = sp.cancel(self._scale.as_expr() / self.den.as_expr() ** 2)
        expected_ok = None
        if expected_gram is not None:
            a, b = _fraction(expected_gram, self.t)
            expected_ok = (self._scale * b - a * self.den**2).is_zero
        return dict(
            valid=not res and not self._scale.is_zero and expected_ok is not False,
            gram=scale,
            expected_gram_matches=expected_ok,
            residuals={k: v.as_expr() for k, v in res.items()},
            projectively_nonconstant=witness is not None,
            projective_witness=witness,
        )

    def exceptions(self, domain="rational"):
        """Exact finite affine exceptional loci. Identically zero conditions are returned separately.

        Values map to sets of labels: pole, chart, zero_gram, zero_entry, collision.
        At a chart exclusion or pole, the zero/collision labels only describe the
        cleared polynomials, not a defined specialization. Rational-only mode
        returns just roots of linear factors. Real mode uses exact algebraic roots.
        """
        if domain not in ("rational", "real"):
            raise ValueError("Expected 'rational' or 'real'")
        categories = defaultdict(set)
        permanent = defaultdict(list)

        def add(poly, label, cells=()):
            if poly.is_zero:
                permanent[label].append(cells)
            elif poly.degree() > 0:
                categories[poly.monic()].add(label)

        add(self.den, "pole")
        for q in self.chart:
            add(q, "chart")
        add(self._scale, "zero_gram")
        for i, a in enumerate(self.a):
            add(a, "zero_entry", (self._cell(i),))
        for (i, a), (j, b) in combinations(enumerate(self.a), 2):
            cells = (self._cell(i), self._cell(j))
            add(a - b, "collision", cells)
            add(a + b, "collision", cells)
        # Factor each distinct condition once and isolate each distinct irreducible once.
        factors = defaultdict(set)
        for poly, labels in categories.items():
            for factor, _ in poly.factor_list()[1]:
                factors[factor.monic()].update(labels)
        values = defaultdict(set)
        for factor, labels in factors.items():
            if factor.degree() == 1:
                roots = [-factor.nth(0)]
            elif domain == "real":
                roots = factor.real_roots(radicals=False)
            else:
                continue
            for root in roots:
                values[root].update(labels)
        return dict(domain=domain, values=dict(values), identically=dict(permanent))

    def _domain_at(self, value):
        if self.den.eval(value) == 0 or any(p.eval(value) == 0 for p in self.chart):
            raise ValueError(f"Undefined chart or pole at {value}")

    def specialize(self, value, epsilon=None):
        """Exact rational specialization, primitive integer representative, spacing and efficiency."""
        x = _rational(value)
        self._domain_at(x)
        den = self.den.eval(x)
        matrix = sp.Matrix(self.n, self.n, [p.eval(x) / den for p in self.a])
        return dict(parameter=x, **measure_point(matrix, epsilon))

    def _valid_family(self):
        if self._identity_checks[0] or self._scale.is_zero:
            raise ValueError(
                "The family lacks the required Gram or diagonal identities"
            )

    def _germs(self, center, side):
        self._valid_family()
        center = _rational(center)
        if side not in (-1, 1):
            raise ValueError("side must be +1 or -1")
        self._domain_at(center)
        scale = _local_poly(self._scale, center, side)
        if scale.eval(0) <= 0:
            raise ValueError(
                "Asymptotics require a regular base point of nonzero Gram scalar"
            )
        e = [_local_poly(v, center, side) for v in self._squares]
        # Increasing lexicographic Taylor coefficients order the polynomial germs for u→0+.
        degree = max(v.degree() for v in e)
        ordered = sorted(e, key=lambda v: tuple(v.nth(k) for k in range(degree + 1)))
        gaps = [b - a for a, b in zip(ordered, ordered[1:])]
        return scale, ordered, gaps

    def asymptotics(self, center=0, side=1, epsilon=None):
        """Leading pairs (order, rational coefficient) in u=side*(t-center)→0+.

        The prescribed tolerance, if given, is a rational function of t; its ratio
        must be interpreted together with the exact local open-window test.
        """
        scale, e, gaps = self._germs(center, side)
        s0 = scale.eval(0)
        ends = [self.n * v - scale for v in (e[0], e[-1])]
        fterms = [(k, abs(c) / s0) for k, c in map(_first, ends)]
        k = min(k for k, c in fterms)
        flat = (k, max(c for j, c in fterms if j == k))
        dterms = list(map(_first, gaps))
        k = max(k for k, c in dterms)
        gap = (k, min(c / s0 for j, c in dterms if j == k))
        k, c = _first(e[-1] - e[0])
        width = (k, c / s0)
        n = self.n
        answer = dict(
            center=_rational(center),
            side=side,
            F=flat,
            delta=gap,
            span=width,
            realized_span_ratio_limit=_leading_ratio(gap, width, n * n - 1),
            centered_ratio_limit=_leading_ratio(
                gap, flat, sp.Rational(n * (n * n - 1), 2)
            ),
        )
        if epsilon is not None:
            num, den = _fraction(epsilon, self.t)
            num, den = [_local_poly(p, _rational(center), side) for p in (num, den)]
            k1, c1 = _first(num)
            k2, c2 = _first(den)
            if not c1 or c1 / c2 <= 0:
                raise ValueError(
                    "The prescribed window must be positive on the selected side"
                )
            required = [num * scale + sign * den * p for p in ends for sign in (-1, 1)]
            answer.update(
                prescribed_ratio_limit=_leading_ratio(
                    gap, (k1 - k2, c1 / c2), sp.Rational(n * (n * n - 1), 2)
                ),
                in_prescribed_open_window=all(_first(q)[1] * c2 > 0 for q in required),
            )
        return answer

    def bounds(self, left, right):
        """Conservative F upper and δ lower bounds on a closed rational interval."""
        self._valid_family()
        a, b = map(_rational, (left, right))
        if a > b:
            raise ValueError("Expected left ≤ right")
        for q in (*self.chart, self.den, self._scale):
            if q.degree() > 0 and q.count_roots(a, b):
                raise ValueError(
                    "A domain exclusion, pole or Gram zero lies in the closed interval"
                )
        lo, hi = _box(self._scale, a, b)
        if lo <= 0:
            raise ValueError(
                "A positive Gram bound was not certified; subdivide the interval"
            )
        mid = (a + b) / 2
        e = sorted(self._squares, key=lambda p: p.eval(mid))
        # Positive lower bounds on adjacent gaps certify this order throughout.
        lower = max(0, min(_box(y - x, a, b)[0] for x, y in zip(e, e[1:])))
        flat = max(max(map(abs, _box(self.n * v - self._scale, a, b))) for v in e)
        return dict(
            F_upper=flat / lo, delta_lower=lower / hi, strict_separation=lower > 0
        )

    def local_bounds(self, radius, center=0, side=1):
        """F ≤ A u^k and δ ≥ B u^j for 0<u≤radius, u=side*(t-center).

        A positive B certifies all pairwise separations on the punctured interval.
        Zero B is inconclusive unless the square difference vanishes identically.
        """
        r = _rational(radius)
        if r <= 0:
            raise ValueError("A positive radius is required")
        scale, e, gaps = self._germs(center, side)
        a, b = sorted((_rational(center), _rational(center) + side * r))
        for q in (*self.chart, self.den):
            if q.degree() > 0 and q.count_roots(a, b):
                raise ValueError("A domain exclusion or pole lies in the interval")
        lo, hi = _box(scale, 0, r)
        if lo <= 0:
            raise ValueError(
                "A positive Gram bound was not certified; reduce the radius"
            )
        centered = [self.n * v - scale for v in e]
        f_order = min(_first(p)[0] for p in centered)
        d_order = max(_first(p)[0] for p in gaps)
        variable = sp.Poly(self.t, self.t, domain=sp.QQ)
        upper = (
            sp.S.Zero
            if f_order == sp.oo
            else max(
                max(map(abs, _box(p.exquo(variable**f_order), 0, r))) for p in centered
            )
            / lo
        )
        lower = sp.S.Zero
        if d_order != sp.oo:
            bounds = []
            for p in gaps:
                order, _ = _first(p)
                lower_c, _ = _box(p.exquo(variable**order), 0, r)
                bounds.append(lower_c * r ** (order - d_order))
            lower = max(sp.S.Zero, min(bounds)) / hi
        return dict(
            radius=r,
            center=_rational(center),
            side=side,
            F_order=f_order,
            F_upper_coefficient=upper,
            delta_order=d_order,
            delta_lower_coefficient=lower,
            strict_separation=lower > 0,
        )
