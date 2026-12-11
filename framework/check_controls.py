"""Fixed exact checker controls. Run from the repository root as a module."""

import json
from pathlib import Path

import sympy as sp

from .family import RationalFamily, flat_linear_asymptotics, measure_point


def rejected(operation):
    try:
        operation()
    except ValueError:
        return
    raise AssertionError("An invalid input was accepted")


def main():
    if not __debug__:
        raise SystemExit("Enable Python assertions")
    t = sp.symbols("t")
    q = sp.Rational
    h = sp.Matrix([[1, 1], [1, -1]])
    f = RationalFamily(
        t, h * (t * t - 2) / (t * t - 3), denominator=t - 1, excluded=(t + 5,)
    )
    real = f.exceptions("real")
    rat = f.exceptions("rational")
    assert len(real["values"]) == 6 and set(rat["values"]) == {1, -5}
    for r, labels in real["values"].items():
        if r not in (1, -5):
            squared = sp.minpoly(r, t)
            if squared == t * t - 2:
                assert {"zero_gram", "zero_entry"} <= labels
            else:
                assert squared == t * t - 3 and "pole" in labels
    assert not f.identities()["projectively_nonconstant"]
    assert len(real["identically"]["collision"]) == 6
    rejected(lambda: f.specialize(1))
    rejected(lambda: f.specialize(-5))
    rejected(lambda: f.bounds(-1, 2))
    bare = RationalFamily(t, ((t - 1) * h), denominator=t - 1)
    assert bare.exceptions()["values"][1] == {"chart"}
    assert bare.identities(2)["valid"]
    assert not bare.identities(3)["valid"]
    reject_diag = RationalFamily(t, sp.eye(2))
    assert set(reject_diag.identities()["residuals"]) == {("main",), ("reverse",)}
    rejected(lambda: reject_diag.specialize(0))
    rejected(lambda: measure_point([[1.0, 1], [1, -1]]))
    rejected(lambda: RationalFamily(t, h, denominator=0))
    skew = sp.Matrix([[0, 1], [-1, 0]])
    c = RationalFamily.from_cayley(t, skew, h)
    assert c.identities()["projectively_nonconstant"] and not c.identities()["valid"]
    assert c.specialize(0)["gram"] == 2
    rejected(lambda: c.specialize(q(1, 2)))
    rejected(lambda: RationalFamily.from_cayley(t, sp.eye(2), h))
    c_scaled = RationalFamily(t, lambda s: (s + 3) * h / 2)
    point = c_scaled.specialize(q(1, 3), 1)
    assert point["clearing_denominator"] == 3 and point["cleared_content"] == 5
    assert point["primitive"] == h and point["primitive_gram"] == 2
    assert point["F"] == point["delta"] == 0 and point["centered_ratio"] is None
    assert point["realized_span_ratio"] is None and point["prescribed_ratio"] == 0
    assert c_scaled.asymptotics(epsilon=1)["in_prescribed_open_window"]
    a, d = c_scaled.integer_polynomials()
    assert a == h * (t + 3) and d == 2

    # Published order-four Euler pencil used as fixed data, not a new family.
    # Bome2017/euler-magic-square-gram-families, v1.0.1, code/square_gram_certificates.py, order4().
    c0 = [
        [73, -85, -65, 11],
        [-53, 31, -107, -41],
        [-89, -67, -1, 67],
        [-29, -65, 35, -103],
    ]
    c1 = [
        [107, -41, -53, -31],
        [-65, -11, -73, -85],
        [-35, -103, -29, 65],
        [-1, -67, 89, -67],
    ]
    f = RationalFamily.from_coefficients(t, [c0, c1])
    assert f.identities(100 * (169 * t * t + 288 * t + 169))["valid"]
    assert f.identities()["projectively_nonconstant"]
    assert len(f.exceptions()["values"]) == 183
    assert f.exceptions("real")["values"] == f.exceptions()["values"]
    point = f.specialize(q(1, 3), 2)
    assert point["F"] == q(45693, 31925) and point["delta"] == q(51, 12770)
    assert point["proper"] and point["nonzero"] and point["in_prescribed_open_window"]
    assert point["primitive_gram"] == 63850
    assert point["prescribed_ratio"] == q(153, 2554)
    assert point["realized_span_ratio"] == q(425, 4312)
    assert point["centered_ratio"] == 4 * 15 * point["delta"] / (2 * point["F"])
    assert not f.specialize(q(1, 3), point["F"])["in_prescribed_open_window"]
    assert not f.asymptotics(q(1, 3), epsilon=point["F"] - 1)[
        "in_prescribed_open_window"
    ]
    assert (
        f.asymptotics(q(1, 3), epsilon=2)["prescribed_ratio_limit"]
        == point["prescribed_ratio"]
    )
    eps_minus = q(1, 10000)
    for side in (-1, 1):
        asym = f.asymptotics(side=side)
        assert asym["delta"] == (1, q(7, 65)) and asym["F"] == (0, q(7224, 4225))
        assert asym["realized_span_ratio_limit"] == 0
        exact = f.specialize(side * eps_minus)
        near = f.local_bounds(eps_minus, side=side)
        assert near["strict_separation"] and near["delta_order"] == 1
        assert near["delta_lower_coefficient"] * eps_minus <= exact["delta"]
        assert exact["F"] <= near["F_upper_coefficient"]
        a, b = sorted([side * eps_minus, side * eps_minus / 2])
        box = f.bounds(a, b)
        assert box["strict_separation"] and box["delta_lower"] <= exact["delta"]
        assert exact["F"] <= box["F_upper"]

    cert = json.loads(
        (
            Path(__file__).resolve().parents[1]
            / "differential/paley12_differential.json"
        ).read_text()
    )
    H = sp.Matrix(cert["hadamard"])
    A = sp.Matrix(cert["tangent_skew_matrix"])
    flat = measure_point(H, 1)
    assert flat["F"] == 0 and flat["delta"] == 0 and flat["primitive_gram"] == 12
    s = flat_linear_asymptotics(H, 2 * A * H, epsilon_slope=1600)
    assert s["energy_slopes"] == tuple(
        q(c, 12) for c in cert["entry_square_derivative_vector"]
    )
    assert s["delta_over_abs_t"] == q(1, 3) and s["F_over_abs_t"] == 1444
    assert (
        s["first_order_separation"]
        and s["in_prescribed_open_window"]
        and s["conditional_on_family"]
    )
    assert s["prescribed_ratio_limit"] == q(143, 800)
    assert s["realized_span_ratio_limit"] == q(143, 706)
    assert s["centered_ratio_limit"] == q(143, 722)
    tie = flat_linear_asymptotics(H, 2 * A * H, epsilon_slope=1444)
    assert tie["in_prescribed_open_window"] is None
    rejected(lambda: flat_linear_asymptotics(H, sp.eye(12)))
    print(
        "PASS exact polynomial, Cayley, domain, algebraic-root, projective and negative controls"
    )
    print(
        "PASS Euler order-four pencil, integer clearing, gaps, two-sided bounds and limits"
    )
    print(
        "PASS order-12 scale and differential controls; limits here assume a realizing family"
    )


if __name__ == "__main__":
    main()
