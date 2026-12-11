"""Fixed QA for the genus-one affine checker, separate from any attributed curve."""

import sympy as sp

from .local_tests import affine_flat_points, point_jet


def main():
    if not __debug__:
        raise SystemExit("Enable Python assertions")
    x, y = sp.symbols("x y")
    G = y * y - x**3 + x
    h = sp.Matrix([[1, 1], [1, -1]])
    jet = point_jet(G, h * (1 + x), x, y, 0, 0)
    assert jet["uniformizer"] == y and jet["F_over_abs_t"] == 0
    m = sp.Matrix([[1 + x, 1 - x], [1 - x, -1 - x]])
    flat = affine_flat_points(G, m, x, y)
    assert flat["rational_points"] == [(0, 0, True)] and flat["x_eliminant"] == x**2
    # At (0,0) a displayed denominator vanishes. The affine result must defer it.
    exc = affine_flat_points(G, m / y, x, y)
    assert (0, 0) in exc["undefined_candidates"] and exc["rational_points"] == []
    try:
        point_jet(y * y - x**3, h, x, y, 0, 0)
    except ValueError as err:
        assert "singular" in str(err)
    else:
        raise AssertionError("Singular point accepted")
    print(
        "PASS rational affine flat fiber, ramified uniformizer, denominator exception and singular-point controls"
    )


if __name__ == "__main__":
    main()
