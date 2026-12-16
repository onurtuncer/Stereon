#!/usr/bin/env python3
# SPDX-FileCopyrightText: 2026 Onur Tuncer and Stereon contributors
# SPDX-License-Identifier: MPL-2.0
"""Independent exact-double critical-height oracle for plane–torus nodes.

The plane normal is the exact cross of its stored frame. The torus axis
is checked both as an exact cross and as the rounded double cross used
by its evaluator. Exact Fraction polynomial signs decide the side of
the critical section; Decimal estimates are diagnostic only. See RS-0003.
"""

import json
from decimal import Decimal, localcontext
from fractions import Fraction
from pathlib import Path


def cross(a, b):
    """Return the cross product a x b, exact when the components are Fractions."""
    return (a[1] * b[2] - a[2] * b[1],
            a[2] * b[0] - a[0] * b[2],
            a[0] * b[1] - a[1] * b[0])


def dot(a, b):
    """Return the dot product; vectors of unequal length are an error."""
    return sum(x * y for x, y in zip(a, b, strict=True))


def exact(v):
    """Return the stored doubles of a vector as Fractions, without rounding."""
    return tuple(Fraction(x) for x in v)


def decimal(x):
    """Return a Fraction as a Decimal rounded to the current context, for diagnostics only."""
    return Decimal(x.numerator) / Decimal(x.denominator)


def critical_gap(plane, torus, rounded_axis):
    """Return exact sign of H-inner critical height and decimal mm estimate."""
    n = cross(exact(plane["x_axis"]), exact(plane["y_axis"]))
    x, y = exact(torus["x_axis"]), exact(torus["y_axis"])
    axis = cross(x, y)
    if rounded_axis:
        axis = exact(cross(tuple(map(float, x)), tuple(map(float, y))))
    offset = tuple(a - b for a, b in
                   zip(exact(plane["origin"]), exact(torus["center"]), strict=True))
    h = abs(dot(n, offset))
    q2 = dot(n, x) ** 2 + dot(n, y) ** 2
    z2 = dot(n, axis) ** 2
    major, minor = Fraction(torus["major"]), Fraction(torus["minor"])
    assert major > minor > 0 and q2 > 0
    assert major**2 * q2 > minor**2 * (q2 + z2)
    assert h**2 < major**2 * q2
    d = h**2 + major**2 * q2 - minor**2 * (q2 + z2)
    assert d > 0
    polynomial = d**2 - 4 * h**2 * major**2 * q2
    sign = int(polynomial < 0) - int(polynomial > 0)
    with localcontext() as ctx:
        ctx.prec = 90
        gap = (decimal(h) - decimal(major) * decimal(q2).sqrt()
               + decimal(minor) * decimal(q2 + z2).sqrt())
        gap /= decimal(dot(n, n)).sqrt()
    return sign, gap


def main():
    """Check the critical-height sign of the six node fixtures and three signed controls."""
    root = Path(__file__).resolve().parents[1]
    fixtures = sorted((root / "corpus/curved-ssi/plane-torus").glob("node-*.json"))
    assert len(fixtures) == 6
    for path in fixtures:
        case = json.loads(path.read_text(encoding="utf-8"))
        plane, torus = case["inputs"]["surfaces"]
        expected = -1 if "tilted" in path.stem else 0
        for rounded in (False, True):
            sign, gap = critical_gap(plane, torus, rounded)
            assert sign == expected, (path, rounded, sign)
            print(f"{case['id']} rounded_axis={rounded}: sign={sign:+d}, gap={gap:.8E} mm")
    torus = {"center": [0, 0, 0], "x_axis": [1, 0, 0], "y_axis": [0, 1, 0],
             "major": 3, "minor": 1}
    for offset, expected in ((-0.001, -1), (0, 0), (0.001, 1)):
        plane = {"origin": [2 + offset, 0, 0], "x_axis": [0, 1, 0], "y_axis": [0, 0, 1]}
        assert critical_gap(plane, torus, True)[0] == expected
    print("PASS: six fixtures, both axis interpretations, three signed controls")


if __name__ == "__main__":
    main()
