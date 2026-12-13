#!/usr/bin/env python3
# SPDX-FileCopyrightText: 2026 Onur Tuncer and Stereon contributors
# SPDX-License-Identifier: MPL-2.0
"""RS-0002 exact-rational reference proof; not a production Curve2d evaluator."""
from dataclasses import dataclass
from decimal import Decimal, localcontext
from fractions import Fraction as Q
from math import isqrt


@dataclass(frozen=True)
class Proof:
    """Whole-turn mathematical chart proof, or a reason to fall back."""
    bound: Q | None
    radial_squared_lower: Q | None
    coefficients: tuple | None
    reason: str


def vector(values):
    """Read stored binary64 values as exact rationals, not decimal strings."""
    return tuple(Q(x) for x in values)


def add(a, b):
    """Vector sum."""
    return tuple(x + y for x, y in zip(a, b))


def scale(a, s):
    """Vector scale."""
    return tuple(x * s for x in a)


def sub(a, b):
    """Vector difference."""
    return add(a, scale(b, -1))


def dot(a, b):
    """Exact inner product."""
    return sum((x * y for x, y in zip(a, b)), Q(0))


def cross(a, b):
    """Exact 3D cross product."""
    return tuple(a[(i + 1) % 3] * b[(i + 2) % 3] - a[(i + 2) % 3] * b[(i + 1) % 3]
                 for i in range(3))


def sqrt_bounds(x):
    """Dyadic square-root bounds by integer arithmetic (80 fractional bits)."""
    assert x >= 0
    denominator = 1 << 80
    k = isqrt((x.numerator * denominator**2) // x.denominator)
    lo = Q(k, denominator)
    hi = lo if lo * lo == x else Q(k + 1, denominator)
    return lo, hi


def norm_upper(v):
    """Outward rational bound on Euclidean length."""
    return sqrt_bounds(dot(v, v))[1]


def multiply(frame, v):
    """Multiply a matrix stored by columns by a vector."""
    return tuple(sum((frame[j][i] * v[j] for j in range(3)), Q(0)) for i in range(3))


def harmonics(d, a, b):
    """Five exact Fourier coefficients of ||d + a cos t + b sin t||^2."""
    aa, bb = dot(a, a), dot(b, b)
    return dot(d, d) + (aa + bb) / 2, 2 * dot(d, a), 2 * dot(d, b), (aa - bb) / 2, dot(a, b)


def oscillation(h):
    """Bound both harmonic amplitudes without sampling or subdivision."""
    return norm_upper(h[1:3]) + norm_upper(h[3:5])


def certify(frame, center, conic, target, stored=None):
    """Prove the actual stored analytic chart coefficients, or fall back.

    frame: three scaled columns F; conic: (O, P, Q) for O+P cos(t)+Q sin(t).
    All supplied coefficients are exact stored values. If stored is absent,
    solve F w = c-C exactly, then round d,a,b to binary64. A second residual
    term accounts for this rounding (or for deliberately altered stored data).
    This proves the real chart map, not floating-point atan2/sin/cos error,
    seam lift, clipping completeness, or a materialized spline.
    """
    f = tuple(vector(v) for v in frame)
    c = vector(center)
    o, p, q = (vector(v) for v in conic)
    delta = (sub(o, c), p, q)
    rows = (cross(f[1], f[2]), cross(f[2], f[0]), cross(f[0], f[1]))
    det = dot(f[0], rows[0])
    if det == 0:
        return Proof(None, None, None, "singular frame")
    if Q(target) <= 0:
        raise ValueError("target must be positive")
    try:
        w = (tuple(vector(float(dot(row, v) / det) for row in rows) for v in delta)
             if stored is None else tuple(vector(v) for v in stored))
    except (OverflowError, ValueError):
        return Proof(None, None, None, "unrepresentable chart coefficients")
    radial = harmonics(*(v[:2] for v in w))
    radial_lower = radial[0] - oscillation(radial)
    if radial_lower <= 0:
        return Proof(None, radial_lower, w, "longitude radial norm not proved positive")
    h = harmonics(*w)
    osc = oscillation(h)
    norm_lower = sqrt_bounds(max(Q(0), h[0] - osc, radial_lower))[0]
    normalized = (abs(h[0] - 1) + osc) / (1 + norm_lower)
    frame_norm = sqrt_bounds(sum((dot(v, v) for v in f), Q(0)))[1]
    mismatch = sum((norm_upper(sub(v, multiply(f, z))) for v, z in zip(delta, w)), Q(0))
    bound = mismatch + frame_norm * normalized
    return Proof(bound, radial_lower, w, "certified" if bound <= Q(target) else "bound exceeds target")


def independent_samples(frame, center, conic, proof):
    """80-digit normalized-chart oracle at rational unit-circle parameters."""
    def dec(x):
        """Convert a rational without a binary floating-point intermediate."""
        x = Q(x)
        return Decimal(x.numerator) / Decimal(x.denominator)

    with localcontext() as ctx:
        ctx.prec = 90
        worst = Decimal(0)
        for j in range(-128, 129):
            t = Q(j, 16)
            co, si = (1 - t*t) / (1 + t*t), 2*t / (1 + t*t)
            w = add(add(proof.coefficients[0], scale(proof.coefficients[1], co)),
                    scale(proof.coefficients[2], si))
            r = sum(dec(x)**2 for x in w).sqrt()
            image = [dec(center[i]) + sum(dec(frame[k][i]) * dec(w[k]) / r for k in range(3))
                     for i in range(3)]
            curve = [dec(conic[0][i]) + dec(conic[1][i])*dec(co) + dec(conic[2][i])*dec(si)
                     for i in range(3)]
            worst = max(worst, sum((x-y)**2 for x, y in zip(image, curve)).sqrt())
        assert worst <= dec(proof.bound) + Decimal("1e-75"), (worst, proof.bound)
        return worst


def self_test():
    """Exercise exact, rounded, reflected, translated and fallback cases."""
    origin = (0, 0, 0)
    identity = ((1, 0, 0), (0, 1, 0), (0, 0, 1))
    skew = ((2, 0, 0), (0.125, 3, 0), (0, 0, -4))
    far = (1048576, -2097152, 4194304)
    target = Q(1, 10**9)
    cases = [
        ("equator", identity, origin, (origin, identity[0], identity[1]), None, "certified"),
        ("translated reflected skew", skew, far, (far, skew[0], skew[1]), None, "certified"),
        ("non-binary latitude", identity, origin, ((0, 0, 0.6), (0.8, 0, 0), (0, 0.8, 0)), None, "certified"),
        ("tilted section", identity, origin, (origin, (1, 0, 0), (0, 0.8, 0.6)), None, "certified"),
        ("displaced", identity, origin, ((0, 0, 0.01), identity[0], identity[1]), None, "bound exceeds target"),
        ("wrong phase", identity, origin, (origin, identity[0], identity[1]), (origin, identity[1], (-1, 0, 0)), "bound exceeds target"),
        ("wrong rate/amplitude", identity, origin, (origin, identity[0], identity[1]), (origin, (0.9, 0, 0), identity[1]), "bound exceeds target"),
        ("pole contact", identity, origin, (origin, identity[0], identity[2]), None, "longitude radial norm not proved positive"),
        ("singular frame", (identity[0], identity[0], identity[2]), origin, (origin, identity[0], identity[1]), None, "singular frame"),
    ]
    for name, f, c, oval, stored, expected in cases:
        proof = certify(f, c, oval, target, stored)
        assert proof.reason == expected, (name, proof)
        if proof.bound is not None:
            independent_samples(f, c, oval, proof)
        print(f"{name}: {proof.reason}; bound={float(proof.bound):.6g}" if proof.bound is not None else f"{name}: {proof.reason}")
    print(f"PASS: {len(cases)} cases; 257 independent samples per finite proof")


if __name__ == "__main__":
    self_test()
