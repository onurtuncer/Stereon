#!/usr/bin/env python3
# SPDX-FileCopyrightText: 2026 Onur Tuncer and Stereon contributors
# SPDX-License-Identifier: MPL-2.0
"""Cross-check the native prototype's actual stored coefficients with RS-0002."""
import subprocess
import sys
from fractions import Fraction as Q

from analytic_oval_certificate import certify, independent_samples


def cases():
    """The same nine reference fixtures, plus a deliberately wrong chart."""
    o = (0, 0, 0)
    x, y, z = (1, 0, 0), (0, 1, 0), (0, 0, 1)
    f = (x, y, z)
    skew = ((2, 0, 0), (0.125, 3, 0), (0, 0, -4))
    far = (1048576, -2097152, 4194304)
    return [
        ("equator", f, o, (o, x, y), None),
        ("translated reflected skew", skew, far, (far, skew[0], skew[1]), None),
        ("latitude", f, o, ((0, 0, 0.6), (0.8, 0, 0), (0, 0.8, 0)), None),
        ("tilted", f, o, (o, x, (0, 0.8, 0.6)), None),
        ("displaced", f, o, ((0, 0, 0.01), x, y), None),
        ("wrong phase", f, o, (o, x, y), (o, y, (-1, 0, 0))),
        ("wrong amplitude", f, o, (o, x, y), (o, (0.9, 0, 0), y)),
        ("pole", f, o, (o, x, z), None),
        ("singular", (x, x, z), o, (o, x, y), None),
    ]


def encode(case, target):
    """Transmit stored doubles with round-trip precision."""
    _, frame, center, conic, stored = case
    values = [v for vector in (center, *frame, *conic) for v in vector]
    values.extend((target, int(stored is not None)))
    if stored is not None:
        values.extend(v for vector in stored for v in vector)
    return " ".join(str(v) for v in values)


def check(case, row, target):
    """Prove the actual returned map independently; never accept a guessed bound."""
    name, frame, center, conic, stored = case
    reference = certify(frame, center, conic, target, stored)
    fields = row.split()
    if reference.reason != "certified":
        assert fields == ["fallback"], (name, reference.reason, row)
        return
    assert len(fields) == 12 and fields[0] == "certified", (name, row)
    bound, radial, *values = map(float, fields[1:])
    actual = tuple(tuple(values[i:i + 3]) for i in range(0, 9, 3))
    oracle = certify(frame, center, conic, target, actual)
    assert oracle.reason == "certified", (name, oracle)
    # The oracle's dyadic square roots round out at 2^-80. Permit only a
    # negligible allowance for that reference overestimate, not a tolerance
    # on the native geometry. Check the sampled actual residual separately.
    allowance = Q(1, 1 << 70)
    assert 0 <= Q(bound) <= Q(target), (name, bound)
    assert Q(bound) + allowance >= oracle.bound, (name, bound, oracle.bound)
    assert 0 < Q(radial) <= oracle.radial_squared_lower + allowance, (name, radial)
    sample = independent_samples(frame, center, conic, oracle)
    assert Q(sample) <= Q(bound), (name, sample, bound)
    print(f"{name}: native={bound:.17g}; exact-rational upper={float(oracle.bound):.17g}")


def main():
    """Run the native executable and compare every decision and finite bound."""
    target = 1e-9
    fixtures = cases()
    source = str(len(fixtures)) + "\n" + "\n".join(encode(c, target) for c in fixtures) + "\n"
    run = subprocess.run([sys.argv[1]], input=source, text=True, capture_output=True, check=True)
    rows = run.stdout.splitlines()
    assert len(rows) == len(fixtures), run.stdout
    for case, row in zip(fixtures, rows):
        check(case, row, target)
    print(f"PASS: {len(fixtures)} native decisions against exact-rational reference")


if __name__ == "__main__":
    main()
