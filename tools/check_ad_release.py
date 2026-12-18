#!/usr/bin/env python3
# SPDX-FileCopyrightText: 2026 Onur Tuncer and Stereon contributors
# SPDX-License-Identifier: MPL-2.0

"""Fail closed on missing, skipped or failed mandatory AD smoke evidence.

This is an automated minimum, not the full ADR-0063 family review.
Names below are from the native CTest registration at v0.2.
"""

import argparse
import sys
import xml.etree.ElementTree as ET

REQUIRED = (
    "ad: CppAD's Jacobian of a curve's points is the basis in poles and weights",
    "ad: CppAD's forward and reverse modes agree with forward-mode duals",
    "ad: the kernel's EvalJvp and EvalVjp equal CppAD's forward and reverse modes",
    "ad: one tape evaluates the curve for any poles and weights",
    "ad: CppAD differentiates a point through a composed rigid motion",
    "ad: CppAD's Jacobian of a surface point is the tensor-product basis",
    "intersect: the Taylor residual of a crossing decays with the square of the step",
    "intersect: the reverse product is the forward one's transpose",
    "intersect: Linearize exposes the residual, the system and the regularity",
    "intersect: a point without a derivative says so and carries none",
    "intersect: a quadric's touch and a sphere's poles carry no derivative",
    "intersect: B-spline surface crossings: second-order Taylor decay and the transpose",
    "intersect: JVP and VJP reject intersection results from stale geometry",
    "intersect: a plane tangency, an overlap and unbound curves carry no derivative",
    "intersect: conic derivative fixtures: a seam crossing is decided, a near tangency fails closed",
    "intersect: Intersect declares its forward and reverse products",
)


def failures(root):
    cases = {}
    for case in root.iter("testcase"):
        cases.setdefault(case.get("name", ""), []).append(case)
    problems = []
    mandatory = set(REQUIRED) | {name for name in cases if name.startswith("ad: ")}
    for name in sorted(mandatory):
        matches = cases.get(name, [])
        if len(matches) != 1:
            problems.append(f"{name}: expected exactly one result, found {len(matches)}")
            continue
        case = matches[0]
        if any(case.find(tag) is not None for tag in ("skipped", "failure", "error")):
            problems.append(f"{name}: not passed")
        elif case.get("status", "run") not in ("run", "passed"):
            problems.append(f"{name}: unexpected status {case.get('status')}")
    return problems


def self_test():
    root = ET.Element("testsuite")
    for name in REQUIRED:
        ET.SubElement(root, "testcase", name=name, status="run")
    assert not failures(root)
    first = root[0]
    skipped = ET.SubElement(first, "skipped")
    assert failures(root)
    first.remove(skipped)
    root.remove(first)
    assert failures(root)
    root.append(first)
    ET.SubElement(root, "testcase", name=REQUIRED[0])
    assert failures(root)
    root.remove(root[-1])
    extra = ET.SubElement(root, "testcase", name="ad: new case")
    ET.SubElement(extra, "failure")
    assert failures(root)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("junit", nargs="?")
    parser.add_argument("--self-test", action="store_true")
    args = parser.parse_args()
    if args.self_test:
        self_test()
        return 0
    if not args.junit:
        parser.error("CTest JUnit XML required")
    problems = failures(ET.parse(args.junit).getroot())
    if problems:
        print("\n".join(problems), file=sys.stderr)
        return 1
    print(f"ADR-0063 automated minimum: {len(REQUIRED)} named cases and all registered AD cases passed")
    print("Full supported-domain, platform, performance and owner qualification remains separate.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
