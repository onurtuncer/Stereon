#!/usr/bin/env python3
# SPDX-FileCopyrightText: 2026 Onur Tuncer and Stereon contributors
# SPDX-License-Identifier: MPL-2.0

"""Fail closed on missing, skipped or failed mandatory AD smoke evidence.

This is an automated minimum, not the full ADR-0063 family review.
Names below are from the native CTest registration at v0.2.
"""

import argparse
import json
from pathlib import Path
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


def inventory_names(path):
    """Read the pinned cumulative family inventory, rejecting invalid membership."""
    data = json.loads(Path(path).read_text(encoding="utf-8"))
    if data.get("schema") != 1:
        raise ValueError("unsupported AD inventory schema")
    families = data["families"]
    if not families or len({f["id"] for f in families}) != len(families):
        raise ValueError("empty or duplicate AD family")
    names = [name for family in families for name in family["tests"]]
    if any(not family["tests"] for family in families) or len(names) != len(set(names)):
        raise ValueError("empty family or duplicate AD test")
    return set(names)


def discovery_names(path):
    """Read the complete candidate CTest discovery, rejecting duplicate names."""
    data = json.loads(Path(path).read_text(encoding="utf-8"))
    names = [test["name"] for test in data["tests"]]
    if not names or len(names) != len(set(names)):
        raise ValueError("empty or duplicate CTest discovery")
    return set(names)


def failures(root, inventory=(), discovered=None):
    cases = {}
    for case in root.iter("testcase"):
        cases.setdefault(case.get("name", ""), []).append(case)
    problems = []
    mandatory = set(REQUIRED) | set(inventory) | {name for name in cases if name.startswith("ad: ")}
    if discovered is not None:
        mandatory |= {name for name in discovered if name.startswith("ad: ")}
        for name in sorted(set(discovered) - cases.keys()):
            problems.append(f"{name}: discovered but absent from JUnit")
        for name in sorted(cases.keys() - set(discovered)):
            problems.append(f"{name}: JUnit test absent from discovery")
        for name in sorted(set(discovered) - mandatory):
            if len(cases.get(name, [])) > 1:
                problems.append(f"{name}: duplicate JUnit result")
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
    root.remove(extra)
    discovered = set(REQUIRED) | {"ad: discovered only"}
    assert failures(root, discovered=discovered)
    ET.SubElement(root, "testcase", name="ad: discovered only", status="run")
    assert not failures(root, discovered=discovered)
    assert failures(root, inventory={"intersect: missing family test"})
    extra = ET.SubElement(root, "testcase", name="ordinary: not discovered")
    assert failures(root, discovered=discovered)
    root.remove(extra)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("junit", nargs="?")
    parser.add_argument("--self-test", action="store_true")
    parser.add_argument("--inventory", type=Path)
    parser.add_argument("--discovery", type=Path)
    args = parser.parse_args()
    if args.self_test:
        self_test()
        return 0
    if not args.junit:
        parser.error("CTest JUnit XML required")
    if (args.inventory is None) != (args.discovery is None):
        parser.error("--inventory and --discovery must be supplied together")
    inventory = inventory_names(args.inventory) if args.inventory else set()
    discovered = discovery_names(args.discovery) if args.discovery else None
    problems = failures(ET.parse(args.junit).getroot(), inventory, discovered)
    if problems:
        print("\n".join(problems), file=sys.stderr)
        return 1
    print(f"ADR-0063 automated minimum: {len(REQUIRED)} named cases and all registered AD cases passed")
    if discovered is not None:
        print(f"Cumulative inventory: {len(inventory)} named intersection cases; "
              f"{len(discovered)} discovered native cases accounted for.")
    print("Full supported-domain, platform, performance and owner qualification remains separate.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
