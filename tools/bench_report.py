#!/usr/bin/env python3
# SPDX-FileCopyrightText: 2026 Onur Tuncer and Stereon contributors
# SPDX-License-Identifier: MPL-2.0
#
# This Source Code Form is subject to the terms of the Mozilla Public
# License, v. 2.0. If a copy of the MPL was not distributed with this
# file, You can obtain one at https://mozilla.org/MPL/2.0/.

"""Turn a run of stereon_occt_bench into the benchmark report of docs/benchmarks.md.

The harness (bench/occt/OcctBench.cpp, bench/occt/OcctTopoBench.cpp and
bench/TopoBench.cpp) names every benchmark <ID>/<operation>/<variant>/<library>,
with a Stereon and an OCCT twin on the same geometry; the topology rows (B0.3
to B0.5) take the sheet's face count as an argument, which Google Benchmark
appends, <ID>/<operation>/<library>/<faces>, and which stays in the row's key.
Run it with Google Benchmark's JSON output and repetitions,

    stereon_occt_bench --benchmark_repetitions=15 \\
        --benchmark_enable_random_interleaving=true \\
        --benchmark_out=results.json --benchmark_out_format=json

and this script pairs the twins and reports, per row, the median over the
repetitions of the CPU time per item (docs/performance.rst, Method), or of
the elapsed time per item for the intersections (B2, ELAPSED_PREFIXES), the
speed ratio OCCT / Stereon, the largest relative deviation of any repetition
from its median (the noise of the row), the target of docs/benchmarks.md and
whether it is met. A ratio within 10 % of 1 is parity, unless the row has a
ratio target of its own (B0.3: at least 5x) or must lead outright (B0.2:
VisitBuiltin faster than OCCT's virtual call); B0.2's other target, VisitBuiltin
within 1.1x of the same loop on a local copy of the geometry (ADR-0003, revised
2026-11-01), has a table of its own, which also reports the ratio to Stereon's
direct call. The memory and copying gates
(B0.4, B0.5, ADR-0005) are counters, not times, and have a table of their
own: the median of each counter over the repetitions, and its target.

Several results files (one per invocation, say with different repetitions)
are read as one run. The machine file is key=value lines, one per line,
written by the workflow that ran the benchmarks
(.github/workflows/occt-reference.yml) and rendered as the report's Setup
table, so a report never travels without its machine, compiler, OCCT build
and commit.

Usage: bench_report.py <results.json>... [--machine <machine.txt>] [--out <report.md>]
                       [--title <title>] | --self-test
"""

from __future__ import annotations

import argparse
import json
import math
import statistics
import sys
from dataclasses import dataclass
from pathlib import Path

PARITY_BAND = 0.10  # a ratio within this of 1 is reported as parity
LIBRARIES = ("Stereon", "OCCT")

# Row labels and targets of the Phase 1 catalogue (docs/benchmarks.md), keyed by
# the benchmark name without its library. Unknown names are reported as they are.
ROWS: dict[str, tuple[str, str]] = {
    "B1.1/CurveD0/cubic": ("Curve D0, cubic, 24 poles", "≥ parity"),
    "B1.1/CurveD0/cubic-rational": ("Curve D0, rational cubic", "≥ parity"),
    "B1.1/CurveD0/degree7": ("Curve D0, degree 7", "≥ parity"),
    "B1.1/CurveD2/cubic": ("Curve D0–D2, cubic", "≥ parity"),
    "B1.1/CurveD2/cubic-rational": ("Curve D0–D2, rational cubic", "≥ parity"),
    "B1.1/SurfaceD0/bicubic": ("Surface D0, bicubic 12 × 12", "≥ parity"),
    "B1.1/SurfaceD0/bicubic-rational": ("Surface D0, rational bicubic", "≥ parity"),
    "B1.1/SurfaceD1/bicubic": ("Surface D0–D1, bicubic", "≥ parity"),
    # The bit-identical batch (EvalAll) buys Eval's very doubles and has no
    # speed target; the fast batch (EvalAllFast) carries B1.1's 2x.
    "B1.1/CurveD0Batch/cubic": ("Curve D0, batch of 4096, cubic, bit-identical", "report"),
    "B1.1/CurveD0Batch/cubic-rational": ("Curve D0, batch of 4096, rational cubic, bit-identical",
                                         "report"),
    "B1.1/CurveD0BatchFast/cubic": ("Curve D0, batch of 4096, cubic, fast", "≥ 2×"),
    "B1.1/CurveD0BatchFast/cubic-rational": ("Curve D0, batch of 4096, rational cubic, fast",
                                             "≥ 2×"),
    "B1.2/SurfaceGrid/256/bicubic": ("Grid 256 × 256, bicubic", "≥ parity"),
    "B1.2/SurfaceGrid/256/bicubic-rational": ("Grid 256 × 256, rational bicubic", "≥ parity"),
    "B1.3/CurveProjection": ("Curve projection, rational cubic", "≥ parity"),
    "B1.3/SurfaceProjection": ("Surface projection, bicubic", "≥ parity"),
    "B1.4/Interpolation/1000": ("Interpolation, 1000 points, cubic", "≥ parity"),
    "B1.4/Approximation/1000": ("Approximation, 1000 points, 1e-3 mm", "≥ parity at equal tolerance"),
    "B1.5/KnotInsertion/100": ("100 knot insertions", "≥ parity"),
    "B1.5/DegreeElevation": ("Degree elevation, cubic to quintic, 21 segments", "≥ parity"),
    "B1.5/BezierDecomposition": ("Bezier decomposition, 21 segments", "≥ parity"),
    "B1.6/CurveProperties/rational-cubic": ("Frenet frame and curvature, rational cubic", "≥ parity"),
    "B1.6/SurfaceProperties/bicubic": ("Principal curvatures and directions, bicubic", "≥ parity"),
    "B1.6/ArcLength/rational-cubic": ("Arc length of the whole curve, rational cubic", "≥ parity at equal accuracy"),
    "B1.6/PointAtLength/64": ("Parameter at a given length", "≥ parity"),
}

# B0.2, curve dispatch: each curve along three paths (bench/occt/OcctBench.cpp).
# Dispatch is the row B0.2 names, VisitBuiltin against OCCT's virtual call.
DISPATCH_CURVES = {"line": "line", "circle": "circle", "bspline": "cubic B-spline"}
for _curve, _name in DISPATCH_CURVES.items():
    ROWS.update({
        f"B0.2/Direct/{_curve}": (f"Direct call, {_name}, 10⁸ evaluations", "report"),
        f"B0.2/Dispatch/{_curve}": (f"VisitBuiltin against OCCT's virtual call, {_name}", "faster than OCCT"),
        f"B0.2/Virtual/{_curve}": (f"Virtual call per evaluation, {_name}", "report"),
        f"B0.2/DispatchCopy/{_curve}": (f"VisitBuiltin on a local copy, {_name}", "report"),
    })

# Rows that must beat OCCT outright, the parity band notwithstanding (B0.2).
MUST_LEAD = {f"B0.2/Dispatch/{_curve}" for _curve in DISPATCH_CURVES}

# B0.2's other target (ADR-0003, revised 2026-11-01): VisitBuiltin within this of
# the same loop run through VisitBuiltin on a local copy of the geometry, which
# isolates what type erasure and dispatch cost. The ratio to the direct call on
# the concrete type is reported beside it, not gated: for a B-spline it also
# moves with how the compiler lays out the same evaluator in two contexts.
DISPATCH_OVERHEAD = 1.10

# The topology rows (B0.3 to B0.5) at both sheet sizes: 10^4 faces for a quick
# look, 10^6 for the body the gates of ADR-0004 and ADR-0005 name. A target of
# "report" is informational: the row has no gate of its own.
TOPOLOGY_SIZES = {"10000": "10⁴ faces", "1000000": "10⁶ faces"}
GATE_SIZE = "1000000"
for _size, _faces in TOPOLOGY_SIZES.items():
    _gate = _size == GATE_SIZE
    ROWS.update({
        f"B0.3/SheetBuild/{_size}": (f"Build the sheet, {_faces}", "report"),
        f"B0.3/FacesOfEdges/{_size}": (f"Faces of every edge, {_faces}", "≥ 5×" if _gate else "report"),
        f"B0.3/EdgesOfVertices/{_size}": (f"Edges of every vertex, {_faces}", "≥ 5×" if _gate else "report"),
        f"B0.3/AncestorMap/{_size}": (f"OCCT's ancestor map alone, {_faces}", "report"),
        f"B0.5/ReplaceSurface/{_size}": (f"Replace one face's surface, {_faces}", "report"),
        f"B0.5/DeleteFace/{_size}": (f"Delete one face, {_faces}", "report"),
        f"ADR-0005/EditSequence/{_size}": (f"100 edits without Compact(), {_faces}", "report"),
        f"ADR-0004/Compact/{_size}": (f"Compact() after 50 deletions, {_faces}", "report"),
    })

# Rows whose target is a ratio of their own rather than parity: OCCT / Stereon
# must reach it (docs/benchmarks.md, B0.3: adjacency at least 5x faster).
MIN_RATIO = {
    # B1.1: the fast batch at least twice OCCT's own batch evaluator.
    "B1.1/CurveD0BatchFast/cubic": 2.0,
    "B1.1/CurveD0BatchFast/cubic-rational": 2.0,
    f"B0.3/FacesOfEdges/{GATE_SIZE}": 5.0,
    f"B0.3/EdgesOfVertices/{GATE_SIZE}": 5.0,
}

# Rows read as elapsed time. Google Benchmark's CPU time is the calling
# thread's alone, and an intersection hands work to the Context's worker pool
# (#464), so on these rows CPU time leaves out what the workers did. Both
# libraries of a row are read the same way.
ELAPSED_PREFIXES = ("B2.",)
# Rows whose timed loop is not what they measure (B0.4 times the build; the
# measure is a counter), left out of the time table.
COUNTER_ONLY_PREFIXES = ("B0.4/",)

# Counters the report keeps, besides lengths (*_mm), which the notes show.
REPORTED_COUNTERS = {
    "heap_bytes_per_face", "heap_bytes_per_edge", "bytes_per_face", "bytes_per_edge",
    "copied_fraction", "pages_copied", "pages", "memory_ratio", "heap_delta_bytes",
    "compacted_over_body", "fit_residual",
    "vertex_bytes_per_face", "edge_bytes_per_face", "coedge_bytes_per_face",
    "loop_face_bytes_per_face", "curve_bytes_per_face", "pcurve_bytes_per_face",
    "surface_bytes_per_face",
}

# B0.4's breakdown: the table pages per face of each table, at the gate size.
BREAKDOWN = (
    ("vertex_bytes_per_face", "vertices"), ("edge_bytes_per_face", "edges"),
    ("coedge_bytes_per_face", "coedges"), ("loop_face_bytes_per_face", "loops and faces"),
    ("curve_bytes_per_face", "curve pool"), ("pcurve_bytes_per_face", "pcurve pool"),
    ("surface_bytes_per_face", "surface pool"),
)

# The memory and copying gates, one line each: (row key, counter, label, target,
# check). A check is ("ratio below", r): Stereon's value over OCCT's below r;
# ("below", x): Stereon's value below x; or None, reported without a gate.
COUNTER_ROWS: list[tuple[str, str, str, str, tuple[str, float] | None]] = []
for _size, _faces in TOPOLOGY_SIZES.items():
    _gate = _size == GATE_SIZE
    COUNTER_ROWS += [
        (f"B0.4/HeapPerFace/{_size}", "heap_bytes_per_face", f"Live heap per face, {_faces}",
         "< 50% of OCCT" if _gate else "report", ("ratio below", 0.5) if _gate else None),
        (f"B0.4/HeapPerFace/{_size}", "heap_bytes_per_edge", f"Live heap per edge, {_faces}", "report", None),
        (f"B0.4/BytesPerFace/{_size}", "bytes_per_face", f"Table pages per face, {_faces}", "report", None),
    ]
    if _gate:
        COUNTER_ROWS += [
            (f"B0.4/BytesPerFace/{_size}", counter, f"  of which {label}", "report", None)
            for counter, label in BREAKDOWN
        ]
    COUNTER_ROWS += [
        (f"B0.5/ReplaceSurface/{_size}", "copied_fraction", f"Pages copied, one surface replaced, {_faces}",
         "< 1% of body" if _gate else "report", ("below", 0.01) if _gate else None),
        (f"B0.5/ReplaceSurface/{_size}", "heap_delta_bytes", f"Heap added, one surface replaced, {_faces}",
         "report", None),
        (f"B0.5/DeleteFace/{_size}", "copied_fraction", f"Pages copied, one face deleted, {_faces}",
         "< 1% of body" if _gate else "report", ("below", 0.01) if _gate else None),
        (f"B0.5/DeleteFace/{_size}", "heap_delta_bytes", f"Heap added, one face deleted, {_faces}",
         "report", None),
        (f"ADR-0005/EditSequence/{_size}", "memory_ratio",
         f"Body and its edited copy over the body, 100 edits, {_faces}",
         "< 1.2×" if _gate else "report", ("below", 1.2) if _gate else None),
        (f"ADR-0004/Compact/{_size}", "compacted_over_body",
         f"Compact() result over a fresh body, after 50 deletions, {_faces}",
         "< 1.05×" if _gate else "report", ("below", 1.05) if _gate else None),
    ]

# Rows whose two libraries do not compute the same thing, so the ratio is
# indicative only (bench/reports/phase1-2026-10-15.md, Notes).
NOT_LIKE_FOR_LIKE = {"B1.4/Approximation/1000"}

# Phase 2, the intersections (bench/IntersectBench.cpp, bench/occt/OcctIntersectBench.cpp,
# cases in bench/IntersectCases.hpp). An iteration intersects every case of the row once,
# so the time per item is the time per case. Each row's correctness is scored once, outside
# the timed loop, against the closed forms: roots or branches missed and spurious, cases
# unresolved (a refusal, OCCT's IsDone() false or an exception), configurations not exact,
# and the largest distance of a sampled point from either surface (max_deviation, mm).
# docs/benchmarks.md's targets: B2.1 no missed roots; B2.2 none missed and none spurious;
# B2.3 exact results. The correctness gates are Stereon's; OCCT's counters are shown.
#
# Speed, relaxed for v0.2 by the owner's decisions of 2026-11-26 and 2026-12-06: a B2 row's
# speed is gated only where OCCT is correct on it in the same run (OCCT_CORRECTNESS all zero),
# and there OCCT / Stereon must reach B2_SPEED_FLOOR, Stereon at most ten times slower. A row
# where OCCT misses, adds, misplaces or refuses an answer is timed and reported, never gated.
B2_SPEED_FLOOR = 0.1
OCCT_CORRECTNESS = ("missed", "spurious", "inexact", "unresolved")
B2_ROWS: dict[str, str] = {
    "B2.1/CurveCurve/conics": "Plane curves, lines and conics (planar-curves)",
    "B2.1/CurveCurve/splines": "Plane curves with a spline or rational arc (planar-curves)",
    "B2.1/CurveSurface/line-nurbs-sphere": "64 lines against the rational NURBS sphere",
    "B2.1/CurveSurface/line-nurbs-cylinder": "64 lines against the rational NURBS cylinder",
}
for _family in ("bump-plane", "cylinder-cylinder", "cylinder-plane", "plane-plane", "saddle-plane",
                "sphere-plane"):
    B2_ROWS[f"B2.2/SSI/nurbs-{_family}"] = f"SSI, nurbs-ssi {_family}"
for _family in ("cone-cone", "cone-ellipsoid", "cone-torus", "cylinder-cone", "cylinder-ellipsoid",
                "cylinder-torus", "ellipsoid-ellipsoid", "plane-cone", "plane-ellipsoid", "plane-torus",
                "sphere-cone", "sphere-ellipsoid", "sphere-torus", "torus-ellipsoid", "torus-torus"):
    B2_ROWS[f"B2.2/SSI/curved-{_family}"] = f"SSI, curved-ssi {_family}"
for _pair in ("cylinder-cylinder", "cylinder-plane", "cylinder-sphere", "plane-plane", "plane-sphere",
              "sphere-sphere"):
    B2_ROWS[f"B2.3/AnalyticSSI/{_pair}"] = f"Analytic SSI, analytic-ssi Tier A {_pair}"
for _key, _label in B2_ROWS.items():
    ROWS[_key] = (f"{_label}, per case", "report" if _key.startswith("B2.3/")
                  else "≥ 0.1 where OCCT is correct")
    _checks = {"B2.1": ("missed",), "B2.2": ("missed", "spurious"), "B2.3": ("inexact",)}[_key[:4]]
    for _name in ("missed", "spurious", "inexact", "unresolved", "max_deviation"):
        _gate = _name in _checks
        COUNTER_ROWS.append((_key, _name, f"{_label}: {_name.replace('_', ' ')}", "0" if _gate else "report",
                             ("below", 0.5) if _gate else None))
# ADR-0060 (owner decision 2026-12-21): only qualified modelling-ready
# timings gate B2.3; keep the original raw rows' exactness counters.
M_ROWS = {key.replace("B2.3/AnalyticSSI/", "B2.M/SSI/"): key
          for key in B2_ROWS if key.startswith("B2.3/")}
# The comparable subset (ADR-0060, owner decision 2026-12-25): Stereon
# qualifies its whole manifest; the cases OCCT also qualifies are what both
# libraries time. Below M_COMPARABLE_FLOOR of the manifest the row is
# reported and its speed is not gated.
M_SCHEMA = 2
M_COMPARABLE_FLOOR = 0.5
M_COUNTS = ("m_schema", "m_manifest_cases", "m_qualified_cases", "m_comparable_cases")
M_FAILURES = ("m_missing_pcurves", "m_range_failures", "m_correspondence_failures",
              "m_domain_failures", "m_contact_failures", "m_coverage_failures",
              "m_conversion_failures")
M_EVIDENCE = M_COUNTS + M_FAILURES
for _key in M_ROWS:
    B2_ROWS[_key] = f"Modelling-ready SSI, {_key.rsplit('/', 1)[1]}"
    ROWS[_key] = (B2_ROWS[_key], "≥ 0.1 where OCCT is correct")
REPORTED_COUNTERS |= {"cases", "expected", "missed", "spurious", "unresolved", "inexact", "max_deviation"}
REPORTED_COUNTERS |= set(M_EVIDENCE)

# Rows quoted per iteration (one fit, one batch of insertions) rather than per
# counted item, as docs/performance.rst and the earlier reports quote them. The
# harness counts the points of a fit as items, which would give a time per point.
PER_ITERATION = {"B1.4/Interpolation/1000", "B1.4/Approximation/1000", "B1.5/KnotInsertion/100"}

# Friendly labels for the machine file's keys, in the order the Setup table shows them.
SETUP_LABELS = (
    ("date", "Date"),
    ("commit", "Commit"),
    ("ref", "Ref"),
    ("workflow_run", "Workflow run"),
    ("runner", "Runner"),
    ("cpu", "CPU"),
    ("cpus", "CPUs"),
    ("memory", "Memory"),
    ("kernel", "Kernel"),
    ("compiler", "Compiler"),
    ("occt_tag", "OCCT tag"),
    ("occt_commit", "OCCT commit"),
    ("occt_compiler", "OCCT compiler"),
    ("occt_build_type", "OCCT build type"),
    ("repetitions", "Repetitions"),
)

TIME_UNITS_IN_NS = {"ns": 1.0, "us": 1e3, "ms": 1e6, "s": 1e9}


@dataclass
class Side:
    """One library's repetitions of one row."""

    per_item_ns: list[float]
    counters: dict[str, list[float]]

    @property
    def median(self) -> float:
        return statistics.median(self.per_item_ns)

    def counter(self, name: str) -> float | None:
        """The median of a counter over the repetitions, or None if the row has none."""
        values = self.counters.get(name)
        return statistics.median(values) if values else None

    @property
    def spread(self) -> float:
        """Largest relative deviation of a repetition from the median."""
        m = self.median
        return max(abs(t - m) / m for t in self.per_item_ns) if m > 0 else 0.0


def occt_incorrect(row: Row) -> str | None:
    """For a B2 row: '' when OCCT is correct on it, a reason when it is not, None when OCCT did
    not run or recorded no score, so that its correctness, and the speed gate, are unknown."""
    side = row.sides.get("OCCT")
    if side is None:
        return None
    wrong = []
    for name in OCCT_CORRECTNESS:
        value = side.counter(name)
        if value is None or not math.isfinite(value):
            return None
        if value != 0:
            wrong.append(f"{name}={value:g}")
    return ", ".join(wrong)


@dataclass
class Row:
    key: str
    sides: dict[str, Side]

    @property
    def ratio(self) -> float | None:
        if any(lib not in self.sides for lib in LIBRARIES):
            return None
        return self.sides["OCCT"].median / self.sides["Stereon"].median

    @property
    def spread(self) -> float:
        return max(side.spread for side in self.sides.values())


# --- Reading Google Benchmark output -----------------------------------------


def split_name(name: str) -> tuple[str, str] | None:
    """'B1.1/CurveD0/cubic/Stereon' -> ('B1.1/CurveD0/cubic', 'Stereon'); None if not a twin.

    An argument Google Benchmark appends after the library stays in the key:
    'B0.3/FacesOfEdges/OCCT/1000000' -> ('B0.3/FacesOfEdges/1000000', 'OCCT').
    The options Google Benchmark appends as name:value segments are dropped:
    'B0.2/Direct/line/OCCT/iterations:1526' -> ('B0.2/Direct/line', 'OCCT')."""
    while ":" in name.rpartition("/")[2]:
        name = name.rpartition("/")[0]
    key, _, library = name.rpartition("/")
    argument = ""
    if library.isdigit() and key:
        argument = library
        key, _, library = key.rpartition("/")
    if library not in LIBRARIES or not key:
        return None
    return (f"{key}/{argument}" if argument else key), library


def per_item_ns(entry: dict, key: str) -> float:
    """Time per item of one repetition, in nanoseconds: per counted item, or per iteration where the row is
    quoted that way or nothing was counted. CPU time, except elapsed time on the ELAPSED_PREFIXES rows."""
    unit = TIME_UNITS_IN_NS[entry.get("time_unit", "ns")]
    elapsed = key.startswith(ELAPSED_PREFIXES)
    items_per_second = entry.get("items_per_second")
    if items_per_second and key not in PER_ITERATION:
        per_item = 1e9 / float(items_per_second)
        if not elapsed:
            return per_item
        # Google Benchmark's rate is per second of CPU time. Without a CPU
        # time the items are unknown: not a number, which the checker refuses.
        cpu = float(entry["cpu_time"])
        return per_item * (float(entry["real_time"]) / cpu) if cpu > 0.0 else math.nan
    return float(entry["real_time" if elapsed else "cpu_time"]) * unit


def read_rows(results: dict) -> list[Row]:
    """Pair the repetitions of every Stereon benchmark with its OCCT twin.

    Rows come back sorted by key, so the report reads by benchmark ID and two
    runs diff line by line, whatever order the interleaving ran them in."""
    rows: dict[str, Row] = {}
    for entry in results.get("benchmarks", []):
        # With repetitions the file holds every repetition and the aggregates;
        # the medians below are ours, so aggregates are skipped.
        if entry.get("run_type", "iteration") != "iteration":
            continue
        if entry.get("error_occurred"):
            continue
        parts = split_name(entry["name"])
        if parts is None:
            continue
        key, library = parts
        row = rows.setdefault(key, Row(key, {}))
        side = row.sides.setdefault(library, Side([], {}))
        side.per_item_ns.append(per_item_ns(entry, key))
        for name, value in entry.items():
            if (name.endswith("_mm") or name in REPORTED_COUNTERS) and isinstance(value, (int, float)):
                side.counters.setdefault(name, []).append(float(value))
    return [rows[key] for key in sorted(rows)]


def merge_results(files: list[dict]) -> dict:
    """Several runs' results as one: their benchmark entries together."""
    return {"benchmarks": [entry for results in files for entry in results.get("benchmarks", [])]}


def read_machine(text: str) -> dict[str, str]:
    machine: dict[str, str] = {}
    for line in text.splitlines():
        key, sep, value = line.partition("=")
        if sep and key.strip():
            machine[key.strip()] = value.strip()
    return machine


# --- Formatting ----------------------------------------------------------------


def format_time(ns: float) -> str:
    """Three significant digits in the unit that keeps the number between 1 and 1000."""
    for unit, scale in (("ns", 1.0), ("µs", 1e3), ("ms", 1e6)):
        value = ns / scale
        text = f"{value:.3g}"
        if "e" not in text or unit == "ms":  # "e" means the rounded value reached 1000
            break
    if "e" in text:
        text = f"{value:.0f}"
    return f"{text} {unit}"


def format_ratio(ratio: float) -> str:
    """Two decimals near parity, where the verdict turns on the second one; fewer as the lead grows."""
    if ratio < 2:
        return f"{ratio:.2f}"
    return f"{ratio:.1f}" if ratio < 10 else f"{ratio:.0f}"


def verdict(row: Row) -> tuple[str, str]:
    """(ratio column, met column) for a row."""
    informational = ROWS.get(row.key, ("", ""))[1] == "report"
    ratio = row.ratio
    if ratio is None:
        if informational:
            return "—", "—"
        missing = [lib for lib in LIBRARIES if lib not in row.sides]
        return "—", f"no {', '.join(missing)} run"
    text = format_ratio(ratio)
    if row.key in NOT_LIKE_FOR_LIKE:
        return text, "see note (not like for like)"
    if row.key in M_ROWS:
        # The release checker additionally checks the full evidence and raw
        # manifest counts; this report never declares M qualification.
        return text, "see M qualification gate"
    if row.key in B2_ROWS:
        if informational:
            return text, "— (raw geometry diagnostic)"
        wrong = occt_incorrect(row)
        if wrong is None:
            return text, "no OCCT score"
        if wrong:
            return text, "— (OCCT not correct)"
        return text, "yes" if ratio >= B2_SPEED_FLOOR else "no"
    if row.key in MIN_RATIO:
        return text, "yes" if ratio >= MIN_RATIO[row.key] else "no"
    if row.key in MUST_LEAD:
        return text, "yes" if ratio > 1 else "no"
    if informational:
        return text, "—"
    if abs(ratio - 1) <= PARITY_BAND:
        return text, "parity"
    return text, "yes" if ratio > 1 else "no"


def format_counter(name: str, value: float) -> str:
    """A counter as the report quotes it: a fraction in percent, bytes whole, a ratio with its sign."""
    if name == "copied_fraction":
        return f"{value:.3%}"
    if name in ("memory_ratio", "compacted_over_body"):
        return f"{value:.3f}×"
    return f"{value:,.0f} B" if "bytes" in name else f"{value:.6g}"


def counter_rows(rows: list[Row]) -> list[str]:
    """The lines of the memory and copying table, for the gates whose rows ran."""
    by_key = {row.key: row for row in rows}
    out = []
    for key, name, label, target, check in COUNTER_ROWS:
        row = by_key.get(key)
        if row is None:
            continue
        values = {lib: row.sides[lib].counter(name) if lib in row.sides else None for lib in LIBRARIES}
        stereon, occt = values["Stereon"], values["OCCT"]
        if stereon is None:
            continue
        relative = stereon / occt if occt else None
        met = "—"
        if check is not None:
            kind, bound = check
            if kind == "ratio below":
                met = "no OCCT run" if relative is None else ("yes" if relative < bound else "no")
            else:
                met = "yes" if stereon < bound else "no"
        cells = [format_counter(name, v) if v is not None else "—" for v in (stereon, occt)]
        share = f"{relative:.0%}" if relative is not None else "—"
        out.append(f"| {key.split('/', 1)[0]} | {label} | {cells[0]} | {cells[1]} | {share} | {target} | {met} |")
    return out


def dispatch_rows(rows: list[Row]) -> list[str]:
    """The lines of B0.2's dispatch table, per curve: Stereon's VisitBuiltin over the same loop
    on a local copy (the gate), and over the direct call (reported)."""
    by_key = {row.key: row for row in rows}
    out = []
    for curve, name in DISPATCH_CURVES.items():
        sides = [by_key.get(f"B0.2/{path}/{curve}") for path in ("Direct", "DispatchCopy", "Dispatch")]
        if any(row is None or "Stereon" not in row.sides for row in sides):
            continue
        d, c, v = (row.sides["Stereon"].median for row in sides)
        overhead = v / c
        met = "yes" if overhead <= DISPATCH_OVERHEAD else "no"
        out.append(f"| B0.2 | {name} | {format_time(d)} | {format_time(c)} | {format_time(v)} "
                   f"| {overhead:.2f}× | {v / d:.2f}× | ≤ {DISPATCH_OVERHEAD:.2f}× | {met} |")
    return out


def row_label(key: str) -> tuple[str, str, str]:
    """(ID, benchmark label, target) for a row key."""
    label, target = ROWS.get(key, (key.split("/", 1)[-1], "≥ parity"))
    return key.split("/", 1)[0], label, target


def render(rows: list[Row], machine: dict[str, str], title: str) -> str:
    out = [f"# {title}", ""]
    if machine:
        out += ["## Setup", "", "| | |", "| --- | --- |"]
        shown = set()
        for key, label in SETUP_LABELS:
            if key in machine:
                out.append(f"| {label} | {machine[key]} |")
                shown.add(key)
        for key in sorted(set(machine) - shown):
            out.append(f"| {key} | {machine[key]} |")
        out.append("")
    out += [
        "## Results",
        "",
        "Median CPU time over the repetitions, or elapsed time for the intersections (B2), whose work may run on "
        "several threads; both libraries interleaved: per evaluated parameter, projected "
        "point, property or length query; per fit (B1.4), per 100 insertions and per decomposition (B1.5); "
        "per build, per query over the whole sheet or per edit (B0.3, B0.5, ADR-0004, ADR-0005); per "
        "intersected case (B2). "
        "Ratio = OCCT / Stereon, so > 1 means Stereon is faster; within 10 % of 1 is parity, and a row with a "
        "ratio target of its own (B0.3: ≥ 5×) is met when it reaches it. A target of \"report\" is not a gate. "
        "Spread is the largest relative deviation of any repetition from its median, over both libraries.",
        "",
        "| ID | Benchmark | Stereon | OCCT | Ratio | Spread | Target | Met |",
        "| --- | --- | --- | --- | --- | --- | --- | --- |",
    ]
    for row in rows:
        if row.key.startswith(COUNTER_ONLY_PREFIXES):
            continue
        ident, label, target = row_label(row.key)
        ratio, met = verdict(row)
        times = [format_time(row.sides[lib].median) if lib in row.sides else "—" for lib in LIBRARIES]
        out.append(f"| {ident} | {label} | {times[0]} | {times[1]} | {ratio} | {row.spread:.0%} | {target} | {met} |")
    dispatch = dispatch_rows(rows)
    if dispatch:
        out += [
            "",
            "## Dispatch overhead",
            "",
            "B0.2's second target, from the Stereon side of the rows above (ADR-0003, revised 2026-11-01): "
            "the median time per evaluation through `VisitBuiltin` over the same loop run through "
            "`VisitBuiltin` on a local copy of the geometry, which isolates what type erasure and dispatch "
            "cost. The ratio to the direct call on the concrete type is reported, not gated.",
            "",
            "| ID | Curve | Direct | Local copy | VisitBuiltin | VisitBuiltin / copy | VisitBuiltin / direct "
            "| Target | Met |",
            "| --- | --- | --- | --- | --- | --- | --- | --- | --- |",
            *dispatch,
        ]
    memory = counter_rows(rows)
    if memory:
        out += [
            "",
            "## Memory and copying",
            "",
            "Median over the repetitions of each counter. Live heap is the bytes the sheet holds in live "
            "allocations with the shape alive, measured the same way for both libraries (bench/Memory.hpp); "
            "pages copied are the pages of the edited snapshot not shared with the body (ADR-0004, ADR-0005). "
            "Stereon / OCCT below 100 % means Stereon uses less. The B2 rows' counters score each library "
            "against the closed forms (bench/IntersectCases.hpp): missed, spurious, inexact and unresolved "
            "cases, and max_deviation, the largest distance in mm of a sampled point from either surface.",
            "",
            "| ID | Measure | Stereon | OCCT | Stereon / OCCT | Target | Met |",
            "| --- | --- | --- | --- | --- | --- | --- |",
            *memory,
        ]
    notes = []
    for row in rows:
        counters = {lib: side.counters for lib, side in row.sides.items() if side.counters}
        for name in sorted({n for c in counters.values() for n in c if n.endswith("_mm")}):
            values = ", ".join(
                f"{statistics.median(c[name]):.17g} ({lib})" for lib, c in counters.items() if name in c
            )
            notes.append(f"- **{row.key}**, `{name}`: {values}.")
    if NOT_LIKE_FOR_LIKE & {row.key for row in rows}:
        notes.append(
            "- **Approximation is not like for like.** Stereon returns the fewest-pole least-squares cubic within "
            "the budget; OCCT's `GeomAPI_PointsToBSpline` also optimises parameters and continuity. "
            "Read the ratio as indicative."
        )
    if notes:
        out += ["", "## Notes", "", *notes]
    out.append("")
    return "\n".join(out)


# --- Self-test -----------------------------------------------------------------


def _entry(name: str, index: int, cpu_ns: float, items: int | None, **counters: float) -> dict:
    entry = {
        "name": name,
        "run_name": name,
        "run_type": "iteration",
        "repetitions": 3,
        "repetition_index": index,
        "threads": 1,
        "iterations": 1000,
        "real_time": cpu_ns,
        "cpu_time": cpu_ns,
        "time_unit": "ns",
    }
    if items is not None:
        entry["items_per_second"] = items / (cpu_ns * 1e-9)
    entry.update(counters)
    return entry


def _aggregate(name: str, cpu_ns: float) -> dict:
    return {"name": f"{name}_median", "run_name": name, "run_type": "aggregate", "aggregate_name": "median",
            "cpu_time": cpu_ns, "time_unit": "ns"}


def self_test() -> int:
    n = 4096
    benchmarks = [
        # A 2x lead, median taken from three repetitions, the aggregate ignored.
        _entry("B1.1/CurveD0/cubic/Stereon", 0, 100 * n, n),
        _entry("B1.1/CurveD0/cubic/Stereon", 1, 90 * n, n),
        _entry("B1.1/CurveD0/cubic/Stereon", 2, 110 * n, n),
        _aggregate("B1.1/CurveD0/cubic/Stereon", 100 * n),
        _entry("B1.1/CurveD0/cubic/OCCT", 0, 200 * n, n),
        _entry("B1.1/CurveD0/cubic/OCCT", 1, 190 * n, n),
        _entry("B1.1/CurveD0/cubic/OCCT", 2, 500 * n, n),  # a stray slow repetition; the median ignores it
        # Parity, one item per iteration, no items counter.
        _entry("B1.5/BezierDecomposition/Stereon", 0, 22_900, None),
        _entry("B1.5/BezierDecomposition/OCCT", 0, 24_000, None),
        # OCCT ahead, with a counter that the notes report.
        _entry("B1.6/ArcLength/rational-cubic/Stereon", 0, 200_000, 1, length_mm=111.80161013322777),
        _entry("B1.6/ArcLength/rational-cubic/OCCT", 0, 150_000, 1, length_mm=111.80161013322775),
        # Not like for like, in milliseconds, quoted per fit although the harness counts 1000 points.
        _entry("B1.4/Approximation/1000/Stereon", 0, 3.8e6, 1000),
        _entry("B1.4/Approximation/1000/OCCT", 0, 141e6, 1000),
        # An unknown twin and a benchmark without a twin.
        _entry("B9.9/Mystery/Stereon", 0, 10, None),
        _entry("B9.9/Mystery/OCCT", 0, 10, None),
        _entry("B1.1/Lonely/Stereon", 0, 10, None),
        _entry("Unpaired/thing", 0, 10, None),
    ]
    rows = read_rows({"benchmarks": benchmarks})
    assert [row.key for row in rows] == sorted(row.key for row in rows), "rows are sorted by key"
    by_key = {row.key: row for row in rows}

    cubic = by_key["B1.1/CurveD0/cubic"]
    assert len(cubic.sides["Stereon"].per_item_ns) == 3, "aggregates must be skipped"
    assert abs(cubic.sides["Stereon"].median - 100) < 1e-9
    assert abs(cubic.sides["OCCT"].median - 200) < 1e-9
    assert verdict(cubic) == ("2.0", "yes"), verdict(cubic)
    assert abs(cubic.spread - 1.5) < 1e-9, cubic.spread  # the 500 ns repetition against a 200 ns median

    bezier = by_key["B1.5/BezierDecomposition"]
    assert format_time(bezier.sides["Stereon"].median) == "22.9 µs"
    assert verdict(bezier) == ("1.05", "parity"), verdict(bezier)

    length = by_key["B1.6/ArcLength/rational-cubic"]
    assert verdict(length) == ("0.75", "no"), verdict(length)
    assert length.sides["OCCT"].counters == {"length_mm": [111.80161013322775]}

    approx = by_key["B1.4/Approximation/1000"]
    assert verdict(approx) == ("37", "see note (not like for like)"), verdict(approx)
    assert format_time(approx.sides["Stereon"].median) == "3.8 ms"
    assert format_time(approx.sides["OCCT"].median) == "141 ms"

    assert verdict(by_key["B1.1/Lonely"]) == ("—", "no OCCT run")
    assert "Unpaired/thing" not in by_key and "Unpaired" not in by_key
    assert row_label("B9.9/Mystery") == ("B9.9", "Mystery", "≥ parity")

    assert format_time(94.4) == "94.4 ns" and format_time(999.6) == "1 µs" and format_time(0.34e6) == "340 µs"
    assert format_ratio(0.88) == "0.88" and format_ratio(1.15) == "1.15" and format_ratio(1.96) == "1.96"
    assert format_ratio(2.04) == "2.0" and format_ratio(3.44) == "3.4" and format_ratio(36.6) == "37"

    machine = read_machine("cpu=Intel Core i5-10210U\ncpus=4\nno equals sign here\nocct_tag=V8_0_1\n=empty key\n")
    assert machine == {"cpu": "Intel Core i5-10210U", "cpus": "4", "occt_tag": "V8_0_1"}

    report = render(rows, machine, "Test report")
    assert "| CPU | Intel Core i5-10210U |" in report
    assert "| B1.1 | Curve D0, cubic, 24 poles | 100 ns | 200 ns | 2.0 | 150% | ≥ parity | yes |" in report
    assert "`length_mm`: 111.80161013322777 (Stereon), 111.80161013322775 (OCCT)" in report
    assert "not like for like" in report
    _self_test_topology()
    _self_test_elapsed()
    _self_test_dispatch()
    print("bench_report.py: self-test passed")
    return 0


def _self_test_topology() -> None:
    """The B0 rows: the size Google Benchmark appends, the 5x target, the counter gates, several files."""
    assert split_name("B0.3/FacesOfEdges/OCCT/1000000") == ("B0.3/FacesOfEdges/1000000", "OCCT")
    assert split_name("B1.4/Interpolation/1000/Stereon") == ("B1.4/Interpolation/1000", "Stereon")
    assert split_name("B0.3/FacesOfEdges/1000000") is None
    ms = 1e6
    first = {"benchmarks": [
        # 6x on one query (met), 3x on the other (not met).
        _entry("B0.3/FacesOfEdges/Stereon/1000000", 0, 400 * ms, None),
        _entry("B0.3/FacesOfEdges/OCCT/1000000", 0, 2400 * ms, None),
        _entry("B0.3/EdgesOfVertices/Stereon/1000000", 0, 1000 * ms, None),
        _entry("B0.3/EdgesOfVertices/OCCT/1000000", 0, 3000 * ms, None),
        # OCCT only, informational.
        _entry("B0.3/AncestorMap/OCCT/1000000", 0, 2300 * ms, None),
    ]}
    second = {"benchmarks": [
        # Memory: the counters' medians, 25 % of OCCT; the build time is not reported.
        _entry("B0.4/HeapPerFace/Stereon/1000000", 0, 900 * ms, None, heap_bytes_per_face=100.0),
        _entry("B0.4/HeapPerFace/Stereon/1000000", 1, 900 * ms, None, heap_bytes_per_face=120.0),
        _entry("B0.4/HeapPerFace/Stereon/1000000", 2, 900 * ms, None, heap_bytes_per_face=90.0),
        _entry("B0.4/HeapPerFace/OCCT/1000000", 0, 15000 * ms, None, heap_bytes_per_face=400.0),
        # Copying: 0.2 % of the body (met); the 100 edits at 1.3x (not met).
        _entry("B0.5/DeleteFace/Stereon/1000000", 0, 50 * ms, None, copied_fraction=0.002),
        _entry("ADR-0005/EditSequence/Stereon/1000000", 0, 9000 * ms, None, memory_ratio=1.3),
    ]}
    rows = read_rows(merge_results([first, second]))
    by_key = {row.key: row for row in rows}
    assert verdict(by_key["B0.3/FacesOfEdges/1000000"]) == ("6.0", "yes")
    assert verdict(by_key["B0.3/EdgesOfVertices/1000000"]) == ("3.0", "no")
    assert verdict(by_key["B0.3/AncestorMap/1000000"]) == ("—", "—")
    assert verdict(by_key["ADR-0005/EditSequence/1000000"]) == ("—", "—")
    assert by_key["B0.4/HeapPerFace/1000000"].sides["Stereon"].counter("heap_bytes_per_face") == 100.0
    memory = counter_rows(rows)
    assert "| B0.4 | Live heap per face, 10⁶ faces | 100 B | 400 B | 25% | < 50% of OCCT | yes |" in memory
    assert "| B0.5 | Pages copied, one face deleted, 10⁶ faces | 0.200% | — | — | < 1% of body | yes |" in memory
    assert any("1.300×" in line and line.endswith("| < 1.2× | no |") for line in memory), memory
    report = render(rows, {}, "Topology")
    assert "## Memory and copying" in report
    assert "Faces of every edge, 10⁶ faces" in report
    assert "Build the sheet" not in report  # no SheetBuild entries in this run
    assert "| B0.4 | " not in report.split("## Memory and copying")[0], "B0.4 build times stay out"


def _self_test_elapsed() -> None:
    """B2 rows are read as elapsed time, whatever the calling thread's CPU time says; others are not."""
    def pair(key: str, items: int | None) -> dict:
        """Stereon: 40 ms on the clock, 10 ms of it on the calling thread. OCCT: 8 ms on one thread."""
        stereon = _entry(f"{key}/Stereon", 0, 10e6, items) | {"real_time": 40e6}
        return {"benchmarks": [stereon, _entry(f"{key}/OCCT", 0, 8e6, items)]}
    for items in (12, None):
        per = items or 1
        (b2,) = read_rows(pair("B2.2/SSI/nurbs-cylinder-cylinder", items))
        assert math.isclose(b2.sides["Stereon"].median, 40e6 / per), b2
        assert math.isclose(b2.sides["OCCT"].median, 8e6 / per), b2
        assert math.isclose(b2.ratio, 0.2), b2
        (b1,) = read_rows(pair("B1.1/CurveD0/cubic", items))
        assert math.isclose(b1.sides["Stereon"].median, 10e6 / per), b1
    idle = _entry("B2.2/SSI/nurbs-cylinder-cylinder/Stereon", 0, 10e6, 12) | {"cpu_time": 0.0}
    assert math.isnan(per_item_ns(idle, "B2.2/SSI/nurbs-cylinder-cylinder"))


def _self_test_dispatch() -> None:
    """B0.2: the Dispatch row must beat OCCT outright, and VisitBuiltin is held to 1.1x of the same
    loop on a local copy, its ratio to the direct call reported."""
    n = 65536
    # The rows fix their iterations, which Google Benchmark appends to the name.
    assert split_name("B0.2/Direct/line/OCCT/iterations:1526") == ("B0.2/Direct/line", "OCCT")
    assert split_name("B0.3/FacesOfEdges/OCCT/1000000/min_time:0.5") == ("B0.3/FacesOfEdges/1000000", "OCCT")
    rows = read_rows({"benchmarks": [
        # Line: VisitBuiltin 1.05x direct (met) and 1.04x faster than OCCT's virtual call, which is
        # within the parity band but still a lead (met).
        _entry("B0.2/Direct/line/Stereon", 0, 2.0 * n, n, sum_x_mm=1.5),
        _entry("B0.2/Direct/line/OCCT", 0, 2.4 * n, n, sum_x_mm=1.5),
        _entry("B0.2/Dispatch/line/Stereon", 0, 2.1 * n, n),
        _entry("B0.2/Dispatch/line/OCCT", 0, 2.184 * n, n),
        _entry("B0.2/DispatchCopy/line/Stereon", 0, 2.0 * n, n),
        # Circle: VisitBuiltin 1.2x the copy (not met) and slower than OCCT (not met).
        _entry("B0.2/Direct/circle/Stereon", 0, 10.0 * n, n),
        _entry("B0.2/DispatchCopy/circle/Stereon", 0, 10.0 * n, n),
        _entry("B0.2/Dispatch/circle/Stereon", 0, 12.0 * n, n),
        # B-spline: 1.28x the direct call but 1.0x the copy (met; the direct ratio is reported).
        _entry("B0.2/Direct/bspline/Stereon", 0, 12.6 * n, n),
        _entry("B0.2/DispatchCopy/bspline/Stereon", 0, 16.2 * n, n),
        _entry("B0.2/Dispatch/bspline/Stereon", 0, 16.1 * n, n),
        _entry("B0.2/Dispatch/circle/OCCT", 0, 11.0 * n, n),
        _entry("B0.2/Virtual/circle/Stereon", 0, 13.0 * n, n),
        _entry("B0.2/Virtual/circle/OCCT", 0, 11.0 * n, n),
    ]})
    by_key = {row.key: row for row in rows}
    assert verdict(by_key["B0.2/Dispatch/line"]) == ("1.04", "yes"), verdict(by_key["B0.2/Dispatch/line"])
    assert verdict(by_key["B0.2/Dispatch/circle"]) == ("0.92", "no")
    assert verdict(by_key["B0.2/Direct/line"]) == ("1.20", "—")
    assert verdict(by_key["B0.2/Virtual/circle"]) == ("0.85", "—")
    dispatch = dispatch_rows(rows)
    assert dispatch == [
        "| B0.2 | line | 2 ns | 2 ns | 2.1 ns | 1.05× | 1.05× | ≤ 1.10× | yes |",
        "| B0.2 | circle | 10 ns | 10 ns | 12 ns | 1.20× | 1.20× | ≤ 1.10× | no |",
        "| B0.2 | cubic B-spline | 12.6 ns | 16.2 ns | 16.1 ns | 0.99× | 1.28× | ≤ 1.10× | yes |",
    ], dispatch
    report = render(rows, {}, "Dispatch")
    assert "## Dispatch overhead" in report
    assert "| B0.2 | VisitBuiltin against OCCT's virtual call, line | 2.1 ns | 2.18 ns | 1.04 | " in report
    assert "`sum_x_mm`: 1.5 (Stereon), 1.5 (OCCT)" in report


# --- Main ------------------------------------------------------------------------


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("results", nargs="*", type=Path,
                        help="Google Benchmark JSON output of stereon_occt_bench, one file per invocation")
    parser.add_argument("--machine", type=Path, help="key=value lines describing the machine and the builds")
    parser.add_argument("--out", type=Path, help="write the Markdown report here instead of standard output")
    parser.add_argument("--title", default="Phase 1 benchmark report — curves and surfaces (B1.1–B1.6)")
    parser.add_argument("--self-test", action="store_true", help="run the built-in checks and exit")
    args = parser.parse_args()

    if args.self_test:
        return self_test()
    if not args.results:
        parser.error("a results file is required (or --self-test)")

    results = merge_results([json.loads(path.read_text(encoding="utf-8")) for path in args.results])
    machine = read_machine(args.machine.read_text(encoding="utf-8")) if args.machine else {}
    rows = read_rows(results)
    if not rows:
        names = ", ".join(str(path) for path in args.results)
        print(f"bench_report.py: no Stereon/OCCT twins in {names}", file=sys.stderr)
        return 1
    repetitions = {len(side.per_item_ns) for row in rows for side in row.sides.values()}
    machine.setdefault("repetitions", ", ".join(str(r) for r in sorted(repetitions)))
    report = render(rows, machine, args.title)
    if args.out:
        args.out.write_text(report, encoding="utf-8")
    else:
        sys.stdout.buffer.write(report.encode("utf-8"))  # the report is UTF-8 whatever the console is
    return 0


if __name__ == "__main__":
    sys.exit(main())
