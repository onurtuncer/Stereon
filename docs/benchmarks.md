# Benchmarks against OpenCASCADE

Stereon is measured against OpenCASCADE (OCCT) on **speed, memory and robustness**, phase by phase. A speed result only counts when both kernels produce a valid result for the same case; failures are reported separately as a robustness score.

## Methodology

- **Same machine, pinned versions.** OCCT built from a pinned tag in Release mode with the same compiler (GCC 16) and flags (`-O2`, LTO off for both, same `-march`). Versions are recorded in every report.
  The pin lives in `tools/occt/build_occt.sh` (OCCT `V8_0_1`, commit `b8f597c`, modelling modules only), which CI runs and caches; each install records its tag, commit and compiler in `stereon-occt-build.txt`. The OCCT build uses CMake's Release flags; matching them to Stereon's benchmark flags is part of the benchmark harness.
- **Fair parallelism.** Each benchmark runs single-threaded and at 8 threads. OCCT's parallel switches are enabled where they exist (`BOPAlgo_Options::SetRunParallel`, `BRepMesh_IncrementalMesh` parallel flag, `OSD_ThreadPool`).
- **Repetitions and spread.** The reference workflow (`.github/workflows/occt-reference.yml`) runs each curve and surface benchmark 15 times and each topology benchmark 5 times, both libraries interleaved at random on the same runner, and reports the median with the spread (the largest deviation of any repetition from its median); a row whose spread is large is re-run, not quoted. Cold (first-run) time is reported separately for I/O benchmarks. *Revised 2026-10-31 and approved by the owner the same day:* this line first asked for the median and p95 of ≥ 20 warm runs, which no reference run produced; the committed reports record 5 and 15 repetitions with the spread. The revision documents the protocol in use, now the protocol of record. On a shared hosted runner the host's variation between runs, up to about 1.5× in absolute time on both sides, bounds the precision, not the repetition count, so ratios are read within one run and within 10 % of 1 as parity.
- **CPU time and elapsed time.** B0 and B1 rows run on one thread and are read as CPU time. B2 rows are read as elapsed time, for both libraries. Google Benchmark's CPU time covers only the calling thread, while a Stereon intersection may hand work to the Context's worker pool (ADR-0007, #464), so CPU time would leave that work out and overstate the speed. The results files hold both times, and `tools/bench_report.py` picks the one to use (`ELAPSED_PREFIXES`). B2 figures published before this rule are CPU time.
- **Release gates.** A rendered report is not a verdict. `tools/check_release_benchmarks.py` reads the same results and decides every gate a release needs on the full-precision medians (0.899 is below the parity band's 0.90, 1.984 below 2): `PASS`, `FAIL`, `INCONCLUSIVE` (the row's spread exceeds 10 % and its margin to the target is within the spread), `MISSING` (a row, a library's twin, the machine record's commit or comparator build, or B1.3's convergence evidence), `INVALID` (a timing that is not a positive finite number, or fewer repetitions than the protocol's), and, never gating, `REPORTED` and `NOT_COMPARABLE` (B1.4's approximation, where OCCT also optimises parameters and continuity). A row whose libraries disagree on their result counters (`*_mm`) fails: a speed ratio only counts for the same computation. It writes a JSON verdict tied to the commit and the OCCT build and a table, on every reference run; dispatched with `release_candidate`, the run fails unless every gate passes. An `INCONCLUSIVE` gate is re-measured by a new run on the same commit, and every run is kept and cited.
- **Release evidence validation.** An explicit benchmark error fails `Run/BenchmarkErrors` even when enough successful repetitions remain; an explicit false error flag is a valid sample. Memory and copying gates require the same five repetitions as the topology timing rows, on each side used by the gate, with a finite non-negative counter in every repetition. B1.3 requires the declared `b13-v1` corpus (seed `20261101`, allowance `1e-9`), at least 10 000 cases each for curves and surfaces, with equal case counts as produced by the runner. Counts must be non-negative integers, successes and incorrect successes must partition each kind, and the totals must equal their subtotals. Missing identity, malformed counts and short exploratory runs are `INVALID`, not release evidence. The convergence rate is computed from these validated counts; the reported confidence bound does not replace the empirical gate. `python tools/test_release_benchmarks.py` exercises these cases and the CLI's report-only and `--enforce` exit behaviour in Lint and CTest.
- **Correctness gate.** Every result is checked: Stereon with its validity checker, OCCT with `BRepCheck_Analyzer`. Volumes/areas compared with `BRepGProp` and analytic values. Mismatches > 1e-6 relative are flagged, not averaged in.
- **Robustness score.** For each corpus: % valid results, % structured errors (Stereon `KernelError`, OCCT `IsDone() == false` or exception), % *silently invalid* results. The last must be 0% for Stereon.
- **Memory.** Peak RSS and retained bytes per entity (heap profiler), measured after the operation.
- **Harness.** Google Benchmark for micro-benchmarks; a corpus runner for operation-level benchmarks; results stored per commit and plotted as trends. OCCT↔Stereon geometry is exchanged through the native-format bridge (see ADR-0004 prior art: `BRepGraph` tables can feed it).

## Datasets

| Corpus | Used for |
| --- | --- |
| Synthetic generators (random primitives, patterned arrays, near-tangent and coincident placements) | Booleans, classification, stress at scale |
| SSI corpus (≥ 500 surface pairs, ADR-0010) | Intersection speed and completeness |
| ABC dataset sample, Fusion 360 Gallery | Real parts: booleans, tessellation, healing |
| NIST CAD test models | STEP import/export |
| Large bodies (10⁵–10⁶ faces) | Adjacency, memory, snapshots, tessellation scaling |

## Benchmark list

### Phase 0 — foundations

| ID | Benchmark | OCCT counterpart | Metric | Target |
| --- | --- | --- | --- | --- |
| B0.1 | Robust `Orient3D` on random and near-degenerate points | Plain floating-point determinant (OCCT has no exact predicate) | ns/call; inconsistency count | ≤ 1.5× naive cost, 0 inconsistencies |
| B0.2 | Curve dispatch: 10⁸ evaluations, line/circle/cubic B-spline | `Geom_Curve::EvalD0` through `occ::handle` | ns/eval | `VisitBuiltin` ≤ 1.1× the same loop through `VisitBuiltin` on a local copy of the geometry (`B0.2/DispatchCopy`; ADR-0003, revised 2026-11-01), and faster than OCCT's virtual call; the ratio to the direct call on the concrete type is reported, not gated; the virtual fallback adds ≤ 5 ns per call over the same local copy (ADR-0003, revised 2026-11-02), its excess over the direct call reported |
| B0.3 | Adjacency on a 10⁶-face body: faces of each edge, edges of each vertex | `TopExp::MapShapesAndAncestors`; also `BRepGraph` relation queries | total time; memory | ≥ 5× faster than `TopExp`; report vs `BRepGraph` |
| B0.4 | Memory per entity | Same body as `TopoDS` and as `BRepGraph` | bytes/face, bytes/edge | < 50% of `TopoDS` |
| B0.5 | Copy / snapshot after editing one face of a 10⁶-face body | `BRepBuilderAPI_Copy`; `BRepGraph_Copy` | time; bytes copied | < 1% of body copied |

### Phase 1 — curves and surfaces

| ID | Benchmark | OCCT counterpart | Metric | Target |
| --- | --- | --- | --- | --- |
| B1.1 | NURBS curve/surface evaluation (D0–D2), degrees 2–7 | `Geom_BSplineSurface::D0/D1/D2` | ns/eval | ≥ parity; fast SIMD batch (`EvalAllFast`) ≥ 2× `GeomGridEval_BSplineCurve`; the bit-identical batch (`EvalAll`) is reported without a target |
| B1.2 | Grid evaluation (e.g. 256×256) | `GeomGridEval_BSplineSurface` | points/s | ≥ parity |
| B1.3 | Point projection / inversion on NURBS surfaces | `GeomAPI_ProjectPointOnSurf`, `Extrema_ExtPS` | time; % converged; max error | ≥ parity, 99.99% convergence |
| B1.4 | Curve and surface fitting / interpolation | `GeomAPI_PointsToBSpline(Surface)`, `GeomAPI_Interpolate` | time; max deviation | ≥ parity at equal tolerance |
| B1.5 | Knot insertion, degree elevation, Bézier decomposition | `Geom_BSplineCurve::InsertKnot`, `IncreaseDegree`, `GeomConvert` | time | ≥ parity |
| B1.6 | Local properties (Frenet frame, principal curvatures), arc length, point at a length | `GeomLProp_CLProps`, `GeomLProp_SLProps`, `GCPnts_AbscissaPoint` | time; length agreement | ≥ parity at equal accuracy |

### Phase 2 — intersections

| ID | Benchmark | OCCT counterpart | Metric | Target |
| --- | --- | --- | --- | --- |
| B2.1 | Curve–curve, curve–surface intersection | `Geom2dAPI_InterCurveCurve`, `GeomAPI_IntCS` | time; branches found | no missed roots; speed ≥ 0.1 where OCCT is correct |
| B2.2 | Surface–surface intersection on the SSI corpus | `GeomAPI_IntSS` / `IntPatch` | time; missed / spurious branches; max deviation | 0 missed, 0 spurious; speed ≥ 0.1 where OCCT is correct |
| B2.3 | Analytic SSI (plane, quadric pairs) | `IntAna_QuadQuadGeo` (G, diagnostic); `GeomInt_IntSS` modelling-ready output (M, gated) | time; exactness | exact results; speed ≥ 0.1 on the qualified B2.M row where OCCT is correct (ADR-0060) |

[ADR-0060](adr/0060-equivalent-intersection-benchmarks.md), accepted on 2026-12-21, adds separately labelled geometry-only (G), modelling-ready (M: both pcurves and domain clipping) and common-assurance (C) comparison profiles. By the owner's decision of the same day, B2.3's speed gate is judged on the qualified B2.M rows of its six families, with the same 10x correctness-qualified ceiling. The raw `IntAna_QuadQuadGeo` timing stays reported as a G diagnostic. B2.1, B2.2 and B2.3's exactness gate are unchanged. Until a qualified M row exists for a family, that family's speed gate is MISSING, not PASS. No equivalent-output timings are claimed yet.

**B2.M, modelling-ready output.** The six rows `B2.M/SSI/<family>` score the
whole B2.3 Tier A manifest of each analytic family, time its comparable
cases, and carry the evidence the release checker requires of an M row
(`tools/check_release_benchmarks.py`, `m_evidence`).

- *Timed, Stereon:* the unchanged public `Intersect` with its certificate.
  Its result is the modelling-ready output, so nothing is added.
- *Timed, OCCT 8.0.1:* `GeomInt_IntSS` with the 3D curve and both
  approximations requested, the extraction of its curve handles,
  `GeomInt_IntSS::BuildPCurves` for a missing pcurve over a bounded range,
  then `GeomProjLib::Curve2d` for one still missing (the unbounded lines of
  the plane and cylinder families), and the result's destruction.
- *Untimed, once per case:* both answers are reduced to one neutral record
  (`bench/ModellingReady.hpp`) and scored against the case's own surfaces,
  charts and requested boxes. A branch keeps the library's own 3D curve and
  pcurves as evaluators on the library's own parameter; all three are
  evaluated at the same parameter, 65 parameters a branch.

A case is qualified for a library when its record fails none of these:

| Counter | Failure |
| --- | --- |
| `m_missing_pcurves` | a branch without one of its pcurves |
| `m_range_failures` | a pcurve not defined over the branch's range, or an unbounded branch where a requested box is bounded |
| `m_correspondence_failures` | the curve's point farther than the reach from a surface's point at the pcurve's parameters, at the same parameter |
| `m_domain_failures` | a pcurve outside the requested box (a periodic parameter may be on another lift) |
| `m_contact_failures` | an isolated point whose parameters on a surface give another point, or lie outside its box |
| `m_coverage_failures` | no answer; output the record cannot carry (OCCT's boundary curves); an overlap of the case without the regions it covers |
| `m_conversion_failures` | a library's output that did not convert or evaluate |

The reach is the tolerance both libraries were asked for, and no less than
the model resolution. `m_schema` is 2, `m_manifest_cases` the cases scored
and `m_qualified_cases` those that fail nothing, each for the row's own
library over the whole manifest.

*The comparable subset* (ADR-0060, the owner's decision of 2026-12-25).
Stereon must qualify every case. The cases OCCT's record also qualifies are
the comparable subset, `m_comparable_cases`: it is fixed before any timing,
and both libraries' timed loops run exactly those cases. The release checker
then decides the row:

| Verdict | When |
| --- | --- |
| MISSING | a library's row is absent, does not report the whole manifest under schema 2, or reports another subset than its twin; Stereon does not qualify every case; OCCT's subset is not the cases it qualifies, or a case left it with no failure counted |
| FAIL | Stereon's answer is incorrect or unresolved on a case; or Stereon is more than 10 times slower on the subset where OCCT is correct |
| REPORTED | the subset is less than half the manifest; or OCCT's answer is incorrect on a case of the subset |
| PASS | otherwise: Stereon at most 10 times slower on the subset |

The shape counters (`missed`, `spurious`, `inexact`, `unresolved`) are
Stereon's over the whole manifest and OCCT's over the subset; `cases` is the
manifest's count on both. Stereon's time on the whole manifest is the raw
B2.3 row of the same family, which times the same call.

The checks are sampled: they diagnose the form of the output and are not a
proof of it. The uniform bound and the completeness witness belong to
profile C, which does not exist yet. `GeomInt_IntSS` reports no overlap
region, so a case whose closed form is an overlap is a coverage failure on
OCCT's side, never an empty success. The record's obligations are tested in
`tests/intersect/ModellingReadyTests.cpp`: a closed-form record qualifies,
and an omitted pcurve, a shifted correspondence, a curve off the surface, an
uncovered range, a pcurve outside its box, a wrong contact, a missing
answer, uncarried output and a failed conversion are each rejected under
their own counter.

The first ADR-0060 implementation, **M0 native pcurve materialization**, is
deliberately diagnostic rather than a qualified M or C profile. The three
rows (plane–sphere, sphere–sphere and cylinder–sphere) use the same complete
B2.3 Tier A manifests. Stereon times its unchanged certified public call;
OCCT 8.0.1 requests 3D and both 2D curves from `GeomInt_IntSS`, extracts their
handles and attempts native `BuildPCurves` on missing bounded pcurves inside
the timed operation. Input conversion and diagnostic scoring are untimed.
The separate `native-pcurves.json` artifact includes the historical shape
scores, branch counts, missing pcurves, unsupported ranges, overlap candidates,
OCCT boundary curves, and sampled common-parameter residuals evaluated in
the original input chart at 65 points per bounded branch plus isolated points.
Sampling is not certification; no correspondence is inferred from proximity.
Overlap maps, general trimming, seam normalization, exact conversion bounds,
contact classification, continuous correspondence verification and the common
verifier remain outstanding. These rows must not be quoted as equivalent M/C
speed ratios or fed to the historical gate checker. Five interleaved repetitions
are diagnostic; the existing reference run and release requirements are intact.

The harness is `bench/IntersectBench.cpp` (Stereon, also in the trend) and `bench/occt/OcctIntersectBench.cpp` (OCCT), on the cases of `bench/IntersectCases.hpp`. B2.1 runs `corpus/planar-curves/` without its overlaps (lines and conics in one row, splines and rational arcs in another; OCCT at a tolerance of 1e-9) and 64 lines each through the exact rational NURBS sphere and cylinder of `corpus/nurbs-ssi/`, whose roots are a quadratic's. B2.2 runs `corpus/nurbs-ssi/` and `corpus/curved-ssi/` by family, coincident surfaces left out because `GeomAPI_IntSS` has no overlap outcome; OCCT through `GeomInt_IntSS` with `GeomAPI_IntSS`'s arguments, which also returns isolated points, at the case's tolerance. B2.3 runs `corpus/analytic-ssi/`'s Tier A pairs by pair. A row's iteration intersects each of its cases once, so its time is per case, and "faster on median" is read as the row's median over the protocol's repetitions. Each library's answers are scored once, outside the timed loop, against the closed forms: missed and spurious roots or branches (B2.1 gates missed, B2.2 both), configurations not exact (B2.3), and, reported, cases left unresolved (a refusal, `IsDone()` false or an exception) and the largest distance of a sampled point from either surface. The correctness gates are Stereon's; OCCT's counters are shown beside them.

Speed in Phase 2 is relaxed for v0.2 by the owner's decisions of 2026-11-26 and 2026-12-06, in place of the parity and "faster" targets first set here. A row's speed is gated only where OCCT is correct on it in the same run: none missed, none spurious, none inexact and none unresolved. There, OCCT / Stereon must be at least 0.1 on medians, so Stereon is at most ten times slower. A row where OCCT misses, adds, misplaces or refuses an answer is timed and reported, never gated, and a row without OCCT's scores cannot pass. Stereon's own correctness gates apply to every row either way. `tools/bench_report.py` (`B2_SPEED_FLOOR`, `OCCT_CORRECTNESS`) and `tools/check_release_benchmarks.py` implement the rule.

### Phase 3 — topology and construction

| ID | Benchmark | OCCT counterpart | Metric | Target |
| --- | --- | --- | --- | --- |
| B3.1 | Primitives, extrude, revolve, sweep, loft | `BRepPrimAPI_*`, `BRepOffsetAPI_MakePipeShell`, `BRepOffsetAPI_ThruSections` | time; validity | ≥ parity, 100% valid |
| B3.2 | Validity check of large bodies | `BRepCheck_Analyzer` | time | ≥ 3× faster |
| B3.3 | Mass properties (volume, area, centroid, inertia) | `BRepGProp::VolumeProperties` | time; error vs analytic | ≥ parity, 1e-10 relative |
| B3.4 | Sewing a face soup | `BRepBuilderAPI_Sewing` | time; % closed shells | ≥ parity |
| B3.5 | Native save / load of 10⁶-face body | `BinTools` / `BRepTools::Write` | MB/s; file size | load < 1 s, ≥ 3× faster |

### Phase 4 — booleans (the headline benchmark)

| ID | Benchmark | OCCT counterpart | Metric | Target |
| --- | --- | --- | --- | --- |
| B4.1 | Union/cut/common on the 5 000-case corpus | `BRepAlgoAPI_Fuse/Cut/Common` | robustness score; median and p95 time | ≥ 99.5% valid, 0% silently invalid, faster median |
| B4.2 | Degenerate cases: coincident faces, tangent contact, shared edges | same | robustness score | ≥ 99% valid |
| B4.3 | Patterned arrays (e.g. plate minus 10⁴ holes) | same, with `SetRunParallel(true)` | time vs count; 1 and 8 threads | ≥ 5× speed-up at 8 threads |
| B4.4 | Point-in-solid classification | `BRepClass3d_SolidClassifier` | queries/s; errors | ≥ parity, 0 misclassifications |
| B4.5 | Tolerance growth after booleans | same | max and mean edge/vertex tolerance after N chained booleans | no unlogged growth; lower than OCCT |
| B4.6 | Determinism | same | output identical across thread counts | identical (OCCT reported for information) |

### Phase 5 — tessellation and exchange

| ID | Benchmark | OCCT counterpart | Metric | Target |
| --- | --- | --- | --- | --- |
| B5.1 | Display tessellation at fixed chordal/angular tolerance | `BRepMesh_IncrementalMesh` | triangles/s; triangle count; max chordal error | ≥ parity speed, ≤ triangle count at equal error |
| B5.2 | Analysis-grade watertight mesh | `BRepMesh` + check | % watertight; quality (min angle) | 100% watertight |
| B5.3 | STEP AP242 import | `STEPControl_Reader` (+ `ShapeFix_Shape`) | MB/s; % valid solids | ≥ parity speed, ≥ 95% valid |
| B5.4 | STEP export | `STEPControl_Writer` | MB/s; round-trip fidelity | ≥ parity |
| B5.5 | Healing | `ShapeFix_Shape`, `ShapeUpgrade` | % repaired; tolerance after repair | ≥ parity |
| B5.6 | Minimum distance between shapes | `BRepExtrema_DistShapeShape` | time; error | ≥ parity |
| B5.7 | B-rep to tri-dexel conversion (ADR-0044) on identical grids | `IntCurvesFace_ShapeIntersector` per ray; `BRepMesh` + ray casting for information | rays/s at 1 and 8 threads; peak memory; endpoint error; unresolved and silently wrong rays | ≥ 3× at 8 threads at equal endpoint accuracy, 0 silently wrong |

### Phase 6 — blends and advanced modelling

| ID | Benchmark | OCCT counterpart | Metric | Target |
| --- | --- | --- | --- | --- |
| B6.1 | Constant-radius fillets on edge chains | `BRepFilletAPI_MakeFillet` | robustness score; time | ≥ 95% valid, ≥ OCCT success rate |
| B6.2 | Chamfers | `BRepFilletAPI_MakeChamfer` | robustness score; time | ≥ parity |
| B6.3 | Shelling / thickening | `BRepOffsetAPI_MakeThickSolid` | robustness score; time | ≥ OCCT success rate |
| B6.4 | Shape sensitivities | none in OCCT (finite differences used as baseline) | time vs finite differences; accuracy | ≥ 5× faster than FD, matches FD |

## Reporting

- One report per release gate, stored in `bench/reports/`, with OCCT version, hardware, and the full table above.
- The report of a release gate is a **reference run**: the `OCCT reference run` workflow (`.github/workflows/occt-reference.yml`) on the reference image, `gcc:16.2` on a GitHub-hosted `ubuntu-24.04` runner, against the cached OCCT pin. It uploads the raw JSON, the machine record and the report that `tools/bench_report.py` renders; the release commits that report. Runs on a developer's machine are development runs and say so.
- For v0.2 the speed gate is decided by a reference run on an AMD EPYC 7763, the CPU of v0.1's run of record (owner's decision, 2026-12-28). GitHub assigns the hosted CPU, so a run that qualifies a release (a push to `release/v0.2*`, a `v0.2*` tag, or a dispatch with `release_candidate`) checks it first and stops within minutes on any other, with nothing measured: re-run the job until it lands there. A run that did land there is the result, pass or fail, and is not repeated for a better one. Runs on other CPUs from `main` and pull requests are reported and do not decide the gate.
- The trend between releases is kept by the `Benchmarks` workflow (`.github/workflows/bench.yml`): on every push to main, `stereon_bench` with five repetitions, recorded by `tools/bench_trend.py` on the `bench-data` branch, compared with the run before and plotted on the trend page published with the manual (`benchmarks/trend/`). Stereon only, and never a gate: the runner differs between runs.
- The cost of the derivative products is in the same trend: `bench/SensitivityBench.cpp` times `IntersectJvp` and `IntersectVjp` beside the intersection they differentiate, for six pairs (`Sensitivity/…/Primal`, `/Jvp`, `/Vjp`). Reported, never gated (owner's decision, 2027-01-01): it is the baseline for v0.3.
- Release notes quote only benchmarks whose correctness gate passed on both kernels.
- A regression of > 10% in any Stereon benchmark between commits blocks the merge unless explained in the PR.

### M5 splitting edits

`B0.5/SplitEdge/Stereon` and `B0.5/SplitFace/Stereon` use the existing
10,000- and 1,000,000-face sheet fixtures and report elapsed time, copied
pages, copied fraction and heap delta through the same `OneEdit` harness.
The edge case splits a shared interior edge and all its radial uses; the face
case inserts a diagonal. Run these in the native benchmark configuration
before accepting ADR-0005's copying targets. No measurements are recorded yet.

`ADR-0005/EditSequence/Stereon` now includes 25 edits of each of the four
kinds, on distinct original faces, and reports the maximum per-edit copied
fraction as well as the combined snapshot memory ratio. The earlier two-kind
measurements do not qualify this expanded sequence.


## Diagnostic SSI stage attribution (ADR-0043, #155)

The existing private Tracy adapter is enabled only by
`STEREON_ENABLE_PROFILING=ON`. Build the `gcc16-profile` preset with
`-DSTEREON_BUILD_BENCH=ON`, connect a compatible local Tracy collector and
run the analytic SSI benchmark. Once the per-fixture harness of #394 is
available, set `STEREON_ATTRIBUTE_ANALYTIC_PAIR=sphere-sphere` and filter
`^Attribution/analytic-ssi/sweep-sphere-sphere-internal/in-10tol-tol-1e-2-origin$`
(or the corresponding far-origin or separated fixture). Compare with the
unprofiled benchmark using matching optimization settings. The aggregate
B2.3 sphere-sphere row also exercises these scopes without #394.

The nested zones distinguish dispatch, meridian classification, circle
construction, seam splitting, pcurves A and B (on fitted pieces), sampling,
interpolation, clipping, branch construction/certification, and the full
deviation certificate and subdivision. The two final branch certificates
are sequential child zones of the branch scope, in operand order; fitted
pcurve certificates occur inside the corresponding pcurve zone. Do not sum
inclusive times of nested zones as exclusive times.

Plots are observational samples, not global cumulative counts. An oval fit
reports the attempted interval count (32, 64, etc.). A subdivision reports
starting, visited, accepted and split spans once per invocation; visited
includes a failing terminal span, which is neither accepted nor split.
Outcome codes: 0 success, 1 witnessed deviation, 2 budget exhausted, 3 no
representable midpoint (budget takes precedence). Closed-form success is
reported separately; invalid/unsupported inputs may leave before bisection.
Plots are process-wide Tracy series, so use a single serial fixture when
correlating them with zones. Maximum depth, separate final result assembly
and per-fixture capture analysis are follow-ups. No modelling decision reads
profiling state. No timings from an instrumented run qualify the B2 gate.

For P0.3, the capture also includes the two aggregate B2.3 workloads
even when fixture registration is available. The analytical parallel
outcome plot reports 0 for success, 1 for a rejected normalized-map
proof, 2 for a rejected midpoint evaluation, 3 for a rejected canonical
line, and 4 for a rejected stored-line certificate. The oval fit
outcome plot reports 0 for acceptance, 1 for certificate failure or
error, and 2 for an unavailable interpolant. The accepted interval
count identifies the successful refinement level. The per-attempt zone
and separate certificate reuse/recompute zones expose repeated work;
compare self times and invocation counts before choosing an optimization.
These are diagnostic measurements, not uninstrumented B2 timing evidence.
