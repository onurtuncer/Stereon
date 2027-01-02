# Stereon

[![Linux](https://github.com/onurtuncer/Stereon/actions/workflows/linux.yml/badge.svg?branch=main)](https://github.com/onurtuncer/Stereon/actions/workflows/linux.yml)
[![Windows](https://github.com/onurtuncer/Stereon/actions/workflows/windows.yml/badge.svg?branch=main)](https://github.com/onurtuncer/Stereon/actions/workflows/windows.yml)
[![macOS](https://github.com/onurtuncer/Stereon/actions/workflows/macos.yml/badge.svg?branch=main)](https://github.com/onurtuncer/Stereon/actions/workflows/macos.yml)
[![Lint](https://github.com/onurtuncer/Stereon/actions/workflows/lint.yml/badge.svg?branch=main)](https://github.com/onurtuncer/Stereon/actions/workflows/lint.yml)
[![Python](https://github.com/onurtuncer/Stereon/actions/workflows/python.yml/badge.svg?branch=main)](https://github.com/onurtuncer/Stereon/actions/workflows/python.yml)
[![Benchmarks](https://github.com/onurtuncer/Stereon/actions/workflows/bench.yml/badge.svg?branch=main)](https://github.com/onurtuncer/Stereon/actions/workflows/bench.yml)
[![OCCT reference run](https://github.com/onurtuncer/Stereon/actions/workflows/occt-reference.yml/badge.svg?branch=main)](https://github.com/onurtuncer/Stereon/actions/workflows/occt-reference.yml)
[![Docs](https://github.com/onurtuncer/Stereon/actions/workflows/deploy-docs.yml/badge.svg?branch=main)](https://onurtuncer.github.io/Stereon/)
[![codecov](https://codecov.io/gh/onurtuncer/Stereon/branch/main/graph/badge.svg)](https://codecov.io/gh/onurtuncer/Stereon)
[![License: MPL 2.0](https://img.shields.io/badge/License-MPL_2.0-brightgreen.svg)](LICENSE)
[![C++26](https://img.shields.io/badge/C%2B%2B-26-blue.svg)](docs/adr/0016-cpp26-adoption-and-contracts.md)

**A modern C++26 boundary-representation (B-rep) geometric modeling kernel.**

Stereon is an open-source solid modeling kernel: NURBS and analytic geometry, B-rep topology, robust Boolean operations, STEP data exchange, watertight meshing for analysis and certified queries for machining. It is built from scratch on C++26 with value semantics, type-erased geometry and thread safety by construction.

> **Status: pre-alpha, version 0.2.0, the v0.2 "Intersections" release; v0.3 "Solids" comes next.** Phase 0 (foundations) is complete and the gates of v0.1 and v0.2 are met ([v0.2 release report](docs/planning/v0.2-release-report.md), [v0.1](docs/planning/v0.1-release-report.md)). APIs change between minor versions until 1.0, and nothing here is ready for production use. See the [roadmap](#roadmap) for what exists today and what comes next.

---

## The name

*Stereon* (στερεόν) is the ancient Greek word for "a solid": the neuter of *stereós*, "firm, solid". It is the word Euclid uses in the *Elements*, where Books XI–XIII treat solid geometry. Book XI opens with two definitions:

> Στερεόν ἐστι τὸ μῆκος καὶ πλάτος καὶ βάθος ἔχον. Στερεοῦ δὲ πέρας ἐπιφάνεια.
>
> *A solid is that which has length, breadth and depth. And the boundary of a solid is a surface.*
>
> — Euclid, *Elements* XI, Defs. 1–2 (ed. J. L. Heiberg, *Euclidis Elementa*, vol. IV, Leipzig: Teubner, 1885)

The second definition is the idea behind boundary representation: a solid is fully described by the surfaces that bound it. That is how Stereon models shapes. The same root survives in *stereometry*, the old name for the measurement of solids.

## Why Stereon

Mature kernels such as OpenCASCADE carry decades of design history: reference-counted handle graphs, global state, and tolerance behaviour that is hard to predict. Stereon aims to be narrower and sharper:

- **Robust core operations.** Booleans on NURBS and analytic B-rep with a documented tolerance model, exact predicates for every topological decision, and a public validity checker. An operation either returns a valid solid or a structured error — never a silently broken shape.
- **A modern, embeddable API.** Value types, no global state, `std::expected` error handling, C++20 modules, and Python bindings.
- **Parallel and deterministic.** Operations run on a `std::execution` task graph and give bit-identical results regardless of thread count.
- **Built for engineering analysis.** Watertight surface meshes for CFD/FEA, and (planned) shape sensitivities for design optimisation.
- **Built for machining (planned).** B-rep to tri-dexel conversion for in-process stock, ray, distance, contact and clearance queries, and tool offsets, each with certified error bounds and explicit unresolved cases ([ADR-0044](docs/adr/0044-brep-to-tri-dexel-conversion.md)). Toolpath strategy and postprocessing stay in applications.

Out of scope for v1.0: parametric feature history, sheet metal, drafting, variable-radius blends.

## Design at a glance

| Principle | How |
| --- | --- |
| External polymorphism | Geometry types (`Line`, `BSplineCurve`, `Cylinder`, `BSplineSurface`, …) are plain structs with no base class. `Curve` and `Surface` wrappers erase them; any type that satisfies the concept plugs in. A closed `std::variant` fast path keeps hot loops free of virtual dispatch. |
| Data-oriented topology | Vertices, edges, coedges, loops, faces, shells and solids live in structure-of-arrays stores addressed by typed 32-bit handles. Radial coedge rings support non-manifold intermediate results. |
| Immutable shapes | A mutable `ShapeBuilder` freezes into an immutable `Shape`. Copy-on-write pages make snapshots and undo cheap and make shapes safe to share across threads. |
| Explicit tolerances | A global model resolution plus per-edge and per-vertex tolerances that only grow through explicit operations with a typed cause, bounded by a ceiling relative to the model ([ADR-0001](docs/adr/0001-tolerance-model.md), [ADR-0050](docs/adr/0050-tolerant-topology.md)). |
| Shape queries for consumers | Face adjacency with tolerance-aware edge convexity and canonical surface identity (a NURBS that is really a cylinder reports as one), shared by Booleans, recognisers and machining services; feature recognisers live above the kernel ([ADR-0051](docs/adr/0051-face-adjacency-and-canonical-surfaces.md)). |
| History maps | Every operation reports which input entities generated, modified or deleted which output entities. |
| C++26 throughout | Contracts on every geometric operation, static reflection for serialisation and bindings, `std::execution` for parallelism, `std::simd` in evaluators. |

Design decisions are recorded as ADRs in [`docs/adr/`](docs/adr/).

## A taste of the API

The [drilled-box example](examples/boolean.cpp) builds a block and cuts a through-hole.
The cutter starts one millimetre below the block and extends along positive Z.
From its checked modeling sequence:

```cpp
const auto box =
    MakeBoxSolid(Box3::FromCorners({0.0, 0.0, 0.0}, {40.0, 30.0, 20.0}), ctx);
const auto pin = MakeCylinderSolid(
    Point3{20.0, 15.0, -1.0}, Vec3{0.0, 0.0, 1.0}, 6.0, 22.0, ctx);
if (!box || !pin) {
    std::println(stderr, "primitive: {}", (box ? pin : box).error().GetMessage());
    return 1;
}

const auto drilled =
    Boolean(box->Shape, pin->Shape, BooleanOperation::Cut, ctx);
if (!drilled) {
    std::println(stderr, "cut: {}", drilled.error().GetMessage());
    return 1;
}
```

The full example imports `Stereon.Boolean`, creates `ctx` with `Context::Default()`,
and validates the resulting shape. Run it with `ctest -R "example: boolean"` in the build directory.

## Building

### Requirements

- **GCC 16 or newer** (reference compiler). As of 2026 it is the only compiler with the C++26 reflection and contracts support Stereon relies on. Clang and MSVC are not built in CI until they catch up.
- CMake 3.30+ and Ninja
- Python 3.11+ (optional, for bindings and test tooling)

Third-party dependencies are fetched by CMake at pinned versions (see [`cmake/StereonDependencies.cmake`](cmake/StereonDependencies.cmake)): [stdexec](https://github.com/NVIDIA/stdexec) (until the standard library ships `std::execution`) and [xsimd](https://github.com/xtensor-stack/xsimd) (until it ships `std::simd`) always; Catch2 and RapidCheck with the tests; Google Benchmark with `STEREON_BUILD_BENCH`; nanobind with `STEREON_BUILD_PYTHON`; [CppAD](https://github.com/coin-or/CppAD), the AD backend, with `STEREON_WITH_CPPAD` for its integration tests only (EPL-2.0, never linked into a library; [ADR-0045](docs/adr/0045-cppad-ad-backend.md)).

### Build and test

```bash
git clone https://github.com/onurtuncer/Stereon.git
cd Stereon
cmake --preset gcc16-release
cmake --build --preset gcc16-release
ctest --preset gcc16-release
```

Other presets: `gcc16-debug` (contracts enforced, checked handles), `gcc16-observe` (contracts logged, for corpus runs), `gcc16-asan` and `gcc16-tsan` (Linux and macOS), `gcc16-windows` (static GCC runtime) and `bench`. Release presets keep API-boundary contracts and compile out hot-path ones (ADR-0016).

Add `-DSTEREON_BUILD_PYTHON=ON` to any preset to build the Python module (`import stereon`).

On Windows, build from an MSYS2 UCRT64 shell with `mingw-w64-ucrt-x86_64-gcc`, `-cmake` and `-ninja` installed.

## Repository layout

```
stereon/
├── src/
│   ├── core/        # math types, intervals, boxes, handles, arenas, errors
│   ├── robust/      # exact predicates, interval and expansion arithmetic
│   ├── curve/       # 2D/3D analytic and NURBS curves
│   ├── surface/     # analytic, NURBS and procedural surfaces
│   ├── intersect/   # curve-curve, curve-surface, surface-surface
│   ├── topo/        # B-rep store, Euler operators, validity checker
│   ├── build/       # primitives, extrude, revolve, sweep, loft, sewing
│   ├── boolean/     # union, cut, common
│   ├── blend/       # fillets, chamfers, shelling
│   ├── mesh/        # display and analysis-grade tessellation
│   └── io/          # STEP, STL, OBJ, glTF, native format
├── python/          # nanobind bindings
├── viewer/          # debug viewer for any intermediate object
├── tests/           # unit, property-based, fuzz and regression tests
├── corpus/          # geometry test corpus (regression cases never deleted)
├── bench/           # benchmark suite
├── tools/           # source checks run by CI (layering, epsilon ban)
└── docs/            # Sphinx manual (placeholders), built with -DSTEREON_BUILD_DOCS=ON
    └── adr/         # architecture decision records
```

## Roadmap

Each phase ends with an exit gate checked in CI. The [detailed roadmap and versioning plan](docs/planning/roadmap-and-versioning.md) embeds modelling subgates, acceptance evidence and compatibility rules into this release sequence.

| Release | Scope and milestone gates | Status |
| --- | --- | --- |
| Phase 0 / 0.0.x | Foundations (M1): build/CI, math, predicates, type erasure, controlled-edit prototype, debug viewer, diagnostics and minimal persistence prototype | ✅ Exit gate met |
| v0.1 "Geometry" | Analytic/NURBS evaluation, fitting and projection; geometry persistence and numerical-domain checks (M1/M4) | ✅ Released as 0.1.0 |
| v0.2 "Intersections" | Curve/curve, curve/surface and surface/surface services; explicit tangency, overlap, coincidence and unresolved outcomes (M2/M4); intersection linearisation for shape sensitivities (ADR-0021); tolerant-topology discipline where tolerances originate (ADR-0050, steps 0.2-T1/T2) | ✅ Released as 0.2.0 |
| v0.3 "Solids" | Planar construction, sectioning and imprinting (M2); curved/trimmed construction, primitives, extrude/revolve/sweep/loft, sewing, history and native persistence (M4/M6); certified discretisation, ray–face queries and tri-dexel conversion of analytic solids (M7); tightening and healing (ADR-0050, 0.3-T3); face adjacency and canonical surface queries (ADR-0051, 0.3-F1/F2) | Planned |
| v0.4 "Planar Booleans" | Validated union/cut/common on the declared planar/polyhedral subset, with lineage and tags (M3) | Planned |
| v0.5 "Curved Booleans" | Bounded analytic/trimmed-spline Boolean integration; seams, poles, tangencies and certificates (M4); tri-dexel conversion and closest-point queries on trimmed B-spline faces (M7) | Planned |
| v0.6 "Booleans" | Broad declared real-part corpus, robustness, comparison, tolerance-growth and determinism gates (M3/M4) | Planned |
| v0.7 "Meshing" | Derived display/analysis meshes, tagged engineering workflows, native migrations and usable Python operation calls (M4/M6); tri-dexel fields with interval operations, tool-contact and clearance queries, B5.7 gate of ≥ 3× OCCT (M7) | Planned |
| v0.8 "Exchange" | STEP AP242 with healing, derived watertight meshes, native migrations and usable Python/tagged engineering workflows (M4/M6) | Planned |
| v0.9 "Finishing" | Bounded fillets, chamfers, shelling/thickening and shape sensitivities; history/tag integration (M5/M6); offset surfaces for tool-centre geometry (M7) | Planned |
| v1.0 "Stable kernel" | Stable public API, compatibility policy and supported-domain release qualification across M1–M7 | Planned |

**v0.1 "Geometry" (0.1.0).** Phase 0's exit gate is met, and v0.1 is released: every gate of the [acceptance ledger](docs/planning/v0.1-acceptance-ledger.md) is done, and the [release report](docs/planning/v0.1-release-report.md) records the qualified commit, the supported domain and its limits, the structured failures, the observed invalid successes (none known at the release) and the migration notes. v0.1 covers analytic and NURBS evaluation with derivatives, global projection, exact NURBS conversion, curve and surface fitting, trimmed curves and surfaces, extrusion and revolution surfaces, and `.stn` persistence of the geometry with its numerical policy, together with the B-spline operations OCCT users expect (knot insertion and removal, degree elevation, clamping, periodic form, concatenation, SIMD batch and grid evaluation) and the first derivative products of ADR-0021. The Boolean prototype is complete through M11, its union, cut and common agreeing with OCCT's `BRepAlgoAPI` on every fixture.

On the reference run of 2026-11-02 ([report](bench/reports/phase1-reference-2026-11-02.md)), an AMD EPYC 7763, every v0.1 benchmark gate passes, decided by `tools/check_release_benchmarks.py` on full-precision medians: the fast batch evaluator `EvalAllFast` at 2.3× OCCT's grid evaluator, grid evaluation at 3.3×, degree elevation at 1.28×, and projection converging on 20 000 of 20 000 corpus cases with no incorrect success. On other runner CPUs some speed targets are not met (on Intel Xeon `EvalAllFast` and degree elevation; on an AMD EPYC 9V74, narrowly, `EvalAllFast` on the rational cubic and principal curvatures); the claims are scoped to the reference CPU, a recorded limitation of the release, to be profiled.

**Where things stand (0.2.0).** v0.2 "Intersections" answers curves against curves, in space and in the plane, curves against surfaces and surfaces against surfaces, for every built-in type within the [supported domain](docs/planning/v0.2-supported-domain.md). Every branch carries a certified bound on its distance from both surfaces. The rule throughout is that a successful empty intersection is a proof of separation, and anything unresolved is a structured error; the supported domain names one accepted exception, slivers under 1e-6 mm at a corner of a requested box. `ClosestApproach` gives the nearest points of two space curves, and every intersection handler exposes its linearisation for shape sensitivities. The limit a user meets first: B-spline surfaces that touch without crossing are often refused, where the same shapes as native surfaces answer. The [release report](docs/planning/v0.2-release-report.md) holds the evidence, the benchmark figures and the migration notes; the [acceptance ledger](docs/planning/v0.2-acceptance-ledger.md) tracks each gate.

v0.2 carries the Phase 2 intersection gate. Phases 4–6 span several minor releases; phase numbers are not product version numbers. Milestones M1–M7 are dependency checkpoints (M7, machining services, is Stereon's own; M1–M6 follow Stroud), while the [capability matrix's R0–R5](docs/planning/stereon-capability-matrix.md) track broader long-term coverage. Drafting, variable-radius blends and full parametric history remain post-v1.0. Product, native-format and C ABI versions are separate; a planning change does not bump the current kernel version.

## Testing philosophy

A kernel is only as good as the ugly cases it has survived. Stereon relies on:

- **Differential testing** against OpenCASCADE and Manifold, plus analytic volumes and areas.
- **Property-based tests**, e.g. `vol(A ∪ B) + vol(A ∩ B) = vol(A) + vol(B)`.
- **Fuzzing** of the STEP parser and of random primitive placements.
- **A growing failure corpus.** Every bug becomes a regression case that is never deleted.
- **Determinism checks.** The same input must give bit-identical output on any number of threads.

## Contributing

Contributions are welcome once the Phase 0 foundations settle. Before opening a pull request, please read:

- [`CONTRIBUTING.md`](CONTRIBUTING.md): coding standards, commit conventions, and the contributor agreement
- [`docs/adr/`](docs/adr/): accepted design decisions. A PR that contradicts an accepted ADR needs a new ADR.

Every change must include a test that fails before it and passes after it. AI-assisted contributions are welcome under the same rule; see [ADR-0015](docs/adr/0015-ai-contribution-policy.md) for the policy.

## License

Stereon is licensed under the [Mozilla Public License 2.0](LICENSE).

## Citing

If you use Stereon in academic work, please cite the repository until a paper is available:

```bibtex
@software{stereon,
  title  = {Stereon: a modern C++26 B-rep geometric modeling kernel},
  author = {Tuncer, Onur and contributors},
  year   = {2026},
  url    = {https://github.com/onurtuncer/Stereon}
}
```

## Acknowledgements

Stereon builds on ideas from decades of solid modeling research, in particular *The NURBS Book* (Piegl & Tiller), *Shape Interrogation for Computer Aided Design and Manufacturing* (Patrikalakis & Maekawa), *Boundary Representation Modelling Techniques* (Stroud), and Shewchuk's robust geometric predicates.


---

## Community

- **Bug Tracker**: [GitHub Issues](https://github.com/onurtuncer/Stereon/issues)
- **Discussions**: [GitHub Discussions](https://github.com/onurtuncer/Stereon/discussions/)

---

## Author

**Prof. Dr. Onur Tuncer**  
Aerospace Engineer, Researcher & C++ Systems Developer  
Istanbul Technical University · [onur.tuncer@itu.edu.tr](mailto:onur.tuncer@itu.edu.tr)

<p align="left">
  <img src="assets/itu_logo.png" width="180" alt="Istanbul Technical University"/>
</p>
