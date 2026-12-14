# RS-0002: Analytic chart pcurves for elementary oval intersections

- **Status:** Open
- **Date:** 2026-12-13
- **Owner:** Onur Tuncer
- **Related:** ADR-0003, ADR-0009, ADR-0010, ADR-0029, ADR-0043, ADR-0050
- **Issue:** [#155](https://github.com/onurtuncer/Stereon/issues/155)

## Question

Can a circle or ellipse on a sphere or ellipsoid carry a directly evaluated
chart pcurve, with a rigorous fixed-parameter certificate, instead of a fitted
B-spline, on ordinary seam-free nonsingular ranges? Can it be consumed by the
existing topology and interchange contracts without trading away robustness?

## Scope

Start with nondegenerate conic sections of spheres and ellipsoids, including
tilted sections, both handednesses and far-origin translations. Exact line
pcurves and closed-form coefficient certificates remain the first path where
applicable. This is not a proposal to remove the existing spline representation
or generic certifier. Do not return an unsupported Curve2d subtype from a
public intersection until all mandatory consumers are qualified. Pole contact,
non-invertible or ill-conditioned frames, seam uncertainty, and unresolved
clipping retain the current fallback or explicit failure.

## Novelty

The baseline samples the analytical inverse chart, solves a global
interpolation problem, and proves the resulting approximation by interval
subdivision. The proposed representation keeps the actual conic parameter and
the analytic inverse-chart map as the primary data, with a certified spline
materialized only for consumers that require it. The comparison is against the
existing direct coefficient, fitted-oval and interval-residual methods, and
OCCT's corresponding full-output intersection (as well as the existing B2
reference rows). Review the existing pcurve, native-file and STEP conventions
before deciding whether a new built-in type or an internal delayed
materialization is appropriate; no novelty claim beyond the kernel's present
pipeline is made.

## Contract

Write the 3D conic as c(t) = O + P cos(t) + Q sin(t), and the chart as

    S(u,v) = C + F [cos(v)cos(u), cos(v)sin(u), sin(v)]^T,

where the columns of F are the actual stored frame vectors scaled by the
three radii, including handedness. Do not assume a double-precision frame
is exactly orthonormal. Prove F invertible and enclose its inverse (or solve
the three linear systems with verified residual bounds). Define

    w(t) = d + a cos(t) + b sin(t) = F^-1 (c(t)-C),
    u(t) = atan2(w_y,w_x) + fixed chart lift,
    v(t) = atan2(w_z,hypot(w_x,w_y)).

For exact real evaluation, S(u(t),v(t)) = C + F w(t)/||w(t)||.
On a range where ||w|| is bounded strictly away from zero, the actual
fixed-parameter residual is bounded by

    ||c(t)-S(u(t),v(t))|| <= ||F||_2 * | ||w(t)|| - 1 |.

An interval-enclosed Frobenius norm is an acceptable upper bound for the
matrix norm. Compute the five coefficients of ||w||^2 - 1 before enclosing
their trigonometric factors:

    k0  = d.d + (a.a + b.b)/2 - 1
    kc1 = 2 d.a
    ks1 = 2 d.b
    kc2 = (a.a - b.b)/2
    ks2 = a.b

With r >= 0 a certified lower bound on ||w||, division of the bound on
abs(||w||^2-1) by 1+r is a valid bound on abs(||w||-1).
Use outward rounding throughout; enclose the actual evaluator's stored
coefficients and account for any approximation in constructing them.
A certificate on the mathematical inverse map does NOT certify a fitted
spline or a rounded/altered map; independently prove those actual outputs.
Do not use residual-to-implicit-quadric distance as a substitute.

Prove the longitude radial norm stays positive, and isolate all crossings
of the chart seam and requested parameter-box boundaries. The latter reduce
to conic scalar equations plus sign and chart-lift constraints, with
tangencies and coincident intervals represented explicitly. Never infer
completeness from samples. Non-unique projection of a query point,
reversal, parameter derivatives, bounding boxes and pole limits need
explicit contracts. A clipped subrange must retain the same chart lift
and proof lineage. If the fast path cannot prove its contract, use the
existing certified spline and general path. No tolerance or work-budget
relaxation.

## Evidence

1. Prototype the interval Fourier norm certificate separately from the
   public geometry. Verify independent high-precision residuals for the
   actual analytic evaluator, including nonorthogonal stored frames,
   reflections, near-poles, phase shifts, tolerantly displaced conics,
   deliberately altered coefficients and chart shifts.
2. Implement a seam-lifted analytic evaluator, derivatives and certified
   clipping in a private prototype; test all isolated and tangent box
   contacts, seam relocation, reversal, translations and scales.
3. Inventory Curve2dGeometryN (Eval, Deriv, Domain, BoundingBox, Project,
   Reversed), built-in visitation and planar intersection, native
   serialization, STEP/IGES exchange, topology/trimming, linearisation,
   C/Python bindings and shape-derivative behavior. Either support each
   mandatory capability or materialize a certified spline at the boundary.
4. Compare existing fitted outputs and analytic candidates on the 413
   per-fixture sphere-sphere/cylinder-sphere rows plus curved-SSI
   plane-sphere, ellipsoid and pole/seam fixtures. Record output
   correctness, residual bound, time, allocations, fallback reason, and
   separately the cost of eventual spline materialization. Use paired
   same-machine Release measurements with profiling disabled, and Tracy
   attribution only diagnostically. Record exact revisions and CPU.
5. Add genuine independent RED cases for any capability gap and native
   GREEN evidence. Existing ADR-0053/metamorphic and B2 correctness gates
   stay unchanged.

## Go/no-go criteria

- No missed or spurious result, no weakened bounds or parameter/domain
  contracts, and no new exclusions; all independent and existing tests pass.
- A certified direct path handles at least 95% of predeclared ordinary
  eligible sections (report denominator and every fallback separately).
- Materialization remains certified and deterministic; no mandatory public
  consumer silently falls back to unsupported dispatch.
- Demonstrable improvement on expensive ordinary fixtures, measured against
  the current candidate pipeline. The v0.2 correctness-qualified B2 gate
  remains at most 10x OCCT; 2–5x is a preferred target, not a weakened gate.
  Full-output workload comparisons supplement rather than replace the gate.

## Deliverables

Private proof and evaluator prototype, independent oracle fixtures, consumer
capability inventory, paired reference report, and a go/no-go review. If Go,
propose an ADR (or revision of the proposed ADR-0009) before introducing the
new representation. If No-go, retain the verified certificate methods and
the existing fitted pcurve representation.

## Decision

Open. No native prototype or speedup is claimed by this specification.
PR #401 is a separate implementation of direct common-parameter residual
certification of existing cubic pcurves; it does not eliminate fitting.

## Prototype evidence, 2026-12-13

`python3 tools/analytic_oval_certificate.py` passed nine local cases, with
257 independent 90-digit Decimal normalized-chart samples for each of
the seven cases with finite bounds. The committed source blob is
`201e4ee42eed249514c0f86cd36cee17681f959c` (identical to the locally
executed source). Equator and translated/reflected skew-frame fixtures
have exact zero mathematical residual; the non-binary latitude and
tilted-section bounds are approximately 3.85e-17 at target 1e-9.
Displacement and deliberately altered phase/amplitude exceed the target;
pole contact and singular frame fall back.

Unlike an exact inverse alone, this oracle also verifies the rounded
stored coefficients: it adds a bound on the mismatch between the conic
and F w to the normalized-map residual. All arithmetic of the proof is
rational, with integer square-root enclosures. Whole-turn radial
positivity is conservative, and may refuse a safe subrange. The reference
takes supplied frame and conic coefficient vectors as exact stored data;
the C++ port must enclose coefficient construction from the original
surface/curve fields, and account for rounded chart evaluation. No
atan2/longitude-lift proof, clipping or public pcurve type is implemented.
This is the first mathematical reference evidence, not a native GREEN
or OCCT speed qualification. Decision remains Open.

## P0.3–P0.5 publication review (2026-12-14)

Reviewed main `2b7847c2427adc24921869d2f8aad84605d0c581`. The native
prototype now provides finite binary64 representatives of point
intervals and a positive-X signed local lift. It still refuses an
uncertain canonical seam; a signed local lift is not a canonical pcurve.
Point enclosures do not by themselves prove a uniform spatial error of
the rounded evaluator or isolate every boundary root. No public
representation is qualified.

| Consumer / exact source | Observed contract | Required evidence / disposition |
| --- | --- | --- |
| `src/curve/Concepts.cppm`, `Erased.cppm` | Eval, Deriv for arbitrary positive order, Domain, BoundingBox, closest Project, Reversed; erased calls do not return optional | Prototype has only point and first derivative enclosures. Define total bounded-domain evaluation and all derivative orders; prove global projection or materialize. Test reversal and endpoint identities. **Blocked.** |
| `src/curve/Visit.cppm`, `src/intersect/Dispatch.cppm`, `BoxClip.hpp` | Six built-in 2D types; non-built-ins return NotSupported; clipping requires complete planar edge intersections including singleton contacts | Do not add an erased user type to public branches. Implement all planar pair dispatch and completeness, or materialize a certified existing type before clipping. Test transverse, tangent, coincident edge and corner contact. **Blocked.** |
| `src/curve/Trimmed.cpp` | InSpace lifts known built-ins; Project uses trimmed basis or its lifted projector | Qualify trims, reversed parameter mappings and global projection on the restricted range, not just local Newton. **Blocked.** |
| `src/surface/Certify.cpp`, `src/topo/ValidateGeometry.cpp` | Fixed shared parameter residual; validator checks domain coverage, sampled chart membership and endpoints | Prove actual rounded evaluation plus geometry construction mismatch, chart lift and bounds on every span. Preserve bound cause and subset lineage. **Blocked.** |
| `src/io/GeometryArchive.cpp`, `Records.cppm`, `tests/io/GeometryArchiveTests.cpp` | Archive accepts built-in or specific composite records, otherwise NotSupported | No new type may escape to archive; either version a record with read/write and migration tests or materialize before publication. **Blocked.** |
| `src/intersect/Linearization.cpp`, `tests/intersect/BranchLinearizationTests.cpp` | Evaluates pcurve coordinates and surface tangent derivatives; statuses explicit | Compare chart coordinates, branch regularity, derivatives and event statuses, including seam and reversal. **Unqualified.** |
| `python/StereonModule.cpp`, ADR-0020; future STEP/IGES | Public binding/SDK and exchange contracts must not silently lose geometry | Audit bindings and record representation before any new type is exported; test round trips once exchange exists. **Unqualified; no new advertised exchange support.** |

### Safe first production slice

Use an existing built-in Line2d for genuinely affine chart sections,
with a certificate of the actual curve and parameter range. Initially
restrict publication to the whole-chart plane/ellipsoid parallel case;
trimmed charts and inconclusive certificates use the original fitted path.
Keep this production slice separate from the experimental inverse-chart
type. This is narrower than the intended nonlinear analytic fast path,
but avoids changing any Curve2d consumer. A direct nonlinear representation
is **no-go** until the rows above have independent GREEN evidence and a
reviewed uniform spatial bound on actual evaluation. No performance
claim until same-runner results and full corpus qualification.
