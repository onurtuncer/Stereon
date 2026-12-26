# ADR-0060: Equivalent intersection workloads and assurance-aware benchmarks

- **Status:** Accepted (2026-12-21)
- **Date:** 2026-12-14
- **Owner:** Onur Tuncer
- **Phase:** 2 (v0.2), extended to later modelling operations
- **Related:** ADR-0007, ADR-0009, ADR-0010, ADR-0029, ADR-0043, ADR-0047, ADR-0053, ADR-0055; issues #155 and #375

## Context

B2.3 currently times OCCT's `IntAna_QuadQuadGeo` geometric solver against
Stereon's public intersection operation. The latter also constructs parameter
curves, splits/clips branches, classifies the result and proves the fixed-parameter
spatial deviation. B2.2 currently calls `GeomInt_IntSS` with 3D approximation
enabled, without explicitly requesting both parameter curves. A timing ratio
therefore measures different work. A successful sampled comparison is also not
a certificate of completeness or a uniform bound.

The owner's existing v0.2 limit is Stereon at most 10 times slower on every
correctness-qualified B2 row where OCCT is correct in that run. This ADR must
not silently change the gate, remove cases, lower accuracy, or relabel incomplete
outputs as correct.

## Options

1. Keep current timings alone: cheap but conflates solving with output construction.
2. Compare both kernels' common, fully materialized outputs, with identical
   domains, tolerance and correctness obligations; expose separate assurance costs.
3. Remove certification from Stereon production calls to match the raw comparator:
   rejected because this changes the operation contract.
4. Charge OCCT for a Stereon certificate without also reporting native timings:
   rejected because it obscures the cost of the two native operations.

## Decision proposed

Adopt option 2. Publish three separate workload profiles, with immutable fixture
IDs, common scoring, explicit inclusion criteria and separate timing columns.
The existing B2.1–B2.3 names, results and release checks remain unchanged until
a separately reviewed owner decision approves any new gate mapping.

| Profile | Output required | Timed work |
| --- | --- | --- |
| G: geometry discovery | 3D components, point/curve counts and geometry on the shared supported domain | Native discovery only, if a genuinely separate native discovery stage exists; otherwise mark unavailable, do not fake it by discarding completed pcurves |
| M: modelling-ready SSI | 3D curves, two pcurves, common parameter correspondence, bounded ranges, requested-domain clipping, seam pieces, contact and outcome metadata | Native solve plus all materialization, reconstruction, reparameterization, clipping, and extraction needed for the agreed output |
| C: common assurance | M plus a common independent bound/coverage verifier, with the exact proved and unresolved obligations recorded | All M work plus the same external verifier for both, without charging it selectively; native certification remains part of Stereon's production cost |

Keep G, M and C distinct. Do not compare G on one side to M or C on the other.
If only a geometric output or a numerical estimate is available, say so.
Report native M assurance metadata and verifier coverage separately. Profile C
does not claim OCCT has a certified complete solver merely because its curves
pass a common residual verifier.

### M adapter

- Start with the six B2.3 analytical families, then extend to B2.2 analytic/spline
  rows. Use identical stored input geometry, same pair tolerance, model resolution,
  chart boxes, handedness, parameter domains and units. Exact input conversion
  or a quantified conversion bound is mandatory; unsupported mappings are separate.
- On OCCT use `GeomInt_IntSS::Perform(S1,S2,tol,true,true,true)` as the first
  candidate (3D and both surface approximations). Confirm the signatures on the
  pinned build, use `HasLineOnS1/2` and `LineOnS1/2` to extract both pcurves.
  Where needed construct pcurves from the returned 3D geometry using documented
  native OCCT projection/interpolation and trim operations. Time the actual work,
  including any reconstruction. Never substitute Stereon's solver on OCCT's side.
  `IntAna_QuadQuadGeo` remains the raw analytical G comparator.
- On Stereon call the unchanged production `Intersect` and extract its actual
  components, bounds, contact and transitions. Never turn off certification.
- Use a neutral benchmark-only record: outcome; isolated points with both UVs;
  branches with 3D curve, two UV curves, common parameter interval, periodic
  chart lifts and correspondence maps, endpoint/closedness and contact metadata;
  overlaps with explicit domains when supported; native error/assurance metadata.
  Exact analytic types need not match; equivalence is geometric and semantic.
- Clip both sides to the same requested boxes, including singleton contacts,
  periodic seam duplication, opposite orientation, reversed curves, partial
  intervals and pole representatives. Shared neutral postprocessing is timed
  equally when required for the advertised output. Distinguish a proved empty
  intersection from failed construction, unsupported result and unresolved search.
- OCCT's independently parameterized curves must be brought to one common
  parameter, or provide an explicit correspondence map. Checking the nearest
  distance of unrelated points is not equivalent. Do not infer a missing
  correspondence from matching endpoints or sample order.
- Overlap and contact classes unavailable on one side must be reported with
  coverage/unsupported status; they cannot be dropped from a mandatory row or
  scored as an empty success. Initially retain the full fixture manifest and
  report the exact comparable subset and exclusions.

### Independent verifier

Keep correctness scoring outside the timed native M loop, once per fixture per
revision; C times the verifier itself as part of its separately labelled profile.
Use closed-form corpus oracles, analytic witnesses, both parameter domains,
endpoint/seam coverage, symmetric geometry matching, component multiplicity and
contact classifications. Normalize legitimate branch splits and orientations
before comparing coverage; detect duplicate branches and missed components.

For the common assurance adapter, use neutral evaluators with outward interval
bounds (including representation conversion and reparameterization error).
Certify sup ||C(t)-S_i(p_i(t))|| <= the same resolution over the complete branch
range, for both i, with the same verifier settings and budgets. Retain the
native Stereon certificate as additional evidence. Where no conservative common
evaluator or independent completeness witness exists, record that obligation
as unresolved; sampling may diagnose but must never turn it into a proof.
Report proof cost and failure reason separately. A certificate on a reported
curve is not a proof that every intersection component has been found.

### Timing protocol

Use ADR-0043's pinned compiler, OCCT version, hardware/machine record, build
flags, disabled instrumentation, same scheduler/thread count and randomly
interleaved repetitions. Build/preconvert fixture inputs outside timing for
both; include all operation-specific allocations, conversions, output
construction and mandatory validation inside the measured operation. Use
fresh calls and consume the full output; no cross-call cache unless both
profiles explicitly use the same warm-cache policy. Record median CPU and
wall time, dispersion, normalized per-case cost and fixture count; report
median paired per-fixture ratios and slow-tail percentiles separately from
aggregate total-time ratios. Record pcurve counts, proof spans, fallback rate,
unresolved/incorrect-success counts, and allocation metrics when available.

### Release policy and migration

Keep the current B2 gates intact. Add explicit diagnostic names such as
`B2.M/SSI/<family>` and `B2.C/SSI/<family>` with schema-versioned manifest,
output-profile and coverage metadata, not aliases for B2.3. Report the raw G
comparison alongside them. Missing evidence is MISSING, not PASS. Incorrect
success, missed/spurious components, insufficient coverage or unproved mandatory
output invalidate a row; report failures and refusal rates even when speed is
not gated. Only a separate reviewed change approved by the owner may replace
or supplement the existing B2 gate with the equivalent M/C rows, retaining
the 10x ceiling on correctness-qualified comparisons. No retrospective
reinterpretation of historical benchmark results.

## Owner's decision (2026-12-21)

Option 2 is accepted, with the G, M and C profiles as specified above. The
owner also approves the gate migration that the previous section reserves for
a separate decision, for B2.3 only:

- For v0.2, B2.3's speed gate is judged on the qualified `B2.M/SSI/<family>`
  rows of the six B2.3 analytic families. The 10x ceiling applies to
  correctness-qualified comparisons where OCCT's M output is correct in the
  same run.
- The raw `IntAna_QuadQuadGeo` comparison (profile G) stays in the report as
  a diagnostic and is not gated.
- B2.3's exactness gate, and the B2.1 and B2.2 gates, are unchanged.
- An M row that is missing, or that does not meet the M adapter's
  requirements above, is MISSING, not PASS. The diagnostic M0 rows do not
  qualify.
- No historical result is reinterpreted.

## Owner's decision (2026-12-25): the comparable subset

The first B2.M rows (#486) showed that Stereon qualifies every case of all
six manifests, and that OCCT cannot qualify every case of three:
`GeomInt_IntSS` reports no overlap region (43 plane–plane cases, one each
of cylinder–cylinder and sphere–sphere), and on tolerant tangency sweeps it
returns a curve farther from the surfaces than the tolerance it was asked
for (24 cylinder–cylinder cases, 8 sphere–sphere). Under the decision of
2026-12-21 those rows were MISSING with no adapter change that could make
them otherwise, since supplying the missing output would put Stereon's
solver on OCCT's side. The owner therefore amends that decision, for the
B2.M rows only:

1. Stereon must qualify its whole manifest. A Stereon case that fails any
   M obligation, or an incorrect or unresolved Stereon answer, fails the
   row as before.
2. The comparable subset of a family is the cases OCCT's record also
   qualifies. It is fixed once, outside every timed loop, and both
   libraries time exactly those cases. A case leaves the subset only with
   a counted OCCT failure behind it.
3. The 10x ceiling applies to the subset. Where OCCT's answer is incorrect
   on a case of the subset in the same run, the row's speed is reported and
   not gated, as for every B2 row.
4. Every row reports the manifest's count, each library's qualified count,
   the subset's count and OCCT's failures under their counters. Stereon's
   time on the whole manifest stays in the report as the raw B2.3 row,
   which times the same call.
5. Where the subset is less than half the manifest, the row's speed is
   reported and not gated: a pass may not rest on a minority of the cases.

The third and fourth bullets of the decision of 2026-12-21 stand. Its fourth
is narrowed: a row is MISSING when it is absent, when a library does not
report the whole manifest under the current schema, when Stereon does not
qualify every case, or when the two libraries did not time the same subset.
The diagnostic M0 rows still do not qualify. No historical result is
reinterpreted.

## Implementation and acceptance

- Add neutral output records and an OCCT M adapter; pin the exact API version.
  Add tests that deliberately omit a pcurve, alter correspondence, trim away
  a branch, duplicate a seam and understate a bound; each must be rejected.
- Add paired B2.M rows on six B2.3 families, first plane-sphere and sphere-sphere,
  then cylinder-sphere. Exercise trimmed boxes, tolerance sweeps, both orders
  and near-pole/seam fixtures. Report unavailable mappings explicitly.
- Add C verifier beginning with lines, conics and affine pcurves, then splines
  and nonlinear charts when conservatively supported; record coverage.
- Add report schema and gate-checker self-tests that forbid cross-profile ratios
  and retain all old gates. Publish a side-by-side reference run with revision,
  artifact, hardware, correctness scores and coverage.
- Obtain owner review before any release-gate migration. v0.2 still requires
  the approved supported domain, ADR-0053 evidence and tag qualification.

## Consequences

The comparison becomes useful for engineering decisions without hiding the
real cost of certification. Some output adapters and verifiers will add work,
and some OCCT configurations may be unavailable under the same contract.
Those limitations are part of the result, not grounds for changing accuracy.

Reference: [OCCT GeomInt_IntSS API](https://occt3d.com/dev/doc/refman/html/class_geom_int___int_s_s.html);
[ADR-0043](0043-optional-performance-instrumentation.md);
[benchmark protocol](../benchmarks.md).
