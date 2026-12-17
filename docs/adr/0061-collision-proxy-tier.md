# ADR-0061: Collision proxy tier with certified approximation bounds

- **Status:** Proposed
- **Date:** 2026-12-17
- **Owner:** Onur Tuncer
- **Phase:** M7 (staged), after ADR-0049 stages 1 and 2
- **Related:** ADR-0003, ADR-0006, ADR-0007, ADR-0028, ADR-0029, ADR-0030, ADR-0033, ADR-0041, ADR-0043, ADR-0044, ADR-0047, ADR-0049, ADR-0050, ADR-0055

## Context

ADR-0049 defines machining collision and clearance queries with certified
outcomes. Its section 3 allows meshes to accelerate queries only when the
approximation bounds are certified and carried into the distance and occupancy
bounds, and it excludes display tessellation. It selects no acceleration
structure and makes no real-time claim.

Interactive uses (viewer feedback while a tool or fixture is dragged, assembly
motion checks, exploring many candidate poses) need a pose update and a query
fast enough to repeat many times. Exact refinement against trimmed geometry for
every candidate pair is expensive for that purpose. A common design is a
per-body tessellated proxy with a bounding-volume hierarchy (BVH) and a
narrow-phase test. Used without care it would break the ADR-0049 contract: a
mesh query can say "clear" for a CAD solid that actually interferes, because
tessellation error is not accounted for.

This ADR specifies a proxy tier that fits inside ADR-0049. It does not replace
ADR-0049, change its outcomes, or add a second source of truth for geometry.

## Options

1. **ADR-0049 acceleration only (no mesh tier).** Keeps one contract and no
   approximation. Every candidate pair that survives bounding-box culling is
   refined on trimmed geometry, so interactive rates depend on how cheap that
   refinement is. May be sufficient for the analytic subset.
2. **Uncertified mesh collision.** Fast and simple, but the result says nothing
   about the CAD solid and cannot meet ADR-0049 or ADR-0055 assurance.
3. **Proxy tier with explicit certificates and an approximate mode.** A
   boundary certificate supports acceleration; definitive solid outcomes
   require independent occupancy evidence. This adds a representation and
   proof obligations for each supported construction.
4. **Depend on an external collision library as the engine.** Rejected as the
   core design. It would lose entity lineage, the deviation accounting and
   deterministic results. ADR-0049 already allows such libraries as optional
   adapters and differential references only.

## Decision

Adopt option 3, delivered incrementally.

### 1. Proxy construction and bounds

A `CollisionProxy` is built from a valid solid (ADR-0018) at a requested
deviation target. It is immutable and keyed by shape revision and
configuration. It stores a triangle mesh, a BVH in body-local coordinates, and
a map from each triangle to the originating face (ADR-0030). It may also
store convex pieces for penetration-depth queries.

A proxy may carry a **boundary** deviation bound `e >= 0`, in model units:
every point of the CAD boundary is within `e` of the mesh and vice versa.
Supported constructions may prove it using closed-form chord and angular
bounds, including trimming curves. A tessellation setting or a finite set of
samples does not prove this bound. Boundary proximity does not certify which
side is material, or preserve cavities, components or solid occupancy.

A separate **occupancy certificate** may provide either or both closed sets
`S_in` and `S_out` for the actual closed CAD solid `S`, proving
`S_in ⊆ S ⊆ S_out` for whichever bounds are available. Analytic envelopes
or cells proved inside or enclosing the solid are possible constructions;
a watertight mesh, its winding, or offsetting by `e` is not sufficient on
its own. A construction must prove inclusion for the declared supported
domain, including any cavities and disconnected material. Preserve inclusion
under the query transform and numerical uncertainty; if that cannot be
proved, the affected certificate is unavailable for that query. Missing or
empty inner bounds provide no finite distance upper bound or overlap witness.

The deviation bound, the model tolerance (ADR-0050), the numerical error of
the query and any required clearance stay separate quantities (ADR-0028).
Results report each; none is hidden inside an inflated epsilon.

### 2. Query pipeline

1. **Broad phase.** A dynamic tree of world-space boxes certified to
   enclose the CAD solids, including transform and evaluation uncertainty.
   Discard a pair only when separation beyond the required clearance is proved.
2. **Proxy phase.** BVH traversal and triangle tests prioritize candidates
   and suggest witness locations for validation. The boundary Hausdorff
   estimate bounds only boundary-to-boundary distance; neither triangle
   separation nor proxy penetration classifies the CAD solids.
3. **Decision against occupancy certificates.** For closed CAD solids
   `A` and `B`, let `d` be their unsigned minimum distance. Where the
   respective bounds are available,
   `dist(A_out, B_out) <= d <= dist(A_in, B_in)`. Use a certified lower
   bound on the left and a certified upper bound on the right, rounded
   conservatively. Validated points on the original solids can also give a
   feasible upper bound. Do not use an unavailable bound or an unvalidated
   mesh witness to close an interval.
   - **Clear:** the lower bound strictly exceeds the required clearance `c`.
   - **ClearanceViolation:** a positive lower bound proves disjointness and
     a certified upper bound establishes `d <= c`.
   - **Interference:** prove a common point in the interiors of both inner
     solids (or use an independent CAD interior witness). This proves
     `d = 0` but does not bound penetration depth. Outer-volume overlap
     and inner-boundary contact do not prove interference.
   - **Contact** needs ADR-0049 classification. Refine with ADR-0049 when
     evidence is missing or inconclusive, or the requested distance
     enclosure is still too wide. If refinement cannot settle the request
     within the work budget, return ADR-0049's Unresolved outcome with any
     valid partial bounds. Never substitute a mesh verdict.
4. **Strategies.** The narrow-phase strategy is selected through the capability
   mechanism of ADR-0003 (external polymorphism), not inheritance. Planned
   strategies are BVH triangle tests and convex-piece distance with
   penetration depth. Penetration depth stays a separate optional capability
   as in ADR-0049.

### 3. Interactive mode

An explicitly requested interactive mode accepts uncertified proxies and
returns results labelled Approximate. These never use the ADR-0049 outcomes
Clear or Interference. They must not be stored as evidence, passed to
ADR-0041 as certified results, or used to skip an exact check at a decision
point. The mode exists for responsiveness, not for verification.

### 4. Motion and updates

Bodies move by rigid transform. A pose change updates the body bounds and does
not rebuild the BVH. Continuous queries follow ADR-0049 section 4: they need a
motion provider with conservative swept bounds or certified displacement
bounds, and a pose callback alone supports sampled diagnostics only, labelled
as such. The proxy adds no new motion semantics.

### 5. Ownership and boundaries

- Proxies and BVHs live in an explicitly owned workspace keyed by shape
  revision. A stale revision is a structured error, never a silent reuse.
- ADR-0044 still owns tri-dexel stock. Proxy queries cover tool, holder,
  machine, fixture and protected-part geometry, not evolving stock.
- Parallel build and traversal obey ADR-0007: declared results are identical
  at any thread count, and witness tie-breaking is deterministic.
- Module and library names are deferred to implementation under ADR-0033. No
  dependency is added by this ADR.

## Consequences

- Repeated pose queries can run against a compact local-space structure and
  reach exact geometry only for ambiguous pairs.
- Every definitive proxy answer records the inclusion proof and query bound
  or interior witness that justified it. Boundary-only evidence can guide
  refinement but cannot weaken the guarantee.
- Definitive proxy decisions are limited to supported occupancy proofs.
  Other geometry still uses ADR-0049 refinement or explicitly approximate
  interactive results.
- The proxy is a second representation that must stay consistent with the
  B-rep, which adds revision tracking and memory cost.
- This ADR establishes no real-time guarantee or speed advantage over any
  other library. Those need scoped measurements at equal geometry, motion and
  assurance (ADR-0043). No code or runtime behaviour changes with this ADR.

## Verification

Prototype on the analytic domain used for ADR-0049 stage 1 and publish
revision-bound evidence under ADR-0041.

- **Certificate oracles:** validate the declared inclusion construction
  independently on the claimed domain, including cavities, multiple
  components, and transformed instances. Samples may find violations but
  do not substitute for proof. Check any claimed boundary deviation
  separately from occupancy.
- **Contained solid (false Clear guard):** concentric filled cubes with
  half-widths 2 and 1 and exact boundary meshes have triangle distance 1
  but CAD solid distance 0. Require Interference with a valid interior
  proof, otherwise refine or return Unresolved; never Clear.
- **Filled cavity (false Interference guard):** take a closed cubical shell
  with inner and outer half-widths 1.75 and 2, and a centered filled cube
  of half-width 1. A filled outer-cube proxy for the shell has two-sided
  boundary deviation 0.25, yet overlaps the other proxy while the CAD
  clearance is 0.75. An occupancy proof must reject any inner proxy that
  fills the cavity. Require Clear for `c < 0.75` and ClearanceViolation
  for `c >= 0.75` if resolved; otherwise Unresolved. Never Interference;
  any reported CAD distance enclosure must contain 0.75.
- **Threshold and evidence checks:** exercise both operand orders, missing
  inner and outer certificates, tangency, and disjoint pairs with clearance
  below, at and above `c`. Do not return Contact from a zero-containing
  interval or return a distance tighter than the available evidence.
- **Agreement with ADR-0049:** on every pair both paths accept, the proxy path
  and the exact path give compatible outcomes and their distance enclosures
  are consistent. Where an independent exact distance is available, each
  reported enclosure must contain it. Neither enclosure has to contain
  the other.
- **Interactive labelling:** an uncertified proxy never yields Clear or
  Interference, and the label survives serialisation and journals.
- **Pose independence:** results after N pose updates equal results for a fresh
  proxy at the final pose within numerical bounds, without a BVH rebuild.
- **Determinism:** identical declared results at multiple thread counts
  (ADR-0007).
- **Performance:** report cold build, warm pose-update and query latency,
  throughput, memory, candidate fraction escalated to exact refinement, and
  Unresolved rate, with hardware, compiler and thread count (ADR-0043).
  Compare like-for-like with the exact path of ADR-0049 at the same assurance.

Acceptance requires independent occupancy and distance checks and both
false-classification guards on the declared domain before any claim of
certified proxy support.
