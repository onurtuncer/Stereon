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
3. **Proxy tier with explicit, certified approximation bounds, plus a clearly
   labelled uncertified mode.** Certified use is possible where the deviation
   between the mesh and the CAD surface is bounded; elsewhere only the labelled
   interactive mode applies. Costs an extra representation and a deviation
   bound for each supported surface class.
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

Each proxy carries a deviation bound `e >= 0`, in model units, such that every
point of the CAD boundary lies within `e` of the mesh and every point of the
mesh lies within `e` of the CAD boundary. The bound is a certificate, not a
tessellation setting:

- For supported analytic surfaces the bound comes from closed-form chord and
  angular deviation, including trimming curves.
- For other surfaces no certificate exists until a bounding method is accepted
  under a later stage. Such proxies are uncertified and are only valid in the
  interactive mode of section 3.

The deviation bound, the model tolerance (ADR-0050), the numerical error of
the query and any required clearance stay separate quantities (ADR-0028).
Results report each; none is hidden inside an inflated epsilon.

### 2. Query pipeline

1. **Broad phase.** A dynamic bounding-box tree over world-space bounds. Bounds
   enclose geometry, the deviation bound and transform uncertainty. A pair is
   discarded only when separation beyond the requested threshold is proved.
2. **Proxy phase.** BVH traversal and a narrow-phase strategy produce a mesh
   distance `dm` for the pair, with witness triangles.
3. **Decision against the certificate.** With deviation bounds `ea` and `eb`,
   the true distance satisfies `dm - ea - eb <= d <= dm + ea + eb`. This
   enclosure is returned in the form ADR-0049 requires.
   - If the lower end exceeds the clearance `c`, the outcome is Clear.
   - If mesh interpenetration exceeds `ea + eb`, the outcome is Interference.
   - Otherwise the pair is a candidate and is passed to ADR-0049 refinement on
     trimmed geometry (the escalation step), or is Unresolved if refinement is
     not available within the work budget.
   No proxy result becomes Contact; contact needs the shared classification
   predicates.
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
- Every certified answer states how much of it rests on mesh deviation, so the
  gain in speed cannot silently weaken the guarantee.
- Certified proxies are limited at first to surface classes with a deviation
  bound. Freeform surfaces stay interactive-only until a bounding method is
  accepted.
- The proxy is a second representation that must stay consistent with the
  B-rep, which adds revision tracking and memory cost.
- This ADR establishes no real-time guarantee or speed advantage over any
  other library. Those need scoped measurements at equal geometry, motion and
  assurance (ADR-0043). No code or runtime behaviour changes with this ADR.

## Verification

Prototype on the analytic domain used for ADR-0049 stage 1 and publish
revision-bound evidence under ADR-0041.

- **Certificate oracle:** for every supported surface class, the sampled
  two-sided deviation between mesh and surface never exceeds the claimed `e`.
  A violation fails the proxy build or the test.
- **No false Clear:** separated, tangent, overlapping and fully contained
  analytic solids, with clearance below, at and above `c`, including cases where
  the proxy distance is positive but the exact distance is zero or negative.
  Every outcome is correct or explicitly Unresolved.
- **Agreement with ADR-0049:** on every pair both paths accept, the proxy path
  and the exact path give compatible outcomes and the proxy enclosure contains
  the exact enclosure.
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

Acceptance requires the certificate oracle and the no-false-Clear gate on the
declared analytic domain before any claim of certified proxy support.
