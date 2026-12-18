# ADR-0061: Automatic differentiation compatibility as a permanent release gate

- **Status:** Accepted (owner decision, 2026-12-18)
- **Date:** 2026-12-18
- **Owner:** Onur Tuncer
- **Phase:** All releases from v0.2 onward
- **Related:** ADR-0003, ADR-0007, ADR-0008, ADR-0015, ADR-0021, ADR-0045, ADR-0052, ADR-0054, ADR-0055

## Context

AD compatibility is a permanent kernel quality requirement, alongside geometric
correctness, numerical robustness, determinism and performance. Requiring it
only at v0.9 would permit architectural regressions in earlier milestones.
Conversely, requiring a derivative of every operation or topology event now
would confuse compatibility with complete differentiability.

## Decision

Every final release (major, minor or patch) from v0.2 onward must pass a
revision-bound AD qualification gate. Candidates may expose open gates but
must not be promoted to a final release while any mandatory gate is open.
The supported derivative domain is cumulative and staged by the roadmap;
this decision does not retrospectively qualify v0.1, accelerate all v0.9
features, or accept the entirety of the still-proposed ADRs 0021 and 0045.

1. **Capability contract.** Each new or changed public geometric operation
   declares its active parameters and units, correspondence/tracking
   convention, regularity assumptions, supported JVP/VJP products and
   exclusions. No missing declaration or silently zero unsupported derivative.
   An explicit NotSupported is acceptable only outside the mandatory scope
   for that release, with reason and planned disposition recorded. New
   algorithms must not foreclose later sensitivities without reviewed rationale.
2. **Scalar and backend compatibility.** Preserve scalar-generic numerical
   geometry and the supported active-input domain, including tape replay for
   admissible active values with unchanged passive inputs and branch structure.
   Keep robust predicates, topology and certified primal decisions separate.
   CppAD remains optional and outside kernel library linkage (ADR-0045);
   native derivative products stay backend-neutral. No new mandatory AD
   runtime dependency.
3. **Implicit operations.** Differentiate defining equations, not solver
   iterations. Record residuals, state and parameter linearisations (or
   equivalent matrix-free actions), tracking constraints where needed, and
   conditioning. Do not change ADR-0052's space-curve meeting semantics.
4. **Events.** Derivative validity must be tied to certified primal evidence
   and local regularity. Distinguish Valid, NearEvent, Nondifferentiable,
   Indeterminate and NotSupported as appropriate. Unresolved or nonsmooth
   cases must not return a usable gradient disguised as a success. Test
   tangencies, singularities, boundary changes, overlaps and branch switching
   where applicable. A topology-changing event need not be differentiable.
5. **Non-regression.** Previously qualified derivative domains, products,
   statuses, tape compatibility and documented performance gates may not
   silently regress. A deliberate incompatible change needs an owner-reviewed
   ADR, release/migration notes and the applicable versioning policy; a
   known failing mandatory test cannot be waived by relabelling the operation.
6. **Qualification.** For every advertised product, require an independent
   analytic, AD or high-accuracy oracle, directional Taylor convergence on
   smooth tracked cases and the adjoint identity where both products exist,
   with documented scales, tolerances and regularity assumptions. Verify
   immutability and determinism where relevant. Use finite differences for
   verification, not as the derivative definition. Test negative/status
   cases and record coverage of active parameters. Preserve applicable
   primal benchmark gates and report derivative costs for changed hot paths.

## Release evidence

Each acceptance ledger must have an explicit AD gate, with evidence at the
exact candidate commit. Record operation family and supported domain, parameter
bindings, products and statuses, test/oracle identifiers, CI run links,
performance evidence where applicable, unresolved limitations and owner review.
Evidence must include:

- Passing capability-registration and dependency-policy checks.
- A passing CppAD-enabled integration build and tests on the reference Linux
  toolchain, and equivalent evidence on each platform on which AD backend
  compatibility is advertised. Record any platform exclusions explicitly.
- Passing native derivative and event-status regressions for the cumulative
  supported domain on the release's supported platforms.
- A reviewed coverage inventory showing no missing mandatory product or
  unexplained loss of prior coverage. Tests that were not run, planned tests
  and historical green runs alone are not candidate qualification.

For v0.2 this adds a permanent qualification requirement to the existing
ADR-0021 stage-4 intersection gate, including each advertised handler's
linearisation/regularity contract and the required analytic JVP proof.
Later moving trims, Boolean sensitivities, higher-order derivatives and
end-to-end optimisation remain staged unless explicitly promoted by the
owner. All mandatory existing release gates remain in force.

## Consequences

AD compatibility must be considered in algorithm reviews, CI evidence and
every release decision, even when a particular product is not yet supported.
This is a release policy, not an assertion that all gates already pass or
that all geometry is smooth. Release evidence and implementation work remain
necessary. Existing tests and CI are reused; automated enforcement may be
extended separately without weakening this gate.
