# ADR-0065: Modular arithmetic and exact algebraic certification

- **Status:** Proposed
- **Date:** 2026-12-21
- **Owner:** Onur Tuncer
- **Phase:** 2 (experimental intersection certification); 3–4 (staged integration)
- **Related:** [ADR-0002](0002-numeric-robustness.md), [ADR-0006](0006-error-handling.md), [ADR-0007](0007-threading-and-determinism.md), [ADR-0010](0010-ssi-strategy.md), [ADR-0021](0021-shape-derivatives.md), [ADR-0029](0029-intersection-and-classification-outcomes.md), [ADR-0047](0047-numerical-operation-completion-and-publication.md), [ADR-0050](0050-tolerant-topology.md), [ADR-0053](0053-metamorphic-testing.md), [ADR-0054](0054-topological-event-detection.md), [ADR-0055](0055-geometric-assurance-profiles.md), [ADR-0060](0060-equivalent-intersection-benchmarks.md), [ADR-0063](0063-permanent-ad-release-gate.md)

## Context

Analytic and numerical surface–surface intersection algorithms are efficient for regular configurations, but near tangencies, multiple roots, coincident components and higher-order singularities can defeat floating-point filters or make subdivision prohibitively expensive. A small residual, agreement between approximate solvers or a singular Jacobian is not a certificate of the real intersection topology.

For suitable polynomial and rational geometry, computational algebraic methods inspired by arithmetic geometry offer a complementary route: calculate over finite fields, reconstruct exact quantities where justified, then establish the required real-geometric statements. Modular methods may avoid coefficient swell, but their costs, applicability and benefit relative to existing exact predicates and certified numerics must be measured.

This decision extends, rather than supersedes, ADR-0002. It does not require exact constructions throughout Stereon, a general computer algebra system, or universal algebraic treatment of geometry.

## Options

1. **Retain only current filtered predicates and certified numerics.** Minimal architecture and fast regular cases; some algebraic degeneracies may remain unresolved or expensive.
2. **Use arbitrary-precision rational or algebraic arithmetic throughout.** Simple exact semantics on eligible inputs, but potentially excessive coefficient growth, runtime and memory costs; not a general solution for transcendental or uncertain geometry.
3. **Introduce an adaptive modular/exact certification backend.** Reuse existing solvers and invoke exact algebra only when useful; requires sound reconstruction, independent certificate checking and disciplined domain contracts.

## Decision

**Adopt option 3 as an experimental architecture, subject to the verification gate below.** The existing intersection engine owns dispatch, construction and publication. The proposed arithmetic backend supplies narrowly scoped evidence, not an alternative B-rep engine.

### 1. Adaptive escalation

Use the cheapest method capable of establishing the requested claim:

- Existing analytic and floating-point filters, including exact expansion predicates where applicable.
- Certified interval arithmetic, Bernstein bounds, subdivision and existing local reduction methods.
- Modular polynomial arithmetic, subresultants and elimination when the input admits a sound exact representation.
- Direct exact integer/rational arithmetic, verified reconstruction, algebraic real-root isolation and local topology analysis as needed.

This is a dispatch policy, not a mandatory linear sequence. Cheap exact predicates may bypass modular arithmetic. Every path must obey existing assurance, budget, error and publication contracts. Exhaustion returns the applicable unresolved or unsupported outcome; it never implies an empty intersection.

### 2. Exact input semantics

An adapter must declare its authoritative input, coefficient domain, parameter and trim domains, representation conversion and denominator conditions. Finite stored binary floating-point values may be interpreted exactly as dyadic rationals, but this certifies the resulting nominal equations only, not idealized CAD intent or uncertain measurements. Derived coefficients must be formed exactly from authoritative data or have a separately justified error model. Rounded implicitization is not exact implicitization.

Initially support explicitly eligible analytic quadrics and exact polynomial patches. Rational Bézier/NURBS patches are a later extension after denominator nonvanishing, knot-span, parameter-domain and trimming obligations are verified. Saturation or explicit exclusion of denominator-zero and other extraneous components is required where applicable. Nonalgebraic or uncertain inputs remain on supported numerical paths. Exact equality must not override ADR-0050's tolerant-topology semantics.

### 3. Modular proof obligations

For an exact integer expression A and prime p, A mod p != 0 proves A != 0. For rational expressions, denominator clearing must be valid and modular inverses require nonzero denominators modulo p. Zero residues at finitely many primes alone do not prove exact zero. A residue alone does not establish the sign of A or the number of real roots.

For pairwise coprime moduli with product M, a proven bound |A| <= B and M > 2B permit unique signed integer reconstruction. Rational reconstruction requires documented numerator/denominator bounds and a uniqueness argument, or independent exact verification of the reconstructed claim. A candidate that merely agrees at additional primes is not an exact proof.

Polynomial degree drops, vanishing leading coefficients, denominator failures and incompatible modular structures must be detected or handled by algorithm-specific soundness checks. Bad primes must not silently determine a characteristic-zero conclusion. Modular GCD, resultant, factorization or Gröbner output may be used only with a documented theorem or independently verified characteristic-zero identities sufficient for the particular claim. For example, common-factor divisibility alone does not establish maximality of a GCD. Modular heuristics may guide a search but cannot authorize a certified result.

### 4. Real intersection and singularities

For implicit polynomial surfaces F = G = 0, the ideal generated by F, G and the three components of grad(F) cross grad(G) identifies rank-deficient intersection candidates. It does not, by itself, distinguish isolated tangencies, nodes, cusps, overlaps, nonreduced components or a topology-changing event.

Combine modular elimination or exact polynomial identities with real-root isolation, multiplicity analysis, local Lyapunov–Schmidt reduction where its hypotheses hold, certified local branch analysis and connectivity/coverage checks. Treat positive-dimensional and coincident components separately from isolated-root problems. Respect the original parameter and trim domains, including boundary events. Certifying local roots does not certify global branch completeness.

### 5. Evidence and module boundaries

Place the initial implementation under the existing robust/numerical layer, with a provisional internal C++ module such as `Stereon.Robust.Arithmetic`. Follow repository naming, dependency and C++26 policies. Do not commit to a new public API, external CAS, arbitrary-precision dependency or ABI before review.

Keep exact arithmetic independent of geometry and topology. Geometry-specific polynomial adapters and consumers belong in the appropriate intersection layer. Reuse existing assurance and outcome types, rather than introduce a universal certification Boolean.

Each retained certificate must identify its claim, exact input or reproducible canonical representation, domain, algorithm/version, proof witnesses and required verification steps. An independently callable checker must reject malformed or mismatched evidence. Certificate storage on hot paths is not mandatory; reproducible evidence and provenance are. Prime schedules, work budgets, reductions and published results must be deterministic under supported thread counts. Report escalation reasons, prime rejection, resource use and unresolved outcomes.

### 6. Automatic differentiation

Comply with ADR-0063 from the first implementation. Exact predicates, finite-field computation, reconstruction, discrete dispatch and topology decisions remain outside active scalar arithmetic and AD tapes. Preserve scalar-generic numerical constructions. On a regular tracked branch, differentiate the defining equations with an appropriate tracking constraint, not the modular algorithm or solver iterations. A derivative is valid only on its declared regularity and correspondence domain; certification of a primal point is not a derivative certificate. Respect existing event, tape-replay and unsupported-derivative contracts. No mandatory AD runtime dependency or regression of the cumulative AD release gate is permitted.

## Consequences

- Potentially cheaper, exact degeneracy decisions and stronger evidence for eligible polynomial intersections; no general speedup or complete SSI guarantee is claimed.
- Additional implementation and maintenance costs: exact conversion, modular arithmetic, reconstruction, real-algebraic checks and reproducibility.
- Existing numerical construction, topology, tolerance and release contracts remain authoritative. Exact algebraic coordinates need not be stored in the public B-rep.
- Work is staged as research/prototype activity alongside v0.2; it does not add a blanket v0.2 blocker or waive any current release gate. Production promotion requires owner review and scoped assurance evidence.

## Verification

| Stage | Deliverable and pass criteria |
| --- | --- |
| P0 | Prime-field operations, exact dyadic/integer conversion, nonzero witnesses and checker. Test against independent exact arithmetic, including overflow, denominator rejection, zero residues and deliberately bad primes. |
| P1 | Univariate polynomial GCD/subresultants and resultant witnesses. Verify against independent exact oracles, degree-drop fixtures and common/repeated-factor examples. |
| P2 | CRT and rational reconstruction. Prove or independently verify every accepted reconstruction; test bounds, ambiguity and corrupted certificates. |
| P3 | Real-root isolation and multiplicity on a declared polynomial domain. Establish disjoint isolating intervals, complete root counts on that domain, and correct handling of multiple roots and boundaries. |
| P4 | One scoped quadric intersection integration. Cover transverse, disjoint, tangent, coincident and near-degenerate cases within the supported domain; certify the actual claimed topology or return explicit unresolved outcomes. |
| P5 | Selected higher-order singularity and local connectivity fixtures; integrate with existing local reduction and event work. Establish branch count, incidence and connectivity, not just residuals. |
| P6 | Rational patch extension, contingent on a reviewed exact representation and domain/denominator/trim certification strategy. |

Acceptance of this ADR requires owner review and P0–P2 verification. Each production integration is separately gated by its relevant stages and the operation's existing contracts. Require zero false certified outcomes on deterministic adversarial and independently checked fixtures; mutation tests must detect corrupted proof evidence. Include scale/translation/operand-order metamorphic tests where their transformations preserve the specified exact geometry semantics. Verify deterministic results, bounded failure behavior and passing mandatory AD tests. Record exact commit, tests, CI and remaining unsupported cases in the assurance inventory.

Benchmark against the existing certified Stereon path and direct exact arithmetic; compare with CGAL and OCCT only on equivalent supported workloads and distinguish their assurance levels (ADR-0060). Record median and tail latency, allocation/memory, coefficient growth, prime counts, fallback frequency, unresolved cases and correctness. Provisional performance criterion: no more than 5% median regression on unaffected regular SSI workloads under repeatable measurements, without relaxing any stricter existing gate. Demonstrate a measurable robustness or performance benefit on a targeted hard-case corpus before enabling modular dispatch by default. No speedup is presumed.
