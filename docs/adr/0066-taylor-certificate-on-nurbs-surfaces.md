# ADR-0066: The Taylor certificate on NURBS surfaces, and sample spacing for fitted branches

- **Status:** Accepted (owner, 2026-12-28)
- **Date:** 2026-12-28
- **Owner:** Onur Tuncer
- **Phase:** 2 (v0.2, performance of the generic intersection)
- **Related:** [ADR-0007](0007-threading-and-determinism.md), [ADR-0009](0009-parameter-space-representation.md), [ADR-0010](0010-ssi-strategy.md), [ADR-0022](0022-function-complexity.md), [ADR-0060](0060-equivalent-intersection-benchmarks.md); issue [#155](https://github.com/onurtuncer/Stereon/issues/155)

## Context

An intersection branch is published only with a certificate that its space curve stays within the resolution of both surfaces (ADR-0009). `CertifyDeviation` bounds f(t) = c(t) − S(p(t)) over spans of the parameter and bisects each span until its bound meets the target.

On elementary surfaces it has two bounds: the mean-value form, whose excess shrinks with the square of the span, and a Taylor form of the third order with its remainder from the fourth derivative. On B-spline surfaces it has only the first, because the surface may lose smoothness across a knot line (`SurfaceTrace::HasTaylor` is false).

Measured on main at 17262a3, one pass over the 12 `nurbs-cylinder-cylinder` fixtures, on two cores:

- certification takes 77 % of the CPU time and the search 18 %;
- the bisection visits 6.2 million spans to certify 1.07 million curve pieces, about six per piece.

There are so many pieces because the marcher still spaces its samples by the distance of a straight chord from the surfaces (`ChordHolds`). That suited the polylines published before #447. The published curves are now C² cubics, which need far fewer samples for the same accuracy.

The row misses the v0.2 speed gate. In elapsed time OCCT / Stereon is 0.029 on the AMD EPYC 7763 that decides the gate (run 52299170854), against a floor of 0.1.

## Options

1. **Keep the mean-value form and only space the samples wider.** The smallest change. Measured: a quarter of the pieces saves 17 % of the time, because the bisection cuts the longer pieces again.
2. **Add the Taylor form where the surface is smooth, and keep the spacing.** Removes the extra spans. The number of pieces stays far above what a cubic needs.
3. **Add the Taylor form, then space the samples for cubics.** Two changes, each verified alone. The second pays only once the first is in.
4. **Replace the certificate on polynomial pieces by an exact composition** of S and p in Bernstein form. The tightest bound, but the composition of a bicubic patch and a cubic pcurve has degree 18, and rational patches need a second one for the weight. More code and a new rounding analysis, for a certificate that option 3 already reduces to about one span per piece.

## Decision

**Option 3, in two pull requests.**

### 1. The Taylor form within one knot span

- Over a span whose enclosed pcurve box lies in one knot span of the surface in both directions, S is a quotient of polynomials. With its weight proved positive there, S has derivatives of every order, so the existing Taylor form applies unchanged.
- "In one knot span" means that both ends of the box find the same active span in each direction. A box that touches the next span does not qualify.
- Every other box keeps the mean-value form alone. A pcurve that crosses a knot line is bisected towards the crossing, as today. The bisection is not seeded at the crossings in this decision.
- The partials up to the fourth order come from the derivative nets of the homogeneous surface (w S, w), enclosed as the first and second are now, and from Leibniz's rule for the quotient. Nets beyond the degree are zero; the quotient's partials need not be.
- The mean-value form is tried first, from the point and first partials only. The higher partials are evaluated only where it misses the target. *(Changed on 2026-12-31, see the amendment.)*
- The bound stays the smaller of the two forms. The target, the span budget and the refutation by a witness do not change.

### 2. Sample spacing for fitted branches

- `ChordHolds` accepts a chord within 16 times the present bound. The factor sets where samples are placed. It proves nothing and cannot weaken the result: the certificate still decides, and a branch that fails it is marched again with the bound divided by four, as today.
- The retries rise from five to seven. 16 is four squared, so the sequence then passes through every spacing tried today, down to the same finest one. With five, the prototype refused a transverse node with a knot line 2^-6 beside it, which main answers (`GenericSSINodeTests.cpp`).
- The Newton stopping tests that are derived from the same bound keep its present value.
- Tangential branches follow the same rule and are certified within their declared tolerance, as today.

## Consequences

- Certification on NURBS surfaces costs about one span per curve piece.
- Published branches have about a quarter of the poles on the measured row, so later operations on them are cheaper too.
- **Published curves are less accurate than now, within the same guarantee.** The largest measured deviation on the row rises from 2.5e-10 to 2.2e-9. Results change numerically, so G2 records and any test that pins poles or spans must be regenerated and reviewed.
- Up to 15 derivative nets are stored per surface for each certification. They are built once.
- The certificate is a Tier C component (ADR-0022), and the first pull request extends what it accepts as proof. It needs the owner's review.
- **This does not meet the gate by itself.** What remains of the row is the search, about 5 s of the 7 s below, most of it on the two tilted node fixtures. That needs separate work.

## Verification

A prototype on #501 (not for merge) implements both parts. One pass over the 12 fixtures, two cores, elapsed time:

| Build | Time | Curve pieces | Spans visited | Largest deviation |
| --- | ---: | ---: | ---: | ---: |
| main | 16.9 s | 1 074 848 | 6 231 596 | 2.5e-10 |
| main, spacing only | 14.1 s | 269 064 | 5 130 448 | 2.2e-9 |
| Taylor form only | 11.1 s | 1 074 848 | 1 094 548 | 2.5e-10 |
| Both | 6.8 s | 269 064 | 292 552 | 2.2e-9 |

Factors of 64 to 1024 in place of 16 gain no more than 2 % and raise the deviation up to 7.6e-6.

Over all 21 B2.2 families, median of three, against #501: the counts of cases, missed, spurious, inexact and unresolved answers are the same on every row. With both parts, nurbs-cylinder-plane is 4.2 times faster, cylinder–cylinder 2.1, saddle–plane 1.4 and bump–plane 1.2. sphere–plane does not change, and the curved families, which do not take this path, stay within 6 %.

The prototype with both parts passes the certification tests (37 cases) and the whole intersection suite (623 cases, 3 860 930 assertions) in a release build. The table was measured before the two retries were added; with them the row took 7.2 s in two later runs, with the same pieces, spans and deviation. No sanitizer, Windows or macOS run has been made, and nothing was timed on the gate's CPU.

Pass criteria for the implementation:

1. **Soundness.** For polynomial and rational surfaces of degrees 1 to 5, a certified bound is never below the deviation sampled at 1 000 points per branch. Displacements of known size above the target are refused.
2. **Knot lines.** Pcurves that cross, touch and run along a knot line where the surface is only C⁰ or C¹ certify or refuse as before, and never with a bound below the sampled deviation. A test shows that the Taylor form is not used on a box that reaches the next span.
3. **Metamorphic relations** MR-01 to MR-04 (ADR-0053) on the new cases, in both operand orders.
4. **Completeness.** Every case that main answers still answers, the node beside a knot line above included. The NURBS release evidence, the higher-order scope fixtures and the B2 correctness counts are unchanged.
5. **Determinism.** Serial and parallel results stay byte-identical (ADR-0007).
6. **Speed.** At most 1.2 visited spans per piece on `nurbs-cylinder-cylinder`, and no B2.2 row slower by more than 10 % in a reference run on the gate's CPU.

## Amendment (2026-12-31)

Where the surface is smooth over a span, the higher partials are now evaluated at once, with the lower ones. The order in part 1 of the decision was meant to save them where the mean-value form suffices. Measured on `nurbs-cylinder-cylinder`, it suffices on 4 % of the spans (11 402 of 292 304), and on the rest the lower partials were enclosed twice. The bound does not change: it is still the mean-value form's where that meets the target, and the smaller of the two otherwise.
