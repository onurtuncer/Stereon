# ADR-0053 evidence at the merge of #380

Reviewed tree: `781bb715e519d49a70ccda1c50a8c5f466242952`. The review covers
the five records added by #380 and two separate evaluator precondition failures
found in the repair histories. The prior [owner decisions](intersection-metamorphic-review-package.md)
cover the 42 curve–surface MR-02 exceptions and PR-323. Inventory-wide owner
approval is a separate decision.

## Per-defect evidence

The named Catch2 fixtures in the inventory are deterministic. Their contexts
and tolerance overrides are in the test sources at the reviewed revision.

| Record | Transformation and independent expectation | Red evidence | Repaired evidence |
| --- | --- | --- | --- |
| PR-349 | MR-02. In either order the unit-square saddle and floor meet in four arms at (½,½,0). Each node end has no JVP/VJP value; regular samples still have derivatives. This compares event status, independent of which surface carries the pole binding. The cylinder control has eight node ends. | Controlled replay below disables node recognition in the products alone, leaving the result-aware Linearize overload and the independent boundary repair active. | [GCC 16 debug](https://github.com/onurtuncer/Stereon/actions/runs/46131047507/job/140936032411) |
| PR-349-boundary | MR-02. The same saddle/floor fixture evaluates regular outer ends in both orders. Those ends must remain evaluable on the closed unit square and return derivatives. | [Debug job at 8c577d8](https://github.com/onurtuncer/Stereon/actions/runs/45859036484/job/140044915393), test 620 aborted on an out-of-domain surface parameter; the cylinder test passed. [Repair 7a02a5a](https://github.com/onurtuncer/Stereon/commit/7a02a5aaa882161e7956c007dae636ddda95e221) clamps the parameters used for evaluation and refinement. | [Same named saddle test passed](https://github.com/onurtuncer/Stereon/actions/runs/46131047507/job/140936032411) |
| PR-350 | MR-02. The post crosses the V at its unique corner (0,0); an arch meets the post at its own end (1,1). Each order must yield a decided crossing at the prescribed position and nondifferentiable forward, reverse and point statuses. The smooth-joint fixture is a positive control. | Controlled replay below bypasses the planar joint check while preserving the primal and the curve–surface code. | [GCC 16 debug](https://github.com/onurtuncer/Stereon/actions/runs/46131404585/job/140937142887) |
| PR-352 | MR-02. The translated parabolas have one finite crossing. The bounded control requires one point with the closed-form parameters exchanged on swap. On unbounded domains, either a typed refusal or the single on-support point accepted by the JVP is admissible. | [Original seed and replay](https://github.com/onurtuncer/Stereon/pull/352#issuecomment-7216358268): seed 10340478410048779848; restoring the old primal put a point 5.64e36 from a support. | [Original fixture](https://github.com/onurtuncer/Stereon/actions/runs/46128732818/job/140929014191); both bounded orders checked in the replay below. |
| PR-361-cut-window | MR-01/02/03/04. A node on a requested cut has the half-branches given by the quadrics. The moved test checks their endpoints, geometry and requested parameter boxes after exchange, motion, scaling or chart change. | [Debug job at f63ebb3](https://github.com/onurtuncer/Stereon/actions/runs/45999639003/job/140507690437): the requested-cut, surface-end and moved-cut tests aborted. WindowOf took the square root of an interval with a negative lower endpoint when enclosing a sum of squares. This failure occurred during development of #361. | [Repaired debug job](https://github.com/onurtuncer/Stereon/actions/runs/46306305766/job/141482339726) |
| PR-364 | MR-04. Reversing one identical polynomial or rational arc maps its endpoints and reverses overlap orientation. The strict corpus companion rejects undocumented refusals. | [Pre-repair exhaustive output](https://github.com/onurtuncer/Stereon/actions/runs/45857747650/job/140040479322): 3,048 answered, 120 documented refusals, 48 undocumented. The old job allowed those 48 and exited successfully. | [Post-repair exhaustive output](https://github.com/onurtuncer/Stereon/actions/runs/46960385265/job/143746398232): same 3,216 cases per gate, 3,096 answered, 120 documented refusals, zero undocumented. |
| PR-376 | MR-04. Exact knot insertion on either surface preserves the known tangential branch. Its ends, sample positions, contact class and pcurve bounds are checked. The qualification is limited to the smooth exact inputs of #376. | [Repair author's replay](https://github.com/onurtuncer/Stereon/pull/376): on 5f135d6 with the new tests, six of seven multipatch tests failed with IntersectionFailed; the refusal control passed. The repaired suite passed 5,212 assertions in seven cases. | [Native debug job](https://github.com/onurtuncer/Stereon/actions/runs/47657091495/job/146106005659), including the direct and exact-insertion tests. |

## Controlled replay

Start from the #380 merge and use the strengthened PlanarConicFarRootTests.cpp
from this review. Build the `stereon_intersect_tests` target with
`gcc16-debug`. The local Linux x86-64 replay used GCC 16.2.0, CMake 4.5.1,
Ninja, `-DCMAKE_CXX_FLAGS_DEBUG=-O0` and `-DSTEREON_WITH_CPPAD=OFF`. Only
the three listed test translation units were linked for the local run. The
unmodified baseline kernel sources and contract settings matched the preset. Use each
inventory test title as a Catch2 filter and pass `--rng-seed 53`.

Apply each single edit in isolation, rebuild, run its filters twice, then
restore the production file and rebuild before processing the next fault.

| Record | Production edit |
| --- | --- |
| PR-349 | In Linearization.cpp, pass `false` in place of `AtNode(branch, samples[k].Parameter, nodes)` in the product sample loop. |
| PR-350 | In PlanarLinearization.cpp, replace the assignment combining the two operand joint predicates with `s.AtJoint = false;`. |
| PR-352 | In PlanarConics.cpp, disable only the `requested` guard that rejects a root off B's parametrisation in KeepRoot. |

The repaired baseline and final restored build passed every filter below.
Both fault runs reproduced the same failed assertions. The complete local
three-file executable passed 868 assertions across ten test cases after
restoration.

| Filter (see inventory for Catch2 titles) | Failures per fault run | Assertions passed after restoration |
| --- | ---: | ---: |
| #349 equal cylinders | 67 | 380 |
| #349 transverse saddle/floor, both orders | 32 | 240 |
| #350 corner, both orders | 8 | 32 |
| #350 own end, both orders | 16 | 64 |
| #352 far-chart parabolas, both orders | 6 | 12 |

For #352 the disabled guard admits an extra crossing and the product
rejects it as stale in both orders. On the repaired run both unbounded
orders returned the permitted refusal and both bounded controls resolved.

## Historical sources checked

The [previous triage](intersection-metamorphic-triage.md) covers merged PRs
through #342. For this update the first-parent merge history from 09c0505 to
781bb71 was checked alongside changes to regression comments and the corpus
since cbeddfb (#263), including removed lines. The closed-issue search for
2026-11-12 through 2026-12-08 returned #160 (Boolean drill grids), #195
(tracked by PR-339), #309 (test oracle, #310) and #336 (PR-326).

- The #345/#355 Taylor hand-over is a change in the minimising branch; #304
  separately covers the genuine closest-approach precision defect. #290,
  #303 and #310 correct test comparisons. #368 restores trace coverage for
  the already inventoried narrow-sphere-seam defect after #360.
- The corpus relaxations and removals of declared refusal marks must be read
  against the contract in force at the time. #358 removed 18 permission
  marks after adding near-coaxial support. #371 remains in the v0.2
  acceptance ledger. #378 extends #376 to a rounded interior double knot
  that #376 explicitly excluded.
- The independent boundary fault fixed within #349 and the interval
  precondition failure within #361 have their own entries above. Neither
  is evidence for the pre-#349 singular derivative.

Reproduce the source inventory with `git log --first-parent 09c0505..781bb71`
and `git log --first-parent -p cbeddfb..781bb71 -- tests/intersect corpus`.
This review is bounded by the named revisions. Recheck intervening changes
at the release candidate.
