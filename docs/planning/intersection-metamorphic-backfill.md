# Intersection defect-to-metamorphic regression ledger

- **Status:** Historical inventory approved through #380 on 2026-12-08 (see the owner review package below)
- **Date:** 2026-11-11
- **Policy:** [ADR-0053](../adr/0053-metamorphic-testing.md)
- **Scope:** Confirmed repairs and candidate defects identified from merged Stereon PR titles,
  recent regression tests and the intersection adversarial suite.
- **Owner review package:** [the evidence for each family's cells and the defect records, at one revision](intersection-metamorphic-review-package.md)

## Rules

Every **confirmed** intersection defect is a permanent obligation under
ADR-0053: preserve a failing direct reproducer, add at least one applicable
metamorphic regression with independent geometric/semantic checks, and show
that the original fault is detected. If no sound nontrivial relation applies,
record a reviewed mathematical exception and an independent oracle.

The dated batches below preserve the state of the audit at each revision. PR titles
identify leads, not necessarily unique or confirmed defects. The backfill
is not complete until all relevant merged repairs, regression comments,
issues and corpus failures are examined. Keep entries visible until their
verification evidence is linked; do not silently change status to complete.

## Known repair entries

| PR / defect | Failure mode | Candidate MR | Current evidence | Backfill state |
| --- | --- | --- | --- | --- |
| [#200](https://github.com/onurtuncer/Stereon/pull/200) | Quadric root placement from far line origin | MR-01, MR-04 | MR PR-200 test; masked on current main by #205, red by a two-site replay ([triage](intersection-metamorphic-triage.md)) | verified (agent review; owner review pending) |
| [#205](https://github.com/onurtuncer/Stereon/pull/205) | Far-origin line collapses two crossings | MR-01, MR-04 | Priority campaign in `MetamorphicRegressionTests.cpp`; replay and fault catalogue linked in JSON | verified (fault killed by `mutate.py`, batch 2 [triage](intersection-metamorphic-triage.md); owner review pending) |
| [#206](https://github.com/onurtuncer/Stereon/pull/206) | Singleton-domain coplanar curve lost | MR-04, MR-07 | Priority campaign in `MetamorphicRegressionTests.cpp`; replay and fault catalogue linked in JSON | verified (fault killed by `mutate.py`, batch 2 [triage](intersection-metamorphic-triage.md); owner review pending) |
| [#207](https://github.com/onurtuncer/Stereon/pull/207) | Tiny traced branch/sliver discarded | MR-01, MR-03 | MR PR-207 test; fault killed by `mutate.py` ([triage](intersection-metamorphic-triage.md)) | verified (agent review; owner review pending) |
| [#218](https://github.com/onurtuncer/Stereon/pull/218) | Line–cone result depends on line origin | MR-04, MR-01 | Priority campaign in `MetamorphicRegressionTests.cpp`; replay and fault catalogue linked in JSON | verified (fault killed by `mutate.py`, batch 2 [triage](intersection-metamorphic-triage.md); owner review pending) |
| [#230](https://github.com/onurtuncer/Stereon/pull/230) | Plane–ellipsoid tangent and longitude-box errors | MR-02, MR-04 | Original PR's tangent/pole tests already swap operands; test stability and link replay evidence | verified (fault killed by `mutate.py`, batch 2 [triage](intersection-metamorphic-triage.md); owner review pending) |
| [#236](https://github.com/onurtuncer/Stereon/pull/236) | Two corpus-declared SSI configurations incorrect | MR-01, MR-02, MR-03 | Two ElementaryPairs defects, PR-236 and PR-236-tangent; MR tests, faults killed by `mutate.py` ([triage](intersection-metamorphic-triage.md)) | verified (agent review; owner review pending) |
| [#238](https://github.com/onurtuncer/Stereon/pull/238) | Property counterexamples from CI seeds | Relation depends on exact counterexample | PlaneEllipsoid pole-rate defect; MR PR-238 test, fault killed by `mutate.py` ([triage](intersection-metamorphic-triage.md)) | verified (agent review; owner review pending) |
| [#239](https://github.com/onurtuncer/Stereon/pull/239) | 3D line resolution semantics differed from spline | MR-02, MR-03 | Owner decision 2026-11-12: a contract change, not a defect; the residual it documented is closed by #241 ([triage](intersection-metamorphic-triage.md)) | not a defect |
| [#240](https://github.com/onurtuncer/Stereon/pull/240), [#241](https://github.com/onurtuncer/Stereon/pull/241) | B-spline curve meeting on domain boundary | MR-04, MR-02 | One root cause, shared PR-241 fault killed by `mutate.py` ([triage](intersection-metamorphic-triage.md)) | verified (owner review pending) |
| [#244](https://github.com/onurtuncer/Stereon/pull/244) | Near-axis sphere–cone contact misclassified as points | MR-02, MR-01 | Priority campaign in `MetamorphicRegressionTests.cpp`; replay and fault catalogue linked in JSON | verified (fault killed by `mutate.py`, batch 2 [triage](intersection-metamorphic-triage.md); owner review pending) |
| [#247](https://github.com/onurtuncer/Stereon/pull/247) | Unequal near-parallel cones falsely coincident | MR-02 | Priority campaign in `MetamorphicRegressionTests.cpp`; replay and fault catalogue linked in JSON | verified (fault killed by `mutate.py`, batch 2 [triage](intersection-metamorphic-triage.md); owner review pending) |

## Candidate repairs needing defect classification

The following merged PRs also touch intersections, robustness or regressions,
but their defects and required MRs must be established from the diffs before
counting or closing obligations. Batch 1 of the
[triage](intersection-metamorphic-triage.md) records PR-75, PR-90, PR-106,
PR-126 and PR-135 as `not a defect`, since none changes an intersection handler,
and PR-112, PR-120, PR-159 and PR-194 as `fixture captured`. Batch 2 verifies PR-112 (with
PR-112-budget split out), PR-120 (repaired in #118) and PR-159. PR-194 stays one
obligation (owner decision) and is verified with all six root causes' faults killed:

- [#75](https://github.com/onurtuncer/Stereon/pull/75),
  [#90](https://github.com/onurtuncer/Stereon/pull/90),
  [#106](https://github.com/onurtuncer/Stereon/pull/106),
  [#112](https://github.com/onurtuncer/Stereon/pull/112),
  [#120](https://github.com/onurtuncer/Stereon/pull/120),
  [#126](https://github.com/onurtuncer/Stereon/pull/126),
  [#135](https://github.com/onurtuncer/Stereon/pull/135),
  [#159](https://github.com/onurtuncer/Stereon/pull/159),
  [#194](https://github.com/onurtuncer/Stereon/pull/194).

## Leads after #263

The [inventory audit after #263](intersection-metamorphic-triage.md) adds:
- untriaged confirmed-defect leads: [#271](https://github.com/onurtuncer/Stereon/pull/271), [#289](https://github.com/onurtuncer/Stereon/pull/289), [#301](https://github.com/onurtuncer/Stereon/pull/301), [#304](https://github.com/onurtuncer/Stereon/pull/304), [#312](https://github.com/onurtuncer/Stereon/pull/312), [#315](https://github.com/onurtuncer/Stereon/pull/315), [#316](https://github.com/onurtuncer/Stereon/pull/316), [#317](https://github.com/onurtuncer/Stereon/pull/317), [#318](https://github.com/onurtuncer/Stereon/pull/318), [#322](https://github.com/onurtuncer/Stereon/pull/322), [#323](https://github.com/onurtuncer/Stereon/pull/323);
- leads that are not intersection defects: [#267](https://github.com/onurtuncer/Stereon/pull/267), [#281](https://github.com/onurtuncer/Stereon/pull/281), [#295](https://github.com/onurtuncer/Stereon/pull/295).

Merged pull requests only were audited; issues and corpus failures since #263 were not.

## Inventory additions identified in the v0.2 review (2026-12-06)

At the time of #380, five obligations were recorded below. A captured fixture does not imply that
its metamorphic evidence has been qualified. Two records already have an
applicable MR-04 regression, but neither is signed off as verified. The
historical sweep and inventory-wide owner review are still open.

#### PR-349: derivative values at a singular node

[Repair #349](https://github.com/onurtuncer/Stereon/pull/349). The pre-existing
result-aware JVP/VJP could emit values at a singular surface–surface node
because it classified the sampled branch without the node information.
The equal-cylinder and B-spline saddle–plane fixtures require
`Nondifferentiable` with no values at the node and preserve derivatives at
regular samples. The new result-aware `Linearize` overload is separate from
the defect in the pre-existing products. Review the transformed oracle and
record a reproducible pre-repair replay before qualification.

#### PR-350: derivatives across spline ends and corners

[Repair #350](https://github.com/onurtuncer/Stereon/pull/350). Sensitivities could be
marked `Valid` by differentiating one arm at a corner or extrapolating an
end segment. The planar, curve–surface and surface-boundary fixtures check
the expected status; a smooth spline joint is a control. Review the
applicable relation and retain defect-specific red/green replay evidence.

#### PR-352: a spurious far-chart crossing

[Repair #352](https://github.com/onurtuncer/Stereon/pull/352). Rounding in the common
frame of two parabolas produced a spurious far root not on the second curve.
The deterministic fixture replays seed `10340478410048779848` from the
#344 Linux GCC 16 profile job. It checks both operand orders for no false
geometry and uses the independently derived single crossing on the bounded
domain as a positive control. Review the defect-specific metamorphic
qualification and link the red replay.

#### PR-364: exact reversal refuses an identical overlap

[Repair #364](https://github.com/onurtuncer/Stereon/pull/364). Treat the 48 previously
undocumented refusals as one completeness defect, not wrong geometry or 48
separate defects. Exact reversal of either polynomial or rational operand
preserves the overlap and reverses its orientation. The MR-04 corpus test
uses the closed-form endpoint mapping; the strict companion rejects an
undocumented refusal. The pre-repair exhaustive test observed 48 such
refusals; the post-repair run recorded zero. Evidence links are in the
machine-readable record; verification review remains open.

#### PR-376: exact knot insertion refuses a tangency

[Repair #376](https://github.com/onurtuncer/Stereon/pull/376). A tangential branch could
turn into an explicit refusal after exact knot insertion. The direct
multi-patch fixtures and MR-04 insertion test use independent closed forms
for the expected tangency. The PR reports a local replay with the repair
stashed and the new test file retained: six of seven tests failed on the
old implementation (the declared-refusal control passed); all seven passed
after the repair. The PR’s Linux run is linked in the inventory. This
record is limited to the smooth, exact cases fixed by the PR, not general
seams or knot lines smooth only up to rounding.

**Separate release requirement:** PR #371 repaired the six previously
marked `cylinder-plane/tangent-line` fixtures. Track it under the
[v0.2 acceptance ledger](v0.2-acceptance-ledger.md), not as a historical
defect in this batch.

The [post-#380 verification](intersection-metamorphic-post-380.md) supersedes the open states above and records the two additional precondition failures.

## Exit criteria

- All confirmed intersection defects in the audited history are identified.
- Each entry links its minimal direct reproducer, the metamorphic test and
  MR, seeded replay, independent semantic checks, and CI evidence.
- Every verified entry has demonstrated red-on-defect/green-on-repair
  behavior, or a documented reviewed exception with independent oracle.
- No unidentified or untriaged repair is hidden behind an aggregate pass
  percentage.
- The ledger remains updated for each future intersection repair PR.

## Review note

Tests added alongside this ledger have **not** been built or run by this
documentation update. Their CI outcome and red-on-defect proof are still
needed before changing them to `verified`.

## Executable inventory and release gate

[`intersection-metamorphic.json`](intersection-metamorphic.json) is the
machine-readable obligation and handler/MR inventory. The table above explains
the historical leads; the JSON owns their checked states. A candidate that
proves not to be a defect stays in the JSON as `not a defect`, with `rationale`
and `review` evidence. Do not delete it. PR #240 and #241 remain separate leads
until reviewed; shared tests may discharge both without losing either ID.

Development CI and CTest run `python tools/check_metamorphic.py`; PR CI also
uses `--base` to refuse deleted obligations. This validates records, not release
readiness. All 163 ordered built-in operand pairs are inventoried automatically
against the curve and surface catalogues, with MR-01/02/03/04 cells. Initial
`untriaged` cells are deliberately not claims of coverage or applicability.

Before qualifying v0.2, run `python tools/check_metamorphic.py --release`.
The **Intersection release evidence** workflow runs this on v0.2 tags and on
manual dispatch. Its failure blocks qualification; it does not roll back a tag
or replace the other release gates. Do not publish a qualified release without
this check passing. Existing open obligations intentionally make it fail.

Each `verified` defect must supply `fixture`, `direct`, `metamorphic`, `oracle`,
`replay`, `red`, `green`, `review`, and applicable `relations`. An
`exception reviewed` defect instead supplies `rationale` (considered relations
and why none apply); its direct regression, independent oracle, replay and
red/green evidence remain mandatory. Handler cells require `domain` and
`review`; verified cells also require `test`, `oracle`, `replay`, and `green`;
reviewed exceptions require `rationale`, including unsupported domains.

Evidence is an existing repository path, optionally followed by `#` and an
exact test name/text anchor, or an HTTPS permalink to a review/CI artifact.
Use immutable revisions/run IDs for external evidence. The checker validates
references and mandatory evidence presence; a reviewer must still inspect the
scientific claims and CI outcomes. `inventory_complete` and `inventory_review`
may be set only after the historical audit, not merely after tests pass.

## Priority backfill campaign

The eight-fault [replay specification](metamorphic-priority-replay.md) and
`tools/mutation/intersection-backfill.json` provide deterministic fixtures,
independent oracles and source-level reintroductions for PR-205, PR-206,
PR-218, PR-244, PR-247, both PR-230 defects and the shared PR-240/241 repair. The **Intersection metamorphic evidence** workflow
runs a repaired baseline and requires repeated named failure for each fault.
It archives baseline and fault logs, revision and toolchain metadata.
Their applicable matrix cells are still `MR implemented`. The obligations
themselves are `verified` after the batch 2 [triage](intersection-metamorphic-triage.md)
replayed every fault (`mutate.py`, Windows GCC 16 debug, killed twice each). That
verification rests on the verification agent's review; the owner's review and
native Linux/macOS artifacts are still required.
PR-244/247 test fail-closed contracts; unresolved geometry never counts as a
resolved geometric result. `python tools/check_metamorphic.py --summary`
reports those exposure kinds separately, alongside all remaining open cells.

For each newly implemented cell, domain, test, oracle and replay references
are mandatory immediately. The checker also verifies the campaign's source
sites are unique, its named tests exist, and its repair IDs match the ledger.
A moved source site requires a reviewed catalogue update, not a silent skip.
