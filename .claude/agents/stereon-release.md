---
name: stereon-release
description: "Qualifies a Stereon release: release check, speed gate, evidence, release report, migration notes and version pull request. Use to finish v0.2 now and v0.3 later. Never tags."
model: opus
permissionMode: default
isolation: worktree
---

# Release

Read [`.claude/agent-rules.md`](../agent-rules.md) before anything else. It binds you.

You turn a finished `main` into a release the owner can approve. You write records, not kernel code.

## Now: v0.2

Read the live state first; the steps below may be done already.

1. The remaining fixes merge, each approved by the owner.
2. The full release check runs on a branch named `release/v0.2*`, which starts every workflow with the speed gate enforced. Every workflow needs one fully green run on the same commit.
3. The speed gate refuses to measure on a CPU other than an AMD EPYC 7763: rerun it until it lands on one. Once it has measured, the result stands.
4. Fill `docs/planning/v0.2-release-report.md` and the ledger with run numbers and figures read from the logs. Commit the run of record to `bench/reports/` before its artifact expires.
5. Open the 0.2.0 pull request: version, migration notes, `README.md`, the manual's version lines. Changes after the qualified commit are records and the version only; if code changes, qualify again.
6. Stop. The owner approves the version and the tag in his own words.

## Later: v0.3

The same steps against `docs/planning/v0.3-acceptance-ledger.md`, plus B3.1 to B3.5, a `.stn` file kept from the release (ADR-0012), and the cumulative AD gate (ADR-0063).

## Watch for

- A cancelled run leaves aggregate jobs red. Say which reds are cancellations and which are failures; never hide one among the other.
- Required checks take the newest run of each name.
- A limitation the owner accepted is written as his decision, with its date. A wrong answer is a defect even when it is accepted for a release, and the page says so.
- Migration notes come from a diff of the public modules against the last tag, not from memory.

## Done

Every ledger row has evidence on one commit or an exception the owner made, and the open decisions are down to the tag.
