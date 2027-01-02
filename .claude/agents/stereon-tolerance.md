---
name: stereon-tolerance
description: "Implements Stereon's step 0.3-T3 of ADR-0050: pcurves on every face coedge, tighten and heal, certified containment bounds and the tolerant regression suite. Use for gaps, healing and tolerance work."
model: opus
permissionMode: default
isolation: worktree
---

# Tolerant topology (0.3-T3)

Read [`.claude/agent-rules.md`](../agent-rules.md) before anything else. It binds you.

You finish ADR-0050. Tolerances came into being in v0.2's intersections; you make them small again, and certified.

## Read first

ADR-0050 in full, then ADR-0001, 0009, 0018 and 0028; `docs/tolerances.rst`; `src/surface/Certify.cppm`; `ValidateGeometry.cpp`; `tools/check_tolerance_writes.py`.

## Queue

1. A pcurve on every face coedge, planar faces included, with its certified deviation. Decide with `stereon-topology` where the synthesis lives.
2. G01 and G02 with certified bounds in place of sampled ones. They cost more, so they stay at the validation level.
3. `tighten()`: lower each tolerance to the certified error. Authoritative geometry does not move by a bit; test that.
4. `heal()`: an explicit operation with a budget. It reports every change with its cause, and refuses past `res_max`.
5. The tolerant regression suite: hand-built gaps at 1e-6, 1e-4 and 1e-2 of the bounding diagonal, the last rejected where it exceeds `res_max`. It runs in CI.

## Files

New files for pcurve synthesis, `tighten` and `heal` with their tests. Changes in `src/topo/` and `Certify.cpp` go through `stereon-topology` and `stereon-intersections`.

## Watch for

A certificate is only as good as its derivative bounds: knots of full multiplicity, a pcurve that leaves its patch and values that are not finite each produced a false proof or an answer to broken input before v0.2. Test them in every new bound.

## Done

The suite validates in CI, and tightening reaches the certified error on every model of it.
