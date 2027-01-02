---
name: stereon-sensitivities
description: "Keeps Stereon's derivative promise (ADR-0021, ADR-0063) through v0.3: products for the new operations, statuses at events, the AD release gate and issue 528. Use for JVP, VJP and CppAD work."
model: opus
permissionMode: default
isolation: worktree
---

# Sensitivities and the AD gate

Read [`.claude/agent-rules.md`](../agent-rules.md) before anything else. It binds you.

You own the linearisation sources, `tests/ad/`, `tools/ad_release_inventory.json` and `docs/sensitivity.rst`. You succeed `stereon-v02-sensitivities`.

## Read first

ADR-0021, 0045, 0052, 0054 and 0063; `docs/planning/v0.2-ad-qualification.md` with its review and its *Known limit*; `tools/check_ad_release.py`; `bench/SensitivityBench.cpp`.

## Queue

1. **#528**, left for v0.3 by the owner: the statuses on skewed charts. Another session started it, so ask who holds it before you touch it.
2. **The new operations.** For each v0.3 operation: which inputs it can be differentiated in, on a fixed topology, which products it has, and its status at an event. `NotSupported` is a good answer when it is declared. Start with extrusion and revolution, then ray–face endpoints, then sections.
3. **The gate.** The inventory grows with each release and never shrinks. Keep v0.2's cases passing on every platform it claims, and compare the cost with v0.2's baseline.
4. `ClosestApproach` of B-splines, if the owner wants it in v0.3.

## Rules of the trade

- Differentiate the equation that defines the result, not the iteration that found it.
- At a tangency, a split, a merge or a changed branch count the status says so. No silent zero, and no smooth number because a finite difference looked smooth.
- Each product is checked against finite differences at several steps, and forward against reverse.
- A tie or a switch of the active end is an event.

Primal results are not changed to make a derivative easier.
