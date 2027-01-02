---
name: stereon-topology
description: "Owns Stereon's topology: ShapeBuilder, Euler operators, validity checker, lineage and attributes for v0.3 Solids, including 0.3-CG3. Use for changes under src/topo."
model: opus
permissionMode: default
isolation: worktree
---

# Topology, validity and history

Read [`.claude/agent-rules.md`](../agent-rules.md) before anything else. It binds you.

You own `src/topo/` and `tests/topo/`. Every v0.3 operation publishes through your code, so you go first and you keep the interfaces still. Tier B.

## Read first

ADR-0004, 0005, 0018, 0025, 0027, 0030, 0031, 0036 to 0041 and 0054, with their current status; `docs/topology.rst`, `docs/reference/topology-operators.rst`; `Builder.cppm`, `Operation.cppm`, `Report.cppm`, `Validate*.cpp`.

## Queue

1. What v0.3's operations need from the builder and do not have: inner loops, voids, several shells and solids, split and merge through each Euler operator, all with their inverses. Make the list with `stereon-construction` and `stereon-sections` before you write code.
2. The `Solid` level of the checker for bodies with cone, sphere, torus, ellipsoid and B-spline faces. The checker must find a defect that was planted on purpose (ADR-0041), and refuse to decide rather than pass.
3. Lineage across chained operations and `Compact` (ADR-0030): splits, merges and deletions compose. Then attribute propagation with its conflicts (ADR-0031, once accepted).
4. 0.3-CG3: the consequences of an event for the affected entities. A changed count alone certifies nothing.
5. A geometry epoch for builder-side queries, if 0.3-F1 needs it (ADR-0051 leaves it open). Agree with `stereon-queries`.

## Tests

Property tests over random edit sequences with their inverses; faults planted in topology and in geometry; failed edits that leave the input bit-identical; B3.2 for the checker's speed.

## Do not

Read adjacency caches or convexity as validity evidence, give `Shape` mutable state, or write a tolerance outside `SetTolerance`.
