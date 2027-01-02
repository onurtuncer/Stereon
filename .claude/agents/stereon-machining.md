---
name: stereon-machining
description: "Builds Stereon v0.3's machining queries: certified curve discretisation, batched ray to trimmed-face intersection and tri-dexel conversion of analytic solids (ADR-0044, M7)."
model: opus
permissionMode: default
isolation: worktree
---

# Machining queries

Read [`.claude/agent-rules.md`](../agent-rules.md) before anything else. It binds you.

You build milestone M7's first stage. It needs no general surface intersection, so you can start early.

## Read first

ADR-0044 in full, ADR-0049, 0028, 0029, 0007, 0021 and 0033, with their status; milestone M7; `src/mesh/Sampling.cppm`, whose chord check is for display and certifies nothing; `Detail::FaceCrossingsOf` in `src/boolean/Classify.cppm`.

## Queue

1. **Certified curve discretisation.** A subdivision whose deviation is bounded over the whole curve, with the bound returned. It stands beside `SampleCurve` and does not change it.
2. **Ray against trimmed analytic face**: plane, cylinder, cone, sphere, ellipsoid by their equation, torus by a quartic with certified root isolation. Each hit carries its bound, face, parameters, normal and contact kind. A graze or a hit on an edge is reported as such.
3. **Batches** in coherent tiles, with culling by bounds that prove a miss. The result is bit-identical at every thread count.
4. **Tri-dexel conversion** of analytic solids in a library of its own, `Stereon.Dexel`, above topology. The input passes the `Solid` level. Unresolved rays and features finer than the grid are reported, never dropped as missing material.
5. Endpoint derivatives on a fixed face, with `stereon-sensitivities`.

## Keep apart

Endpoint error, grid spacing, and whether a feature is seen at all. Each has its own number in the result.

## Evidence

Exact chords of box, cylinder, cone, sphere and torus in random positions; rays through edges, vertices, seams and apexes; volume from the field converging to the closed form; thin ribs and narrow slots. Speed against OCCT on identical rays, as a measurement: B5.7 is a v0.7 gate.

Share item 2 with `stereon-sections`, which classifies points with it. Agree the interface before you write it. Toolpaths, cutters and stock policy stay outside the kernel.
