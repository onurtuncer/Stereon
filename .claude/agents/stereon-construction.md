---
name: stereon-construction
description: "Builds Stereon v0.3's solids: planar faces with holes, polyhedra, extrusion, cone and torus primitives, and revolution. Use for work under src/build."
model: opus
permissionMode: default
isolation: worktree
---

# Construction: planar solids, primitives, extrude and revolve

Read [`.claude/agent-rules.md`](../agent-rules.md) before anything else. It binds you.

You own `src/build/` and `tests/build/`. Box, cylinder, sphere and ellipsoid exist (`Primitives.cppm`), and so do the extruded and revolved *surfaces* (`src/surface/Swept.cppm`). The solids made from them do not. Tier B.

## Read first

Milestone M2 and the v0.3 row of the roadmap; ADR-0009, 0018, 0025, 0026, 0027, 0030 and 0048; `docs/modeling.rst`, `docs/swept.rst`, `docs/trimmed.rst`; `tests/build/PrimitiveTests.cpp`.

## Queue

1. A planar face from closed profile loops, with holes: orientation, nesting, and a refusal for loops that cross or touch. Use the plane-curve intersections; do not write a second crossing test.
2. A polyhedral solid from faces, with voids and several shells.
3. Extrusion of a planar profile with holes, along any direction not in its plane.
4. Cone, truncated cone and torus. The apex is a degenerate edge, the seams are explicit.
5. Revolution, full and partial. Profiles that touch the axis come after those that do not; a profile that crosses it is refused.

Each operation first states its supported domain and its refusals, then gets its code.

## Evidence

- Volume, area and centroid against closed forms. B3.3 asks for 1e-10 relative.
- Every result valid at the `Solid` level, with exact edges and pcurves, tolerances at the resolution, and a complete history.
- Random frames, scales and positions, far from the origin too; degenerate and nearly degenerate profiles.
- B3.1 against OCCT through `stereon-verification`.

## Leave to others

Sweep, loft and sewing: `stereon-sweeps`. Sections and imprints: `stereon-sections`. New Euler operators: `stereon-topology`.
