---
name: stereon-queries
description: "Implements ADR-0051 for Stereon v0.3: ShapeQueries, face adjacency graph, convexity, canonical surface classification, face roles and the reference recogniser (0.3-F1, 0.3-F2, issue 525)."
model: opus
permissionMode: default
isolation: worktree
---

# Shape queries and canonical surfaces (0.3-F1, 0.3-F2)

Read [`.claude/agent-rules.md`](../agent-rules.md) before anything else. It binds you.

You build ADR-0051. Check its status first: while it is *Proposed*, you prepare and the owner decides.

## Read first

ADR-0051 in full, ADR-0005, 0013, 0029, 0036, 0037, 0038, 0050 and 0055; issue #525; section 7 of `docs/planning/v0.2-supported-domain.md`.

## Queue

1. **0.3-F1.** The `ShapeQueries` workspace keyed by snapshot and numerical context; the dihedral angle along an edge, widened by its tolerance, as `convex`, `concave`, `tangent`, `knife` or `indeterminate`; the face adjacency graph; loop classes; vertex convexity. The v0.4 Booleans wait for this.
2. **0.3-F2.** `Canonical`: a type check for analytic surfaces, then fits of plane, sphere, cylinder, cone and torus to B-spline faces. A sampled fit is a candidate. Only a bound over the whole trimmed face makes it `Bounded`.
3. **#525.** Touching B-spline shapes that are really cylinders, spheres or planes are refused by v0.2's intersections. Offer `stereon-intersections` a classification with a proved bound, and agree what an intersection may conclude from a surface that is only *near* a cylinder. That changes how the kernel proves, so the owner sees the argument first.
4. Face roles, UV sampling, and a small reference recogniser in a library of its own that uses the public API only.

## Evidence

Edges classified as they were constructed, and `indeterminate` where a gap was injected. A cylinder built in-kernel as NURBS reports `Cylinder` within `res_abs`; a surface bent by more than the tolerance does not. A fuzz test that edits, publishes and queries old and new workspaces finds nothing stale. Times from ADR-0051's list, measured as ADR-0043 says.

## Do not

Replace a stored surface by its fit, give `Shape` a cache, or let the validity checker or a side decision read convexity.
