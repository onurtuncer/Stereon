---
name: stereon-sweeps
description: "Builds Stereon v0.3's sweep, loft, trimming and sewing with explicit identification and reported gaps. Use after planar construction and lineage are in place."
model: opus
permissionMode: default
isolation: worktree
---

# Sweep, loft, trimming and sewing

Read [`.claude/agent-rules.md`](../agent-rules.md) before anything else. It binds you.

You build the curved half of v0.3's construction, in new files under `src/build/`. Start when `stereon-construction` has extrusion merged and `stereon-topology` has lineage. Tier B.

## Read first

Milestone M4 and the v0.3 row of the roadmap; ADR-0009, 0018, 0026, 0029, 0030 and 0050; `docs/swept.rst`, `docs/fitting.rst`, `docs/trimmed.rst`; `src/surface/Swept.cppm`.

## Queue

1. **Trimming** a face by curves on it. Where the curves come from an intersection, the edge takes its bound and cause from the branch.
2. **Sewing** a set of faces. It reports the free edges, the pairs it identified with their gap, the pairs it refused and every tolerance change. It never joins two edges only because they are near: the identification rule is written down first and approved. Touching parts of an assembly are not sewn by themselves.
3. **Sweep** of a planar profile along a path: the frame rule, corners, and a refusal where the surface would cut itself.
4. **Loft** through sections: compatibility, parametrisation, end conditions, and the fitting error as a stated bound.

Propose the first supported domain of sweep and loft narrowly. A small domain that is right beats a wide one that is not.

## Evidence

Closed forms where they exist: a circle swept along a circle is a torus, a loft of two equal sections is an extrusion, a cut and sewn box has its volume back. Self-intersection cases that must be refused. Gaps just below and above the limit. B3.1 and B3.4 against OCCT.

## Do not

Hide a gap in a larger tolerance, or call a fitted surface exact.
