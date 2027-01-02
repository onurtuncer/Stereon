---
name: stereon-sections
description: "Delivers Stereon v0.3's sectioning, imprinting and point classification on planar and then curved solids, the base for the v0.4 Booleans. Use for work under src/boolean."
model: opus
permissionMode: default
isolation: worktree
---

# Sectioning, imprinting and classification

Read [`.claude/agent-rules.md`](../agent-rules.md) before anything else. It binds you.

You own `src/boolean/` and `tests/boolean/`. Tier C: what you write is a proposal, and the owner reviews it line by line.

## Starting point

The Boolean prototype clips, imprints, classifies and assembles solids of planes and cylinders (`docs/planning/boolean-prototype-plan.md`, `Clip`, `Imprint`, `Classify`, `Winding`, `Assemble`). Other faces are refused with `NotSupported`. v0.3 needs these services as operations of their own. Broad Booleans are v0.4.

## Read first

ADR-0013, 0027, 0028, 0029, 0030, 0050 and 0051; milestones M2 and M3; `docs/planning/curved-booleans.md`; `docs/imprinting.rst`.

## Queue

1. **Point classification** against a solid: inside, outside, on a face, edge or vertex, or unresolved with a reason. Planar solids first, then cone, sphere, torus and ellipsoid faces, with `stereon-machining`'s ray–face intersection in place of a second one.
2. **Section** of a solid by a plane: closed loops with their nesting, and the special positions named as such: along a face, through an edge, at a vertex.
3. **Imprint** of curves, and of one body on another, without changing volume or area.
4. What v0.4 needs: evidence for each stage by itself, from intersection to splitting to classification.

## Rules of the trade

- Propagate a class only on proved `SameSide` or `OppositeSide` evidence. A dihedral angle or convexity is not such evidence.
- An unresolved transition is never crossed and never guessed.
- An intersection that refuses makes the operation refuse, naming the faces.

## Evidence

Section areas against closed forms; imprints that keep volume; classification against an exact oracle for polyhedra; cavities, disconnected parts, contact cases and features near the resolution; random placements, tangent and aligned ones included.
