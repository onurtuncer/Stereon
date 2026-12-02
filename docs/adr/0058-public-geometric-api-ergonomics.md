# ADR-0058: Ergonomics of public geometric operations

- **Status:** Proposed
- **Date:** 2026-11-29
- **Phase:** 2

## Context

A caller drilling a hole knows its centre, axis, radius and depth. Supplying two
orthonormal radial vectors also requires choosing a seam. That choice matters to
a caller constructing pcurves, but is incidental to the drilled-box example.

## Decision

1. Accept inputs that describe the caller’s geometry directly. Provide an
   axis-direction cylinder overload and document its deterministic seam. Retain
   the explicit frame for callers controlling parameterization. Both overloads
   use the same primitive builder, validation and history.
2. Make failure, an empty answer and an undecided classification distinguishable
   at the call site. For example, a curve–surface caller checks the outer result,
   inspects both point and overlap collections, and reads the contact and decision
   fields on each point. An empty point collection alone cannot establish disjointness.
3. Review a new public operation through a runnable caller example showing
   construction, invocation and result handling. Use current compiled examples
   for the README introduction. Before tagging v0.2, apply this review to the
   curve–curve, curve–surface and surface–surface workflows.

## Consequences

The axis overload introduces a seam convention. Its orientation may jump as
the least-aligned world axis changes, so callers tracking a seam across edits
should supply their own frame. Convenience overloads should earn their place
through concrete workflows.
