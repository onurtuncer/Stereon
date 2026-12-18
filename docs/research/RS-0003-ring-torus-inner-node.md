# RS-0003: Certified inner-radius nodal section of a ring torus

- Status: Open
- Date: 2026-12-15
- Related: ADR-0009, ADR-0010, ADR-0029, ADR-0050; v0.2 P3

## Question

Can the elementary plane–torus handler construct every branch of the inner
critical section directly, rather than force the regular implicit tracer
through its singular box?

## Scope

Whole charts of a ring torus (R > r > 0) and a plane parallel to its axis.
First qualify exact axis-aligned inner sections; rounded placements,
general tilted normals, trims and horn tori are separate follow-ups.

## Novelty

Exploit a factorized nodal parameterization to remove cancellation at the
double root, while preserving the existing built-in spline output and
independent certificates. This is a proposed implementation method, not
a claim of novel mathematics. Compare with the implicit subdivision and
fitting in ImplicitTrace.cpp and the existing analytic nodal sections.

## Contract

In the exact orthonormal nominal frame let the plane be x = d = R-r,
and the tube angle v be in [0,2pi]. Write rho = R+r cos(v). Then

    rho^2-d^2 = 4 r cos^2(v/2) [d+r cos^2(v/2)].
    y = +/- 2 sqrt(r) cos(v/2) sqrt(d+r cos^2(v/2)).
    z = r sin(v).

The signed expression is smooth at v=pi, where both branches meet.
For each v, the plane equation fixes x and the radial equation fixes
the two possible y values. No other component exists. The two signs
meet only at the node on the open parameter interval. Split each sign
at v=pi and the periodic seams. At the node the two tangent directions
are (dy/dv,dz/dv)=(+/-sqrt(r d),-r), independent since r,d>0.
At v=0 and 2pi the endpoint connections exchange signs. The result is
one connected graph with one degree-four node, not two isolated loops
or a point. Use atan2(y,d) for the longitude in the correctly lifted
torus chart, and the plane's actual frame for the planar pcurve.
Do not assume the fit's domain or endpoints imply its coverage.

For a general stored frame and plane normal n let
q^2=(n.X)^2+(n.Y)^2, z=n.Axis, H=abs(n.(P-C)).
The inner critical height is R q - r sqrt(q^2+z^2).
When H<Rq and Rq>r sqrt(q^2+z^2), define
D=H^2+R^2 q^2-r^2(q^2+z^2). If D>0, the sign of
D^2-4H^2 R^2 q^2 is the opposite sign of the inner critical gap.
This follows by multiplying D-2HRq by the positive D+2HRq.
Use exact rational input-double arithmetic in the independent oracle;
the axis can be evaluated both as the exact cross and as the rounded
cross used by the torus evaluator.

The rounded tilted corpus may not have exact nodal topology.
No exact claim may be made for a nonzero gap; adopting a tolerant nodal
declaration requires explicit reviewed semantics, a geometric error
budget and native proof of branch completeness relative to that policy.
A residual certificate alone cannot establish topology.

For production, construct all four pieces, fit actual shared-parameter
curves, prove range coverage and branch identity (including the node
and lifted seam endpoints), then certify the stored 3D curve and both
pcurves with the existing resolution. Refuse the complete operation
if any mandatory proof or fit fails. Do not publish a new procedural
curve type or raise any tolerance.

## Evidence

Four exact node fixtures (origin/far, scales 1 and 100), both operand
orders; `SurfaceCorpusTests.cpp` requires one degree-four node and
four independent witnesses at v=pi/2,3pi/2. `TorusNodeTests.cpp` adds
equivalent Cartesian frames, scales and radius ratios, the resolved
sections on either side of the node, a trim short of the node, the
derivative status there, and the inputs that must refuse.
The other two tilted fixtures are audited independently by tools/check_torus_node_oracle.py, along
with exact controls on either side of the critical height.
The original six corpus refusal markers remain unchanged.
The script uses only the Python standard library; run from repository
root with python3 tools/check_torus_node_oracle.py.

## Go/no-go criteria

- Test-only RED on pinned main, then native GREEN without weakening tests.
- Complete four-piece graph and common-parameter certificates at model
  resolution; no partial successful output.
- Outward/inward resolved sections must retain their distinct topology.
- Both operand orders, seam relocation, scale and rigid-motion checks.
- Explicit policy and independent verification before accepting the
  rounded tilted nodes; retain a typed refusal otherwise.
- No corpus promotion until qualification.

## Deliverables

Independent exact sign oracle, native RED regression, then bounded
production implementation and proof/certificate evidence.

## Decision

Open. Exact and rounded critical configurations must remain separate.

`src/intersect/TorusNode.hpp` implements the first slice: the exact node on
the torus's stored +X side, exact signed Cartesian frames for both surfaces,
whole charts, and R - r >= r. It builds the four pieces, certifies each span
and refuses the whole result if any proof fails.

Not covered by the closed form: the node at another longitude (the -X, +Y
and -Y sides included), other frames, R - r < r and a bounded plane box.
The trace answers these through its node test, a node declared within the
tolerance (`docs/intersection.rst`, *Nodes*), its four branches joined at
the tolerance rather than exactly. The two rounded tilted fixtures, whose
saddle the rounding moves off zero, are still refused by the trace and
need the reviewed policy above.
Seam relocation is therefore unmet, and rigid motions are met only for
signed Cartesian frames. The question stays open until these are decided.
