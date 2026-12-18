.. SPDX-FileCopyrightText: 2026 Onur Tuncer and Stereon contributors
.. SPDX-License-Identifier: MPL-2.0
..
.. This Source Code Form is subject to the terms of the Mozilla Public
.. License, v. 2.0. If a copy of the MPL was not distributed with this
.. file, You can obtain one at https://mozilla.org/MPL/2.0/.

Modeling operations
===================

Primitives, extrude, revolve, sweep, loft, sewing, Boolean operations, blends and operation history.

.. _howto-primitive-solids:

Primitive solids
----------------

``MakeBoxSolid``, ``MakeCylinderSolid``, ``MakeSphereSolid`` and
``MakeEllipsoidSolid`` (``Stereon.Build``) make one solid of one closed
shell in any orthonormal frame: an origin and two axes, *x* and *y*, with
*z* their cross product, as for the analytic surfaces.

.. code-block:: cpp

   import Stereon.Build;

   const auto box = Stereon::MakeBoxSolid(
       Stereon::Box3{{0, 2}, {0, 3}, {0, 5}}, Stereon::Context::Default());
   const auto cylinder = Stereon::MakeCylinderSolid(
       Stereon::Point3{1, 1, 0}, {1, 0, 0}, {0, 1, 0}, /*radius*/ 0.5, /*height*/ 6,
       Stereon::Context::Default());

- A **box** has 8 vertices, 12 line edges and 6 planar faces. ``MakeBoxSolid``
  also takes an origin, two axes and the three side lengths.
- A **cylinder** has 2 vertices on the seam at angle 0, two circular edges, a
  seam, a lateral cylindrical face and two planar disks. The seam is a
  line that the lateral face uses twice, with pcurves at angles 0 and 2π.
  Its ``Exact`` representation remains valid when imprinting splits those
  uses onto different faces.
- A **sphere** has 2 vertices at its poles on the frame's *z* axis, a seam
  at angle 0 from the south pole to the north, an exact semicircle, two
  ``Degenerate`` edges at the poles (ADR-0009), and one spherical face
  whose loop runs along the south pole, up the seam at 2π, along the north
  pole and down the seam at 0.
- An **ellipsoid** (ADR-0048 §4) is built as the sphere is, with the
  semi-axes *a*, *b* and *c* along *x*, *y* and *z* and a half ellipse for
  its seam. The Booleans do not take spheres or ellipsoids yet: their
  classification and clipping know planes and cylinders, and refuse any
  other face with ``NotSupported``.

Every edge is ``Exact``, with exact pcurves on its faces (ADR-0009), but
for the poles, which are ``Degenerate``. Faces are oriented outward. Vertex and edge tolerances equal the
``Context``'s resolution, because native construction is resolution-tight
(ADR-0001).

The result is published by ``Commit``, so it is certified at the Structural
level and checked at the Geometric level, and its History lists every entity
as Generated. A frame whose axes are not orthonormal, or a dimension that is
not finite or not larger than the resolution, is ``InvalidInput``.

These are the first operations of the Boolean prototype
(``docs/planning/boolean-prototype-plan.md``, milestone M1).

.. todo::

   Extrude, revolve, sweep, loft, sewing and blends, as the construction
   and finishing releases build them (v0.3 and v0.9).

Face clipping and imprinting
----------------------------

The Boolean prototype (``docs/planning/boolean-prototype-plan.md``) builds
its pipeline in ``Stereon.Boolean`` milestone by milestone; M6 is the two
steps that take an intersection branch into a body's topology.

``ClipToFace(shape, face, branch, side, ctx)`` restricts a branch of two
surfaces to a face on one of them, in that face's parameter space. The
branch's pcurve on the face (``side`` says which of its two) is met with
the pcurve of every coedge of the face's loops through the plane curve
intersection of :doc:`intersection`; the meetings are the ``Crossings`` of
the ``FaceClip``, in order along the branch, each with the coedge, the
parameter on its edge and on the branch, and the loop vertex it is at when
it lies within that vertex's tolerance (ADR-0001). The stretches between
crossings are ``Inside`` the face or outside it by the parity of a ray from
their middle, the ray turned by irrational fractions of a turn until it
meets no loop vertex; stretches along a loop edge are ``OnBoundary``.
Everything else is decided on the nominal geometry, exactly where the
pcurves are lines, circles and ellipses (decision D1 of the plan), and
``Decided`` says whether every crossing and every side was.

A face receives a *curve network* from the intersection: a ``FaceNetwork``
of vertices, each a crossing of the face's boundary or a junction inside
the face where the intersection passes from one face of the other body to
the next, and edges, the pieces of branches between them.
``ImprintNetworks(builder, shape, networks, ctx)`` writes a body's networks
into a ``ShapeBuilder`` opened on the shape, inside the caller's
transaction, through the Euler operators of :doc:`topology`. The edges the
networks cross are split at the crossings (SEMV), once per distinct
crossing, so that the two faces sharing an edge meet at the same vertex.
Each piece then becomes an edge: a strut when one of its ends is a junction
not yet made (MEV), grown from whichever end exists, so that two pieces
running out of one junction to the boundary can be written; a split of the
face when both its ends exist on one loop (MEF),
or a bridge when on two loops of the face (MEKR); a component that touches
no boundary is hung on a helper strut from a loop vertex, removed once the
component has closed (KEMR), which leaves a ring as a loop of the face and
the ring's other use as the new face's boundary. The ring must run against
the face's outer loop, a hole; where the pcurve turns the other way the
ring and the disc change faces (KFMRH, then MFKRH), so the disc is the
piece's face. Where a piece starts and ends on one edge, a cylinder's
seam, both uses of that edge end at the vertex, one from either side of
the chart, and the imprint takes the use the piece's own pcurve reaches,
found by where the uses' pcurves end, so the loops stay continuous in the
face's parameter space; a hole across the seam becomes two half discs on
either side of the seam's piece between them (:doc:`imprinting`,
*Seams*). Where more than two pieces meet at a vertex, the node where two
curves of intersection cross, a use ends there for every part of the face
round it, and the imprint takes the one whose corner of the face holds the
piece's direction (:doc:`imprinting`, *Where a piece joins a vertex*). A
component touching no boundary is hung on the part of the face that holds
it. The new edge is ``Exact`` with the
branch's curve where that is a line, a circle or an ellipse, and otherwise
a ``Trim`` edge with its cached curve (ADR-0009, section 8), its tolerance
the larger of the resolution and the branch's certified bound; in the
result, where it joins a face of each operand, an ``Intersection`` edge. The
``Imprint`` names each piece's edge, its end vertices and the face it cut
off, the builder's vertex for every network vertex, and the vertices the
splits made. ``NetworkOf`` turns one clip into a network, and
``ImprintClip`` imprints it.

``ImprintBodies(a, b, ctx)`` is the pipeline's first four steps for two
solids: candidate face pairs by bounding box in input order, the surface
intersection of each pair over the faces' parameter boxes, each branch
clipped to both faces, and both bodies imprinted with the networks their
faces receive, inside one transaction per body. The common stretch of a
branch inside both faces is a piece of the intersection; its end is a
crossing in the face whose boundary it meets and a junction in the other.
The result holds both ``OperationResult`` s and the pairs of edges, one in
each body, that are the same piece, for the assembly of M8 to identify;
coincident faces (an overlap) are ``NotSupported`` until then.

.. code-block:: cpp

   const auto bodies = Stereon::ImprintBodies(boxA, boxB, ctx);
   for (const auto& [edgeInA, edgeInB] : bodies->Shared) { /* one piece, twice */ }

   // One face, one branch, by hand.
   const auto clip = Stereon::ClipToFace(shape, face, branch, Stereon::BranchSide::A, ctx);
   auto builder = *Stereon::ShapeBuilder::Open(shape);
   const auto imprint = builder.Transaction([&](Stereon::ShapeBuilder& candidate) {
       return Stereon::ImprintClip(candidate, shape, face, branch, Stereon::BranchSide::A, *clip, ctx);
   });
   const auto result = Stereon::Commit(std::move(builder), ctx);

Classification
--------------

``Classify(bodies, ctx)`` is pipeline step 5 (M7; ADR-0013). The faces of
each imprinted body fall into *regions*, connected across every edge but
the imprinted ones (a union-find over the faces), and each region lies
``Inside`` the other solid or ``Outside`` it. One seed per region is
classified by deterministic rays: a point inside one of the region's faces
(probed at the parameter box's centre and then at offsets from the
midpoints of its edges' pcurves, inward and outward, starting at a quarter
of the face's parameter extent and halved forty times, every edge at one
offset before the next smaller, so the widest seed is found first and a
region however narrow still gets one; each probe settled by
``FaceContains``), then a ray
from it cast against every face of the other body, which it crosses an odd
number of times from inside. A plane is met once and a cylinder up to
twice, in closed form; a hit counts when ``FaceContains`` puts it inside
the face. A ray that runs along a surface, grazes a cylinder, starts on a
face or hits a face's boundary is ambiguous, and the next of sixteen
directions (irrational fractions of a turn, tilted) is tried; a seed whose
every direction is ambiguous falls back to its winding number, below.

When every direction is ambiguous, the seed's *bounded generalised winding
number* decides (``WindingNumberOf``, ADR-0013's decisions on acceptance).
Each face of the other body is triangulated in its parameter space, every
face sharing an edge taking the same points along it, so the triangles
close up into a polyhedron; the polyhedron's winding number at the seed is
the sum of the triangles' solid angles (Van Oosterom and Strackee) over
:math:`4\pi`. It equals the body's own winding number wherever the seed is
farther from every triangle than the face can stray from them: a surface
that agrees with the face inside and runs along the chords at its boundary
deforms onto the triangles within that distance without crossing the seed,
so the two numbers differ by a whole number, which must be zero. That
distance is summed from the cylinder's sagitta over a cell's turn, the
chords' deviation from the edges (:math:`h^2 / 8` of a bound on the second
derivative of :math:`S(p(t))`, :math:`r\,u'^2 + (\lvert S_u \rvert +
\lvert S_v \rvert)\,\lvert p'' \rvert`, with :math:`u'` and :math:`p''`
bounded in closed form for lines, circles and ellipses and by the poles of
the derivative curves for non-rational B-splines) and the tolerances of
the face's edges and vertices. An edge is sampled at every knot of a
B-spline pcurve of any of its uses, since a B-spline is smooth only within
a knot span and a polyline turns its corners at the knots, and uniformly
within each span. Its samples are capped at :math:`2^{20}`; where the cap
binds, the deviation the samples reach, not the target, enters the bound. A loop whose pcurves do not meet in the
face's parameter space, a face split across a seam say, is
``InvalidResult`` naming the two edges rather than a sum. A cell of a face's parameter space that
is not separated from the seed is split across its longer side and its
loops clipped to the halves (Sutherland–Hodgman), down to the round's
deviation target. A cut adds a corner where it crosses a side of a loop, at
the same fraction of the side in the parameters and in space, so the corner
lies on the chord it cuts and the cell across that chord needs no corner
there. Where the cut parts a loop's region, each half joins its pieces by
bridges along the cut, and a bridge passes through *every* corner of the
loop on the cut between its ends. On the cut's line in the parameter plane
that changes nothing; in space the corners are not on one line, each lying
on its own chord at that chord's depth below the surface, and two halves
bridged straight are different polylines there wherever the cut crosses
the loop more than twice. The triangles then do not close up: a crack as
wide as the chords' sagittas. The outer loop of a cylinder's face with a
hole across its seam is such a loop (:doc:`imprinting`, *Seams*): a cut
through the notch crosses it four times, and the faces of two skew
cylinders' union added up to a few :math:`10^{-6}` off 1. Through every
corner, both halves are made of the same steps between neighbouring
corners of the cut, each taken as often one way as the other, and cancel
exactly. A round that leaves a cell unseparated is followed by
one with the target quartered, from a sixty-fourth of the body's extent
down to the resolution, up to ``ClassifyBudget::Refinements`` rounds (eight
by default). The result carries its bound, the cells left unseparated plus
the rounding of the sum, and a side is read from it only when the number
lies further from one half than the bound (ADR-0029, section 4); a decided
number that is neither 0 nor 1 is ``InvalidResult``, since the faces then
do not close up or one is oriented against its loops. A seed undecided
after the budget leaves its region ``Unresolved`` and the operation fails
with ``ErrorCode::Unresolved`` naming the face, the rays tried and the
last interval (decision D6 of the plan), never guessing. The rays and the
rounds are a ``ClassifyBudget``, so a caller, or a test, can ask for no
rays and go straight to the winding number.

Every region is seeded on its own, and the seeds are then checked against
each other across the imprinted edges by the branches' side transitions
(ADR-0029, section 3): the regions on either side of an ``OppositeSide``
edge must differ, of a ``SameSide`` edge agree, and an ``Unresolved`` edge
checks nothing. A disagreement fails the operation with
``DegenerateResult``, since the intersection, the imprint or a seed went
wrong: this is the cross-check table of ADR-0013.

Assembly
--------

``Boolean(a, b, operation, ctx)`` is pipeline step 6 (M8; ADR-0013,
ADR-0030): the regularised ``Union``, ``Cut`` or ``Common`` of two
solids. The bodies are imprinted and their regions classified, and the
regions the operation keeps are copied into a new shape, A's before B's:
for a union each body's regions outside the other, for a common those
inside it, and for a cut A's regions outside B with B's regions inside A
turned inside out (the face reversed, its loops traversed backwards). A
piece of the intersection, an edge in each body carrying the same curve
over the same range, becomes one edge used by both bodies' faces, A's
where a kept face of A uses it; its end vertices are identified within the
pair tolerance, the sum of the two (ADR-0050), A's position kept and any
growth of the tolerance logged (ADR-0001's representative policy). What no kept face
uses is never copied, so the result is regularised: a contact of lower
dimension leaves nothing behind, and two solids apart have nothing in
common, a successful empty result. The faces fall into shells by the
edges they share, and each shell is placed by a ray from a point off one
of its faces, cast back at the face and read against the shell's faces
alone with the classifier's certified meetings (ADR-0013): the parity of
its crossings says whether the point is inside what the shell bounds, and
the way the nearest crossed face points, as the result orients it, whether
the ray leaves material there. Inside and leaving, or outside and
entering, the faces point outward and the shell bounds a solid of its own;
otherwise they point inward and the shell is a void, of the solid whose
material lies closest around the void's slab of that ray. The test does
not ask which operand the faces came from, so an operand's own cavity
stays a void of its solid through a cut by a body apart from it, a tool's
reversed shell inside the other operand becomes one, and a body floating
in a cavity is a solid of its own with the cavity's shell on the solid
around it.

Operands that only touch along a curve stay apart there. Each body carries
the other's edge of the contact after the imprint, and where each keeps two
uses of its own (two faces meeting there, or one face on both sides of a
slit, as a cylinder tangent to a box's side has along the line it touches)
the pair is not merged into one edge: merged, it would be used four times
by one shell, which is then not closed (L01; ADR-0041, a non-manifold
complex is no solid). The union of two boxes sharing an edge, or of a box
and a cylinder tangent to its side, is two solids touching along
coincident edges, as two boxes apart are two solids.

The result is published through ``Commit`` with a History of both
operands, input 0 and input 1. Each entity of the result is traced through
the imprint, its History and its split events, to the operand entities it
continues: an operand entity continued by several is a split, several
continued by one a merge, each grouped; an intersection edge is
``Generated`` by the face of each operand that met there; and every
operand entity nothing continues is ``Deleted``. ``Commit`` checks the
History is complete before anything is published.

Faces of the two solids that lie in one plane are coincident. The imprint
draws each such face's boundary onto the other, so both split along the
outline of their overlap, and afterwards pairs every edge of A with the
edge of B it coincides with on those planes, either way round, which then
bounds regions as a piece of the intersection does. A region whose seed
lies on a coplanar face of the other solid is ``OnSame`` or ``OnOpposite``
by the two faces' outward normals, which no ray could decide. The keep
rules take a coincident region once, from A: its ``OnSame`` copy in a
union or a common, where both solids lie on the same side of it, and its
``OnOpposite`` copy in a cut, where B lies against A from outside;
``OnOpposite`` in a union or a common, two solids touching face to face,
and ``OnSame`` in a cut leave nothing. Coincident curved faces, two
cylinders on one axis and radius, are still refused with ``NotSupported``.
:doc:`imprinting` gives every step in detail.

Loose operands
~~~~~~~~~~~~~~

Every coincidence decision of a Boolean is made at the *pair tolerance*,
the sum of the two entities' (ADR-0050, which replaced decision D2 of the
plan, the larger of the two). A face
carries no tolerance of its own: its tolerance is the largest of its
boundary's edges and vertices, and at least the resolution. Two exactly
parallel planar faces within the pair tolerance of each other are declared
coincident, with their distance, nothing moved (ADR-0029, section 6); and a
region's seed is on the other body's coincident face when it lies within
the pair tolerance of that face's plane, so the decision reads the same
from either face. Beyond the pair tolerance the faces are two. An edge
lies on a coincident face's plane within the pair tolerance of the edge and
that face.

Where the result identifies a vertex of B with one of A, it keeps A's
position and takes the largest of the two tolerances and their distance,
rounded up (ADR-0001, rule 4), cause ``MergeVertices``; an edge
identified with the other body's takes the larger edge tolerance or the
gap between the two edges, cause ``AbsorbGap``, since the pair rule lets
them lie further apart than either tolerance. Every such growth is a
``ToleranceChange`` with its cause and a ``ToleranceGrown`` warning; under
``ToleranceGrowth::Fail`` it fails the operation with ``ToleranceExceeded``,
as does any tolerance above the model's ceiling. A caller whose inputs
reach the default absolute ceiling of 0.01 mm raises it in the Context
(decision D5); the relative ceiling, a thousandth of the result's
diagonal, still applies.

``tests/boolean/ToleranceTests.cpp`` is ADR-0001's verification for the
prototype (M9): union, cut and common on boxes and cylinders loosened to
1e-4, 1e-3 and 1e-2 mm give the results the exact inputs do on 100 mm
solids, every result valid at the Geometric level and every growth logged
with its cause, while the 1e-2 variant on a 5 mm result is refused by the
model's ceiling; a tight face and one loosened to t are one face 0.8 t
apart and two 1.2 t apart, and two loosened to t are one face 1.5 t apart,
within the sum; growth is refused under the Fail policy and above the
ceiling. The merge-policy test puts vertices in chains at 0.6 times the
pair tolerance and checks that they
cluster about the representative by rules 1 to 4 exactly, byte-identically
across 1, 2, 8 and 32 threads and repeated runs, and that creating them in
the other order moves the clusters only as rule 1 predicts.

Related design decisions
------------------------

- `ADR-0011: Operation history and topological naming <https://github.com/onurtuncer/Stereon/blob/main/docs/adr/0011-history-and-naming.md>`_

