.. SPDX-FileCopyrightText: 2026 Onur Tuncer and Stereon contributors
.. SPDX-License-Identifier: MPL-2.0
..
.. This Source Code Form is subject to the terms of the Mozilla Public
.. License, v. 2.0. If a copy of the MPL was not distributed with this
.. file, You can obtain one at https://mozilla.org/MPL/2.0/.

Intersections
=============

Curve-curve, curve-surface and surface-surface intersection, including the marching and subdivision strategy; plane curve intersection for the face clipping of the Booleans.

For the regression fixtures and release checks behind these intersection contracts,
see :ref:`intersection-metamorphic-evidence`.

Outcomes
--------

``Intersect`` returns a complete result or the reason there is none
(ADR-0029). Success means the completeness and accuracy obligations of
ADR-0010 are met over the requested domains. A result with no component is
therefore a **proved** separation, never "no seeds found". Anything less is a
``KernelError``: ``IntersectionFailed``, ``CertificationFailed`` or
``NotSupported``, never a partial success.

.. code-block:: cpp

   // Over the faces' parameter boxes, as a face-level operation asks.
   const auto result = Stereon::Intersect(surfaceA, boxA, surfaceB, boxB, ctx);
   // Over the whole domains.
   const auto whole = Stereon::Intersect(surfaceA, surfaceB, ctx);

.. note::

   **NURBS surfaces that touch are often refused.** Two B-spline surfaces
   that touch without crossing, such as two cylinders side by side or a ball
   on a plane given as NURBS, often fail with ``IntersectionFailed``. They are
   never reported apart. Give such shapes as ``Cylinder``, ``Sphere``,
   ``Torus`` or ``Plane`` where you can: those pairs answer. Files from other
   systems often hold them as NURBS, and v0.2 does not convert them back.

A ``SurfaceSurfaceIntersection`` holds points and branches, which may
coexist:

- ``IntersectionPoint``: an isolated contact, with its parameters on both
  surfaces.
- ``IntersectionBranch``: a curve with its pcurves on both surfaces on one
  shared parameter (ADR-0009) and its parameter range inside the requested
  domains. It also carries how the surfaces meet (``Crossing``,
  ``Tangential``, or ``Overlap`` for an overlap's boundary), the
  ``SideTransition`` across it, and a certified deviation bound. An infinite
  bound means uncertified.

An ``OverlapRegion`` describes where the surfaces coincide: its domain on
each surface, the ``ParameterMap`` from one surface's parameters to the
other's (applied by ``Mapped``), whether the normals agree, and its
boundary branches as indices into the result's branches.

Contact and side transition are separate facts. A transverse crossing implies
``OppositeSide``, while a tangency alone implies neither side relation. For
quadrics a touch is proved ``SameSide`` from the closed form; otherwise the
transition is ``Unresolved``, and classification never propagates across it.

A coincidence is ``Exact`` when the supports coincide in the input doubles.
It is ``Tolerant`` when they are exactly parallel and within the pair
tolerance: declared, with its distance, and with no surface moved. Coincident
supports do not make overlapping faces, because the faces' trims decide that.

Exact analytic geometry stays exact: a plane–plane branch is a ``Line``, not
a B-spline.

Analytic handlers
-----------------

Plane–plane, plane–cylinder and cylinder–cylinder with parallel axes have
closed-form handlers (ADR-0010's analytic table, RS-0001 Tier A). Every
configuration decision is the sign of a polynomial in the input doubles
and the pair tolerance, estimated in interval arithmetic and settled by
expansion arithmetic from ``Stereon.Robust`` when the estimate straddles
zero (RS-0001 G5): whether two normals or axes are exactly parallel, a
height against a radius, the distance between parallel axes against the
sum and difference of the radii. Nothing depends on round-off, evaluation
order or thread count.

.. code-block:: cpp

   // With the pair's tolerance, the sum of the two faces' (ADR-0050).
   const auto result = Stereon::Intersect(plane, boxA, cylinder, boxB, tolerance, ctx);

The configurations:

- **Plane–plane:** a ``Line`` parametrised by arc length, with a ``Line2d``
  on each plane on the same parameter; exactly parallel planes are a proved
  separation beyond the pair tolerance and an overlap within it, ``Exact``
  when the height is exactly zero and ``Tolerant`` otherwise, with the map
  between the frames.
- **Plane–cylinder:** every branch is parametrised by the cylinder's angle.
  A plane across the axis cuts a ``Circle`` (a ``Line2d`` on the cylinder,
  a ``Circle2d`` on the plane); a plane along the axis cuts two rulings, one
  tangent ruling (``Tangential``, proved ``SameSide``) or nothing, decided by
  the axis's height over the plane against the radius; any other plane cuts
  an ``Ellipse``, exact as an ``Ellipse2d`` on the plane. Its pcurve on the
  cylinder is the sinusoid :math:`(u, v_c + B \cos t)`, which no exact 2D
  type represents: it is a clamped cubic B-spline through samples dense
  enough for the interpolation error bound to stay within half the
  resolution, and the certificate below proves what it achieved. The fit
  is limited to 2^16 sample intervals; an excessive or non-finite count
  returns ``CertificationFailed`` before integer conversion or allocation.
  Circle and ellipse sections retain the cylinder's requested angular chart.
  A shifted full turn returns the complete section once, and a shorter
  interval returns its arc. Rulings use an equivalent angle in the same
  chart. A full turn whose span collapses or loses a resolvable arc at a
  large angular offset returns ``CertificationFailed``.
  Circular sections are clipped to a bounded plane box by the same complete
  planar edge-intersection clipper used for curves lying in a plane.
  Retained arcs keep the cylinder-angle parameter and are certified against
  both surfaces. Isolated box contacts are retained as singleton ranges,
  consistent with clipped rulings; uncertain piece classification fails
  with ``IntersectionFailed``. An ellipse that the plane's box
  cuts, or an axis within rounding of the plane, is left to the
  parametric-implicit trace.
- **Cylinder–cylinder, parallel axes:** two rulings, an external or
  internal tangent ruling (``SameSide``), a proved separation apart or
  nested, or an overlap, exact or declared: the surfaces' Hausdorff
  distance, the axes' distance plus the radii's difference, within the
  pair tolerance.
- **Cylinder–cylinder, skew or intersecting axes:** the quartic, as
  certified B-spline branches; see below.
- **Every other pair of planes, cylinders, cones, spheres and tori:** exact
  circles, lines and points where the surfaces share an axis or the plane
  passes through a cone's apex or contains a torus's axis, and certified
  B-spline branches traced otherwise; see *Elementary surfaces* below.

Cylinders with skew axes
~~~~~~~~~~~~~~~~~~~~~~~~

Whether two axes are parallel is decided exactly, so nearly parallel
cylinders are the skew case (RS-0001 Tier B; ADR-0010's decisions on
acceptance). Along a ruling of the first cylinder at angle :math:`u`, the
second cylinder's equation is a quadratic in the height :math:`v`, so the
curve is two sheets :math:`v_\pm(u)` over the angles where the discriminant
is not negative. With :math:`\sigma` the angle from the axes' common normal
and :math:`\delta` the distance between the axes, the discriminant is
:math:`r_B^2 - (r_A \cos\sigma - \delta)^2`, and the configuration follows
from :math:`\delta` against :math:`r_A + r_B` and :math:`|r_A - r_B|`,
decided exactly on the input doubles (a polynomial of degree ten, on the
heap-allocated expansions of :doc:`predicates` when the interval filter
cannot settle it):

- :math:`\delta > r_A + r_B`: a proved separation; :math:`\delta = r_A +
  r_B`: one ``IntersectionPoint``, certified on both cylinders by interval
  evaluation.
- :math:`|r_A - r_B| < \delta < r_A + r_B`: one closed loop.
- :math:`\delta < |r_A - r_B|`: two loops, where the smaller cylinder
  enters and leaves the larger.
- :math:`\delta = |r_A - r_B|`: internally tangent at a *node*, a double
  root of the discriminant, where the loops meet; :math:`\delta = 0` with
  equal radii: two ellipses through two nodes. Both are logged at ``Info``.

Every branch is a ``Crossing`` with ``OppositeSide`` evidence; branches end
at nodes, since the surfaces are tangent there, and at the chart seams of
both cylinders, so that each pcurve stays within :math:`[0, 2\pi]`. A branch
is parametrised so that it is smooth: by the first cylinder's angle where
the discriminant stays positive, and otherwise so that the signed square
root of the discriminant is smooth across the arc's ends, the folds where
the curve's tangent runs along a ruling. Its 3D curve and both pcurves are
cubic B-splines through samples of the closed form, the samples doubled
from 32 until the midpoints agree with the closed form and the certificate
below holds, within a budget of 2^14; beyond it the intersection fails with
``CertificationFailed``, as it does at once for a branch that leaves the
size box of ADR-0001, where the rounding of a B-spline's poles alone
exceeds the resolution.

Which cylinder's angle parametrises the curve does not depend on the
operands' order (ADR-0053, MR-02). The cylinder with the larger radius is
tried first; ties are broken by the origin, the frame and the requested box,
compared lexicographically. If that parametrisation refuses
(``CertificationFailed`` past the sample budget, or ``IntersectionFailed``),
the other cylinder's is tried. Each parametrisation's answer stands on its
own: the configuration is decided exactly and every branch is certified
against both cylinders. So the second is used only where the first gave no
answer. It never replaces a proved answer, nor does a refusal stand in for
one.

A branch is first clipped to the requested angular and height restrictions
on both cylinders by interval evaluation of the closed form over spans of
its parameter, bisected until a span is proved outside or inside. Half-infinite
height intervals also restrict the result. Angular sectors may cross a seam
or be shifted by whole turns. A bounded angular interval narrower than one
turn with either endpoint of magnitude at least 2^52 radians is refused with
``InvalidInput``: its whole-period shifts cannot be resolved safely. Two cylinders whose axes are nearly
parallel meet in loops of the order of :math:`r / \sin\gamma` along the
axes, which a face's bounded heights cut down to the two nearly straight
pieces inside them.

A clipped span is then cut where the branch crosses either cylinder's chart
seam, its ruling at angle zero. A seam is a line, so it meets the other
cylinder at two points, at one where it is tangent, or at none; which is
decided exactly on the input doubles. The first cylinder's seam is crossed
at parameters known in closed form, and the rounded closed form is held to
the exact count rather than to a threshold on its distance from a fold.
With no point there is no cut. With one, the seam is tangent at a fold, and
the cut is the fold that the closed form puts nearest the seam, alone. With
two, the cuts are the two parameters, however close to a fold; where
rounding puts the seam past the fold, so that the closed form places
neither, the intersection fails with ``IntersectionFailed`` instead of
being answered without them. The
second cylinder's seam is isolated by interval evaluation of the closed
form. A span of the parameter is bisected until each cell is either proved
off the seam or enclosed as narrowly as the closed form's own rounding
allows, and a run of adjacent cells of the second kind is one cut. No
crossing is therefore stepped over between samples, two crossings close
together included. The list of cuts is complete or the intersection fails
with ``IntersectionFailed``: when both of the seam's two points may lie in
one such run, when two seam cuts lie within the resolution of each other,
so that the piece between them could not be fitted, and when the budget of
2^16 enclosures runs out. A seam cut within the resolution of a span's end
is not a second cut: the end stands for it. That is the case of a fold or a
node on the seam, and of a requested box that ends there.

A seam that the curve only touches, or passes within rounding of without
meeting, cuts nothing, and a sample there may round to either side of it.
A piece's angles on each cylinder are therefore brought into one chart from
the sample farthest from the seam: the first cylinder's by that sample's
whole number of turns, and the second's, which are wrapped one by one, each
joining its neighbour's side in turn. What rounding leaves past the seam is
clamped onto it. The
second cylinder's seam, where it is tangent to the first, touches the track
over a stretch that the enclosures cannot shorten below the square root of
their rounding, and the isolation may run out of its budget there. The
other parametrisation then answers, in which that seam is the first
cylinder's and its touch is the fold itself; where both seams are tangent
the intersection may fail with the budget's ``IntersectionFailed``.

Coincident cylinders intersect the requested height domains through the
parameter map and intersect angular domains modulo the period. An overlap
crossing a chart seam is returned as separate regions. Disjoint requested
domains return no overlap, even when the supporting cylinders coincide.
``FullDomain`` describes coverage of both requested domains, including
bounded domains, rather than equality with the unbounded surface domains.

A branch's ``Range`` is clipped to the requested domains with outward
rounding on the nominal curve: exactly for lines and for the angular
parameter of a cylinder's circles and ellipses, and otherwise only where
the branch's parameter box leaves the domain entirely. A face-level
operation restricts a branch to its loops itself; a box should include the
face's tolerance for the clip to keep every point within it. A declared
coincidence is logged at ``Info`` with its distance and the tolerance.

Elementary surfaces
~~~~~~~~~~~~~~~~~~~

Every other pair of planes, cylinders, cones, spheres and tori goes to
``ElementaryPair`` (``src/intersect/ElementaryPairs.cpp``). It tries three
closed forms in turn. The parametric–implicit trace takes every
configuration that has none, which covers the quartic curves of off-axis
pairs. The closed forms come first because they give exact geometry. They
also take the configurations the trace cannot certify: tangencies along a
curve, isolated points and coincidences.

**Coaxial surfaces of revolution.** Cylinders, cones and tori whose axes are
one line, a sphere centred on it, and a plane across it are all turns of a
*meridian profile* about the axis :cite:p:`hoffmann1989geometric`. In the
half-plane of the distance :math:`\rho` from the axis and the height
:math:`z` along it:

.. list-table::
   :header-rows: 1
   :widths: 18 42 40

   * - Surface
     - Profile
     - Parameters
   * - Plane across the axis
     - the line :math:`z = h`
     - :math:`h` the plane's height
   * - Cylinder
     - the line :math:`\rho = r`
     -
   * - Cone
     - the lines :math:`\rho = \pm k (z - z_a)`, :math:`k = |\tan a|`
     - :math:`z_a` the apex's height; both nappes
   * - Sphere
     - the circle :math:`\rho^2 + (z - z_c)^2 = R^2`
     - :math:`z_c` the centre's height
   * - Torus
     - the circle :math:`(\rho - R)^2 + (z - z_c)^2 = r^2`
     - :math:`R \ge r`, so the circle stays in :math:`\rho \ge 0`

Turning a point :math:`(\rho, z)` of both profiles about the axis gives a
circle common to both surfaces. Where the profiles cross, the surfaces
cross along that circle. Where the profiles touch, the surfaces touch along
it: the circle is ``Tangential``, with ``SameSide`` evidence, which is the
configuration of a fillet's torus on the cylinder and the plane it blends.
A meeting on the axis, :math:`\rho = 0`, is an ``IntersectionPoint``, such
as a sphere through a cone's apex. Profiles that coincide give coincident
surfaces, which is possible only for two cones, two spheres or two tori
alike; that is an ``OverlapRegion``, with the affine map that turns one
angle into the other and carries one :math:`v` onto the other.

.. _fig-coaxial-profiles:

.. figure:: _static/tikz/coaxial-profiles.png
   :width: 90%
   :alt: The meridian half-plane with a torus's profile circle, a
         cylinder's vertical line touching it, a horizontal plane line
         crossing it twice and a cone's line through its apex crossing it
         twice.

   Coaxial surfaces in the meridian half-plane. The torus is a circle, the
   cylinder a line touching it (open marker), the plane a line crossing it
   twice and the cone a line from its apex crossing it twice (filled
   markers). Turned about the axis, the touch is the circle along which a
   fillet's torus meets its cylinder, and each crossing is a transverse
   circle.

The meetings are the elementary intersections of lines and circles
(``MeetProfiles``). Every circle is an exact ``Circle``, framed about the
axis. On a surface of revolution its pcurve is the line
:math:`(u_0 + s t, v_0)` of constant :math:`v`, with :math:`s = \pm 1` the
sense the surface's angle turns about the axis; on the plane it is an exact
``Circle2d``. A branch is cut where either pcurve crosses its chart's seam
and is clipped exactly to the requested angular and height ranges. A plane
keeps the whole circle when its box holds it and drops it when its box
misses it or lies inside the disk. Otherwise the plane would need a
certified clip, and the result is ``NotImplemented``, as for plane–cylinder.

Whether the axes coincide is decided exactly on the input doubles: the
cross products of the frames' axes, and of the offset between origins with
an axis, vanish or not. A pair placed by a rounded rotation is coaxial in
its construction but not in its doubles, whose cross products miss zero by
units in the last place. It is taken as coaxial when its axes are parallel
within :math:`2^{-40}` in sine and the misalignment, the sine times the
pair's reach plus the distance of the other's origin from the axis, moves
its circles by at most a sixteenth of the resolution, so that they still
certify within the resolution against both surfaces as given; the
declaration is logged at ``Info``, and a coincidence so declared carries
``Tolerant`` evidence. A sphere shares an axis with any line through its
centre, so two spheres always share the line of their centres, and a plane
and a sphere the normal through the centre. A sphere's circles are its
parallels of latitude only when its poles lie on the common axis.
Otherwise the circle is still exact, but its pcurve on the sphere is no
line of constant :math:`v`: it is the cubic interpolant through the
circle's longitudes and latitudes, sampled more densely until
``CertifyDeviation`` proves it within half the resolution of the sphere,
as the pcurve of a plane's section on an ellipsoid is
(``OvalPcurve.hpp``). The circle is cut where it crosses either chart's
seam, and clipped to a box short of the whole chart by the certified clip
of a pcurve to a box. A circle through a pole of the tilted chart, through
one pole or both, is cut there too: where it passes within an eighth of the
resolution of the chart's polar axis, found by golden-section search on its
offset from the axis. Near the pole that offset is
:math:`a\tau + b\tau^2/2`, :math:`\tau` the circle's angle from the
pole, so each piece ends there at the latitude of the pole and at the
longitude's limit from its side, the angle of :math:`\pm a`, turning at
:math:`a \times b / (2|a|^2)`; the interpolant is certified as before. A
circle through both poles is two meridian pieces.

**Principal sections of a triaxial ellipsoid.** For a sphere in the same
frame and centre, take the distinct semiaxes in increasing order
:math:`a<b<c`. In principal coordinates the extreme radii :math:`a,c`
each give two isolated contacts. At radius :math:`b`, subtracting the two
quadric equations gives

.. math::

   (b^2/a^2-1)x^2 = (1-b^2/c^2)z^2.

The two linear factors give planes through the middle axis. Each cuts the
sphere in a great circle. The two circles cross at both middle-axis vertices.
The handler splits each circle at both vertices and at chart seams and
certifies both fitted pcurves. This construction requires both canonical
charts and exact centre, frame and radius matches on the input doubles.

**Coaxial spheroids.** An ellipsoid with two semi-axes exactly equal is a
spheroid, the turn of its meridian ellipse about the third:
:math:`\rho^2 / a^2 + (z - z_c)^2 / c^2 = 1`, with :math:`a` the equal
semi-axes and :math:`c` the other. Its axis is the frame's axis along
:math:`c`, decided exactly as the others are; an ellipsoid with three equal
semi-axes is round, as a sphere is, and one with three unequal ones has no
axis of revolution. Where the ellipse meets another profile has no
closed form in general (against a torus's circle it is a quartic), so it is
isolated by certified subdivision of the ellipse's angle :math:`t`
(``MeetEllipse``). Each other profile is the zero set of a level function
:math:`G = \alpha (\rho - \rho_0)^2 + \beta (z - z_0)^2 + A \rho + B z - C`
whose value bounds the distance from it: :math:`|G|` itself for a line with
:math:`(A, B)` a unit normal, :math:`|G| / R` for a circle of radius
:math:`R`, :math:`|G| \max(a, c)` for another ellipse. Over each span of
:math:`t`, with the signs of :math:`g(t) = G(a \cos t, z_c + c \sin t)` and
of :math:`g'` certain at its ends, interval enclosures of :math:`g`,
:math:`g'` and :math:`g''` decide it:

- :math:`g` keeps its sign: no meeting;
- :math:`g'` keeps its sign: one crossing exactly where :math:`g` changes
  sign between the ends;
- :math:`g''` keeps its sign: one extremum :math:`t^*`, placed by bisection
  on :math:`g'`. Where :math:`|g(t^*)|` bounds a distance within the pair
  tolerance, the profiles touch there and the circle is ``Tangential``,
  declared within the tolerance as a circle tangency is. Otherwise they
  cross once on each side whose end has the other sign, or miss.

A span that none of these resolves is split, at a point a little off its
middle where both signs are certain, within a budget of :math:`2^{14}`
spans. A contact of higher order, or a profile within rounding of the
ellipse along a stretch, exhausts it and ends with ``IntersectionFailed``.
Two ellipses, or an ellipse and a sphere's circle, whose centres and
semi-axes differ by at most the tolerance in sum are declared coincident.
The circles are exact, each point on the spheroid to rounding. On a
spheroid whose equal semi-axes are :math:`A` and :math:`B` the chart turns
about its own axis, and each circle's pcurve is a line of constant
:math:`v`; on a spheroid turning about its frame's :math:`X` or :math:`Y`
axis the pcurve is fitted and certified as on a tilted sphere, and its
equator, which holds both poles of its chart, fails closed
(``CoaxialSpheroidTests``, ``TiltedChartCircleTests``).

The meetings themselves cannot be decided exactly. A cone's profile comes
from the sine and cosine of its angle, which no double represents. So the
meetings are decided on the profiles' nominal values. A configuration
within the pair tolerance of a tangency is declared tangent and logged at
``Info``, as a coincidence within it is declared (ADR-0029 section 6).

A declared configuration says so in the result:

- **A coincidence declared within the tolerance** is an overlap with
  ``Tolerant`` evidence. Its ``Distance`` is how far apart the profiles are:
  the offset of two parallel profile lines, or :math:`d + |R_1 - R_2|` for
  two profile circles whose centres are :math:`d` apart. Only profiles that
  are equal in the doubles give ``Exact`` evidence, as for parallel planes
  and cylinders.
- **A tangent circle declared within the tolerance** lies up to the gap
  away from one surface, by construction. It is certified against the pair
  tolerance, not the resolution, and its ``Bound`` records the deviation
  actually proved, with ``BoundCause`` ``TolerantCoincidence`` when that is
  past the resolution.

The generated corpus sweeps (``corpus/analytic-ssi/sweep-*``) found both
defects. Concentric spheres whose radii differed within the tolerance were
reported as an ``Exact`` overlap at distance 0. A sphere centred on a
cylinder's axis, the radii within the tolerance but not equal, failed the
whole intersection: the declared tangent circle was certified against the
resolution of 10\ :sup:`-5` mm and missed it. Regression tests in
``tests/intersect/ElementaryPairsTests.cpp`` cover both, and the sweeps
keep running in ``tests/intersect/CorpusTests.cpp``.

**A sphere off a surface's axis** (``SphereTouch``). The points of a
cylinder, cone or torus nearest a point off its axis lie in that point's
meridian plane, where the surface is its profile. So the distance
:math:`\delta` from the sphere's centre to the surface is the distance to
the profile's nearest line or circle. When :math:`\delta` exceeds the radius
by more than the pair tolerance, the sphere is a proved separation. When it
equals the radius within the tolerance, the open ball misses the surface,
and the intersection is the nearest points alone: ``IntersectionPoint``\ s
of contact, logged as declared. This covers a ball against a wall, outside
or inside a cylinder, on a cone's generator or on a torus's tube. Otherwise
the sphere crosses the surface, and the pair is traced.

**A plane through a cone's apex** meets the cone in the generators whose
direction :math:`\sin a\, e(u) + \cos a\, \hat{A}` lies in the plane. With
:math:`n_x, n_y` the unit normal's components along the cone's axes, those
satisfy

.. math::

   n_x \cos u + n_y \sin u = -\cot a\, (n \cdot \hat{A}).

When :math:`\sqrt{n_x^2 + n_y^2}` exceeds the right side's magnitude there
are two crossing generators. At equality there is one tangent generator.
Below it the apex alone remains, an ``IntersectionPoint``. A generator is
an exact ``Line`` through the apex. Its pcurve on the cone is
:math:`(u, v_a + t)`, since the generators are unit-speed lines in
:math:`v`, and on the plane it is a ``Line2d``.

**A plane containing a torus's axis** meets the torus in two meridian
circles, of radius :math:`r` about :math:`C + R\, e(u)` at the two angles
:math:`u` where the plane cuts the axis's normal plane. This is decided
exactly. Their pcurves are :math:`(u, t)` on the torus and a ``Circle2d``
on the plane.

The parametric–implicit trace
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

When no closed form applies, as for spheres, cones and tori off each
other's axes, planes cutting tori obliquely (spiric sections) or tori
crossing at an angle, the intersection is a curve of degree up to eight
with no closed form. ``ImplicitTrace`` (``src/intersect/ImplicitTrace.cpp``)
pairs one surface's parametrisation :math:`S(u, v)`, the *carrier*, with the
other's implicit equation :math:`F(x) = 0` :cite:p:`hoffmann1989geometric`.
The intersection is then the zero set of

.. math::

   f(u, v) = F(S(u, v))

in the carrier's parameter plane. With :math:`(p, q, h)` the coordinates of
:math:`x - O` along the implicit side's frame and
:math:`\rho^2 = p^2 + q^2`, the implicit equations are those of
``src/intersect/Implicit.hpp``:

.. math::

   F_{\text{plane}} = h, \qquad
   F_{\text{cylinder}} = \rho^2 - r^2, \qquad
   F_{\text{sphere}} = \rho^2 + h^2 - R^2,

   F_{\text{cone}} = \rho^2 \cos^2 a - (R \cos a + h \sin a)^2, \qquad
   F_{\text{torus}} = (\rho^2 + h^2 + R^2 - r^2)^2 - 4 R^2 \rho^2,

   F_{\text{ellipsoid}} = (BC\,p)^2 + (AC\,q)^2 + (AB\,h)^2 - (ABC)^2,

the last for an ``Ellipsoid`` (ADR-0048) with semi-axes :math:`A`,
:math:`B` and :math:`C`, multiplied through so that no division enters an
enclosure.

The local coordinates are a linear map :math:`L` of :math:`x`. So the
chain rule gives :math:`f_u = \nabla F \cdot L(S_u)` and
:math:`f_v = \nabla F \cdot L(S_v)` however the frame is rounded, and every
interval evaluation of :math:`f` is a rigorous enclosure for the nominal
:math:`F`.

*The search box.* The carrier is chosen so that the search is over a
bounded box. A torus, sphere or ellipsoid is compact, so its chart is
bounded. A plane, cylinder or cone carrier against a compact implicit side
is bounded by the ball that holds that side, the ellipsoid's of radius its
longest semi-axis. The ellipsoid's chart has poles, as the sphere's does,
and its implicit equation is a quadric, so it is preferred as the implicit
side and taken as the carrier only against another ellipsoid; on the
implicit side its requested box is tested in the coordinates
:math:`(x/A, y/B, z/C)`, where its longitude and latitude are the unit
sphere's. A cylinder or cone carrier against a cylinder or
cone is bounded by Cauchy's bound on the roots of
:math:`g(v) = F(P_0(u) + v\, w(u))`, a quadratic along each ruling, enclosed
over pieces of the turn. That bound fails where its leading coefficient may
vanish, along an asymptotic direction of the implicit side. There the
intersection may reach infinity, and only a bounded parameter box on one of
the surfaces makes the problem finite; without one the result is
``NotImplemented``.

*Certified subdivision.* The search box is subdivided in the manner of
Snyder :cite:p:`snyder1992interval` and Plantinga and Vegter
:cite:p:`plantinga2004isotopic`. Each box :math:`B` is enclosed with the
meet of its natural interval extension and its mean-value form about the
midpoint, and is then resolved in one of three ways:

- **Excluded.** When :math:`0 \notin f(B)` the box holds no point of the
  intersection. A box that provably lies outside the implicit side's
  requested box is also dropped.
- **Certified.** When :math:`f_v` keeps one sign over :math:`B`, the zero
  set is the graph :math:`v = g(u)` of a function over part of the box's
  :math:`u` range. Each edge across it, :math:`u` fixed, is monotone in
  :math:`v`, so it holds a crossing exactly when the certain signs of
  :math:`f` at its corners differ. An edge along it, :math:`v` fixed, is
  accepted when :math:`f` keeps its sign there, so it holds no crossing, or
  when :math:`f_u` does, so it holds one exactly when its corners' signs
  differ. The graph exists exactly between consecutive crossings in order
  of :math:`u`, so they pair into the box's arcs. The same holds with
  :math:`u` and :math:`v` exchanged when :math:`f_u` keeps its sign.
- **Split.** Otherwise the box is split a little off its middle, at
  :math:`33/64`, along its longer side in space, so that children's corners
  avoid the symmetric points of symmetric configurations.

*Isolated contacts.* A box still unresolved at depth 20, with an analytic
carrier, is tried as an isolated contact before it is split again. Newton's
method on :math:`\nabla f` gives a candidate critical point :math:`c`, and
squares about it, from a sixty-fourth of the search box down to
:math:`2^{-40}` of it, are tested in turn. Here :math:`H` is the Hessian of
:math:`f`, by the chain rule
:math:`f_{uu} = L(S_u)^\top \nabla^2 F\, L(S_u) + \nabla F \cdot L(S_{uu})`
and its kin. A square is a proof when four conditions hold:

- :math:`s H` is positive definite over the whole square, :math:`s` the
  sign of :math:`f_{uu}`, with least eigenvalue at least
  :math:`\lambda = \det H / \operatorname{tr} H`;
- the minimum of :math:`s f` lies within :math:`|\nabla f(c)|/\lambda` of
  :math:`c`, inside the square;
- :math:`s f` is positive on the square's edges, by strong convexity from
  :math:`f(c)`, so nothing crosses them;
- when :math:`s f` may vanish inside, every zero lies within
  :math:`|H^{-1}\nabla f(c)| + \sqrt{2 d\, (H^{-1})_{ii}}` of :math:`c` in
  each parameter, :math:`d` the depth of the minimum below zero. That
  reach, times the carrier's speeds, plus the distance from :math:`S(c)`
  to the implicit side, is at most the pair's tolerance.

The square then holds one closed convex piece of the zero set, or none, and
it is owned: no other box inside it is searched. A piece is reported as an
``IntersectionPoint`` at :math:`S(c)`, its bound that reach, declared
within the tolerance as the closed forms declare a touch (ADR-0029). A loop
smaller than the tolerance is therefore one point, and a loop larger than
it fails the last condition and is traced. A square that proves
:math:`s f > 0` throughout is a proved miss. The trace runs with the
implicit side's origin moved to the origin of space, so that far out the
rounding of a point does not widen :math:`f`, and moves its result back,
each branch certified again against the surfaces as given. After a refusal,
a sphere or an ellipsoid whose whole chart is searched is tried again in
its chart turned a quarter turn about its X axis, where a contact at a pole
lies on the equator; only a result of points carries back.

The test needs :math:`f(c)` to the precision of the contact. At the
larger corpus scale, 1e-5 at 400 mm, the enclosure of the ellipsoid's
:math:`F` over intervals is a few units wide against
:math:`F \approx 6\times 10^{14}`, which a tangency turns into a reach of
about :math:`10^{-5}`. So the proof is centred on an *exact* point of the
carrier. Each angle of its chart is taken at
:math:`t = \tan(\theta/2)` (or :math:`\cot(\theta/2)` nearer a half
turn), a double, so that :math:`\cos\theta = (1 - t^2)/(1 + t^2)` and
:math:`\sin\theta = 2t/(1 + t^2)` are exact rationals, and the angle
:math:`\theta'` that :math:`t` names is enclosed a few units in the last
place wide by the monotony of :math:`\tan` between interval enclosures at
its ends. The carrier's point is then exact, its frame axis the exact cross
product as the evaluator has it, and :math:`F` there is computed exactly,
homogeneous in its denominator, with ``DynamicExpansion``
(``Stereon.Robust``), and only then enclosed. The proof uses that value,
the gradient over the enclosure of :math:`\theta'`, and adds the distance
of :math:`\theta'` from :math:`c` to the minimum's shift. A cone, whose
semi-angle enters through a rounded sine, keeps :math:`f` over intervals.
Newton's steps for :math:`c` may stall at the rounding of :math:`\nabla f`
there; the last iterate is still a centre, since the proof decides.

When the exact value proves :math:`s f > 0`, the surfaces miss, but by the
rounding of the input if :math:`S(c)` lies within the tolerance of the
implicit side: that gap is declared a contact, as the closed forms declare
one (ADR-0029), its bound the gap and the rounding of the point.

*Nodes.* When no square proves a contact, a box about :math:`c` is tried
as a node: one whose half-sides are :math:`t/|S_u|` and :math:`t/|S_v|`, with
:math:`t` from a quarter of the tolerance down by halves. It is one when

- :math:`\det H < 0` over the whole box, so :math:`\nabla f` is one to
  one there and :math:`f` has one critical point :math:`x^*`, a saddle,
  which lies within :math:`|\operatorname{adj} H|\,|\nabla f(c')| /
  |\det H|` of the exact centre :math:`c'`, well inside the box;
- the enclosure :math:`f(c') + \nabla f(c')\cdot d + d^\top H d / 2` of
  :math:`f(x^*)`, :math:`d` within that shift, holds zero: the exact
  value at the centre leaves the saddle within rounding of the level;
- the whole box, mapped into space, lies within half the tolerance of
  :math:`S(c')`, which lies within it of the implicit side.

The box holds no closed piece of the zero set, which would enclose a
second critical point, and is owned: the four branches traced outside end
on its edges within the tolerance of one another, a node declared within
the tolerance (ADR-0029). A saddle whose value has a certain sign is two
arcs a rounding apart; the trace does not construct them and refuses.
Near a node :math:`f` is the difference of terms that nearly cancel, and
its rounding decides the signs of cells within about
:math:`\sqrt{\varepsilon}` of it, which no splitting resolves. So within
1024 widths of the node's box, :math:`f`'s enclosures, and the values the
trace bisects on, come from the same expansion about :math:`c'`, its
Hessian over the box spanning :math:`c'` and the cell: its terms are
themselves small there, so its rounding is a small fraction of
:math:`f`.

A box still unresolved at depth 56 (80 once a contact owns a square), or
after :math:`2^{18}` boxes, ends the search with ``IntersectionFailed``
naming it. That happens at a tangency along a curve or of higher order, at
a saddle whose value the input's rounding moves off zero, or for a branch
through a pole of a parametrisation, and never yields an unproved result.

Since :math:`f_u` or :math:`f_v` is nonzero on every certified box,
:math:`\nabla F` is not normal to the carrier there. Every traced branch is
therefore a *proved* transverse ``Crossing``, and its ``OppositeSide``
evidence is a theorem, not an assumption. An empty result is a proof of
separation over the search box.

.. _fig-implicit-trace:

.. figure:: _static/tikz/implicit-trace.png
   :width: 100%
   :alt: A flowchart: boxes from a stack are excluded, certified with their
         arcs, or split, and an unresolvable box fails; the arcs are then
         joined, guided, moved onto the curve, fitted and certified.

   The parametric–implicit trace. Left, the certified subdivision of the
   carrier's parameter box. Right, from arcs to certified branches.

*From arcs to branches.* Arcs join where their crossings on a shared edge
agree. The crossings come from opposite sides of the edge's line, each
within the other's edge, and on any one edge there is at most one. The
joined arcs are walked into branches, first from free ends, which lie on the
search box's boundary or at a dropped box, then round the closed loops left.
A branch's 3D curve and both pcurves must share one smooth parameter
(ADR-0009). A chord-length cubic interpolant through the traced points
serves as a *guide*. A branch whose traced points lie within
:math:`2^{-40}` of one another, too short for a guide, is a sliver of a
branch at a corner of the search box or a loop as small. It is reported as
a point of contact, not dropped, its ``Bound`` the farthest corner of its
arcs' certified boxes, which hold it. Each guide point is moved onto :math:`f = 0` by Newton's
method along the fixed direction of :math:`\nabla f` at its projection on
the carrier. Because the direction is fixed, the point found is a smooth
function of the guide's parameter. Where the implicit side's angle,
followed continuously with steps refined below an eighth of a turn, crosses
a whole number of periods, the branch is cut, so that each pcurve keeps to
one chart. A branch through a pole, where the angle turns a half turn in no
distance, is refused. The pieces are fitted on the guide's parameter,
scaled to arc length, through 32 even intervals at first. An interval is
halved where the fit's midpoint is more than a quarter of the resolution off
the branch, and where it would be more than twice as wide as a neighbour:
most of a branch is smooth, and the stretches that need close samples, as
beside a near tangency, are short. Once every midpoint agrees,
``CertifyDeviation`` proves the curve within the resolution of both surfaces,
or every interval is halved. The implicit side's angles are held to the base
turn, control points included, so a fit that slips over the seam between two
samples is refused there, and the closer samples find the crossing and cut the
branch. A piece that would need an interval narrower
than :math:`2^{-14}` of it is ``CertificationFailed``.

*Cost.* Pruning makes the number of boxes grow with the length of the
intersection over the box size at which arcs certify, not with the area of
the search box. In debug builds every configuration in
``tests/intersect/ImplicitTraceTests.cpp`` runs in under half a second,
fitting and certification included.

*Verification.* ``tests/intersect/ImplicitTraceTests.cpp`` checks the number
of curves where the topology is known: spiric sections of one oval, a
waisted curve and two ovals, a cylinder leaving a sphere through one loop
or two turns. It checks completeness against a dense-sampling oracle, which
brackets every sign change of the implicit function along a
:math:`121 \times 120` grid of the carrier's parameters and requires a
traced point within :math:`10^{-2}` mm of each root.
``tests/intersect/TorusNodeTests.cpp`` checks the nodes the trace declares
and ``tests/intersect/IsolatedContactTests.cpp`` its contacts. ``tests/intersect/ElementaryPairsTests.cpp``
covers the closed forms.

A plane and an ellipsoid
~~~~~~~~~~~~~~~~~~~~~~~~

A ``Plane`` against an ``Ellipsoid`` (ADR-0048) has a closed form. In the
ellipsoid's frame :math:`(e_1, e_2, e_3)`, its axis as the evaluator rounds
it, the map :math:`s = (x/A, y/B, z/C)` takes the ellipsoid onto the unit
sphere and the plane :math:`n \cdot (x - O) = 0` onto the plane
:math:`m \cdot s = d`, with
:math:`m = (A\,n \cdot e_1,\ B\,n \cdot e_2,\ C\,n \cdot e_3)` and
:math:`d = n \cdot (O - c)`. The plane meets the unit sphere in a circle,
touches it at a point, or misses it, as :math:`d^2` is below, at or above
:math:`\lVert m \rVert^2`: a polynomial in the input doubles, decided
exactly. So a plane :math:`2^{-40}` beyond a vertex of the ellipsoid is a
proved separation, a plane through the vertex a touch at one
``IntersectionPoint``, and a plane :math:`2^{-40}` inside a section.

The circle maps back onto an ellipse, the affine image of a circle. Its
conjugate semi-diameters are turned to principal axes, and the ellipse is
the branch's 3D curve, exact, with the exact ``Ellipse2d`` as its pcurve
on the plane. Its pcurve on the ellipsoid is not a conic in
:math:`(u, v)`. It is the cubic interpolant through the section's
longitudes and latitudes, sampled more densely until ``CertifyDeviation``
proves it within half the resolution of the ellipsoid along the ellipse,
as the trace fits its pcurves (ADR-0009, D3). The section is cut where it
crosses the chart's seam, the half-plane :math:`y = 0, x > 0` of the
frame, found in closed form, so each branch's pcurve stays in the base
turn :math:`[0, 2\pi]`: a section round the axis is one branch over the
whole turn, one beside it zero or two. The fitted control points are held
to the base turn, a rounding short of :math:`2\pi`, before the pcurve is
certified, so a section that only grazes the seam stays in it too. The
circles fitted on a tilted sphere's chart are held the same way. Each
branch is certified on both surfaces and clipped to both requested boxes.

Two cases fail closed:

- a plane through a pole of the chart, :math:`c \pm C e_3`, decided
  exactly, where the section's longitude has no value
  (``IntersectionFailed``);
- a section so near a pole that its pcurve cannot be certified within the
  sample budget (``IntersectionFailed`` too). A plane whose frame is
  rounded can miss the pole it was made through by a unit in the last
  place; it lands here.

A requested box on the ellipsoid outside its base turn in :math:`u` is
``NotImplemented``. With equal semi-axes the sections lie on the sphere,
as the sphere's own handler finds them.

Space curves
------------

The first v0.2 3D curve handler is ``Line`` against ``Line`` through the
existing ``Intersect(Curve, domain, Curve, domain, ctx)`` overload. Directions
need not be unit vectors; returned parameters retain each input's speed and
orientation. Every other pair of the built-in 3D curves has a handler too
(*Two B-splines in space* and *Lines and conics against other curves*,
below).

Two lines meet where they come within the Context's resolution of each
other, the rule two B-splines follow (*Two B-splines in space*, below), so
a ``Line`` and the same segment as a degree-1 ``BSplineCurve`` meet alike
(owner's decision, 2026-11-08). Over the requested domains the squared
distance of two segments is convex, so its minimum is one point, or a
stretch when the supports are parallel:

- **supports not parallel:** where the supports' closest approach lies in
  both domains it is the minimum, and the lines meet there when it is
  within the resolution. Otherwise the minimum lies on the domains'
  boundary: an end of one segment within the resolution of the other's
  interior, or of the other's end. The nearest such pair is the meeting,
  so two edges sharing a vertex meet at it even when their ends are a
  rounding apart, and a crossing a rounding past a domain's end meets at
  the end;
- **parallel supports** (ADR-0029, *tolerant coincidence*): exactly
  parallel supports within the resolution of each other cannot be told
  from collinear ones, and they overlap over the stretch both domains
  cover. Where that stretch is one parameter they meet at a point, and
  where the domains leave a gap their ends may meet across it. Supports
  that are not exactly parallel never overlap; they meet at a point, as
  above.

Every decision, whether the closest approach lies in a domain, whether a
distance is within the resolution and whether the supports are parallel,
is the sign of a polynomial of degree at most six in the input doubles and
the resolution. Each is read from an interval enclosure, then decided
exactly on expansions when the enclosure straddles zero. A gap of exactly
the resolution meets, and the next double above it does not. Rounded
parameters never decide domain membership. Only the placement is rounded.
A meeting is a ``CurveCurvePoint`` on the first line at its exact
parameter, rounded and clamped to the domain, so the second line's point
lies within the resolution of it. An endpoint-only contact is a point, not
a zero-length overlap. Overlap intervals enclose the exact endpoint
parameters with outward rounding, restricted to the requested domains;
``SameDirection`` records orientation. Whole lines and half-infinite
domains are supported.

OCCT's Boolean decides the same way. ``IntTools_EdgeEdge`` meets two edges,
lines included, by their distance against the edges' tolerances, and lines
that are parallel to within ``Precision::Angular()`` and within that
tolerance give a common part. Here the measure is the Context's
resolution, not an edge's tolerance, and only exactly parallel supports
overlap.

The handler checks finite origins, finite nonzero directions and the
numerical domain of its degree-six expansion comparisons, including finite
parameter bounds and the resolution. Inputs requiring rescaling or
exceeding that domain return ``NotSupported``. Infinite-only domains are
``InvalidInput``. The placed point and its rounded parameter must lie
within the resolution of the first line's exact point, by a conservative
interval bound; otherwise the operation returns ``CertificationFailed``.
This check may reject large-coordinate contacts even when a particular
rounded point is exact.

Two B-splines in space
~~~~~~~~~~~~~~~~~~~~~~

``CurvePair`` (``src/intersect/SplineCurvePair.cpp``) meets two
``BSplineCurve``\ s, polynomial or rational. Two curves in space meet only
exceptionally. Doubles placed to make them meet, such as two edges sharing
a vertex, leave them a rounding apart, so whether they meet exactly is
the wrong question. A meeting is defined by distance instead, at the
Context's resolution (ADR-0001: two points closer than that cannot be told
apart), as for two lines.

A meeting is a critical point of the squared distance, a root of its
gradient

.. math::

   G(s, t) = \begin{pmatrix} (a(s) - b(t)) \cdot a'(s) \\
             -(a(s) - b(t)) \cdot b'(t) \end{pmatrix} = 0,

at which :math:`|a(s) - b(t)|` is within the resolution. Every exact meeting
is such a point, and so is the closest approach of two curves that pass
within the resolution of each other.

The search is Algorithm K's, over pairs of pieces of the two splines'
enclosed Bézier segments. The machinery it shares with the plane handler
(``src/intersect/BezierArc.hpp``) is the pieces, their halving by interval
de Casteljau, their evaluation over a parameter interval and Krawczyk's
step for a two-by-two system. A pair is:

- **apart** when the boxes of the pieces' poles, or their hulls along the
  common normal of the two pieces' chords, are more than the resolution
  apart. This is a fat slab, the space analogue of the fat line;
- **settled by Krawczyk's operator** on :math:`G`, over the pair's box
  inflated by an eighth. The Jacobian

  .. math::

     \begin{pmatrix} a' \cdot a' + (a - b) \cdot a'' & -a' \cdot b' \\
                     -a' \cdot b' & b' \cdot b' - (a - b) \cdot b'' \end{pmatrix}

  is enclosed from the poles and their first and second hodographs, with
  :math:`C' = (X' - C W')/W` and :math:`C'' = (X'' - 2 C' W' - C W'')/W`.
  Near a meeting it is the Gram matrix of the two tangents, regular unless
  they are parallel;
- **halved** otherwise.

A single critical point is bracketed by iterating
:math:`X \leftarrow K(X) \cap X`. Its distance, enclosed over the
bracket, decides it:

- within the resolution, it is a meeting, a ``CurveCurvePoint`` placed at
  the bracket's middle;
- beyond the resolution, it is a near miss and is not reported;
- across the resolution, it cannot be decided at the resolution, and the
  intersection fails with ``IntersectionFailed``.

A bracket is placed only as precisely as the crossing's angle allows. The
gradient's rounding is amplified by the Jacobian's inverse, about
:math:`1/\sin^2\theta` for curves crossing at :math:`\theta`. Two cubics
crossing at 12.5° are placed to about :math:`10^{-11}`, six orders below
the resolution.

A critical point outside the requested domains is not a meeting. There
the distance's minimum over the domains lies on their boundary, and the
curves meet as two lines do (*Space curves*, above):

- **an end against the other curve's stretch.** The end's squared
  distance to the other curve has critical points at the roots of
  :math:`g(t) = (b(t) - P) \cdot b'(t)`, which Krawczyk's operator proves
  over the halved pieces of the other curve, with
  :math:`g' = b' \cdot b' + (b - P) \cdot b''`, and whose distance is
  decided against the resolution as above;
- **two ends** within the resolution of each other.

An end is dropped when the distance is proved to shrink from it inward,
the sign of :math:`(C - Q) \cdot C'` being the wrong one for that side:
the minimum then lies inside, where the pair search finds it. So two
edges sharing a vertex meet at it even when their ends are a rounding
apart. The same goes for a stem ending a rounding short of a bar, and for
nearly parallel segments touching end to end whose supports' closest
approach lies far past both. A critical point just past a segment's end
inside the domain belongs to the neighbouring segment, which proves it.
Critical points proved from overlapping boxes are one, and so are meetings
within the resolution of each other on both curves (ADR-0001), the nearer
kept: a meeting at an end the rounding leaves undecided is found both
inside and on the boundary.

Some pairs cannot be settled: a pair that is neither apart nor settled
when its pieces can no longer be halved, or a search past :math:`2^{16}`
pairs. These are tangent curves, an overlap, or a meeting too nearly
tangential to separate, and they fail with ``IntersectionFailed``, never
dropped and never reported unproved (ADR-0029). A parabola touching its
tangent line is the test case. Two identical splines coincide over the
requested domains' common stretch.

**Lines and splines meet alike.** A ``Line`` and the same segment as a
degree-1 B-spline give the same meetings, placed within the resolution
of each other on each curve. A random property compares them over
crossings, near misses around the resolution and vertices a rounding
apart, and a fixed case over nearly parallel segments touching end to end.
One difference remains, where the spline cannot settle a pair and never
answers differently: parallel supports within the resolution overlap as
lines, while the splines' search fails with ``IntersectionFailed``.

Lines and conics against other curves
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Every pair of ``Line``, ``Circle``, ``Ellipse``, ``Hyperbola``, ``Parabola``
and ``BSplineCurve`` other than two lines goes through the same search and
the same rule. Each curve becomes a list of enclosed Bézier pieces,
computed from the doubles given, so a piece encloses the curve as given
and not a rounded NURBS form of it:

.. list-table::
   :header-rows: 1

   * - Curve
     - Pieces
     - Parameter returned
   * - ``Line``
     - one degree-1 piece
     - the line's own
   * - ``Parabola``
     - one quadratic, its middle pole the blossom of its end parameters
     - the parabola's own
   * - ``Circle``, ``Ellipse``
     - rational quadratic arcs of at most a quarter turn
     - the angle, by :math:`\tan((t-m)/2) = \tan(h/2)(2s-1)`
   * - ``Hyperbola``
     - rational quadratic arcs of width at most 1
     - by :math:`\tanh((t-m)/2) = \tanh(h/2)(2s-1)`

A whole turn of a circle or an ellipse, and the whole domain of a periodic
B-spline, has no ends: the curve runs on through its seam, and a meeting
there, reached from the pieces on both sides, is one. A circle or an ellipse
takes a bounded domain of at most one turn, and more is ``NotSupported``.

A curve with an unbounded domain is clipped first to the parameters that
can come within a ball round the other, bounded curve. The ball is wider
than the resolution, so a clipped end is never a meeting. Two unbounded
domains are ``NotSupported``, so a caller meeting a whole line with a whole
parabola or hyperbola requests a bounded domain on one of them.

Two identical curves of one type coincide over the requested domains'
common stretch; a circle or an ellipse is compared in its base turn. Anything
else the search cannot settle fails with ``IntersectionFailed``: a line
tangent to a circle, two circles equidistant all round, or two different
descriptions of one curve.

Curves against surfaces
-----------------------

``Intersect(curve, domain, surface, box, ctx)`` meets a curve and a
surface over the requested domains (ADR-0029). A
``CurveSurfaceIntersection`` holds ``CurveSurfacePoint`` entries, in order
of the curve's parameter, each with its parameter on the curve, its
parameters on the surface, its position, the ``ContactType`` there
(``Crossing``, the curve passing through the surface, or ``Tangential``,
touching it and staying on one side) and whether the count and the contact
were *decided* exactly on the input doubles; and ``CurveSurfaceOverlap``
stretches where the curve lies in the surface, each the parameter interval
on the curve and the pcurve on the surface on the curve's own parameter
(ADR-0009). A point is kept when its parameters lie in the requested
domains, a periodic surface's angle taken modulo its period and placed in
the box. ``Intersect(curve, surface, ctx)`` takes the whole domains. How a
result moves with design parameters, and when it has no derivative, is in
:doc:`sensitivity` (*Products of intersections*): the ``Contact`` and
``Decided`` of a point decide its derivative's status.

The first handlers are a ``Line`` against a ``Plane``, a ``Sphere`` and a
``Cylinder``: ADR-0010's analytic table carried to the line–quadric pairs.
Every configuration decision is the sign of a polynomial in the input
doubles, written once over a scalar field, read as an enclosure and
settled exactly when the enclosure straddles zero (RS-0001 G5): whether
the line runs along the plane, :math:`(X \times Y) \cdot d = 0`, or along
the cylinder's axis, :math:`\lVert d \times (X \times Y) \rVert^2 = 0`;
whether it then lies in the surface or apart from it, however close; and
the discriminant of the quadratic the line cuts out of the sphere or the
cylinder, which settles whether there are two crossings, one touch or
none. The crossing of a plane has a rational parameter, and whether it
and the point's parameters on the plane lie in the requested domains is
decided exactly on that rational, as the line–line handler decides; the
roots of a quadric are irrational and are placed by their rounded values,
so a crossing within rounding of a domain's end may fall on either side
of it. The quadratic's coefficients and discriminant are taken from their
enclosures when those are tight, and from their exact values otherwise:
formed in doubles, they cancel for a line whose origin lies far from the
surface, :math:`10^8` from a unit sphere say, and the two crossings
collapse onto one point. A touch of a quadric is a ``Tangential`` point: the line stays
outside. A root that double precision cannot place, a line so nearly along
the axis that the quadratic's leading coefficient rounds to zero while it
is exactly positive, fails with ``IntersectionFailed`` rather than
dropping the point. ``tests/occt/IntersectionDifferentialTests.cpp``
compares the three handlers with OCCT's ``IntAna_IntConicQuad`` on
generic lines.

A ``Line`` against an ``Ellipsoid`` (ADR-0048) is decided the same way. In
the ellipsoid's frame, its axis as the evaluator rounds it, a point at
:math:`w` from the centre has the coordinates :math:`(x, y, z) = (w \cdot
X, w \cdot Y, w \cdot Z)` and lies on the surface where
:math:`(x/A)^2 + (y/B)^2 + (z/C)^2 = 1`. Multiplied through by
:math:`(ABC)^2`, that is a polynomial in the input doubles,

.. math::

   (BC\,x)^2 + (AC\,y)^2 + (AB\,z)^2 = (ABC)^2,

out of which the line cuts a quadratic whose leading coefficient is
positive for every direction. So a line never lies in an ellipsoid: it
meets it in two crossings, one touch or not at all, by the exact sign of
the discriminant, a touch at the end of a semi-axis or over a pole
included. The roots are placed as the sphere's are, from coefficients and
a discriminant good to a few roundings however far the line's origin, and
a point's longitude and latitude are ``Project``'s, those of the
ellipsoid's closest point to the placed one. With equal semi-axes on an
exact frame the quadratic is the sphere's times :math:`r^4`, and the
results are the sphere's: the same count and contact exactly, the same
points to rounding. Scaling a sphere's configuration by a power of two
along an axis of its frame gives the ellipsoid's, parameter for
parameter. B-spline curves, circles and ellipses against an ellipsoid are
below, and a plane against an ellipsoid under *A plane and an ellipsoid*.
An ellipsoid against a cylinder, a cone, a sphere, a torus or another
ellipsoid goes through the parametric–implicit trace; none of the closed
forms for surfaces of revolution applies to it, even when two of its
semi-axes are equal.

A ``Line`` against a ``Cone`` or a ``Torus`` cannot be decided exactly on
the input doubles: the cone's equation holds the cosine and sine of its
semi-angle. These pairs use the proofs of the B-spline handlers below.

- **A cone over a bounded domain.** The line is a Bézier segment of degree
  1, its poles enclosed. The cone's equation along it is proved as a
  B-spline's is.
- **A cone over an unbounded domain.** The cone has no bound, so its
  quadratic :math:`A t^2 + 2 B t + C` is used, with coefficients enclosed
  in intervals, in two steps.

  - From the line's origin: a discriminant :math:`B^2 - A C` provably
    negative is a separation, and a leading coefficient of no strict sign,
    a line along a generator within rounding, fails.
  - Then about the middle of the two roots, the line's point at
    :math:`-B / A` as rounded, its offset from the cone enclosed so that
    the proof holds for the line as given. The discriminant is the same
    number wherever the quadratic is centred. From an origin far from the
    crossings, though, :math:`B^2` and :math:`A C` each carry the square
    of that distance, and their enclosures cancel across zero however far
    apart the crossings are; about the middle of the roots they do not.
    So the decision does not depend on where along the line its origin
    lies. A discriminant provably negative is a separation. One provably
    positive gives two simple crossings, placed in doubles from the
    middle of that enclosure and polished from the line re-centred at
    each.
  - Otherwise the call fails with ``IntersectionFailed``: a line along a
    generator, whose second root lies out near infinity, a line through
    the apex, or a line tangent within rounding. The same line over a
    bounded domain is resolved.

  What remains of the origin is its own rounding: a line whose origin is
  so far that one rounding of its coordinates is comparable with the
  chord fails, as a tangent line does.
- **A torus.** Every point of the torus lies within :math:`R + r` of its
  centre. So the line is searched only over its stretch inside a sphere
  half a tube wider than that, an outward-rounded stretch whatever the
  domain, as a segment against the torus's quartic.

Either nappe of the cone is crossed, as its parametrisation runs through
the apex.

A ``BSplineCurve``, polynomial or rational, has handlers against all five
elementary surfaces and the ellipsoid. The surface's implicit equation
composed with the curve is, on each Bézier segment and in homogeneous
coordinates, a polynomial :math:`g` of degree :math:`p` against the plane,
:math:`2p` against a sphere, a cylinder, a cone or an ellipsoid and
:math:`4p` against a torus, of the sign of the equation since every weight
is positive. The ellipsoid's equation is the line handler's,
:math:`(BC\,x)^2 + (AC\,y)^2 + (AB\,z)^2 - (ABC)^2` in its frame
(ADR-0048). The cone's
equation, :math:`\cos^2 a\,(x^2 + y^2) - (R \cos a + z \sin a)^2` in its
frame, vanishes on both nappes, as the cone's parametrisation runs through
its apex onto the second; the torus's is
:math:`(x^2 + y^2 + z^2 + R^2 - r^2)^2 - 4R^2 (x^2 + y^2)`. Both are read in
the surface's frame as given, the axis :math:`X \times Y` as the evaluator
rounds it, with :math:`\sin a` and :math:`\cos a` enclosed. Its
Bernstein coefficients are enclosed in outward-rounded interval arithmetic,
from segments that are themselves enclosed: they come from Boehm's knot
insertion done in intervals, so that what is proved holds for the curve as
given, not for a rounded copy. The segment is subdivided at halves, and
every piece ends in one of four ways:

- **apart**, when :math:`g`'s coefficients all have one strict sign, a
  proof that there is no root (the Bernstein convex hull);
- **a crossing**, when the derivative's coefficients have one strict sign,
  so that there is at most one root, a simple one: ``Decided`` when
  :math:`g` has strictly opposite signs at the piece's ends, the root then
  bisected to rounding, undecided when an end value straddles zero. Two
  such pieces of one segment that share that end are read together: when
  their slopes have the same strict sign and :math:`g` has strict,
  opposite signs at their outer ends, :math:`g` is strictly monotone
  across both and has exactly one simple root there, ``Decided``, between
  the last points proved to have those signs (``PairedAcrossSplits``,
  issue #478). Where the halving happens to cut then does not decide
  whether a simple crossing is found;
- **a touch**, ``Tangential`` and undecided, when :math:`g` is proved
  strictly convex or concave and the piece holding its extremum is within
  rounding of it: a tangency, a near miss or two crossings within rounding.
  A touch is placed only to the square root of rounding, as any double
  root is;
- **unresolved**, a contact of higher order, a curve along a quadric, or a
  search past its budget: the intersection fails with
  ``IntersectionFailed``.

So an empty result is a proof that the curve misses the surface over the
requested domain, and nothing unresolved becomes one.

Bisection to the rounding of :math:`g` leaves a crossing as far off the
surface as :math:`g`'s enclosed coefficients allow. For a torus's quartic,
that is hundreds of units in the last place of the point. So each decided
crossing then takes one Newton step on its signed distance from the
surface, :math:`(C(t) - S(u, v)) \cdot n / (C'(t) \cdot n)` at the
projection of its rounded point. The step is kept only inside the
crossing's proved bracket, and skipped at a pole of the surface's
parameters, where the normal vanishes. Every point then lies on both
geometries to the rounding of its coordinates.

A curve 3·2⁻⁴⁰ off a
plane is apart; a root that lands on a knot, or on a piece's end where
the pieces on its two sides are not both proved monotone the same way, is
seen from both sides and reported once, undecided; a root
whose bracket reaches past the requested domain is kept, clamped into it,
rather than dropped on its rounded parameter. A curve whose every pole lies
exactly in the plane is an overlap, its pcurve the spline of the projected
poles, clipped to the requested box as described below. A periodic curve
is intersected within its own domain only, and a point's surface
parameters are those of its rounded position, kept or dropped against the
box as the line handlers do.

A ``Circle`` or an ``Ellipse`` against the five elementary surfaces or the
ellipsoid goes through the same proofs, on its exact rational form. The
requested domain,
which must be bounded, is cut into equal arcs of at most a quarter turn,
and each arc :math:`[t_0, t_1]` is the rational quadratic Bézier segment
with end poles at :math:`t_0` and :math:`t_1`, weight 1, and middle pole
:math:`(\cos h\,C + A \cos m + B \sin m,\ \cos h)` in homogeneous
coordinates, :math:`h` the half-angle, :math:`m` the middle angle and
:math:`A`, :math:`B` the radii times the axes. Every one of these is
enclosed from the doubles :math:`t_0` and :math:`t_1`, so what is proved
holds for the conic as given. A root at Bézier parameter :math:`s` is the
angle :math:`m + 2 \arctan(\tan(h/2)(2s - 1))`, its bracket mapped through
that monotone map and widened by its rounding; points are reported on the
conic's angle, which may run over several turns.

A ``Hyperbola``'s branch :math:`C + a\cosh t\,X + b\sinh t\,Y` and a
``Parabola`` :math:`V + t^2/(4f)\,X + t\,Y` go through the same search
(``OpenConicSurface``, the arcs described by a ``ConicChart``):

- a hyperbola is cut into stretches of at most one unit of :math:`t`,
  each the rational quadratic with :math:`\cosh` and :math:`\sinh` for
  :math:`\cos` and :math:`\sin` and middle weight :math:`\cosh h`, which
  never vanishes; a root at Bézier parameter :math:`s` is
  :math:`m + 2\operatorname{artanh}(\tanh(h/2)(2s - 1))`;
- a parabola, a polynomial, is one quadratic Bézier segment over the
  whole domain, with poles :math:`P(t_0)`,
  :math:`V + t_0 t_1/(4f)\,X + (t_0 + t_1)/2\,Y` and :math:`P(t_1)`; its
  parameter is linear in :math:`s`.

Both are enclosed from the input doubles. Neither curve is bounded, so its
requested domain must be: an unbounded one is ``NotSupported``, never
clipped to a guessed stretch. In a plane, either is an overlap, its pcurve
the same curve in the plane's parameters, always clipped to the box.

The cuts, and the dyadic points of each arc's subdivision, are the
kernel's choice, not features of the conic, which is smooth across them.
A crossing at or within rounding of one is bracketed by each neighbouring
piece across its end, and is undecided there. When the first search
leaves a root undecided, the domain is searched again with every cut
moved by :math:`1/\varphi` of an arc (``ConicRootsOf``): irrational, so no
new cut falls on an old cut or on a dyadic point of the old subdivision,
and a lone arc, a parabola's or a short domain's, is cut in two at its
golden section. No new arc is wider than the old, for a circle short of
the half turn where the middle weight :math:`\cos h` vanishes. A full turn
of a circle or an ellipse is closed: its ends are one point, the seam,
which is no boundary either, so the whole domain turns with its cuts and
a root found past the upper end is brought back a turn, its bracket
widened by the rounding of :math:`2\pi`; a crossing on the seam is
reported once. On any other domain the ends stay, and a root at the
domain's own end stays undecided. What the second search leaves undecided
fails closed; a tangency stays undecided wherever the cuts are.

The tests have the closed forms:

- ``tests/intersect/ConicArcCutTests.cpp``: a circle crossing a plane, a
  cylinder and a sphere exactly on its cuts, and an ellipse crossing a
  plane on them;
- ``tests/intersect/ConicSurfaceTests.cpp``: crossings on the seam, over
  the turn :math:`[-\pi, \pi]` and on a half turn's interior cut;
- ``tests/intersect/OpenConicSurfaceTests.cpp``: a hyperbola against
  planes (one crossing on a cut), a sphere and a cylinder; a parabola
  against planes and a cylinder at dyadic points of its segment; a circle
  crossing a plane at an arc's middle.

Each runs under reversal, translation and scaling by :math:`2^{\pm 10}`.

A conic whose centre and
axes lie exactly in a plane is an overlap there, its pcurve the same
conic in the plane's parameters. A conic on a curved surface, the equator
of a sphere or the meridian of a torus, fails with ``IntersectionFailed``.

A B-spline or a conic in a plane is kept whole when its control polygon,
or its bounding square, lies in the requested box. Otherwise it is
clipped to the box:

- Its range is cut wherever its pcurve meets the line of a finite edge,
  each found by the complete plane-curve intersection below
  (*Plane curves*). Between two cuts, the pcurve stays strictly on one
  side of every edge's line.
- The middle point of each piece decides it. If that point lies within
  rounding of an edge, the clip fails with ``IntersectionFailed`` rather
  than guess.
- A stretch along an edge's line is on the boundary. It is kept where the
  other coordinate keeps it in the box.
- A contact in the box with both neighbouring pieces outside, such as a
  touch from outside or a pass through a corner, is kept as an overlap of
  one parameter, as the line handlers keep one.
- Adjacent kept pieces are merged.
- A requested domain of one parameter has no piece: its point decides it,
  kept within rounding of an edge as a contact on the boundary is.

Every overlap shares the one pcurve and restricts its range.

Every pair of a built-in curve (line, circle, ellipse, hyperbola, parabola,
B-spline) and a built-in surface (plane, cylinder, cone, sphere, torus,
ellipsoid, B-spline surface) has a handler, and none reports
``NotImplemented``. Hyperbolas and parabolas meet the elementary surfaces
and the ellipsoid through the conic handler over a bounded requested domain
(an unbounded one is ``NotSupported``, never clipped); every curve meets a
B-spline surface through *Curves against B-spline surfaces*. Only a curve or a surface type that is not built in
reaches the stub, which reports ``NotImplemented``.

*Verification.* Besides each handler's own tests,
``tests/intersect/AdversarialTests.cpp`` runs properties over the whole
grid of lines, circles, ellipses and polynomial and rational B-splines
against the five surfaces. Each result is validated as geometry, not
counted: every point lies on both geometries to the rounding of its own
size, inside the requested domain and box and in order, and every
overlap's pcurve traces the curve; a handler that cannot decide fails
with ``IntersectionFailed`` and nothing else. The inputs are multiples of
:math:`1/8` in axis-aligned frames, so translating them by a multiple of
:math:`1/8` and scaling them by a power of two are exact, and every exact
decision must agree on the transformed problem while the points move with
it. Reversing the curve keeps the points; a line's origin moved up to
:math:`2^{30}` back along it shifts only its parameters; a periodic
surface's box a turn on gives the same points a turn on; a domain of one
parameter away from every point is a proved separation; a curve in a plane
is clipped to exactly the stretches in a random box; and a line
:math:`2^{-k}` either side of a tangency, :math:`20 \le k \le 50`, gets
the count its distance decides from a sphere or a cylinder. Against a
torus it may fail closed instead, which it does from :math:`k = 40` and
at an exact touch of the tube's top.

Curves against B-spline surfaces
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

``CurveSplineSurface`` (``src/intersect/CurveSplineSurface.cpp``) meets any
built-in curve, ``Line``, ``Circle``, ``Ellipse``, ``Hyperbola``,
``Parabola`` or ``BSplineCurve``, with a ``BSplineSurface``, polynomial or
rational. The curve becomes the enclosed Bézier pieces of *Lines and conics
against other curves* (``CurvePieces.hpp``), and the surface the enclosed
Bézier patches of the generic SSI (``BezierPatch.hpp``, *Two B-spline
surfaces*). Every pair of a piece and a patch is settled as one of:

- **apart**, when the boxes of the piece's poles and of the patch's net are
  disjoint, so their convex hulls are;
- **one crossing or none**, by Krawczyk's operator on
  :math:`F(s, u, v) = C(s) - S(u, v)` over the pair's parameter box, with
  the Jacobian :math:`[C'(s), -S_u, -S_v]` enclosed over it. A unique root
  is a transverse crossing: the contraction proves the Jacobian regular, so
  the curve's tangent is not in the surface's tangent plane there;
- **cut**, the piece or the patch, whichever is larger in space.

A crossing is a ``CurveSurfacePoint`` with ``Crossing`` contact and
``Decided`` true, at the curve's own parameter (an arc's parameter mapped
back to a conic's) and the surface's parameters. A root found from two
pieces or two patches that share a boundary is one point. Unlike two
curves in space, a curve crosses a surface robustly, so meetings are exact
roots and not decided at the resolution.

What cannot be settled fails with ``IntersectionFailed``, never dropped:

- a pair that can no longer be cut, or a search past :math:`2^{16}` pairs.
  These are a tangent contact, a curve lying in the surface, or a crossing
  too nearly tangential to isolate;
- a crossing within rounding of the end of a requested domain, on the curve
  or on the surface, which cannot be placed on either side of it.

The exception is a seam. When the surface's first and last rows of poles
across a direction are the same, the surface closes on itself there, as a
NURBS cylinder does at angle 0. If the whole of that direction's domain is
requested, a crossing within rounding of its end is placed at the end. It
is reported once, though the patches on both sides find it.

A curve with an unbounded domain is clipped first to a ball around the
surface's patches, as against a bounded curve. The surface is searched over
the requested box met with its own domain; a periodic B-spline surface is
not wrapped.

The tests have three oracles:

- the saddle :math:`z = u^2 - v^2`, a degree-2 B-spline exactly, which a
  line through a known point crosses at that point's parameters;
- a NURBS cylinder from ``ToBSpline``, crossed where the analytic
  cylinder's own handler crosses it;
- a line tangent to the saddle, and one along it, which fail closed.

``tests/occt/IntersectionDifferentialTests.cpp`` compares lines through
known points of a wavy bicubic patch and lines across a NURBS cylinder with
OCCT's ``GeomAPI_IntCS``. Both kernels must find the same number of points,
each of Stereon's within :math:`10^{-7}` of one of OCCT's. The same 48
lines run without OCCT in the kernel's own tests.

Plane curves
------------

``Intersect(curve2d, domain, curve2d, domain, ctx)`` meets two plane
curves: the pcurves of a face's loop against the pcurve of a branch in the
face's parameter space, which is how a face-level operation restricts a
branch to its loops (ADR-0009; the Boolean prototype's M6). A
``PlanarIntersection`` holds ``PlanarPoint`` entries, in order of the first
curve's parameter, each with its parameter on both curves, its position,
the ``ContactType`` there (``Crossing``, or ``Tangential`` for a touch
that does not cross, including a non-smooth touch at a spline's corner,
see *Algorithm K*) and whether the count and the contact were *decided*
exactly on the input doubles; and
``PlanarOverlap`` stretches where coincident curves share their domains,
with the parameter correspondence. A point is kept when both parameters
lie in the requested domains, a periodic curve's taken modulo its period
and placed there.

Every ordered pair of the six built-in plane curves, ``Line2d``,
``Circle2d``, ``Ellipse2d``, ``Hyperbola2d``, ``Parabola2d`` and
``BSplineCurve2d`` (polynomial or rational), has a handler; the table of
``src/intersect/Dispatch.cppm`` (``PlanarHandlerFor``) chooses it at
compile time, and a pair given the other way round is the same
computation with its result's sides exchanged (``SwappedPlanar``).

.. list-table:: Plane curve handlers
   :header-rows: 1
   :widths: 28 32 40

   * - Pair
     - Handler (file)
     - Method
   * - line–line, line–circle, line–ellipse, circle–circle
     - ``LineLine2d``, ``LineCircle2d``, ``LineEllipse2d``,
       ``CircleCircle2d`` (``PlanarLines.cpp``)
     - closed form; every decision exact
   * - line–hyperbola, line–parabola
     - ``LineHyperbola2d``, ``LineParabola2d`` (``PlanarLines.cpp``)
     - the conic's chart in the line's equation; every decision exact
   * - two conics, any of circle, ellipse, hyperbola and parabola, but two
       circles
     - ``ConicConic2d`` (``PlanarConics.cpp``)
     - Algorithm C, the exact chart quartic
   * - B-spline–line, B-spline–conic
     - ``SplineCurve2d``, ``CurveSpline2d`` (``PlanarSpline.cpp``)
     - Algorithm S, Bernstein subdivision of the implicit equation
   * - B-spline–B-spline
     - ``SplineSpline2d`` (``PlanarSplinePair.cpp``)
     - Algorithm K, subdivision with Krawczyk's test

What ``Decided`` means differs by row, and the contract is the same for
all: a successful result with no component is a proved separation, a
meeting that cannot be proved a single crossing or isolated as a touch is
never dropped, and anything left unresolved is ``IntersectionFailed``
(ADR-0029). ``Contact`` records whether the curves change sides there: a
tangency of odd order, which crosses, is a ``Crossing``; one of even
order, which does not, is ``Tangential``.

Lines against lines and conics
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Lines, circles and ellipses against each other decide every configuration
as the sign of a polynomial in the input doubles (RS-0001 G5): the
determinant of two directions, whether a parallel line passes through a
point, the discriminant of the quadratic a line cuts out of a circle or an
ellipse, and the distance between two centres against the sum and the
difference of the radii. The polynomials are written once over a scalar
field and read as an enclosure first and exactly, on heap expansions, only
when the enclosure straddles zero (``SignOfFormula`` in
``src/intersect/Planar.hpp``).

A hyperbola :math:`C(t) = c + a\cosh t\,X + b\sinh t\,Y` is taken in its
rational chart :math:`u = \tanh(t/2) \in (-1, 1)`, in which
:math:`(1-u^2)\,C = (1-u^2)\,c + a(1+u^2)\,X + 2bu\,Y` covers the branch
exactly once; the chart's ends :math:`u = \pm 1` are its points at
infinity. With :math:`n` across the line through :math:`O`,
:math:`k_0 = n\cdot(c-O)`, :math:`k_x = a\,n\cdot X` and
:math:`k_y = b\,n\cdot Y`, the line's equation along the chart is the
quadratic

.. math::

   f(u) = (k_x - k_0)\,u^2 + 2k_y\,u + (k_0 + k_x) = \alpha u^2 + 2\beta u + \gamma ,

whose roots in the open interval are the meetings. The discriminant
:math:`\beta^2 - \alpha\gamma` decides two crossings, one tangency or none;
where each root lies against :math:`\pm 1` is decided from the exact signs
of :math:`f(\pm 1)` against :math:`\alpha` (opposite between the roots,
alike outside) and of :math:`\alpha e + \beta` (which side of the vertex
:math:`e` is on, ``SideOf``). A line parallel to an asymptote makes
:math:`\alpha = 0` exactly: one crossing when
:math:`\gamma^2 < 4\beta^2`, none otherwise, which is how such a line
misses the branch or meets it once. A parabola
:math:`C(t) = V + t^2/(4f)\,X + t\,Y` gives the quadratic
:math:`(n\cdot X)\,t^2 + 2(2f\,n\cdot Y)\,t + 4f\,n\cdot(V-O)` over every
real :math:`t`, linear for a line along the axis. All of these decisions
are exact; the roots themselves are irrational and are placed by their
rounded values, as a line's roots on a circle are. They are solved from
the quadratic's coefficients and discriminant each to a few roundings
(``ValueOfFormula``): the middle of a tight enclosure, else the exact
value's estimate. In doubles, a line from :math:`(-10^8, 0)` along
:math:`x` gives the unit circle's :math:`C = 10^{16} - 1` as
:math:`10^{16}` and its discriminant, exactly 1, as zero, both crossings
at the centre.

Algorithm C: two conics by the exact chart quartic
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

``ConicConic2d`` (``src/intersect/PlanarConics.cpp``) takes one conic, A,
in a rational chart and the other, B, by its implicit equation in its frame
:cite:p:`patrikalakis2002shape`. A's point is the homogeneous
:math:`W(u)\,c_A + \alpha(u)\,X_A + \beta(u)\,Y_A` for :math:`u \in [-1, 1]`:

.. list-table:: Rational charts (``ChartOf``)
   :header-rows: 1
   :widths: 20 40 40

   * - A
     - chart
     - :math:`(W, \alpha, \beta)`
   * - ellipse, circle
     - :math:`u = \tan(s/2)` about :math:`s = 0`, and about :math:`s = \pi`
       (:math:`h = -1`)
     - :math:`(1+u^2,\; h a(1-u^2),\; 2hbu)`
   * - hyperbola
     - :math:`u = \tanh(t/2)`; :math:`u = \pm 1` at infinity
     - :math:`(1-u^2,\; a(1+u^2),\; 2bu)`
   * - parabola
     - :math:`t = Lu`, and :math:`t = L/u` (:math:`u = 0` at infinity),
       :math:`L` the power of two at or below :math:`4f`
     - :math:`(4f,\; L^2u^2,\; 4fLu)` and :math:`(4fu^2,\; L^2,\; 4fLu)`

With :math:`(\xi, \eta, W)` the homogeneous coordinates of A's point in
B's frame, :math:`\xi = (H - Wc_B)\cdot X_B` and
:math:`\eta = (H - Wc_B)\cdot Y_B`, B's equation along the chart is

.. math::

   Q(u) =
   \begin{cases}
   b^2\xi^2 + a^2\eta^2 - a^2b^2W^2 & \text{B an ellipse or a circle,}\\
   b^2\xi^2 - a^2\eta^2 - a^2b^2W^2 & \text{B a hyperbola,}\\
   \eta^2 - 4f\,\xi W & \text{B a parabola,}
   \end{cases}

a polynomial of degree four whose coefficients are polynomials in the input
doubles, formed exactly on heap expansions (``Composite``). Since a
hyperbola's equation holds both its branches, the open conic is the one
put in the chart when there is a choice (``ChartRank``: a hyperbola before
a parabola before an ellipse; between two of one rank, the first in a fixed
order of their data, so that the pair exchanged is the same computation,
``ChartedSecond``), and a root on B's other branch, whose
abscissa is at most :math:`-a`, :math:`2a` from the branch, is dropped by
the sign of its rounded abscissa. The steps:

1. **Coincidence.** If :math:`Q` vanishes identically, A lies on B's conic:
   two ellipses, hyperbolas or parabolas coincide (or A is the other branch
   of B's hyperbola, a proved separation). B's parameter is then
   :math:`\sigma t + \tau` for A's :math:`t`, :math:`\sigma = \pm 1` and
   :math:`\tau` read from A's point and tangent at 0, and the overlaps are
   the requested domains' common stretches under that map, modulo the
   period for ellipses (``AffineOverlap``, ``PeriodicOverlaps``).
2. **Points at infinity.** :math:`Q(\pm 1) = 0` on a hyperbola's chart, or
   :math:`Q(0) = 0` on a parabola's far chart, is a meeting at infinity (a
   curve along an asymptote's direction, or an axis's); it is divided out
   exactly by synthetic division by :math:`u - r`, which for a double
   :math:`r` needs only exact products and sums (``Deflated``).
3. **Isolation.** The chart is subdivided at halves
   :cite:p:`lane1981bounds`; on each piece :math:`[u_0, u_0 + w]` the
   Bernstein coefficients of :math:`Q` are formed from :math:`Q` itself:
   the Taylor coefficients :math:`c_k` at :math:`u_0` are exact, as are the
   shifted :math:`c_k w^k`, and only the change of basis
   :math:`b_i = \sum_{j\le i} \binom{i}{j}\binom{n}{j}^{-1} c_j w^j` is
   outward-rounded (``BernsteinOn``). The enclosures stay as tight as the
   rounding of their own size however small the piece, which the Bernstein
   basis's conditioning makes the right basis for
   :cite:p:`farouki1987numerical`; halving enclosed coefficients instead
   would leave a floor of the whole chart's rounding, below which a near
   miss or a contact of order four could not be resolved. Each piece is
   classified as Algorithm S classifies it, below, and a proved crossing's
   bracket, whose ends have strictly opposite signs, is narrowed by
   bisection on the doubles with :math:`Q`'s exact sign to two adjacent
   doubles (``Tighten``).
4. **Exact settlement.** A root left undecided, or not isolated at all, is
   settled when it lies at a double :math:`u^*` (its placement, its
   bracket's ends or middle, or 0): :math:`Q(u^*) = 0` is decided on
   expansions, the multiplicity :math:`m` is the index of the first
   non-zero exact Taylor coefficient at :math:`u^*`, and
   :math:`Q/(u-u^*)^m = \sum_{k\ge m} c_k (u-u^*)^{k-m}` is enclosed over
   the bracket by Horner's rule in intervals. When the enclosure excludes
   zero, :math:`u^*` is the bracket's only root, of multiplicity :math:`m`,
   and the point is ``Decided``: a ``Crossing`` for odd :math:`m`, a
   ``Tangential`` touch for even (``MultiplicityAt``, ``Settle``). The
   touch of a circle and an ellipse at a common vertex, and the contact of
   order four of an ellipse with its osculating circle there, are settled
   so.
5. **Charts to curve.** A root's parameter and bracket are mapped through
   the chart (:math:`s = 2\arctan u`, :math:`t = 2\,\mathrm{artanh}\,u`,
   :math:`t = Lu` or :math:`L/u`), and roots seen by two charts at their
   common end are merged (``MergeCharts``).

A root that is not settled is reported with ``Decided`` false: a touch, a
near miss or two crossings within rounding of each other, bracketed to
rounding; a root that is not isolated, a contact of higher order away from
any double, or a root within rounding of a point at infinity (beyond the
range of the parameter in doubles) fails with ``IntersectionFailed``.

Algorithm S: a B-spline against a line or a conic
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

``SplineCurve2d`` (``src/intersect/PlanarSpline.cpp``) composes the other
curve's implicit equation with the spline. On each Bézier segment, in
homogeneous coordinates :math:`(X, Y, W) = (wP, w)`, it is a polynomial
:math:`g` of degree :math:`p` against a line, :math:`n\cdot(X - WO)`, and
of degree :math:`2p` against a conic, :math:`|X - Wc|^2 - r^2W^2` for a
circle and :math:`Q` above with :math:`(\xi, \eta, W)` the segment's
homogeneous coordinates in the conic's frame otherwise; :math:`g` has the
sign of the equation since every weight is positive, so rational splines
need nothing more. The segments are those of ``src/intersect/Bernstein.hpp``
(``SegmentsOf``), from Boehm's knot insertion done in interval arithmetic
:cite:p:`piegl1997nurbs`, so that every proof holds for the spline as given
rather than for a rounded copy, and :math:`g`'s Bernstein coefficients are
enclosed from them. Every piece of the subdivision ends in one of four
ways, the classification shared with the curve–surface handlers
(``Isolate``, ``Monotone``, ``Convex``):

.. graphviz::
   :caption: Classifying a piece of a polynomial in Bernstein form.

   digraph classify {
     rankdir=TB;
     node [shape=box, fontname="Helvetica", fontsize=10];
     edge [fontname="Helvetica", fontsize=9];
     piece [label="piece [s0, s1]: coefficients b_i enclosed"];
     apart [label="apart: no root (convex hull)"];
     mono [label="monotone: at most one root"];
     crossing [label="ends of strictly opposite sign:\nproved crossing, bisected (Decided)"];
     edge_root [label="an end straddles zero:\ncrossing within rounding of it (undecided)"];
     convex [label="convex or concave: one extremum"];
     touch [label="extremum within rounding:\ntouch (Tangential, undecided)"];
     split [label="halve"];
     fail [label="at MaxDepth or past the budget:\nunresolved"];
     piece -> apart [label="all b_i strictly of one sign"];
     piece -> mono [label="all differences strictly of one sign"];
     mono -> crossing; mono -> edge_root;
     piece -> convex [label="all second differences\nstrictly of one sign"];
     convex -> touch; convex -> mono [label="sub-piece"];
     piece -> split [label="otherwise"];
     split -> piece;
     split -> fail;
   }

The plane handler adds a fifth outcome before it halves a piece
(``IsolateContacts``, ``OfOrder`` in ``src/intersect/PlanarSpline.cpp``):
a contact of order :math:`k \ge 3`. If every coefficient of :math:`g`'s
:math:`k`-th differences has one strict sign, :math:`g^{(k)}` has it over
the piece and its sub-pieces, so :math:`g^{(k-1)}` is strictly monotone. On
each sub-piece the handler first tries to prove a lower derivative of one
sign from its coefficients, which makes the piece monotone, convex or of a
lower order. Otherwise it reads the signs of :math:`g^{(k-1)}` at the
piece's ends: one strict sign at both ends means that sign throughout, and
the piece has order :math:`k-1`. Only the piece holding the single zero of
:math:`g^{(k-1)}` is halved. When both those ends are within rounding of
zero (or at ``MaxDepth``) and no lower derivative can be signed, the piece
is the contact's to rounding. :math:`g` has at most :math:`k` roots there
(Rolle), and the piece is reported as one ``Tangential`` root with
``Decided`` false, bracketed by the piece, never dropped. This is
``Convex``'s argument carried up an order. A contact of order four, where
:math:`g`, :math:`g'` and :math:`g''` all vanish, is followed down one
chain of pieces. Before, every piece that rounding hid it in was halved
until the search's budget ran out. The touch is placed to the rounding
the contact allows: the fourth root of the coefficients' rounding
relative to the curve, about :math:`2^{-13}` of the segment's parameter
near the origin. ``tests/intersect/PlanarSplineOsculationTests.cpp`` uses
two exact quartics:
:math:`y = x^2 + (x/3)^4` against the parabola :math:`y = x^2`, and
:math:`y = x^4` against the axis, the latter also :math:`3\cdot 2^{-40}`
below it (a proved separation) and above it (two proved crossings at
:math:`x = \pm g^{1/4}`). Both are run under exchange, reversal,
translation, scaling by :math:`2^{\pm 10}` and a rational form.

Unlike the curve–surface handlers, which fail on any root they cannot
decide, the plane curve handlers report an undecided root with ``Decided``
false, as the conic handlers do, and fail only on an unresolved one: a
piece with no derivative of one sign (the spline lying along the other
curve; a rational spline along the circle it draws fails so, never coming
back empty) or a search past its budget. A hyperbola's other branch is dropped as in Algorithm C. A spline
whose every pole lies exactly on a line lies along it: its overlap is
reported when the spline is clamped, is requested over its whole domain,
runs monotonically along the line
(exact signs of :math:`d\cdot(P_{i+1}-P_i)`; variation diminishing with
positive weights) and lies inside the line's requested domain, a proved
separation when it lies outside, and ``NotImplemented`` when the domains
cut it, which is not clipped yet. A periodic spline is intersected within
its own domain only (``NotSupported`` beyond it).

Algorithm K: two B-splines by subdivision with Krawczyk's test
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

``SplineSpline2d`` (``src/intersect/PlanarSplinePair.cpp``) solves
:math:`F(s, t) = a(s) - b(t) = 0` over pairs of pieces of the two splines'
enclosed Bézier segments, halving both pieces of a pair until it is apart
or settled, as below. Both splines are first moved by one vector, the middle
of their poles' box, when every pole's move is exact in doubles (checked by
Knuth's TwoSum, whose error term is zero exactly then; ``Centred``): the
translation keeps :math:`F` and both parameters, and the enclosures'
rounding, relative to the size of the coordinates, then measures against the
size of the curves. Without it a pair far from the origin, :math:`4\cdot
10^5` away and a few units across, is enclosed only to about
:math:`10^{-10}`, and two arcs :math:`3\cdot 2^{-34}` apart, or a crossing,
could not be settled. When some move would round, the splines are searched
where they are. Points are placed on the input splines. The two outcomes:

- **apart**: the boxes of the pieces' poles are disjoint, or the hulls of
  both pieces' distances from either piece's chord are, a fat line in the
  sense of Sederberg and Nishita :cite:p:`sederberg1990curve`; with
  positive weights each piece lies in the hull of its poles, so either is a
  proof (``Apart``);
- **settled by Krawczyk's operator** :cite:p:`krawczyk1969newton` over the
  pair's parameter box :math:`X`:

  .. math::

     K(X) = m - Y F(m) + \bigl(I - Y J(X)\bigr)(X - m),

  with :math:`m` the box's middle, :math:`J(X) = [a'(S), -b'(T)]` the
  Jacobian enclosed over :math:`X` (the derivative
  :math:`(X'W - XW')/W^2` of each rational piece by interval de Casteljau
  on its poles and its hodograph's, in the form
  :math:`b_i + s(b_{i+1} - b_i)` whose enclosure shrinks with the poles'
  spread) and :math:`Y` the inverse of :math:`J`'s midpoint. If
  :math:`K(X) \cap X = \emptyset` there is no root in :math:`X`; if
  :math:`K(X)` lies in :math:`X`'s interior there is exactly one, and
  :math:`J` is regular there, so it is a transverse crossing
  :cite:p:`moore2009interval,neumaier1990interval`. The box is then
  shrunk to rounding by iterating :math:`X \leftarrow K(X) \cap X`, which
  keeps the root (``Krawczyk``, ``Refined``).

Krawczyk's box is the pair's own box inflated by an eighth of its width on
every side, so that a root on the end of a piece, where the halving put
it, is proved from either side. The inflation reaches past a segment's ends
into the segment's polynomial continued: a root whose bracket lies beyond
the segment is not the segment's and is dropped (the neighbouring segment
finds it, or it is no point of the curve).

A bracket that straddles a segment's end, a crossing at or within rounding
of an interior knot of either spline, is proved again with each spline
taken whole, in the curves' own parameters (``AcrossKnots``): :math:`F` at
the box's middle from the segment holding it, and :math:`J(X)` the hull of
every segment's slope over its part of the box, the end segments continued
past the spline's ends. An interior knot is repeated at most :math:`p`
times, so the splines are continuous and :math:`F` is continuous and
piecewise polynomial; then
:math:`F(x) - F(m) = \int_0^1 J\bigl(m + \tau(x - m)\bigr)\,d\tau\,(x - m)`
lies in :math:`J(X)(x - m)`, which is all Krawczyk's existence and
uniqueness argument needs, so the test is as sound across a knot, a corner
included, as inside a segment. The box tried first is the pair's own; if
that fails, boxes about the segment's bracket, an eighth as wide each time
while wider than the bracket. A bracket so proved and inside both splines
is ``Decided``. One across a spline's own end was proved only for the end
segment continued past it, so where it lies against the end is decided
exactly on the input doubles when it can be (``AtEnds``, ``EndSide``):

- the end is a *pole point* of its spline, a parameter where the spline
  passes through one of its poles (a clamped end, or a knot of full
  multiplicity), and the other spline passes through that same pole at a
  pole point of its own inside the proof box: that pair of parameters is a
  root in the box, so it is the root, exactly;
- or the other spline is straight over the proof box (every pole reaching
  it on one line, by exact orientation tests): the first curve's offset
  from that line vanishes at the root and is strictly monotone over the box
  (its derivative's sign is proved from the enclosed slopes), so the exact
  side of the end's pole decides whether the root is at the end, inside
  the spline or beyond it.

A root inside is ``Decided``, its bracket cut at the end; one beyond is
dropped (the spline does not reach it); anything else stays undecided. A
root no box proves with the splines whole, at a corner (a knot of full
multiplicity) whose arms the other curve meets inside their cone, is
decided the same way on each arm, the segment's polynomial continued being
what the pair's own box proved (``OnArms``). A root at the joint carries
its arm and the sign of :math:`a' \times b'` over its box; two from
opposite arms of one joint are one meeting, a ``Crossing`` when the signs
agree and a touch that does not cross (``Tangential``, ``Decided``) when
they differ. For plane curves ``Tangential`` means a touch, a meeting
that does not cross. At a smooth point the curves then share a tangent,
but a corner has two, so a corner touch is ``Tangential`` without a
common tangent (owner's decision of 2026-11-23). A root on one arm only,
or at a corner of both splines, stays undecided, and a root no box
proves at all is reported with ``Decided`` false, never dropped.

Two brackets that meet on both curves are one root only *by proof*: when
one lies in the box the other was proved the only root of the curves' own
:math:`F` in (a segment's box restricted to the segment, rounded inward;
a whole-spline box restricted to the splines' domains). That merges the
brackets of one crossing found from either side of a knot, and absorbs an
unproved bracket of a continued segment, which if it is a root of the
curves at all is the proved one. Brackets that meet otherwise are reported
as their hull, undecided; equal parameters are never an argument. Every
proved crossing is ``Decided``.

**Touches** (``Touches``). At a tangency :math:`J` is singular, and no box
ever passes Krawczyk's test. So a pair that is neither apart nor settled
is tried as two graphs before it is halved, under three conditions:

- both pieces' :math:`x = u\cdot(P - O)`, along the chord :math:`u` of the
  first, are proved strictly monotone;
- :math:`h'` is *not* proved of one sign over their common :math:`x` (if it
  were, the pair could hold only a transverse crossing, which Krawczyk's
  test settles as the pieces are halved);
- some :math:`h^{(k)}`, :math:`k \in [2, 4]`, is proved of one sign.

Here :math:`h(x) = y_a(x) - y_b(x)` is the difference of the pieces'
heights :math:`y = n\cdot(P - O)`, whose roots are the pair's meetings. Its
derivatives are enclosed over a range of :math:`x` from each piece's jets
in its own parameter: the homogeneous point's derivatives by de Casteljau
on repeated hodographs, the quotient by :math:`W` and the repeated
:math:`d/dx = (1/x')\,d/ds` by Leibniz's rule. Each piece's parameters over
the range come from bisection on its monotone :math:`x`, rounded outward.

The range is then followed as the plane handler's ``OfOrder`` follows a
spline against a conic (*Algorithm S*):

- :math:`h` of one sign: no meeting;
- a lower derivative of one sign: the range has that order, and
  :math:`h'` of one sign makes :math:`h` monotone. Opposite strict signs
  at the ends are one crossing, bisected and ``Decided``, unique in the
  range;
- otherwise :math:`h^{(k-1)}`'s end signs: one strict sign is that sign
  throughout; else the range holding its single zero is halved;
- both ends within rounding, with nothing lower of one sign: :math:`h` has
  at most :math:`k` roots there, and the range is reported as one
  ``Tangential`` meeting with ``Decided`` false, bracketed on both curves.

The attempt stands only if every undecided crossing it found is joined to
a touch by brackets that meet on both curves; Distinct then merges them
into the touch's rounding. Otherwise it is discarded and the pair is halved
as before. A tangency of two B-splines of order two to four is so reported,
never dropped; its order and existence are not decided.

**One curve in two knot vectors** (``SameCurve``). Two splines of one
degree and domain are refined to each other's knots by Boehm's insertion
done exactly in doubles: every sum is checked by TwoSum, every product and
ratio by its fused residual. If the knot vectors and homogeneous poles
then agree, the two are one spline on one parameter, and they overlap on
the identity map over the requested domains' common stretch, as identical
splines do; their crossings with themselves are not reported. If any step
would round, nothing is proved and the pair is searched.

A pair that is none of these when its pieces can no longer be halved, or a
search past :math:`2^{16}` pairs, fails with ``IntersectionFailed``:

- an overlap other than these, including a spline along a different
  parameterization of itself, or along a conic;
- a touch with no derivative of order up to four of one sign;
- a crossing too nearly tangential to separate in doubles.

What is decided
~~~~~~~~~~~~~~~

.. list-table::
   :header-rows: 1
   :widths: 30 70

   * - Pairs
     - ``Decided`` true when
   * - a line against a line or a conic; two circles
     - always: count and contact are exact decisions; irrational roots are
       placed to rounding
   * - two other conics
     - a root proved a single simple crossing, or settled exactly at a
       double with its multiplicity
   * - a B-spline against a line or a conic
     - a root proved a single simple crossing
   * - two B-splines
     - a crossing proved single by Krawczyk's test, its bracket inside both
       segments, or, at or within rounding of an interior knot of either or
       both splines, proved single with the splines taken whole and its
       bracket inside both splines, or a crossing beside a touch proved
       single by the signs of the graphs' height difference; a crossing at
       or within rounding of a spline's own end, and a meeting at a corner,
       decided exactly against the end or the joint (a pole both splines
       pass through, or the other spline straight there), a corner the
       other curve meets inside its cone as a decided ``Tangential``; other
       crossings at a spline's own end, ones no box proves, and every
       smooth touch are reported undecided

A point whose parameter on a conic lies within rounding of a requested
domain's end may fall on either side of it; a B-spline root whose bracket
reaches past the requested domain is kept, clamped into it, undecided. The
tests are ``tests/intersect/PlanarTests.cpp``,
``tests/intersect/PlanarPairTests.cpp`` and
``tests/intersect/PlanarSplineKnotTests.cpp``: exact configurations and
their neighbours a rounding or :math:`3\cdot 2^{-40}` either side,
tangencies of order two and four, coincidences, rational arcs, exchange and
reversal of the curves, and properties on random geometry (every sign
change of a conic's equation along a random cubic has a point; random conic
pairs agree with themselves exchanged). The knot tests take two cubics
crossing at both their interior knots, polynomial and rational, a cubic
across a polyline's vertex at its own knot, a corner (a knot of full
multiplicity), and crossings a rounding and :math:`2^{-40}` either side of
a knot, with closed-form answers and an independent de Boor oracle in long
double, under exchange, reversal, knot insertion (the crossing's knot
raised to multiplicity three included), translation, a quarter turn and
scaling by :math:`2^{\pm 20}` (ADR-0053 MR-01 to MR-04).

Certificates
------------

Every branch over a bounded range is *certified* (ADR-0009 section 4): its
``Bound`` is a proved bound on its deviation from both surfaces, through
their pcurves, over the whole range, within the Context's resolution. A
branch over an unbounded range stays uncertified until a face's loops
bound it. A branch that cannot be certified fails the intersection with
``CertificationFailed``, never a partial success (ADR-0029).

The bound is the tolerance an edge made from the branch must have, and
``BoundCause`` says why it is that large (ADR-0050, step 0.2-T2):
``CertificateWidening`` for the error of a curve computed or fitted, within
the resolution, and ``TolerantCoincidence`` for a tangency declared within
the pair tolerance, whose bound is past the resolution. A tolerant overlap's
``Distance`` is the gap the edges on the other side grow to cover, cause
``TolerantCoincidence``. The corpus tests check this evidence on every case
(``IntersectTest::CheckToleranceEvidence``).

The proof is ``CertifyDeviation(curve, surface, pcurve, range, target)``
in ``Stereon.Surface``, which the topology's cached edge curves use too.
It rests on ``IntervalScalar``, a ``Scalar`` (ADR-0021) whose arithmetic
is core's outward-rounded ``Interval``: the geometry templates, given it,
evaluate over parameter intervals and return rigorous enclosures, with the
sine and cosine enclosing their extrema inside a span. The range is
bisected; on each span the deviation ``f(t) = c(t) - S(p(t))`` is enclosed
by the mean-value form ``f(m) + f'(span) (t - m)`` at the midpoint, and a
span is accepted once its enclosure is within the target. The largest
accepted enclosure is the bound, with the number of spans it took. A
B-spline's enclosures come from its poles: the hull of those active over
the span, narrowed within one knot span by the same mean-value form from
its derivative curves; ``Eval``'s rounded basis functions are covered by a
margin. Where the mean-value form misses the target, a Taylor form with its
remainder from the fourth derivative is tried as well: always on the
elementary surfaces, and on a B-spline surface where the span's pcurve stays
in one knot span each way (:doc:`/algorithms/certification`, ADR-0066).

The search cannot be fooled and does not run away: a span whose midpoint
provably deviates by more than the target (the least magnitude of its
enclosure) ends it at once with that witness; a span that can no longer be
split, or a budget of 2^18 spans, ends it with the bound reached, which is
where a target below the rounding of the enclosures leads. Lines, conics
and B-splines are covered as curves, lines, circles, ellipses and
B-splines as pcurves, and planes, cylinders, cones, spheres, tori,
ellipsoids and B-spline surfaces as surfaces; a rational B-spline curve or
pcurve is enclosed as the quotient of its numerator and denominator
splines (:doc:`/algorithms/certification`) and is covered only when every
weight is finite and positive. Anything else is ``NotSupported``, and a
range outside a B-spline's domain is ``InvalidInput``. A hyperbola's
enclosure takes ``sinh`` and ``cosh`` over a span from their monotonicity,
with the values at its ends widened by four units in the last place.

Two B-spline surfaces
---------------------

The general intersection of two B-spline surfaces, by subdivision and
marching, is the generic path of ADR-0010. Its first stage exists. A
positive-weight B-spline surface lies in the convex hull of its control
net, so if the outward-rounded coordinate boxes of the two nets are further
apart than the pair tolerance along some axis,

.. math::

   \min_i P^{A}_{i,x} - \max_j P^{B}_{j,x} > \tau_{AB}
   \quad\text{(or the same with } A, B \text{ exchanged, or along } y \text{ or } z\text{)},

the surfaces are proved disjoint and the result is empty. That proof holds
over any requested domains.

When the whole nets overlap, each surface is cut into its Bézier patches over
the requested domains, by Boehm's knot insertion and de Casteljau's algorithm
in outward-rounded interval arithmetic, so that the enclosed poles hold those
of the surface as given. Pairs of patches are examined depth first and cut,
off-centre so that a symmetric branch does not lie along a cut, until each
pair is settled in one of three ways.

*Apart.* The same test on the two patches' nets, as above.

*Transverse.* A direction :math:`L` with

.. math::

   L \cdot (\mathbf{n}_A \times \mathbf{n}_B) > 0

over the whole pair, the normals enclosed from the partial derivatives' nets.
Every branch inside advances along :math:`L`, so none closes up inside the
pair and each leaves through its boundary (the loop test of Sederberg and
Meyers on the cones of normals). The roots of the pair's eight boundary
curves against the other patch, isolated by Krawczyk's operator, are then all
the branch ends: none proves that the pair holds no branch, two are one arc,
and more need a smaller pair.

*One branch end.* The pair's cells then meet only in that point, or in an arc
whose two ends are within the join of each other. Such an arc is no longer than
the join over the least rate :math:`L \cdot \mathbf{T} / \lvert \mathbf{T}
\rvert` at which it advances, :math:`\mathbf{T} = \mathbf{n}_A \times
\mathbf{n}_B`, enclosed over the pair. Mostly a branch passes there through a
corner of the two cells, and the neighbouring pairs hold its arcs. So the point
is kept until all arcs are known and dropped only within the resolution of an
arc's end or of a touch. Left over, it is a meeting in one point, such as a
corner of one patch on the other, or a sliver at a corner too short to trace. It
is then reported as a point of contact, its ``Bound`` covering the arc, as the
parametric–implicit trace reports its slivers; an empty result would claim a
separation. A point left over inside both domains, or one whose bound exceeds
the resolution, is ``IntersectionFailed``.
``tests/intersect/GenericSSIOracleTests.cpp`` holds the search to points of
the intersection found without it.

The partials of a rational patch come from the quotient rule,
:math:`\partial S = (D - P\,\partial w) / w`, on hulls of the homogeneous
derivative :math:`D`, the weight's derivative :math:`\partial w` and the box
:math:`P` of the patch's points. Those hulls are enclosed independently, so
the product widens the partial by :math:`\lvert P \rvert` times the width of
:math:`\partial w`. The poles are therefore first moved to the middle of
:math:`P`, in interval arithmetic, which changes no partial and leaves
:math:`\lvert P \rvert` the patch's own size. Where no direction is proved in
world axes, the pair is also tried in a frame :math:`M = (e_1, e_2, n)` about
either patch's middle normal, its poles mapped in interval arithmetic and
:math:`\det M > 0` proved: boxes of the partials wrap two nearly parallel
patches less in axes that follow them. There
:math:`\mathbf{n}'_A \times \mathbf{n}'_B = \det(M)\, M\, (\mathbf{n}_A \times
\mathbf{n}_B)`, so a direction :math:`L'` proved in the frame is
:math:`M^{\mathsf T} L'` in world axes; the rounded direction returned is
proved positive against both cones. Boundary roots not settled in world axes
are isolated in the same frames; a root is a set of parameters, the same in
any frame. A pair is still settled only by one of these proofs and is cut or
fails closed otherwise. A plane a thousandth of the radius below the pole of
a rational sphere, which meets it at 2.56 degrees in a circle of radius
0.0447, is resolved this way; at a ten-thousandth (0.81 degrees, radius
0.0141) the search still fails closed.

*Where the edges are halved.* A root an edge leaves undecided may settle on
half of it, and on half of that, up to eight times. On a large pair it seldom
does: on the ``nurbs-cylinder-cylinder`` benchmark 83 % of the edge tests went
into pairs that were cut anyway. A pair is therefore cut at once, unless all
its sides are within :math:`2^{-10}` of their surface's domain, or one of its
patches is within :math:`2^{10}` tolerances in space. Two cuts of the two
surfaces nearer than the tolerance, which no cut of the pair parts, are left to
those small pairs. The rule decides where the work goes, not what is proved.

*An isolated touch*, of polynomial or rational surfaces: the surfaces share a
tangent plane at a point and their relative second form there is definite,
so near it they part on every side (``src/intersect/TouchPoint.hpp``). It is
settled on a pair of a box :math:`R` of :math:`S` about the point and a box
of :math:`C` covering it, in a frame about :math:`C`'s normal there, by three
facts proved in interval arithmetic:

1. *Coordinates and containment*, as for a node: the height :math:`h` of
   :math:`S` over :math:`C` is defined on :math:`R`, its zeros are the points
   the surfaces share there, and :math:`|h|` bounds how far a point of
   :math:`S` is from :math:`C`.
2. *The critical point* :math:`s^*` of :math:`h`, isolated by Krawczyk's
   operator strictly inside both boxes, the surfaces within the tolerance
   there (fact 3 of a node).
3. *Convexity.* The Hessian of :math:`h`, enclosed over :math:`R`, is
   definite: :math:`h_{uu}` excludes zero and :math:`\det H > 0` throughout.
   :math:`h` is then strictly convex (or concave) on the convex box,
   :math:`s^*` is its only critical point, and with :math:`\lambda` a lower
   bound on the smaller eigenvalue's magnitude (:math:`\det / |\mathrm{tr}|`)
   and :math:`\sigma` the sign of :math:`h_{uu}`,
   :math:`\sigma (h(s) - h(s^*)) \ge \lambda |s - s^*|^2 / 2`.

With :math:`h^* = h(s^*)`: if :math:`\sigma h^* > 0` is proved, :math:`h` has
no zero on :math:`R`, and the surfaces are within the tolerance of each other
at :math:`s^*` without meeting; otherwise every zero lies in the disc
:math:`|s - s^*| \le \rho = \sqrt{2 \max(0, -\sigma h^*) / \lambda}`, within
:math:`|S_s| \rho` of :math:`S(s^*)` in space. The touch is reported as the
point :math:`S(s^*)`, its bound the larger of the gap there and that reach,
only where the reach is within the resolution: a loop of the zero set any
wider is a curve, left to the search, and never reported as a point. A gap
within the tolerance with the surfaces apart is a declared touch (ADR-0050);
the point is a candidate for an event (ADR-0054).

*Across knot lines* (issue #384): either box may reach across knot lines of
its surface where the surface is :math:`C^1` across them. It is tiled by the
Bézier patches of the searched atlas clipped to it
(``src/intersect/TangentPieces.hpp``), and every enclosure is the hull of the
pieces', the Hessian's over every pair of a piece of :math:`S` and one of
:math:`C`. The argument given for a tangency along a curve carries over:
the system of fact 2 is continuous on the boxes and :math:`C^1` on each
product of pieces, so the mean value inclusion, and with it Krawczyk's
operator and the injectivity of :math:`C`'s projection, hold with the hull
of the Jacobians; and :math:`h` is :math:`C^1` with a Lipschitz gradient, so
along the segment from :math:`s^*` to any :math:`s` of :math:`R` the function
:math:`\varphi(t) = h(s^* + t (s - s^*))` has :math:`\varphi'(0) = 0` and
:math:`\varphi''` almost everywhere in :math:`(s - s^*)^T H (s - s^*)` for
:math:`H` in the hull. Integrating twice gives fact 3's inequality, which is
all the disc argument uses. A knot line across which the surface is not
proved :math:`C^1`, such as a seam or a rational circle's rounded double
knot, still bounds the boxes.

The search tries a pair with no advance direction whose cells hold a
candidate (Krawczyk's isolation of the critical point within the tolerance,
the relative form definite in doubles), with either surface as :math:`S`;
the candidate is looked for on the cells and then on the cells widened by
their own width within the searched domains, so that a critical point on a
cell's edge, as on a knot line, lies inside the box. :math:`S`'s box reaches
about :math:`s^*` as far as the surfaces need to part by eight tolerances by
the relative form's smaller eigenvalue, inside :math:`S`'s searched domain,
and :math:`C`'s covers its projection inside :math:`C`'s; both are widened
to a dyadic grid and halved until the proof holds. The product of the boxes
is recorded as a settled region where nothing was found yet, and carved from
the search as a node's is.

*A collapsed boundary against a planar cover* (issue #383): a clamped
rational B-spline edge with identical Cartesian poles has a single image
:math:`P`, regardless of its positive weights. The ordinary critical-point
proof cannot invert this chart. For a regular unweighted bilinear covering
patch :math:`C`, choose a direction :math:`n` from its normal and bound
:math:`c = \max_j n \cdot (C_j-P)` from above using interval arithmetic.
Every point shared by the surfaces must satisfy

.. math::

   n \cdot (S-P) - c \leq 0.

The rational Bernstein numerator of the left side has coefficients
:math:`w_i(n \cdot (S_i-P)-c)`. A second numerator, with coefficients
:math:`w_i\lVert S_i-P\rVert`, divided by the same positive denominator
bounds the spatial reach by the triangle inequality. Refine both scalar
fields together by Boehm insertion and de Casteljau subdivision, with all
interval bounds taken relative to :math:`P`. A cell is settled only if its
signed coefficients prove strict separation or its reach is within the
model resolution. Every Bézier patch of the full surface is checked; a
budget or depth exhaustion defers to the ordinary search. This proof
therefore cannot replace a resolved intersection loop by a point.

The reported pole parameter is a clamped corner on the collapsed edge.
The cover's affine inverse proposes a parameter strictly inside its
domain; a separate interval evaluation of the actual bilinear patch at
that parameter proves the representative gap within the pair tolerance.
The point's bound is the larger of the gap and the maximum settled reach.
Both operand orders are handled; zero pair tolerance, requested-domain
cuts, and non-bilinear covers are excluded from this certificate.

*An isolated touch on a closed seam against an affine cover* (issue #384):
a positive-weight B-spline with a clamped Bézier chain in the closed
direction and one quadratic span across it is tested on both halves of
the transverse span. The signed homogeneous height uses the plane's
exact determinant. Each half-cell must have a common weak sign on all
Bernstein coefficients and a strict sign at all corners except the
candidate seam midpoint. This makes the height strictly signed in each
edge interior and face interior. The two seam copies of the midpoint are
proved identical by equality of the clamped boundary control rows.
The exact midpoint must lie strictly inside the affine cover, as checked
by an interval affine inverse; the position and reported parameters are
independently bounded. No smoothness across the seam is assumed. If any
part of the certificate fails, the ordinary search still runs. This
path neither handles trimmed domains nor general nonplanar seam contacts.

Not otherwise covered, and failing closed: other touches on a seam of
either surface, or a touch on a knot line across which it is not proved :math:`C^1`, or on
the boundary of a requested domain (no box of the searched domain lies
strictly about it; a contact on a cut is a declared exclusion); other
singular parameterizations; a degenerate relative form; and a loop wider
than the resolution that the search cannot resolve as a curve.

*A transverse node*, of polynomial or rational surfaces: a point where the surfaces share
a tangent plane and the relative second form is indefinite and nondegenerate,
so that two smooth branches cross there. It is settled on a pair of a small
patch :math:`S` and a covering patch :math:`C`, both cut out of the pair
around the node (off-centre, like every cut; the rest of the pair goes back to
the search), by four facts proved in interval arithmetic:

1. *Coordinates.* With a frame :math:`(e_1, e_2, n)`, :math:`n` near
   :math:`C`'s normal at the node, the projection
   :math:`q = (e_1 \cdot C, e_2 \cdot C)` has a regular Jacobian
   :math:`D_q` over :math:`C`'s whole (convex) parameter box, so by the mean
   value theorem it is one to one: :math:`C` is a graph :math:`z = g(p)` over
   a closed disc bounded by the projection of its edges.
2. *Containment.* The projection of :math:`S`'s hull misses the projection of
   every edge of :math:`C` (edges halved until it does), and meets the disc at
   the node, so it lies inside it. The height

   .. math::

      h(s) = n \cdot S(s) - g\big(e \cdot S(s)\big)

   is then defined on :math:`S`'s whole box, and its zeros are exactly the
   points of :math:`S` on :math:`C`.
3. *The critical point.* Krawczyk's operator isolates the unique solution of

   .. math::

      e_1 \cdot (S - C) = 0, \quad e_2 \cdot (S - C) = 0, \quad
      \partial_u S \cdot \mathbf{n}_C = 0, \quad \partial_v S \cdot \mathbf{n}_C = 0,

   a critical point :math:`s^*` of :math:`h`, inside both boxes, with the
   surfaces there within the pair tolerance of each other.
4. *Nothing else.* The Hessian of :math:`h` is enclosed over :math:`S`'s box,

   .. math::

      \nabla^2 h = [\nu \cdot \partial_{jk} S] - D_p^{\mathsf T} \nabla^2 g \, D_p,
      \qquad
      \nabla^2 g = D_q^{-\mathsf T} [\nu \cdot \partial_{jk} C] D_q^{-1},

   with :math:`\nu = n - G_1 e_1 - G_2 e_2`, :math:`G = D_q^{-\mathsf T}(n
   \cdot \partial_u C, n \cdot \partial_v C)` the gradient of :math:`g`.
   The zero set of :math:`h` runs along :math:`J \nabla h`, :math:`J` a
   quarter turn, and :math:`\nabla h(s) = H (s - s^*)` for some :math:`H` in
   the enclosure. With :math:`M` the symmetric part of :math:`J H_0`,
   :math:`H_0` the enclosure's middle, the symmetric part of :math:`M J H` is
   proved positive definite for every :math:`H` in it. Then
   :math:`Q(s) = (s - s^*)^{\mathsf T} M (s - s^*)` strictly increases along
   every arc of the zero set away from :math:`s^*`: there is no other critical
   point, no closed loop, and no arc that leaves :math:`s^*` and returns to it.
   :math:`H` is indefinite (for a definite :math:`H_0` no such :math:`M`
   exists), so four half-branches leave :math:`s^*`.

Every arc of the zero set therefore ends on :math:`S`'s edges or at
:math:`s^*`. The roots on the edges are counted on pieces of each edge: a piece
is dropped where Taylor's theorem,
:math:`h(s) \in h(s^*) + \tfrac12 (s - s^*)^{\mathsf T} H (s - s^*)`,
excludes zero; otherwise :math:`C`'s parameters are confined by the mean
value theorem to :math:`c^* + D_q^{-1}(p - p(s^*))` and the root isolated by
Krawczyk's operator, the piece halved when it is not settled. Exactly four
roots are the four half-branches and nothing else; the node is the shared end
of the four branches leaving it, each marched and certified as any other.
Fewer or more, or anything unproved, and the pair is cut further.

For rational patches every enclosure above is of the Cartesian point and
its partials to second order, formed from the homogeneous nets' enclosures by
the quotient rule on :math:`P = H / W`:

.. math::

   P_u = \frac{H_u - P W_u}{W}, \qquad
   P_{uu} = \frac{H_{uu} - 2 P_u W_u - P W_{uu}}{W}, \qquad
   P_{uv} = \frac{H_{uv} - P_u W_v - P_v W_u - P W_{uv}}{W},

the weight proved positive; the projections' hulls are those of the
Cartesian poles. For polynomial patches these are the nets' own enclosures.

*A transverse node on a knot line or a seam.* A node whose parameters lie on
a knot line of either surface, where two knot lines cross, or on the seam
where a chart closes, is inside no single Bézier patch: the patches around it
meet there (in the corpus's crossing cylinders, one node is on a knot line of
one cylinder and on the seam of the other). Across such a line the surface
need not be smooth in its parameters, and a crease there cannot be proved
absent: a full turn of a rational quadratic circle, its middle weights rounded
to doubles, has one of a few roundings at each double knot. The proof
therefore allows a crease and a gap, and is tolerant where the proof inside a
cell is exact.

Each surface is taken as a *chart* of one, two or four clipped Bézier pieces
around a *corner*, :math:`c_S` and :math:`c_C`, a point of the knot line,
crossing or seam that all of a chart's pieces share; the pieces tile a box,
:math:`R` for :math:`S`. A piece beyond a seam is relabelled to continue the
chart, which is sound because the chart is first proved closed on the input
doubles: clamped knots and the same first and last lines of poles and
weights. Then, in interval arithmetic:

1. *Coordinates and containment*, as inside a cell: the hull of the pieces'
   enclosures of :math:`D_q` is regular, so by the mean value theorem along a
   segment, piece by piece, :math:`C` is a graph over its whole box; the
   projection of :math:`S` misses that of the box's outer edges; and
   :math:`S`'s corner projects into the box, by the Poincaré–Miranda theorem
   on the preconditioned projection. The height :math:`h` is then defined
   and continuous on :math:`R`, and smooth where :math:`s` and the point
   :math:`c'(s)` of :math:`C` below it stay in one piece each.
2. *A model of the height.* For :math:`s` in a piece :math:`i` of :math:`S`
   with :math:`c'(s)` in a piece :math:`k` of :math:`C`, the gradient of
   :math:`h` is :math:`\Phi(s, c') = (\nu \cdot \partial_u S, \nu \cdot
   \partial_v S)`. :math:`\Phi` and :math:`E = e \cdot (S - C)` are smooth on
   the product of the two pieces' boxes, a convex box with the corners
   :math:`(c_S, c_C)` in its closure, so by the mean value theorem there,
   with :math:`E = 0` at :math:`(s, c'(s))`,

   .. math::

      \nabla h(s) \in G + H (s - c_S), \qquad
      G = \Phi(c_S, c_C) - D_p^{\mathsf T} \nabla^2 g \, E(c_S, c_C),

   :math:`H` the Hessian's enclosure of the proof inside a cell. Both are
   enclosed on each pair of pieces from that pair's own jets (two pieces
   whose parameters run at different speeds have different Hessians) and the
   hull taken over the pairs. :math:`G` holds the residuals at the corners:
   rounding, a crease, a node a little off the line. :math:`h(c_S)` is
   enclosed the same way.
3. *A box given up.* Around :math:`c_S` a box :math:`D` is left unproved,
   but for one thing: the model bounds :math:`|h|` over it by half the pair
   tolerance, so the surfaces are within the tolerance of each other all
   over it. :math:`D` is the smallest of a ladder of boxes, from
   :math:`2^{-24}` to an eighth of the chart, on which the facts below hold;
   a gap :math:`g` between the surfaces needs one about
   :math:`\sqrt{g / \kappa}` wide, :math:`\kappa` the relative curvature.
4. *Nothing else outside it.* For every :math:`s` in :math:`R` outside
   :math:`D` and every gradient :math:`\gamma` that :math:`h` has there, one
   per pair of pieces meeting at :math:`s`,
   :math:`(s - c_S)^{\mathsf T} M J \gamma > 0`, with :math:`M` as inside a
   cell: in coordinates scaled to :math:`D` the quadratic part is at least
   :math:`\lambda |y|^2`, :math:`\lambda \ge \det / \operatorname{tr}` of the
   scaled symmetric part of :math:`M J H`, and the residual at most
   :math:`|w| |y|`, and :math:`\lambda > |w|` is proved. Zero is then outside
   the generalized gradient of :math:`h`, so its zero set is a Lipschitz
   curve through each of its points (Clarke's implicit function theorem),
   along which :math:`Q(s) = (s - c_S)^{\mathsf T} M (s - c_S)` is strictly
   monotone: no closed loop, no arc returning to its start.
5. *Four sectors.* Along two directions :math:`e` on which
   :math:`e^{\mathsf T} H e` is proved positive and negative, :math:`h` has no
   zero on the four rays from :math:`c_S` outside :math:`D`: its derivative
   along a ray is in :math:`e \cdot G + t\, e^{\mathsf T} H e`, of one sign
   from :math:`D` on, and :math:`h` has that sign where the ray leaves
   :math:`D`. The rays cut :math:`R` less :math:`D` into four sectors,
   :math:`h` changing sign across each.
6. *Counting.* :math:`h` has exactly four zeros on :math:`D`'s boundary,
   counted on the model (between two places where its sign is proved, across
   a stretch on which its derivative keeps one sign, one zero if the signs
   differ and none if they agree), and exactly four on :math:`R`'s, each
   isolated by Krawczyk's operator as a root of an outer edge of a piece of
   :math:`S` on the part of a piece of :math:`C` that the mean value theorem
   leaves it. Each sector's stretch of either boundary holds an odd number,
   so one each.

In each sector the zero set is therefore one arc, from :math:`D`'s boundary
to :math:`R`'s. The node is reported as the shared end of the four branches
through the four roots on :math:`R`, each on the pieces its root lies on,
with its pcurves in those pieces' parameters (the node's own on a seam
differ by the chart's period from one branch to the next). What the
intersection does over :math:`D` is not told apart from a crossing: a crease
or a gap within the tolerance is a node, and one beyond it is not (a crease
of slope :math:`2^{-7}` through a node, where two branches touch instead of
crossing, fails closed; one of :math:`2^{-39}` is a node).

The node is settled once. The first pair of patches whose own search finds
a candidate for it (Newton's method in doubles on the critical point's
system, a guess that proves nothing; a candidate within :math:`2^{-10}` of a
patch's side, or just beyond it, counts as on it) lays the charts across the
lines it lies on, sized by the Bézier patches and narrowed until the proof
holds, and records the product of the two charts' boxes as a settled region.
A region is recorded only where the search has found nothing yet: no arc of a
pair of patches sharing area with it, and no earlier region; otherwise a
narrower chart is tried. Every pair of patches met afterwards that shares
area with a region is cut along its sides, the parts inside dropped and the
rest searched. Both charts are taken in coordinates about the node, and the
frame's first axis along :math:`\partial_u C` there: the quotient rule's
enclosures widen with the coordinates' size, and a Jacobian's box in a frame
turned about the normal wraps it, which on the corpus's tilted cylinders
left regions so small that the search around them ran out of its budget.

Not covered, and failing closed: a node near a knot line but not within the
box given up around it, where the proof inside a cell has too little room
(with a knot line :math:`2^k` of a unit patch beside a node of two
biquadratics and a tolerance of :math:`10^{-6}`, :math:`k \le -20` and
:math:`k \ge -12` are answered and :math:`k = -14, -16` refused); a seam whose
two ends differ in the doubles; and every higher-order singularity.

*A transverse node on a cut of the requested domain, or on an end of a
domain that does not close* (``src/intersect/NodeOnCut.hpp``). No box the
proof inside a cell can use is centred on it, so :math:`S`'s cell is
*continued* past the cut: its Bézier net, polynomial or homogeneous, is the
same polynomial beyond the side (de Casteljau's algorithm at a parameter
outside :math:`[0, 1]`, in interval arithmetic), a surface the proof may use
though the result may not. The node is proved on the continued patch as
inside a cell, four half-branches ending at the four roots on the centred
box's edges, :math:`Q` strictly increasing along each. Then, for each cut
line through the centred box:

5. *The cut keeps clear.* On the cut, by Taylor's theorem about
   :math:`s^*`, :math:`h(s) \in h^* + (s - s^*)^{\mathsf T} H (s - s^*) / 2`
   for :math:`H` in the Hessian's enclosure; on every piece of the line this
   is proved to exclude zero, but within a window about the node whose reach
   in space is within the resolution and over which :math:`|h|` is within
   the tolerance.

A half-branch therefore crosses the cut only in the window, and once past
the window's largest :math:`Q` never returns: its far part lies on the side
of its end. The half-branches whose ends lie in the searched domain are the
intersection there; each is reported from the node, clamped onto the cut, to
its end, and the node, on the domain's boundary, may join fewer than four.

*Cuts of both surfaces through the node.* Where the proof above finds
nothing and :math:`C`'s cell lies on a cut side too, :math:`C`'s cell is
continued past its cut as :math:`S`'s is, and the node is proved on the
pair of continued cells. Fact 5 is needed for :math:`C`'s cut lines as
well, and they are straight in :math:`C`'s parameters, not in :math:`S`'s.
The node is therefore proved once more with the surfaces exchanged:
:math:`C`'s centred box as the small patch, and as its cover a patch of
:math:`S` about the node that holds :math:`S`'s small box. That proof's
height and Hessian are over :math:`C`'s box, and fact 5 on them says that
the common points with their foot on a cut line of :math:`C` lie within the
window of the node. Each half-branch of the first proof has its feet in
:math:`C`'s box and its points in :math:`S`'s small box, so it leaves
:math:`C`'s searched domain only within that window, and past it lies on
the side of its end's foot. The half-branches reported are those whose end
lies in :math:`S`'s searched domain and whose end's foot lies in
:math:`C`'s; the settled region is cut back to both domains, and the node
is clamped onto both cuts. A cut that is also a knot line changes nothing
here: inside a request that ends on the knot line only the Bézier piece on
its side is searched, and its continuation is the same polynomial
(``GenericSSICutNodeTests.cpp``, ``[both]``).

Not covered, and failing closed: a cut along a direction on which the
Hessian's form is not of one sign (a branch along the cut, as the saddle's
line :math:`x = 1/2` on the cut :math:`u = 1/2`), cuts of both surfaces
that leave no half-branch in both requests (the node alone, a contact on a
cut), and a window wider than the resolution allows.

A node on a cut that is also on a knot line or seam of either surface
(``src/intersect/CutSeamNode.hpp``) is settled on the charts of a node on a
knot line or seam, S's chart laid across its cut with S's own patch continued
past it as above. The proof on the charts holds as written: four arcs, one
per sector, outside a box D about the node within which the surfaces are
within the tolerance of each other. The cut through the corner is then proved
to keep the height off zero outside D, by the charts' model integrated along
the line from the corner, so no arc crosses the cut outside D. The arcs whose
ends lie in the searched domain are reported from the node, which lies on the
cut. On these charts C's is never continued: a node on cuts of both
surfaces is settled only by the proof above, where each cut is a requested
cut or a knot line that the request ends on.

The node is proved within the pair tolerance of both surfaces, not on them: a
gap within the tolerance (ADR-0050) is not told apart from a crossing, so two
branches passing that close are reported meeting there. The node is a
candidate for an arrangement event, never an event by itself (ADR-0054).

*A tangency along a curve*, of polynomial or rational surfaces: the surfaces
share a tangent plane all along a curve, a trough lying on a plane, a
cylinder on a plane, a torus on a plane along a circle. No pair of patches
across the curve is transverse at any size, and there is no isolated point of
common tangency, so neither proof above applies. The tangency is settled as a
*valley* of one surface's height over the other
(``src/intersect/TangentBranch.hpp``). With :math:`S` one surface and
:math:`C` the other, :math:`a` the parameter of :math:`S` across the curve
and :math:`b` the one along it, each step
:math:`[b_0, b_1]` is settled in a frame :math:`(e_1, e_2, n)` about
:math:`C`'s normal on two pairs of boxes: a wide one,
:math:`R = [a_0, a_1] \times [b_0, b_1]` of :math:`S` across the band the
step settles with a box of :math:`C` covering it, and a narrow one,
:math:`R' \subset R` close about the valley with a box of :math:`C` inside the
wide one's, where the Hessian's enclosure is tight enough for facts 4 and 5.
Either box may reach across knot lines of its surface (see *Across knot
lines* below). Five facts are proved in interval arithmetic:

1. *Coordinates and containment*, as for a node, on both pairs: :math:`C`'s
   box is a graph over the frame's plane and :math:`S` over the box lies over
   it, so the height :math:`h` is defined on :math:`R`, its zeros are the
   points the surfaces share there, and :math:`|h|` bounds how far a point
   of :math:`S` is from :math:`C`.
2. *Convexity across.* The Hessian of :math:`h` is enclosed over :math:`R`
   and :math:`h_{aa}` excludes zero: on every line :math:`b = \text{const}`
   :math:`h` is strictly convex or strictly concave on :math:`R`, and
   :math:`h_a` vanishes at most once.
3. *A root.* Krawczyk's operator isolates the point :math:`(a^\#, b_0)` with
   :math:`h_a = 0`, the solution of
   :math:`e_1 \cdot (S - C) = e_2 \cdot (S - C) = 0`,
   :math:`\partial_a S \cdot \mathbf{n}_C = 0` in
   :math:`(a, u_C, v_C)` (:math:`h_a = \nu \cdot \partial_a S` and
   :math:`\nu` is parallel to :math:`\mathbf{n}_C`).
4. *The valley spans the box.* By the mean value theorem,
   :math:`h_a(a, b) = h_{aa} (a - a^\#) + h_{ab} (b - b_0)` for entries in
   the Hessian's enclosure over :math:`R'`; this is proved of one sign on
   :math:`R'`'s side :math:`a = a_0'` and of the other on :math:`a = a_1'`,
   for every :math:`b`. Each line :math:`b = \text{const}` then holds exactly
   one zero of :math:`h_a` in :math:`R`, inside :math:`R'`: the valley :math:`a = \varphi(b)` runs from the edge
   :math:`b_0` to the edge :math:`b_1`, with
   :math:`\varphi(b) - a^\# \in -(h_{ab} / h_{aa})(b - b_0)`.
5. *Within the tolerance.* By Taylor's theorem about the root, where
   :math:`\nabla h = (0, h_b)`,
   :math:`h(\varphi(b), b) \in h + h_b\, d + \tfrac12 (h_{aa} \delta^2 + 2
   h_{ab} \delta d + h_{bb} d^2)` with :math:`d = b - b_0` and
   :math:`\delta = \varphi(b) - a^\#` enclosed by fact 4; this is proved
   within the pair tolerance.

On each line :math:`b = \text{const}`, :math:`h` therefore has at most two
zeros, one either side of the valley's point, and between a zero and that
point :math:`h` lies between zero and its value there. Every point the
surfaces share over the box is joined to the valley, across it, by points of
:math:`S` within the tolerance of :math:`C`: the valley is the tangential
branch of ADR-0029 section 6 and accounts for every intersection in the
product of the two boxes. Whether the surfaces touch, cross twice within the
tolerance or stay apart within it is not told apart (ADR-0050), so the
branch's side transition is ``Unresolved``. Within a gap :math:`g` the
surfaces' common points may lie up to :math:`\sqrt{2 g / h_{aa}}` across from
the valley.

*Across knot lines.* An answer may not depend on how a surface is
parametrised, so a box of either surface may reach across its knot lines
(``src/intersect/TangentPieces.hpp``). It is then tiled by *pieces*, the
Bézier patches of the searched domain clipped to it, and every enclosure the
facts use is the hull of the pieces' enclosures: the Jacobians and
:math:`C`'s normal for fact 1 and Krawczyk's operator, and, for the Hessian
of :math:`h`, the hull over every pair of a piece of :math:`S` and one of
:math:`C`, each from that pair's own jets. This is sound where the surface is
:math:`C^1` in its parameters across every knot line inside the box. Each
piece is smooth on its closed box and the surface is continuous across
(an inner knot is repeated at most the degree's times); where it is also
:math:`C^1`, a function of its point and first partials (:math:`e \cdot
(S - C)`, :math:`\partial_a S \cdot \mathbf{n}_C`, :math:`h_a`) is continuous
across the line and :math:`C^1` on either side. Along a segment of the box,
which crosses the axis-parallel knot lines finitely often, it is absolutely
continuous, and its change is the integral of its derivative, which lies in
the hull of the pieces' enclosures. The mean value inclusion
:math:`f(y) - f(x) \in J\,(y - x)`, Taylor's formula with the integral
remainder, Krawczyk's operator (which rests on that inclusion) and the
injectivity of :math:`C`'s projection therefore hold with the hulls, and
facts 1 to 5 hold as stated: :math:`h` is :math:`C^1` with a Lipschitz
gradient (:math:`S` is :math:`C^1`, and :math:`C`'s graph :math:`g` is by the
inverse function theorem), and its Hessian, where defined, lies in the hull.
The surface is :math:`C^1` across a knot repeated fewer times than the degree
(it is :math:`C^{p-m}` there); across one repeated the degree's times when
the derivative's two one-sided poles there,
:math:`(P_{r-1} - P_{r-2}) / (t_{r+p-1} - t_{r-1})` and
:math:`(P_r - P_{r-1}) / (t_{r+p} - t_r)` in homogeneous coordinates, are
proved equal on the doubles (every difference and product exact), as for a
plane given as a bilinear B-spline with knots inserted. Elsewhere, as at a
rational circle's double knot whose middle weights are rounded, or a seam, no
box reaches across the line: the surface is continuous there only within
roundings, and a crease's allowance (as for a node on a knot line) leaves no
room within the tolerance a tangency is held to all along. Inserting a knot
by Boehm's algorithm leaves the surface :math:`C^1` where it was, so it never
turns an answer into a refusal; inserting one the degree's times keeps it
answered where the inserted poles are exact.

The search tries the trace at a pair with no advance direction whose
:math:`S` cell holds a candidate (Newton's method in doubles: a valley point
within the tolerance, :math:`h_b` too small to part the surfaces over the
row; its foot anywhere on :math:`C`, since a pair whose cells meet the valley
only at a side, where a row or a knot line of :math:`C` ends, is settled only
by the region of the trace of its row), with either surface as :math:`S` and
either parameter across. The valley is walked back to the knot line
:math:`b_0` of the row of :math:`S`'s Bézier patches it lies in and followed
to the next one, :math:`b_1`, in boxes, each proved as above, across
:math:`S`'s knot lines in :math:`a` and :math:`C`'s in both directions
wherever the valley and its foot run, the step along :math:`b` halved where a
box is not proved and doubled where it is; all of them or none are kept.
Each box reaches across as far as the step is long, and at least as far as
the *band* where the surfaces part by eight tolerances
(:math:`\sqrt{16 \tau / |h_{aa}|}` by the relative curvature at the valley),
so that the pairs of patches left outside the region are proved apart. Where
the curvature leaves room the band is wider, up to where they part by
thirty-two tolerances, but no wider than a sixteenth of the radius
:math:`1 / |h_{aa}|`: the flanks just outside a band of eight tolerances are
so close that proving them apart takes many small pairs, while a band that is
a large part of the radius is not proved convex in one box. A step not
proved over the wider band is tried over the band of eight tolerances before
it is halved. The width is a choice of box, not part of what is proved. The
wide boxes' sides are widened outward to a dyadic grid of each searched
domain, so that consecutive regions share most of their sides. A side within a
quarter of a step short of the grid is moved a step further: on a line of
symmetry the sides fall exactly on it, and the last bit of a guess would
otherwise decide the region's width, and with it how much is left for the
search beside the valley. The guesses themselves are Newton's method in
doubles, on the patches' poles; they prove nothing. The boxes
become arcs, recorded where the search has found nothing yet, and settled
regions, which the search carves away as it does a node's, cutting the larger
patch of a pair first (as it splits): a long region of thin boxes would
otherwise slice the smaller into slivers, each met again with the whole of
the larger. An arc's ends lie on :math:`S`'s knot lines along :math:`b` or on
the boundary of the requested domain; the next row's trace finds the same
end from its side, since along the shared edge :math:`\partial_a S` is the
edge's own tangent, and the arcs join into one branch however many patches of
either surface it crosses. A trace that fails over a pair of Bézier patches
is not retried from another pair of their cells.

Each arc is marched on the valley's own system at :math:`b`, in the frame it
was proved in, its points on :math:`S`. The branch is ``Tangential`` and
certified within the larger of the pair tolerance and the resolution; past
the resolution, its bound's cause is ``TolerantCoincidence`` (ADR-0050).

Not covered, and failing closed: a curve of tangency that leaves
:math:`S`'s searched domain across :math:`a` or turns along a parameter line
of both surfaces (it is a graph over neither parameter of a row), or closes
up inside a row; that reaches the boundary of :math:`C`'s domain (as where
both surfaces' domains end together at the valley's ends); that crosses or
runs along a knot line or seam of either surface across which the surface is
not proved :math:`C^1`; that ends inside both surfaces; or whose surfaces part
by more than the tolerance along it (for a polynomial valley the proof of
fact 5 needs steps of about :math:`\sqrt{\tau}`; a tolerance of zero is never
admitted); surfaces tangent along curves of both kinds, across :math:`u` and
across :math:`v`, or with either surface as :math:`S`, since the first trace
fixes both for the search; and a tangential branch meeting a transverse one.

A closed quadratic strip can meet a bilinear patch along its seam ruling.
For this case the strip is linear in its second parameter, with equal
weights along each ruling, and both requested charts cover their full
domains. Project the control points onto a normal of the bilinear patch.
The patch lies in its projected control hull. All interior strip rows must
lie strictly beyond that hull. At either seam span let :math:`t` advance
from the seam to the interior. If the weighted signed heights of its three
rows are bounded below by :math:`-E,-E,H` with :math:`H>0`, any common
point satisfies :math:`t^2 H \le E`. The positive rational Bernstein
weights then bound its distance to the seam ruling at the same longitudinal
parameter. This bound must fit the pair tolerance. The two incident tangents
must point in opposite transverse directions, the bilinear chart must be
regular, and the reported line and both parameter curves must pass deviation
certification. This yields one tangential branch with unresolved side
transition. An inconclusive bound leaves the ordinary patch search in charge.

Arcs join at shared seeds into branches, every free end on a boundary of the
domains or at a node, where four branches end. Each transverse arc is marched by Newton's method on :math:`S_A = S_B` and
:math:`L \cdot S_A = s`, halving chords until they hold. A chord may stray 16
times the marcher's bound, since the samples carry a cubic, which strays far
less than its chords (ADR-0066). The samples are
interpolated by cubic B-splines in space and on both surfaces, on one
chord-length parameter and one knot vector: clamped and :math:`C^2` for an
open branch, its ends the end samples exactly, so that a node or a boundary
point is shared bit for bit by the branches that meet there; periodic and
:math:`C^2` across the closure for a loop that no seam cuts. A pcurve's poles
are clamped into the surface's domain, so the pcurve stays in it by the
convex hull property. The fit is a construction, not a proof: the three
curves are certified by ``CertifyDeviation`` against both surfaces over the
whole range (ADR-0009 section 4), within the resolution (a tangency along a
curve within its declared tolerance), and the samples are
tightened, fourfold each time and at most seven times, until they pass (``tests/intersect/GenericSSIFittedTests.cpp``
checks every branch against Newton projections onto both surfaces and onto
the intersection).

With a parallel ``Context`` both stages run on its pool (ADR-0007), and the
result is the serial search's, byte for byte, at every thread count. The
search runs serially until its stack holds 16 pending pairs. It then walks
each pending pair's subtree on its own, in parallel, with nothing found
before it. Such a walk may only prove pairs apart or transverse: a pair that
needs the node, seam, tangency or touch proofs reads what other pairs have
found, and is left to the serial search. The subtrees are then taken in the
serial order, top of the stack first. A walk that finished is taken as it
stands, provided no node or tangency region has been settled before it and
its visits fit the budget. Any other subtree is walked again, serially, on
what has been found. The chains are then marched, fitted and certified in
parallel, one per task, each on a serial ``Context``. Their branches are
taken in the chains' order, and the first failing chain in that order gives
the error (``tests/intersect/GenericSSIParallelTests.cpp`` compares the
serial scheduler with 1, 2, 8 and 32 threads, twice each, errors included).

Whatever cannot be settled fails: an isolated touch or a tangency along a
curve outside the cases above, a branch point not proved a transverse node (a
degenerate Hessian, as where three branches cross; a node on a knot line or
seam with a crease or a gap beyond the tolerance; a node whose gap the
tolerance does not admit), an overlap, and a search past its budget of
:math:`2^{14}` pairs, and :math:`2^{9}` more for each region a trace has
settled, return ``IntersectionFailed``, naming the patches, never
a partial or an unproved empty result (``src/intersect/GenericSSI.cpp``;
nodes in ``tests/intersect/GenericSSINodeTests.cpp``, tangencies along a
curve in ``tests/intersect/GenericSSITangentTests.cpp``, touches in
``tests/intersect/GenericSSITouchTests.cpp``).

A B-spline surface against a plane, cylinder, cone, sphere, torus or
ellipsoid, in either order, goes to the parametric-implicit trace of
*Elementary surfaces*. The B-spline is the carrier and the analytic surface
supplies the implicit equation. The trace's enclosures of :math:`S`,
:math:`S_u` and :math:`S_v` over a box of parameters come from the
B-spline's Bézier patches, which are enclosed by Boehm's knot insertion in
interval arithmetic and cut down to the box by de Casteljau's algorithm.
Rational patches go through the quotient rule. The enclosure is the hull
over every patch the box meets, so a box across a knot holds both one-sided
partials, and the mean-value form stays valid at a knot where the surface
is only :math:`C^0`. At a point, or along an edge of no width, the patches'
nets are evaluated at the enclosed parameters.

The search box is the requested box met with the B-spline's domain, and a
B-spline chart has no seam. Everything else is the trace's: proved
separation, proved transverse arcs, branches fitted and certified by
``CertifyDeviation`` against the B-spline and the analytic surface, and
``IntersectionFailed`` at a box that cannot be resolved (a tangency, a
singular point) or past its budget. It never returns an unproved empty
result (``src/intersect/ImplicitTrace.cpp``,
``tests/intersect/SplineAnalyticTests.cpp``).

Where the trace cannot resolve a box, the pair goes to the generic search
of two B-spline surfaces, which settles isolated touches and tangencies
along curves (``TouchPoint.hpp``, ``TangentBranch.hpp``). The analytic
surface enters it as rational Bézier patches of a chart of its own
(``src/intersect/AnalyticChart.hpp``). Each angle is cut into equal spans:
quarter turns for a full turn, and an odd number for less, so that a
latitude's equator lies inside a span. Over a span of angle
:math:`\Delta` the unit circle is the rational quadratic with middle
weight :math:`\cos(\Delta/2)`, exactly, at the angle :math:`t` with
:math:`\tan((t - t_m)/2) = \tan(\Delta/4)(2\sigma - 1)`. A length is
scaled to the chart parameter :math:`[0, 1]`. Its range is where the
surface can come within the tolerance of the B-spline's net, widened by a
margin. Every homogeneous pole is a sum of products of the frame's doubles
and the arcs' poles, enclosed in interval arithmetic, with :math:`\pi`,
the sines and the cosines enclosed. Each patch therefore holds the surface
as given at exactly its own parameters, and every proof of the search
holds for that surface. The chart is :math:`C^1` across the joins of its
spans, since :math:`dt/d\sigma` is the same at both ends of each span, so
no join is a crease. A full turn closes the chart.

Branches are marched on the chart's nominal B-spline. They are certified
against the analytic surface itself, with their pcurves taken to its
parameters vertex by vertex. A contact on the closed chart's seam, or
along a join, is searched again with the turn started five eighths of a
turn further on, then one eighth. A branch that then crosses the
surface's own seam inside the chart fails closed.

A touch at a pole of a sphere or an ellipsoid lies on the collapsed edge
of that chart, where no proof of the search applies. The sphere and the
ellipsoid are the image of the unit sphere under
:math:`q \mapsto O + xA\,X + yB\,Y + zC\,Z`, and any parametrisation of
the unit sphere gives the same surface under that map. When the request is
the whole surface and the searches above fail closed, the surface is
charted once more with the unit sphere's poles on its x axis,
:math:`(x, y, z) = (\sin v, \cos v\cos u, \cos v\sin u)`, from the same
enclosed frame vectors taken in the order :math:`(Y, Z, X)`. Its patches
hold exactly the surface the own chart's do, and the pole is a regular
point of it. This chart's parameters are not the surface's, so only
isolated touches are taken from it. A touch's parameters on the surface
are those of its point's radial projection, in doubles, and its bound
grows by the evaluated distance from the point to the surface's point at
those parameters. A branch found on this chart fails closed.

A plane tangent to a cone along a generator needed two changes to the
valley's trace (``TangentBranch.hpp``). A cone's circles bend away along
the generator in the tangent plane, so the image of a box of the cone's
parameters is not the parallelogram of its Jacobian; the cover's wide box
is now sized with the second partials' reach as well. Near the apex that
box spans a large angle, and the Hessian's enclosure over it as one piece
held zero; the convexity across the valley is then proved again over the
same box tiled four by four, as the hull of the Hessians over the tiles.
Both are guesses or tighter enclosures of the same quantity: what is
proved is unchanged. A tube along a torus's inner equator answers with
them too.

A tube tangent to a torus along a quarter of its outer equator was proved
along its whole valley, but its flanks then took more pairs to prove apart
than the search's budget. It answers since the band may be wider and the
budget grows with the regions a trace settles (below); all twenty fixtures
of ``tests/intersect/SplineAnalyticTangencyTests.cpp`` now answer.

**The budget after a trace.** Carving a trace's regions out of the pairs
around them cuts those pairs into many small ones, each of which is visited:
a valley of some two hundred and fifty regions took about a hundred thousand
visits at a band of eight tolerances, and thirty thousand at thirty-two,
against a budget of :math:`2^{14}`. The budget is therefore
:math:`2^{14} + 2^{9} R` visits, :math:`R` the number of regions settled so
far. A quadric that touches another along a line through its knot line takes the
most measured, about 450 visits a region; the valleys on rational cylinders
take 270 to 340. The budget bounds work only; what a
visit proves is unchanged, and the search still ends, a trace settling
finitely many regions.

Two rational surfaces tangent along a curve answer with this: a full-turn
rational cylinder and a patch of a sphere touching along an arc of the
equator inside one quarter of the cylinder
(``tests/intersect/GenericSSITangentSeamTests.cpp``). The same arc across one
of the cylinder's knot lines answers where the Cartesian one-sided
derivatives are proved equal, and across its seam as two arcs that meet
there, one on each side of the chart (see "Valley across the cover's seam" in
:doc:`/algorithms/ssi`). A line across which the surface is :math:`C^1` only
up to a rounding not proved smooth still fails closed: no box of the trace
may reach across it.

.. todo::

   The rest of the generic path (Bézier subdivision, interval and
   normal-cone pruning, marching) when Phase 2 builds it.

Related design decisions
------------------------




Generic SSI audit restriction
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Isolated extrema currently fail closed: proximity and a definite relative
second form alone do not exclude a surrounding crossing loop. Isolated-touch
output is disabled pending a proof of the zero set over the patch pair.
Initial patch-pair allocation is capped by the same budget as subdivision.
