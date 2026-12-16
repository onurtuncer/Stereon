.. SPDX-FileCopyrightText: 2026 Onur Tuncer and Stereon contributors
.. SPDX-License-Identifier: MPL-2.0
..
.. This Source Code Form is subject to the terms of the Mozilla Public
.. License, v. 2.0. If a copy of the MPL was not distributed with this
.. file, You can obtain one at https://mozilla.org/MPL/2.0/.

Surface–surface intersections and branch assembly
=================================================

Plane and elementary-pair handlers exploit closed forms or profile intersections. Skew cylinders are parameterised by angle on one cylinder; the quadratic in axial height has two sheets, which merge where the discriminant vanishes. A parametric–implicit pair traces the zero set of F(S(u,v)). Search the requested charts, including their seams, before joining arcs.

A ring torus has support height along a plane normal :math:`n`
given by :math:`R q + r\\sqrt{q^2+z^2}`, where
:math:`q=\\sqrt{(n\\cdot X)^2+(n\\cdot Y)^2}` and :math:`z=n\\cdot A`.
Since :math:`R>r`, the maximizing longitude and tube angle are unique
when :math:`q>0`. `TorusSupportGap` encloses the signed support gap
using the stored frame and outward interval arithmetic. The initial
`PlaneTorusSupport` path requires whole charts, a radially dominated
normal and an enclosure wholly inside both a rounding-sized band and
the existing geometric slack. The actual evaluated contact must also
agree with the plane within slack. Nonzero rounded gaps are declared
contacts, not exact nominal topology claims; wider cuts and gaps,
axial tangent circles, horn tori and trimmed inputs retain the existing
handlers. Inner-radius nodal sections are not covered.

For two spline surfaces, bound pairs of Bézier patches and prove separation or a transverse direction. If a branch advances monotonically along that direction it must reach the patch boundary. Isolate the boundary roots, connect compatible endpoints, march in three dimensions and certify the resulting space curve and pcurves. Nodes require their own local proof. An undecided patch pair can prevent publication of the whole result, because publishing only the discovered branches would lose completeness. The procedures below include the edge, node, seam and chart-specific arguments used in the implementation.

For a quadratic Bézier strip linear along its rulings, the two spans incident
on an interior double knot admit the same support bound as the two ends at
a closed seam. Measure row distances from the candidate ruling. On each
incident span the far row must separate strictly from the plane control
hull, and every other span must separate throughout. Check both one-sided
tangents and certify the returned pcurves in the original charts. This
test also applies when rounded rational weights prevent an exact derivative
match across the knot.

Method references: :cite:p:`hoffmann1989geometric,patrikalakis2002shape,krawczyk1969newton,snyder1992interval`.

Detailed treatment: :doc:`/intersection`.

Implementation notes
--------------------

.. algorithm-sources::
   src/intersect/Analytic.hpp
   src/intersect/Bernstein.hpp
   src/intersect/BezierPatch.hpp
   src/intersect/Capabilities.cppm
   src/intersect/CylinderCylinder.cpp
   src/intersect/CylinderCylinderSkew.cpp
   src/intersect/Dispatch.cpp
   src/intersect/Dispatch.cppm
   src/intersect/ElementaryPairs.cpp
   src/intersect/Exact.hpp
   src/intersect/GenericSSI.cpp
   src/intersect/Implicit.hpp
   src/intersect/ImplicitTrace.cpp
   src/intersect/Intersect.cppm
   src/intersect/OvalPcurve.hpp
   src/intersect/PlaneCone.cpp
   src/intersect/PlaneCylinder.cpp
   src/intersect/PlaneEllipsoid.cpp
   src/intersect/PlanePlane.cpp
   src/intersect/RuledSeam.hpp
   src/intersect/SeamNode.hpp
   src/intersect/SeamTouch.hpp
   src/intersect/TangentBranch.hpp
   src/intersect/TangentPieces.hpp
   src/intersect/NodeOnCut.hpp
   src/intersect/TouchPoint.hpp
