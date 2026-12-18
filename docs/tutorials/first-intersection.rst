.. SPDX-FileCopyrightText: 2026 Onur Tuncer and Stereon contributors
.. SPDX-License-Identifier: MPL-2.0
..
.. This Source Code Form is subject to the terms of the Mozilla Public
.. License, v. 2.0. If a copy of the MPL was not distributed with this
.. file, You can obtain one at https://mozilla.org/MPL/2.0/.

Your first intersection
=======================

In this tutorial you intersect a line with a sphere and a B-spline curve
with a plane, read every point where they meet, and check the answers by
hand. You will see what an intersection result holds and why an empty
result means something.

You need the build from :doc:`first-build`. The program is
``examples/intersection.cpp``, which CI builds and runs on every change.

Build and run it
----------------

.. code-block:: bash

   cmake --build --preset gcc16-release --target stereon_example_intersection
   build/gcc16-release/examples/stereon_example_intersection

It prints:

.. code-block:: text

   line x sphere: 2 point(s), 0 overlap(s)
     t = 1.200000000  (u, v) = (2.498092, 0.000000)  at (-0.800000, 0.600000, 0.000000)  crossing
     t = 2.800000000  (u, v) = (0.643501, 0.000000)  at (0.800000, 0.600000, 0.000000)  crossing
   arch x plane: 2 point(s), 0 overlap(s)
     t = 0.146446609  (u, v) = (0.292893, 0.000000)  at (0.292893, 0.000000, -0.000000)  crossing
     t = 0.853553391  (u, v) = (1.707107, 0.000000)  at (1.707107, 0.000000, -0.000000)  crossing

The rest of this tutorial goes through the program and checks these
numbers.

Make a line and a sphere
------------------------

.. literalinclude:: ../../examples/intersection.cpp
   :language: cpp
   :start-at: const Context ctx
   :end-before: if (!onSphere)
   :dedent: 4

A ``Line`` is an origin and a direction, and its point at parameter
:math:`t` is the origin plus :math:`t` times the direction: this one passes
through :math:`(-2, 0.6, 0)` along :math:`x`, at a height of 0.6 above the
centre of the sphere. A ``Sphere`` is a centre, a
radius and two axes that fix how its parameters :math:`(u, v)` run over it:
:math:`u` is the longitude, :math:`v` the latitude. This one is the unit
sphere about the origin.

``Intersect`` takes the two wrapped in the kernel's general ``Curve`` and
``Surface`` types, and the ``Context``. It searches the whole curve and the
whole surface.

Check the result
----------------

.. literalinclude:: ../../examples/intersection.cpp
   :language: cpp
   :start-at: if (!onSphere)
   :end-at: Print("line x sphere", *onSphere);
   :dedent: 4

Like every operation that can fail, ``Intersect`` returns a ``Result``.
An error says why there is no complete answer: invalid input, a pair
of types without a handler yet, or a meeting point that could not be
decided. A successful result is complete: every meeting point is in it. A
successful result with no points and no overlaps, which ``IsEmpty()``
reports, is a proof that the two do not meet, never a search that gave up.

Read the points
---------------

``Print`` walks the result:

.. literalinclude:: ../../examples/intersection.cpp
   :language: cpp
   :start-at: void Print
   :end-before: } // namespace

Each point carries its parameter ``Parameter`` on the curve, its parameters
``OnSurface`` on the surface, its ``Position`` in space, its ``Contact``,
whether the curve crosses the surface there or touches it, and ``Decided``,
whether that contact was decided exactly. A curve that lies in the surface
over a stretch gives an entry in ``Overlaps`` instead.

Now check the first two points by hand. The line is
:math:`(-2 + t,\ 0.6,\ 0)`, and it meets the unit sphere where
:math:`x^2 + 0.6^2 = 1`, that is at :math:`x = \mp 0.8`. Then
:math:`t = 2 \mp 0.8`: 1.2 and 2.8, the two parameters printed, and the
positions are :math:`(\mp 0.8, 0.6, 0)`. Both are crossings: the line goes
into the sphere at one and out at the other.

A B-spline against a plane
--------------------------

.. literalinclude:: ../../examples/intersection.cpp
   :language: cpp
   :start-at: // An arch
   :end-at: Print("arch x plane", *onPlane);
   :dedent: 4

``MakeBSplineCurve`` builds a B-spline curve from its degree, its knots and
its poles, and checks them: it returns an error for data it cannot
represent. This one is a quadratic arch whose height is
:math:`z(s) = -1 + 8s - 8s^2` for :math:`s` from 0 to 1. The plane is
:math:`z = 0`.

The arch meets the plane where :math:`8s^2 - 8s + 1 = 0`, at
:math:`s = \tfrac12 \mp \tfrac{\sqrt 2}{4}`, that is 0.146447 and
0.853553: the two parameters printed.

The program ends by checking that each intersection found two points, and
returns non-zero otherwise, so CI notices if it ever does not:

.. literalinclude:: ../../examples/intersection.cpp
   :language: cpp
   :start-at: return onSphere->Points.size()
   :end-at: ? 0 : 1;
   :dedent: 4

What you have done
------------------

You have intersected a curve with two surfaces, read where and how they
meet, and checked the answers against the closed forms. You have also seen
the rule every intersection follows: an error when the answer is not
complete, and a complete answer otherwise, in which an empty result proves
that nothing meets.

Where to go from here:

- :doc:`/examples` shows how to read curve–curve and surface–surface
  results as well (:ref:`howto-read-intersection-outcomes`).
- :doc:`/intersection` explains the algorithms behind each pair of curves
  and surfaces, and the guarantees of their results.
