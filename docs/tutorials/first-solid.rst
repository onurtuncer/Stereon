.. SPDX-FileCopyrightText: 2026 Onur Tuncer and Stereon contributors
.. SPDX-License-Identifier: MPL-2.0
..
.. This Source Code Form is subject to the terms of the Mozilla Public
.. License, v. 2.0. If a copy of the MPL was not distributed with this
.. file, You can obtain one at https://mozilla.org/MPL/2.0/.

Your first solid
================

In this tutorial you make two solids, a box and a cylinder, drill the box
by cutting the cylinder from it, and check the result. You will see how
every operation reports success or failure, what a shape is made of, and
how to tell that a result is valid.

You need the build from :doc:`first-build`. The program is
``examples/boolean.cpp``, which is built with the kernel and run by CI, so
what you read here is what it does.

Build and run it
----------------

.. code-block:: bash

   cmake --build --preset gcc16-release --target stereon_example_boolean
   build/gcc16-release/examples/stereon_example_boolean

It prints:

.. code-block:: text

   box: 6 faces, 12 edges, 8 vertices
   box - cylinder: 7 faces, 15 edges, 10 vertices
   valid at the Geometric level: true

The rest of this tutorial goes through the program step by step.

Import the kernel
-----------------

Each library of Stereon is a C++ module that re-exports the libraries below
it, so a program imports the highest one it uses. A Boolean needs
``Stereon.Boolean``:

.. literalinclude:: ../../examples/boolean.cpp
   :language: cpp
   :start-at: #include <cstdio>
   :end-at: using namespace Stereon;

Make two solids
---------------

Every operation takes a ``Context``, which carries the model's settings,
such as its resolution of :math:`10^{-5}` mm. ``Context::Default()`` gives
the default settings. Lengths are in millimetres.

.. literalinclude:: ../../examples/boolean.cpp
   :language: cpp
   :start-at: const Context ctx
   :end-before: const auto drilled
   :dedent: 4

``MakeBoxSolid`` makes a box from two opposite corners. ``MakeCylinderSolid``
makes a cylinder from the centre of its base, the direction of its axis, its
radius and its height: this one has radius 6 mm, stands at the centre of the
box and is 22 mm tall, so it starts 1 mm below the box and ends 1 mm above
it.

Neither call returns a shape directly. Each returns a ``Result``: either an
``OperationResult``, or a ``KernelError`` that says why the operation
failed, for example a radius that is not positive. The program tests both
results before it uses them, and prints the error's message otherwise. The
shape itself is the ``Shape`` member of the ``OperationResult``, beside the
operation's history and diagnostics.

Cut the cylinder from the box
-----------------------------

.. literalinclude:: ../../examples/boolean.cpp
   :language: cpp
   :start-at: const auto drilled
   :end-before: // The result passed
   :dedent: 4

``Boolean`` takes two shapes and one of ``BooleanOperation::Union``,
``Cut`` or ``Common``. ``Cut`` keeps the first solid without the second:
the box with a hole through it. Like the primitives, it returns a
``Result``.

``Describe`` prints how many faces, edges and vertices a shape has. A shape
counts its entities by kind:

.. literalinclude:: ../../examples/boolean.cpp
   :language: cpp
   :start-at: void Describe
   :end-before: } // namespace

Read the counts
---------------

The box has 6 faces, 12 edges and 8 vertices, as a box should. The drilled
box has 7 faces: the box's six and the wall of the hole. It has 15 edges:
the box's twelve, the two circles where the hole leaves the box, and the
hole's *seam*, the line where the cylindrical wall closes on itself. It has
10 vertices: the box's eight and one on each circle.

These counts obey the Euler–Poincaré formula for a solid with a hole
through it, which :doc:`/examples` works through.

Check the result
----------------

.. literalinclude:: ../../examples/boolean.cpp
   :language: cpp
   :start-at: // The result passed
   :end-at: return report.IsValid()
   :dedent: 4

A shape-producing operation checks its result before it returns it, at
the level its ``Context`` asks for, ``Geometric`` by default
(``Context::GetValidityLevel``). ``ValidateTopology`` runs the same checker
again on demand, as a caller may. At the ``Geometric`` level it checks, on a
structurally sound shape, that every edge and vertex lies on the geometry
it bounds within its tolerance. The program prints the
verdict and returns non-zero when the check fails, which is how CI catches
a regression.

What you have done
------------------

You have made two primitive solids, cut one from the other, and checked the
result, and you have seen the pattern every Stereon program follows: call an
operation, check its ``Result``, then use the value. Next, intersect a curve
with surfaces in :doc:`first-intersection`.

Where to go from here:

- :doc:`/modeling` explains the primitives and the Boolean pipeline, and
  :doc:`/imprinting` how two solids are cut against each other.
- :doc:`/topology` explains faces, edges, loops and vertices, and the
  validity checker.
- :doc:`/examples` has the Steinmetz solids: three cylinders combined in
  every way.
