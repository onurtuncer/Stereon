.. SPDX-FileCopyrightText: 2026 Onur Tuncer and Stereon contributors
.. SPDX-License-Identifier: MPL-2.0
..
.. This Source Code Form is subject to the terms of the Mozilla Public
.. License, v. 2.0. If a copy of the MPL was not distributed with this
.. file, You can obtain one at https://mozilla.org/MPL/2.0/.

Your first build
================

In this tutorial you build Stereon from source, run its example programs,
and run one of them yourself: a cubic B-spline curve that is evaluated,
differentiated and projected onto. At the end you will have a working build
in ``build/gcc16-release`` that the next tutorials use.

It takes about fifteen minutes, most of it the first compilation.

What you need
-------------

- **GCC 16** or newer. On Windows, work in an MSYS2 UCRT64 shell with the
  packages ``mingw-w64-ucrt-x86_64-gcc``, ``mingw-w64-ucrt-x86_64-cmake`` and
  ``mingw-w64-ucrt-x86_64-ninja``. On macOS, use GCC 16 from Homebrew, not
  Apple Clang.
- **CMake** 3.30 or newer, **Ninja** and **Git**.

Stereon uses C++26 features that only GCC 16 implements completely, so no
other compiler will do yet. The versions are listed in
:doc:`/reference/build-configuration`.

Get the source and configure
----------------------------

Clone the repository and configure the ``gcc16-release`` preset:

.. code-block:: bash

   git clone https://github.com/onurtuncer/Stereon.git
   cd Stereon
   cmake --preset gcc16-release

The first configuration downloads the dependencies at pinned versions, so
it needs a network connection. When it finishes, the build directory
``build/gcc16-release`` exists.

Build
-----

.. code-block:: bash

   cmake --build --preset gcc16-release

This builds the eleven libraries, the tests and the example programs. The
first build takes some ten minutes on a laptop; later builds only recompile
what changed.

Run the example programs
------------------------

Every example program checks its own result and fails when the check
fails. Run all eight through CTest:

.. code-block:: bash

   ctest --preset gcc16-release -R "^example: "

CTest reports eight tests passed, ``example: curves`` among them.

Run one yourself
----------------

Now run the curve example directly:

.. code-block:: bash

   build/gcc16-release/examples/stereon_example_curves

On Windows, run it from the MSYS2 UCRT64 shell, which has the GCC runtime
on its ``PATH``. It prints:

.. code-block:: text

   C(0.5)   = (1.468750, 1.687500, 0.281250)
   C'(0.5)  = (2.812500, 1.125000, 0.937500)
   C''(0.5) = (-0.750000, -7.500000, 0.750000)
   closest parameter t = 0.683134609377, distance 1.224028657
   (q - C(t)) . C'(t)  = 1.804e-16

The first three lines are the point, the first derivative and the second
derivative of the curve at :math:`t = 0.5`. The fourth is the closest point
of the curve to a point :math:`q`, found by projection. The last line is the
program's own check: at a closest point inside the curve, the line from the
curve to :math:`q` is perpendicular to the tangent, so this product is zero
up to rounding.

Here is the program you ran:

.. literalinclude:: ../../examples/curves.cpp
   :language: cpp
   :start-at: #include

Everything that can fail returns a ``Result``, which holds either the value
or a ``KernelError`` that says why not: the program checks each one before
it uses the value.

What you have done
------------------

You have built the kernel, run its example programs, and read the output of
one. Next, build a solid in :doc:`first-solid`.

Where to go from here:

- :doc:`/building` has the other build tasks: the debug preset, the full
  test suite, the source checks, and using Stereon from your own project.
- :doc:`/nurbs` explains B-spline curves, their derivatives and the global
  projection the program used.
- :doc:`/errors` explains ``Result`` and ``KernelError``.
