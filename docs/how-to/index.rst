.. SPDX-FileCopyrightText: 2026 Onur Tuncer and Stereon contributors
.. SPDX-License-Identifier: MPL-2.0
..
.. This Source Code Form is subject to the terms of the Mozilla Public
.. License, v. 2.0. If a copy of the MPL was not distributed with this
.. file, You can obtain one at https://mozilla.org/MPL/2.0/.

Task index
==========

Every task this manual gives directions for, with the page or section that
has them. Pages under *How-to guides* in the contents are tasks from start to
end. The other entries are task sections that still sit inside an
Explanation chapter (ADR-0062); they link to the section itself.

Build and install
-----------------

- Build the kernel from source: :ref:`howto-first-build`
- Choose a build preset: :ref:`howto-choose-preset`
- Run the tests: :ref:`howto-run-tests`
- Run the source checks before a pull request: :ref:`howto-source-checks`
- Build the Python module, benchmarks, OpenCASCADE or the viewer:
  :ref:`howto-optional-components`, :ref:`howto-python-module`
- Use Stereon from another CMake project: :ref:`howto-use-from-project`
- Build this manual: :ref:`howto-build-manual`

Use the kernel
--------------

- Run the worked example programs: :doc:`/examples`
- Read an intersection result: :ref:`howto-read-intersection-outcomes`
- Propagate errors with ``STEREON_TRY``: :ref:`howto-propagate-errors`
- Build analytic geometry from outside data: :ref:`howto-analytic-checked-construction`
- Build a B-spline from outside data: :ref:`howto-nurbs-checked-construction`
- Grow a local tolerance, with its cause: :ref:`howto-grow-tolerance`
- Fit a curve to points within a deviation budget: :ref:`howto-fit-to-budget`
- Read an IGES conic arc into a trimmed curve: :ref:`howto-iges-conic`
- Make box, cylinder, sphere and ellipsoid solids: :ref:`howto-primitive-solids`
- Build a shape with ``ShapeBuilder``: :ref:`howto-build-shape`
- Edit a frozen shape: :ref:`howto-edit-shape`
- Walk the topology of a shape: :ref:`howto-read-shape`
- Save and load geometry in a ``.stn`` file: :ref:`howto-save-load-geometry`
- Sample a curve or a surface for display: :ref:`howto-sample-for-display`
- Differentiate a B-spline curve's points in its poles and weights:
  :ref:`howto-bspline-jvp`
- Evaluate with CppAD's active scalars: :ref:`howto-cppad`

Debug and verify
----------------

- Load the GDB and LLDB pretty-printers: :ref:`howto-debugger-printers`
- Dump an object for the debug viewer: :ref:`howto-dumps`
- Print a ``.stn`` file as JSON: :ref:`howto-stn-dump`
- Watch dumps in the debug viewer: :ref:`howto-debug-viewer`
- Run the metamorphic, OpenCASCADE, mutation and fuzz suites:
  :doc:`/how-to/run-verification`
- Reproduce the OpenCASCADE benchmark numbers: :doc:`/how-to/reproduce-benchmarks`
