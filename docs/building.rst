.. SPDX-FileCopyrightText: 2026 Onur Tuncer and Stereon contributors
.. SPDX-License-Identifier: MPL-2.0
..
.. This Source Code Form is subject to the terms of the Mozilla Public
.. License, v. 2.0. If a copy of the MPL was not distributed with this
.. file, You can obtain one at https://mozilla.org/MPL/2.0/.

Building and installing
=======================

This chapter builds the kernel, its tests and its optional components from
source, and shows how to use the libraries from another project and how to
build this manual. The tables of requirements, presets, options and
dependencies are in :doc:`reference/build-configuration`.

Requirements
------------

GCC 16 or newer, CMake 3.30 or newer, Ninja and Git; Python 3.11 or newer for
the optional parts (:doc:`reference/build-configuration`, *Requirements*).

On **Windows**, build in an MSYS2 UCRT64 shell with the packages
``mingw-w64-ucrt-x86_64-gcc``, ``mingw-w64-ucrt-x86_64-cmake`` and
``mingw-w64-ucrt-x86_64-ninja``. On **macOS**, use GCC 16 from Homebrew, not
Apple Clang.

.. _howto-first-build:

The first build
---------------

A guided version of these steps, with what to expect at each, is the
tutorial :doc:`tutorials/first-build`.

.. code-block:: bash

   git clone https://github.com/onurtuncer/Stereon.git
   cd Stereon
   cmake --preset gcc16-release      # configure into build/gcc16-release
   cmake --build --preset gcc16-release
   ctest --preset gcc16-release

The first configuration fetches the dependencies, and the first build takes
some ten minutes on a laptop. Each preset configures into
``build/<preset>``, so several can live side by side.

.. _howto-choose-preset:

Choosing a preset
-----------------

For development use ``gcc16-debug``. Before opening a pull request, run
``gcc16-release`` as well: it compiles with the optimiser's warnings, such
as ``-Wnull-dereference``, which a debug build does not see. Any cache
option can be added to a configure command, as in
``cmake --preset gcc16-debug -DSTEREON_BUILD_PYTHON=ON``. Every preset and
option is listed in :doc:`reference/build-configuration`.

.. _howto-run-tests:

Running the tests
-----------------

``ctest --preset <name>`` runs every test of a build, about eight hundred.
Each library has its own test executable, ``build/<preset>/tests/stereon_<library>_tests``,
which takes Catch2's filters:

.. code-block:: bash

   build/gcc16-debug/tests/stereon_intersect_tests "[linearization]"
   build/gcc16-debug/tests/stereon_topo_tests "G03*"

Property tests run a hundred random cases each by default. ``RC_PARAMS``
changes that, and replays a failure from its seed:

.. code-block:: bash

   RC_PARAMS="max_success=1000 seed=3" build/gcc16-debug/tests/stereon_intersect_tests "[property]"

On Windows, running an executable directly from outside the MSYS2 shell
needs ``C:\msys64\ucrt64\bin`` on ``PATH`` for the GCC runtime; ``ctest``
handles this itself. :doc:`testing` describes what the suites test.

.. _howto-source-checks:

Source checks
-------------

CI runs these checks on every change; ``ctest`` runs the Python ones
whenever Python is installed. ``pip install -r tools/requirements.txt``
installs the pinned ``clang-format`` and ``lizard`` they use.

.. code-block:: bash

   git ls-files -z -- '*.cpp' '*.cppm' '*.hpp' '*.h' | xargs -0 clang-format --dry-run --Werror
   python tools/check_layering.py      # no library imports one above it
   python tools/check_epsilon.py       # no literal tolerances in topo, boolean, mesh
   python tools/check_literals.py      # named constants (ADR-0024)
   python tools/check_complexity.py    # function size and complexity (ADR-0022)
   python tools/check_capabilities.py  # every operation declares its derivatives (ADR-0021)

.. _howto-optional-components:

Optional components
-------------------

**Python.**
   Add ``-DSTEREON_BUILD_PYTHON=ON``. The module is built in the build
   tree, so it can be imported with ``import stereon`` once that directory
   is on ``PYTHONPATH`` (:doc:`python`).

**Benchmarks.**
   ``cmake --preset bench && cmake --build --preset bench`` builds
   ``build/bench/bench/stereon_bench``. Its ``--benchmark_filter`` selects
   rows, as in ``--benchmark_filter=B1.1``. The comparison against
   OpenCASCADE needs ``STEREON_WITH_OCCT`` as well (:doc:`performance`).

**OpenCASCADE.**
   ``tools/occt/build_occt.sh`` builds the pinned OpenCASCADE 8.0 that the
   differential tests and the reference benchmarks compare against.
   Configure with ``-DSTEREON_WITH_OCCT=ON -DCMAKE_PREFIX_PATH=<its install>``.

**The viewer and the tools.**
   ``stn-dump`` prints a native file, and ``stn-view`` displays one
   (:doc:`debugging`).

.. _howto-use-from-project:

Using Stereon from another project
----------------------------------

Stereon has no install rules or package configuration yet, and building it
from outside its own tree is not tested. A project builds it from source
alongside its own code, the way the kernel's own tests and tools consume it.
Each library is a CMake target ``stereon::<library>`` and a module
``Stereon.<Library>``, which re-exports the libraries below it.

.. code-block:: cmake

   include(FetchContent)
   FetchContent_Declare(stereon
       GIT_REPOSITORY https://github.com/onurtuncer/Stereon.git
       GIT_TAG        v0.1.0)
   set(STEREON_BUILD_TESTS OFF CACHE BOOL "" FORCE)
   FetchContent_MakeAvailable(stereon)

   add_executable(app main.cpp)
   # stereon_options carries the C++26 flags (-freflection, -fcontracts and
   # the contract semantic) the modules were compiled with; an importer must
   # match them.
   target_link_libraries(app PRIVATE stereon::surface stereon_options)
   stereon_anchor_contracts(app)

.. code-block:: cpp

   import Stereon.Surface;   // curves, surfaces and everything below them

The project needs GCC 16, CMake 3.30 and the Ninja generator.
``stereon_anchor_contracts`` works around a GCC 16.2 bug: a unit that
imports a Stereon module without parsing a contract of its own fails to link
the module's inline functions (``docs/toolchain/gcc16-feature-probe.md``).

.. _howto-build-manual:

Building this manual
--------------------

The manual is Sphinx with the Read the Docs theme. Its API reference comes
from Doxygen through Breathe, and its figures are TikZ.

.. code-block:: bash

   pip install -r docs/requirements.txt
   sphinx-build -b html docs build/html

That builds every chapter. The API pages stay empty unless Doxygen 1.17 runs
first, which ``cmake -DSTEREON_BUILD_DOCS=ON`` followed by the target
``Stereon_Docs`` does, or which ``STEREON_RUN_DOXYGEN=1`` asks ``conf.py`` to
do. The diagrams of :doc:`architecture` need Graphviz's ``dot``.

Each figure is a standalone LaTeX file ``docs/tikz/<name>.tex``, rendered to
``docs/_static/tikz/<name>.png`` with ``pdflatex`` and ``pdftoppm -r 200``:

.. code-block:: bash

   for tex in docs/tikz/*.tex; do
       name=$(basename "$tex" .tex)
       pdflatex -interaction=nonstopmode -halt-on-error -output-directory build/tikz "$tex"
       pdftoppm -r 200 -png -singlefile "build/tikz/$name.pdf" "docs/_static/tikz/$name"
   done

The documentation workflow does the same on every push to ``main`` and
publishes the result. Rendered figures are not committed.

Related design decisions
------------------------

- `ADR-0004: Topology storage and handles <https://github.com/onurtuncer/Stereon/blob/main/docs/adr/0004-topology-storage-and-handles.md>`_
- `ADR-0007: Threading and determinism <https://github.com/onurtuncer/Stereon/blob/main/docs/adr/0007-threading-and-determinism.md>`_
- `ADR-0016: C++26 adoption and contracts <https://github.com/onurtuncer/Stereon/blob/main/docs/adr/0016-cpp26-adoption-and-contracts.md>`_
- `ADR-0045: CppAD AD backend <https://github.com/onurtuncer/Stereon/blob/main/docs/adr/0045-cppad-ad-backend.md>`_
