.. SPDX-FileCopyrightText: 2026 Onur Tuncer and Stereon contributors
.. SPDX-License-Identifier: MPL-2.0
..
.. This Source Code Form is subject to the terms of the Mozilla Public
.. License, v. 2.0. If a copy of the MPL was not distributed with this
.. file, You can obtain one at https://mozilla.org/MPL/2.0/.

Build configuration
===================

The requirements, presets, cache options and dependencies of the CMake build.
The steps that use them are in :doc:`/building`.

Requirements
------------

Stereon is written in C++26 and compiled as C++20 modules. It relies on
static reflection and contracts, which, as of 2026, only GCC 16 implements
completely, so **GCC 16 is the reference compiler** (ADR-0016). CI builds
every change with GCC 16.2 on Linux, Windows and macOS; those jobs block a
merge. Clang and MSVC are not built in CI until they support the same
features.

.. list-table::
   :header-rows: 1
   :widths: 28 72

   * - Tool
     - Version and role
   * - GCC
     - 16 or newer, the only supported compiler. The CI reference is 16.2.0.
   * - CMake
     - 3.30 or newer, for C++20 module scanning.
   * - Ninja
     - The generator every preset uses; CMake builds modules only with
       Ninja here.
   * - Python
     - 3.11 or newer, optional: for the Python module, the source checks and
       this manual.
   * - Git
     - CMake fetches the dependencies from their repositories.

Presets
-------

A preset fixes the build type, how contracts are evaluated and which checks
are compiled in. Which one to use for what is in :doc:`/building`,
*Choosing a preset*.

.. list-table::
   :header-rows: 1
   :widths: 20 80

   * - Preset
     - Purpose
   * - ``gcc16-debug``
     - Development. Contracts enforced, checked handles on: every access to
       a topological entity is checked against its store and generation
       (ADR-0004, ADR-0016). Shape-producing operations also run the
       Geometric level of the validity checker.
   * - ``gcc16-release``
     - Optimised. Contracts at API boundaries are enforced; hot-path
       contracts are compiled out.
   * - ``gcc16-profile``
     - ``gcc16-release`` with symbols and Tracy instrumentation, for
       diagnostic timings (:doc:`/performance`, ``docs/profiling.md``).
   * - ``gcc16-observe``
     - The CI corpus run. Contract violations are logged instead of
       terminating, and the run fails afterwards (ADR-0016).
   * - ``gcc16-coverage``
     - ``gcc16-debug`` instrumented for gcov; CI posts the report on pull
       requests.
   * - ``gcc16-asan``
     - AddressSanitizer and UndefinedBehaviorSanitizer. Linux and macOS
       only. CI splits its tests over two jobs (``ctest -I 1,,2`` and
       ``-I 2,,2``); the check ``Linux GCC 16 (gcc16-asan)`` needs both.
   * - ``gcc16-tsan``
     - ThreadSanitizer, with hot-path contracts off. Linux and macOS only.
   * - ``gcc16-windows``
     - ``gcc16-release`` with the GCC runtime linked statically, so the
       binaries run outside the MSYS2 shell.
   * - ``bench``
     - The benchmark suite: release, contracts ignored so that timings
       measure the algorithms, no tests (:doc:`/performance`).
   * - ``clang-debug``, ``msvc-debug``
     - Local builds with other compilers, not run in CI.

Every preset except ``bench`` has a test preset of the same name, so
``ctest --preset <name>`` runs that build's tests.

Options
-------

The presets set these cache variables; any of them can be added to a
configure command, as in ``cmake --preset gcc16-debug -DSTEREON_BUILD_PYTHON=ON``.

.. list-table::
   :header-rows: 1
   :widths: 34 12 54

   * - Option
     - Default
     - Effect
   * - ``STEREON_BUILD_TESTS``
     - ``ON``
     - Unit, property and fuzz tests (Catch2, RapidCheck).
   * - ``STEREON_BUILD_BENCH``
     - ``OFF``
     - The benchmark suite (Google Benchmark).
   * - ``STEREON_BUILD_TOOLS``
     - ``ON``
     - The command-line tools, such as ``stn-dump`` (:doc:`/debugging`).
   * - ``STEREON_BUILD_VIEWER``
     - ``OFF``
     - The debug viewer ``stn-view`` (GLFW, OpenGL, Dear ImGui).
   * - ``STEREON_BUILD_PYTHON``
     - ``OFF``
     - The Python module ``stereon`` (nanobind; :doc:`/python`).
   * - ``STEREON_BUILD_DOCS``
     - ``OFF``
     - This manual and its API reference (Sphinx, Doxygen).
   * - ``STEREON_WITH_OCCT``
     - ``OFF``
     - Differential tests against a pinned OpenCASCADE (:doc:`/testing`).
   * - ``STEREON_WITH_CPPAD``
     - ``OFF``
     - Integration tests of the CppAD backend (ADR-0045; :doc:`/sensitivity`).
   * - ``STEREON_ENABLE_PROFILING``
     - ``OFF``
     - Private Tracy instrumentation (ADR-0043).
   * - ``STEREON_CONTRACT_SEMANTIC``
     - ``enforce``
     - How a contract is evaluated: ``ignore``, ``observe``, ``enforce`` or
       ``quick_enforce`` (:doc:`/errors`).
   * - ``STEREON_HOT_CONTRACTS``
     - ``ON``
     - Compile the hot-path contracts (``STEREON_HOT_PRE`` and friends).
   * - ``STEREON_CHECKED_HANDLES``
     - ``OFF``
     - Handles carry their store and generation, and every access is
       checked (ADR-0004).
   * - ``STEREON_SANITIZER``
     - empty
     - ``address`` or ``thread``.
   * - ``STEREON_COVERAGE``
     - ``OFF``
     - gcov instrumentation.
   * - ``STEREON_WARNINGS_AS_ERRORS``
     - ``OFF``
     - Treat warnings as errors, as CI does.

Every Stereon target compiles with ``-Wall -Wextra -Wpedantic -Wconversion
-Wsign-conversion -Wshadow -Wnull-dereference`` and more, and CI adds
``-Werror``. Third-party code never sees these flags.

Dependencies
------------

CMake fetches every dependency at a pinned version
(``cmake/StereonDependencies.cmake``); nothing needs to be installed first.
Only the first two are linked into the libraries.

.. list-table::
   :header-rows: 1
   :widths: 22 18 60

   * - Dependency
     - Version
     - Use
   * - stdexec
     - ``nvhpc-26.05``
     - ``std::execution``, until the standard library ships it (ADR-0007).
   * - xsimd
     - 14.3.0
     - ``std::simd``, until the standard library ships it.
   * - Catch2
     - 3.16.1
     - The test framework.
   * - RapidCheck
     - pinned commit
     - Property-based tests.
   * - Google Benchmark
     - 1.9.5
     - The benchmark suite.
   * - nanobind
     - 3.1.0
     - The Python module.
   * - CppAD
     - 20260000.0
     - The AD backend's integration tests only. It is EPL-2.0 and is never
       linked into a library (ADR-0045).
   * - Tracy
     - 0.12.2
     - Profiling, with ``STEREON_ENABLE_PROFILING``.
   * - GLFW, Dear ImGui
     - 3.4, 1.91.8
     - The debug viewer.
