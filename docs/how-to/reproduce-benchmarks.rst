.. SPDX-FileCopyrightText: 2026 Onur Tuncer and Stereon contributors
.. SPDX-License-Identifier: MPL-2.0
..
.. This Source Code Form is subject to the terms of the Mozilla Public
.. License, v. 2.0. If a copy of the MPL was not distributed with this
.. file, You can obtain one at https://mozilla.org/MPL/2.0/.

Reproduce the OCCT benchmark numbers
====================================

These steps build the comparison harness against OpenCASCADE and run it, to
reproduce the ratios of :doc:`/performance`. How the comparison is made and
what a ratio claims are in that chapter, *Method* and *What is claimed*.

With OCCT installed by ``tools/occt/build_occt.sh``:

.. code-block:: console

   cmake -S . -B build/bench-occt -G Ninja -DCMAKE_BUILD_TYPE=Release \
         -DSTEREON_BUILD_BENCH=ON -DSTEREON_WITH_OCCT=ON \
         -DSTEREON_CONTRACT_SEMANTIC=ignore -DSTEREON_HOT_CONTRACTS=OFF \
         -DCMAKE_PREFIX_PATH=<occt install prefix>
   cmake --build build/bench-occt --target stereon_occt_bench
   build/bench-occt/bench/stereon_occt_bench --benchmark_repetitions=5 \
         --benchmark_report_aggregates_only=true

``--benchmark_filter=B1.6`` runs one group, ``--benchmark_filter=B0.2``
the dispatch rows, about a second per row. The ``length_mm`` counter of
the arc-length rows prints each library's result, so the accuracy check
travels with the timing.

The benchmark suite without OCCT is the ``bench`` preset
(:ref:`howto-optional-components`).
