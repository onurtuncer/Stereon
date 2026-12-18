.. SPDX-FileCopyrightText: 2026 Onur Tuncer and Stereon contributors
.. SPDX-License-Identifier: MPL-2.0
..
.. This Source Code Form is subject to the terms of the Mozilla Public
.. License, v. 2.0. If a copy of the MPL was not distributed with this
.. file, You can obtain one at https://mozilla.org/MPL/2.0/.

Run the verification suites
===========================

These steps run the kernel's independent checks on your machine. What each
suite checks, and why, is in :doc:`/testing`. The unit and property tests run
with ``ctest`` (:ref:`howto-run-tests`).

Check the metamorphic inventory
-------------------------------

From the repository root, check the inventory and the four relations for
each ordered handler pair, with the evidence references, dispositions and
historical sign-off:

.. code-block:: bash

   python tools/check_metamorphic.py --release --summary

The fault replays and the release qualification run in CI, in the
**Intersection metamorphic evidence** and **Intersection release evidence**
workflows.

Run the differential tests against OpenCASCADE
----------------------------------------------

Build the pinned OCCT once, configure a build with it on
``CMAKE_PREFIX_PATH``, then build and run ``stereon_occt_tests``:

.. code-block:: bash

   tools/occt/build_occt.sh "$HOME/occt"            # once; most of an hour
   cmake --preset gcc16-release -DSTEREON_WITH_OCCT=ON -DCMAKE_PREFIX_PATH="$HOME/occt"
   cmake --build --preset gcc16-release --target stereon_occt_tests
   ctest --preset gcc16-release -R "^occt: "

Run the mutation pilot
----------------------

Run every mutant of a catalogue, or only the ones named with ``--only``
(comma-separated mutant ids):

.. code-block:: bash

   python3 tools/mutate.py --catalogue tools/mutation/pilot.json
   python3 tools/mutate.py --catalogue tools/mutation/pilot.json --only PRED-SIGN

The harness works in a disposable worktree under ``build/mutation``
(``--work`` changes it) and writes ``report.json`` and ``report.md`` there.
It exits non-zero if the baseline fails or a critical mutant is not killed
with its declared diagnostic.

Run a fuzz target
-----------------

Each target is an executable ``stereon_fuzz_<name>``. Give it the number of
mutations, a seed and its seed corpus, a file or a directory:

.. code-block:: sh

   build/gcc16-asan/tests/stereon_fuzz_StnReadFuzz --runs 200000 --seed 20261020 tests/io/data

The same seed repeats the same run. ``--max-size`` bounds the size of a
mutated input. A contract violation fails the run and writes the input to
``fuzz-finding-<n>.bin`` in the working directory; run it in the
``gcc16-observe`` configuration to find every violation in one run.
