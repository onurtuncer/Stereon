.. SPDX-FileCopyrightText: 2026 Onur Tuncer and Stereon contributors
.. SPDX-License-Identifier: MPL-2.0
..
.. This Source Code Form is subject to the terms of the Mozilla Public
.. License, v. 2.0. If a copy of the MPL was not distributed with this
.. file, You can obtain one at https://mozilla.org/MPL/2.0/.

.. _mainpage:

Stereon
=======

**A modern C++26 boundary-representation (B-rep) geometric modeling kernel.**

.. image:: ../assets/stereon_logo.png
   :alt: Stereon logo
   :width: 240px

.. note::

   Stereon is pre-alpha software at version 0.1.0, the v0.1 "Geometry"
   release; v0.2 "Intersections" is in progress. Its APIs change between
   minor versions until 1.0. :doc:`intro` says what exists today and how
   this manual is organised; chapters still being written are listed under
   *Open documentation tasks* below. The design decisions are recorded as
   ADRs in `docs/adr <https://github.com/onurtuncer/Stereon/tree/main/docs/adr>`_.

The manual follows the Diátaxis framework (ADR-0062). **Tutorials** teach
by doing, **How-to guides** give the steps of one task, **Reference** lists
the facts to look up, and **Explanation** says how the kernel works and why.
New to Stereon? Read :doc:`intro`, then start with the tutorials.

.. toctree::
   :maxdepth: 2
   :caption: Tutorials

   tutorials/index
   tutorials/first-build
   tutorials/first-solid
   tutorials/first-intersection

.. toctree::
   :maxdepth: 2
   :caption: How-to guides

   how-to/index
   building
   examples
   debugging
   how-to/run-verification
   how-to/reproduce-benchmarks

.. toctree::
   :maxdepth: 2
   :caption: Reference

   api
   algorithms/index
   python
   reference/build-configuration
   reference/error-codes
   reference/native-file-format
   reference/topology-operators
   references

.. toctree::
   :maxdepth: 2
   :caption: Explanation

   intro
   architecture
   tolerances
   predicates
   errors
   geometry
   analytic
   nurbs
   trimmed
   swept
   interchange
   fitting
   properties
   sensitivity
   topology
   intersection
   modeling
   imprinting
   meshing
   data_exchange
   testing
   performance

Planning
--------

The proposed capability baseline and its commit-pinned repository audit are
maintained in the `planning index
<https://github.com/onurtuncer/Stereon/tree/main/docs/planning>`_.
They describe the long-term coverage target and do not replace the ADRs.
The `roadmap and versioning plan
<https://github.com/onurtuncer/Stereon/blob/main/docs/planning/roadmap-and-versioning.md>`_
maps modelling milestones to product releases and separates native-format
and C ABI compatibility policies.

Open documentation tasks
------------------------

.. todolist::

* :ref:`genindex`
