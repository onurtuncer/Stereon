.. SPDX-FileCopyrightText: 2026 Onur Tuncer and Stereon contributors
.. SPDX-License-Identifier: MPL-2.0
..
.. This Source Code Form is subject to the terms of the Mozilla Public
.. License, v. 2.0. If a copy of the MPL was not distributed with this
.. file, You can obtain one at https://mozilla.org/MPL/2.0/.

Ring, split and merge operators
===============================

The Euler operators of the M5 milestone on ``ShapeBuilder``: KEMR and MEKR,
KFMRH and MFKRH, SEMV and JEKV, and ``MergeVertices``. The operators they
complete, and how an edit is composed from them, are in :doc:`/topology`,
*Euler operators*.

The remaining classical operators are exposed on ``ShapeBuilder``. They
change incidence and membership; callers retain responsibility for geometric
nesting and face classification. None infers that a loop is a hole from its
orientation. Use ``Transaction`` for compound edits and ``Commit`` to publish
with structural/geometric validation and tolerance policy checks.

.. list-table:: Entity-count changes (inverse operations negate these)
   :header-rows: 1

   * - Operation
     - Vertices
     - Edges
     - Coedges
     - Loops
     - Faces
   * - ``KillEdgeMakeRing`` (KEMR)
     - 0
     - -1
     - -2
     - +1
     - 0
   * - ``MakeFaceKillRingHole`` (MFKRH)
     - 0
     - 0
     - 0
     - 0
     - +1
   * - ``SplitEdgeMakeVertex`` (SEMV), radial valence k
     - +1
     - +1
     - +k
     - 0
     - 0

KEMR requires two opposite, nonadjacent uses in one loop and produces two
nonempty loops. MEKR bridges the ends of uses in two loops of the same face.
KFMRH moves a face's sole nonempty loop to a face with identical surface,
orientation and shell; MFKRH moves one loop of a multi-loop face to a new face.
When the face belongs to a shell, MFKRH first checks for a radial-edge path
between the moved and remaining loops through faces of that shell. It refuses
to disconnect the shell, before changing any records. Faces outside a shell
have no such connectivity constraint.
These are incidence operations: genus and connected-component interpretations
require a manifold, geometrically classified input and are not inferred for
arbitrary radial topology.

SEMV requires a strictly interior parameter on a nondegenerate edge. Its new
vertex must contain every incident trace at that parameter. It restricts the
shared curve and pcurve parameter ranges, preserves certified cache bounds by
restriction, and duplicates every radial use, including seam sides and
non-manifold uses. JEKV requires adjacent uses with matching pcurves and primary
sides, contiguous ranges of identical geometry, and a degree-two join vertex.
It retains a common cache with the larger bound, or drops differing caches.

``MergeVertices`` sorts unique candidates by slot index and clusters against
the first candidate's original position and tolerance. It never averages or
chains through a previous cluster member. A candidate joins a cluster when
its distance from the representative is within the pair tolerance, the sum
of their tolerances (ADR-0050), decided by an exact predicate, and within
the context ceiling. The representative's tolerance is the maximum of the
member tolerances, their distances from it rounded up, and the context
resolution. Growth is logged with the ``MergeVertices`` cause,
the context ceiling and growth policy are enforced, and every incident endpoint
trace is checked before redirecting edges. Unsupported exact-predicate domains
are explicit failures. The operation uses a candidate transaction, so failed
merges leave topology and event history unchanged (rollback still reserves any
allocated identities and advances the epoch as specified by ADR-0040).

``GetTopologyEvents`` and ``OperationResult.TopologyEvents`` expose low-level
created, deleted, modified, split and merged relations from the Euler edits.
Indices may refer to intermediate entities and are not snapshot handles. These
events survive successful transactions and disappear on rollback; the enclosing
Boolean operation still supplies final multi-input semantic history in M8.

Regression tests cover inverse pairs, invalid preconditions, seam and closed
edges, arbitrary radial valence, fixed merge representatives and event rollback.
Native GCC 16 debug/sanitizer qualification and benchmark measurements remain
required before closing the M5 milestone.
