.. SPDX-FileCopyrightText: 2026 Onur Tuncer and Stereon contributors
.. SPDX-License-Identifier: MPL-2.0
..
.. This Source Code Form is subject to the terms of the Mozilla Public
.. License, v. 2.0. If a copy of the MPL was not distributed with this
.. file, You can obtain one at https://mozilla.org/MPL/2.0/.

Data exchange
=============

STEP, STL, OBJ and glTF import and export, and the native file format with
its versioning rules. So far the native format stores geometry; shapes,
with their topology, history and attributes, follow with the topology
library (ADR-0012 places native shape persistence in v0.3).

.. todo::

   STEP, STL, OBJ and glTF import and export.

.. _howto-save-load-geometry:

Saving and loading geometry
---------------------------

``Stereon.Io`` saves curves, plane curves and surfaces of the built-in
types, together with the numerical policy they were built under, and reads
them back bit for bit:

.. code-block:: cpp

   import Stereon.Io;
   using namespace Stereon;

   GeometryArchive archive;
   archive.Policy = PolicyOf(context);           // the model's numerical policy
   archive.Curves.push_back(Curve(circle));
   archive.Surfaces.push_back(Surface(nurbs));

   if (const Result<void> saved = SaveGeometry("part.stn", archive); !saved) {
       // InvalidInput (cannot write, bad policy) or NotSupported (a user type);
       // an existing part.stn is left as it was
   }
   const Result<LoadedGeometry> loaded = LoadGeometry("part.stn");
   if (loaded) {
       // loaded->Archive.Policy is the stored policy, not this kernel's defaults;
       // loaded->Warnings lists the optional chunks the reader skipped.
   }

``SaveGeometry`` writes the archive to a file of its own beside the target,
``part.stn.partial-`` followed by random digits and created only if no file
of that name exists, flushes and closes it, checking each step, and only
then renames it over ``part.stn``. A failure at any step, including one the
stream reports only when its buffer reaches the disk, is returned as
``InvalidInput``, and leaves an existing file untouched; two saves racing
for one target each publish a whole archive, never the other's half-written
bytes. On Windows a rename onto a file that is being replaced at that
instant can be refused, so one of two racing saves may fail with "cannot
replace", reported like any other failure, while the other goes through.

``WriteGeometry`` and ``ReadGeometry`` do the same with bytes, and
``GeometryToJson`` gives a JSON view of an archive for debugging and diffs,
the ``stn-dump`` view of ADR-0012.

Layout
~~~~~~

The byte layout, its four chunks and what each format version added are
in :doc:`reference/native-file-format`.

Reading
~~~~~~~

The reader treats a file as data from outside the kernel (ADR-0006,
ADR-0016). Everything it reads is checked, and every failure is a
``ParseError`` that says where:

- the magic, and a format version this reader knows; a newer version is
  refused, never guessed at;
- each chunk's length against what is left, and its CRC-32: a damaged chunk
  is refused;
- every record's value through its type's checked factory (``MakeCircle``,
  ``MakeBSplineSurface`` and so on), so a negative radius or a bad knot
  vector in a file is caught exactly as it would be from any other source;
  a trimmed curve goes through ``MakeTrimmedCurve`` after its basis, once
  its range has been checked finite and non-empty;
- every element count against the bytes left, before anything is allocated,
  so a hostile count cannot exhaust memory.

Following ADR-0012, an unknown **required** chunk is refused, because a
model read without part of its geometry is not the model that was saved,
and an unknown **optional** chunk is skipped with a line in ``Warnings``. A
newer writer that adds required data therefore bumps the format version.

The numerical policy is part of the model's meaning (ADR-0028). The reader
returns the stored values, refuses a file that has none, and never
substitutes its own defaults: a model saved with a resolution of
:math:`2 \cdot 10^{-5}` mm loads with :math:`2 \cdot 10^{-5}` mm, whatever
the reading program's ``Context`` says. What to do when the two differ is
the caller's decision.

Compatibility
~~~~~~~~~~~~~

``tests/io/data/geometry-v1.stn`` holds one of every built-in type written
in format version 1, ``geometry-v2.stn`` the same with trimmed curves
added, among them an arc across a circle's seam, a reversed piece of a
B-spline and a trimmed curve of a trimmed curve, and ``geometry-v3.stn``
that with trimmed surfaces and sweeps added: a cylinder patch across its
seam, a reversed corner of a B-spline surface, an extrusion of a trimmed
profile, a revolution and a band of it, and ``geometry-v4.stn`` that with
an ellipsoid and a patch of one added. A test reads each and
requires the kernel to write the same bytes back, apart from the versions
in the header, so every later version keeps reading the files of every
earlier one exactly. When the format changes, the version goes up, a
migration reads the old one if it needs one, and the old files stay in the
repository unchanged: only the current version's file is generated, once,
when that version is new, never to make a test pass.

Limits
~~~~~~

- Only the built-in types and trimmed curves of them have records. Saving
  a user's curve or surface type, or a trimmed curve of one, fails with
  ``NotSupported``; a registration mechanism for user types
  belongs with the plug-in work of ADR-0003.
- Files are read whole into memory. The chunked layout allows streaming
  and optional zstd compression (ADR-0012); neither is implemented yet.
- Compilers without static reflection (Clang and MSVC so far) report
  ``NotSupported`` for every call.

Related design decisions
------------------------


