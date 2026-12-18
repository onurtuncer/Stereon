.. SPDX-FileCopyrightText: 2026 Onur Tuncer and Stereon contributors
.. SPDX-License-Identifier: MPL-2.0
..
.. This Source Code Form is subject to the terms of the Mozilla Public
.. License, v. 2.0. If a copy of the MPL was not distributed with this
.. file, You can obtain one at https://mozilla.org/MPL/2.0/.

The native file format
======================

The byte layout of a ``.stn`` geometry archive, as ``SaveGeometry`` and
``WriteGeometry`` write it and ``LoadGeometry`` and ``ReadGeometry`` read it
(``Stereon.Io``, ADR-0012). How to save and load geometry, what the reader
checks and how old files stay readable are in :doc:`/data_exchange`.

Layout
------

Every value is little-endian, doubles as their IEEE 754 bit pattern, so the
same geometry gives the same bytes on every platform (ADR-0007).

.. list-table::
   :header-rows: 1
   :widths: 22 12 66

   * - Field
     - Bytes
     - Content
   * - Magic
     - 4
     - ``STN\x1A``
   * - Format version
     - 4
     - 1 for the layout described here
   * - Writer version
     - 6 + 2
     - The kernel version that wrote the file (three u16), two zero bytes
   * - Length unit
     - 4
     - 1 = millimetre (ADR-0001)
   * - Resolution
     - 8
     - The model's linear resolution, in that unit
   * - Reserved
     - 4
     - Zero
   * - Chunks
     - …
     - Each: a tag of four ASCII letters, flags (u32, bit 0 = required), the
       payload length (u64), the CRC-32 of the payload (u32), the payload

The format has four chunks, all required, each exactly once and in any
order. Every writer stores all four, empty or not, so the reader refuses
an archive that lacks one (a file cut after a complete chunk, whose
checksums are all intact) or repeats one (which would replace what the
first decoded), with a ``ParseError`` naming the chunk:

- ``POLI``, the rest of the numerical policy: the angular resolution, the
  tolerance ceiling and the frame allowance under which the geometry was
  accepted. The resolution must not exceed the tolerance ceiling, as in a
  ``Context``. The frame allowance must be this kernel's
  ``FrameAllowance``, the one its factories check frames against when they
  validate the geometry on write and on read; the writer refuses another
  with ``InvalidInput``, and the reader with ``NotSupported``, rather than
  claim to restore a policy it did not apply;
- ``CRVS``, ``PCRV`` and ``SRFS``: curves in space, curves in a surface's
  parameter plane, and surfaces. A payload is a record count (u64) and the
  records. A record is the type's name (a u16 length and its bytes, such as
  ``Circle`` or ``BSplineSurface``), the length of the value (u64) and the
  value as the reflection serialiser writes it: its members in declaration
  order, a ``std::vector`` as its element count and its elements
  (:doc:`/geometry`, *Serialisation*).

Records are named, not numbered, so adding a built-in type never changes
what an existing name means. A record of a type that came in a later
format version than the file states (a ``TrimmedCurve`` in a version-1
file, a sweep in a version-2 one) is refused with a ``ParseError``: no
writer of that version produced it.

Format versions
---------------

Format version 2 adds trimmed curves (:doc:`/trimmed`) to ``CRVS`` and
``PCRV``, named ``TrimmedCurve`` and ``TrimmedCurve2d``. The value of a
trimmed-curve record is its basis, written as a record of the same chunk
(name, length and value), followed by the trim: the range's ends and the
sense, ``Lower`` and ``Upper`` (f64) and ``Reversed`` (one byte), as the
reflection serialiser writes them. A basis may itself be a trimmed curve,
nested at most ``MaxTrimmedNesting`` (8) deep. The writer refuses deeper
nesting with ``NotSupported``, and the reader refuses it with
``ParseError``, so a hostile file cannot exhaust the stack by recursion.
The piece's NURBS form and projector are not stored: they are rebuilt from
the basis on load.

Format version 3 adds trimmed surfaces and the sweep wrappers
(:doc:`/trimmed`, :doc:`/swept`) to ``SRFS``. The value of a
``TrimmedSurface`` record is its basis as a record of the same chunk, then
the trim: ``LowerU``, ``UpperU``, ``LowerV`` and ``UpperV`` (f64) and
``Reversed`` (one byte). The value of an ``ExtrusionSurface`` record is
its profile as a record of the ``CRVS`` kind, so a trimmed profile is
stored as one, then ``Direction`` (three f64); a ``RevolutionSurface``
record is its profile likewise, then ``Origin`` and ``Axis`` (three f64
each, the axis as the surface keeps it, of unit length: the reader keeps it
as stored, since normalising it again could move it by an ulp, and refuses
one that is not of unit length). Bases and
profiles nest under the one bound of ``MaxTrimmedNesting``, trims and
sweeps counted together, and the exact patches and projectors are rebuilt
on load as for trimmed curves. Each version is the next without its new
records, so a version-1 or version-2 file needs no migration.

Format version 4 adds the ``Ellipsoid`` record (ADR-0048) to ``SRFS``:
``Center``, the semi-axes ``A``, ``B`` and ``C``, ``XAxis``, ``YAxis`` and
``RightHanded``, as the reflection serialiser writes them, checked on load
through ``MakeEllipsoid`` like every other record. An ellipsoid may be a
trimmed surface's basis. A version-3 file with an ``Ellipsoid`` record is
refused with ``ParseError``: no writer of version 3 stored one.
