.. SPDX-FileCopyrightText: 2026 Onur Tuncer and Stereon contributors
.. SPDX-License-Identifier: MPL-2.0
..
.. This Source Code Form is subject to the terms of the Mozilla Public
.. License, v. 2.0. If a copy of the MPL was not distributed with this
.. file, You can obtain one at https://mozilla.org/MPL/2.0/.

Error codes
===========

Every operation that can fail returns ``Stereon::Result<T>``, an alias for
``std::expected<T, KernelError>``, and a ``KernelError`` carries one of these
``ErrorCode`` values (``Stereon.Core``). What an error carries besides its
code, and how to propagate one, is in :doc:`/errors`.

.. list-table::
   :header-rows: 1
   :widths: 24 76

   * - ``ErrorCode``
     - Meaning
   * - ``InvalidInput``
     - Input data failed validation: a non-finite coordinate, a knot vector
       out of order, a handle of another shape, a tolerance below the
       resolution.
   * - ``InvalidResult``
     - The result failed its validity post-check (ADR-0018). Within the
       kernel's supported domain this is a kernel bug.
   * - ``ToleranceExceeded``
     - A local tolerance would grow above the ceiling, or a fit cannot meet
       its budget (ADR-0001).
   * - ``IntersectionFailed``
     - An intersection could not be computed completely, for example a root
       that could not be isolated. It is never reported as an empty
       intersection (ADR-0029).
   * - ``CertificationFailed``
     - A deviation bound could not be certified (ADR-0009).
   * - ``DegenerateResult``
     - The result would be degenerate, such as a zero-length edge or a face
       of no area.
   * - ``NotSupported``
     - The input is valid but outside what the kernel handles: a user
       geometry type without the capabilities an algorithm needs, or a
       periodic curve beyond its domain.
   * - ``NotImplemented``
     - The case is planned but not yet implemented, such as an intersection
       pair without a handler. The message names it.
   * - ``ParseError``
     - A file or a stream is malformed (:doc:`/data_exchange`).
   * - ``Unresolved``
     - A question about an established state, such as whether a point lies
       inside a solid, could not be settled within the work limits
       (ADR-0029).

The numbers of the codes are part of the C ABI and never change; new codes
are appended (ADR-0020). The codes are numbered in the order of the table,
from 1 for ``InvalidInput`` to 10 for ``Unresolved``; 0 is left for success
(``src/core/Error.cppm``). Where the compiler has static reflection,
``ToString(code)`` gives the enumerator's name.
