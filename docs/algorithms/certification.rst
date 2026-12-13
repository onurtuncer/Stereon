.. SPDX-FileCopyrightText: 2026 Onur Tuncer and Stereon contributors
.. SPDX-License-Identifier: MPL-2.0
..
.. This Source Code Form is subject to the terms of the Mozilla Public
.. License, v. 2.0. If a copy of the MPL was not distributed with this
.. file, You can obtain one at https://mozilla.org/MPL/2.0/.

Deviation certification
=======================

An intersection branch carries a space curve and parameter curves on its two surfaces. Certification bounds the deviation between each surface composed with its parameter curve and the space curve over a parameter span. Knots delimit intervals of smoothness. Derivative enclosures and Taylor remainders cover the interior between samples; subdivision tightens a bound. A certificate justifies the reported curve's accuracy. Establishing that every branch was found requires a separate argument in the primal intersection solver.

In ``CertifyDeviation``, require a finite positive target, a bounded
parameter interval and spline domains covering the requested range.
Try a whole-span closed-form bound for the applicable plane and cylinder
cases. If that bound exceeds the target, interval bisection may tighten it
or produce a witness against the claim. A missing interval evaluator gives
``NotSupported``. This distinction matters when interpreting a failed
certification run.

Method references: :cite:p:`moore2009interval,snyder1992interval,piegl1997nurbs`.

Detailed treatment: :doc:`/intersection`.

Experimental analytic chart proof (RS-0002)
--------------------------------------------

The exact-rational reference in ``tools/analytic_oval_certificate.py``
computes the five coefficients of the squared norm of the stored chart
map. It bounds the residual from normalization and separately bounds the
difference between the stored chart coefficients and the original conic.
A strictly positive radial lower bound is required. Exact rational
arithmetic and integer square-root bounds make this a reference oracle,
not a production performance measurement. The mathematical map is
qualified separately from the rounded evaluator, seam lift, clipping
and spline materialization; none of these latter contracts is proved by
this prototype.

The native experimental detail implementation encloses the stored conic and chart products, proves coefficient mismatch and the normalization residual, then encloses angular coordinates by argument-reduced alternating series and the inverse-chart Jacobian. The clipping partition distinguishes proved inside, proved outside and unresolved intervals. It does not publish partial results as intersections.

Implementation notes
--------------------

.. algorithm-sources::
   src/surface/AnalyticOval.cpp
   src/surface/AnalyticOval.cppm
   tests/surface/AnalyticOvalTests.cpp
   tests/research/AnalyticOvalProbe.cpp
   tools/check_native_oval_certificate.py
   src/surface/Certify.cpp
   src/surface/Certify.cppm
   tools/analytic_oval_certificate.py
