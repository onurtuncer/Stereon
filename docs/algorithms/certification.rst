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

Rational B-spline curves and pcurves
------------------------------------

For a positive-weight rational curve C=N/W, enclose the polynomial
homogeneous numerator N and denominator W using the existing derivative
spline hulls. Intersect the denominator enclosure with the positive
weight hull (partition of unity). Compute the Cartesian derivatives
recursively from N^(n) = sum_k binom(n,k) W^(k) C^(n-k), through order
four. Retain the original knot breaks. If a required homogeneous
derivative spline cannot be formed, decline rather than treating the
missing derivative as zero. The polynomial trace is unchanged.

For single-span rational curves and pcurves on an affine plane or a
unit-square Bezier surface, the bounded-degree coefficient path
composes the original homogeneous surface with the pcurve. Evaluate
each tensor Bernstein basis using U^i (W-U)^(p-i) and its v counterpart,
including the binomial factors, without dividing by the pcurve weight.
The cross-multiplied residual N_c W_s - N_s W_c is a Bernstein polynomial.
Its maximum enclosed control norm divided by the strictly positive
lower bound of W_c W_s proves a whole-domain spatial deviation bound.
Every product is outward-rounded; unsupported layouts or inconclusive
bounds fall back to the rational derivative trace. A proved whole-domain
bound also holds on a requested subrange. The fast path is limited to
combined polynomial degree 40 and requires pcurve control points inside
the original unit surface chart. It does not change the intersection
topology proof or the requested tolerance.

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

The native entry points have distinct proof obligations:

* ``ProveAnalyticOval`` (data overload) rejects unsafe scales and
  encloses the supplied frame, conic coefficients and optional stored
  chart map before the Fourier residual and radial-positivity proof.
* ``ProveAnalyticOval`` (curve/surface overload) constructs the interval
  frame from the actual stored sphere or ellipsoid and the actual circle
  or ellipse; unsupported combinations return no proof.
* ``EncloseAnalyticOval`` encloses chart coordinates and the Jacobian
  on a bounded interval; the canonical chart refuses seam ambiguity,
  and the signed local chart requires strictly positive X throughout.
* ``EvaluateAnalyticOval`` selects finite binary64 representatives of
  pointwise coordinate and derivative intervals, not a uniform
  spatial-error certificate for a published pcurve.
* ``ClipAnalyticOval`` partitions the input range by interval tests
  and bisection; unproved spans remain explicitly unresolved at the
  width or work limit. Only a complete partition has no unresolved spans.

Production analytical candidate
-------------------------------

For a fitted circle side covering a complete canonical sphere or ellipsoid
chart, ``TryAnalyticParallel`` first attempts the normalized analytic oval
proof and a regular midpoint. ``CanonicalParallel`` constructs a unit-turn
``Line2d`` with a phase constrained by the existing seam piece. Both
endpoints must be in the canonical longitude interval. The actual stored
line is independently accepted by ``TryClosedFormDeviation`` at half the
context resolution; its certificate is reused only for that immutable
curve and subranges. The normalized-map bound alone cannot certify a line.
If any guard or coefficient proof refuses, the original certified spline
path runs. Trimmed charts, general nonlinear pcurves and pole crossings
are not newly supported by this fast path.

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
