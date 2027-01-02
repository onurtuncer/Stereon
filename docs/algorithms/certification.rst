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

Single-span rational pairs: the homogeneous Bernstein residual
--------------------------------------------------------------

Rational curves and pcurves in general take the quotient enclosure below
(`Rational B-spline curves: the quotient enclosure`_). For single-span rational curves and pcurves on an affine plane or a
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

Rational B-spline curves: the quotient enclosure
-----------------------------------------------

*Problem.* A curve or pcurve given as a rational B-spline (a NURBS curve)
of degree :math:`p`, knots :math:`u_j`, poles :math:`P_i` and weights
:math:`w_i`,

.. math::

   C(t) = \frac{A(t)}{w(t)}, \qquad
   A(t) = \sum_i N_{i,p}(t)\, w_i P_i, \qquad
   w(t) = \sum_i N_{i,p}(t)\, w_i ,

must supply ``Bisect`` with the same evidence a polynomial spline does:
enclosures of :math:`C^{(k)}` at a span's midpoint for :math:`k \le 3` and
over the span for :math:`k \le 4`, valid wherever the span lies inside one
knot span. The derivative-curve construction (The NURBS Book, eq. 3.8)
applies to :math:`A` and :math:`w`, which are polynomial splines, but not
to their quotient :cite:p:`piegl1997nurbs`.

*Algorithm (quotient enclosure, Leibniz recurrence in interval
arithmetic).* ``RationalEnclosureOf`` and ``RationalEnclosure::Jets`` in
``src/surface/Certify.cpp``:

1. Refuse (``NotSupported``, fail closed) unless every weight is finite and
   positive and there is one weight per pole.
2. Enclose the numerator poles :math:`w_i P_i` by outward-rounded products
   and build the polynomial-spline enclosure of :math:`A`
   (``PolynomialEnclosureOf``: derivative curves to order 4, pole hulls,
   mean-value narrowing, ``Eval``'s rounding margin). Do the same for
   :math:`w`, carried as the first coordinate of a plane spline of poles
   :math:`(w_i, 0)`. Record :math:`[w_{\min}, w_{\max}]`.
3. For a span with midpoint :math:`m`, take the jets of :math:`A` and
   :math:`w` at :math:`m` and over the span, and meet each enclosure of
   :math:`w` with :math:`[w_{\min}, w_{\max}]`.
4. Form every order of :math:`C` by Leibniz's rule on :math:`A = w C`
   (The NURBS Book, eq. 4.8; ``QuotientJet``):

   .. math::

      C^{(k)} = \frac{1}{w}\Bigl(A^{(k)} - \sum_{i=1}^{k}
      \binom{k}{i} w^{(i)} C^{(k-i)}\Bigr), \qquad k = 0, 1, \dots .

5. Within one knot span, narrow the enclosures over the span from order 3
   down to 0 by the mean-value form
   :math:`C^{(n)}(m) + C^{(n+1)}(\text{span})\,(t - m)`; then meet the
   position with the hull of the poles :math:`P_i` active over the span.

.. _fig-rational-enclosure:

.. figure:: /_static/tikz/rational-enclosure.png
   :width: 90%
   :alt: A flowchart: weights checked positive, numerator and denominator
         enclosed as polynomial splines, their jets per span divided by
         Leibniz's rule, then narrowed by mean-value forms and the convex
         hull, and handed to Bisect.

   The quotient enclosure of a rational B-spline, from its weights to the
   jets ``Bisect`` consumes; a weight not proved positive refuses.

*Proof sketch.* (i) Positivity: the B-spline basis functions are
non-negative and sum to 1 on the domain, so
:math:`w(t) \in [w_{\min}, w_{\max}]` for every :math:`t`; with every
weight positive the enclosure of :math:`w` met with that range has a
positive lower end, so each interval division in step 4 is defined and
bounded. (ii) Enclosure: for a fixed :math:`t` in the span, the exact
:math:`A^{(k)}(t)` and :math:`w^{(k)}(t)` lie in the enclosures of step 3,
since those are the polynomial-spline enclosures already proved for
``CertifyDeviation``. The recurrence of step 4 is an exact identity at
:math:`t` (differentiate :math:`A = wC` :math:`k` times), and interval
arithmetic is inclusion isotone, so evaluated on the enclosures it
returns an interval containing :math:`C^{(k)}(t)`
:cite:p:`moore2009interval,neumaier1990interval`. (iii) Smoothness: inside
one knot span :math:`A` and :math:`w` are polynomials and :math:`w > 0`, so
:math:`C` is analytic there; the mean-value form of step 5 and the Taylor
form with the fourth-order remainder that ``BoundsOver`` builds hold on
every span ``Bisect`` forms, since it cuts the range at every knot first.
(iv) Convex hull: with positive weights, :math:`C(t)` is a convex
combination of the poles active at :math:`t` with coefficients
:math:`N_{i,p}(t) w_i / w(t)`, the strong convex hull property
:cite:p:`piegl1997nurbs`. Each meet in step 5 is of two enclosures of the
same quantity, so it is an enclosure. Hence every jet is rigorous, and the
deviation bound of ``Bisect`` holds over the whole range as for polynomial
splines. A non-rational spline never enters this path, so its
certificates are unchanged bit for bit.

*Cost and behaviour.* Per span, two polynomial-spline jet evaluations
(:math:`O(p^2)` each for the derivative-curve values and hulls) and
:math:`O(K^2)` interval operations for the recurrence, :math:`K = 4`. The
quotient has the dependency effect of interval arithmetic: its width over
a span is roughly proportional to the span's width and to
:math:`w_{\max} / w_{\min}`, so a curve with widely spread weights needs
more bisection, never a weaker conclusion. The tests in
``tests/surface/CertifyTests.cpp`` take the tangent half-angle quarter
circle (weights 1, 1, 2, angle :math:`2\arctan t` in closed form) against a
cylinder's uniform turn, where the certificate must bracket the exact
chord :math:`10 \sin\bigl(\tfrac12 (2\arctan t^* - \tfrac{\pi}{2} t^*)\bigr)`,
:math:`t^* = \sqrt{4/\pi - 1}`, within 0.1 % and refute 0.1 % below it; the
same arc on three rigidly placed planes against its own rational pcurve
and on a rational quarter-cylinder patch; a rational pcurve shifted off
the arc, refuted at the tight target and bounded above the shift at the
loose one; and weights 0, -0.5 and NaN refused on either operand.

Assumptions on the input and on the math library
------------------------------------------------

*Finite geometry.* Every bound above is a maximum or a hull, and a maximum
formed by comparisons drops a NaN. So ``CertifyDeviation`` first asks that
every stored value of the curve, the surface and the pcurve be finite
(``Detail::HasFiniteData``) and answers ``InvalidInput`` otherwise, as ADR-0006
requires of data from outside. Before the check, a rational curve of NaN
poles was certified on a plane with the bound 0. ``Intersect`` and
``ClosestApproach`` ask the same. On finite input no interval operation forms a
NaN: a lower bound is never :math:`+\infty` nor an upper one
:math:`-\infty`, and zero times infinity is zero.

*The math library.* Sums, products, quotients and square roots rely only on
IEEE 754's correct rounding. The enclosures of sine and cosine widen the
library's value by two units in the last place each way, and those of sinh and
cosh by four, so they hold only where the library is at least that accurate,
which no standard promises. ``tests/surface/CertifyTests.cpp`` holds each
platform's library to it on values computed with ``mpmath`` at 2400 bits
(``tools/generate_trigonometry_reference.py``): about the multiples of
:math:`\pi/2`, where the relative error is largest, over random turns, and for
large arguments up to the hardest double for argument reduction.

*Repeated knots.* The Taylor form needs the derivatives up to the fourth over
each knot span. A knot of multiplicity :math:`m` leaves basis functions of
empty support in the derivative curves from order :math:`p + 1 - m` after the
first on. Such a function is active in no knot span, so its pole is immaterial
and set to zero; every other pole is computed as usual. A derivative curve that
still cannot be formed, up to the degree or the fourth order, refuses the
certificate. An absent curve once stood for a zero derivative: a polynomial
spline with a corner could be certified far below its deviation. Rational
splines with such knots are refused, as before.

*The surface's domain.* A B-spline surface has no point beyond its domain, so a
bound there would mean nothing. A B-spline pcurve whose poles lie in the domain
stays there by the convex hull property. Any other is enclosed piece by piece
until each piece lies within the domain widened by :math:`2^{-40}` of its width, which
covers the enclosures' own rounding for a pcurve along an edge; a pcurve that
does not is ``InvalidInput``. The charts of the analytic surfaces are defined at
every parameter and need no such check.

*The independent evaluator.* ``tests/surface/CertifyOracleTests.cpp`` evaluates
random curves, surfaces of every type and pcurves from their definitions, in
``long double`` and with no kernel code, and holds every certificate to the
deviation it samples: a fixed set of cases on every pull request, and 40 000
new ones in the weekly robustness run.

*Roots.* A radicand enclosed below zero throughout has no root. Its enclosure
is :math:`[0, \infty)`, which no certificate can rest on; the empty interval
would not do, since its upper end :math:`-\infty` is below every target.

B-spline surfaces: the Taylor form within a knot span
-----------------------------------------------------

*Problem.* On a B-spline surface the mean-value form alone bounds
:math:`f(t) = c(t) - S(p(t))`. Its excess shrinks with the square of a span,
so a fitted cubic took dozens of spans a piece. The Taylor form

.. math::

   \sum_{k \le 3} |f_k(m)|\, r^k + \sup |f_4|\, r^4, \qquad
   f_k = f^{(k)} / k!,

shrinks faster, but needs :math:`f` smooth over the span, and a B-spline
surface may have a crease or a jump in curvature across a knot line.

*Method (ADR-0066).*

1. Take the mean-value form first. It needs the point and first partials
   only, and settles a span it proves within the target.
2. Otherwise find the knot span that holds each end of the pcurve's enclosed
   box, along :math:`u` and along :math:`v`. If the two ends differ in either
   direction, keep the mean-value form.
3. Enclose the homogeneous partials :math:`A_{ij}` of :math:`A = wS` and
   :math:`w_{ij}` of the weight for :math:`i + j \le 4`, each from its own
   derivative net, narrowed by a mean-value form in the nets one order up.
   A net above the degree is zero.
4. Solve Leibniz's rule for the partials of :math:`S`, lowest order first:

   .. math::

      S_{ij} = \frac{1}{w} \Bigl( A_{ij} - \sum_{(a,b) \ne (0,0)}
      \binom{i}{a} \binom{j}{b}\, w_{ab}\, S_{i-a,\,j-b} \Bigr).

5. Compose them with the pcurve's series (Faà di Bruno's formula), as on the
   elementary surfaces, and take the smaller of the two bounds.

*Why it holds.* Inside one knot span :math:`A` and :math:`w` are polynomials,
and :math:`w > 0` is proved, so :math:`S` has derivatives of every order on
the box. Step 4 is an identity at each parameter, and interval arithmetic
evaluated on enclosures encloses it. The range is already cut at the curve's
and the pcurve's knots. If a knot difference is not proved positive, a net is
missing for a reason other than its degree, and the Taylor form is not used on
that surface at all.

*Cost and behaviour.* A pcurve that crosses a knot line is bisected towards
the crossing with the mean-value form, as before. One pass over the
``nurbs-cylinder-cylinder`` benchmark visits about one span a curve piece in
place of six.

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
