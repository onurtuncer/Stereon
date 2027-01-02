.. SPDX-FileCopyrightText: 2026 Onur Tuncer and Stereon contributors
.. SPDX-License-Identifier: MPL-2.0
..
.. This Source Code Form is subject to the terms of the Mozilla Public
.. License, v. 2.0. If a copy of the MPL was not distributed with this
.. file, You can obtain one at https://mozilla.org/MPL/2.0/.

Surface–surface intersections and branch assembly
==========================================

Plane and elementary-pair handlers exploit closed forms or profile intersections. Skew cylinders are parameterised by angle on one cylinder; the quadratic in axial height has two sheets, which merge where the discriminant vanishes. A parametric–implicit pair traces the zero set of F(S(u,v)). Search the requested charts, including their seams, before joining arcs.

For an oblique plane--cylinder section, write the plane normal in the
cylinder chart with radial coefficients :math:`n_x=n\cdot X` and
:math:`n_y=n\cdot Y`, and axial coefficient :math:`\gamma=n\cdot A`.
The ellipse phase is :math:`u_0=\operatorname{atan2}(n_y,n_x)`;
its lifted major direction is
:math:`\cos u_0 X+\sin u_0 Y+\lambda A`, where
:math:`\lambda=-\operatorname{hypot}(n_x,n_y)/\gamma`.
The minor direction is :math:`-\sin u_0 X+\cos u_0 Y`.
Compute the radial coefficients from the exact stored plane normal with
expansions, rounding only their estimates. This avoids normalizing the
cancellation residual :math:`n-(n\cdot A)A` when the section is nearly
circular; its direction can otherwise contain an order-one axial error.
The exact circle-versus-ellipse predicate, the requested angle chart and
the deviation certificate are unchanged. The regression in
`tests/intersect/PlaneCylinderTests.cpp` includes the shrunk #456 AD
counterexample, operand exchange, handedness and dyadic scaling, with
an independent generator--plane intersection oracle.

These rounded forms decide no miss. For an axis within rounding of the
plane, :math:`\gamma` is rounding alone and the ellipse's centre and major
radius, both of order :math:`1/\gamma`, say nothing about the requested
boxes. Where they would place the ellipse off a box, or a plane box cuts
it, the parametric--implicit trace answers instead: it excludes each
parameter box by an enclosure or certifies the arcs in it.

A plane within the pair tolerance of a cone's apex meets the cone within
:math:`d/s` of the apex, with :math:`d` its distance from the apex and
:math:`s` its least slope to a generator. `PlaneThroughApex` reports the
apex alone only where :math:`d/s` is within the tolerance. Where the plane
stays within the tolerance of its nearest generator over the requested
height, it reports a touch along that generator, which lies on the side
given by the sign of :math:`n\cdot A`. Otherwise it leaves the pair to the
later handlers.

The trace certifies an arc as a graph over one parameter. Along a ruling
that parameter may span less than doubles resolve, so the graph is taken
over the other one where the partials' sizes call for it, and a branch whose
samples still coincide is a point only if its enclosure is within the
tolerance; otherwise it is refused. `tests/intersect/AnalyticPairsOracleTests.cpp`
checks all pairs of analytic surfaces against an independent evaluator.

A ring torus has support height along a plane normal :math:`n`
given by :math:`R q + r\sqrt{q^2+z^2}`, where
:math:`q=\sqrt{(n\cdot X)^2+(n\cdot Y)^2}` and :math:`z=n\cdot A`.
Since :math:`R>r`, the maximizing longitude and tube angle are unique
when :math:`q>0`. `TorusSupportGap` encloses the signed support gap
using the stored frame and outward interval arithmetic. The initial
`PlaneTorusSupport` path requires whole charts, a radially dominated
normal and an enclosure wholly inside both a rounding-sized band and
the existing geometric slack. The actual evaluated contact must also
agree with the plane within slack. Nonzero rounded gaps are declared
contacts, not exact nominal topology claims; wider cuts and gaps,
axial tangent circles, horn tori and trimmed inputs retain the existing
handlers. The restricted exact inner-radius nodal section is handled below.

For the exact inner-radius plane section of a ring torus, RS-0003
factorizes the radial root into a signed half-angle expression. The four
pieces in `TorusNode.hpp` have no singular denominator at the node.
The initial handler requires exact signed Cartesian frames, positive stored
X radial direction, whole canonical charts and :math:`R-r\ge r>0`.
A dyadic cubic Hermite composite has a uniform fourth-derivative error
bound relative to the analytic space curve, plus interval-enclosed
rounding of its control poles. Control-polygon ordering proves strict
transverse progress and separates the two halves of each lobe.
The planar and torus pcurves use the same parameter and are independently
certified span by span against the actual stored 3D polynomial at the
unchanged model resolution. Interior knots have multiplicity three, so
each extracted cubic is exactly the corresponding polynomial of the
published composite; no global smoothness is assumed. The largest of
all span bounds is the published bound. The actual spline endpoints must form the four-edge graph
with one degree-four node and two distinct seam vertices. The complete
operation refuses if any proof fails. Rounded critical sections and
trimmed charts retain the previous solver.

For two spline surfaces, bound pairs of Bézier patches and prove separation or a transverse direction. If a branch advances monotonically along that direction it must reach the patch boundary. Isolate the boundary roots, connect compatible endpoints, march in three dimensions and certify the resulting space curve and pcurves. Nodes require their own local proof. An undecided patch pair can prevent publication of the whole result, because publishing only the discovered branches would lose completeness. The procedures below include the edge, node, seam and chart-specific arguments used in the implementation.

Turning-valley continuation (issue #384)
-----------------------------------------

A candidate chart-transition primitive uses a common affine section in the
source parameter plane, s(a) = s0 + a d. On the section, isolate the root of
the same three equations in (a, u_C, v_C): the two projected position
differences and S_d dot (C_u cross C_v). Its interval Jacobian uses
S_d = d_u S_u + d_v S_v and S_dd = d_u^2 S_uu + 2 d_u d_v S_uv +
d_v^2 S_vv. The section image is enclosed before evaluating a midpoint
on incident Bezier pieces. The ordinary coordinate sections are the
special cases d = (1,0) and d = (0,1).

Before joining endpoints, certify existence in a local section box.
Newton's candidate seeds a bounded sequence of boxes inside the original
narrow step domains. Enclose the Jacobian on each local box, including
incident pieces, and require strict inclusion of the unclipped Krawczyk
image and an outward-rounded contraction strictly below one. A narrowed
candidate from the older whole-step isolation may supply another seed,
but cannot by itself establish existence. Once inclusion has proved a
unique root, subsequent intersections with Krawczyk images retain that
root and tighten its enclosure. The original covered-graph and wide-band
convexity proofs are still required; the local root proof does not mark
any additional search cells settled.

For adjacent steps with identical graph frame and affine section, retain
both endpoint root enclosures and intersect their original section and
cover domains. Require both root enclosures to lie in the common box.
Form the unclipped Krawczyk image of this box; require strict inclusion
in its interior and an outward-rounded infinity-norm contraction bound
strictly below one. This proves existence and uniqueness in the same
stationary system, identifying both endpoints without a proximity
threshold. A failed common-frame interface rejects the step and the
existing bounded halving retries it, unless the following independent
uniqueness proof succeeds. Both endpoint roots have already been isolated
by their respective step certificates. For identical section equations,
take the convex hull of their root enclosures, including cover parameters,
and require it to lie inside the current wide tiled pair. Enclose the
Jacobian on the entire hull using the incident pieces, and prove the
outward-rounded infinity norm of I - Y J strictly below one. If two roots
were distinct, the mean-value identity along their connecting segment
would contradict that contraction. This proves identity without requiring
another existence proof in the intersection of the original step domains.
It does not apply to different frames or different stationary equations.

For a change of graph frame along the same coordinate section, the two
stationary equations need not have identical roots. Take the hull of
their root enclosures in section and cover parameters, contained in both
wide settled domains (the narrow isolation domains need not overlap). Enclose the source and cover images on that hull using
the incident pieces. The Cartesian product of these parameter intervals
is convex; if its entire spatial gap is at most the pair tolerance,
every straight parameter-space connection between the endpoint
representatives stays within tolerance. Both image diameters must also
be at most the existing spatial join threshold before replacing an
endpoint in the arc assembler. This is a certified tolerant connection,
not equality of stationary roots. No additional search cells are marked
settled by the corridor. Failure causes bounded step halving or refusal.
The first bounded direction-switch fallback tries two full-domain legs
on the same source surface, with opposite coordinate directions and
an interior dyadic cut on the first leg (midpoint, then three-eighths or five-eighths). Each leg uses the existing
step certificates. The second leg is guessed with a small dyadic overlap measured from the
appropriate extremum of the first certified endpoint enclosure, with
bounded alternative offsets if the first guess fails.
Both root enclosures must lie in the other leg's settled wide region.
Outside the innermost second-leg arc, the narrow strip or monotonicity
and endpoint enclosures must place every arc beyond the first cut.
On the innermost arc the interval implicit derivative bounds how far
it may advance while still on the first side: if the outward derivative
is at least m > 0, the advance is at most max(0, signed(cut-a0))/m.
The spatial image of that possible overlap, together with the endpoint
corridor, must fit within the existing join threshold. The whole
endpoint corridor must meet the pair tolerance. This permits a
resolution-sized connection between different stationary equations,
not an assertion of exact equality. The graph assembler retains the
two numerical endpoint representatives and the ordinary global search
must settle all remaining cells. The bounded fallback refuses trimmed
domains, multiple switches and operand changes; it is a candidate
implementation awaiting native RED/GREEN qualification.

The two legs' settled regions leave a corner between them. With the first
leg along :math:`b \le b_1` and the second along :math:`a \le a_2`, the
cells with :math:`a > a_2` and :math:`b > b_1` next to the switch lie in
neither leg's boxes. The valley does not enter that corner beyond the
certified overlap, but the surfaces there are within the pair tolerance of
each other out to the width of the tolerance band, so the search can
neither exclude those cells nor find a transverse crossing in them, and it
refused the pair at the resolution floor. The first leg's trace is
therefore proved on past its cut, over a further 1/32 of the source domain,
by the same step certificate, each step passing the interface check with
the one before it, the step across the cut included. Those steps are
recorded as settled regions without arcs. Each such box holds exactly one
valley curve, the graph the step certificate proves, which continues the
first leg through the certified switch; the second leg's arcs are that
curve, so nothing in the box is unaccounted for and nothing is reported
twice. The 1/32 is a guess at how far the band reaches. If it is too
short, cells beyond it stay unsettled and the search still refuses; if the
further stretch cannot be proved, the leg is used without it, as before.

The widths the corridors compare with the join threshold are bounded by
the smaller of two quantities: the diameter of the interval enclosure of
the points, and :math:`\sup |P_u| \, w_u + \sup |P_v| \, w_v` over the
parameter box of widths :math:`w_u, w_v` (the mean value theorem along the
segment joining two parameter points; the surface is continuous and smooth
on each piece, so the bound holds across joins). The enclosure of the
points over a small box of a large piece is as wide as the rounding of the
piece's coordinates, which grows with the surface's distance from the
origin, so the first bound alone made the switch depend on a translation
of both operands (MR-03). The second does not. Neither threshold changed.

A unique root of this system alone is not a chart-transition certificate.
Both incident traces must use a common graph frame and cross the same
section exactly once, with certified cover projection, transverse
convexity, height bounds and branch identity. The search must retain every
unsettled cell and publish no overlapping duplicate arcs. For a nonzero
tolerance, distinct coordinate-stationarity curves cannot be declared
identical just because their spatial samples are close. The affine-section
primitive does not yet change the continuation direction, admit new seam
layouts or alter the existing fail-closed exclusions.

When the parametric–implicit trace of a spline against an analytic surface refuses at a tangency, the analytic surface is written as an interval rational Bézier chart and handed to the same search. Angular directions use exact rational quadratic arcs and lengths are normalised to the unit interval over the spline's box. The search marches against a nominal chart, but every published branch and touch is certified against the true analytic surface. Pcurves are mapped back to analytic parameters, and a piece that straddles the analytic seam refuses. Closed charts are retried from two other starting angles before the pair fails closed.

For a quadratic Bézier strip linear along its rulings, the two spans incident
on an interior double knot admit the same support bound as the two ends at
a closed seam. Measure row distances from the candidate ruling. On each
incident span the far row must separate strictly from the plane control
hull, and every other span must separate throughout. Check both one-sided
tangents and certify the returned pcurves in the original charts. This
test also applies when rounded rational weights prevent an exact derivative
match across the knot.

For a single polynomial quadratic–quartic Bezier patch against an
exact affine cover, `DegenerateTouch.hpp` implements the first restricted
Lyapunov–Schmidt reduction. The signed support determinant must have the
exact tensor Bernstein coefficients of
:math:`a(1-2u)^2+b(1-2v)^4` (or the transposed form), with nonzero
coefficients of the same sign. The transverse stationary equation has the
unique solution at the midpoint; the reduced quartic has one zero.
Expansion arithmetic proves the coefficient identities over the entire
chart, and outward interval arithmetic certifies the actual midpoint and
affine-cover witness. Both operand orders are supported. The separate `ReducedTouch.hpp` path recovers a common exact global
quadratic-in-x, quartic-in-y height polynomial from all Bezier pieces,
including exact midpoint knot refinements and refined degree-one affine
covers. In centered coordinates write
:math:`h=A(y)x^2+B(y)x+C(y)`. Outward Bernstein sign bounds establish
:math:`A>0` and :math:`2A\pm B>0` throughout the chart; hence the
unique stationary graph is :math:`x=-B/(2A)` and is interior.
Exact convolution verifies that the reduced numerator
:math:`4AC-B^2=y^4G(y)` has four vanishing Taylor coefficients.
A subdivided Bernstein hull proves :math:`G>0` globally. This exact
factorization has no omitted Taylor remainder. The root parameter and
all incident patch evaluations are interval-enclosed before publication.
The transverse quadratic may vary with y and contain mixed terms;
nonquadratic transverse equations, non-midpoint knots, rounded
identities, rational charts, other degrees and trims remain unqualified.
No tolerance or acceptance criteria change.

For a rank-zero quartic minimum, no nonsingular Hessian block exists.
`QuarticTouch.hpp` instead requires a global biquartic polynomial height
whose coefficients below total degree four vanish exactly. The two
real blow-up charts :math:`(x,y)=(r,rt),(rt,r)` cover the centered
unit square. In each chart the exact polynomial factorization is
:math:`h=r^4Q(r,t)`. The quotient includes every higher-order term
(up to total degree eight); there is no discarded Taylor remainder.
Exact tensor Bernstein conversion and bounded midpoint subdivision
prove strict positivity of both quotients by outward interval hulls.
Thus the original height vanishes only at the chart centre. The same
global reconstruction and affine-cover witness certificate used for
rank-one contacts admits exact midpoint refinements of either operand.
Sign-changing or merely semidefinite quartics, noncentral zeros,
rational or trimmed charts and general nonpolynomial heights are
not qualified by this path.

An ordinary triple node has three distinct tangent directions and six
incident half-branches. The restricted `TripleNode.hpp` handler proves
the original biquadratic vector chart is exactly
:math:`P+Ux+Vy+Wxy(x\pm y)` in centered parameters. The affine
part lies in an exactly affine cover and is injective, and the cubic
vector has nonzero normal component. The factored support determinant
therefore has precisely three lines of zeros on the whole domain.
Their images are affine; each half-line shares the same stored node
and ends at a distinct resolved boundary point. The exact affine
inverse encloses all endpoints strictly within the cover, so all six
segments lie in both charts. Interval endpoint residuals bound the
entire 3D curve and its two degree-one pcurves by convexity, with a
common knot vector. No branch is published unless all six certify.
Exact midpoint refinements on either operand are admitted only if
all stored pieces reconstruct the same polynomial. Other cubic
directions, curved branches, other charts and trims are not qualified.

Closed source valley (issue #384)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

A full period of the source chart may close against a nonperiodic cover.
The searched interval must equal the full source interval in the direction
of travel. The seam rows must agree and the seam must pass the exact
smoothness check. Geometric closure alone is insufficient.

At the closing section, express the last root enclosure in the first
section's coordinates. Prove a corridor joining the two root enclosures
and check the spatial join before recording any arc. Retain both true
parameter representatives. The ordinary search still has to settle the
complement of the certified band.

For a regression with an independent oracle, take an annulus of radius
:math:`1+v` and height :math:`(v-1/2)^2` against the plane of height zero.
The intersection is one circle of radius 1.5. Reversing the periodic
parameter, inserting a knot or rigidly moving the pair preserves the
cycle. Check both pcurves, endpoint incidence and angular travel.

Valley across the cover's seam (issue #384)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

A tangential valley can leave one end of a closed covering chart and enter at
the other. When the ordinary trace refuses, and the cover is searched whole and
closed smoothly in exactly one direction, lay a second copy of its patches one
period away, on the side of the seam nearer the starting foot. Only labels
change: patch bounds and crease knots must translate exactly in binary64, and
the pole nets are reused. The valley's step and interface certificates then run
unchanged on the wrapped chart.

The wrapped cover coordinate :math:`q` along the valley
:math:`a=\varphi(b)` has the enclosed slope

.. math::

   q'(b) = \left[(D C)^{-1} D S\,(\varphi'(b), 1)^T\right]_q ,

both Jacobians projected on the step's frame. If it excludes zero, a step whose
ends lie strictly on opposite sides of the seam crosses it once, and one whose
ends share a side does not cross it. A Krawczyk iteration isolates the crossing
with :math:`q` held at the seam and the remaining three parameters unknown; the
isolated box must also pass the tolerance corridor. The arc is split there, and
each part is returned in the original chart's parameters, so the shared space
point has one pcurve end on each side of the seam. Settled regions are mapped
back by exact translation.

Exactly one crossing is admitted. An end whose enclosure holds the seam, a
slope that may vanish, a second crossing or an inexact translation refuses the
whole trace before anything is recorded. Closed source surfaces and seams that
are :math:`C^1` only up to a rounding not certified as smooth are not covered.

Small closed loop near an extremum (issue #155)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

A surface that rises little more than the tolerance above a cover meets it in a
small regular loop, which the tolerant contact proofs can neither separate nor
settle as a point. For one curved Bézier patch :math:`S` against one bilinear
patch :math:`C`, a global proof comes first:

1. Outside a central rectangle :math:`R` of :math:`S`, Bernstein cells lie
   below all of :math:`C` along a fixed axis by more than the tolerance.
2. Over :math:`R` both projections along the axis are regular, and a uniform
   Krawczyk inclusion shows :math:`C` covers the image of :math:`R`. The signed
   height :math:`h` of :math:`S` over :math:`C` is then a function on :math:`R`.
3. The Hessian of :math:`h` is negative definite over :math:`R`, and
   :math:`h` is positive at the centre.

The set :math:`h \ge 0` is therefore strictly convex and compact inside
:math:`R`, and its boundary is exactly one regular simple closed curve. Only
after this proof is the zero set searched with a zero separation tolerance and
without the tolerant contact solver. Marching, fitting and the resolution
certificate are unchanged, and the result must be one certified closed branch.
If a step is inconclusive, the ordinary search runs instead.

The surfaces cross on such a loop at a small angle :math:`\theta`, so an error
:math:`e` in the poles moves a cell's edge root by about :math:`e/\theta`.
Repeated subdivision widens the interval poles at every cut, which on a large
tilted placement left roots that could not be isolated. This search therefore
cuts each cell directly from the original patches. The cell encloses the same
surface over the same parameters, so its proofs hold unchanged, and its rounding
does not grow with depth.

Higher-order point and branch certificates
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

`HigherOrderSSI.hpp` admits a bounded extension of the above full-chart
polynomial family, with degrees two or four and exact midpoint knot
refinements. Every Bezier piece must reconstruct the same global
centered power polynomial, with a common positive scale.
These certificates run after the quartic and triple-node handlers
above, so a chart either of those certifies keeps its answer.

* Rank-zero isolated contact (P1): the full height must be a homogeneous
  binary quartic. Prove its sign on the two projective charts
  :math:`h(1,t)` and :math:`h(t,1)`, :math:`-1\le t\le1`, by the
  subdivided Bernstein sign proof. Every nonzero direction is in one
  chart up to homogeneity, so a fixed strict sign proves precisely one
  contact at the origin. Independently certify both point witnesses.
  Off-centre homogeneous quartics are recovered from the coupled linear
  equations for the pure cubic coefficients in the global coordinates
  :math:`x=2u-1, y=2v-1`. With coefficients :math:`h_{ij}`, the equations
  are :math:`4h_{40}a+h_{31}b=-h_{30}` and
  :math:`h_{13}a+4h_{04}b=-h_{03}`. Interval arithmetic proposes a shift
  on the bounded dyadic grid of spacing :math:`2^{-12}`. The proposal
  is not evidence: translate the full polynomial by repeated exact
  expansion scaling, require every non-quartic coefficient to vanish,
  then prove strict sign on both projective charts. A singular recovery
  system, unsupported shift or failed sign test declines. The root
  must lie strictly inside the requested domain and both original
  surface witnesses must meet the unchanged resolution.
  For this point-only path, an interior requested trim is admissible when
  the unique root lies strictly inside it. Positive power-of-two weights
  in [1/2, 2] are also admitted: reconstruct the exact weighted numerator
  of the signed plane height, whose denominator is strictly positive.
  The same global sign proof excludes every other zero; the original
  rational surface is used for the interval witness. Graph certificates
  retain the full polynomial chart restriction.
  A separate common-chart path admits a nonrational biquartic source
  and biquadratic partner with two distinct Cartesian coordinates that
  are nonconstant affine functions of their respective parameters.
  Reconstruct all three coordinate polynomials exactly, normalizing the
  degree-dependent positive scale. Propose bounded dyadic affine maps
  from partner parameters to source parameters, and verify each
  projected coordinate identity coefficient by coefficient. Nonzero
  slopes establish injectivity; the third-coordinate difference after
  exact composition is the complete scalar residual, not a local jet.
  Its homogeneous quartic sign certificate proves uniqueness, and
  independent interval evaluation of both original surface witnesses
  certifies the point. A root outside either requested chart declines.
  This path does not admit arbitrary coupled projections, rational
  curved partners or higher-degree partner surfaces.
* Triple transverse node (P2): exact coefficient equality, up to nonzero
  scale, with :math:`xy(x-y)` under square-chart symmetries proves three
  distinct lines and six half-branches, with no other zeros.
  For the bounded biquadratic source / affine-cover extension, recover
  a candidate translation from the pure quadratic coefficients of the
  two nonzero cubic monomials. Exact translation and the full canonical
  coefficient identity, including constant and linear terms, prove
  the same three lines at the recovered node. Require the node strictly
  inside the requested source rectangle. Clip each of its six rays to
  the first rectangle boundary; a dyadic grid of spacing 2^-13 bounds
  the arithmetic so that the endpoint calculations are exact. The
  existing injective affine projection must cover the entire source
  chart; native deviation and exact shared-node connectivity checks
  are required for every half-branch. Non-dyadic trim bounds, rational
  sources and non-affine covers are not admitted by this branch path.
  Separate lifted paths admit a single biquadratic source patch.
  For bounded positive rational weights, the homogeneous height
  numerator supplies the same exact factorization. An affine cover
  contains the projection of the entire rational convex hull; a
  signed projected Jacobian with positive definite symmetric part on
  a finite subdivision proves global injectivity. Restrict the original
  homogeneous tensor Bezier net to each straight parameter ray by
  polarization: for pole k sum the tensor blossoms with i+j=k using
  weights C(2,i) C(2,j) / C(4,k). The spatial curve and its affine cover
  pcurve retain the restricted rational weights; the source pcurve
  is the exact straight parameter ray.
  For two nonrational biquadratic common-chart graphs, use the exact
  residual in partner coordinates and the proved separable affine map.
  Equal absolute map slopes preserve the canonical ray directions;
  the full source rectangle must project strictly inside the partner.
  Lift each source ray by the same tensor restriction and map its
  endpoints to the partner pcurve. Every stored curve is independently
  deviation-certified, and all six branches must share one node with
  distinct outer endpoints. Unsupported layouts decline.
* Semicubical cusp (P3): exact equality with :math:`y^2-x^3` proves two
  half-branches :math:`(x,y)=(t^2,\pm t^3)`, :math:`0\le t\le1`.
  Their cubic Bezier parameterizations are constructed directly.
  The lifted extension accepts a single degree-(3,2) patch with the
  cubic coordinate along u, positive bounded dyadic weights against
  an affine cover, or a polynomial biquadratic common-chart partner.
  The exact numerator or common-chart residual must have exactly
  the two semicubical monomials; in the curved case the slope-scaled
  identity is checked by cross multiplication, with coincident chart
  centers. For a dyadic trim whose first exit is the cubic-coordinate
  boundary, set r to its centered distance from the node, and use
  u=(1+d*r*t^2)/2, v=(1+s*r^(3/2)*t^3)/2 on the two sides.
  Enclose the square root by interval bisection and prove the transverse
  endpoints remain in the trim. Compose the original homogeneous
  tensor patch with the quadratic/cubic parameter curve in Bernstein
  form by interval coefficient multiplication, giving degree twelve.
  Retain the restricted spatial weights and the matching affine-cover
  weights, or use the exact common-chart map for the partner pcurve.
  The full projection injectivity/containment proofs, native deviation
  certificates and two-piece connectivity check are mandatory.
  Other trims, chart permutations and higher-order residual terms
  are outside this extension and decline.
* General centered cones (Group B): on single polynomial degree-(2,3),
  (3,2) and (2,5) charts, reconstruct the entire signed height using
  integer-scaled Bernstein power bases. Verify the affine projection
  with integer-cleared Greville denominators, including odd degrees.
  For a nonzero homogeneous cubic isolate real projective directions
  on (1,t) and (t,1), -1 <= t <= 1, excluding duplicate endpoints
  from the second chart. Exact dyadic expansion signs and bisection
  establish distinct root enclosures. Exactly three distinct directions
  exhaust a cubic; otherwise decline. Each direction contributes two
  opposite rays with interval-enclosed boundary endpoints.
  The full identities y(4x^2-y^4) and (y-x)^2-x^3, up to nonzero
  scalar, admit the bounded tacnode-plus-line and oblique cusp forms
  in centered coordinates. For the first, lift the line and four
  quadratic half-parabolas; for the second, lift x=t^2, y=t^2 +/- t^3
  with the positive exit isolated by monotone interval bisection.
  These are full zero-set identities, not classifications based on
  a truncated tangent cone. All pieces must pass the existing native
  deviation and shared-node checks before publication.
* Terminating valleys (Group C): for polynomial degree-(4,2) charts
  with simple quarter-grid interior longitudinal knots, reconstruct
  the signed height as A(u)y^2+C(u) in centered transverse coordinates.
  Exact row coefficient identities eliminate the linear term, and a
  common strict sign of the quadratic B-spline coefficients proves
  transverse definiteness over the full chart. Normalize that sign.
  On each original longitudinal knot span, restrict the B-spline
  basis using integer-scaled Cox-de Boor recursion. Clearing each
  quarter-grid denominator by 12 preserves exact expansion arithmetic
  even where knot insertion would require division by three. Convert
  the resulting degree-four constant polynomial to integer-scaled
  Bernstein coefficients. All-zero coefficients prove an entire
  valley span; nonnegative coefficients with one strictly positive
  coefficient prove strict positivity in its open interior. Classify
  the closed endpoints separately. Reject unexplained isolated knot
  zeros and disconnected zero intervals. The maximal connected zero
  interval is the complete tangential intersection, with exact knot
  termination and same-side contact. Require the existing certified
  affine projection and independent native curve deviation bounds.
  Non-quarter-grid knots, nonpolynomial charts and unsupported signs
  decline rather than extrapolating a valley from samples.
* Mixed tangential/transverse node (P4): exact equality with
  :math:`x^2y` proves a repeated tangential line and a simple crossing
  line, split into four half-branches. The multiplicity determines the
  local side transition away from the shared singular endpoint.
  Group D additionally recognizes the exact oblique identity
  y^2(x-d*y), d in {-1,1}, on the single-span polynomial chart.
  Split the repeated horizontal and simple diagonal lines into four
  incident rays, labeling only the repeated factor as tangential.
  For a degree-(5,2) polynomial chart with a simple midpoint knot,
  refine the exact signed-height net to two quintic Bezier spans.
  Verify every transverse row has zero linear coefficient. In the
  orientation with x=2u-1, the quadratic coefficient must be A*x:
  in successive rows i=0,...,10, five times its coefficient equals
  (i-5)*A. The constant coefficient vanishes in all rows except the
  last, B, with A and B nonzero and of the same sign. These exact
  identities prove A*x*y^2+B*x_+^5. Hence on x<0 only y=0 is a zero;
  on x>0 none exists; on x=0 the full transverse line is a zero.
  Reversing the exact rows admits the mirror chart. The knot line
  is transverse away from the node, the terminating half-line is
  tangential with same-side transition. Clear the Greville degree
  denominators in the affine projection proof, including refined odd
  degrees. Publish all three pieces only after native deviation and
  shared-node checks. No numerical tolerance or endpoint sampling
  substitutes for these polynomial identities.

For the branch cases, exact expansion arithmetic checks the affine
orthogonal projection of every source control pole using dyadic
Greville abscissae. Interval arithmetic proves the map is injective and
its rectangle lies strictly inside the exact affine cover. The complete
factorization therefore determines the zero-set topology in space.
Enclosed reference Bezier poles bound the spatial approximation error,
and the normal branch deviation certificates independently verify the
stored space curve and both pcurves against the original input surfaces.
Every branch must share the same stored singular endpoint and have a
distinct external endpoint. Any failure rejects the entire candidate;
no incomplete graph is returned.

This is not a general singularity resolver: translated singularities in
parameter space, arbitrary slopes or scale ratios, higher-order
perturbations, arbitrary knot locations, rational heights, curved
covers, restricted trims and general branch termination are not
qualified by these certificates. Exact coefficient recognition is not
a near-event classifier. The prior generic search retains its
fail-closed behavior and the existing tolerances.


For the exact semicubical cusp, `CuspNode.hpp` reconstructs the
full vector polynomial :math:`P+Ux+Vy+W(y^2-dx^3)`, with
:math:`d=\pm1`. The affine part is planar and injective, and
the remaining vector is transverse to the cover. The complete
zero set is the union of :math:`x=dt^2,y=\pm t^3`,
:math:`0\le t\le1`. There is no Newton step at the singular
endpoint. Each half is represented by synchronized cubic Bezier
space and chart curves. Outward interval control-pole errors and
global derivative bounds in the unit chart certify the entire
curve against the original graph; affine cover residuals use
convexity. A common first three stored controls and opposite
strict tangent determinants certify that the output cubics meet
only at the shared cusp. Both pieces must certify before
publication. This handles full polynomial degree-(3,2) and
transposed charts with exact midpoint refinement; arbitrary
cusps, tangential valley termination, rational and trimmed
charts remain outside this certificate.

Proportional rational weights at a join
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

At a full-multiplicity internal knot or a duplicated clamped seam, let
the middle row have weights :math:`w_k` and each adjacent row have
weights :math:`r w_k` for a single positive :math:`r`. All three
rows then use the same normalized transverse basis
:math:`B_k=N_k w_k/\sum_j N_j w_j`. For equal incident span width
:math:`h` and degree :math:`p`, the quotient rule gives the derivatives

.. math::

   \frac{p r}{h} \sum_k B_k (P_{0k}-P_{-k}), \qquad
   \frac{p r}{h} \sum_k B_k (P_{+k}-P_{0k}).

Equal Cartesian steps at each pole therefore suffice. Compare weight
ratios by exact cross products of normalized binary mantissas, retaining
the fused multiply-add residual and the exponent separately. A rounded
ratio alone cannot establish this identity. The seam must independently
pass the boundary closure check. No derivative jump is admitted here.

Method references: :cite:p:`hoffmann1989geometric,patrikalakis2002shape,krawczyk1969newton,snyder1992interval`.

Detailed treatment: :doc:`/intersection`.

Implementation notes
--------------------

.. algorithm-sources::
   src/intersect/Analytic.hpp
   src/intersect/Bernstein.hpp
   src/intersect/BezierPatch.hpp
   src/intersect/Capabilities.cppm
   src/intersect/CylinderCylinder.cpp
   src/intersect/CylinderCylinderSkew.cpp
   src/intersect/CuspNode.hpp
   src/intersect/DegenerateTouch.hpp
   src/intersect/Dispatch.cpp
   src/intersect/Dispatch.cppm
   src/intersect/ElementaryPairs.cpp
   src/intersect/Exact.hpp
   src/intersect/GenericSSI.cpp
   src/intersect/HigherOrderSSI.hpp
   src/intersect/Implicit.hpp
   src/intersect/ImplicitTrace.cpp
   src/intersect/Intersect.cppm
   src/intersect/OvalPcurve.hpp
   src/intersect/PlaneCone.cpp
   src/intersect/PlaneCylinder.cpp
   src/intersect/PlaneEllipsoid.cpp
   src/intersect/PlanePlane.cpp
   src/intersect/QuarticTouch.hpp
   src/intersect/ReducedTouch.hpp
   src/intersect/RuledSeam.hpp
   src/intersect/SeamNode.hpp
   src/intersect/SeamTouch.hpp
   src/intersect/AnalyticChart.hpp
   src/intersect/TangentBranch.hpp
   src/intersect/TangentPieces.hpp
   src/intersect/NodeOnCut.hpp
   src/intersect/CutSeamNode.hpp
   src/intersect/TouchPoint.hpp
   src/intersect/TorusNode.hpp
   src/intersect/TraceEntry.hpp
   src/intersect/TripleNode.hpp
