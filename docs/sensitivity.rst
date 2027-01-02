.. SPDX-FileCopyrightText: 2026 Onur Tuncer and Stereon contributors
.. SPDX-License-Identifier: MPL-2.0
..
.. This Source Code Form is subject to the terms of the Mozilla Public
.. License, v. 2.0. If a copy of the MPL was not distributed with this
.. file, You can obtain one at https://mozilla.org/MPL/2.0/.

Shape sensitivities
===================

The types derivatives of shapes are expressed in (ADR-0021, stage 1), and
the first products (stage 2): forward and reverse products of a B-spline
curve's points in its poles and weights. Every other operation declares what
a derivative would depend on and answers ``NotSupported``, never a silent
zero.

Parameters
----------

A ``ParameterSet`` lists a model's design parameters in order, and that order
is the convention of every vector over them: component *k* of a seed, a
gradient or a Jacobian row belongs to the parameter whose ``ParameterId`` has
index *k*. Each parameter has a quantity (``Length`` in millimetres,
``Angle`` in radians, or ``Dimensionless``, per ADR-0001) and a reference
scale in that unit. Seeds and derivatives are per reference, so a step of 1
moves a parameter by its reference and millimetre and radian parameters stay
comparable.

A ``ParameterId`` is bound to the set that made it, not just to an index.
Two sets whose first parameters are both lengths give different ids, and
neither set accepts the other's. For a foreign id, ``GetName`` and
``GetUnit`` return an empty string and ``GetReference`` returns NaN, never
another parameter's values. A set can be moved but not copied, so two sets
that grew apart never share an id. A moved-from set is empty and has an
identity of its own.

.. code-block:: cpp

   Stereon::ParameterSet parameters;
   const auto radius = parameters.Add("radius", Stereon::ParameterQuantity::Length, 10.0);
   const auto angle = parameters.Add("angle", Stereon::ParameterQuantity::Angle);

Statuses and results
--------------------

A completed evaluation returns ``Result<SensitivityResult>``: a
``KernelError`` for invalid input (a seed of the wrong length, a value that is
not finite), otherwise a result with one of five statuses.

================== ==============================================================
Status             Meaning
================== ==============================================================
Valid              computed under the declared assumptions and checks
NearEvent          usable but qualified: near a branch event or poorly conditioned
Nondifferentiable  no ordinary derivative under the selected semantics
NotSupported       the operation or product has no implementation
Indeterminate      correspondence, convergence or regularity not established
================== ==============================================================

Only ``Valid`` and ``NearEvent`` carry values; for the others ``GetValues()``
is empty, so an absent derivative cannot be read as zero. A result also
carries the branch and topology signature, the entities it concerns, the
tolerance policy held fixed and the solver residual and conditioning, each
NaN until known.

Capability declarations
-----------------------

Every public geometric operation declares, before any evaluation, an
``OperationCapability``: what its result depends on (defining values, input
geometry, input points, the operation's own values, tolerances, topology),
the conventions its samples may be tracked by, the assumptions under which a
derivative would be valid, and the products it implements (JVP, VJP, dense
Jacobian; so far the JVP and VJP of B-spline curve evaluation). Each library keeps a catalogue in its ``Capabilities``
partition: ``CurveCapabilities()``, ``SurfaceCapabilities()``,
``IntersectCapabilities()``, ``TopoCapabilities()``, ``BuildCapabilities()``
and ``BooleanCapabilities()``. ``KernelCapabilities()``, in
``Stereon.Boolean``, the library above all the others, returns them together.

.. code-block:: cpp

   const auto* project = Stereon::FindCapability(Stereon::CurveCapabilities(), "Project");
   // project->Supports(Stereon::DerivativeProduct::Jvp) is false: ask, and the
   // answer is SensitivityResult::NotSupported(*project, DerivativeProduct::Jvp).

``tools/check_capabilities.py`` enforces the rule. It reads every function
exported from ``src/curve``, ``src/surface``, ``src/intersect``,
``src/topo``, ``src/build`` and ``src/boolean`` and fails when one is
neither declared in its library's catalogue nor listed in the script's
``NOT_OPERATIONS`` with a reason (an evaluator, a query, an accessor, a
validator, a classification); it also fails on declarations
of functions that no longer exist. It runs in the lint workflow and in CTest.

Correspondence
--------------

A ``TrackedSample`` is a point an analysis follows as parameters move: on a
face at (*u*, *v*) or on an edge at *t*, with its orientation and its
tracking convention (fixed surface coordinates, fixed edge parameter, moving
trim coordinates or unique projection). It names its entity by the store of
the snapshot it belongs to and the slot there, never by the slot alone, so a
compacted or edited snapshot, whose slots mean something else, never matches
it. Carrying a sample across an operation is the History's job (ADR-0011).

The sensitivity context
-----------------------

A ``SensitivityContext`` holds what one evaluation owns: its parameter set,
the seed of a forward product, the adjoint of a reverse one and solver
workspace. The caller owns it; it is separate from ``Context`` and never
stored in a ``Shape``. It cannot be copied, so two contexts share no mutable
state and evaluations in separate contexts can run concurrently.

.. _howto-bspline-jvp:

Products of B-spline curve evaluation
-------------------------------------

``EvalJvp`` and ``EvalVjp`` differentiate the points ``Eval`` gives a
``BSplineCurve`` at fixed parameters with respect to design parameters bound
to its poles and weights. A ``PoleBinding`` binds a parameter to one
coordinate of one pole (a ``Length``) or to its weight (``Dimensionless``).
A parameter may move several components, as a translation moves every pole,
and a component may be moved by several parameters; contributions add. The
knots, the degree and the pole count are structural and stay fixed, so the
map is smooth wherever the weights stay positive and every evaluation is
``Valid``. A weight bound on a polynomial curve is a weight of 1 that may
move.

With basis functions :math:`N_i`, :math:`W = \sum_j N_j w_j` and
:math:`R_i = N_i w_i / W`, the point at :math:`t` moves with a coordinate of
pole :math:`i` by :math:`R_i(t)` and with its weight by
:math:`N_i(t) (P_i - C(t)) / W(t)`, each times the parameter's reference.

- ``EvalJvp`` takes the context's seed and returns three values per point
  (x, y, z), in the order of the parameters given.
- ``EvalVjp`` takes the context's adjoint, three components per point under
  the Euclidean pairing, and returns one value per parameter of the set, in
  its order, accumulated point by point in order (ADR-0007).
- Both return the same signature, a digest of the degree, pole count,
  rationality and knots, so two results with different signatures were not
  computed in one regime.

.. code-block:: cpp

   Stereon::ParameterSet parameters;
   const auto lift = *parameters.Add("lift", Stereon::ParameterQuantity::Length);
   const std::vector<Stereon::PoleBinding> bindings{{lift, 2, Stereon::PoleComponent::Z},
                                                    {lift, 3, Stereon::PoleComponent::Z}};
   Stereon::SensitivityContext sensitivity(std::move(parameters));
   (void)sensitivity.SetSeed(std::vector<double>{1.0});
   const auto velocity = Stereon::EvalJvp(curve, bindings, samples, sensitivity);

The tests compare ``EvalJvp`` with forward-mode dual numbers pushed through
the scalar-generic ``Eval``, an independent derivative, and check that
``EvalVjp`` is its transpose. Products of other curve types, of surfaces and
of batch and grid evaluation are not implemented yet; they answer
``NotSupported``.

Products of intersections
-------------------------

An intersection is differentiated through the equations that define its
result, never through the solver that found it (ADR-0021, section 6; the
v0.2 gate of section 9's stage 4). A point where a curve meets a surface
solves :math:`F(z; p) = C(t; p) - S(u, v; p) = 0` in :math:`z = (t, u, v)`:
three equations in three unknowns, so a point needs no tracking constraint.
With :math:`F_z = [C', -S_u, -S_v]`, a design change :math:`\dot p` moves it
by :math:`F_z \dot z = S_p \dot p - C_p \dot p` and its position by
:math:`\dot x = C_p \dot p + C' \dot t`. The determinant
:math:`C' \cdot (S_u \times S_v)` vanishes exactly at a tangency, and
:math:`|\det F_z| / (|C'| |S_u \times S_v|)`, the sine of the angle between
curve and surface, is the conditioning.

``Linearize(line, surface, point)`` exposes this for one point of
``Intersect``: the residual :math:`F`, the columns of :math:`F_z` (``Tangent``,
``Su``, ``Sv``), the conditioning and the status. Whether a derivative exists
is read from what the primal solver proved:

=====================================  ================================================
Point                                  Status
=====================================  ================================================
a crossing the solver decided          ``Valid``, or ``NearEvent`` below ``NearEventSine``
                                       (2\ :sup:`-20`), qualified
a ``Tangential`` point, or an overlap  ``Nondifferentiable``: the points merge, vanish
                                       or stop being isolated as the geometry moves
a point the solver left undecided      ``Indeterminate``
a crossing at a pole of the surface's  ``Indeterminate``: the angle there has no
parameters (a sphere's)                derivative, though the geometry is regular
=====================================  ================================================

A result takes its worst point's status, and carries values only for
``Valid`` and ``NearEvent``.

A crossing where a B-spline is not smooth has no derivative. At a B-spline
curve's own end the point leaves the curve as the geometry moves (a closed
curve's end too, where its parameter jumps by the period); at a corner, an
interior knot of multiplicity at least the degree whose one-sided tangents
differ, it passes from one arm to the other; on a B-spline surface's
boundary it leaves the surface. All three are ``Nondifferentiable``, in
space and in the plane, since #334 decides such crossings exactly. A
crossing on an interior knot line of a surface of multiplicity at least
its degree, where the partials may jump, is ``Indeterminate``: whether they
jump is not checked. A joint whose one-sided tangents agree keeps its
derivative (``src/intersect/SplineJoint.hpp``;
``tests/intersect/SplineJointLinearizationTests.cpp``).

``IntersectJvp`` and ``IntersectVjp`` implement the products for a line, a
circle, an ellipse, a hyperbola, a parabola or a B-spline curve against a
plane, a cylinder, a cone, a sphere, a torus, an ellipsoid or a B-spline
surface.
``LineBinding`` binds a parameter to a coordinate of the line's origin or
direction. ``SurfaceBinding`` binds one to a value of the surface, each a
``Length`` but the semi-angle and the rotations, ``Angle``\ s:

- ``OriginX``, ``OriginY``, ``OriginZ``: a coordinate of its origin (a
  sphere's or a torus's centre);
- ``Radius``: a sphere's or a cylinder's radius, a cone's reference radius,
  a torus's major radius;
- ``MinorRadius``: a torus's tube;
- ``SemiAngle``: a cone's opening;
- ``SemiAxisA``, ``SemiAxisB``, ``SemiAxisC``: an ellipsoid's semi-axes,
  along its ``XAxis``, its ``YAxis`` and its axis;
- ``RotationX``, ``RotationY``, ``RotationZ``: the components of an
  infinitesimal rotation :math:`\omega` of an analytic surface's frame about
  its origin, along the current frame's ``XAxis``, ``YAxis`` and third axis
  (a plane's :math:`X \times Y`, every other surface's axis).

A binding of a value the surface does not have is ``InvalidInput``. The
surface's partials :math:`S_u`, :math:`S_v` come from its own ``Deriv``.
At fixed :math:`(u, v)`, with :math:`\hat\rho = \cos u\,X + \sin u\,Y` and
:math:`A` the axis:

- the origin moves every point alike;
- the radius moves a sphere's point along :math:`(S - C) / r`, and a
  cylinder's, a cone's and a torus's along :math:`\hat\rho`;
- a cone's semi-angle moves it by
  :math:`v (\cos a\,\hat\rho - \sin a\,A)`;
- a torus's minor radius moves it along the tube's normal,
  :math:`\cos v\,\hat\rho + \sin v\,A`;
- an ellipsoid's semi-axes move it by the factor each multiplies,
  :math:`\cos v \cos u\,X`, :math:`\cos v \sin u\,Y` and
  :math:`\sin v\,A`; its poles are detected as the sphere's are;
- a rotation about the frame's axis :math:`e_k` moves it by
  :math:`e_k \times (S - O)`, the owner's convention: :math:`S - O` is formed
  in the frame (:math:`u X + v Y` on a plane, :math:`r \hat\rho + v A` on a
  cylinder, and so on), not by subtracting world positions.

A turn about a surface's own symmetry (a sphere about any axis through its
centre, a cylinder, a cone or a torus about its axis, a plane about its
normal) leaves the surface where it is: a point's position does not move,
only its parameters :math:`(u, v)`, which the products report. Only B-spline
surfaces have no frame to turn: a rotation bound to one is ``InvalidInput``.

``Intersect`` has no line handler for the cone and the torus yet, so their
points come from B-spline curves, or from a caller's own closed form, which
``IntersectJvp`` accepts once it lies on both geometries. The cone's apex is
a pole, detected as the sphere's are. A pole is detected on its own: the
conditioning, the sine of an angle, scales out the vanishing :math:`S_u`, so
a partial within rounding of zero against the other (below 2\ :sup:`-50` of
it) makes the point ``Indeterminate``. Each point gives six values,
``CurveSurfacePointValues``: :math:`\dot x` (three), then :math:`\dot t`,
:math:`\dot u` and :math:`\dot v`. The VJP takes an adjoint of six components
per point and returns one value per parameter, accumulated point by point in
order. The 3 × 3 system is solved by Cramer's rule, transposed for the VJP.
Both report the largest residual and the smallest conditioning over the
points, and a signature of the point count and contacts.

The tests check the forward product against the crossing's closed form,
the second-order decay of the Taylor residual
:math:`\lVert y(p + h v) - y(p) - h J v \rVert` on random lines and planes,
that the VJP is the JVP's transpose, and every status: an overlap, a touch,
an undecided point and a grazing crossing never carry an unqualified
derivative. The sphere and the cylinder are checked against the closed form
of a line crossing a circle, :math:`x' = r / x` for a growing radius, and
the Taylor and transpose properties run on random lines through both.

A ``BSplineCurve`` has the same products, its poles and weights moved by
``PoleBinding`` exactly as ``EvalJvp`` moves them (a coordinate by a
``Length``, a weight by a ``Dimensionless`` parameter, at fixed knots). The
curve's side of the system is its derivative :math:`C'(t)` and
``PoleVelocity(curve, binding, t)``, the velocity of the point at fixed
:math:`t` that ``EvalJvp`` sums; the rest is written once for every curve.
A degree-1 B-spline from :math:`P_0` to :math:`P_1` is checked against the
line from :math:`P_0` along :math:`P_1 - P_0`, moving :math:`P_1` against
moving the line's direction, through every surface; the Taylor and
transpose properties run on random cubic B-splines, rational half the
time with weight bindings, through spheres, cylinders and planes; and a
B-spline touching a plane, the undecided touch the B-spline handler
reports, is ``Nondifferentiable``.

A ``Circle`` and an ``Ellipse`` have the same products, the point's
parameter their angle, their defining values moved by ``ConicBinding``: a
coordinate of the centre, a circle's ``Radius``, an ellipse's
``MajorRadius`` and ``MinorRadius``, each a ``Length``, or its frame's
``RotationX``, ``RotationY`` and ``RotationZ``, ``Angle``\ s along its
``XAxis``, ``YAxis`` and normal :math:`X \times Y`, about its centre. At the
angle :math:`t`, :math:`C = O + r(\cos t X + \sin t Y)` moves by a unit with
a centre coordinate, by :math:`\cos t X + \sin t Y` with its radius and by
:math:`e_k \times (C - O)` with a rotation; an ellipse
:math:`O + a \cos t X + b \sin t Y` by :math:`\cos t X` with :math:`a` and
:math:`\sin t Y` with :math:`b`. The
tests check a circle of radius 2 and an ellipse of semi-axes 3 and 2, both
cut by the plane :math:`z = 1`, against their closed forms, and the Taylor
and transpose properties on random circles and ellipses through spheres,
cylinders and planes. A conic meets a quadric up to four times, so those
properties discard a step that changes the number of crossings (a near
miss elsewhere becoming two crossings), pair crossings by position (one
near :math:`t = 0` may pass the seam), and keep away from a sphere's poles,
where :math:`u` moves too fast for the steps.

A ``Hyperbola`` and a ``Parabola`` have the same products over the bounded
stretch ``Intersect`` was asked on, bound by the same ``ConicBinding``: a
hyperbola's centre, ``MajorRadius`` and ``MinorRadius``; a parabola's vertex
(through ``CenterX``, ``CenterY`` and ``CenterZ``) and ``FocalLength``; and
either frame's three rotations, about the centre or the vertex. At fixed
:math:`t`, :math:`C = O + a \cosh t\,X + b \sinh t\,Y` moves by
:math:`\cosh t\,X` per unit of :math:`a` and :math:`\sinh t\,Y` per unit of
:math:`b`; :math:`C = V + t^2 / (4 f)\,X + t\,Y` by
:math:`-t^2 / (4 f^2)\,X` per unit of :math:`f`. A value the conic does not
have (a hyperbola's ``Radius`` or ``FocalLength``, any radius of a parabola,
a circle's or an ellipse's ``FocalLength``) is ``InvalidInput``. The tests
(``tests/intersect/OpenConicLinearizationTests.cpp``) check every binding
against a closed form:

- The hyperbola :math:`(3 \cosh t, 0, 4 \sinh t)` meets :math:`z = 3` at
  :math:`(15/4, 0, 3)`, :math:`\sinh t = 3/4`, where
  :math:`C' = (9/4, 0, 5)`. A binding that moves the point by :math:`q` at
  fixed :math:`t` gives :math:`t' = -q_z / 5` and :math:`x' = q + C' t'`:
  :math:`x' = 5/4` per unit of :math:`a`; :math:`t' = -3/20` and
  :math:`x' = -27/80` per unit of :math:`b`; :math:`t' = -1/5` for a rising
  centre; :math:`(0, -3, 0)` and :math:`(0, 15/4, 0)` turning about
  :math:`X` and :math:`Y`; and :math:`t' = -3/4`, :math:`x' = -75/16`
  turning about the normal :math:`X \times Y`.
- The parabola :math:`(t^2, 0, t)`, :math:`f = 1/4`, meets :math:`z = 2` at
  :math:`(4, 0, 2)`, :math:`C' = (4, 0, 1)`: :math:`x' = -16` per unit of
  :math:`f`; :math:`t' = -1`, :math:`x' = -4` for a rising vertex;
  :math:`(0, -2, 0)` and :math:`(0, 4, 0)` turning about :math:`X` and
  :math:`Y`; :math:`t' = -4`, :math:`x' = -18` about the normal.

The Taylor and transpose properties run on random hyperbolas and parabolas
through spheres, cylinders and planes with every binding moving, discarding
a step that changes the number of crossings or carries one past the
stretch's end. Each new partial, its sign flipped, fails them. A touch and a
conic lying in a plane are ``Nondifferentiable``, an undecided point
``Indeterminate``, and a crossing a hair off the vertex ``NearEvent``.

Frame rotations are checked against closed forms. The line
:math:`y = 0, z = 2` meets the cylinder of radius 1.5 about :math:`z` at
:math:`(\mp 1.5, 0, 2)`. Turning its axis about :math:`Y` to
:math:`(\sin\omega, 0, \cos\omega)` keeps the points where
:math:`x^2 + h^2 - (x \sin\omega + h \cos\omega)^2 = R^2`, so
:math:`x' = h = 2` at both and :math:`v' = x`. About :math:`X` the
crossings move only at second order: :math:`x' = 0` and :math:`u' = h / x`.
About the axis only :math:`u` moves, by :math:`-1`. A vertical line through
:math:`(1, 0, 0)` meets the plane :math:`z = 0`, whose ``XAxis`` turned about
:math:`Y` dips to :math:`z = -\tan\omega`: :math:`x' = (0, 0, -1)`. About its
normal the plane only turns in itself, :math:`(u, v)' = (y, -x)`. The
x-axis through a sphere turned about its centre moves no point; :math:`u`
moves by :math:`-1` about :math:`z`, and :math:`v` by :math:`\mp 1` about
:math:`y`. The circle of radius 2 in the :math:`xz`-plane, cut by
:math:`z = 1` at :math:`(\pm\sqrt 3, 0, 1)`, moves by
:math:`X \times (C - O) = (0, -1, 0)` turning about :math:`X`, by
:math:`(0, \pm\sqrt 3, 0)` about :math:`Y`, and not at all about its
normal, where :math:`t' = -1`. The Taylor and transpose properties run with
every frame turning on random lines through planes, spheres, cylinders and
ellipsoids, on random cubic B-splines through cones and tori, and on random
circles and ellipses through spheres, cylinders and planes. Each rotation
partial, its sign flipped, fails them. A rotation bound to a B-spline
surface or measured as a ``Length`` is refused, and a turned tangency stays
``Nondifferentiable``.

A ``BSplineSurface`` binds its poles and weights the same way: a
``SurfaceBinding`` with ``SurfaceComponent::PoleX``, ``PoleY`` or ``PoleZ``
(a ``Length``) or ``PoleWeight`` (``Dimensionless``) and the ``Pole`` it
moves, the index into ``Poles``, row by row. The surface's side of the
system is ``PoleVelocity(surface, pole, component, uv)``, the velocity of
:math:`S(u, v)` at fixed :math:`(u, v)`: :math:`R_{ij} e_c` for a coordinate
and :math:`N_i N_j (P_{ij} - S) / W` for a weight. It is checked against the
derivative of evaluating the surface over dual numbers, every component of
random polynomial and rational surfaces. The products are checked against a
closed form, a vertical line through a flat bilinear patch rising with a
corner pole by :math:`R_{11}(u, v)`, and the Taylor and transpose
properties run on random lines through random bicubic patches, rational half
the time, with three poles bound. Other surfaces (extrusions, revolutions)
answer ``NotSupported``; each new curve–surface handler binds its
geometry's parameters to the same system.

Points of two plane curves
~~~~~~~~~~~~~~~~~~~~~~~~~~

Two plane curves meet where :math:`F(s, t) = A(s) - B(t) = 0`: two
equations in two unknowns, with :math:`F_z = [A'(s), -B'(t)]`, singular
exactly where the curves are tangent. Its conditioning is the sine of the
angle between them, :math:`|A' \times B'| / (|A'| |B'|)`. A design change
moves the parameters by :math:`F_z z' = B_p p' - A_p p'` and the point by
:math:`x' = A_p p' + A' s'`; the reverse product solves the transposed
system once per point. ``Linearize(a, b, point)``, ``IntersectJvp`` and
``IntersectVjp`` take the two ``Curve2d`` and a ``PlaneCurveBinding`` per
parameter: a line's origin and direction, a circle's centre and radius, an
ellipse's or a hyperbola's centre and radii, a parabola's vertex and focal
length, or a B-spline's poles and weights, whose velocity is the curve
library's ``PoleVelocity`` on the curve lifted into the plane
:math:`z = 0`. A conic's frame (a circle's, an ellipse's, a hyperbola's
or a parabola's) also turns about its centre or vertex by ``Rotation``, an
``Angle`` counter-clockwise in the plane, whatever the frame's handedness:
the point at fixed parameter moves by :math:`\omega (-d_y, d_x)` for its
offset :math:`d = C - O`, formed in the frame. A line or a B-spline has no
frame, and a rotation bound to one is ``InvalidInput``. At fixed parameter the
hyperbola :math:`C + a \cosh t\, X + b \sinh t\, Y` moves by
:math:`\cosh t\, X` per unit of ``MajorRadius`` and :math:`\sinh t\, Y`
per unit of ``MinorRadius``; the parabola
:math:`V + t^2 / (4 f)\, X + t\, Y` by :math:`-t^2 / (4 f^2)\, X` per unit
of ``FocalLength``, its vertex bound through ``CenterX`` and ``CenterY``.
The statuses are a curve and a surface's: a decided crossing ``Valid``, or
``NearEvent`` below ``NearEventSine``; a tangential contact or an overlap
``Nondifferentiable``; an undecided one ``Indeterminate``. Every built-in
plane curve binds; ``NotSupported`` is kept for a kind no binding reaches.

The tests check the x-axis against a circle, an ellipse and a segment
against their closed forms, and the Taylor and transpose properties on
random pairs of lines, circles, ellipses, hyperbolas, parabolas and cubic
B-splines, rational half the time, pairing points by position across a
circle's seam and discarding a step that changes their number or that the
primal solver does not answer. Four closed forms cover the open conics,
each as either curve of its pair. The line :math:`y = 4` cuts
:math:`y = x^2` (:math:`f = 1/4`) at :math:`(\mp 2, 4)`, :math:`t = \pm 2`:
raising the vertex by :math:`v` gives :math:`t = \pm 2 \sqrt{f (4 - v)}`,
so :math:`x' = \pm 1/4`, and a longer focal length
:math:`dt/df = \pm \sqrt{4 / f} = \pm 4`, so :math:`x' = \mp 4`. The line
:math:`x = 2` meets the same parabola at :math:`(2, 4)`, :math:`t = -2`,
where the focal length moves the height by :math:`-t^2 / (4 f^2) = -16` and
the vertex's :math:`x` by :math:`-2 (x - u) = -4`. The line :math:`x = 5`
cuts the rectangular hyperbola of semi-axes 3 at :math:`(5, \pm 4)`,
:math:`\cosh t = 5/3`: :math:`a \cosh t = 5` gives
:math:`t' = -5 / (a^2 \sinh t) = \mp 5/12` and
:math:`y' = b \cosh t\, t' = \mp 25/12` per unit of :math:`a`,
:math:`y' = \sinh t = \pm 4/3` per unit of :math:`b`. The line :math:`y = 4` meets it once, at :math:`(5, 4)`,
:math:`\sinh t = 4/3`: :math:`x' = \cosh t = 5/3` per unit of :math:`a`
and :math:`t' = -4 / (b^2 \cosh t) = -4/15`, :math:`x' = -16/15` per unit of
:math:`b`. Each new partial's sign, flipped, fails these. A parabola's and a
hyperbola's tangencies with a line (their exact discriminants vanish) and
each against itself are ``Nondifferentiable``; a line a hair inside each
vertex, ``NearEvent``.

Turning a plane conic is checked against four closed forms.

- **Ellipse.** The ellipse of semi-axes 5 and 4 meets :math:`y = 12/5` at
  :math:`(\pm 4, 12/5)`. In the turned frame the point solves
  :math:`X^2/25 + Y^2/16 = 1` with :math:`X = x + \omega y` and
  :math:`Y = y - \omega x`, so :math:`x' = 27/20` at both points and
  :math:`t' = -5/4`.
- **Parabola.** :math:`y = x^2` turned about its vertex meets :math:`y = 4`
  where :math:`Y = X^2`, so :math:`x' = -9/2` and :math:`t' = 1/2` at both
  points.
- **Hyperbola.** The rectangular hyperbola, bound second, meets :math:`y = 4`
  at :math:`(5, 4)`, so :math:`x' = -8` and :math:`t' = -1`.
- **Circle.** A circle turned about its centre moves no point; only its
  angle moves, by :math:`-1`.

The random pairs above turn every conic's frame. A rotation bound to a line
or a B-spline, or measured as a ``Length``, is refused. A turned tangency
stays ``Nondifferentiable``.

Two space curves meet only where their closest approach is within the
resolution, which a generic change of either curve undoes: a meeting is
itself an event, of codimension one. ``IntersectJvp(a, b, intersection,
context)`` and ``IntersectVjp`` for two ``Curve`` therefore answer
``Nondifferentiable`` for a result with a point or an overlap, saying why,
and ``Valid`` with no values (zeros, in reverse) for a proved separation,
which a small enough change keeps (ADR-0052, the owner's decision of
2026-11-10).
Tracking the closest approach smoothly, :math:`(A - B) \cdot A' = 0` and
:math:`(A - B) \cdot B' = 0` in :math:`(s, t)`, is a separate product,
``ClosestApproach`` (below), with its own tracking convention. It is not
hidden inside ``Intersect``'s derivatives.

Closest approach of two space curves
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

``ClosestApproach(a, domainA, b, domainB, ctx)`` follows the owner's
decisions in ADR-0052's addendum of 2026-11-12. For two lines, circles or
ellipses it reports both closest points :math:`A(s)` and :math:`B(t)`, the
parameters, the gap :math:`d = A(s) - B(t)` and its length, and where each
parameter lies (interior or at an end of its domain). It also reports what
was proved about the minimiser:

- **Unique**, when one minimiser is proved.
- **NotUnique**, a proved set of minimisers: exactly parallel lines, a line
  along a circle's axis, or two coaxial whole circles. These are decided on
  exact expansions.
- **Undecided**, when the search could not separate two candidates or prove
  one alone. The reported pair is then the best found, and ``LowerBound`` is
  a certified lower bound on the minimum distance.

``Meets`` says the distance is within the resolution.

Two lines that are not parallel have a strictly convex :math:`\phi = |d|^2/2`,
so one minimiser, found by Newton steps on the parameters not held at an end
of their domains. A step that would leave a domain is cut where it first
meets the end, which keeps its direction, and a parameter already on that end
is held there while the other moves alone. Clamping the one parameter and not
the other is not enough: on nearly parallel segments :math:`\phi` is a long
narrow valley, and the clamped step need not descend. The same steps refine
the minimiser of every other pair.

Polynomial B-spline curves (and rational ones whose weights are all equal)
take part in the same branch and bound. Their bounds on the first three
derivatives' lengths are the largest poles of the derivative B-splines,
:math:`p (P_{i+1} - P_i) / (u_{i+p+1} - u_{i+1})` applied up to three
times, by the convex hull property; their reach is the farthest pole from
the centre of the poles' box. Those bounds are Lipschitz constants only
where the curve is twice continuously differentiable, so the search starts
from one box per pair of pieces between the knots of multiplicity at least
:math:`p - 1` (every interior knot below degree 3), and no box crosses one.
A cluster of leaves across such a knot is not proved: the answer is
``Undecided``, with ``LowerBound`` certified, as for a corner of the curve
nearest the other. A rational B-spline answers ``NotSupported``, and the
products of any B-spline's approach answer ``NotSupported`` as a status.
Two refinements of the proof serve every curve. Uniqueness is proved over
the hull of all the clusters, every minimiser lying in it: a flat
direction of phi spaces the surviving leaves a few widths apart, the slack pruning
some and keeping others, and the clusters they form are one candidate.
Clusters far apart still give a hull phi is not convex over, and stay
undecided. And a parameter at an end with no outward pull (a minimiser at
the end that would be stationary in the interior too) is no longer left
undecided: it is treated as free, and strict convexity over the hull
proves the minimiser unique.
``tests/intersect/SplineClosestApproachTests.cpp`` holds closed forms (a
parabola written as a quadratic Bézier against a line, a mirrored
parabola, a circle with an end minimum and with a tie between both ends, a
corner, a restricted domain) and an independent oracle (dense sampling,
then projected Newton's method) on random cubics with a double knot half
the time, against bounded lines, circles and other cubics: the lower bound
never exceeds the oracle's minimum, and a ``Unique`` answer attains it.

How the minimum is proved:

- **Two lines** form a convex quadratic, solved by projected Newton. Where
  the sine squared of their angle is below 2\ :sup:`-20` the Hessian's
  determinant is lost to cancellation: the whole lines' minimiser is then
  formed from exact determinants, and where the domains do not hold it, the
  best foot from an end of either domain. Nearest points so far out that
  their rounding exceeds the resolution are ``Undecided``.
- **A line and a conic, or two conics,** are searched by branch and bound on
  :math:`\varphi = |d|^2 / 2`. A box is pruned when the lower bound
  :math:`\varphi(c) - |\varphi_s| h_s - |\varphi_t| h_t - M_2 (h_s^2 + h_t^2) / 2`
  exceeds the best value found. :math:`M_2` bounds the Hessian through the
  curves' derivative bounds; a line's parameter is first cut to the window
  where its nearest points to the conic lie.
- ``LowerBound`` is the least bound over every box not pruned, those the
  budget left unsearched included, less the distance's rounding. A B-spline
  is searched moved to its poles' centre: far from the origin its
  coordinates' rounding would exceed what the pruning allows for.
  ``tests/intersect/ClosestApproachProofTests.cpp`` holds all three to closed
  forms and to the same curves near the origin.
- The surviving leaves form clusters, and the hull of all of them holds
  every minimiser. It holds a unique one when :math:`\varphi`'s Hessian
  over the free parameters outweighs a bound on its third derivatives out
  to the hull's farthest corner. A parameter is not free when the minimum
  rests on an end that pushes it outward by more than the gradient can
  change over the hull; an end without that pull leaves it free.

  When the hull is too wide for that, it is searched again with finer
  leaves.

``ClosestApproachJvp`` and ``ClosestApproachVjp`` take a ``CurveBindings`` per
curve: a line's ``LineBinding``\ s or a conic's ``ConicBinding``\ s, frame
fixed. At an interior minimiser the parameters solve
:math:`G = (d \cdot A', -d \cdot B') = 0`, so a design change moves them by
:math:`H z' = -G_p p'` with

.. math::

   H = \begin{pmatrix} A' \cdot A' + d \cdot A'' & -A' \cdot B' \\
                        -A' \cdot B' & B' \cdot B' - d \cdot B'' \end{pmatrix},
   \qquad
   G_p = \big((A_p - B_p) \cdot A' + d \cdot A'_p,\;
              -(A_p - B_p) \cdot B' - d \cdot B'_p\big).

A parameter at an end is held there and the other solves its own equation.
The twelve values, ``ClosestApproachValues``, are :math:`A(s)'`,
:math:`B(t)'`, :math:`s'`, :math:`t'`, :math:`d'` and
:math:`|d|' = \hat d \cdot d'`. They are linear in each binding's rate, so
the reverse product pairs the adjoint with each binding's twelve values.

The statuses follow the addendum:

- a proved set of minimisers: ``Nondifferentiable``;
- curves that meet: ``Nondifferentiable``;
- an undecided minimiser: ``Indeterminate``;
- an end whose one-sided gradient is within rounding of zero:
  ``Nondifferentiable``, since the minimiser may leave the end;
- a singular Hessian: ``Indeterminate``;
- ``NearEvent`` when the smaller eigenvalue of the normalised Hessian, or an
  end's normalised gradient, is below ``NearEventSine``;
- ``Valid`` otherwise.

The tests (``tests/intersect/ClosestApproachTests.cpp``) check:

- **Closed forms.**

  - Two skew lines: the gap lengthens by one when :math:`B` rises; :math:`s`
    follows :math:`B` along :math:`x`; tilting :math:`A` up gives
    :math:`s' = 2`.
  - The unit circle and the vertical line through :math:`(3, 0, 0)`:
    :math:`|d|^2 = 10 - 6\cos t`. A growing radius shortens the gap by one,
    and moving the line along :math:`y` gives :math:`t' = 1/3`.
  - Minima at a segment's end, :math:`|d|' = 1 / \sqrt 5`, and at an arc's
    end, :math:`|d|' = 1 / \sqrt{10}`.

- **An independent oracle.** A dense grid, a line's parameter taken as each
  sample's foot, then projected Newton's method in ``long double``. The
  tolerances are sized by both types' epsilons, since ``long double`` is
  ``double`` on some platforms.
- **Metamorphic relations:** exchange, rigid motion, reversal and scaling. A
  transformed case whose borderline proof fails must still bracket the
  distance.
- **The products:** second-order Taylor decay and the adjoint identity.
- **Every status**, and the input refused.

Branch points of two surfaces
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Where two surfaces meet in a curve, a point has four unknowns,
:math:`z = (u_A, v_A, u_B, v_B)`, and only three equations,
:math:`S_A(u_A, v_A) - S_B(u_B, v_B) = 0`: it can slide along the branch.
The fourth equation is a tracking constraint, and Stereon uses the normal
plane:

.. math::

   T \cdot \bigl(S_A(u_A, v_A) - X_0\bigr) = 0,

where :math:`X_0` and :math:`T` are the branch's point and unit tangent at
the sample's parameter :math:`t`, the shared edge parameter of ADR-0009. As
the geometry moves, the point stays in the plane through :math:`X_0` normal
to the branch, so :math:`T \cdot \dot x = 0`. The constraint is geometric:
it does not depend on either surface's parametrisation, unlike holding one
pcurve coordinate fixed, and it is well conditioned wherever the branch is
transverse. With the rows
:math:`[S_{A,u}, S_{A,v}, -S_{B,u}, -S_{B,v}]` and
:math:`[T \cdot S_{A,u}, T \cdot S_{A,v}, 0, 0]`,

.. math::

   F_z \dot z = \begin{pmatrix} S_{B,p} \dot p - S_{A,p} \dot p \\
                -T \cdot S_{A,p} \dot p \end{pmatrix}, \qquad
   \dot x = S_{A,p} \dot p + S_{A,u} \dot u_A + S_{A,v} \dot v_A .

:math:`F_z` is singular where the surfaces are tangent or where the branch
lies in its own tracking plane. The conditioning is
:math:`|T \cdot (\hat n_A \times \hat n_B)|`, the sine of the angle between
the surfaces when :math:`T` follows the branch.

A branch's curves are fitted, within its certified ``Bound``, so a sample
is first refined onto both surfaces. Newton's method on the four equations
starts from the branch's pcurves at :math:`t`. The refined point must lie on
both surfaces and in the tracking plane to rounding. It must also lie
within :math:`2(\text{Bound} + \text{rounding}) / \sin\theta` of
:math:`X_0`; otherwise the result came from other geometry and is
``InvalidInput``.

``Linearize(a, b, branch, t)`` exposes the refined point, its parameters,
the residual, :math:`T`, the four partials, the conditioning and the
status. ``IntersectJvp`` and ``IntersectVjp`` take the result, a
``SurfaceBinding`` list for each surface and a list of ``BranchSample``
values (a branch's index and a parameter in its range). Any parameter of
the branch's ``Range`` is a sample, also on a closed branch whose range
runs past the base turn of its circle or ellipse, as a plane's ellipse on
a cylinder cut at the cylinder's seam does: a periodic curve is defined at
every parameter. One parameter may move both surfaces. Each sample gives seven values, ``BranchPointValues``:
:math:`\dot x` (three), then :math:`\dot u_A`, :math:`\dot v_A`,
:math:`\dot u_B` and :math:`\dot v_B`. The 4 × 4 system is solved by
Gaussian elimination with partial pivoting, transposed for the VJP.

=========================================  ============================================
Sample                                     Status
=========================================  ============================================
on a certified ``Crossing`` branch         ``Valid``, or ``NearEvent`` below
                                           ``NearEventSine``
on a ``Tangential`` or ``Overlap`` branch  ``Nondifferentiable``: the branch splits or
                                           vanishes as the surfaces move
any sample of a result with an overlap     ``Nondifferentiable``
on an uncertified branch                   ``Indeterminate``: also the unbounded line of
                                           two whole planes, which has no ``Bound``;
                                           the same planes cut over boxes have both
                                           products
at a pole of either surface's parameters   ``Indeterminate``
at a node of the result                    ``Nondifferentiable``: a candidate event,
                                           not a point that moves
=========================================  ============================================

Which pairs of types have both products is tested as a matrix
(``tests/intersect/SensitivityMatrixTests.cpp``): the six curve types
against the seven surface types, and the 49 ordered pairs of surface types
at a branch point, each on a regular crossing and in every binding either
operand has. ``tests/intersect/PlanarSensitivityMatrixTests.cpp`` does the
same for the 36 ordered pairs of plane curve types. The forward product is
compared with the primal result on moved geometry, and the reverse product
with the forward one's transpose.

.. note::

   The status does not warn about a badly parametrised surface. Where a
   B-spline surface's :math:`S_u` and :math:`S_v` are almost parallel, a product
   can be ``Valid`` although the rates of :math:`u` and :math:`v` are badly
   conditioned, and ``Conditioning`` does not show it. This holds for
   curve–surface points too. It is a known limit of v0.2.

A *node* is a point where the surfaces are tangent and two branches cross.
The handlers end four branches there: two equal cylinders whose axes meet
(two ellipses through two nodes), and a transverse node of two B-spline
surfaces, on a knot line or a seam or not (#337). At a seam or a cut only
two ends meet, so a node is read from the result: an end of a
certified branch where three or more such ends coincide, each within its
branch's ``Bound`` and a rounding budget of the others. A sample is at the
node when its point lies within its own branch's ``Bound`` of it. There the
system above is singular whatever tracking constraint is chosen, and a
generic change of either surface opens the node into two branches that no
longer meet (or that meet elsewhere): no point follows it, so it is a
candidate event in ADR-0054's sense, never ``Valid`` and never a
``NearEvent`` with values. A sample close to the node but not at it is a
regular point of one branch, whose conditioning decides between ``Valid``
and ``NearEvent`` as anywhere else. ``Linearize(a, b, branch, t)`` sees one
branch and so cannot tell a node from a branch's end at a seam;
``Linearize(a, b, intersection, sample)`` reads the whole result, as
``IntersectJvp`` and ``IntersectVjp`` do. The tests
(``tests/intersect/NodeLinearizationTests.cpp``) hold every branch end of
the two equal cylinders of radius 3 and of a saddle crossing a plane, in
both orders, against the closed-form nodes :math:`(0, \pm 3, 0)` and
:math:`(1/2, 1/2, 0)`. The circle of a plane and a sphere, cut at the
sphere's seam, keeps its derivatives at every end.

Both surfaces must be planes, cylinders, cones, spheres, tori,
ellipsoids or B-spline surfaces, whose poles and weights bind as above, so
the branches of the generic SSI have products too; other pairs answer
``NotSupported``. Two crossing bilinear patches, one flat, are checked
against the closed form of raising the flat one's corner pole. The tests check the forward product against
a closed form. A plane at height :math:`h` cuts a sphere of radius
:math:`R` in a circle of radius :math:`\rho = \sqrt{R^2 - h^2}`, whose
point moves radially by :math:`(R \dot R - h \dot h) / \rho` and up by
:math:`\dot h`. They also check the second-order Taylor decay on random
planes through spheres, planes across cylinders and cylinders through
spheres, the last one traced and certified, not exact. The moved point is
found in the same tracking plane and held there, and on both moved
surfaces, to rounding. Further tests check the transpose identity, the
statuses of a tangential branch, an overlap and an uncertified branch, and
the refusal of stale results.

Branch points take the surfaces' rotations exactly as curve–surface points
do. Turning the plane :math:`z = h` about its ``XAxis`` gives
:math:`z - h = \omega y` (about its ``YAxis``, :math:`-\omega x`). The
sample :math:`(x, y, h)` then moves in its tracking plane by
:math:`a \hat r + b \hat z`, with :math:`b = y` (or :math:`-x`) from the
plane and :math:`\rho a + h b = 0` from the sphere. About its normal the
plane only turns in itself: no point moves, and its :math:`(u, v)` moves by
:math:`(y, -x)`. The sphere turned about its centre moves no sample. The
Taylor and transpose properties run on every random case with both frames
turning.

.. _howto-cppad:

The AD backend: CppAD
---------------------

CppAD is Stereon's production AD backend (ADR-0045). ``CppAD::AD<double>``
satisfies ``Stereon::Scalar``, so the scalar-generic evaluators take it
unchanged: poles, weights and transform parameters become active, while knots
and parameters stay ``double``. Their branches depend on knots and parameters
only, so a tape recorded once holds for every value of the active inputs.

.. code-block:: cpp

   std::vector<CppAD::AD<double>> x = /* poles, then weights */;
   CppAD::Independent(x);
   Stereon::BasicBSplineCurve<CppAD::AD<double>, 3> active{curve.Degree, curve.Knots, {}, {}};
   // ... fill active.Poles and active.Weights from x ...
   std::vector<CppAD::AD<double>> y = /* x, y, z of Eval(active, t) for each t */;
   CppAD::ADFun<double> f(x, y);
   const std::vector<double> jacobian = f.Jacobian(x0);

CppAD is EPL-2.0, so under ADR-0008 it is an optional adapter: no kernel
library links or includes it, and ``tools/check_dependencies.py`` enforces
that. Configuring with ``-DSTEREON_WITH_CPPAD=ON`` fetches the pinned release
and builds ``stereon_cppad_tests`` (``tests/ad/CppADTests.cpp``), which checks
CppAD's Jacobians of curve and surface points and of a composed rigid motion
against closed forms and against forward-mode duals, and checks that
``EvalJvp`` and ``EvalVjp`` equal CppAD's forward and reverse modes. An application that
tapes Stereon's evaluators links CppAD itself, under CppAD's licence.
