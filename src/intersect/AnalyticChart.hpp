// SPDX-FileCopyrightText: 2026 Onur Tuncer and Stereon contributors
// SPDX-License-Identifier: MPL-2.0
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

// An analytic surface as Bezier patches, so that the generic search settles
// its tangencies with a B-spline surface (ADR-0010; v0.2 acceptance ledger,
// blocker 7). Included once, in GenericSSI.cpp, after Implicit.hpp and the
// search's own parts; it is a part of that unit kept in its own file.
//
// The chart. Each of the surface's parameters is either a length, kept as
// it is, or an angle, cut into quarter turns. Over a quarter turn
// [t0, t0 + pi/2] the unit circle is the rational quadratic with
// homogeneous poles
//     (cos t0, sin t0, 1), (cos tm, sin tm, cos(pi/4)), (cos t1, sin t1, 1),
// tm = t0 + pi/4 and t1 = t0 + pi/2, exactly: at the chart parameter
// k + sigma of the k-th quarter, sigma in [0, 1],
//     tan((t - tm) / 2) = T (2 sigma - 1),  T = tan(pi/8).
// (With t linear in sigma from -T to T, the circle (1 - t^2, 2 t, 1 + t^2)
// has Bernstein coefficients whose weights are 1 + T^2, 1 - T^2, 1 + T^2,
// in ratio cos(pi/4).) The plane, cylinder, cone, sphere, torus and
// ellipsoid are rational tensor products of such arcs and of lines in their
// own frame, and each homogeneous pole is a sum of products of the frame's
// doubles and the arcs' poles. Every pole is enclosed in interval
// arithmetic, the arcs' with the sine and cosine enclosed over the angles
// t0 + k pi/4 with pi enclosed, so each patch holds the surface as given
// (the mathematical surface of its doubles, Implicit.hpp) at exactly its
// own parameters under the map above, and every proof the search makes over
// the patches holds for that surface.
//
// Across a quarter turn's end the chart is C^1: dt / dsigma is
// 4 T / (1 + T^2) at both ends of every quarter, so the surface has the same
// first partials on both sides of every join, and no join is a crease
// (TangentPieces.hpp). A full turn closes the chart.
//
// The lengths. A plane's two parameters, and the length along a cylinder's
// or cone's axis, are bounded by where the surface can come within the
// tolerance of the B-spline's net: such a point lies in the net's box
// widened by the tolerance, and its parameters there are enclosed in
// interval arithmetic (the plane's by its Gram system, the length along the
// axis by the projection on the axis, which is orthogonal to both frame
// vectors exactly). The chart reaches past that by a margin, so nothing it
// leaves out comes within the tolerance of the B-spline, and no branch ends
// on its artificial sides.
//
// What is marched. The branches are marched on the nominal B-spline of the
// chart, its poles the middles of the enclosures, and their pcurves are
// taken to the surface's own parameters by the map above. Each branch is
// then certified against the analytic surface itself (CertifyDeviation),
// never the nominal one, so the bound returned is the surface's.

namespace Stereon::Detail {
namespace {

// --- One parameter ---------------------------------------------------------

/// One of the surface's parameters in the chart: an angle in equal spans
/// from Start, chart [0, Spans], or a length over Requested, chart [0, 1]
/// affinely, so that the chart's parameters do not grow with the scale.
struct ChartAxis {
    bool Angle = false;
    /// Angle: the surface's angle at chart 0, enclosed and nominal.
    Interval StartAt;
    double Start = 0.0;
    /// Angle: each span's angle, enclosed and nominal.
    Interval Step;
    double StepNominal = 0.0;
    /// How many spans; a length is one.
    std::size_t Spans = 1;
    /// The chart's own domain.
    Interval Own;
    /// The part of it searched.
    Interval Searched;
    /// The surface's parameters searched, which the map brings values into.
    Interval Requested;
    /// Angle: a full turn, the chart closed.
    bool Closed = false;
};

/// The map from the chart to the surface's own parameters.
struct ChartMap {
    ChartAxis U;
    ChartAxis V;
};

/// pi enclosed: the double nearest it, one step each way.
[[nodiscard]] Interval PiEnclosure()
{
    constexpr double pi = std::numbers::pi;
    return {std::nextafter(pi, 0.0), std::nextafter(pi, 4.0)};
}

/// The surface's angle at a chart parameter, in doubles, before it is
/// brought into the request: tan((t - tm) / 2) = tan(step / 4) (2 sigma - 1).
[[nodiscard]] double AngleAt(const ChartAxis& a, const double s)
{
    const double last = static_cast<double>(a.Spans - 1);
    const double k = std::clamp(std::floor(s), 0.0, last);
    const double sigma = s - k;
    const double middle = a.Start + (k + 0.5) * a.StepNominal;
    return middle + 2.0 * std::atan(std::tan(0.25 * a.StepNominal) * (2.0 * sigma - 1.0));
}

/// A length's value at a chart parameter, in doubles, clamped into the
/// request.
[[nodiscard]] double LengthAt(const ChartAxis& a, const double s)
{
    const double lo = a.Requested.GetLower();
    const double hi = a.Requested.GetUpper();
    return std::clamp(lo + s * (hi - lo), lo, hi);
}

/// The surface's parameter at a chart parameter, clamped into the request.
/// A closed chart rotated off the request's start runs past its end; those
/// angles are a turn less.
[[nodiscard]] double SurfaceParameter(const ChartAxis& a, const double s)
{
    if (!a.Angle) {
        return LengthAt(a, s);
    }
    double t = AngleAt(a, s);
    if (a.Closed && t > a.Requested.GetUpper()) {
        t -= CirclePeriod;
    }
    return std::clamp(t, a.Requested.GetLower(), a.Requested.GetUpper());
}

/// Analytic parameters of a chart point, both axes (`SurfaceParameter`).
[[nodiscard]] Point2 SurfaceParameters(const ChartMap& m, const Point2& s)
{
    return {SurfaceParameter(m.U, s.X), SurfaceParameter(m.V, s.Y)};
}

/// One parameter of a polyline's vertices taken to the surface's: kept in
/// the request as a whole, a turn less when a closed chart rotated off the
/// request's start runs past its end; nothing when the vertices straddle
/// the surface's seam, which a pcurve kept continuous cannot cross.
[[nodiscard]] std::optional<std::vector<double>> SurfaceValues(const ChartAxis& a,
                                                               const std::vector<double>& chart)
{
    const double lo = a.Requested.GetLower();
    const double hi = a.Requested.GetUpper();
    std::vector<double> out;
    out.reserve(chart.size());
    for (const double s : chart) {
        out.push_back(a.Angle ? AngleAt(a, s) : LengthAt(a, s));
    }
    if (a.Angle && a.Closed && !out.empty()) {
        const auto [low, high] = std::ranges::minmax(out);
        const double slack = 0x1p-40 * (1.0 + std::abs(hi));
        if (high > hi + slack) {
            if (low - CirclePeriod < lo - slack) {
                return std::nullopt;
            }
            for (double& t : out) {
                t -= CirclePeriod;
            }
        }
    }
    for (double& t : out) {
        t = std::clamp(t, lo, hi);
    }
    return out;
}

/// The chart parameter of a surface's angle, in doubles.
[[nodiscard]] double ChartParameter(const ChartAxis& a, const double t)
{
    if (!a.Angle) {
        return (t - a.Requested.GetLower()) / (a.Requested.GetUpper() - a.Requested.GetLower());
    }
    const double last = static_cast<double>(a.Spans - 1);
    const double k = std::clamp(std::floor((t - a.Start) / a.StepNominal), 0.0, last);
    const double middle = a.Start + (k + 0.5) * a.StepNominal;
    return k + 0.5 * (std::tan(0.5 * (t - middle)) / std::tan(0.25 * a.StepNominal) + 1.0);
}

/// An angle over `range`. A full turn (an unbounded range is the turn from
/// 0) in four quarter turns from `eighths` eighths of a turn past its lower
/// end, so that the chart's seam and joins can be put off a contact. Anything less in an odd number
/// of equal spans of at most a quarter turn, so that its middle lies inside a span, the last
/// searched up to a little past the request's end.
[[nodiscard]] std::optional<ChartAxis> AngleAxis(const Interval& range, const int eighths)
{
    if (range.IsEmpty() || !(range.GetLower() < range.GetUpper())) {
        return std::nullopt;
    }
    const Interval turn = CylinderTurn(range);
    ChartAxis a;
    a.Angle = true;
    a.Requested = turn;
    const double width = turn.GetUpper() - turn.GetLower();
    if (width >= CirclePeriod) {
        const Interval quarter = PiEnclosure() / Interval{2.0};
        a.Spans = 4;
        a.Closed = true;
        a.Step = quarter;
        a.StepNominal = 0.5 * std::numbers::pi;
        const double k = static_cast<double>(eighths);
        a.StartAt = Interval{turn.GetLower()} + Interval{k} * quarter / Interval{2.0};
        a.Start = turn.GetLower() + k * (0.25 * std::numbers::pi);
        a.Own = Interval{0.0, 4.0};
        a.Searched = a.Own;
        return a;
    }
    const double quarters = std::ceil(width / (0.5 * std::numbers::pi));
    const double odd = std::floor(quarters / 2.0) * 2.0 + 1.0;
    a.Spans = static_cast<std::size_t>(odd);
    // The spans' angle a double a little past width / n: the chart covers
    // the request, and the map clamps back into it.
    a.StepNominal = std::nextafter(width / odd, 4.0);
    a.Step = Interval{a.StepNominal};
    a.StartAt = Interval{turn.GetLower()};
    a.Start = turn.GetLower();
    a.Own = Interval{0.0, odd};
    const double end = ChartParameter(a, turn.GetUpper());
    const double past = end + 16.0 * std::numeric_limits<double>::epsilon() * std::max(1.0, end);
    a.Searched = Interval{0.0, std::min(past, a.Own.GetUpper())};
    return a;
}

/// A length over `range`, met with `reach`, the stretch where the surface
/// may come within the tolerance of the B-spline, widened by a margin;
/// nothing when they do not meet. `reach` is bounded.
[[nodiscard]] std::optional<ChartAxis> LengthAxis(const Interval& range, const Interval& reach,
                                                  const double tolerance)
{
    if (reach.IsEmpty()) {
        return std::nullopt;
    }
    const double margin = 0.125 * (reach.GetUpper() - reach.GetLower()) + 16.0 * tolerance;
    const Interval wide{(Interval{reach.GetLower()} - Interval{margin}).GetLower(),
                        (Interval{reach.GetUpper()} + Interval{margin}).GetUpper()};
    const Interval own = Intersection(range, wide);
    if (own.IsEmpty() || !(own.GetLower() < own.GetUpper())) {
        return std::nullopt;
    }
    ChartAxis a;
    a.Own = Interval{0.0, 1.0};
    a.Searched = a.Own;
    a.Requested = own;
    return a;
}

/// One parameter's homogeneous components at the poles of its whole chart:
/// 2 Spans + 1 for an angle (cos, sin, weight), 2 for a length (value, -,
/// 1).
struct Components {
    std::vector<Interval> A;
    std::vector<Interval> B;
    std::vector<Interval> W;
};

/// Homogeneous components of an axis's poles: cosine and sine pairs with the
/// middle weight cos(Step/2) for an angle, an affine ramp for a length.
[[nodiscard]] Components ComponentsOf(const ChartAxis& a)
{
    Components c;
    if (!a.Angle) {
        c.A = {Interval{a.Requested.GetLower()}, Interval{a.Requested.GetUpper()}};
        c.B = {Interval{0.0}, Interval{0.0}};
        c.W = {Interval{1.0}, Interval{1.0}};
        return c;
    }
    const Interval half = a.Step / Interval{2.0};
    const Interval middleWeight = cos(IntervalScalar{half}).Value;
    for (std::size_t k = 0; k <= 2 * a.Spans; ++k) {
        // Pole k lies k half-spans from the start: the spans' ends at even
        // k, their middles at odd k. A middle pole is (cos tm, sin tm) at
        // weight cos(step / 2): the corner (cos tm, sin tm) / cos(step / 2),
        // homogeneous.
        const IntervalScalar angle{a.StartAt + Interval{static_cast<double>(k)} * half};
        c.A.push_back(cos(angle).Value);
        c.B.push_back(sin(angle).Value);
        c.W.push_back(k % 2 == 1 ? middleWeight : Interval{1.0});
    }
    return c;
}

/// The poles of a span of the chart along one parameter: 3 for an angle's
/// quarter, 2 for a length.
[[nodiscard]] std::size_t SpanPoles(const ChartAxis& a)
{
    return a.Angle ? 3 : 2;
}

/// Chart parameter interval of span k of an axis.
[[nodiscard]] Interval SpanOf(const ChartAxis& a, const std::size_t k)
{
    return a.Angle ? Interval{static_cast<double>(k), static_cast<double>(k + 1)} : a.Own;
}

// --- The surface's frame ----------------------------------------------------

/// The frame enclosed: the origin, X, Y and the axis X x Y (or its
/// negative), exactly as the surface defines it (FrameAxis).
struct ChartFrame {
    Bounds O;
    Bounds X;
    Bounds Y;
    Bounds Z;
};

/// Interval box of a point, each coordinate a degenerate interval.
[[nodiscard]] Bounds BoundsOf(const Point3& p)
{
    return {Interval{p.X}, Interval{p.Y}, Interval{p.Z}};
}

/// Interval box of a vector, each component a degenerate interval.
[[nodiscard]] Bounds BoundsOf(const Vec3& v)
{
    return {Interval{v.X}, Interval{v.Y}, Interval{v.Z}};
}

/// Interval frame from an origin and two axes; Z is their enclosed cross
/// product, negated for a left-handed frame.
[[nodiscard]] ChartFrame FrameOf(const Point3& origin, const Vec3& x, const Vec3& y,
                                 const bool rightHanded)
{
    const Bounds bx = BoundsOf(x);
    const Bounds by = BoundsOf(y);
    Bounds z = CrossOf(bx, by);
    if (!rightHanded) {
        z = {-z[0], -z[1], -z[2]};
    }
    return {BoundsOf(origin), bx, by, z};
}

/// The homogeneous pole of local homogeneous coordinates (x, y, z, w).
[[nodiscard]] HPoint WorldPole(const ChartFrame& f, const std::array<Interval, 4>& h)
{
    std::array<Interval, 3> out;
    for (std::size_t i = 0; i < out.size(); ++i) {
        out[i] = h[3] * f.O[i] + h[0] * f.X[i] + h[1] * f.Y[i] + h[2] * f.Z[i];
    }
    return {out[0], out[1], out[2], h[3]};
}

// --- The surfaces --------------------------------------------------------------
//
// With (Cu, Su, Wu) the u component at pole i and (Cv, Sv, Wv), or (Lv, -,
// Wv) for a length, the v component at pole j, the tensor product's
// homogeneous pole is, in the frame (x, y, z; w = Wu Wv):
//
//   plane      (Lu Wv, Lv Wu, 0)
//   cylinder   (r Cu Wv, r Su Wv, Lv Wu)
//   cone       (Cu rho, Su rho, cos a Lv Wu),  rho = R Wv + sin a Lv
//   sphere     (r Cu Cv, r Su Cv, r Wu Sv)
//   torus      (Cu rho, Su rho, r Wu Sv),      rho = R Wv + r Cv
//   ellipsoid  (A Cu Cv, B Su Cv, C Wu Sv)

/// The local homogeneous pole (x, y, z, w) of the components at (i, j).
using LocalPole = std::function<std::array<Interval, 4>(const Components&, std::size_t,
                                                        const Components&, std::size_t)>;

/// What the chart is made of: the frame, the two parameters and the
/// surface's local poles.
struct ChartPlan {
    ChartFrame Frame;
    ChartMap Map;
    LocalPole Local;
};

/// The net's box widened by `by` each way, outward-rounded.
[[nodiscard]] Bounds WidenedBy(const Bounds& b, const double by)
{
    const Interval w{-by, by};
    return {b[0] + w, b[1] + w, b[2] + w};
}

/// The length along the axis, (q - O) . Z / (Z . Z), over a box of points q.
[[nodiscard]] Interval AxisReach(const ChartFrame& f, const Bounds& box)
{
    return DotOf(MinusOf(box, f.O), f.Z) / DotOf(f.Z, f.Z);
}

/// Latitudes requested of a sphere-like chart, clipped to the pole band.
[[nodiscard]] Interval LatitudeOf(const Interval& requested)
{
    return Intersection(requested, Interval{-SpherePoleLatitude, SpherePoleLatitude});
}

/// Chart plan of a plane: lengths along its axes over the reach of the spline's box.
[[nodiscard]] Result<std::optional<ChartPlan>> PlanOf(const Plane& p, const Box2& box,
                                                      const Bounds& near, const double tolerance,
                                                      [[maybe_unused]] const int rotated)
{
    const ChartFrame f = FrameOf(p.Origin, p.XAxis, p.YAxis, true);
    // A point q of the plane is O + u X + v Y: its (u, v) solve the Gram
    // system, by Cramer's rule over the box.
    const Bounds d = MinusOf(near, f.O);
    const Interval xx = DotOf(f.X, f.X);
    const Interval xy = DotOf(f.X, f.Y);
    const Interval yy = DotOf(f.Y, f.Y);
    const Interval dx = DotOf(d, f.X);
    const Interval dy = DotOf(d, f.Y);
    const Interval det = xx * yy - xy * xy;
    if (!(det.GetLower() > 0.0)) {
        return Fail(ErrorCode::IntersectionFailed,
                    "BSpline x analytic: the plane's frame is not proved independent");
    }
    const std::optional<ChartAxis> u = LengthAxis(box.X, (dx * yy - dy * xy) / det, tolerance);
    const std::optional<ChartAxis> v = LengthAxis(box.Y, (dy * xx - dx * xy) / det, tolerance);
    if (!u || !v) {
        return std::optional<ChartPlan>{};
    }
    return std::optional<ChartPlan>{ChartPlan{
        f,
        {*u, *v},
        [](const Components& cu, const std::size_t i, const Components& cv, const std::size_t j) {
            return std::array{cu.A[i] * cv.W[j], cv.A[j] * cu.W[i], Interval{0.0},
                              cu.W[i] * cv.W[j]};
        }}};
}

/// Chart plan of a cylinder: angle about its axis by height along it.
[[nodiscard]] Result<std::optional<ChartPlan>> PlanOf(const Cylinder& c, const Box2& box,
                                                      const Bounds& near, const double tolerance,
                                                      [[maybe_unused]] const int rotated)
{
    const ChartFrame f = FrameOf(c.Origin, c.XAxis, c.YAxis, c.RightHanded);
    const std::optional<ChartAxis> u = AngleAxis(box.X, rotated);
    const std::optional<ChartAxis> v = LengthAxis(box.Y, AxisReach(f, near), tolerance);
    if (!u || !v) {
        return std::optional<ChartPlan>{};
    }
    const Interval r{c.Radius};
    return std::optional<ChartPlan>{ChartPlan{
        f,
        {*u, *v},
        [r](const Components& cu, const std::size_t i, const Components& cv, const std::size_t j) {
            return std::array{r * cu.A[i] * cv.W[j], r * cu.B[i] * cv.W[j], cv.A[j] * cu.W[i],
                              cu.W[i] * cv.W[j]};
        }}};
}

/// Chart plan of a cone: angle about its axis by distance along the generator;
/// refused if the half-angle's cosine is not proved positive.
[[nodiscard]] Result<std::optional<ChartPlan>> PlanOf(const Cone& c, const Box2& box,
                                                      const Bounds& near, const double tolerance,
                                                      [[maybe_unused]] const int rotated)
{
    const ChartFrame f = FrameOf(c.Origin, c.XAxis, c.YAxis, c.RightHanded);
    const Interval sine = sin(IntervalScalar{c.SemiAngle}).Value;
    const Interval cosine = cos(IntervalScalar{c.SemiAngle}).Value;
    if (!(cosine.GetLower() > 0.0)) {
        return Fail(ErrorCode::IntersectionFailed,
                    "BSpline x analytic: the cone's half-angle is not proved below a right angle");
    }
    const std::optional<ChartAxis> u = AngleAxis(box.X, rotated);
    const std::optional<ChartAxis> v = LengthAxis(box.Y, AxisReach(f, near) / cosine, tolerance);
    if (!u || !v) {
        return std::optional<ChartPlan>{};
    }
    const Interval r{c.Radius};
    return std::optional<ChartPlan>{ChartPlan{
        f,
        {*u, *v},
        [=](const Components& cu, const std::size_t i, const Components& cv, const std::size_t j) {
            const Interval rho = r * cv.W[j] + sine * cv.A[j];
            return std::array{cu.A[i] * rho, cu.B[i] * rho, cosine * cv.A[j] * cu.W[i],
                              cu.W[i] * cv.W[j]};
        }}};
}

/// Chart plan of a sphere: longitude by latitude within the pole band.
[[nodiscard]] Result<std::optional<ChartPlan>> PlanOf(const Sphere& s, const Box2& box,
                                                      const Bounds&, const double,
                                                      [[maybe_unused]] const int rotated)
{
    const ChartFrame f = FrameOf(s.Center, s.XAxis, s.YAxis, s.RightHanded);
    const std::optional<ChartAxis> u = AngleAxis(box.X, rotated);
    const std::optional<ChartAxis> v = AngleAxis(LatitudeOf(box.Y), rotated);
    if (!u || !v) {
        return std::optional<ChartPlan>{};
    }
    const Interval r{s.Radius};
    return std::optional<ChartPlan>{ChartPlan{
        f,
        {*u, *v},
        [r](const Components& cu, const std::size_t i, const Components& cv, const std::size_t j) {
            return std::array{r * cu.A[i] * cv.A[j], r * cu.B[i] * cv.A[j], r * cu.W[i] * cv.B[j],
                              cu.W[i] * cv.W[j]};
        }}};
}

/// Chart plan of a torus: longitude by tube angle.
[[nodiscard]] Result<std::optional<ChartPlan>> PlanOf(const Torus& t, const Box2& box,
                                                      const Bounds&, const double,
                                                      [[maybe_unused]] const int rotated)
{
    const ChartFrame f = FrameOf(t.Center, t.XAxis, t.YAxis, t.RightHanded);
    const std::optional<ChartAxis> u = AngleAxis(box.X, rotated);
    const std::optional<ChartAxis> v = AngleAxis(box.Y, rotated);
    if (!u || !v) {
        return std::optional<ChartPlan>{};
    }
    const Interval big{t.MajorRadius};
    const Interval small{t.MinorRadius};
    return std::optional<ChartPlan>{ChartPlan{
        f,
        {*u, *v},
        [=](const Components& cu, const std::size_t i, const Components& cv, const std::size_t j) {
            const Interval rho = big * cv.W[j] + small * cv.A[j];
            return std::array{cu.A[i] * rho, cu.B[i] * rho, small * cu.W[i] * cv.B[j],
                              cu.W[i] * cv.W[j]};
        }}};
}

/// Chart plan of an ellipsoid: longitude by latitude within the pole band,
/// poles scaled by the three semi-axes.
[[nodiscard]] Result<std::optional<ChartPlan>> PlanOf(const Ellipsoid& e, const Box2& box,
                                                      const Bounds&, const double,
                                                      [[maybe_unused]] const int rotated)
{
    const ChartFrame f = FrameOf(e.Center, e.XAxis, e.YAxis, e.RightHanded);
    const std::optional<ChartAxis> u = AngleAxis(box.X, rotated);
    const std::optional<ChartAxis> v = AngleAxis(LatitudeOf(box.Y), rotated);
    if (!u || !v) {
        return std::optional<ChartPlan>{};
    }
    const Interval a{e.A};
    const Interval b{e.B};
    const Interval c{e.C};
    return std::optional<ChartPlan>{ChartPlan{
        f,
        {*u, *v},
        [=](const Components& cu, const std::size_t i, const Components& cv, const std::size_t j) {
            return std::array{a * cu.A[i] * cv.A[j], b * cu.B[i] * cv.A[j], c * cu.W[i] * cv.B[j],
                              cu.W[i] * cv.W[j]};
        }}};
}

// --- A sphere-like surface charted about another axis --------------------------
//
// The sphere and the ellipsoid are the image of the unit sphere under
// q -> O + x A X + y B Y + z C Z. Any parametrisation of the unit sphere
// gives the same surface under that map, so charting the unit sphere with
// its poles on the x axis, (x, y, z) = (sin v, cos v cos u, cos v sin u),
// encloses exactly the surface the own chart does, from the same enclosed
// frame vectors taken in the order (Y, Z, X): a contact at a pole of the
// surface's own parametrisation, where the own chart is singular, is at a
// regular point of this one. Its parameters are not the surface's, so it
// settles isolated contacts only, whose parameters are found from their
// points (OwnParameters); a branch found on it is refused.

/// The frame with its vectors in the order (Y, Z, X).
[[nodiscard]] ChartFrame Cycled(const ChartFrame& f)
{
    return {f.O, f.Y, f.Z, f.X};
}

/// The whole of a sphere-like surface as longitude by latitude about its
/// X axis: the local pole scaled by the semi-axes along (Y, Z, X).
[[nodiscard]] std::optional<ChartPlan> AboutXPlan(const ChartFrame& own, const Box2& whole,
                                                  const std::array<Interval, 3>& semi,
                                                  const int rotated)
{
    const std::optional<ChartAxis> u = AngleAxis(whole.X, rotated);
    const std::optional<ChartAxis> v = AngleAxis(LatitudeOf(whole.Y), rotated);
    if (!u || !v) {
        return std::nullopt;
    }
    return ChartPlan{Cycled(own),
                     {*u, *v},
                     [semi](const Components& cu, const std::size_t i, const Components& cv,
                            const std::size_t j) {
                         return std::array{semi[1] * cu.A[i] * cv.A[j], semi[2] * cu.B[i] * cv.A[j],
                                           semi[0] * cu.W[i] * cv.B[j], cu.W[i] * cv.W[j]};
                     }};
}

/// A sphere-like surface about its X axis: the plan of its chart, and the
/// surface whose own parametrisation that chart follows, in doubles, for
/// the check of the chart's construction (Consistent).
struct AboutX {
    ChartPlan Plan;
    Surface Follows;
};

/// A sphere about its X axis: every semi-axis its radius.
[[nodiscard]] std::optional<AboutX> AboutXOf(const Sphere& s, const int rotated)
{
    const Interval r{s.Radius};
    std::optional<ChartPlan> plan = AboutXPlan(FrameOf(s.Center, s.XAxis, s.YAxis, s.RightHanded),
                                               Domain(s), {r, r, r}, rotated);
    if (!plan) {
        return std::nullopt;
    }
    return AboutX{std::move(*plan),
                  Surface{Sphere{s.Center, s.Radius, s.YAxis, Axis(s), s.RightHanded}}};
}

/// An ellipsoid about its X axis: the surface it follows has the
/// semi-axes (B, C, A) along (Y, Z, X).
[[nodiscard]] std::optional<AboutX> AboutXOf(const Ellipsoid& e, const int rotated)
{
    std::optional<ChartPlan> plan =
        AboutXPlan(FrameOf(e.Center, e.XAxis, e.YAxis, e.RightHanded), Domain(e),
                   {Interval{e.A}, Interval{e.B}, Interval{e.C}}, rotated);
    if (!plan) {
        return std::nullopt;
    }
    return AboutX{std::move(*plan),
                  Surface{Ellipsoid{e.Center, e.B, e.C, e.A, e.YAxis, Axis(e), e.RightHanded}}};
}

/// The longitude and latitude, in a sphere-like surface's own
/// parametrisation, of a point near it: of its radial projection, in
/// doubles. At a pole the longitude is the domain's lower end.
[[nodiscard]] Point2 SphereLikeParameters(const Point3& centre, const std::array<Vec3, 3>& frame,
                                          const std::array<double, 3>& semi, const Box2& domain,
                                          const Point3& p)
{
    const Vec3 d = p - centre;
    const double x = Dot(d, frame[0]) / semi[0];
    const double y = Dot(d, frame[1]) / semi[1];
    const double z = Dot(d, frame[2]) / semi[2];
    double u = std::atan2(y, x);
    if (u < domain.X.GetLower()) {
        u += 2.0 * std::numbers::pi;
    }
    const double v = std::atan2(z, std::hypot(x, y));
    return {std::clamp(u, domain.X.GetLower(), domain.X.GetUpper()),
            std::clamp(v, domain.Y.GetLower(), domain.Y.GetUpper())};
}

/// A sphere's own parameters of a point near it.
[[nodiscard]] Point2 OwnParameters(const Sphere& s, const Point3& p)
{
    return SphereLikeParameters(s.Center, {s.XAxis, s.YAxis, Axis(s)},
                                {s.Radius, s.Radius, s.Radius}, Domain(s), p);
}

/// An ellipsoid's own parameters of a point near it.
[[nodiscard]] Point2 OwnParameters(const Ellipsoid& e, const Point3& p)
{
    return SphereLikeParameters(e.Center, {e.XAxis, e.YAxis, Axis(e)}, {e.A, e.B, e.C}, Domain(e),
                                p);
}

// --- The chart ----------------------------------------------------------------

/// The analytic surfaces, as values.
using AnalyticSurface = std::variant<Plane, Cylinder, Cone, Sphere, Torus, Ellipsoid>;

/// The surface as one of the analytic types; nothing for any other.
[[nodiscard]] std::optional<AnalyticSurface> AnalyticOf(const Surface& s)
{
    if (const Plane* p = s.Target<Plane>()) {
        return AnalyticSurface{*p};
    }
    if (const Cylinder* c = s.Target<Cylinder>()) {
        return AnalyticSurface{*c};
    }
    if (const Cone* k = s.Target<Cone>()) {
        return AnalyticSurface{*k};
    }
    if (const Sphere* g = s.Target<Sphere>()) {
        return AnalyticSurface{*g};
    }
    if (const Torus* t = s.Target<Torus>()) {
        return AnalyticSurface{*t};
    }
    if (const Ellipsoid* e = s.Target<Ellipsoid>()) {
        return AnalyticSurface{*e};
    }
    return std::nullopt;
}

/// The point the surface is placed at: its origin or centre.
[[nodiscard]] Point3 PlaceOf(const AnalyticSurface& e)
{
    return std::visit(
        [](const auto& g) {
            if constexpr (requires { g.Origin; }) {
                return g.Origin;
            } else {
                return g.Center;
            }
        },
        e);
}

/// The surface moved by -shift: only its place changes, exactly when each
/// coordinate's difference is a double (the caller checks).
[[nodiscard]] AnalyticSurface MovedBy(AnalyticSurface e, const Vec3& shift)
{
    std::visit(
        [&](auto& g) {
            if constexpr (requires { g.Origin; }) {
                g.Origin = {g.Origin.X - shift.X, g.Origin.Y - shift.Y, g.Origin.Z - shift.Z};
            } else {
                g.Center = {g.Center.X - shift.X, g.Center.Y - shift.Y, g.Center.Z - shift.Z};
            }
        },
        e);
    return e;
}

/// The analytic surface held in the variant, as a Surface.
[[nodiscard]] Surface SurfaceOf(const AnalyticSurface& e)
{
    return std::visit([](const auto& g) { return Surface{g}; }, e);
}

/// The analytic surface's patches over the searched part of its chart, the
/// nominal B-spline of the whole chart, and the map to its parameters.
struct AnalyticChart {
    Atlas Patches;
    BSplineSurface Nominal;
    ChartMap Map;
};

/// The knots of one parameter's chart: double knots between quarter turns.
[[nodiscard]] std::vector<double> ChartKnots(const ChartAxis& a)
{
    if (!a.Angle) {
        return {a.Own.GetLower(), a.Own.GetLower(), a.Own.GetUpper(), a.Own.GetUpper()};
    }
    std::vector<double> knots{0.0, 0.0, 0.0};
    for (std::size_t k = 1; k < a.Spans; ++k) {
        knots.insert(knots.end(), 2, static_cast<double>(k));
    }
    knots.insert(knots.end(), 3, static_cast<double>(a.Spans));
    return knots;
}

/// The nominal B-spline: every pole the middle of its enclosure.
[[nodiscard]] Result<BSplineSurface> NominalOf(const ChartPlan& plan, const Components& cu,
                                               const Components& cv)
{
    std::vector<Point3> poles;
    std::vector<double> weights;
    for (std::size_t i = 0; i < cu.W.size(); ++i) {
        for (std::size_t j = 0; j < cv.W.size(); ++j) {
            const HPoint h = WorldPole(plan.Frame, plan.Local(cu, i, cv, j));
            poles.push_back(Middle(CartesianOf(h)));
            weights.push_back(Midpoint(h.W));
        }
    }
    return MakeBSplineSurface(plan.Map.U.Angle ? 2 : 1, plan.Map.V.Angle ? 2 : 1,
                              ChartKnots(plan.Map.U), ChartKnots(plan.Map.V), std::move(poles),
                              std::move(weights));
}

/// The enclosed patch of the quarter (or length) spans (ku, kv).
[[nodiscard]] Patch SpanPatch(const ChartPlan& plan, const Components& cu, const Components& cv,
                              const std::size_t ku, const std::size_t kv)
{
    const std::size_t pu = SpanPoles(plan.Map.U);
    const std::size_t pv = SpanPoles(plan.Map.V);
    const std::size_t firstU = plan.Map.U.Angle ? 2 * ku : 0;
    const std::size_t firstV = plan.Map.V.Angle ? 2 * kv : 0;
    Net net{pu, pv, {}};
    for (std::size_t i = 0; i < pu; ++i) {
        for (std::size_t j = 0; j < pv; ++j) {
            net.Poles.push_back(WorldPole(plan.Frame, plan.Local(cu, firstU + i, cv, firstV + j)));
        }
    }
    return MakePatch(Box2{SpanOf(plan.Map.U, ku), SpanOf(plan.Map.V, kv)}, std::move(net));
}

/// Interval rational Bezier patches of a plan, clipped to the spline's box,
/// with the nominal B-spline the marcher follows.
[[nodiscard]] Result<AnalyticChart> ChartOf(const ChartPlan& plan)
{
    const Components cu = ComponentsOf(plan.Map.U);
    const Components cv = ComponentsOf(plan.Map.V);
    STEREON_TRY(BSplineSurface nominal, NominalOf(plan, cu, cv));
    const Box2 searched{plan.Map.U.Searched, plan.Map.V.Searched};
    std::vector<Patch> patches;
    for (std::size_t ku = 0; ku < plan.Map.U.Spans; ++ku) {
        for (std::size_t kv = 0; kv < plan.Map.V.Spans; ++kv) {
            const Patch patch = SpanPatch(plan, cu, cv, ku, kv);
            if (!HasAreaOverlap(patch.Parameters, searched)) {
                continue;
            }
            STEREON_TRY(std::optional<Patch> clippedU, Clipped(patch, true, searched.X));
            if (!clippedU) {
                continue;
            }
            STEREON_TRY(std::optional<Patch> clipped,
                        Clipped(std::move(*clippedU), false, searched.Y));
            if (clipped) {
                patches.push_back(std::move(*clipped));
            }
        }
    }
    Atlas atlas{std::move(patches),
                Box2{plan.Map.U.Own, plan.Map.V.Own},
                plan.Map.U.Closed,
                plan.Map.V.Closed,
                searched,
                {},
                {}};
    return AnalyticChart{std::move(atlas), std::move(nominal), plan.Map};
}

/// Whether every patch holds the surface's own point at the middle of its
/// parameters, taken through the map: a check of the chart's construction
/// against the surface's evaluator, a little wider than the patch for the
/// evaluator's rounding. Not a proof of anything the search uses; a chart
/// that fails it is refused rather than searched.
[[nodiscard]] bool Consistent(const AnalyticChart& chart, const Surface& surface)
{
    for (const Patch& patch : chart.Patches.Patches) {
        const Point2 middle{Midpoint(patch.Parameters.X), Midpoint(patch.Parameters.Y)};
        const Point3 p = Eval(surface, SurfaceParameters(chart.Map, middle));
        const std::array<double, 3> xyz{p.X, p.Y, p.Z};
        for (std::size_t i = 0; i < xyz.size(); ++i) {
            const Interval& side = patch.Extent[i];
            const double slack =
                0x1p-36 * (1.0 + std::abs(side.GetLower()) + std::abs(side.GetUpper()));
            if (!(side.GetLower() - slack <= xyz[i] && xyz[i] <= side.GetUpper() + slack)) {
                return false;
            }
        }
    }
    return true;
}

/// The analytic surface's chart over the requested box, as far as it can
/// come within the tolerance of the B-spline's net box `net`; nothing when
/// it cannot (the request misses that reach), which proves the two apart.
[[nodiscard]] Result<std::optional<AnalyticChart>>
AnalyticChartOf(const AnalyticSurface& e, const Box2& box, const Bounds& net,
                const double tolerance, const int rotated)
{
    if (!AllBounded(net)) {
        return Fail(ErrorCode::IntersectionFailed,
                    "BSpline x analytic: the B-spline's net is not bounded");
    }
    const Bounds near = WidenedBy(net, tolerance);
    STEREON_TRY(
        const std::optional<ChartPlan> plan,
        std::visit([&](const auto& g) { return PlanOf(g, box, near, tolerance, rotated); }, e));
    if (!plan) {
        return std::optional<AnalyticChart>{};
    }
    STEREON_TRY(AnalyticChart chart, ChartOf(*plan));
    return std::optional<AnalyticChart>{std::move(chart)};
}

} // namespace
} // namespace Stereon::Detail
