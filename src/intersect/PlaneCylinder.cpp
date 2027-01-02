// SPDX-FileCopyrightText: 2026 Onur Tuncer and Stereon contributors
// SPDX-License-Identifier: MPL-2.0
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

module;

// The contract anchor (docs/toolchain/gcc16-feature-probe.md).
#include <Stereon/Core/Contracts.hpp>
#include <Stereon/Core/Try.hpp>

#include <algorithm>
#include <array>
#include <charconv>
#include <cmath>
#include <cstddef>
#include <functional>
#include <limits>
#include <memory>
#include <numbers>
#include <optional>
#include <span>
#include <string>
#include <string_view>
#include <type_traits>
#include <utility>
#include <vector>

module Stereon.Intersect;

import :Dispatch;
import Stereon.Robust;

#include "Analytic.hpp"
#include "BoxClip.hpp"
#include "Exact.hpp"
#include "TraceEntry.hpp"

/// Plane–cylinder (ADR-0010's analytic table, RS-0001 Tier A). The plane's
/// normal n and the cylinder's axis a are cross products of the input axes,
/// so the configuration is decided exactly: n x a = 0 gives a circle; n . a
/// = 0 puts the axis along the plane, and the cylinder's height over the
/// plane against its radius gives two lines, one tangent line or a proved
/// separation; anything else gives an ellipse.
///
/// Every branch is parametrised by the cylinder's angle, so the pcurve on
/// the cylinder is a line for lines and circles. An ellipse's pcurve on the
/// cylinder is the sinusoid (u, v_c + B cos t), which no exact 2D type
/// represents: it is a cubic B-spline through samples, dense enough that
/// the interpolant stays within the Context's resolution of it (certified
/// by M4). The pcurve on the plane is the exact Ellipse2d.

namespace Stereon::Detail {

namespace {

/// The two surfaces, erased and as themselves, with their normal and axis
/// direction.
struct Sides {
    const Surface& A;
    const Surface& B;
    const Plane& P;
    Vec3 Normal;
    const Cylinder& C;
    Vec3 Axis;
};

[[nodiscard]] Sides SidesOf(const Surface& a, const Surface& b, const Plane& p, const Cylinder& c)
{
    return {a, b, p, Cross(p.XAxis, p.YAxis), c, Stereon::Axis(c)};
}

[[nodiscard]] ExactVector<4> ExactAxis(const Cylinder& c)
{
    const ExactVector<4> cross = ExactCross(Exactly(c.XAxis), Exactly(c.YAxis));
    return c.RightHanded ? cross : ExactNegated(cross);
}

[[nodiscard]] Vec2 InPlane(const Plane& plane, const Vec3& v)
{
    return {Dot(v, plane.XAxis), Dot(v, plane.YAxis)};
}

/// A box deeply inside a convex conic disk provably misses its boundary.
/// The 1/2-radius margin accommodates allowed tiny frame errors.
template <typename Conic>
[[nodiscard]] bool ProvenInteriorBox(const Conic& c, double rx, double ry, const Box2& box)
{
    if (!IsBounded(box)) {
        return false;
    }
    const Interval dx = box.X - Interval{c.Center.X};
    const Interval dy = box.Y - Interval{c.Center.Y};
    const Interval u = (dx * Interval{c.XAxis.X} + dy * Interval{c.XAxis.Y}) / Interval{rx};
    const Interval v = (dx * Interval{c.YAxis.X} + dy * Interval{c.YAxis.Y}) / Interval{ry};
    return (Squared(u) + Squared(v)).GetUpper() < 0.25;
}

/// One representative turn in the cylinder's chart. At a very large
/// offset, adding a period to an endpoint can lose a resolvable arc.
[[nodiscard]] Result<Interval> SectionAngles(const Interval& request, const double radius,
                                             const Context& ctx)
{
    // Face broad-phase boxes are inflated around their pcurve boundaries.
    // Keep the topological seam when that bounded box contains the base turn.
    const Interval base{0.0, CirclePeriod};
    if (request.IsBounded() && Contains(request, base)) {
        return base;
    }
    const Interval turn = CylinderTurn(request);
    const double span = turn.GetUpper() - turn.GetLower();
    if (request.GetUpper() - request.GetLower() >= CirclePeriod &&
        (span == 0.0 || std::abs(span - CirclePeriod) * radius > ctx.GetResolution())) {
        return Fail(ErrorCode::CertificationFailed,
                    "PlaneCylinder: a full turn is not representable in the requested chart");
    }
    return turn;
}

/// The axis is perpendicular to the plane: the section circle at the
/// plane's height, on the cylinder's angle.
[[nodiscard]] Result<SurfaceSurfaceIntersection> CircleSection(const Sides& s, const Box2& boxA,
                                                               const Box2& boxB, const Context& ctx)
{
    const double v = Dot(s.P.Origin - s.C.Origin, s.Axis);
    const Point3 center = s.C.Origin + v * s.Axis;
    const Circle circle{center, s.C.Radius, s.C.XAxis, s.C.YAxis};
    const Circle2d onPlane{Project(s.P, center), s.C.Radius, InPlane(s.P, s.C.XAxis),
                           InPlane(s.P, s.C.YAxis)};
    const Line2d onCylinder{Point2{0.0, v}, Vec2{1.0, 0.0}};
    const Box2 planeBox{Around(onPlane.Center.X, circle.Radius),
                        Around(onPlane.Center.Y, circle.Radius)};
    const Interval range = boxB.X;
    SurfaceSurfaceIntersection result;
    if (range.IsEmpty() || !Contains(boxB.Y, v) || !Intersects(planeBox, boxA) ||
        ProvenInteriorBox(onPlane, circle.Radius, circle.Radius, boxA)) {
        return result;
    }
    std::vector<Interval> stretches{range};
    if (!Contains(boxA, planeBox)) {
        STEREON_TRY(stretches,
                    ClipPcurveToBox(Curve2d(onPlane), range, boxA, ctx, "PlaneCylinder"));
    }
    for (const Interval& stretch : stretches) {
        STEREON_TRY_VOID(
            Keep(result, Crossing(Curve(circle), Curve2d(onPlane), Curve2d(onCylinder), stretch),
                 s.A, s.B, ctx));
    }
    return result;
}

/// The cylinder's ruling at angle u, with the line on each surface.
[[nodiscard]] Result<void> AddRuling(SurfaceSurfaceIntersection& result, const Sides& s,
                                     const double angle, const bool tangent, const Box2& boxA,
                                     const Box2& boxB, const Context& ctx)
{
    // The generator repeats once per turn. Lift its principal angle into
    // the requested chart before clipping its height, including at a seam.
    const double u =
        Contains(boxB.X, angle)
            ? angle
            : std::fma(std::ceil((boxB.X.GetLower() - angle) / CirclePeriod), CirclePeriod, angle);
    const Point3 point = Eval(s.C, Point2{u, 0.0});
    const Line2d onPlane{Project(s.P, point), InPlane(s.P, s.Axis)};
    const Line2d onCylinder{Point2{u, 0.0}, Vec2{0.0, 1.0}};
    const Interval range = Intersection(ClipLine(onPlane, boxA), ClipLine(onCylinder, boxB));
    if (range.IsEmpty()) {
        return {};
    }
    const Curve line{Line{point, s.Axis}};
    return Keep(result,
                tangent ? Tangency(line, Curve2d(onPlane), Curve2d(onCylinder), range)
                        : Crossing(line, Curve2d(onPlane), Curve2d(onCylinder), range),
                s.A, s.B, ctx);
}

/// The axis lies along the plane: the rulings where the cylinder's height
/// over the plane, h + r cos(u - phi), vanishes. `heightSign` compares h
/// with r: zero for a tangency, negative for two rulings.
[[nodiscard]] Result<SurfaceSurfaceIntersection> Rulings(const Sides& s, const Box2& boxA,
                                                         const Box2& boxB, const Sign heightSign,
                                                         const Context& ctx)
{
    const Vec3 offset = s.C.Origin - s.P.Origin;
    const double phi = Atan2(Dot(s.Normal, s.C.YAxis), Dot(s.Normal, s.C.XAxis));
    const double cosine =
        std::clamp(-Dot(offset, s.Normal) / (s.C.Radius * Length(s.Normal)), -1.0, 1.0);
    SurfaceSurfaceIntersection result;
    if (heightSign == Sign::Zero) {
        // Exactly tangent: the ruling on the plane's side of the axis.
        const double u = Dot(offset, s.Normal) > 0.0 ? phi + std::numbers::pi : phi;
        STEREON_TRY_VOID(AddRuling(result, s, WrappedAngle(Sin(u), Cos(u)), true, boxA, boxB, ctx));
        return result;
    }
    const double delta = std::acos(cosine);
    std::array<double, 2> angles{WrappedAngle(Sin(phi - delta), Cos(phi - delta)),
                                 WrappedAngle(Sin(phi + delta), Cos(phi + delta))};
    std::ranges::sort(angles); // Deterministic order (ADR-0029 G1).
    for (const double u : angles) {
        STEREON_TRY_VOID(AddRuling(result, s, u, false, boxA, boxB, ctx));
    }
    return result;
}

/// The cylinder's pcurve of an ellipse, (u0 + t, v + amplitude cos t) over
/// `range`: the clamped cubic interpolant through samples with the exact
/// end derivatives, dense enough for its interpolation error bound,
/// 5/384 h^4 max|f''''|, to stay within half the Context's resolution.
[[nodiscard]] Result<Curve2d> SinusoidPcurve(const double u0, const double v,
                                             const double amplitude, const Interval& range,
                                             const Context& ctx)
{
    const double budget = ctx.GetResolution() / 2.0;
    const double spacing =
        std::pow(384.0 * budget / (5.0 * std::max(std::abs(amplitude), budget)), 0.25);
    // Not Width(range): GCC 16.2 rejects its contract here as not constant.
    const double width = range.GetUpper() - range.GetLower();
    // Bound both the conversion and the interpolation work before allocating.
    // This is a work budget, not a geometric tolerance (ADR-0010).
    constexpr std::size_t SampleBudget = std::size_t{1} << 16;
    const double count = std::ceil(width / spacing);
    if (!(spacing > 0.0 && std::isfinite(count) && count <= SampleBudget)) {
        return Fail(ErrorCode::CertificationFailed,
                    "PlaneCylinder: the sinusoid pcurve exceeds the sample budget");
    }
    const auto n = static_cast<std::size_t>(std::max(16.0, count));
    std::vector<Point2> samples(n + 1);
    for (std::size_t k = 0; k <= n; ++k) {
        const double t =
            range.GetLower() + width * (static_cast<double>(k) / static_cast<double>(n));
        samples[k] = Point2{u0 + t, v + amplitude * Cos(t)};
    }
    // d/dt (u0 + t, v + B cos t) = (1, -B sin t), with respect to the fit's
    // parameter on [0, 1], which runs `width` times faster.
    const auto slope = [&](const double t) { return Vec2{width, -amplitude * Sin(t) * width}; };
    const EndDerivatives2d ends{slope(range.GetLower()), slope(range.GetUpper())};
    STEREON_TRY(const CurveFit2d fit, Interpolate(samples, 3, ends, Parametrization::Uniform));
    STEREON_TRY(BSplineCurve2d pcurve, Reparametrized(fit.Curve, range));
    return Curve2d(std::move(pcurve));
}

/// Neither parallel nor perpendicular: the ellipse, parametrised by the
/// cylinder's angle u = u0 + t, where u0 is the angle of the plane's tilt
/// around the axis. Its major axis lies along the tilt, its minor axis is
/// the cylinder's radius across it.
[[nodiscard]] Result<SurfaceSurfaceIntersection>
EllipseSection(const Sides& s, const Box2& boxA, const Box2& boxB, const double tolerance,
               const Context& ctx, const ExactVector<4>& normal)
{
    const double gamma = Dot(s.Normal, s.Axis);
    // The radial normal's components in the cylinder chart, evaluated
    // before rounding: subtracting gamma * Axis from Normal can leave a
    // spurious axial component of the same size as a nearly circular tilt.
    const double nx = ExactDot(normal, Exactly(s.C.XAxis)).Value().GetEstimate();
    const double ny = ExactDot(normal, Exactly(s.C.YAxis)).Value().GetEstimate();
    const double u0 = nx == 0.0 && ny == 0.0 ? 0.0 : WrappedAngle(ny, nx);
    const double cu = Cos(u0);
    const double su = Sin(u0);
    const Vec3 tilt = cu * s.C.XAxis + su * s.C.YAxis;
    const double vCenter = Dot(s.P.Origin - s.C.Origin, s.Normal) / gamma;
    const Point3 center = s.C.Origin + vCenter * s.Axis;
    const double lambda = -std::hypot(nx, ny) / gamma;
    const Vec3 major = tilt + lambda * s.Axis;
    // An axis within rounding of the plane can round gamma to zero, and the
    // ellipse then has no centre in doubles.
    if (!std::isfinite(vCenter) || !std::isfinite(lambda)) {
        return ImplicitTraceWithin(s.A, boxA, s.B, boxB, tolerance, ctx);
    }
    // The exact major radius is never smaller than the minor radius.
    // Clamp only the rounded length; the configuration predicate is unchanged.
    const double majorRadius = s.C.Radius * std::max(1.0, Length(major));
    const Vec3 minor = cu * s.C.YAxis - su * s.C.XAxis;
    const Ellipse ellipse{center, majorRadius, s.C.Radius, Normalized(major), minor};
    const Ellipse2d onPlane{Project(s.P, center), majorRadius, s.C.Radius,
                            InPlane(s.P, ellipse.XAxis), InPlane(s.P, minor)};
    const double amplitude = s.C.Radius * lambda; // v(t) = vCenter + amplitude cos t.
    // Keep the cylinder pcurve in the requested chart: u = u0 + t.
    const Interval range{boxB.X.GetLower() - u0, boxB.X.GetUpper() - u0};
    const Box2 planeBox{Around(onPlane.Center.X, majorRadius),
                        Around(onPlane.Center.Y, majorRadius)};
    SurfaceSurfaceIntersection result;
    const bool heightMiss = !Intersects(boxB.Y, Around(vCenter, std::abs(amplitude)));
    const bool planeBoundsMiss = !Intersects(planeBox, boxA);
    const bool insideConic = ProvenInteriorBox(onPlane, majorRadius, s.C.Radius, boxA);
    // The closed form is rounded, and for an axis within rounding of the plane
    // it says nothing: no miss is concluded from it. The trace proves the miss
    // over the boxes, and finds the arcs of an ellipse that the box cuts.
    if (range.IsEmpty() || heightMiss || planeBoundsMiss || insideConic ||
        !Contains(boxA, planeBox)) {
        return ImplicitTraceWithin(s.A, boxA, s.B, boxB, tolerance, ctx);
    }
    STEREON_TRY(Curve2d onCylinder, SinusoidPcurve(u0, vCenter, amplitude, range, ctx));
    STEREON_TRY_VOID(Keep(result,
                          Crossing(Curve(ellipse), Curve2d(onPlane), std::move(onCylinder), range),
                          s.A, s.B, ctx));
    return result;
}

} // namespace

/// Dispatches on the exact configuration; contacts that the trace finds are
/// declared within `tolerance`.
Result<SurfaceSurfaceIntersection> PlaneCylinder(const Surface& a, const Box2& boxA,
                                                 const Surface& b, const Box2& boxB,
                                                 const double tolerance, const Context& ctx)
{
    const Plane* plane = a.Target<Plane>();
    const Cylinder* cylinder = b.Target<Cylinder>();
    if (plane == nullptr || cylinder == nullptr) {
        return Fail(ErrorCode::InvalidInput, "PlaneCylinder: dispatched for other surface types");
    }
    const Sides s = SidesOf(a, b, *plane, *cylinder);
    const ExactVector<4> normal = ExactCross(Exactly(s.P.XAxis), Exactly(s.P.YAxis));
    const ExactVector<4> axis = ExactAxis(s.C);
    STEREON_TRY(const Interval angles, SectionAngles(boxB.X, cylinder->Radius, ctx));
    const Box2 sectionBox{angles, boxB.Y};
    if (IsExactlyZero(ExactCross(normal, axis))) {
        return CircleSection(s, boxA, sectionBox, ctx);
    }
    if (SignOf(ExactDot(normal, axis)) != Sign::Zero) {
        return EllipseSection(s, boxA, sectionBox, tolerance, ctx, normal);
    }
    // The axis runs along the plane: the axis's height over it against the radius.
    const auto height = ExactDot(ExactOffset(s.C.Origin, s.P.Origin), normal);
    const Sign sign = CompareSquared(height, Exactly(s.C.Radius), ExactDot(normal, normal));
    if (sign == Sign::Positive) {
        return SurfaceSurfaceIntersection{}; // Proved separate.
    }
    return Rulings(s, boxA, sectionBox, sign, ctx);
}

Result<SurfaceSurfaceIntersection> CylinderPlane(const Surface& a, const Box2& boxA,
                                                 const Surface& b, const Box2& boxB,
                                                 const double tolerance, const Context& ctx)
{
    STEREON_TRY(SurfaceSurfaceIntersection result, PlaneCylinder(b, boxB, a, boxA, tolerance, ctx));
    return Swapped(std::move(result));
}

} // namespace Stereon::Detail
