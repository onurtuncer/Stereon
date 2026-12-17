// SPDX-FileCopyrightText: 2026 Onur Tuncer and Stereon contributors
// SPDX-License-Identifier: MPL-2.0
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

module;

// The contract anchor (docs/toolchain/gcc16-feature-probe.md).
#include "Profiling.hpp"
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

#include "Analytic.hpp"

/// A plane across a cone, cutting one nappe in an ellipse (issue #155,
/// B2.2 curved-plane-cone): the section in closed form, instead of the
/// parametric-implicit trace, which fits the 3D curve and both pcurves.
///
/// With the apex A, the axis K, a the semi-angle, s = sin a and c = cos a,
/// the generator at angle u is g(u) = s e(u) + c K, e(u) = cos u X + sin u Y,
/// and the cone is A + w g(u), w real (w < 0 the other nappe). The plane
/// n . (x - O) = 0, n a unit normal, meets that generator at
/// w = h / D(u), h = n . (O - A) and D(u) = s q cos(u - phi) + c n.K, where
/// q and phi are the length and the angle of n's part across the axis. Where
/// |c n.K| > |s| q, D keeps its sign, every generator of one nappe crosses
/// the plane once and none of the other's does: the plane meets the cone in
/// one ellipse round the axis and nowhere else, at every point a crossing.
/// Its major axis joins the points at u = phi and u = phi + pi, in the plane
/// of the axis and the normal, about which the section is symmetric; its
/// minor axis is across that plane, its half-length where the cone meets
/// the line through the centre.
///
/// The ellipse is the branch's 3D curve, exact up to the rounding of its
/// data, and the plane's pcurve is the exact Ellipse2d. The cone's pcurve is
/// not a conic in (u, v): v is affine in cos t and sin t, but u is the angle
/// of a point turning round the axis. It is the cubic interpolant through
/// samples of (u, v) on the ellipse's own angle, with exact end derivatives,
/// over one turn from the seam u = 0 to u = 2 pi; CertifyDeviation proves
/// it, as every branch here, through the cone chart's composed residual
/// series (Certify.cpp). The bound is sup |c(t) - S(p(t))| at the shared
/// parameter, as for every other branch (ADR-0009).
///
/// Only the configuration the closed form covers with room to spare is
/// taken; everything else is left to the trace (ImplicitTrace.cpp), which
/// answers as before: a plane within a few tolerances of the apex or of a
/// parabolic section, a normal nearly along the axis (the coaxial circle's
/// neighbourhood), a cone box other than the base turn in u or not holding
/// the section in v, a plane box not holding it, and a pcurve the sample
/// budget does not certify. The margins only choose the method; the
/// configuration they accept is one ellipse, whatever the rounding.

namespace Stereon::Detail {

namespace {

/// Samples of the cone's pcurve at first and at most: a work budget, not a
/// geometric tolerance (ADR-0010).
constexpr std::size_t FirstSamples = 32;
constexpr std::size_t SampleBudget = std::size_t{1} << 12;
/// How far from the boundaries of the ellipse's region the configuration
/// must lie to be taken here, as fractions of unit quantities: |c n.K| -
/// |s| q, and q itself. Selection margins, not geometric tolerances.
constexpr double EllipseRoom = 0x1p-8;
constexpr double AcrossRoom = 0x1p-16;
/// The apex must lie this many pair tolerances off the plane: nearer, the
/// ellipse shrinks onto the apex, where the chart's u turns fastest.
constexpr double ApexRoom = 16.0;
/// The fit's deviation at the middles between samples, as a fraction of
/// the resolution, before the certificate is tried: a guide to the sample
/// count, the certificate proving the bound.
constexpr double MidpointGoal = 0.5;

/// The section in the cone's frame: the ellipse, its apex, axis and frame,
/// the sign of the nappe's radius, and v as an affine function of cos t
/// and sin t.
struct ConeSection {
    Ellipse Curve;
    Point3 Apex;
    Vec3 Axis;
    double Cosine;
    /// +1 where Radius + v sin a > 0 along the section, -1 on the other side
    /// of the apex: u is the angle of the radial part, turned by pi there.
    double Nappe;
};

/// The ellipse of a plane across a cone, or nothing when the configuration
/// is not well inside the closed form's region (see the file comment).
[[nodiscard]] std::optional<ConeSection> SectionOf(const Plane& plane, const Cone& cone,
                                                   const double tolerance)
{
    const Vec3 normal = Cross(plane.XAxis, plane.YAxis);
    const double size = Length(normal);
    if (!(size > 0.0)) {
        return std::nullopt;
    }
    const Vec3 n = normal / size;
    const Vec3 k = Axis(cone);
    const double s = Sin(cone.SemiAngle);
    const double c = Cos(cone.SemiAngle);
    const Point3 apex = Apex(cone);
    const double nx = Dot(n, cone.XAxis);
    const double ny = Dot(n, cone.YAxis);
    const double nz = Dot(n, k);
    const double q = std::hypot(nx, ny);
    const double h = Dot(n, plane.Origin - apex);
    if (!(std::abs(c * nz) - std::abs(s) * q > EllipseRoom && q > AcrossRoom &&
          std::abs(h) > ApexRoom * tolerance)) {
        return std::nullopt;
    }
    // The generators at phi and phi + pi, in the plane of the axis and n.
    const Vec3 toward = (nx * cone.XAxis + ny * cone.YAxis) / q;
    const double w1 = h / (c * nz + s * q);
    const double w2 = h / (c * nz - s * q);
    const Point3 p1 = apex + w1 * (s * toward + c * k);
    const Point3 p2 = apex + w2 * (c * k - s * toward);
    const Point3 center = p1 + 0.5 * (p2 - p1);
    const double major = 0.5 * Length(p2 - p1);
    // Across the symmetry plane, the cone meets the line through the
    // centre where |d|² c² = (d.K)², d = centre - apex + lambda m, m _|_ d.
    const Vec3 d = center - apex;
    const double height = Dot(d, k);
    const double minor2 = (height / c) * (height / c) - Dot(d, d);
    if (!(major > 0.0 && minor2 > 0.0)) {
        return std::nullopt;
    }
    const double minor = std::sqrt(minor2);
    if (!(minor <= major)) {
        return std::nullopt; // Nearly a circle, its axes swapped by rounding.
    }
    const Vec3 x = Normalized(p2 - p1);
    Vec3 y = Normalized(Cross(n, x));
    // The nappe's radius R + v s = w s has the sign of h D s.
    const double nappe = (h * nz * c > 0.0) == (s > 0.0) ? 1.0 : -1.0;
    // Turn the ellipse with u: the radial part's angular rate at t = 0,
    // x0 y' - y0 x', keeps its sign along a section round the axis.
    const Vec3 r0 = (center - apex) + major * x;
    const double rate =
        Dot(r0, cone.XAxis) * Dot(y, cone.YAxis) - Dot(r0, cone.YAxis) * Dot(y, cone.XAxis);
    if (rate < 0.0) {
        y = -y;
    }
    return ConeSection{Ellipse{center, major, minor, x, y}, apex, k, c, nappe};
}

/// The cone's parameters at the ellipse's angle t and their rates: u the
/// angle of the radial part (turned by pi on the far nappe), v the height
/// over the reference circle along the axis divided by cos a.
struct ConeUv {
    Point2 At;
    Vec2 Rate;
};

/// The cone's (u, v) at the ellipse's angle t, u wrapped to one turn, and
/// their rates in t, from the point's coordinates in the cone's frame.
[[nodiscard]] ConeUv ConeUvAt(const Cone& cone, const ConeSection& s, const double t)
{
    const Vec3 r = Eval(s.Curve, t) - cone.Origin;
    const Vec3 dr = Deriv(s.Curve, t, 1);
    const double x = Dot(r, cone.XAxis);
    const double y = Dot(r, cone.YAxis);
    const double dx = Dot(dr, cone.XAxis);
    const double dy = Dot(dr, cone.YAxis);
    const double u = WrappedAngle(s.Nappe * y, s.Nappe * x);
    return {Point2{u, Dot(r, s.Axis) / s.Cosine},
            Vec2{(x * dy - y * dx) / (x * x + y * y), Dot(dr, s.Axis) / s.Cosine}};
}

/// The ellipse's angle where it crosses the seam u = 0: the radial part
/// along +X (turned by the nappe). Nothing unless exactly one of the two
/// roots of the linear trigonometric equation lies on that side, as for a
/// section round the axis.
[[nodiscard]] std::optional<double> SeamOf(const Cone& cone, const ConeSection& s)
{
    const Ellipse& e = s.Curve;
    const double c0 = s.Nappe * Dot(e.Center - cone.Origin, cone.YAxis);
    const double a = s.Nappe * e.MajorRadius * Dot(e.XAxis, cone.YAxis);
    const double b = s.Nappe * e.MinorRadius * Dot(e.YAxis, cone.YAxis);
    const double r = std::hypot(a, b);
    if (!(r > std::abs(c0))) {
        return std::nullopt;
    }
    const double phi = std::atan2(b, a);
    const double alpha = std::acos(-c0 / r);
    std::optional<double> seam;
    for (const double t : {phi + alpha, phi - alpha}) {
        const double placed = t - CirclePeriod * std::floor(t / CirclePeriod);
        if (s.Nappe * Dot(Eval(e, placed) - cone.Origin, cone.XAxis) > 0.0) {
            if (seam) {
                return std::nullopt;
            }
            seam = placed;
        }
    }
    return seam;
}

/// The samples of the cone's pcurve over the turn from the seam, u
/// unwrapped along it from 0 to 2 pi, its ends on the seam set there.
[[nodiscard]] std::vector<ConeUv> SamplesOf(const Cone& cone, const ConeSection& s,
                                            const Interval& range, const std::size_t n)
{
    std::vector<ConeUv> samples(n + 1);
    const double width = range.GetUpper() - range.GetLower();
    for (std::size_t k = 0; k <= n; ++k) {
        const double t =
            k == n ? range.GetUpper()
                   : range.GetLower() + width * (static_cast<double>(k) / static_cast<double>(n));
        samples[k] = ConeUvAt(cone, s, t);
    }
    samples.front().At.X = 0.0;
    for (std::size_t k = 1; k < n; ++k) {
        const double near = samples[k - 1].At.X;
        double& u = samples[k].At.X;
        u -= CirclePeriod * std::round((u - near) / CirclePeriod);
        u = std::clamp(u, 0.0, CirclePeriod);
    }
    samples.back().At.X = CirclePeriod;
    return samples;
}

/// The clamped cubic interpolant through the samples, on the ellipse's
/// own angle.
[[nodiscard]] Result<Curve2d> InterpolantOf(const std::vector<ConeUv>& samples,
                                            const Interval& range)
{
    std::vector<Point2> points;
    points.reserve(samples.size());
    for (const ConeUv& s : samples) {
        points.push_back(s.At);
    }
    // The fit runs on [0, 1], `width` times faster than the angle.
    const double width = range.GetUpper() - range.GetLower();
    const EndDerivatives2d ends{width * samples.front().Rate, width * samples.back().Rate};
    STEREON_TRY(const CurveFit2d fit, Interpolate(points, 3, ends, Parametrization::Uniform));
    STEREON_TRY(BSplineCurve2d pcurve, Reparametrized(fit.Curve, range));
    // A clamped interpolant's end poles are its end points; the solve can
    // leave them an ulp off, and the ends belong on the seam. The
    // certificate is taken on the curve as stored.
    pcurve.Poles.front() = points.front();
    pcurve.Poles.back() = points.back();
    return Curve2d(std::move(pcurve));
}

/// The largest distance, at the middles between the samples, from the
/// ellipse to the cone along the fitted pcurve: a guide to the sample
/// count; the certificate proves.
[[nodiscard]] double MidpointDeviation(const Cone& cone, const ConeSection& s,
                                       const Curve2d& pcurve, const Interval& range,
                                       const std::size_t n)
{
    const double width = range.GetUpper() - range.GetLower();
    double worst = 0.0;
    for (std::size_t k = 0; k < n; ++k) {
        const double t =
            range.GetLower() + width * ((static_cast<double>(k) + 0.5) / static_cast<double>(n));
        worst = std::max(worst, Distance(Eval(s.Curve, t), Eval(cone, Eval(pcurve, t))));
    }
    return worst;
}

/// The next sample count: from the midpoint deviation of the last fit,
/// which falls with the fourth power of the spacing, aiming at the
/// midpoint goal, and at least doubled after a failed certificate.
[[nodiscard]] std::size_t NextCount(const std::size_t n, const double deviation,
                                    const double resolution, const bool failed)
{
    const double goal = MidpointGoal * resolution;
    const double ratio = std::pow(std::max(deviation, 0.0) / goal, 0.25);
    const double wanted = std::ceil(1.1 * ratio * static_cast<double>(n));
    const std::size_t floor = failed ? 2 * n : n + 1;
    if (!std::isfinite(wanted) || wanted >= static_cast<double>(SampleBudget)) {
        return std::max(floor, SampleBudget);
    }
    return std::max(floor, static_cast<std::size_t>(wanted));
}

/// The two surfaces as themselves, in the order of the call, with their
/// boxes.
struct Sides {
    const Surface& ErasedPlane;
    const Surface& ErasedCone;
    const Plane& P;
    const Cone& C;
    const Box2& PlaneBox;
    const Box2& ConeBox;
    bool PlaneFirst;
};

/// The plane and the cone, from the operand that should be the plane;
/// nothing for another pair.
[[nodiscard]] std::optional<Sides> SidesOf(const Surface& plane, const Box2& planeBox,
                                           const Surface& cone, const Box2& coneBox,
                                           const bool planeFirst)
{
    const Plane* p = plane.Target<Plane>();
    const Cone* c = cone.Target<Cone>();
    if (p == nullptr || c == nullptr) {
        return std::nullopt;
    }
    return Sides{plane, cone, *p, *c, planeBox, coneBox, planeFirst};
}

/// What the closed form takes: the section, its plane pcurve and the turn
/// of its angle from the seam.
struct Taken {
    ConeSection Section;
    Ellipse2d OnPlane;
    Interval Range;
};

/// The section when both boxes hold all of it, with room, and the cone's
/// box is the base turn in u; nothing otherwise.
[[nodiscard]] std::optional<Taken> TakenOf(const Sides& s, const double tolerance)
{
    // The base turn of the chart, exactly: other charts keep the trace.
    if (s.ConeBox.X != Interval{0.0, CirclePeriod}) {
        return std::nullopt;
    }
    const std::optional<ConeSection> section = SectionOf(s.P, s.C, tolerance);
    if (!section) {
        return std::nullopt;
    }
    const Ellipse& e = section->Curve;
    // v = v0 + v1 cos t + v2 sin t: the section's heights, with room.
    const double v0 = Dot(e.Center - s.C.Origin, section->Axis) / section->Cosine;
    const double v1 = e.MajorRadius * Dot(e.XAxis, section->Axis) / section->Cosine;
    const double v2 = e.MinorRadius * Dot(e.YAxis, section->Axis) / section->Cosine;
    const double reach = std::hypot(v1, v2);
    const double room = EllipseRoom * (std::abs(v0) + reach) + ApexRoom * tolerance;
    const Ellipse2d onPlane{Project(s.P, e.Center), e.MajorRadius, e.MinorRadius,
                            Vec2{Dot(e.XAxis, s.P.XAxis), Dot(e.XAxis, s.P.YAxis)},
                            Vec2{Dot(e.YAxis, s.P.XAxis), Dot(e.YAxis, s.P.YAxis)}};
    const double planeReach = e.MajorRadius + room;
    const Box2 planeBounds{Around(onPlane.Center.X, planeReach),
                           Around(onPlane.Center.Y, planeReach)};
    if (!Contains(s.ConeBox.Y, Around(v0, reach + room)) || !Contains(s.PlaneBox, planeBounds)) {
        return std::nullopt;
    }
    const std::optional<double> seam = SeamOf(s.C, *section);
    if (!seam) {
        return std::nullopt;
    }
    return Taken{*section, onPlane, Interval{*seam, *seam + CirclePeriod}};
}

/// The branch with a cone pcurve of n samples, certified, or nothing when
/// the certificate fails; other errors are the result's.
[[nodiscard]] Result<std::optional<IntersectionBranch>>
CertifiedBranch(const Sides& s, const Taken& taken, Curve2d onCone, const Context& ctx)
{
    IntersectionBranch branch = Crossing(Curve(taken.Section.Curve), Curve2d(taken.OnPlane),
                                         std::move(onCone), taken.Range);
    const Result<void> certified = Certify(branch, s.ErasedPlane, s.ErasedCone, ctx);
    if (!certified) {
        if (certified.error().GetCode() != ErrorCode::CertificationFailed) {
            return std::unexpected(certified.error());
        }
        return std::optional<IntersectionBranch>{};
    }
    if (!s.PlaneFirst) {
        std::swap(branch.OnA, branch.OnB);
    }
    return std::optional<IntersectionBranch>{std::move(branch)};
}

/// The section's branch: samples of the cone's pcurve added until the fit
/// is near enough at the midpoints and then certified; nothing past the
/// budget, which leaves the configuration to the trace.
[[nodiscard]] Result<std::optional<IntersectionBranch>> BranchOf(const Sides& s, const Taken& taken,
                                                                 const Context& ctx)
{
    const double resolution = ctx.GetResolution();
    std::size_t n = FirstSamples;
    while (true) {
        STEREON_TRY(Curve2d onCone,
                    InterpolantOf(SamplesOf(s.C, taken.Section, taken.Range, n), taken.Range));
        const double deviation = MidpointDeviation(s.C, taken.Section, onCone, taken.Range, n);
        const bool near = deviation <= MidpointGoal * resolution;
        if (near) {
            STEREON_TRY(std::optional<IntersectionBranch> branch,
                        CertifiedBranch(s, taken, std::move(onCone), ctx));
            if (branch) {
                return branch;
            }
        }
        if (n >= SampleBudget) {
            return std::optional<IntersectionBranch>{};
        }
        n = std::min(NextCount(n, deviation, resolution, near), SampleBudget);
    }
}

} // namespace

/// The closed-form plane-cone ellipse in either operand order, or nothing
/// for the caller's trace (see the file comment for when).
Result<std::optional<SurfaceSurfaceIntersection>>
PlaneConeSection(const Surface& a, const Box2& boxA, const Surface& b, const Box2& boxB,
                 const double tolerance, const Context& ctx)
{
    STEREON_PROFILE_SCOPE("SSI: plane-cone ellipse");
    const std::optional<Sides> s = a.Target<Plane>() != nullptr ? SidesOf(a, boxA, b, boxB, true)
                                                                : SidesOf(b, boxB, a, boxA, false);
    const std::optional<Taken> taken = s ? TakenOf(*s, tolerance) : std::nullopt;
    if (!taken) {
        return std::optional<SurfaceSurfaceIntersection>{};
    }
    STEREON_TRY(std::optional<IntersectionBranch> branch, BranchOf(*s, *taken, ctx));
    if (!branch) {
        // Beyond the budget: the trace answers, as it did before this path.
        return std::optional<SurfaceSurfaceIntersection>{};
    }
    SurfaceSurfaceIntersection result;
    result.Branches.push_back(std::move(*branch));
    return std::optional<SurfaceSurfaceIntersection>{std::move(result)};
}

} // namespace Stereon::Detail
