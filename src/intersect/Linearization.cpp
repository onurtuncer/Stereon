// SPDX-FileCopyrightText: 2026 Onur Tuncer and Stereon contributors
// SPDX-License-Identifier: MPL-2.0
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

module;

#include <Stereon/Core/Contracts.hpp>
#include <Stereon/Core/Try.hpp>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <optional>
#include <span>
#include <string>
#include <string_view>
#include <tuple>
#include <type_traits>
#include <utility>
#include <vector>

module Stereon.Intersect;

import :Dispatch;
import :Linearization;

#include "SplineJoint.hpp"

/// The derivative products of a curve–surface intersection, through the
/// equations of its points (Linearization.cppm). The system of a point is
/// three by three, so it is solved by Cramer's rule on its columns C', -S_u
/// and -S_v, forward for the JVP and transposed for the VJP; the cross
/// products of the columns are the cofactors.
///
/// The curve enters through a side: its point and tangent at t, the
/// velocity of the point at fixed t for one binding, and the check of its
/// bindings. A line and a B-spline curve have one each; everything else is
/// written once over them.

namespace Stereon {

namespace {

/// The columns of F_z at a point, as C' = a, S_u and S_v, with the residual
/// and the determinant det F_z = C' . (S_u x S_v).
struct PointSystem {
    Vec3 Tangent;
    Vec3 Su;
    Vec3 Sv;
    Vec3 Residual;
    double Det;
    double Conditioning;
    /// The parameter chart has unresolved rank at the rounding threshold.
    bool AtPole;
    /// The point is at a B-spline curve's own end or corner, or on a
    /// B-spline surface's boundary (SplineJoint.hpp): it leaves the
    /// geometry, or changes arm, as the geometry moves.
    bool AtJoint = false;
    /// The point is on an interior knot line of a B-spline surface where
    /// its partials may jump (SplineJoint.hpp).
    bool OnKnotLine = false;
    double ChartConditioning = 1.0;
};

/// Chart regularity at or below this fraction is unresolved in double
/// precision. This also catches trigonometric poles: cos(pi/2) is 6e-17,
/// not zero. An algorithm threshold, independent of geometric tolerance.
constexpr double PoleRatio = 0x1p-50;

/// Scale-free area of the parameter parallelogram, divided by its longest
/// side squared. Detects both unequal partial lengths and nearly parallel
/// partials. This is a chart regularity indicator, not a matrix rcond.
[[nodiscard]] double ChartConditioningOf(const Vec3& su, const Vec3& sv)
{
    const double u = std::hypot(su.X, su.Y, su.Z);
    const double v = std::hypot(sv.X, sv.Y, sv.Z);
    if (!(u > 0.0) || !(v > 0.0) || !std::isfinite(u) || !std::isfinite(v)) {
        return 0.0;
    }
    const Vec3 area = Cross(su / u, sv / v);
    return (std::min(u, v) / std::max(u, v)) * std::hypot(area.X, area.Y, area.Z);
}

[[nodiscard]] Vec3 UnitAlong(const int k)
{
    return {k == 0 ? 1.0 : 0.0, k == 1 ? 1.0 : 0.0, k == 2 ? 1.0 : 0.0};
}

[[nodiscard]] Result<void> CheckParameter(const ParameterSet& set, const ParameterId parameter,
                                          const ParameterQuantity quantity,
                                          const std::string_view where)
{
    if (!set.Contains(parameter)) {
        return Fail(ErrorCode::InvalidInput,
                    std::string(where) + ": a binding's parameter is not of the set");
    }
    if (parameter.GetQuantity() != quantity) {
        return Fail(ErrorCode::InvalidInput,
                    std::string(where) +
                        ": a coordinate is moved by a length, a weight by a dimensionless "
                        "parameter and an angle or a rotation by an angle");
    }
    return {};
}

/// The velocity w_k e_k x d of a point at offset d from the centre of a
/// frame (x, y, z) turning about its axis k at unit rate.
[[nodiscard]] Vec3 Turned(const int k, const Vec3& x, const Vec3& y, const Vec3& z, const Vec3& d)
{
    return Cross(k == 0 ? x : (k == 1 ? y : z), d);
}

/// A line's side: dC/d(component) at t is a unit for the origin, t times a
/// unit for the direction.
struct LineSide {
    const Line& Geometry;
    std::span<const LineBinding> Bindings;

    [[nodiscard]] Point3 At(const double t) const { return Eval(Geometry, t); }
    [[nodiscard]] Vec3 Tangent(double /*t*/) const { return Geometry.Direction; }
    [[nodiscard]] static Vec3 Partial(const LineBinding& b, const double t)
    {
        const int k = static_cast<int>(b.Component);
        return k < 3 ? UnitAlong(k) : t * UnitAlong(k - 3);
    }
    [[nodiscard]] Result<void> Check(const ParameterSet& set, const std::string_view where) const
    {
        for (const LineBinding& b : Bindings) {
            STEREON_TRY_VOID(CheckParameter(set, b.Parameter, ParameterQuantity::Length, where));
        }
        return {};
    }
    [[nodiscard]] static bool Covers(double /*t*/) { return true; }
    /// A line or a conic is smooth everywhere.
    [[nodiscard]] static bool AtJoint(double /*t*/) { return false; }
};

/// A B-spline curve's side: its derivative and its pole velocities, the
/// terms of EvalJvp (Stereon.Curve:PoleSensitivity).
struct SplineSide {
    const BSplineCurve& Geometry;
    std::span<const PoleBinding> Bindings;

    [[nodiscard]] Point3 At(const double t) const { return Eval(Geometry, t); }
    [[nodiscard]] Vec3 Tangent(const double t) const { return Deriv(Geometry, t, 1); }
    [[nodiscard]] Vec3 Partial(const PoleBinding& b, const double t) const
    {
        return PoleVelocity(Geometry, b, t);
    }
    [[nodiscard]] Result<void> Check(const ParameterSet& set, const std::string_view where) const
    {
        for (const PoleBinding& b : Bindings) {
            if (b.Pole >= Geometry.Poles.size()) {
                return Fail(ErrorCode::InvalidInput,
                            std::string(where) +
                                ": a binding names a pole the curve does not have");
            }
            const ParameterQuantity quantity = b.Component == PoleComponent::Weight
                                                   ? ParameterQuantity::Dimensionless
                                                   : ParameterQuantity::Length;
            STEREON_TRY_VOID(CheckParameter(set, b.Parameter, quantity, where));
        }
        return {};
    }
    [[nodiscard]] bool Covers(const double t) const
    {
        return std::isfinite(t) && Contains(Domain(Geometry), t);
    }
    /// Whether t is the B-spline's own end or a corner of it (SplineJoint.hpp).
    [[nodiscard]] bool AtJoint(const double t) const { return Detail::AtSplineJoint(Geometry, t); }
};

/// Whether a conic has the value a component moves: a circle its Radius, an
/// ellipse and a hyperbola their MajorRadius and MinorRadius, a parabola its
/// FocalLength; every conic its centre (a parabola's vertex) and its frame.
template <typename Conic>
[[nodiscard]] bool HasRadius(const ConicComponent component)
{
    if (component == ConicComponent::Radius) {
        return std::is_same_v<Conic, Circle>;
    }
    if (component == ConicComponent::MajorRadius || component == ConicComponent::MinorRadius) {
        return std::is_same_v<Conic, Ellipse> || std::is_same_v<Conic, Hyperbola>;
    }
    if (component == ConicComponent::FocalLength) {
        return std::is_same_v<Conic, Parabola>;
    }
    return true;
}

/// C(t) - Center of a conic (a parabola's vertex), formed in its frame
/// rather than by subtraction, as the coefficients of XAxis and YAxis.
[[nodiscard]] std::pair<double, double> InFrameOf(const Circle& c, const double t)
{
    return {c.Radius * std::cos(t), c.Radius * std::sin(t)};
}
/// An ellipse's C(t) - Center in its frame.
[[nodiscard]] std::pair<double, double> InFrameOf(const Ellipse& e, const double t)
{
    return {e.MajorRadius * std::cos(t), e.MinorRadius * std::sin(t)};
}
/// A hyperbola's C(t) - Center in its frame: (a cosh t, b sinh t).
[[nodiscard]] std::pair<double, double> InFrameOf(const Hyperbola& h, const double t)
{
    return {h.MajorRadius * std::cosh(t), h.MinorRadius * std::sinh(t)};
}
/// A parabola's C(t) - Vertex in its frame: (t^2 / (4 f), t).
[[nodiscard]] std::pair<double, double> InFrameOf(const Parabola& p, const double t)
{
    return {t * t / (4.0 * p.FocalLength), t};
}

/// dC/d(component) at fixed t of a conic's radius or focal length, as the
/// coefficients of XAxis and YAxis: cos t X + sin t Y for a circle's radius;
/// cos t X and sin t Y for an ellipse's major and minor radii; cosh t X and
/// sinh t Y for a hyperbola's; -t^2 / (4 f^2) X for a parabola's focal
/// length.
[[nodiscard]] std::pair<double, double>
ShapeRate(const Circle& /*c*/, const ConicComponent /*component*/, const double t)
{
    return {std::cos(t), std::sin(t)};
}
/// An ellipse's dC/dMajorRadius (cos t, 0) or dC/dMinorRadius (0, sin t).
[[nodiscard]] std::pair<double, double> ShapeRate(const Ellipse& /*e*/,
                                                  const ConicComponent component, const double t)
{
    return component == ConicComponent::MajorRadius ? std::pair{std::cos(t), 0.0}
                                                    : std::pair{0.0, std::sin(t)};
}
/// A hyperbola's dC/dMajorRadius (cosh t, 0) or dC/dMinorRadius (0, sinh t).
[[nodiscard]] std::pair<double, double> ShapeRate(const Hyperbola& /*h*/,
                                                  const ConicComponent component, const double t)
{
    return component == ConicComponent::MajorRadius ? std::pair{std::cosh(t), 0.0}
                                                    : std::pair{0.0, std::sinh(t)};
}
[[nodiscard]] std::pair<double, double>
/// A parabola's dC/dFocalLength at fixed t: (-t^2 / (4 f^2), 0).
ShapeRate(const Parabola& p, const ConicComponent /*component*/, const double t)
{
    return {-(t * t) / (4.0 * p.FocalLength * p.FocalLength), 0.0};
}

/// A conic's side (a circle's, an ellipse's, a hyperbola's or a parabola's):
/// its derivative, and dC/d(component) at the parameter t: a unit for a
/// centre coordinate, ShapeRate for a radius or the focal length, and
/// e_k x (C - Center) for a rotation about the frame's axis e_k (X, Y,
/// X x Y), with C - Center formed in the frame.
template <typename Conic>
struct ConicSide {
    const Conic& Geometry;
    std::span<const ConicBinding> Bindings;

    [[nodiscard]] Point3 At(const double t) const { return Eval(Geometry, t); }
    [[nodiscard]] Vec3 Tangent(const double t) const { return Deriv(Geometry, t, 1); }
    /// The vector of frame coefficients (x, y): x XAxis + y YAxis.
    [[nodiscard]] Vec3 Along(const std::pair<double, double>& xy) const
    {
        return xy.first * Geometry.XAxis + xy.second * Geometry.YAxis;
    }
    [[nodiscard]] Vec3 Partial(const ConicBinding& b, const double t) const
    {
        switch (b.Component) {
        case ConicComponent::RotationX:
        case ConicComponent::RotationY:
        case ConicComponent::RotationZ:
            return Turned(static_cast<int>(b.Component) -
                              static_cast<int>(ConicComponent::RotationX),
                          Geometry.XAxis, Geometry.YAxis, Cross(Geometry.XAxis, Geometry.YAxis),
                          Along(InFrameOf(Geometry, t)));
        case ConicComponent::Radius:
        case ConicComponent::MajorRadius:
        case ConicComponent::MinorRadius:
        case ConicComponent::FocalLength:
            return Along(ShapeRate(Geometry, b.Component, t));
        default:
            return UnitAlong(static_cast<int>(b.Component));
        }
    }
    [[nodiscard]] Result<void> Check(const ParameterSet& set, const std::string_view where) const
    {
        for (const ConicBinding& b : Bindings) {
            const bool turn = b.Component == ConicComponent::RotationX ||
                              b.Component == ConicComponent::RotationY ||
                              b.Component == ConicComponent::RotationZ;
            STEREON_TRY_VOID(
                CheckParameter(set, b.Parameter,
                               turn ? ParameterQuantity::Angle : ParameterQuantity::Length, where));
            if (!HasRadius<Conic>(b.Component)) {
                return Fail(ErrorCode::InvalidInput,
                            std::string(where) +
                                ": a binding of a value the conic does not have (a circle has a "
                                "Radius, an ellipse and a hyperbola a MajorRadius and a "
                                "MinorRadius, a parabola a FocalLength)");
            }
        }
        return {};
    }
    [[nodiscard]] static bool Covers(const double t) { return std::isfinite(t); }
    /// A line or a conic is smooth everywhere.
    [[nodiscard]] static bool AtJoint(double /*t*/) { return false; }
};

/// The surface's partials come from its own Deriv, so any surface fits. At
/// a pole of a sphere S_u vanishes, within rounding: the conditioning, the
/// sine of an angle, scales that out and stays near 1, so the pole is
/// detected on its own and the point is Indeterminate, a singularity of the
/// parameters, not of the geometry (ADR-0021, section 5).
template <typename Side>
[[nodiscard]] PointSystem SystemOf(const Side& curve, const Surface& surface,
                                   const CurveSurfacePoint& point)
{
    const Point2& uv = point.OnSurface;
    PointSystem s{curve.Tangent(point.Parameter),
                  Deriv(surface, uv, 1, 0),
                  Deriv(surface, uv, 0, 1),
                  curve.At(point.Parameter) - Eval(surface, uv),
                  0.0,
                  0.0,
                  false,
                  false,
                  false};
    s.AtJoint = curve.AtJoint(point.Parameter);
    if (const BSplineSurface* spline = surface.Target<BSplineSurface>()) {
        const Detail::SurfaceJoint joint = Detail::SurfaceJointAt(*spline, uv);
        s.AtJoint = s.AtJoint || joint == Detail::SurfaceJoint::Boundary;
        s.OnKnotLine = joint == Detail::SurfaceJoint::KnotLine;
    }
    const Vec3 normal = Cross(s.Su, s.Sv);
    s.Det = Dot(s.Tangent, normal);
    s.Conditioning = std::abs(s.Det) / (Length(s.Tangent) * Length(normal));
    s.ChartConditioning = ChartConditioningOf(s.Su, s.Sv);
    s.AtPole = !(s.ChartConditioning > PoleRatio);
    return s;
}

/// The surfaces whose defining values a SurfaceBinding can move.
[[nodiscard]] bool IsSupported(const Surface& surface)
{
    return surface.Target<Plane>() != nullptr || surface.Target<Sphere>() != nullptr ||
           surface.Target<Cylinder>() != nullptr || surface.Target<Cone>() != nullptr ||
           surface.Target<Torus>() != nullptr || surface.Target<Ellipsoid>() != nullptr ||
           surface.Target<BSplineSurface>() != nullptr;
}

[[nodiscard]] bool IsPoleComponent(const SurfaceComponent component)
{
    return component == SurfaceComponent::PoleX || component == SurfaceComponent::PoleY ||
           component == SurfaceComponent::PoleZ || component == SurfaceComponent::PoleWeight;
}

/// Whether an analytic surface has the value a component moves: every one
/// its origin, all but the plane and the ellipsoid a Radius, the torus a
/// MinorRadius, the cone a SemiAngle, the ellipsoid its three semi-axes;
/// none a pole.
[[nodiscard]] bool HasAnalytic(const Surface& surface, const SurfaceComponent component)
{
    if (IsPoleComponent(component)) {
        return false;
    }
    switch (component) {
    case SurfaceComponent::Radius:
        return surface.Target<Plane>() == nullptr && surface.Target<Ellipsoid>() == nullptr;
    case SurfaceComponent::MinorRadius:
        return surface.Target<Torus>() != nullptr;
    case SurfaceComponent::SemiAngle:
        return surface.Target<Cone>() != nullptr;
    case SurfaceComponent::SemiAxisA:
    case SurfaceComponent::SemiAxisB:
    case SurfaceComponent::SemiAxisC:
        return surface.Target<Ellipsoid>() != nullptr;
    default:
        return true;
    }
}

/// Whether the surface has the value a binding moves: an analytic surface
/// as HasAnalytic says, a B-spline surface its poles and weights and
/// nothing else.
[[nodiscard]] bool Has(const Surface& surface, const SurfaceBinding& binding)
{
    if (const BSplineSurface* spline = surface.Target<BSplineSurface>()) {
        return IsPoleComponent(binding.Component) && binding.Pole < spline->Poles.size();
    }
    return HasAnalytic(surface, binding.Component);
}

/// Whether a point has a derivative, and why not when it has none.
[[nodiscard]] std::pair<DerivativeStatus, std::string_view> Classify(const CurveSurfacePoint& point,
                                                                     const PointSystem& system)
{
    const double conditioning = std::min(system.Conditioning, system.ChartConditioning);
    if (point.Contact != ContactType::Crossing) {
        return {DerivativeStatus::Nondifferentiable,
                "a tangential contact: the points merge or vanish as the geometry moves"};
    }
    if (!point.Decided) {
        return {DerivativeStatus::Indeterminate,
                "a point the solver did not decide: its contact is not established"};
    }
    if (system.AtJoint) {
        return {DerivativeStatus::Nondifferentiable,
                "a crossing at a B-spline curve's own end or corner, or on a B-spline surface's "
                "boundary: the point leaves the geometry, or changes arm, as it moves"};
    }
    if (system.OnKnotLine) {
        return {DerivativeStatus::Indeterminate,
                "a crossing on a knot line of a B-spline surface where its partials may jump: "
                "the regularity there is not established"};
    }
    if (system.AtPole) {
        return {DerivativeStatus::Indeterminate,
                "a surface parameter chart whose rank is not resolved within rounding"};
    }
    if (!(conditioning > 0.0) || !std::isfinite(conditioning)) { // STEREON-LINT-ALLOW(epsilon)
        return {DerivativeStatus::Indeterminate,
                "a decided crossing whose system is singular: at a pole of the surface's "
                "parameters, or tangent within rounding"};
    }
    if (conditioning < NearEventSine) {
        return {DerivativeStatus::NearEvent,
                "a grazing crossing or an ill-conditioned surface parameter chart"};
    }
    return {DerivativeStatus::Valid, {}};
}

/// Worse statuses rank higher: a result takes its worst point's.
[[nodiscard]] int Rank(const DerivativeStatus status)
{
    switch (status) {
    case DerivativeStatus::Valid:
        return 0;
    case DerivativeStatus::NearEvent:
        return 1;
    case DerivativeStatus::Indeterminate:
        return 2;
    case DerivativeStatus::Nondifferentiable:
        return 3;
    case DerivativeStatus::NotSupported:
        return 4;
    }
    return 4;
}

/// The systems of every point, the result's status and its diagnostics.
struct Analysis {
    std::vector<PointSystem> Systems;
    DerivativeStatus Status = DerivativeStatus::Valid;
    std::string Reason;
    double Residual = 0.0;
    double Conditioning = 1.0;
};

template <typename Side>
[[nodiscard]] Analysis Analyze(const Side& curve, const Surface& surface,
                               const CurveSurfaceIntersection& intersection)
{
    Analysis a;
    if (!intersection.Overlaps.empty()) {
        a.Status = DerivativeStatus::Nondifferentiable;
        a.Reason = "the curve lies in the surface: its points are not isolated";
        return a;
    }
    for (std::size_t k = 0; k < intersection.Points.size(); ++k) {
        const PointSystem s = SystemOf(curve, surface, intersection.Points[k]);
        const auto [status, why] = Classify(intersection.Points[k], s);
        if (Rank(status) > Rank(a.Status)) {
            a.Status = status;
            a.Reason = "point " + std::to_string(k) + ": " + std::string(why);
        }
        a.Residual = std::max(a.Residual, Length(s.Residual));
        a.Conditioning = std::min({a.Conditioning, s.Conditioning, s.ChartConditioning});
        a.Systems.push_back(s);
    }
    return a;
}

/// z' = (t', u', v') solving F_z z' = r, columns C', -S_u, -S_v.
[[nodiscard]] std::array<double, 3> Solve(const PointSystem& s, const Vec3& r)
{
    return {Dot(r, Cross(s.Su, s.Sv)) / s.Det, -Dot(s.Tangent, Cross(r, s.Sv)) / s.Det,
            -Dot(s.Tangent, Cross(s.Su, r)) / s.Det};
}

/// y solving F_z^T y = g.
[[nodiscard]] Vec3 SolveTransposed(const PointSystem& s, const std::array<double, 3>& g)
{
    return (g[0] * Cross(s.Su, s.Sv) + g[1] * Cross(s.Tangent, s.Sv) +
            g[2] * Cross(s.Su, s.Tangent)) /
           s.Det;
}

/// The unit radial direction cos u X + sin u Y of a surface of revolution.
template <typename S>
[[nodiscard]] Vec3 Radial(const S& surface, const double u)
{
    return std::cos(u) * surface.XAxis + std::sin(u) * surface.YAxis;
}

/// dS/d(component) at fixed (u, v) of a cone, O + (R + v sin a) radial(u) +
/// v cos a axis: the radius moves it along radial(u), the semi-angle by
/// v (cos a radial(u) - sin a axis).
[[nodiscard]] Vec3 ConePartial(const Cone& cone, const Point2& uv, const SurfaceComponent component)
{
    const Vec3 radial = Radial(cone, uv.X);
    if (component == SurfaceComponent::Radius) {
        return radial;
    }
    const double a = cone.SemiAngle;
    return uv.Y * (std::cos(a) * radial - std::sin(a) * Axis(cone));
}

/// dS/d(component) at fixed (u, v) of a torus, C + (R + r cos v) radial(u)
/// + r sin v axis: the major radius moves it along radial(u), the minor
/// one along the tube's normal cos v radial(u) + sin v axis.
[[nodiscard]] Vec3 TorusPartial(const Torus& torus, const Point2& uv,
                                const SurfaceComponent component)
{
    const Vec3 radial = Radial(torus, uv.X);
    if (component == SurfaceComponent::Radius) {
        return radial;
    }
    return std::cos(uv.Y) * radial + std::sin(uv.Y) * Axis(torus);
}

/// dS/d(component) at fixed (u, v) of an ellipsoid, C + cos v (A cos u X +
/// B sin u Y) + C sin v axis: each semi-axis moves the point along its own
/// axis by the factor it multiplies.
[[nodiscard]] Vec3 EllipsoidPartial(const Ellipsoid& ellipsoid, const Point2& uv,
                                    const SurfaceComponent component)
{
    switch (component) {
    case SurfaceComponent::SemiAxisA:
        return (std::cos(uv.Y) * std::cos(uv.X)) * ellipsoid.XAxis;
    case SurfaceComponent::SemiAxisB:
        return (std::cos(uv.Y) * std::sin(uv.X)) * ellipsoid.YAxis;
    default:
        return std::sin(uv.Y) * Axis(ellipsoid);
    }
}

[[nodiscard]] bool IsRotation(const SurfaceComponent component)
{
    return component == SurfaceComponent::RotationX || component == SurfaceComponent::RotationY ||
           component == SurfaceComponent::RotationZ;
}

/// S(u, v) - origin of an analytic surface, formed in its frame, and the
/// frame: XAxis, YAxis and the third axis, a plane's X x Y, every other
/// surface's Axis.
struct FrameOffset {
    Vec3 Offset;
    Vec3 X;
    Vec3 Y;
    Vec3 Third;
};

template <typename S>
[[nodiscard]] FrameOffset InFrame(const S& s, const Vec3& offset, const Vec3& third)
{
    return {offset, s.XAxis, s.YAxis, third};
}

[[nodiscard]] FrameOffset QuadricOffset(const Surface& surface, const Point2& uv)
{
    const double u = uv.X;
    const double v = uv.Y;
    if (const Sphere* sphere = surface.Target<Sphere>()) {
        const Vec3 axis = Axis(*sphere);
        return InFrame(*sphere,
                       sphere->Radius * (std::cos(v) * Radial(*sphere, u) + std::sin(v) * axis),
                       axis);
    }
    if (const Cylinder* cylinder = surface.Target<Cylinder>()) {
        const Vec3 axis = Axis(*cylinder);
        return InFrame(*cylinder, cylinder->Radius * Radial(*cylinder, u) + v * axis, axis);
    }
    const Ellipsoid& e = *surface.Target<Ellipsoid>();
    const Vec3 axis = Axis(e);
    return InFrame(e,
                   std::cos(v) * ((e.A * std::cos(u)) * e.XAxis + (e.B * std::sin(u)) * e.YAxis) +
                       (e.C * std::sin(v)) * axis,
                   axis);
}

[[nodiscard]] FrameOffset OffsetOf(const Surface& surface, const Point2& uv)
{
    const double u = uv.X;
    const double v = uv.Y;
    if (const Plane* plane = surface.Target<Plane>()) {
        return InFrame(*plane, u * plane->XAxis + v * plane->YAxis,
                       Cross(plane->XAxis, plane->YAxis));
    }
    if (const Cone* cone = surface.Target<Cone>()) {
        const Vec3 axis = Axis(*cone);
        const double a = cone->SemiAngle;
        return InFrame(
            *cone, (cone->Radius + v * std::sin(a)) * Radial(*cone, u) + (v * std::cos(a)) * axis,
            axis);
    }
    if (const Torus* torus = surface.Target<Torus>()) {
        const Vec3 axis = Axis(*torus);
        return InFrame(*torus,
                       (torus->MajorRadius + torus->MinorRadius * std::cos(v)) * Radial(*torus, u) +
                           (torus->MinorRadius * std::sin(v)) * axis,
                       axis);
    }
    return QuadricOffset(surface, uv);
}

/// e_k x (S - origin) for a turn of the frame about its axis k.
[[nodiscard]] Vec3 TurnPartial(const Surface& surface, const Point2& uv,
                               const SurfaceComponent component)
{
    const FrameOffset f = OffsetOf(surface, uv);
    return Turned(static_cast<int>(component) - static_cast<int>(SurfaceComponent::RotationX), f.X,
                  f.Y, f.Third, f.Offset);
}

[[nodiscard]] Vec3 ShapePartial(const Surface& surface, const Point2& uv,
                                SurfaceComponent component);

/// dS/d(component) at fixed (u, v), per unit of the component: the origin
/// moves every point alike; the radius moves a sphere's point along
/// its unit normal and a cylinder's along its radial direction. Form these
/// locally: subtracting world positions loses accuracy after translation.
/// The cone's and the torus's are ConePartial's and TorusPartial's.
[[nodiscard]] Vec3 SurfacePartial(const Surface& surface, const Point2& uv,
                                  const SurfaceBinding& binding)
{
    const SurfaceComponent component = binding.Component;
    if (const BSplineSurface* spline = surface.Target<BSplineSurface>()) {
        const auto pole = static_cast<PoleComponent>(static_cast<int>(component) -
                                                     static_cast<int>(SurfaceComponent::PoleX));
        return PoleVelocity(*spline, binding.Pole, pole, uv);
    }
    if (component == SurfaceComponent::OriginX || component == SurfaceComponent::OriginY ||
        component == SurfaceComponent::OriginZ) {
        return UnitAlong(static_cast<int>(component));
    }
    if (IsRotation(component)) {
        return TurnPartial(surface, uv, component);
    }
    return ShapePartial(surface, uv, component);
}

/// An analytic surface's partial in a radius, an angle or a semi-axis.
[[nodiscard]] Vec3 ShapePartial(const Surface& surface, const Point2& uv,
                                const SurfaceComponent component)
{
    if (const Sphere* sphere = surface.Target<Sphere>()) {
        return std::cos(uv.Y) * Radial(*sphere, uv.X) + std::sin(uv.Y) * Axis(*sphere);
    }
    if (const Cylinder* cylinder = surface.Target<Cylinder>()) {
        return Radial(*cylinder, uv.X);
    }
    if (const Cone* cone = surface.Target<Cone>()) {
        return ConePartial(*cone, uv, component);
    }
    if (const Torus* torus = surface.Target<Torus>()) {
        return TorusPartial(*torus, uv, component);
    }
    if (const Ellipsoid* ellipsoid = surface.Target<Ellipsoid>()) {
        return EllipsoidPartial(*ellipsoid, uv, component);
    }
    // A binding of a value the surface does not have was refused by
    // CheckSurfaceBindings; nothing moves here.
    return {};
}

[[nodiscard]] Result<void> CheckSurfaceBindings(const std::span<const SurfaceBinding> bindings,
                                                const Surface& surface, const ParameterSet& set,
                                                const std::string_view where)
{
    for (const SurfaceBinding& b : bindings) {
        ParameterQuantity quantity = ParameterQuantity::Length;
        if (b.Component == SurfaceComponent::SemiAngle || IsRotation(b.Component)) {
            quantity = ParameterQuantity::Angle;
        } else if (b.Component == SurfaceComponent::PoleWeight) {
            quantity = ParameterQuantity::Dimensionless;
        }
        STEREON_TRY_VOID(CheckParameter(set, b.Parameter, quantity, where));
        if (!Has(surface, b)) {
            return Fail(ErrorCode::InvalidInput,
                        std::string(where) +
                            ": a binding of a value the surface does not have (a radius on a "
                            "plane or an ellipsoid, a minor radius off a torus, a semi-angle "
                            "off a cone, a semi-axis off an ellipsoid, a pole off a B-spline "
                            "surface or past its last, an analytic value on one)");
        }
    }
    return {};
}

/// An intersection passed to the derivative API is an external primal
/// result. Check both its stored location and its current geometric residual
/// before using the inverse Jacobian; otherwise a stale result can produce a
/// plausible but incorrect sensitivity. The budget is for roundoff in the
/// geometry coordinates, not a geometric modelling tolerance.
[[nodiscard]] bool ConsistentContact(const Point3& stored, const Point3& onCurve,
                                     const Point3& onSurface)
{
    const auto size = [](const Point3& p) {
        return std::max({std::abs(p.X), std::abs(p.Y), std::abs(p.Z)});
    };
    const double scale = std::max({1.0, size(stored), size(onCurve), size(onSurface)});
    const double budget = 512.0 * std::numeric_limits<double>::epsilon() * scale;
    return std::isfinite(budget) && Distance(stored, onCurve) <= budget &&
           Distance(stored, onSurface) <= budget;
}

/// The curve's bindings, the surface's, and every point on the curve's
/// domain.
template <typename Side>
[[nodiscard]] Result<void>
CheckInput(const Side& curve, const std::span<const SurfaceBinding> surfaceBindings,
           const Surface& surface, const CurveSurfaceIntersection& intersection,
           const ParameterSet& set, const std::string_view where)
{
    STEREON_TRY_VOID(curve.Check(set, where));
    STEREON_TRY_VOID(CheckSurfaceBindings(surfaceBindings, surface, set, where));
    for (const CurveSurfacePoint& p : intersection.Points) {
        if (!std::isfinite(p.Parameter) || !std::isfinite(p.OnSurface.X) ||
            !std::isfinite(p.OnSurface.Y) || !curve.Covers(p.Parameter)) {
            return Fail(ErrorCode::InvalidInput,
                        std::string(where) + ": point parameters are non-finite or out of domain");
        }
        if (!ConsistentContact(p.Position, curve.At(p.Parameter), Eval(surface, p.OnSurface))) {
            return Fail(ErrorCode::InvalidInput,
                        std::string(where) +
                            ": stale intersection point does not lie on both current geometries");
        }
    }
    return {};
}

/// The answer for a surface no binding can move yet.
[[nodiscard]] Result<SensitivityResult> Unsupported(const std::string_view where)
{
    return SensitivityResult::Without(DerivativeStatus::NotSupported,
                                      std::string(where) +
                                          ": a curve against this surface type has no products "
                                          "yet; the elementary surfaces have theirs");
}

/// The regime: how many points, and how each meets the surface.
[[nodiscard]] std::uint64_t Signature(const CurveSurfaceIntersection& intersection)
{
    std::uint64_t hash = 14695981039346656037ull; // FNV-1a
    const auto mix = [&hash](const std::uint64_t value) {
        for (int byte = 0; byte < 8; ++byte) {
            hash = (hash ^ ((value >> (8 * byte)) & 0xFFu)) * 1099511628211ull;
        }
    };
    mix(intersection.Points.size());
    mix(intersection.Overlaps.size());
    for (const CurveSurfacePoint& p : intersection.Points) {
        mix(static_cast<std::uint64_t>(p.Contact));
    }
    return hash;
}

/// The values as the analysis's status, unless the arithmetic overflowed,
/// which is Indeterminate rather than a derivative.
[[nodiscard]] Result<SensitivityResult> Published(const Analysis& a, std::vector<double> values,
                                                  const std::uint64_t signature,
                                                  const std::string_view where)
{
    for (std::size_t k = 0; k < values.size(); ++k) {
        if (!std::isfinite(values[k])) {
            return SensitivityResult::Without(DerivativeStatus::Indeterminate,
                                              std::string(where) +
                                                  ": the derivative overflowed: component " +
                                                  std::to_string(k) + " is not finite");
        }
    }
    STEREON_TRY(SensitivityResult result,
                SensitivityResult::Computed(a.Status, std::move(values), signature));
    result.SetDiagnostics(a.Residual, a.Conditioning);
    return result;
}

/// The point's velocity for the seed: C_p p' and S_p p'.
template <typename Side>
[[nodiscard]] std::pair<Vec3, Vec3>
Velocities(const Side& curve, const std::span<const SurfaceBinding> surfaceBindings,
           const Surface& surface, const SensitivityContext& sensitivity,
           const CurveSurfacePoint& point)
{
    const ParameterSet& set = sensitivity.GetParameters();
    const std::span<const double> seed = sensitivity.GetSeed();
    const auto rate = [&](const ParameterId p) { return seed[p.GetIndex()] * set.GetReference(p); };
    Vec3 onCurve{};
    Vec3 onSurface{};
    for (const auto& b : curve.Bindings) {
        onCurve += rate(b.Parameter) * curve.Partial(b, point.Parameter);
    }
    for (const SurfaceBinding& b : surfaceBindings) {
        onSurface += rate(b.Parameter) * SurfacePartial(surface, point.OnSurface, b);
    }
    return {onCurve, onSurface};
}

template <typename Side>
[[nodiscard]] Result<CurveSurfaceLinearization>
LinearizeOn(const Side& curve, const Surface& surface, const CurveSurfacePoint& point)
{
    if (!std::isfinite(point.OnSurface.X) || !std::isfinite(point.OnSurface.Y) ||
        !std::isfinite(point.Parameter) || !curve.Covers(point.Parameter)) {
        return Fail(ErrorCode::InvalidInput,
                    "Linearize: the point's parameters must be finite and on the curve");
    }
    if (surface.IsEmpty()) {
        return Fail(ErrorCode::InvalidInput, "Linearize: an empty surface");
    }
    const PointSystem s = SystemOf(curve, surface, point);
    return CurveSurfaceLinearization{s.Residual,
                                     s.Tangent,
                                     s.Su,
                                     s.Sv,
                                     std::min(s.Conditioning, s.ChartConditioning),
                                     Classify(point, s).first};
}

template <typename Side>
[[nodiscard]] Result<SensitivityResult> JvpOn(const Side& curve, const Surface& surface,
                                              const std::span<const SurfaceBinding> surfaceBindings,
                                              const CurveSurfaceIntersection& intersection,
                                              const SensitivityContext& sensitivity)
{
    if (surface.IsEmpty() || !IsSupported(surface)) {
        return Unsupported("IntersectJvp");
    }
    STEREON_TRY_VOID(CheckInput(curve, surfaceBindings, surface, intersection,
                                sensitivity.GetParameters(), "IntersectJvp"));
    if (sensitivity.GetSeed().size() != sensitivity.GetParameters().GetSize()) {
        return Fail(ErrorCode::InvalidInput, "IntersectJvp: the context has no seed");
    }
    const Analysis a = Analyze(curve, surface, intersection);
    if (!HasDerivative(a.Status)) {
        return SensitivityResult::Without(a.Status, "IntersectJvp: " + a.Reason);
    }
    std::vector<double> values;
    for (std::size_t k = 0; k < intersection.Points.size(); ++k) {
        const PointSystem& s = a.Systems[k];
        const auto [onCurve, onSurface] =
            Velocities(curve, surfaceBindings, surface, sensitivity, intersection.Points[k]);
        const std::array<double, 3> z = Solve(s, onSurface - onCurve);
        const Vec3 x = onCurve + z[0] * s.Tangent;
        values.insert(values.end(), {x.X, x.Y, x.Z, z[0], z[1], z[2]});
    }
    return Published(a, std::move(values), Signature(intersection), "IntersectJvp");
}

/// One point's share of the reverse product. With x' = C_p p' + C' t' and
/// F_z z' = S_p p' - C_p p', the pairing with (x_bar, z_bar) is
/// x_bar . C_p p' + y . (S_p p' - C_p p'), where
/// F_z^T y = (t_bar + C' . x_bar, u_bar, v_bar).
template <typename Side>
void AccumulatePoint(const Side& curve, const std::span<const SurfaceBinding> surfaceBindings,
                     const Surface& surface, const ParameterSet& set, const PointSystem& s,
                     const CurveSurfacePoint& point, const std::span<const double> bar,
                     std::vector<double>& values)
{
    const Vec3 xBar{bar[0], bar[1], bar[2]};
    const Vec3 y = SolveTransposed(s, {bar[3] + Dot(s.Tangent, xBar), bar[4], bar[5]});
    for (const auto& b : curve.Bindings) {
        values[b.Parameter.GetIndex()] +=
            set.GetReference(b.Parameter) * Dot(xBar - y, curve.Partial(b, point.Parameter));
    }
    for (const SurfaceBinding& b : surfaceBindings) {
        values[b.Parameter.GetIndex()] +=
            set.GetReference(b.Parameter) * Dot(y, SurfacePartial(surface, point.OnSurface, b));
    }
}

template <typename Side>
[[nodiscard]] Result<SensitivityResult> VjpOn(const Side& curve, const Surface& surface,
                                              const std::span<const SurfaceBinding> surfaceBindings,
                                              const CurveSurfaceIntersection& intersection,
                                              const SensitivityContext& sensitivity)
{
    if (surface.IsEmpty() || !IsSupported(surface)) {
        return Unsupported("IntersectVjp");
    }
    const ParameterSet& set = sensitivity.GetParameters();
    STEREON_TRY_VOID(
        CheckInput(curve, surfaceBindings, surface, intersection, set, "IntersectVjp"));
    const std::span<const double> adjoint = sensitivity.GetAdjoint();
    if (adjoint.size() != CurveSurfacePointValues * intersection.Points.size()) {
        return Fail(ErrorCode::InvalidInput,
                    "IntersectVjp: the adjoint must have six components per point");
    }
    const Analysis a = Analyze(curve, surface, intersection);
    if (!HasDerivative(a.Status)) {
        return SensitivityResult::Without(a.Status, "IntersectVjp: " + a.Reason);
    }
    std::vector<double> values(set.GetSize(), 0.0);
    for (std::size_t k = 0; k < intersection.Points.size(); ++k) {
        AccumulatePoint(curve, surfaceBindings, surface, set, a.Systems[k], intersection.Points[k],
                        adjoint.subspan(CurveSurfacePointValues * k, CurveSurfacePointValues),
                        values);
    }
    return Published(a, std::move(values), Signature(intersection), "IntersectVjp");
}

} // namespace

Result<CurveSurfaceLinearization> Linearize(const Line& line, const Surface& surface,
                                            const CurveSurfacePoint& point)
{
    return LinearizeOn(LineSide{line, {}}, surface, point);
}

Result<CurveSurfaceLinearization> Linearize(const BSplineCurve& curve, const Surface& surface,
                                            const CurveSurfacePoint& point)
{
    return LinearizeOn(SplineSide{curve, {}}, surface, point);
}

Result<CurveSurfaceLinearization> Linearize(const Circle& circle, const Surface& surface,
                                            const CurveSurfacePoint& point)
{
    return LinearizeOn(ConicSide<Circle>{circle, {}}, surface, point);
}

Result<CurveSurfaceLinearization> Linearize(const Ellipse& ellipse, const Surface& surface,
                                            const CurveSurfacePoint& point)
{
    return LinearizeOn(ConicSide<Ellipse>{ellipse, {}}, surface, point);
}

/// Linearize for a hyperbola's crossing: the conic side's system.
Result<CurveSurfaceLinearization> Linearize(const Hyperbola& hyperbola, const Surface& surface,
                                            const CurveSurfacePoint& point)
{
    return LinearizeOn(ConicSide<Hyperbola>{hyperbola, {}}, surface, point);
}

/// Linearize for a parabola's crossing: the conic side's system.
Result<CurveSurfaceLinearization> Linearize(const Parabola& parabola, const Surface& surface,
                                            const CurveSurfacePoint& point)
{
    return LinearizeOn(ConicSide<Parabola>{parabola, {}}, surface, point);
}

Result<SensitivityResult>
IntersectJvp(const Line& line, const std::span<const LineBinding> lineBindings,
             const Surface& surface, const std::span<const SurfaceBinding> surfaceBindings,
             const CurveSurfaceIntersection& intersection, const SensitivityContext& sensitivity)
{
    return JvpOn(LineSide{line, lineBindings}, surface, surfaceBindings, intersection, sensitivity);
}

Result<SensitivityResult>
IntersectJvp(const BSplineCurve& curve, const std::span<const PoleBinding> poleBindings,
             const Surface& surface, const std::span<const SurfaceBinding> surfaceBindings,
             const CurveSurfaceIntersection& intersection, const SensitivityContext& sensitivity)
{
    return JvpOn(SplineSide{curve, poleBindings}, surface, surfaceBindings, intersection,
                 sensitivity);
}

Result<SensitivityResult>
IntersectVjp(const Line& line, const std::span<const LineBinding> lineBindings,
             const Surface& surface, const std::span<const SurfaceBinding> surfaceBindings,
             const CurveSurfaceIntersection& intersection, const SensitivityContext& sensitivity)
{
    return VjpOn(LineSide{line, lineBindings}, surface, surfaceBindings, intersection, sensitivity);
}

Result<SensitivityResult>
IntersectVjp(const BSplineCurve& curve, const std::span<const PoleBinding> poleBindings,
             const Surface& surface, const std::span<const SurfaceBinding> surfaceBindings,
             const CurveSurfaceIntersection& intersection, const SensitivityContext& sensitivity)
{
    return VjpOn(SplineSide{curve, poleBindings}, surface, surfaceBindings, intersection,
                 sensitivity);
}

Result<SensitivityResult>
IntersectJvp(const Circle& circle, const std::span<const ConicBinding> conicBindings,
             const Surface& surface, const std::span<const SurfaceBinding> surfaceBindings,
             const CurveSurfaceIntersection& intersection, const SensitivityContext& sensitivity)
{
    return JvpOn(ConicSide<Circle>{circle, conicBindings}, surface, surfaceBindings, intersection,
                 sensitivity);
}

Result<SensitivityResult>
IntersectJvp(const Ellipse& ellipse, const std::span<const ConicBinding> conicBindings,
             const Surface& surface, const std::span<const SurfaceBinding> surfaceBindings,
             const CurveSurfaceIntersection& intersection, const SensitivityContext& sensitivity)
{
    return JvpOn(ConicSide<Ellipse>{ellipse, conicBindings}, surface, surfaceBindings, intersection,
                 sensitivity);
}

Result<SensitivityResult>
IntersectVjp(const Circle& circle, const std::span<const ConicBinding> conicBindings,
             const Surface& surface, const std::span<const SurfaceBinding> surfaceBindings,
             const CurveSurfaceIntersection& intersection, const SensitivityContext& sensitivity)
{
    return VjpOn(ConicSide<Circle>{circle, conicBindings}, surface, surfaceBindings, intersection,
                 sensitivity);
}

Result<SensitivityResult>
IntersectVjp(const Ellipse& ellipse, const std::span<const ConicBinding> conicBindings,
             const Surface& surface, const std::span<const SurfaceBinding> surfaceBindings,
             const CurveSurfaceIntersection& intersection, const SensitivityContext& sensitivity)
{
    return VjpOn(ConicSide<Ellipse>{ellipse, conicBindings}, surface, surfaceBindings, intersection,
                 sensitivity);
}

Result<SensitivityResult>
/// The forward product for a hyperbola's crossings.
IntersectJvp(const Hyperbola& hyperbola, const std::span<const ConicBinding> conicBindings,
             const Surface& surface, const std::span<const SurfaceBinding> surfaceBindings,
             const CurveSurfaceIntersection& intersection, const SensitivityContext& sensitivity)
{
    return JvpOn(ConicSide<Hyperbola>{hyperbola, conicBindings}, surface, surfaceBindings,
                 intersection, sensitivity);
}

Result<SensitivityResult>
/// The forward product for a parabola's crossings.
IntersectJvp(const Parabola& parabola, const std::span<const ConicBinding> conicBindings,
             const Surface& surface, const std::span<const SurfaceBinding> surfaceBindings,
             const CurveSurfaceIntersection& intersection, const SensitivityContext& sensitivity)
{
    return JvpOn(ConicSide<Parabola>{parabola, conicBindings}, surface, surfaceBindings,
                 intersection, sensitivity);
}

Result<SensitivityResult>
/// The reverse product for a hyperbola's crossings.
IntersectVjp(const Hyperbola& hyperbola, const std::span<const ConicBinding> conicBindings,
             const Surface& surface, const std::span<const SurfaceBinding> surfaceBindings,
             const CurveSurfaceIntersection& intersection, const SensitivityContext& sensitivity)
{
    return VjpOn(ConicSide<Hyperbola>{hyperbola, conicBindings}, surface, surfaceBindings,
                 intersection, sensitivity);
}

Result<SensitivityResult>
/// The reverse product for a parabola's crossings.
IntersectVjp(const Parabola& parabola, const std::span<const ConicBinding> conicBindings,
             const Surface& surface, const std::span<const SurfaceBinding> surfaceBindings,
             const CurveSurfaceIntersection& intersection, const SensitivityContext& sensitivity)
{
    return VjpOn(ConicSide<Parabola>{parabola, conicBindings}, surface, surfaceBindings,
                 intersection, sensitivity);
}

// The branch points of a surface–surface intersection (Linearization.cppm,
// BranchPointLinearization): four equations in (u_A, v_A, u_B, v_B), three
// from S_A = S_B and the normal-plane tracking constraint, solved by
// Gaussian elimination with partial pivoting, forward for the JVP and
// transposed for the VJP.

namespace {

using Row4 = std::array<double, 4>;
using Matrix4 = std::array<Row4, 4>;

/// Newton's method from a certified branch starts within its bound of the
/// point and converges quadratically: a few steps reach rounding. A cap,
/// not a tolerance.
constexpr int NewtonSteps = 8;

/// m and r reduced to upper triangular form, the pivot of each column the
/// largest left below the diagonal.
void Eliminate(Matrix4& m, Row4& r)
{
    for (std::size_t c = 0; c < 4; ++c) {
        std::size_t pivot = c;
        for (std::size_t i = c + 1; i < 4; ++i) {
            pivot = std::abs(m[i][c]) > std::abs(m[pivot][c]) ? i : pivot;
        }
        std::swap(m[c], m[pivot]);
        std::swap(r[c], r[pivot]);
        for (std::size_t i = c + 1; i < 4; ++i) {
            const double f = m[i][c] / m[c][c];
            for (std::size_t j = c; j < 4; ++j) {
                m[i][j] -= f * m[c][j];
            }
            r[i] -= f * r[c];
        }
    }
}

/// x solving m x = r; not finite when m is singular.
[[nodiscard]] Row4 Solve4(Matrix4 m, Row4 r)
{
    Eliminate(m, r);
    Row4 x{};
    for (std::size_t c = 4; c-- > 0;) {
        double sum = r[c];
        for (std::size_t j = c + 1; j < 4; ++j) {
            sum -= m[c][j] * x[j];
        }
        x[c] = sum / m[c][c];
    }
    return x;
}

[[nodiscard]] Matrix4 Transposed(const Matrix4& m)
{
    Matrix4 t{};
    for (std::size_t i = 0; i < 4; ++i) {
        for (std::size_t j = 0; j < 4; ++j) {
            t[j][i] = m[i][j];
        }
    }
    return t;
}

/// The system of a branch point at its parameters: the position on A, the
/// residual S_A - S_B, the unit tangent T naming the tracking plane, the
/// partials, and the regularity.
struct BranchSystem {
    Point2 OnA;
    Point2 OnB;
    Point3 Position;
    Vec3 Residual;
    Vec3 Tangent;
    Vec3 SuA;
    Vec3 SvA;
    Vec3 SuB;
    Vec3 SvB;
    double Conditioning = 0.0;
    double ChartConditioning = 1.0;
    bool AtPole = false;
};

/// The system at (onA, onB), for the tangent already in s.
/// A point of a B-spline surface's parameters held in its domain: a branch
/// ending on the patch's boundary has its pcurve end there to rounding, and
/// Newton's steps from it may leave by as much, where Eval's contract does
/// not reach. Other surfaces' parameters are left alone (an angle wraps).
[[nodiscard]] Point2 Within(const Surface& surface, const Point2& uv)
{
    if (surface.Target<BSplineSurface>() == nullptr) {
        return uv;
    }
    const Box2 d = Domain(surface);
    return {std::clamp(uv.X, d.X.GetLower(), d.X.GetUpper()),
            std::clamp(uv.Y, d.Y.GetLower(), d.Y.GetUpper())};
}

void Fill(const Surface& a, const Surface& b, const Point2& onA, const Point2& onB, BranchSystem& s)
{
    s.OnA = Within(a, onA);
    s.OnB = Within(b, onB);
    s.Position = Eval(a, s.OnA);
    s.Residual = s.Position - Eval(b, s.OnB);
    s.SuA = Deriv(a, s.OnA, 1, 0);
    s.SvA = Deriv(a, s.OnA, 0, 1);
    s.SuB = Deriv(b, s.OnB, 1, 0);
    s.SvB = Deriv(b, s.OnB, 0, 1);
    const Vec3 normalA = Cross(s.SuA, s.SvA);
    const Vec3 normalB = Cross(s.SuB, s.SvB);
    s.ChartConditioning =
        std::min(ChartConditioningOf(s.SuA, s.SvA), ChartConditioningOf(s.SuB, s.SvB));
    s.AtPole = !(s.ChartConditioning > PoleRatio);
    s.Conditioning =
        std::abs(Dot(s.Tangent, Cross(normalA, normalB))) / (Length(normalA) * Length(normalB));
}

/// F_z: rows S_Au, S_Av, -S_Bu, -S_Bv by coordinate, then the tracking row.
[[nodiscard]] Matrix4 MatrixOf(const BranchSystem& s)
{
    return {{{s.SuA.X, s.SvA.X, -s.SuB.X, -s.SvB.X},
             {s.SuA.Y, s.SvA.Y, -s.SuB.Y, -s.SvB.Y},
             {s.SuA.Z, s.SvA.Z, -s.SuB.Z, -s.SvB.Z},
             {Dot(s.Tangent, s.SuA), Dot(s.Tangent, s.SvA), 0.0, 0.0}}};
}

[[nodiscard]] bool AllFinite(const Row4& x)
{
    return std::ranges::all_of(x, [](const double v) { return std::isfinite(v); });
}

/// Newton's method on S_A - S_B = 0 and T . (S_A - x0) = 0 from the
/// parameters in s, which it leaves at the last iterate.
void Refine(const Surface& a, const Surface& b, const Point3& x0, BranchSystem& s)
{
    for (int step = 0; step < NewtonSteps; ++step) {
        const double tracking = Dot(s.Tangent, s.Position - x0);
        const Row4 dz =
            Solve4(MatrixOf(s), {-s.Residual.X, -s.Residual.Y, -s.Residual.Z, -tracking});
        if (!AllFinite(dz)) {
            return;
        }
        const Point2 onA = Within(a, Point2{s.OnA.X + dz[0], s.OnA.Y + dz[1]});
        const Point2 onB = Within(b, Point2{s.OnB.X + dz[2], s.OnB.Y + dz[3]});
        const bool settled = onA == s.OnA && onB == s.OnB;
        Fill(a, b, onA, onB, s);
        if (settled) {
            return;
        }
    }
}

/// Whether the refined point lies on both surfaces and in the tracking
/// plane to rounding, and near the branch's point: within its bound of
/// both surfaces, so within twice that over the sine of their angle of
/// the curve where they meet.
[[nodiscard]] bool OnBoth(const BranchSystem& s, const Point3& x0, const double bound)
{
    const auto size = [](const Point3& p) {
        return std::max({std::abs(p.X), std::abs(p.Y), std::abs(p.Z)});
    };
    const double scale = std::max({1.0, size(x0), size(s.Position)});
    const double budget = 512.0 * std::numeric_limits<double>::epsilon() * scale;
    const double reach = 2.0 * (bound + budget) / std::max(s.Conditioning, NearEventSine);
    return std::isfinite(budget) && Length(s.Residual) <= budget &&
           std::abs(Dot(s.Tangent, s.Position - x0)) <= budget && Distance(s.Position, x0) <= reach;
}

/// Whether a branch point has a derivative, and why not when it has none.
[[nodiscard]] std::pair<DerivativeStatus, std::string_view>
ClassifyBranch(const IntersectionBranch& branch, const BranchSystem& s)
{
    if (branch.Contact != ContactType::Crossing) {
        return {DerivativeStatus::Nondifferentiable,
                "a tangential or overlap branch: the surfaces touch along it, and it splits or "
                "vanishes as they move"};
    }
    if (!branch.IsCertified()) {
        return {DerivativeStatus::Indeterminate,
                "a branch the solver did not certify: its point is not established"};
    }
    if (s.AtPole) {
        return {DerivativeStatus::Indeterminate,
                "a surface parameter chart whose rank is not resolved within rounding"};
    }
    if (!(s.Conditioning > 0.0) || !std::isfinite(s.Conditioning)) { // STEREON-LINT-ALLOW(epsilon)
        return {DerivativeStatus::Indeterminate,
                "a crossing whose system is singular: tangent within rounding, or the branch "
                "inside its tracking plane"};
    }
    if (std::min(s.Conditioning, s.ChartConditioning) < NearEventSine) {
        return {DerivativeStatus::NearEvent,
                "a grazing crossing or an ill-conditioned surface parameter chart"};
    }
    return {DerivativeStatus::Valid, {}};
}

/// A branch point: its system and its status.
struct BranchPoint {
    BranchSystem System;
    DerivativeStatus Status = DerivativeStatus::Valid;
    std::string_view Reason;
};

/// Whether t is a parameter of the branch: in its Range and in the domain
/// of each of its three curves. A periodic curve, a circle or an ellipse,
/// is defined at every parameter (Eval takes it modulo the period), and a
/// branch that crosses its seam has a Range past the curve's base turn,
/// while the pcurve fitted over that Range has it as its domain.
[[nodiscard]] bool OnBranch(const IntersectionBranch& branch, const double t)
{
    const auto defined = [t](const auto& curve) {
        return Contains(Domain(curve), t) || Period(curve) > 0.0;
    };
    return std::isfinite(t) && !branch.Curve3d.IsEmpty() && !branch.OnA.IsEmpty() &&
           !branch.OnB.IsEmpty() && Contains(branch.Range, t) && defined(branch.Curve3d) &&
           defined(branch.OnA) && defined(branch.OnB);
}

/// An end of a certified branch of a bounded range: where it is, and the
/// branch's bound.
struct BranchEnd {
    Point3 At;
    double Bound = 0.0;
};

/// The rounding of a point's coordinates, on top of a certified bound: the
/// budget OnBoth allows.
[[nodiscard]] double RoundingAt(const Point3& p)
{
    return 512.0 * std::numeric_limits<double>::epsilon() *
           (1.0 + std::max({std::abs(p.X), std::abs(p.Y), std::abs(p.Z)}));
}

/// Whether two points, each within its bound of the intersection, may be
/// one point of it.
[[nodiscard]] bool Coincide(const Point3& p, const double boundP, const Point3& q,
                            const double boundQ)
{
    return Distance(p, q) <= boundP + boundQ + RoundingAt(p) + RoundingAt(q);
}

/// The nodes of a result: every branch end where three or more ends of
/// certified branches coincide. The handlers end branches at a node (two
/// equal cylinders through their axes' common normal, a transverse node of
/// two B-spline surfaces, four ends each) and otherwise only at the
/// requested domains' boundaries and at seams and cuts, where two ends
/// meet. An uncertified branch is Indeterminate on its own; its ends are
/// not counted.
[[nodiscard]] std::vector<BranchEnd> NodesOf(const SurfaceSurfaceIntersection& intersection)
{
    std::vector<BranchEnd> ends;
    for (const IntersectionBranch& branch : intersection.Branches) {
        if (!branch.IsCertified() || !branch.Range.IsBounded() || branch.Curve3d.IsEmpty()) {
            continue;
        }
        for (const double t : {branch.Range.GetLower(), branch.Range.GetUpper()}) {
            if (Contains(Domain(branch.Curve3d), t)) {
                ends.push_back({Eval(branch.Curve3d, t), branch.Bound});
            }
        }
    }
    std::vector<BranchEnd> nodes;
    for (const BranchEnd& end : ends) {
        const auto meeting = std::ranges::count_if(ends, [&](const BranchEnd& other) {
            return Coincide(end.At, end.Bound, other.At, other.Bound);
        });
        if (meeting >= 3) {
            nodes.push_back(end);
        }
    }
    return nodes;
}

/// Whether the branch's point at t is at one of the nodes.
[[nodiscard]] bool AtNode(const IntersectionBranch& branch, const double t,
                          const std::span<const BranchEnd> nodes)
{
    if (nodes.empty() || !OnBranch(branch, t) || !branch.IsCertified()) {
        return false;
    }
    const Point3 x = Eval(branch.Curve3d, t);
    return std::ranges::any_of(nodes, [&](const BranchEnd& node) {
        return Coincide(x, branch.Bound, node.At, node.Bound);
    });
}

/// A certified range endpoint whose current pcurve witnesses still agree
/// with the branch's spatial point within its recorded bound and rounding.
/// A failed refinement there can be a singular endpoint, not stale input.
/// In particular, a cusp has only two incident branch ends, not three.
[[nodiscard]] bool EndpointWitnesses(const Surface& a, const Surface& b,
                                     const IntersectionBranch& branch, const double t,
                                     const Point3& x0)
{
    if (!branch.IsCertified() || !branch.Range.IsBounded() ||
        (t > branch.Range.GetLower() && t < branch.Range.GetUpper())) {
        return false;
    }
    const Point3 pa = Eval(a, Within(a, Eval(branch.OnA, t)));
    const Point3 pb = Eval(b, Within(b, Eval(branch.OnB, t)));
    return Coincide(x0, branch.Bound, pa, 0.0) && Coincide(x0, branch.Bound, pb, 0.0);
}

/// A sample where the branch's curve has no tangent: at a witnessed
/// certified endpoint the point is filled from the pcurves and has no
/// ordinary derivative (Nondifferentiable at a node or on a branch that is
/// not a crossing, Indeterminate otherwise); anywhere else InvalidInput.
[[nodiscard]] Result<BranchPoint> PointWithoutTangent(const Surface& a, const Surface& b,
                                                      const IntersectionBranch& branch,
                                                      const double t, const bool atNode,
                                                      const bool witnessed,
                                                      const std::string_view where)
{
    if (!witnessed) {
        return Fail(ErrorCode::InvalidInput,
                    std::string(where) + ": the branch has no tangent at the sample");
    }
    BranchPoint p;
    p.System.Tangent = Vec3{};
    Fill(a, b, Eval(branch.OnA, t), Eval(branch.OnB, t), p.System);
    p.Status = atNode || branch.Contact != ContactType::Crossing
                   ? DerivativeStatus::Nondifferentiable
                   : DerivativeStatus::Indeterminate;
    p.Reason = "a certified endpoint has no regular tracking tangent";
    return p;
}

/// A point with a derivative refined onto both surfaces from x0, and
/// classified again there. A grazing certified endpoint is not refined
/// into a nearby regular crossing; a point Newton's method cannot bring
/// onto both surfaces is Indeterminate when it grazes or is a witnessed
/// endpoint, and a stale branch (InvalidInput) otherwise.
[[nodiscard]] Result<BranchPoint> RefinedPoint(const Surface& a, const Surface& b,
                                               const IntersectionBranch& branch, const Point3& x0,
                                               const bool endpoint, BranchPoint p,
                                               const std::string_view where)
{
    // At a cusp the fitted endpoint may have a small nonzero conditioning
    // even though the exact intersection is singular. Do not refine it
    // into a nearby regular crossing and report a derivative of that point.
    if (endpoint && p.System.Conditioning < NearEventSine) {
        p.Status = DerivativeStatus::Indeterminate;
        p.Reason = "a certified grazing endpoint has no established regular continuation";
        return p;
    }
    Refine(a, b, x0, p.System);
    if (OnBoth(p.System, x0, branch.Bound)) {
        std::tie(p.Status, p.Reason) = ClassifyBranch(branch, p.System);
        return p;
    }
    if (std::min(p.System.Conditioning, p.System.ChartConditioning) < NearEventSine) {
        p.Status = DerivativeStatus::Indeterminate;
        p.Reason = "an ill-conditioned crossing Newton's method could not bring onto both surfaces";
        return p;
    }
    if (endpoint) {
        p.Status = DerivativeStatus::Indeterminate;
        p.Reason = "a certified endpoint still lies within its bound, but its tracking "
                   "system could not be refined";
        return p;
    }
    return Fail(ErrorCode::InvalidInput,
                std::string(where) +
                    ": stale branch: its point does not lie on both current surfaces within "
                    "its bound");
}

/// The branch's point at t, refined onto both surfaces when it has a
/// derivative. A point at a node of the result has none: the surfaces are
/// tangent there and the intersection is not a curve but a crossing of
/// two, a candidate event (ADR-0054) that a generic change of either
/// surface resolves into other branches, not a point that moves.
[[nodiscard]] Result<BranchPoint> PointOn(const Surface& a, const Surface& b,
                                          const IntersectionBranch& branch, const double t,
                                          const bool atNode, const std::string_view where)
{
    if (!OnBranch(branch, t)) {
        return Fail(ErrorCode::InvalidInput,
                    std::string(where) + ": the sample's parameter is not on its branch");
    }
    const Point3 x0 = Eval(branch.Curve3d, t);
    const Vec3 direction = Deriv(branch.Curve3d, t, 1);
    const double length = Length(direction);
    if (!(length > 0.0) || !std::isfinite(length)) {
        const bool witnessed = std::isfinite(length) && EndpointWitnesses(a, b, branch, t, x0);
        return PointWithoutTangent(a, b, branch, t, atNode, witnessed, where);
    }
    BranchPoint p;
    p.System.Tangent = direction / length;
    Fill(a, b, Eval(branch.OnA, t), Eval(branch.OnB, t), p.System);
    std::tie(p.Status, p.Reason) = ClassifyBranch(branch, p.System);
    if (atNode && p.Status != DerivativeStatus::Nondifferentiable) {
        p.Status = DerivativeStatus::Nondifferentiable;
        p.Reason = "a point at a node of the result, where three or more branch ends meet: the "
                   "surfaces are tangent there, and a generic change resolves the node into "
                   "other branches rather than moving it";
    }
    if (!HasDerivative(p.Status)) {
        return p;
    }
    return RefinedPoint(a, b, branch, x0, EndpointWitnesses(a, b, branch, t, x0), std::move(p),
                        where);
}

/// The samples' systems, the result's status and its diagnostics.
struct BranchAnalysis {
    std::vector<BranchSystem> Systems;
    Analysis Summary;
};

[[nodiscard]] Result<BranchAnalysis> AnalyzeBranches(const Surface& a, const Surface& b,
                                                     const SurfaceSurfaceIntersection& intersection,
                                                     const std::span<const BranchSample> samples,
                                                     const std::string_view where)
{
    BranchAnalysis an;
    if (!intersection.Overlaps.empty()) {
        an.Summary.Status = DerivativeStatus::Nondifferentiable;
        an.Summary.Reason = "the surfaces coincide over a region: its boundary is not isolated";
        return an;
    }
    const std::vector<BranchEnd> nodes = NodesOf(intersection);
    for (std::size_t k = 0; k < samples.size(); ++k) {
        if (samples[k].Branch >= intersection.Branches.size()) {
            return Fail(ErrorCode::InvalidInput,
                        std::string(where) + ": a sample names a branch the result does not have");
        }
        const IntersectionBranch& branch = intersection.Branches[samples[k].Branch];
        STEREON_TRY(const BranchPoint p,
                    PointOn(a, b, branch, samples[k].Parameter,
                            AtNode(branch, samples[k].Parameter, nodes), where));
        if (Rank(p.Status) > Rank(an.Summary.Status)) {
            an.Summary.Status = p.Status;
            an.Summary.Reason = "sample " + std::to_string(k) + ": " + std::string(p.Reason);
        }
        an.Summary.Residual = std::max(an.Summary.Residual, Length(p.System.Residual));
        an.Summary.Conditioning =
            std::min({an.Summary.Conditioning, p.System.Conditioning, p.System.ChartConditioning});
        an.Systems.push_back(p.System);
    }
    return an;
}

/// Both surfaces' bindings, or NotSupported as a status (nullopt when
/// both are supported).
[[nodiscard]] Result<std::optional<SensitivityResult>>
CheckSurfaces(const Surface& a, const std::span<const SurfaceBinding> bindingsA, const Surface& b,
              const std::span<const SurfaceBinding> bindingsB, const ParameterSet& set,
              const std::string_view where)
{
    if (a.IsEmpty() || b.IsEmpty() || !IsSupported(a) || !IsSupported(b)) {
        STEREON_TRY(SensitivityResult unsupported,
                    SensitivityResult::Without(
                        DerivativeStatus::NotSupported,
                        std::string(where) +
                            ": two surfaces have products only when both are planes, "
                            "cylinders, cones, spheres, tori or ellipsoids"));
        return std::optional<SensitivityResult>(std::move(unsupported));
    }
    STEREON_TRY_VOID(CheckSurfaceBindings(bindingsA, a, set, where));
    STEREON_TRY_VOID(CheckSurfaceBindings(bindingsB, b, set, where));
    return std::optional<SensitivityResult>{};
}

/// S_p p' at uv for the seed.
[[nodiscard]] Vec3 SurfaceVelocity(const Surface& surface,
                                   const std::span<const SurfaceBinding> bindings, const Point2& uv,
                                   const SensitivityContext& sensitivity)
{
    const ParameterSet& set = sensitivity.GetParameters();
    const std::span<const double> seed = sensitivity.GetSeed();
    Vec3 velocity{};
    for (const SurfaceBinding& b : bindings) {
        velocity += seed[b.Parameter.GetIndex()] * set.GetReference(b.Parameter) *
                    SurfacePartial(surface, uv, b);
    }
    return velocity;
}

/// The regime: the result's components, its branches' contacts and the
/// branches sampled.
[[nodiscard]] std::uint64_t BranchSignature(const SurfaceSurfaceIntersection& intersection,
                                            const std::span<const BranchSample> samples)
{
    std::uint64_t hash = 14695981039346656037ull; // FNV-1a
    const auto mix = [&hash](const std::uint64_t value) {
        for (int byte = 0; byte < 8; ++byte) {
            hash = (hash ^ ((value >> (8 * byte)) & 0xFFu)) * 1099511628211ull;
        }
    };
    mix(intersection.Points.size());
    mix(intersection.Branches.size());
    mix(intersection.Overlaps.size());
    for (const IntersectionBranch& branch : intersection.Branches) {
        mix(static_cast<std::uint64_t>(branch.Contact));
    }
    for (const BranchSample& sample : samples) {
        mix(sample.Branch);
    }
    return hash;
}

/// One sample's forward values: F_z z' = (S_Bp - S_Ap, -T . S_Ap) p', and
/// x' = S_Ap p' + S_Au u_A' + S_Av v_A'.
void AppendBranchJvp(const BranchSystem& s, const Vec3& onA, const Vec3& onB,
                     std::vector<double>& values)
{
    const Vec3 r = onB - onA;
    const Row4 z = Solve4(MatrixOf(s), {r.X, r.Y, r.Z, -Dot(s.Tangent, onA)});
    const Vec3 x = onA + z[0] * s.SuA + z[1] * s.SvA;
    values.insert(values.end(), {x.X, x.Y, x.Z, z[0], z[1], z[2], z[3]});
}

/// One sample's share of the reverse product. The pairing of (x_bar,
/// z_bar) with the forward values is x_bar . S_Ap p' + y . r, where
/// F_z^T y = (S_Au . x_bar + z_bar_0, S_Av . x_bar + z_bar_1, z_bar_2,
/// z_bar_3) and r the forward right-hand side; S_Ap p' takes x_bar - y_xyz
/// - y_4 T, S_Bp p' takes y_xyz.
void AccumulateBranch(const Surface& a, const std::span<const SurfaceBinding> bindingsA,
                      const Surface& b, const std::span<const SurfaceBinding> bindingsB,
                      const ParameterSet& set, const BranchSystem& s,
                      const std::span<const double> bar, std::vector<double>& values)
{
    const Vec3 xBar{bar[0], bar[1], bar[2]};
    const Row4 y = Solve4(Transposed(MatrixOf(s)),
                          {Dot(s.SuA, xBar) + bar[3], Dot(s.SvA, xBar) + bar[4], bar[5], bar[6]});
    const Vec3 onB{y[0], y[1], y[2]};
    const Vec3 onA = xBar - onB - y[3] * s.Tangent;
    for (const SurfaceBinding& binding : bindingsA) {
        values[binding.Parameter.GetIndex()] +=
            set.GetReference(binding.Parameter) * Dot(onA, SurfacePartial(a, s.OnA, binding));
    }
    for (const SurfaceBinding& binding : bindingsB) {
        values[binding.Parameter.GetIndex()] +=
            set.GetReference(binding.Parameter) * Dot(onB, SurfacePartial(b, s.OnB, binding));
    }
}

} // namespace

/// The linearisation of a sample read against the whole result: a node's
/// sample is Nondifferentiable (Linearization.cppm).
Result<BranchPointLinearization> Linearize(const Surface& a, const Surface& b,
                                           const IntersectionBranch& branch, const double t)
{
    if (a.IsEmpty() || b.IsEmpty()) {
        return Fail(ErrorCode::InvalidInput, "Linearize: an empty surface");
    }
    STEREON_TRY(const BranchPoint p, PointOn(a, b, branch, t, false, "Linearize"));
    const BranchSystem& s = p.System;
    return BranchPointLinearization{
        s.Position, s.OnA, s.OnB, s.Residual, s.Tangent,
        s.SuA,      s.SvA, s.SuB, s.SvB,      std::min(s.Conditioning, s.ChartConditioning),
        p.Status};
}

/// The linearisation of a sample read against the whole result: a node's
/// sample is Nondifferentiable (Linearization.cppm).
Result<BranchPointLinearization> Linearize(const Surface& a, const Surface& b,
                                           const SurfaceSurfaceIntersection& intersection,
                                           const BranchSample& sample)
{
    if (a.IsEmpty() || b.IsEmpty()) {
        return Fail(ErrorCode::InvalidInput, "Linearize: an empty surface");
    }
    if (sample.Branch >= intersection.Branches.size()) {
        return Fail(ErrorCode::InvalidInput,
                    "Linearize: the sample names a branch the result does not have");
    }
    const IntersectionBranch& branch = intersection.Branches[sample.Branch];
    const std::vector<BranchEnd> nodes = NodesOf(intersection);
    STEREON_TRY(BranchPoint p, PointOn(a, b, branch, sample.Parameter,
                                       AtNode(branch, sample.Parameter, nodes), "Linearize"));
    if (!intersection.Overlaps.empty()) {
        p.Status = DerivativeStatus::Nondifferentiable;
    }
    const BranchSystem& s = p.System;
    return BranchPointLinearization{
        s.Position, s.OnA, s.OnB, s.Residual, s.Tangent,
        s.SuA,      s.SvA, s.SuB, s.SvB,      std::min(s.Conditioning, s.ChartConditioning),
        p.Status};
}

Result<SensitivityResult>
IntersectJvp(const Surface& a, const std::span<const SurfaceBinding> bindingsA, const Surface& b,
             const std::span<const SurfaceBinding> bindingsB,
             const SurfaceSurfaceIntersection& intersection,
             const std::span<const BranchSample> samples, const SensitivityContext& sensitivity)
{
    STEREON_TRY(
        std::optional<SensitivityResult> unsupported,
        CheckSurfaces(a, bindingsA, b, bindingsB, sensitivity.GetParameters(), "IntersectJvp"));
    if (unsupported) {
        return *std::move(unsupported);
    }
    if (sensitivity.GetSeed().size() != sensitivity.GetParameters().GetSize()) {
        return Fail(ErrorCode::InvalidInput, "IntersectJvp: the context has no seed");
    }
    STEREON_TRY(const BranchAnalysis an,
                AnalyzeBranches(a, b, intersection, samples, "IntersectJvp"));
    if (!HasDerivative(an.Summary.Status)) {
        return SensitivityResult::Without(an.Summary.Status, "IntersectJvp: " + an.Summary.Reason);
    }
    std::vector<double> values;
    for (const BranchSystem& s : an.Systems) {
        AppendBranchJvp(s, SurfaceVelocity(a, bindingsA, s.OnA, sensitivity),
                        SurfaceVelocity(b, bindingsB, s.OnB, sensitivity), values);
    }
    return Published(an.Summary, std::move(values), BranchSignature(intersection, samples),
                     "IntersectJvp");
}

Result<SensitivityResult>
IntersectVjp(const Surface& a, const std::span<const SurfaceBinding> bindingsA, const Surface& b,
             const std::span<const SurfaceBinding> bindingsB,
             const SurfaceSurfaceIntersection& intersection,
             const std::span<const BranchSample> samples, const SensitivityContext& sensitivity)
{
    const ParameterSet& set = sensitivity.GetParameters();
    STEREON_TRY(std::optional<SensitivityResult> unsupported,
                CheckSurfaces(a, bindingsA, b, bindingsB, set, "IntersectVjp"));
    if (unsupported) {
        return *std::move(unsupported);
    }
    const std::span<const double> adjoint = sensitivity.GetAdjoint();
    if (adjoint.size() != BranchPointValues * samples.size()) {
        return Fail(ErrorCode::InvalidInput,
                    "IntersectVjp: the adjoint must have seven components per sample");
    }
    STEREON_TRY(const BranchAnalysis an,
                AnalyzeBranches(a, b, intersection, samples, "IntersectVjp"));
    if (!HasDerivative(an.Summary.Status)) {
        return SensitivityResult::Without(an.Summary.Status, "IntersectVjp: " + an.Summary.Reason);
    }
    std::vector<double> values(set.GetSize(), 0.0);
    for (std::size_t k = 0; k < an.Systems.size(); ++k) {
        AccumulateBranch(a, bindingsA, b, bindingsB, set, an.Systems[k],
                         adjoint.subspan(BranchPointValues * k, BranchPointValues), values);
    }
    return Published(an.Summary, std::move(values), BranchSignature(intersection, samples),
                     "IntersectVjp");
}

} // namespace Stereon
