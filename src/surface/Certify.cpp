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
#include <expected>
#include <functional>
#include <limits>
#include <memory>
#include <numbers>
#include <optional>
#include <span>
#include <string>
#include <utility>
#include <vector>

module Stereon.Surface;

import :BSplineSurface;
import :Certify;
import :Cone;
import :Cylinder;
import :Plane;
import :Sphere;
import :Torus;
import :Ellipsoid;

namespace Stereon {

// Instantiated at namespace scope before any function uses them
// (docs/toolchain/gcc16-feature-probe.md).
static_assert(sizeof(Vec3) == 3 * sizeof(double));
static_assert(Scalar<IntervalScalar>);

namespace {

constexpr double Infinity = std::numeric_limits<double>::infinity();
constexpr double TwoPi = 2.0 * std::numbers::pi;

/// [x, x] widened by two units in the last place each way: more than the
/// libm functions' rounding.
[[nodiscard]] Interval Around(const double x)
{
    const double lower = std::nextafter(std::nextafter(x, -Infinity), -Infinity);
    const double upper = std::nextafter(std::nextafter(x, Infinity), Infinity);
    return {lower, upper};
}

/// Whether some point (phase + 2 k) pi, k an integer, lies within x, with
/// pi as an enclosure: the extrema of the trigonometric functions. x is
/// narrower than one period, so a few k suffice.
[[nodiscard]] bool MeetsLattice(const Interval& x, const double phase)
{
    static const Interval pi = Around(std::numbers::pi);
    const double first = std::floor((x.GetLower() / std::numbers::pi - phase) / 2.0) - 1.0;
    const double last = std::ceil((x.GetUpper() / std::numbers::pi - phase) / 2.0) + 1.0;
    for (double k = first; k <= last; k += 1.0) {
        if (Intersects(Interval{phase + 2.0 * k} * pi, x)) {
            return true;
        }
    }
    return false;
}

/// cos over x: the values at the ends, and +-1 where an extremum lies
/// within. A span of a period or more is the whole range.
[[nodiscard]] Interval CosOver(const Interval& x)
{
    if (!(x.GetUpper() - x.GetLower() < TwoPi)) {
        return {-1.0, 1.0};
    }
    Interval r = Hull(Around(std::cos(x.GetLower())), Around(std::cos(x.GetUpper())));
    if (MeetsLattice(x, 0.0)) {
        r = Hull(r, 1.0);
    }
    if (MeetsLattice(x, 1.0)) {
        r = Hull(r, -1.0);
    }
    return Intersection(r, Interval{-1.0, 1.0});
}

/// sin over x, as CosOver with the extrema a quarter turn on.
[[nodiscard]] Interval SinOver(const Interval& x)
{
    if (!(x.GetUpper() - x.GetLower() < TwoPi)) {
        return {-1.0, 1.0};
    }
    Interval r = Hull(Around(std::sin(x.GetLower())), Around(std::sin(x.GetUpper())));
    if (MeetsLattice(x, 0.5)) {
        r = Hull(r, 1.0);
    }
    if (MeetsLattice(x, 1.5)) {
        r = Hull(r, -1.0);
    }
    return Intersection(r, Interval{-1.0, 1.0});
}

/// [x, x] widened by four units in the last place each way: the hyperbolic
/// functions of libm are less tightly specified than sin and cos.
[[nodiscard]] Interval Loosely(const double x)
{
    return Hull(Around(std::nextafter(std::nextafter(x, -Infinity), -Infinity)),
                Around(std::nextafter(std::nextafter(x, Infinity), Infinity)));
}

} // namespace

IntervalScalar::IntervalScalar()
    : Value(0.0)
{}

IntervalScalar::IntervalScalar(const double x)
    : Value(x)
{}

IntervalScalar::IntervalScalar(const Interval& value)
    : Value(value)
{}

bool operator<(const IntervalScalar& a, const IntervalScalar& b)
{
    return a.Value.GetUpper() < b.Value.GetLower();
}

bool operator>(const IntervalScalar& a, const IntervalScalar& b)
{
    return b < a;
}

IntervalScalar operator+(const IntervalScalar& a, const IntervalScalar& b)
{
    return IntervalScalar{a.Value + b.Value};
}

IntervalScalar operator-(const IntervalScalar& a, const IntervalScalar& b)
{
    return IntervalScalar{a.Value - b.Value};
}

IntervalScalar operator-(const IntervalScalar& a)
{
    return IntervalScalar{-a.Value};
}

IntervalScalar operator*(const IntervalScalar& a, const IntervalScalar& b)
{
    return IntervalScalar{a.Value * b.Value};
}

IntervalScalar operator/(const IntervalScalar& a, const IntervalScalar& b)
{
    return IntervalScalar{a.Value / b.Value};
}

IntervalScalar sin(const IntervalScalar& x)
{
    return IntervalScalar{SinOver(x.Value)};
}

IntervalScalar cos(const IntervalScalar& x)
{
    return IntervalScalar{CosOver(x.Value)};
}

/// A radicand with no non-negative value has no root. It gives [0, inf],
/// which bounds nothing, rather than the exact zero, which would pass for a
/// root, or the empty interval, whose upper end -inf would pass any test
/// against a target.
IntervalScalar sqrt(const IntervalScalar& x)
{
    const Interval nonNegative = Intersection(x.Value, Interval{0.0, Infinity});
    return IntervalScalar{nonNegative.IsEmpty() ? Interval{0.0, Infinity} : Sqrt(nonNegative)};
}

/// sinh is increasing: the values at the ends.
IntervalScalar sinh(const IntervalScalar& x)
{
    return IntervalScalar{
        Hull(Loosely(std::sinh(x.Value.GetLower())), Loosely(std::sinh(x.Value.GetUpper())))};
}

/// cosh is even and increasing in |x|: the values at the ends, and 1 where
/// the interval holds 0.
IntervalScalar cosh(const IntervalScalar& x)
{
    Interval r =
        Hull(Loosely(std::cosh(x.Value.GetLower())), Loosely(std::cosh(x.Value.GetUpper())));
    if (Contains(x.Value, 0.0)) {
        r = Hull(r, 1.0);
    }
    return IntervalScalar{Intersection(r, Interval{1.0, Infinity})};
}

namespace {

using IPoint2 = BasicPoint2<IntervalScalar>;
using IVec2 = BasicVec2<IntervalScalar>;
using IPoint3 = BasicPoint3<IntervalScalar>;
using IVec3 = BasicVec3<IntervalScalar>;

// --- The geometry over intervals ----------------------------------------

[[nodiscard]] IPoint2 Wide(const Point2& p)
{
    return {IntervalScalar{p.X}, IntervalScalar{p.Y}};
}
[[nodiscard]] IVec2 Wide(const Vec2& v)
{
    return {IntervalScalar{v.X}, IntervalScalar{v.Y}};
}
[[nodiscard]] IPoint3 Wide(const Point3& p)
{
    return {IntervalScalar{p.X}, IntervalScalar{p.Y}, IntervalScalar{p.Z}};
}
[[nodiscard]] IVec3 Wide(const Vec3& v)
{
    return {IntervalScalar{v.X}, IntervalScalar{v.Y}, IntervalScalar{v.Z}};
}

template <std::size_t D>
[[nodiscard]] BasicLine<IntervalScalar, D> Enclosed(const BasicLine<double, D>& l)
{
    return {Wide(l.Origin), Wide(l.Direction)};
}
template <std::size_t D>
[[nodiscard]] BasicCircle<IntervalScalar, D> Enclosed(const BasicCircle<double, D>& c)
{
    return {Wide(c.Center), IntervalScalar{c.Radius}, Wide(c.XAxis), Wide(c.YAxis)};
}
template <std::size_t D>
[[nodiscard]] BasicEllipse<IntervalScalar, D> Enclosed(const BasicEllipse<double, D>& e)
{
    return {Wide(e.Center), IntervalScalar{e.MajorRadius}, IntervalScalar{e.MinorRadius},
            Wide(e.XAxis), Wide(e.YAxis)};
}
[[nodiscard]] BasicPlane<IntervalScalar> Enclosed(const Plane& p)
{
    return {Wide(p.Origin), Wide(p.XAxis), Wide(p.YAxis)};
}
[[nodiscard]] BasicCylinder<IntervalScalar> Enclosed(const Cylinder& c)
{
    return {Wide(c.Origin), IntervalScalar{c.Radius}, Wide(c.XAxis), Wide(c.YAxis), c.RightHanded};
}
[[nodiscard]] BasicCone<IntervalScalar> Enclosed(const Cone& c)
{
    return {Wide(c.Origin),
            IntervalScalar{c.Radius},
            IntervalScalar{c.SemiAngle},
            Wide(c.XAxis),
            Wide(c.YAxis),
            c.RightHanded};
}
[[nodiscard]] BasicSphere<IntervalScalar> Enclosed(const Sphere& s)
{
    return {Wide(s.Center), IntervalScalar{s.Radius}, Wide(s.XAxis), Wide(s.YAxis), s.RightHanded};
}
[[nodiscard]] BasicEllipsoid<IntervalScalar> Enclosed(const Ellipsoid& e)
{
    return {Wide(e.Center), IntervalScalar{e.A}, IntervalScalar{e.B}, IntervalScalar{e.C},
            Wide(e.XAxis),  Wide(e.YAxis),       e.RightHanded};
}
[[nodiscard]] BasicTorus<IntervalScalar> Enclosed(const Torus& t)
{
    return {Wide(t.Center),
            IntervalScalar{t.MajorRadius},
            IntervalScalar{t.MinorRadius},
            Wide(t.XAxis),
            Wide(t.YAxis),
            t.RightHanded};
}
[[nodiscard]] BasicParabola<IntervalScalar, 3> Enclosed(const Parabola& p)
{
    return {Wide(p.Vertex), IntervalScalar{p.FocalLength}, Wide(p.XAxis), Wide(p.YAxis)};
}
[[nodiscard]] BasicHyperbola<IntervalScalar, 3> Enclosed(const Hyperbola& h)
{
    return {Wide(h.Center), IntervalScalar{h.MajorRadius}, IntervalScalar{h.MinorRadius},
            Wide(h.XAxis), Wide(h.YAxis)};
}
template <std::size_t D>
[[nodiscard]] BasicBSplineCurve<IntervalScalar, D> Enclosed(const BasicBSplineCurve<double, D>& c)
{
    BasicBSplineCurve<IntervalScalar, D> wide;
    wide.Degree = c.Degree;
    wide.Knots = c.Knots;
    wide.Poles.reserve(c.Poles.size());
    for (const auto& pole : c.Poles) {
        wide.Poles.push_back(Wide(pole));
    }
    wide.Weights.assign(c.Weights.begin(), c.Weights.end());
    return wide;
}

// --- Traces: what the enclosure needs of each operand -----------------

/// The highest derivative the certificate takes: the Taylor form is of the
/// third order with its remainder from the fourth derivative.
constexpr int TaylorOrder = 4;

/// A curve's position vector and derivatives, [n] the n-th, enclosed at a
/// parameter or over a span.
template <std::size_t D>
using CurveJet = std::array<BasicVecN<IntervalScalar, D>, TaylorOrder + 1>;

/// A curve's jets for a span: at its midpoint, to the order TaylorOrder - 1,
/// and over it, to TaylorOrder.
template <std::size_t D>
struct SpanJets {
    CurveJet<D> AtMidpoint;
    CurveJet<D> Over;
};

/// A curve in D dimensions: its jets for a span, and the parameters where it
/// may be less smooth than they need (a B-spline's knots; none for the
/// closed forms). The jets are evaluated together, since each order over
/// the span is narrowed by the one above it and the midpoint's.
template <std::size_t D>
struct Trace {
    std::function<SpanJets<D>(const Interval&)> Jets;
    std::vector<double> Breaks;
};

/// The 3D curve and the pcurve.
using CurveTrace = Trace<3>;
using PcurveTrace = Trace<2>;

/// The surface's point and partial derivatives at enclosed parameters:
/// Partial[du][dv] for 1 <= du + dv <= the order asked for, at most
/// TaylorOrder, the rest zero.
struct SurfaceJet {
    IPoint3 Point;
    std::array<std::array<IVec3, TaylorOrder + 1>, TaylorOrder + 1> Partial;
};

/// The surface: its jet at enclosed parameters, to an order. HasTaylor is
/// false for a surface that may be less smooth than the Taylor form needs
/// along the pcurve, a B-spline across its knot lines. SmoothOver then tells
/// the parameter boxes the surface is smooth over, where its jet can be
/// asked to any order (ADR-0066); elsewhere only to the first.
struct SurfaceTrace {
    std::function<SurfaceJet(const IPoint2&, int)> Jet;
    bool HasTaylor = true;
    std::function<bool(const IPoint2&)> SmoothOver = {};
};

/// The jet of a closed form at x, a parameter or a span, to the order `top`.
template <std::size_t D, typename G>
[[nodiscard]] CurveJet<D> ClosedFormJet(const G& g, const IntervalScalar& x, const int top)
{
    CurveJet<D> jet{};
    jet[0] = ToVec(Eval(g, x));
    for (int n = 1; n <= top; ++n) {
        jet[static_cast<std::size_t>(n)] = Deriv(g, x, n);
    }
    return jet;
}

/// A circle's and an ellipse's jets from one enclosure of cos x and sin x:
/// their derivatives turn the radii by quarter turns, as Deriv computes
/// them, and each evaluated on its own would enclose the same cos and sin
/// again.
template <std::size_t D>
[[nodiscard]] CurveJet<D> ClosedFormJet(const BasicCircle<IntervalScalar, D>& g,
                                        const IntervalScalar& x, const int top)
{
    const IntervalScalar c = cos(x);
    const IntervalScalar s = sin(x);
    CurveJet<D> jet{};
    for (int n = 0; n <= top; ++n) {
        const BasicCosSin<IntervalScalar> turned = QuarterTurned(c, s, n);
        jet[static_cast<std::size_t>(n)] = g.Radius * (turned.Cos * g.XAxis + turned.Sin * g.YAxis);
    }
    jet[0] = jet[0] + ToVec(g.Center);
    return jet;
}

template <std::size_t D>
[[nodiscard]] CurveJet<D> ClosedFormJet(const BasicEllipse<IntervalScalar, D>& g,
                                        const IntervalScalar& x, const int top)
{
    const IntervalScalar c = cos(x);
    const IntervalScalar s = sin(x);
    CurveJet<D> jet{};
    for (int n = 0; n <= top; ++n) {
        const BasicCosSin<IntervalScalar> turned = QuarterTurned(c, s, n);
        jet[static_cast<std::size_t>(n)] =
            (g.MajorRadius * turned.Cos) * g.XAxis + (g.MinorRadius * turned.Sin) * g.YAxis;
    }
    jet[0] = jet[0] + ToVec(g.Center);
    return jet;
}

template <std::size_t D, typename G>
[[nodiscard]] Trace<D> ClosedFormTrace(const G& g)
{
    return {[g](const Interval& span) {
                const double m = 0.5 * (span.GetLower() + span.GetUpper());
                return SpanJets<D>{ClosedFormJet<D>(g, IntervalScalar{m}, TaylorOrder - 1),
                                   ClosedFormJet<D>(g, IntervalScalar{span}, TaylorOrder)};
            },
            {}};
}

template <typename G>
[[nodiscard]] SurfaceTrace SurfaceOf(const G& g)
{
    return {[g](const IPoint2& uv, const int top) {
        SurfaceJet jet{Eval(g, uv), {}};
        for (int du = 0; du <= top; ++du) {
            for (int dv = du == 0 ? 1 : 0; du + dv <= top; ++dv) {
                jet.Partial[static_cast<std::size_t>(du)][static_cast<std::size_t>(dv)] =
                    Deriv(g, uv, du, dv);
            }
        }
        return jet;
    }};
}

/// A cylinder's jet from one enclosure of cos u and sin u: its u-partials
/// are the radius turned by quarter turns, as Deriv computes them, and the
/// axis its only other partial; each partial evaluated on its own would
/// enclose the same cos and sin again.
[[nodiscard]] SurfaceTrace SurfaceOf(const BasicCylinder<IntervalScalar>& g)
{
    return {[g](const IPoint2& uv, const int top) {
        const IntervalScalar c = cos(uv.X);
        const IntervalScalar s = sin(uv.X);
        const IVec3 axis = Axis(g);
        const auto radial = [&](const int n) {
            const BasicCosSin<IntervalScalar> turned = QuarterTurned(c, s, n);
            return g.Radius * (turned.Cos * g.XAxis + turned.Sin * g.YAxis);
        };
        SurfaceJet jet{g.Origin + radial(0) + uv.Y * axis, {}};
        for (std::size_t du = 1; du <= static_cast<std::size_t>(top); ++du) {
            jet.Partial[du][0] = radial(static_cast<int>(du));
        }
        jet.Partial[0][1] = axis;
        return jet;
    }};
}

/// A cone's jet from one enclosure each of cos u, sin u, sin a, cos a and
/// its axis, where Eval and Deriv evaluated partial by partial enclose
/// them again for every partial (issue #155: the generic jet dominated the
/// certificates of traced cylinder-cone branches). The expressions and
/// their order are Eval's and Deriv's, so every enclosure is the same: the
/// u-partials turn the radial direction (RadialDirection), the cone is
/// linear in v, and every partial of order 2 or more in v is zero.
[[nodiscard]] SurfaceTrace SurfaceOf(const BasicCone<IntervalScalar>& g)
{
    return {[g](const IPoint2& uv, const int top) {
        const IntervalScalar cu = Cos(uv.X);
        const IntervalScalar su = Sin(uv.X);
        const IntervalScalar sa = Sin(g.SemiAngle);
        const IntervalScalar ca = Cos(g.SemiAngle);
        const IVec3 axis = Axis(g);
        const auto radial = [&](const int n) {
            const BasicCosSin<IntervalScalar> turned = QuarterTurned(cu, su, n);
            return turned.Cos * g.XAxis + turned.Sin * g.YAxis;
        };
        const IntervalScalar radius = g.Radius + uv.Y * sa;
        SurfaceJet jet{g.Origin + radius * radial(0) + (uv.Y * ca) * axis, {}};
        for (int du = 0; du <= top; ++du) {
            const IVec3 turned = radial(du);
            const auto u = static_cast<std::size_t>(du);
            if (du != 0) {
                jet.Partial[u][0] = (g.Radius + uv.Y * sa) * turned;
            }
            if (du + 1 <= top) {
                jet.Partial[u][1] = du != 0 ? sa * turned : sa * turned + ca * axis;
            }
        }
        return jet;
    }};
}

/// A sphere's mixed partials reuse the four quarter turns of its longitude
/// and latitude enclosures. This is the same expression as Sphere::Eval and
/// Sphere::Deriv, including the separate position expression and the
/// handedness of its axis. Each trigonometric enclosure is computed once
/// per jet, not once per mixed partial. The enclosure order and Taylor
/// certificate are unchanged.
[[nodiscard]] SurfaceTrace SurfaceOf(const BasicSphere<IntervalScalar>& g)
{
    return {[g](const IPoint2& uv, const int top) {
        const IntervalScalar cu = Cos(uv.X);
        const IntervalScalar su = Sin(uv.X);
        const IntervalScalar cv = Cos(uv.Y);
        const IntervalScalar sv = Sin(uv.Y);
        const IVec3 axis = Axis(g);
        std::array<IVec3, 4> radial{};
        std::array<BasicCosSin<IntervalScalar>, 4> latitude{};
        for (std::size_t k = 0; k < radial.size(); ++k) {
            const auto n = static_cast<int>(k);
            const BasicCosSin<IntervalScalar> longitude = QuarterTurned(cu, su, n);
            radial[k] = longitude.Cos * g.XAxis + longitude.Sin * g.YAxis;
            latitude[k] = QuarterTurned(cv, sv, n);
        }
        SurfaceJet jet{g.Center + g.Radius * (cv * radial[0] + sv * axis), {}};
        for (int dv = 0; dv <= top; ++dv) {
            const auto& v = latitude[static_cast<std::size_t>(dv % 4)];
            const IntervalScalar around = g.Radius * v.Cos;
            if (dv != 0) {
                jet.Partial[0][static_cast<std::size_t>(dv)] =
                    around * radial[0] + (g.Radius * v.Sin) * axis;
            }
            for (int du = 1; du + dv <= top; ++du) {
                jet.Partial[static_cast<std::size_t>(du)][static_cast<std::size_t>(dv)] =
                    around * radial[static_cast<std::size_t>(du % 4)];
            }
        }
        return jet;
    }};
}

// --- B-splines over spans ------------------------------------------------

/// t - m for every t in the span, rounded outward: the differences of the
/// ends need not be exact when the span holds 0.
[[nodiscard]] Interval OffsetOver(const Interval& span, const double m)
{
    return {(Interval{span.GetLower()} - Interval{m}).GetLower(),
            (Interval{span.GetUpper()} - Interval{m}).GetUpper()};
}

/// The derivative curve of a non-rational B-spline (The NURBS Book, eq.
/// 3.8): degree p - 1 on the knots less their first and last, with poles
/// p (P_{i+1} - P_i) / (u_{i+p+1} - u_{i+1}), outward-rounded. Nothing for
/// a knot difference that is not positive, which the first derivative of a
/// continuous spline never has. With `allowEmpty`, for the orders above it, a
/// basis function whose support is exactly empty takes the pole zero instead:
/// it is active in no knot span, and every use of those orders is within one.
template <std::size_t D>
[[nodiscard]] std::optional<BasicBSplineCurve<IntervalScalar, D>>
DerivativeCurve(const BasicBSplineCurve<IntervalScalar, D>& c, const bool allowEmpty)
{
    const auto p = static_cast<std::size_t>(c.Degree);
    if (p == 0 || c.Poles.size() < 2) {
        return std::nullopt;
    }
    BasicBSplineCurve<IntervalScalar, D> d;
    d.Degree = c.Degree - 1;
    d.Knots.assign(c.Knots.begin() + 1, c.Knots.end() - 1);
    d.Poles.reserve(c.Poles.size() - 1);
    const IntervalScalar degree{static_cast<double>(p)};
    for (std::size_t i = 0; i + 1 < c.Poles.size(); ++i) {
        if (allowEmpty && c.Knots[i + p + 1] == c.Knots[i + 1]) {
            d.Poles.emplace_back();
            continue;
        }
        const Interval step = Interval{c.Knots[i + p + 1]} - Interval{c.Knots[i + 1]};
        if (!(step.GetLower() > 0.0)) {
            return std::nullopt;
        }
        const auto difference = ToVec(c.Poles[i + 1]) - ToVec(c.Poles[i]);
        d.Poles.push_back(ToPoint(difference * (degree / IntervalScalar{step})));
    }
    return d;
}

/// The largest magnitude of a pole coordinate, for the rounding margin.
template <std::size_t D>
[[nodiscard]] double PoleMagnitude(const BasicBSplineCurve<IntervalScalar, D>& c)
{
    double magnitude = 0.0;
    for (const auto& pole : c.Poles) {
        for (std::size_t i = 0; i < D; ++i) {
            magnitude = std::max({magnitude, std::abs(pole[i].Value.GetLower()),
                                  std::abs(pole[i].Value.GetUpper())});
        }
    }
    return magnitude;
}

/// The hull of the poles active over the span: every point of the curve
/// over it lies within (the convex hull property, per knot span).
template <std::size_t D>
[[nodiscard]] BasicPointN<IntervalScalar, D> HullOver(const BasicBSplineCurve<IntervalScalar, D>& c,
                                                      const Interval& span)
{
    const Interval domain = Domain(c);
    const double lower = std::clamp(span.GetLower(), domain.GetLower(), domain.GetUpper());
    const double upper = std::clamp(span.GetUpper(), domain.GetLower(), domain.GetUpper());
    const std::size_t first = FindSpan(c.Knots, c.Degree, c.Poles.size(), lower);
    const std::size_t last = FindSpan(c.Knots, c.Degree, c.Poles.size(), upper);
    const auto p = static_cast<std::size_t>(c.Degree);
    BasicPointN<IntervalScalar, D> hull = c.Poles[first - p];
    for (std::size_t i = first - p; i <= last; ++i) {
        for (std::size_t k = 0; k < D; ++k) {
            hull[k] = IntervalScalar{Hull(hull[k].Value, c.Poles[i][k].Value)};
        }
    }
    return hull;
}

/// Eval's basis functions are rounded doubles, not enclosures: the point is
/// widened by the margin BSplineCurve's PoleBoxMargin derives,
/// 8 (p + 1)^2 units of 2^-53 of the largest pole coordinate.
template <std::size_t D>
[[nodiscard]] BasicPointN<IntervalScalar, D>
EnclosedPoint(const BasicBSplineCurve<IntervalScalar, D>& c, const double magnitude, const double t)
{
    const auto terms = static_cast<double>(c.Degree + 1);
    const double margin = 8.0 * terms * terms * 0x1p-53 * magnitude;
    BasicPointN<IntervalScalar, D> point = Eval(c, t);
    for (std::size_t k = 0; k < D; ++k) {
        point[k] = IntervalScalar{Inflated(point[k].Value, margin)};
    }
    return point;
}

//// A non-rational B-spline with its derivative curves up to TaylorOrder, all
/// over intervals, and what it encloses over a parameter span. The hull of
/// the poles active over a span holds for any span but is as wide as the
/// knot spans it covers; within one knot span the spline is a polynomial, so
/// a mean-value form from the next derivative, p(m) + p'(span) (t - m),
/// narrows with the span. Both are enclosures, so their meet is one.
template <std::size_t D>
struct SplineEnclosure {
    /// Derivs[n], the n-th derivative curve, Derivs[0] the spline itself;
    /// none beyond the degree, where the derivative is zero within a knot
    /// span.
    std::vector<BasicBSplineCurve<IntervalScalar, D>> Derivs;
    /// The largest magnitude of each derivative curve's poles.
    std::vector<double> Magnitudes;

    /// True when the span lies within one knot span of the spline.
    [[nodiscard]] bool WithinOneSpan(const Interval& span) const
    {
        const BasicBSplineCurve<IntervalScalar, D>& c = Derivs.front();
        const Interval domain = Domain(c);
        const double lower = std::clamp(span.GetLower(), domain.GetLower(), domain.GetUpper());
        const double upper = std::clamp(span.GetUpper(), domain.GetLower(), domain.GetUpper());
        return FindSpan(c.Knots, c.Degree, c.Poles.size(), lower) ==
               FindSpan(c.Knots, c.Degree, c.Poles.size(), upper);
    }

    /// The n-th derivative at t; zero beyond the degree.
    [[nodiscard]] BasicVecN<IntervalScalar, D> At(const double t, const std::size_t n) const
    {
        if (n >= Derivs.size()) {
            return {};
        }
        // Of degree 0, the derivative is its active pole, exactly; Eval
        // takes degree 1 and above.
        return Derivs[n].Degree == 0 ? ToVec(HullOver(Derivs[n], Interval{t}))
                                     : ToVec(EnclosedPoint(Derivs[n], Magnitudes[n], t));
    }

    /// The jet at t, to the order TaylorOrder - 1.
    [[nodiscard]] CurveJet<D> JetAt(const double t) const
    {
        CurveJet<D> jet{};
        for (std::size_t n = 0; n < static_cast<std::size_t>(TaylorOrder); ++n) {
            jet[n] = At(t, n);
        }
        return jet;
    }

    /// The jets for the span: at its midpoint m, and over it from the top
    /// order down, each order the hull of its active poles, met within one
    /// knot span with the mean-value form from m and the order above.
    [[nodiscard]] SpanJets<D> Jets(const Interval& span) const
    {
        const double m = 0.5 * (span.GetLower() + span.GetUpper());
        SpanJets<D> jets{JetAt(m), {}};
        const std::size_t top = std::min(Derivs.size() - 1, static_cast<std::size_t>(TaylorOrder));
        const bool within = WithinOneSpan(span);
        const IntervalScalar offset{OffsetOver(span, m)};
        for (std::size_t n = top + 1; n-- > 0;) {
            jets.Over[n] = ToVec(HullOver(Derivs[n], span));
            if (within && n < top) {
                // n < top <= TaylorOrder, an order the midpoint's jet has.
                jets.Over[n] = Meet(jets.Over[n], jets.AtMidpoint[n] + jets.Over[n + 1] * offset);
            }
        }
        return jets;
    }

    /// The distinct knots: where the spline may be less smooth.
    [[nodiscard]] std::vector<double> Breaks() const
    {
        const auto& knots = Derivs.front().Knots;
        std::vector<double> breaks(knots.begin(), knots.end());
        breaks.erase(std::ranges::unique(breaks).begin(), breaks.end());
        return breaks;
    }

    /// The componentwise meet of two enclosures of the same vector; the
    /// first when they do not meet, which two rigorous enclosures never do.
    [[nodiscard]] static BasicVecN<IntervalScalar, D> Meet(BasicVecN<IntervalScalar, D> a,
                                                           const BasicVecN<IntervalScalar, D>& b)
    {
        for (std::size_t k = 0; k < D; ++k) {
            const Interval met = Intersection(a[k].Value, b[k].Value);
            if (!met.IsEmpty()) {
                a[k] = IntervalScalar{met};
            }
        }
        return a;
    }
};

/// The enclosure of a B-spline whose poles are already enclosures, read as
/// a polynomial spline (its weights, if any, ignored), and its derivative
/// curves. Nothing below degree 1, or when a derivative curve up to
/// min(degree, TaylorOrder) cannot be formed: SplineEnclosure reads an
/// absent order as zero, which is true only above the degree. `allowEmpty`
/// as DerivativeCurve's, from the second order on.
template <std::size_t D>
[[nodiscard]] std::optional<SplineEnclosure<D>>
PolynomialEnclosureOf(BasicBSplineCurve<IntervalScalar, D> wide, const bool allowEmpty)
{
    const auto needed = static_cast<std::size_t>(std::min(wide.Degree, TaylorOrder)) + 1;
    SplineEnclosure<D> e;
    e.Derivs.push_back(std::move(wide));
    while (e.Derivs.size() <= static_cast<std::size_t>(TaylorOrder)) {
        std::optional<BasicBSplineCurve<IntervalScalar, D>> next =
            DerivativeCurve(e.Derivs.back(), allowEmpty && e.Derivs.size() > 1);
        if (!next) {
            break;
        }
        e.Derivs.push_back(std::move(*next));
    }
    if (e.Derivs.size() < std::max(needed, std::size_t{2})) {
        return std::nullopt;
    }
    for (const BasicBSplineCurve<IntervalScalar, D>& c : e.Derivs) {
        e.Magnitudes.push_back(PoleMagnitude(c));
    }
    return e;
}

/// The enclosure of a non-rational B-spline and its derivative curves.
template <std::size_t D>
[[nodiscard]] std::optional<SplineEnclosure<D>>
SplineEnclosureOf(const BasicBSplineCurve<double, D>& spline)
{
    if (IsRational(spline)) {
        return std::nullopt;
    }
    return PolynomialEnclosureOf(Enclosed(spline), true);
}

/// C(k, i) for k <= TaylorOrder: the Leibniz rule's coefficients, exact.
constexpr std::array<std::array<double, TaylorOrder + 1>, TaylorOrder + 1> Binomial{
    {{1.0}, {1.0, 1.0}, {1.0, 2.0, 1.0}, {1.0, 3.0, 3.0, 1.0}, {1.0, 4.0, 6.0, 4.0, 1.0}}};

/// The derivatives C^(k), 0 <= k <= top, of a rational curve C = A / w
/// from enclosures of the derivatives of its numerator A and denominator w
/// (the denominator in the first coordinate of `w`) and an enclosure `w0`
/// of w itself, proved positive by the caller. Leibniz's rule on A = w C
/// gives A^(k) = sum_i C(k, i) w^(i) C^(k - i), so
/// C^(k) = (A^(k) - sum_{i >= 1} C(k, i) w^(i) C^(k - i)) / w
/// (The NURBS Book, eq. 4.8). Interval arithmetic is inclusion isotone:
/// evaluated on enclosures of A^(k)(t) and w^(k)(t) it encloses C^(k)(t).
template <std::size_t D>
[[nodiscard]] CurveJet<D> QuotientJet(const CurveJet<D>& a, const CurveJet<2>& w,
                                      const Interval& w0, const std::size_t top)
{
    const IntervalScalar denominator{w0};
    CurveJet<D> c{};
    for (std::size_t k = 0; k <= top; ++k) {
        BasicVecN<IntervalScalar, D> sum = a[k];
        for (std::size_t i = 1; i <= k; ++i) {
            sum = sum - (IntervalScalar{Binomial[k][i]} * w[i].X) * c[k - i];
        }
        c[k] = sum / denominator;
    }
    return c;
}

/// A rational B-spline C(t) = sum N_i w_i P_i / sum N_i w_i with every
/// weight finite and positive, enclosed as the quotient of two polynomial
/// splines (The NURBS Book, sec. 4.2): the numerator A, of poles w_i P_i
/// enclosed, and the denominator w, of poles w_i, carried as the first
/// coordinate of a plane spline of poles (w_i, 0) so that it shares
/// SplineEnclosure's derivative curves, hulls and mean-value forms. Each
/// order of C over a span is the quotient (QuotientJet) of theirs, met with
/// two further enclosures: the rational convex hull property (positive
/// weights keep C(t) within the hull of the poles active at t), and within
/// one knot span, where C is smooth because w > 0, the mean-value form
/// C^(n)(m) + C^(n+1)(span) (t - m).
template <std::size_t D>
struct RationalEnclosure {
    SplineEnclosure<D> Numerator;
    SplineEnclosure<2> Denominator;
    /// The poles P_i themselves, for the convex hull.
    BasicBSplineCurve<IntervalScalar, D> Points;
    /// [min w_i, max w_i]: w(t) lies within, its basis functions being
    /// non-negative and summing to 1 on the domain; the lower end is
    /// positive, so every quotient is bounded.
    Interval WeightRange;

    /// The denominator's value from its jet, met with WeightRange; the
    /// range alone if they do not meet, which enclosures never do.
    [[nodiscard]] Interval WeightFrom(const CurveJet<2>& w) const
    {
        const Interval met = Intersection(w[0].X.Value, WeightRange);
        return met.IsEmpty() ? WeightRange : met;
    }

    /// The jets for the span: at its midpoint, to the order TaylorOrder - 1,
    /// and over it, to TaylorOrder, each the quotient of the numerator's and
    /// the denominator's, then narrowed from the top order down.
    [[nodiscard]] SpanJets<D> Jets(const Interval& span) const
    {
        const double m = 0.5 * (span.GetLower() + span.GetUpper());
        const SpanJets<D> a = Numerator.Jets(span);
        const SpanJets<2> w = Denominator.Jets(span);
        constexpr auto order = static_cast<std::size_t>(TaylorOrder);
        SpanJets<D> jets{
            QuotientJet<D>(a.AtMidpoint, w.AtMidpoint, WeightFrom(w.AtMidpoint), order - 1),
            QuotientJet<D>(a.Over, w.Over, WeightFrom(w.Over), order)};
        if (Numerator.WithinOneSpan(span)) {
            const IntervalScalar offset{OffsetOver(span, m)};
            for (std::size_t n = order; n-- > 0;) {
                jets.Over[n] = SplineEnclosure<D>::Meet(
                    jets.Over[n], jets.AtMidpoint[n] + jets.Over[n + 1] * offset);
            }
        }
        jets.Over[0] = SplineEnclosure<D>::Meet(jets.Over[0], ToVec(HullOver(Points, span)));
        return jets;
    }
};

/// The enclosure of a rational B-spline; nothing when a weight is not
/// finite and positive (a denominator that may vanish has no bounded
/// quotient: fail closed), when the weights do not match the poles, or
/// when either polynomial spline lacks a derivative curve up to
/// min(degree, TaylorOrder).
template <std::size_t D>
[[nodiscard]] std::optional<RationalEnclosure<D>>
RationalEnclosureOf(const BasicBSplineCurve<double, D>& spline)
{
    if (spline.Weights.size() != spline.Poles.size()) {
        return std::nullopt;
    }
    BasicBSplineCurve<IntervalScalar, D> numerator;
    BasicBSplineCurve<IntervalScalar, 2> denominator;
    numerator.Degree = denominator.Degree = spline.Degree;
    numerator.Knots = denominator.Knots = spline.Knots;
    double least = Infinity;
    double most = 0.0;
    for (std::size_t i = 0; i < spline.Poles.size(); ++i) {
        const double w = spline.Weights[i];
        if (!(std::isfinite(w) && w > 0.0)) {
            return std::nullopt;
        }
        const IntervalScalar weight{w};
        numerator.Poles.push_back(ToPoint(weight * ToVec(Wide(spline.Poles[i]))));
        denominator.Poles.push_back(IPoint2{weight, IntervalScalar{}});
        least = std::min(least, w);
        most = std::max(most, w);
    }
    std::optional<SplineEnclosure<D>> a = PolynomialEnclosureOf(std::move(numerator), false);
    std::optional<SplineEnclosure<2>> b = PolynomialEnclosureOf(std::move(denominator), false);
    // A derivative curve that cannot be formed (a knot of multiplicity
    // above the degree it needs) must not stand for zero in the quotient.
    const auto needed = static_cast<std::size_t>(std::min(spline.Degree, TaylorOrder)) + 1;
    if (!a || !b || a->Derivs.size() < needed || b->Derivs.size() < needed) {
        return std::nullopt;
    }
    return RationalEnclosure<D>{std::move(*a), std::move(*b), Enclosed(spline),
                                Interval{least, most}};
}

/// The trace of a rational B-spline, cut at its knots as the polynomial
/// one is; nothing when RationalEnclosureOf refuses it.
template <std::size_t D>
[[nodiscard]] std::optional<Trace<D>> RationalTrace(const BasicBSplineCurve<double, D>& spline)
{
    std::optional<RationalEnclosure<D>> e = RationalEnclosureOf(spline);
    if (!e) {
        return std::nullopt;
    }
    std::vector<double> breaks = e->Numerator.Breaks();
    auto c = std::make_shared<const RationalEnclosure<D>>(std::move(*e));
    return Trace<D>{[c = std::move(c)](const Interval& span) { return c->Jets(span); },
                    std::move(breaks)};
}

/// The trace of an enclosure already made.
template <std::size_t D>
[[nodiscard]] Trace<D> SplineTrace(std::shared_ptr<const SplineEnclosure<D>> c)
{
    std::vector<double> breaks = c->Breaks();
    return Trace<D>{[c = std::move(c)](const Interval& span) { return c->Jets(span); },
                    std::move(breaks)};
}

/// The trace of a B-spline curve: the polynomial enclosure, or for a
/// rational one the quotient enclosure (RationalTrace).
template <std::size_t D>
[[nodiscard]] std::optional<Trace<D>> SplineTrace(const BasicBSplineCurve<double, D>& spline)
{
    if (IsRational(spline)) {
        return RationalTrace(spline);
    }
    std::optional<SplineEnclosure<D>> e = SplineEnclosureOf(spline);
    if (!e) {
        return std::nullopt;
    }
    return SplineTrace<D>(std::make_shared<const SplineEnclosure<D>>(std::move(*e)));
}

// --- B-spline surfaces over parameter boxes ---------------------------------

/// A homogeneous value (w P, w), enclosed.
using Homogeneous4 = std::array<Interval, 4>;

/// A tensor-product B-spline of enclosed homogeneous poles: a surface or one
/// of its partial derivatives, Poles[i * CountV + j], i along u.
struct TensorSpline {
    int DegreeU = 0;
    int DegreeV = 0;
    std::vector<double> KnotsU;
    std::vector<double> KnotsV;
    std::size_t CountU = 0;
    std::size_t CountV = 0;
    std::vector<Homogeneous4> Poles;
};

[[nodiscard]] TensorSpline HomogeneousOf(const BSplineSurface& s)
{
    TensorSpline t{s.DegreeU, s.DegreeV, s.KnotsU, s.KnotsV, PoleCountU(s), PoleCountV(s), {}};
    t.Poles.reserve(s.Poles.size());
    for (std::size_t i = 0; i < s.Poles.size(); ++i) {
        const Interval w{s.Weights.empty() ? 1.0 : s.Weights[i]};
        const Point3& p = s.Poles[i];
        t.Poles.push_back({w * Interval{p.X}, w * Interval{p.Y}, w * Interval{p.Z}, w});
    }
    return t;
}

/// A zero multiplier represents a derivative basis function with empty support.
[[nodiscard]] std::optional<Interval> PartialScale(const double low, const double high,
                                                   const Interval& degree, const bool allowEmpty)
{
    if (allowEmpty && low == high) {
        return Interval{0.0};
    }
    const Interval step = Interval{high} - Interval{low};
    if (!(step.GetLower() > 0.0)) {
        return std::nullopt;
    }
    return degree / step;
}

/// The derivative along one direction, as DerivativeCurve along each line:
/// degree one lower, poles d (P_{i+1} - P_i) / (u_{i+d+1} - u_{i+1}).
/// Nothing at degree 0 or for a knot difference not proved positive. For
/// second partials, coefficients whose basis support is exactly empty are
/// immaterial: these partials bound variation only within a knot span.
[[nodiscard]] std::optional<TensorSpline> PartialOf(const TensorSpline& s, const bool alongU,
                                                    const bool allowEmpty = false)
{
    const auto d = static_cast<std::size_t>(alongU ? s.DegreeU : s.DegreeV);
    const std::vector<double>& knots = alongU ? s.KnotsU : s.KnotsV;
    if (d == 0) {
        return std::nullopt;
    }
    TensorSpline t = s;
    (alongU ? t.DegreeU : t.DegreeV) -= 1;
    (alongU ? t.CountU : t.CountV) -= 1;
    (alongU ? t.KnotsU : t.KnotsV).assign(knots.begin() + 1, knots.end() - 1);
    t.Poles.clear();
    const Interval degree{static_cast<double>(d)};
    for (std::size_t i = 0; i < t.CountU; ++i) {
        for (std::size_t j = 0; j < t.CountV; ++j) {
            const std::size_t k = alongU ? i : j;
            const auto scale = PartialScale(knots[k + 1], knots[k + d + 1], degree, allowEmpty);
            if (!scale) {
                return std::nullopt;
            }
            if (*scale == Interval{0.0}) {
                t.Poles.push_back({Interval{0.0}, Interval{0.0}, Interval{0.0}, Interval{0.0}});
                continue;
            }
            const Homogeneous4& low = s.Poles[i * s.CountV + j];
            const Homogeneous4& high =
                s.Poles[(alongU ? i + 1 : i) * s.CountV + (alongU ? j : j + 1)];
            Homogeneous4 pole;
            for (std::size_t c = 0; c < pole.size(); ++c) {
                pole[c] = (high[c] - low[c]) * *scale;
            }
            t.Poles.push_back(pole);
        }
    }
    return t;
}

[[nodiscard]] std::size_t SpanIn(const std::vector<double>& knots, const int degree,
                                 const std::size_t count, const double t)
{
    const auto p = static_cast<std::size_t>(degree);
    return FindSpan(knots, degree, count, std::clamp(t, knots[p], knots[count]));
}

/// The first and last active span over the box, per direction.
struct ActiveSpans {
    std::size_t U0;
    std::size_t U1;
    std::size_t V0;
    std::size_t V1;
};

[[nodiscard]] ActiveSpans SpansOver(const TensorSpline& s, const Interval& u, const Interval& v)
{
    return {SpanIn(s.KnotsU, s.DegreeU, s.CountU, u.GetLower()),
            SpanIn(s.KnotsU, s.DegreeU, s.CountU, u.GetUpper()),
            SpanIn(s.KnotsV, s.DegreeV, s.CountV, v.GetLower()),
            SpanIn(s.KnotsV, s.DegreeV, s.CountV, v.GetUpper())};
}

/// The hull of the poles active over the box: the convex hull property,
/// per knot span, so it also holds across knot lines.
[[nodiscard]] Homogeneous4 PoleHull(const TensorSpline& s, const ActiveSpans& spans)
{
    Homogeneous4 hull;
    for (std::size_t i = spans.U0 - static_cast<std::size_t>(s.DegreeU); i <= spans.U1; ++i) {
        for (std::size_t j = spans.V0 - static_cast<std::size_t>(s.DegreeV); j <= spans.V1; ++j) {
            const Homogeneous4& pole = s.Poles[i * s.CountV + j];
            for (std::size_t c = 0; c < hull.size(); ++c) {
                hull[c] = Hull(hull[c], pole[c]);
            }
        }
    }
    return hull;
}

/// The basis functions active at a parameter, of one direction of a net, and
/// their span.
struct ActiveBasis {
    std::size_t Span;
    std::array<double, BSplineMaxDegree + 1> Values;
};

/// The active basis functions at t, its span known.
[[nodiscard]] ActiveBasis BasisIn(const std::vector<double>& knots, const int degree,
                                  const std::size_t count, const std::size_t span, const double t)
{
    // BasisFunctions fills the active prefix, including for degree-zero partials.
    ActiveBasis basis{span, {}};
    BasisFunctions(knots, degree, span,
                   std::clamp(t, knots[static_cast<std::size_t>(degree)], knots[count]),
                   basis.Values);
    return basis;
}

/// The spline's value at the parameters of the two bases. The interval sum encloses the combination
/// of the poles by the computed basis functions, which are rounded doubles:
/// A2.2 reaches each through one recurrence step per degree, of at most six
/// rounded operations on non-negative numbers, so a product of two is
/// within 6 (p + q) units of 2^-53 of the exact one, relatively and to
/// first order, and the sum of a component within that much of the largest
/// magnitude that component has among the poles it combines, the exact
/// basis functions being non-negative and summing to 1. Each component is
/// widened by a margin of the form of EnclosedPoint's on that magnitude,
/// 8 (p + q + 2)^2 units: at least 32 more than 6 (p + q), which covers the
/// second-order terms and the rounding of the margin and of the widening,
/// under a unit each. The magnitude is the spline's own: a partial's poles
/// are a degree over a knot span times the differences of the surface's,
/// and may be far larger than those.
[[nodiscard]] Homogeneous4 ValueAt(const TensorSpline& s, const ActiveBasis& alongU,
                                   const ActiveBasis& alongV)
{
    const auto p = static_cast<std::size_t>(s.DegreeU);
    const auto q = static_cast<std::size_t>(s.DegreeV);
    const std::size_t su = alongU.Span;
    const std::size_t sv = alongV.Span;
    const std::array<double, BSplineMaxDegree + 1>& nu = alongU.Values;
    const std::array<double, BSplineMaxDegree + 1>& nv = alongV.Values;
    Homogeneous4 sum{Interval{0.0}, Interval{0.0}, Interval{0.0}, Interval{0.0}};
    std::array<double, 4> magnitude{};
    for (std::size_t i = 0; i <= p; ++i) {
        for (std::size_t j = 0; j <= q; ++j) {
            const Homogeneous4& pole = s.Poles[(su - p + i) * s.CountV + (sv - q + j)];
            const Interval basis = Interval{nu[i]} * Interval{nv[j]};
            for (std::size_t c = 0; c < sum.size(); ++c) {
                sum[c] = sum[c] + basis * pole[c];
                magnitude[c] = std::max(
                    {magnitude[c], std::abs(pole[c].GetLower()), std::abs(pole[c].GetUpper())});
            }
        }
    }
    const auto terms = static_cast<double>(p + q + 2);
    for (std::size_t c = 0; c < sum.size(); ++c) {
        sum[c] = Inflated(sum[c], 8.0 * terms * terms * 0x1p-53 * magnitude[c]);
    }
    return sum;
}

/// The spline's value at (u, v), its spans and bases found there.
[[nodiscard]] Homogeneous4 ValueAt(const TensorSpline& s, const double u, const double v)
{
    return ValueAt(
        s, BasisIn(s.KnotsU, s.DegreeU, s.CountU, SpanIn(s.KnotsU, s.DegreeU, s.CountU, u), u),
        BasisIn(s.KnotsV, s.DegreeV, s.CountV, SpanIn(s.KnotsV, s.DegreeV, s.CountV, v), v));
}

/// A B-spline surface and its partial derivatives up to the order
/// TaylorOrder, all of the homogeneous net. Each order is narrowed by a
/// mean-value form in the one above it.
struct SurfaceEnclosure {
    static constexpr auto Top = static_cast<std::size_t>(TaylorOrder);

    /// Nets[i][j], differentiated i times along u and j times along v,
    /// i + j <= TaylorOrder; [0][0] is the surface, and it and the two first
    /// partials are always there. Those above the degree are absent, and
    /// zero within one knot span.
    std::array<std::array<std::optional<TensorSpline>, Top + 1>, Top + 1> Nets;
    /// Whether every absent net is absent for its degree, and so zero: not
    /// so where a knot difference was not proved positive.
    bool Complete = true;

    /// The net, or null for one that is absent or past TaylorOrder.
    [[nodiscard]] const TensorSpline* Net(const std::size_t i, const std::size_t j) const
    {
        return i + j <= Top && Nets[i][j] ? &*Nets[i][j] : nullptr;
    }

    /// Whether the surface is smooth over the box: the box lies in one knot
    /// span each way, where the homogeneous coordinates are polynomials,
    /// and every net is known. Both ends of the box must find the same
    /// span, so a box that reaches the next one does not qualify.
    [[nodiscard]] bool SmoothOver(const IPoint2& uv) const
    {
        const ActiveSpans spans = SpansOver(*Nets[0][0], uv.X.Value, uv.Y.Value);
        return Complete && spans.U0 == spans.U1 && spans.V0 == spans.V1;
    }

    /// Meet the active poles' hull with a mean-value enclosure. The
    /// surface position is continuous across knots when both first partial
    /// splines exist, so their hulls also bound its variation across a knot.
    /// A derivative itself may jump, so only narrow it within one span.
    [[nodiscard]] Homogeneous4 Over(const TensorSpline& f, const TensorSpline* du,
                                    const TensorSpline* dv, const Interval& u,
                                    const Interval& v) const
    {
        const ActiveSpans spans = SpansOver(f, u, v);
        const Homogeneous4 hull = PoleHull(f, spans);
        if (&f != &*Nets[0][0] && (spans.U0 != spans.U1 || spans.V0 != spans.V1)) {
            return hull;
        }
        if ((du == nullptr && f.DegreeU > 0) || (dv == nullptr && f.DegreeV > 0)) {
            return hull;
        }
        const double mu = 0.5 * (u.GetLower() + u.GetUpper());
        const double mv = 0.5 * (v.GetLower() + v.GetUpper());
        const Homogeneous4 at = ValueAt(f, mu, mv);
        const Homogeneous4 slopeU = du != nullptr ? PoleHull(*du, SpansOver(*du, u, v)) : Zero();
        const Homogeneous4 slopeV = dv != nullptr ? PoleHull(*dv, SpansOver(*dv, u, v)) : Zero();
        return Narrowed(hull, at, slopeU, slopeV, OffsetOver(u, mu), OffsetOver(v, mv));
    }

    /// The value of a net above the degree.
    [[nodiscard]] static Homogeneous4 Zero()
    {
        return {Interval{0.0}, Interval{0.0}, Interval{0.0}, Interval{0.0}};
    }

    /// The hull met with the mean-value form: the value at the middle plus
    /// each slope times the offset from it.
    [[nodiscard]] static Homogeneous4 Narrowed(Homogeneous4 hull, const Homogeneous4& at,
                                               const Homogeneous4& slopeU,
                                               const Homogeneous4& slopeV, const Interval& offsetU,
                                               const Interval& offsetV)
    {
        for (std::size_t c = 0; c < hull.size(); ++c) {
            const Interval met =
                Intersection(hull[c], at[c] + slopeU[c] * offsetU + slopeV[c] * offsetV);
            if (!met.IsEmpty()) {
                hull[c] = met;
            }
        }
        return hull;
    }

    /// Nets by their orders along u and v.
    using Orders = std::array<std::array<Homogeneous4, Top + 1>, Top + 1>;

    /// The basis functions at the middle of a box in the surface's cell, for
    /// the nets differentiated k times along that direction, k up to `top`:
    /// such a net has the surface's span less k.
    struct CellBases {
        std::array<ActiveBasis, Top + 1> AlongU{};
        std::array<ActiveBasis, Top + 1> AlongV{};
    };

    /// The bases a cell's nets share.
    [[nodiscard]] CellBases BasesIn(const ActiveSpans& cell, const double mu, const double mv,
                                    const std::size_t top) const
    {
        CellBases bases;
        for (std::size_t k = 0; k <= top; ++k) {
            if (const TensorSpline* net = Net(k, 0)) {
                bases.AlongU[k] = BasisIn(net->KnotsU, net->DegreeU, net->CountU, cell.U0 - k, mu);
            }
            if (const TensorSpline* net = Net(0, k)) {
                bases.AlongV[k] = BasisIn(net->KnotsV, net->DegreeV, net->CountV, cell.V0 - k, mv);
            }
        }
        return bases;
    }

    /// The hull of each net's active poles in the surface's cell; zero for a
    /// net above the degree.
    [[nodiscard]] Orders HullsIn(const ActiveSpans& cell, const std::size_t top) const
    {
        Orders hulls{};
        for (std::size_t n = 0; n <= top; ++n) {
            for (std::size_t i = 0; i <= n; ++i) {
                const std::size_t j = n - i;
                const TensorSpline* net = Net(i, j);
                hulls[i][j] =
                    net != nullptr
                        ? PoleHull(*net, {cell.U0 - i, cell.U0 - i, cell.V0 - j, cell.V0 - j})
                        : Zero();
            }
        }
        return hulls;
    }

    /// Whether the net is there with the nets that hold its slopes.
    [[nodiscard]] bool HasSlopes(const std::size_t i, const std::size_t j) const
    {
        const TensorSpline* net = Net(i, j);
        return net != nullptr && (net->DegreeU == 0 || Net(i + 1, j) != nullptr) &&
               (net->DegreeV == 0 || Net(i, j + 1) != nullptr);
    }

    /// Every net up to the order `top` over a box in one cell of the surface,
    /// each as OverNet gives it, from one set of bases and hulls: a net's hull
    /// is also the slope of the nets below it.
    [[nodiscard]] Orders NetsIn(const ActiveSpans& cell, const Interval& u, const Interval& v,
                                const std::size_t top) const
    {
        const Orders hulls = HullsIn(cell, std::min(top + 1, Top));
        const double mu = 0.5 * (u.GetLower() + u.GetUpper());
        const double mv = 0.5 * (v.GetLower() + v.GetUpper());
        const CellBases bases = BasesIn(cell, mu, mv, top);
        const Interval offsetU = OffsetOver(u, mu);
        const Interval offsetV = OffsetOver(v, mv);
        Orders a = hulls;
        for (std::size_t n = 0; n <= top; ++n) {
            for (std::size_t i = 0; i <= n; ++i) {
                const std::size_t j = n - i;
                if (HasSlopes(i, j)) {
                    a[i][j] =
                        Narrowed(hulls[i][j], ValueAt(*Net(i, j), bases.AlongU[i], bases.AlongV[j]),
                                 hulls[i + 1][j], hulls[i][j + 1], offsetU, offsetV);
                }
            }
        }
        return a;
    }

    /// Every net up to the order `top` over a box, sharing the work where the
    /// box lies in one cell of the surface.
    [[nodiscard]] Orders NetsOver(const Interval& u, const Interval& v, const std::size_t top) const
    {
        const ActiveSpans cell = SpansOver(*Nets[0][0], u, v);
        if (cell.U0 == cell.U1 && cell.V0 == cell.V1) {
            return NetsIn(cell, u, v, top);
        }
        Orders a{};
        for (std::size_t n = 0; n <= top; ++n) {
            for (std::size_t i = 0; i <= n; ++i) {
                a[i][n - i] = OverNet(i, n - i, u, v);
            }
        }
        return a;
    }

    /// A net over the box, narrowed by the nets one order above it; zero for
    /// a net above the degree.
    [[nodiscard]] Homogeneous4 OverNet(const std::size_t i, const std::size_t j, const Interval& u,
                                       const Interval& v) const
    {
        const TensorSpline* net = Net(i, j);
        return net != nullptr ? Over(*net, Net(i + 1, j), Net(i, j + 1), u, v) : Zero();
    }

    /// The jet to the order `top` over a box that SmoothOver accepts. With
    /// A = w S, Leibniz's rule solved for the highest partial of S:
    /// S_ij = (A_ij - sum over (a, b) != (0, 0) of
    ///         C(i, a) C(j, b) w_ab S_(i-a)(j-b)) / w,
    /// from the lower orders up. An identity at each parameter of the box, so
    /// the enclosures give an enclosure. A weight not proved positive leaves
    /// everything unbounded, as in JetAt.
    [[nodiscard]] SurfaceJet SmoothJetAt(const IPoint2& uv, const std::size_t top) const
    {
        const Orders a = NetsOver(uv.X.Value, uv.Y.Value, top);
        const Homogeneous4& h = a[0][0];
        const bool positive = h[3].GetLower() > 0.0;
        const IntervalScalar wide{Interval::Everything()};
        const auto over = [&](const std::size_t c) {
            return positive ? IntervalScalar{h[c] / h[3]} : wide;
        };
        SurfaceJet jet{};
        jet.Point = {over(0), over(1), over(2)};
        for (std::size_t n = 1; n <= top; ++n) {
            for (std::size_t i = 0; i <= n; ++i) {
                jet.Partial[i][n - i] =
                    positive ? QuotientPartial(a, jet, i, n - i) : IVec3{wide, wide, wide};
            }
        }
        return jet;
    }

    /// One partial of the quotient, those of lower order known
    /// (SmoothJetAt).
    [[nodiscard]] static IVec3
    QuotientPartial(const std::array<std::array<Homogeneous4, Top + 1>, Top + 1>& a,
                    const SurfaceJet& jet, const std::size_t i, const std::size_t j)
    {
        const Homogeneous4& own = a[i][j];
        IVec3 sum{IntervalScalar{own[0]}, IntervalScalar{own[1]}, IntervalScalar{own[2]}};
        for (std::size_t k = 0; k <= i; ++k) {
            for (std::size_t l = k == 0 ? 1 : 0; l <= j; ++l) {
                const Interval& weight = a[k][l][3];
                if (weight == Interval{0.0}) {
                    continue;
                }
                const IVec3 lower = k == i && l == j ? ToVec(jet.Point) : jet.Partial[i - k][j - l];
                const Interval factor = Interval{Binomial[i][k] * Binomial[j][l]} * weight;
                sum = sum - lower * IntervalScalar{factor};
            }
        }
        const Interval w = a[0][0][3];
        return {sum.X / IntervalScalar{w}, sum.Y / IntervalScalar{w}, sum.Z / IntervalScalar{w}};
    }

    /// The point and first partials at enclosed parameters, by the quotient
    /// rule on the homogeneous enclosures. A weight not proved positive
    /// leaves everything unbounded, which certifies nothing.
    [[nodiscard]] SurfaceJet JetAt(const IPoint2& uv, const int order) const
    {
        const Interval u = uv.X.Value;
        const Interval v = uv.Y.Value;
        const Homogeneous4 h = OverNet(0, 0, u, v);
        SurfaceJet jet{};
        if (!(h[3].GetLower() > 0.0)) {
            const IntervalScalar wide{Interval::Everything()};
            jet.Point = {wide, wide, wide};
            jet.Partial[1][0] = {wide, wide, wide};
            jet.Partial[0][1] = {wide, wide, wide};
            return jet;
        }
        const std::array<Interval, 3> point{h[0] / h[3], h[1] / h[3], h[2] / h[3]};
        const auto partial = [&](const Homogeneous4& d) {
            const auto c = [&](const std::size_t k) {
                return IntervalScalar{(d[k] - point[k] * d[3]) / h[3]};
            };
            return IVec3{c(0), c(1), c(2)};
        };
        jet.Point = {IntervalScalar{point[0]}, IntervalScalar{point[1]}, IntervalScalar{point[2]}};
        // The mean-value form needs only the point at the midpoint. Its slope
        // still uses both partials over the entire parameter box.
        if (order > 0) {
            jet.Partial[1][0] = partial(OverNet(1, 0, u, v));
            jet.Partial[0][1] = partial(OverNet(0, 1, u, v));
        }
        return jet;
    }
};

/// Fill the nets above the first order, each from the one below it. An
/// absent net of positive degree leaves the enclosure incomplete.
void AddHigherNets(SurfaceEnclosure& e)
{
    for (std::size_t n = 2; n <= SurfaceEnclosure::Top; ++n) {
        for (std::size_t i = 0; i <= n; ++i) {
            const std::size_t j = n - i;
            const bool alongU = j == 0;
            const TensorSpline* below = alongU ? e.Net(i - 1, 0) : e.Net(i, j - 1);
            if (below == nullptr) {
                continue;
            }
            e.Nets[i][j] = PartialOf(*below, alongU, true);
            const int degree = alongU ? below->DegreeU : below->DegreeV;
            e.Complete = e.Complete && (e.Nets[i][j].has_value() || degree == 0);
        }
    }
}

/// The surface's enclosure, or nothing when a first partial cannot be
/// enclosed.
[[nodiscard]] std::optional<SurfaceEnclosure> EnclosureOf(const BSplineSurface& surface)
{
    SurfaceEnclosure e;
    e.Nets[0][0] = HomogeneousOf(surface);
    e.Nets[1][0] = PartialOf(*e.Nets[0][0], true);
    e.Nets[0][1] = PartialOf(*e.Nets[0][0], false);
    if (!e.Nets[1][0] || !e.Nets[0][1]) {
        return std::nullopt;
    }
    AddHigherNets(e);
    return e;
}

[[nodiscard]] std::optional<SurfaceTrace> SplineSurfaceTrace(const BSplineSurface& surface)
{
    std::optional<SurfaceEnclosure> e = EnclosureOf(surface);
    if (!e) {
        return std::nullopt;
    }
    const auto c = std::make_shared<const SurfaceEnclosure>(std::move(*e));
    return SurfaceTrace{[c](const IPoint2& uv, int n) {
                            return n > 1 ? c->SmoothJetAt(uv, static_cast<std::size_t>(n))
                                         : c->JetAt(uv, n);
                        },
                        false, [c](const IPoint2& uv) { return c->SmoothOver(uv); }};
}

// --- The erased operands --------------------------------------------------

[[nodiscard]] std::optional<CurveTrace> TraceOf(const Curve& curve)
{
    if (const Line* line = curve.Target<Line>()) {
        return ClosedFormTrace<3>(Enclosed(*line));
    }
    if (const Circle* circle = curve.Target<Circle>()) {
        return ClosedFormTrace<3>(Enclosed(*circle));
    }
    if (const Ellipse* ellipse = curve.Target<Ellipse>()) {
        return ClosedFormTrace<3>(Enclosed(*ellipse));
    }
    if (const Parabola* parabola = curve.Target<Parabola>()) {
        return ClosedFormTrace<3>(Enclosed(*parabola));
    }
    if (const Hyperbola* hyperbola = curve.Target<Hyperbola>()) {
        return ClosedFormTrace<3>(Enclosed(*hyperbola));
    }
    if (const BSplineCurve* spline = curve.Target<BSplineCurve>()) {
        return SplineTrace(*spline);
    }
    return std::nullopt;
}

[[nodiscard]] std::optional<PcurveTrace> TraceOf(const Curve2d& pcurve)
{
    if (const Line2d* line = pcurve.Target<Line2d>()) {
        return ClosedFormTrace<2>(Enclosed(*line));
    }
    if (const Circle2d* circle = pcurve.Target<Circle2d>()) {
        return ClosedFormTrace<2>(Enclosed(*circle));
    }
    if (const Ellipse2d* ellipse = pcurve.Target<Ellipse2d>()) {
        return ClosedFormTrace<2>(Enclosed(*ellipse));
    }
    if (const BSplineCurve2d* spline = pcurve.Target<BSplineCurve2d>()) {
        return SplineTrace(*spline);
    }
    return std::nullopt;
}

[[nodiscard]] std::optional<SurfaceTrace> TraceOf(const Surface& surface)
{
    if (const Plane* plane = surface.Target<Plane>()) {
        return SurfaceOf(Enclosed(*plane));
    }
    if (const Cylinder* cylinder = surface.Target<Cylinder>()) {
        return SurfaceOf(Enclosed(*cylinder));
    }
    if (const Cone* cone = surface.Target<Cone>()) {
        return SurfaceOf(Enclosed(*cone));
    }
    if (const Sphere* sphere = surface.Target<Sphere>()) {
        return SurfaceOf(Enclosed(*sphere));
    }
    if (const Torus* torus = surface.Target<Torus>()) {
        return SurfaceOf(Enclosed(*torus));
    }
    if (const Ellipsoid* ellipsoid = surface.Target<Ellipsoid>()) {
        return SurfaceOf(Enclosed(*ellipsoid));
    }
    if (const BSplineSurface* spline = surface.Target<BSplineSurface>()) {
        return SplineSurfaceTrace(*spline);
    }
    return std::nullopt;
}

// --- The certificate ---------------------------------------------------

/// The least magnitude of a number in the interval: 0 when it holds 0.
[[nodiscard]] double LeastMagnitude(const Interval& i)
{
    if (Contains(i, 0.0)) {
        return 0.0;
    }
    return std::min(std::abs(i.GetLower()), std::abs(i.GetUpper()));
}

/// The length of a vector of enclosures: an upper bound, rounded up, and a
/// lower bound, rounded down. Outward rounding of the sum of squares can
/// put its lower end a step below zero, so the roots are taken of the
/// doubles rather than through Interval's Sqrt.
[[nodiscard]] Interval Length(const IVec3& v)
{
    Interval squares{0.0};
    Interval leastSquares{0.0};
    for (const IntervalScalar& component : {v.X, v.Y, v.Z}) {
        squares = squares + Squared(component.Value);
        leastSquares = leastSquares + Squared(Interval{LeastMagnitude(component.Value)});
    }
    const double upper = std::nextafter(std::sqrt(squares.GetUpper()), Infinity);
    const double lower =
        std::nextafter(std::sqrt(std::max(0.0, leastSquares.GetLower())), -Infinity);
    return {std::max(0.0, lower), upper};
}

///// A truncated Taylor series in s, [k] the coefficient of s^k.
using Series = std::array<IntervalScalar, TaylorOrder + 1>;

/// 1 / (i! j!) enclosed, for i + j <= TaylorOrder.
[[nodiscard]] const std::array<std::array<IntervalScalar, TaylorOrder + 1>, TaylorOrder + 1>&
ReciprocalFactorials()
{
    static const auto table = [] {
        std::array<std::array<IntervalScalar, TaylorOrder + 1>, TaylorOrder + 1> r{};
        double fi = 1.0;
        for (std::size_t i = 0; i <= static_cast<std::size_t>(TaylorOrder); ++i) {
            fi *= i == 0 ? 1.0 : static_cast<double>(i);
            double fj = 1.0;
            for (std::size_t j = 0; i + j <= static_cast<std::size_t>(TaylorOrder); ++j) {
                fj *= j == 0 ? 1.0 : static_cast<double>(j);
                r[i][j] = IntervalScalar{Interval{1.0} / Interval{fi * fj}};
            }
        }
        return r;
    }();
    return table;
}

/// The coefficients of a curve's Taylor series: its jet's [k] over k!.
template <typename V>
[[nodiscard]] std::array<V, TaylorOrder + 1> Coefficients(std::array<V, TaylorOrder + 1> jet)
{
    const auto& reciprocal = ReciprocalFactorials();
    for (std::size_t k = 2; k <= static_cast<std::size_t>(TaylorOrder); ++k) {
        jet[k] = jet[k] * reciprocal[k][0];
    }
    return jet;
}

/// a b to the order `top`, where a's coefficients below `lowA` and b's below
/// `lowB` are zero.
[[nodiscard]] Series Times(const Series& a, const std::size_t lowA, const Series& b,
                           const std::size_t lowB, const std::size_t top)
{
    Series product{};
    for (std::size_t i = lowA; i + lowB <= top; ++i) {
        for (std::size_t j = lowB; i + j <= top; ++j) {
            product[i + j] = product[i + j] + a[i] * b[j];
        }
    }
    return product;
}

[[nodiscard]] bool IsZero(const IVec3& v)
{
    return v.X.Value == Interval{0.0} && v.Y.Value == Interval{0.0} && v.Z.Value == Interval{0.0};
}

/// The highest powers of du and dv that the partials up to the order `top`
/// need: those of the partials that are not exactly zero.
[[nodiscard]] std::pair<std::size_t, std::size_t> HighestPowers(const SurfaceJet& jet,
                                                                const std::size_t top)
{
    std::size_t highU = 0;
    std::size_t highV = 0;
    for (std::size_t i = 0; i <= top; ++i) {
        for (std::size_t j = 0; i + j <= top; ++j) {
            if (i + j > 0 && !IsZero(jet.Partial[i][j])) {
                highU = std::max(highU, i);
                highV = std::max(highV, j);
            }
        }
    }
    return {highU, highV};
}

/// The Taylor coefficients g_k = g^(k) / k!, from <= k <= top, of g(s) =
/// S(q(s)), from the surface's jet at q(0) and the coefficients q_k of the
/// pcurve's series: S(q0 + d) is the sum over i + j >= 1 of
/// S_ij du^i dv^j / (i! j!), du and dv the series of q less q0, which is the
/// chain rule to every order at once (Faa di Bruno's formula). It holds at
/// each parameter, so the jet and the coefficients enclosed over a span
/// enclose the g_k at every parameter of it. Partials that are exactly zero,
/// most of a cylinder's and a plane's, are skipped, and the powers of du and
/// dv are raised only as far as the partials left need.
[[nodiscard]] std::array<IVec3, TaylorOrder + 1>
Composed(const SurfaceJet& jet, const CurveJet<2>& q, const std::size_t from, const std::size_t top)
{
    const auto [highU, highV] = HighestPowers(jet, top);
    std::array<Series, TaylorOrder + 1> du{};
    std::array<Series, TaylorOrder + 1> dv{};
    du[0][0] = IntervalScalar{1.0};
    dv[0][0] = IntervalScalar{1.0};
    for (std::size_t k = 1; k <= top; ++k) {
        du[1][k] = q[k].X;
        dv[1][k] = q[k].Y;
    }
    for (std::size_t i = 2; i <= highU; ++i) {
        du[i] = Times(du[i - 1], i - 1, du[1], 1, top);
    }
    for (std::size_t j = 2; j <= highV; ++j) {
        dv[j] = Times(dv[j - 1], j - 1, dv[1], 1, top);
    }
    const auto& reciprocal = ReciprocalFactorials();
    std::array<IVec3, TaylorOrder + 1> g{};
    for (std::size_t i = 0; i <= highU; ++i) {
        for (std::size_t j = 0; j <= highV && i + j <= top; ++j) {
            if (i + j == 0 || IsZero(jet.Partial[i][j])) {
                continue;
            }
            // du^i dv^j: one of the factors is 1 unless the partial is mixed.
            const Series w = i == 0 ? dv[j] : j == 0 ? du[i] : Times(du[i], i, dv[j], j, top);
            const IVec3 scaled = jet.Partial[i][j] * reciprocal[i][j];
            for (std::size_t k = std::max(i + j, from); k <= top; ++k) {
                g[k] = g[k] + scaled * w[k];
            }
        }
    }
    return g;
}

// --- Direct chart composition for ordinary fitted oval pcurves ----------

/// The normalized spherical chart scaled along the three frame axes:
/// C + X cos(v) cos(u) + Y cos(v) sin(u) + Z sin(v).
/// The vectors include the actual surface radii and handedness.
struct OvalResidualFrame {
    IVec3 Center;
    IVec3 X;
    IVec3 Y;
    IVec3 Z;
};

/// Select only trigonometric space curves on sphere/ellipsoid charts with
/// continuous polynomial cubic pcurves and simple interior knots. Bisect
/// already cuts at every knot. On each open span the higher derivatives
/// of the pcurve vanish; continuity extends the proof to the endpoints.
[[nodiscard]] std::optional<OvalResidualFrame>
OvalResidualOf(const Curve& curve, const Surface& surface, const Curve2d& pcurve)
{
    if (curve.Target<Circle>() == nullptr && curve.Target<Ellipse>() == nullptr) {
        return std::nullopt;
    }
    const auto* spline = pcurve.Target<BSplineCurve2d>();
    if (spline == nullptr || spline->Degree != 3 || IsRational(*spline)) {
        return std::nullopt;
    }
    const Interval domain = Domain(*spline);
    for (std::size_t k = 1; k < spline->Knots.size(); ++k) {
        const double t = spline->Knots[k];
        // STEREON-LINT-ALLOW(epsilon): exact knot multiplicity, not a tolerance
        if (domain.GetLower() < t && t < domain.GetUpper() && t == spline->Knots[k - 1]) {
            return std::nullopt;
        }
    }
    if (const Sphere* sphere = surface.Target<Sphere>()) {
        const auto g = Enclosed(*sphere);
        return OvalResidualFrame{ToVec(g.Center), g.Radius * g.XAxis, g.Radius * g.YAxis,
                                 g.Radius * Axis(g)};
    }
    if (const Ellipsoid* ellipsoid = surface.Target<Ellipsoid>()) {
        const auto g = Enclosed(*ellipsoid);
        return OvalResidualFrame{ToVec(g.Center), g.A * g.XAxis, g.B * g.YAxis, g.C * Axis(g)};
    }
    return std::nullopt;
}

/// The direct chart proof uses a fifth-order residual polynomial and the
/// enclosed sixth Taylor coefficient as its Lagrange/integral remainder.
constexpr std::size_t OvalOrder = 6;
using OvalSeries = std::array<IntervalScalar, OvalOrder + 1>;
using OvalVectorSeries = std::array<IVec3, OvalOrder + 1>;

/// Enclosed Taylor coefficients of sin(q) and cos(q), where q is cubic.
/// q contains raw derivatives through order three. For each base point
/// the recurrence follows sin(q)' = cos(q) q', cos(q)' = -sin(q) q'.
/// With interval inputs it encloses those coefficients at every base
/// point in the span, not just the midpoint.
struct OvalTrigSeries {
    OvalSeries Sin;
    OvalSeries Cos;
};

/// Enclose the sine and cosine Taylor series by the univariate recurrence.
[[nodiscard]] OvalTrigSeries OvalTrig(const std::array<IntervalScalar, 4>& q, const std::size_t top)
{
    OvalTrigSeries r{};
    r.Sin[0] = sin(q[0]);
    r.Cos[0] = cos(q[0]);
    const std::array derivative{q[1], q[2], q[3] * IntervalScalar{0.5}};
    for (std::size_t n = 1; n <= top; ++n) {
        IntervalScalar sn;
        IntervalScalar cs;
        for (std::size_t k = 1; k <= std::min(n, derivative.size()); ++k) {
            sn = sn + derivative[k - 1] * r.Cos[n - k];
            cs = cs - derivative[k - 1] * r.Sin[n - k];
        }
        const IntervalScalar divisor{static_cast<double>(n)};
        r.Sin[n] = sn / divisor;
        r.Cos[n] = cs / divisor;
    }
    return r;
}

/// Compose the actual chart along the shared parameter without the
/// multivariate partial tensor. Product-to-sum combines u+v and u-v
/// before enclosing their trigonometric coefficients, keeping that
/// correlation. The resulting coefficients use the original chart's
/// axes and radii (including a reflected frame).
[[nodiscard]] OvalVectorSeries OvalComposed(const OvalResidualFrame& f, const CurveJet<2>& q,
                                            const std::size_t top)
{
    std::array<IntervalScalar, 4> plus{};
    std::array<IntervalScalar, 4> minus{};
    std::array<IntervalScalar, 4> latitude{};
    for (std::size_t k = 0; k < plus.size(); ++k) {
        plus[k] = q[k].X + q[k].Y;
        minus[k] = q[k].X - q[k].Y;
        latitude[k] = q[k].Y;
    }
    const OvalTrigSeries a = OvalTrig(plus, top);
    const OvalTrigSeries b = OvalTrig(minus, top);
    const OvalTrigSeries v = OvalTrig(latitude, top);
    const IntervalScalar half{0.5};
    OvalVectorSeries g{};
    for (std::size_t k = 0; k <= top; ++k) {
        g[k] = (half * (a.Cos[k] + b.Cos[k])) * f.X + (half * (a.Sin[k] + b.Sin[k])) * f.Y +
               v.Sin[k] * f.Z;
    }
    g[0] = g[0] + f.Center;
    return g;
}

/// The conic and chart image expanded in the same variable s=t-m.
/// Subtract coefficient vectors before bounding the residual. The conic
/// derivatives repeat every four orders; the cubic pcurve's derivatives
/// above order three are zero inside a knot span. Use a Horner enclosure
/// of the residual polynomial plus the enclosed sixth coefficient times
/// s^6, which is valid by Taylor's integral remainder on the span.
[[nodiscard]] double OvalResidualBound(const OvalResidualFrame& frame, const SpanJets<3>& c,
                                       const SpanJets<2>& p, const Interval& offset)
{
    const OvalVectorSeries at = OvalComposed(frame, p.AtMidpoint, OvalOrder - 1);
    const OvalVectorSeries over = OvalComposed(frame, p.Over, OvalOrder);
    const std::array<double, OvalOrder + 1> factorial{1, 1, 2, 6, 24, 120, 720};
    const auto coefficient = [&](const IVec3& derivative, const std::size_t k) {
        return derivative * (IntervalScalar{1.0} / IntervalScalar{factorial[k]});
    };
    const std::array<IVec3, OvalOrder> derivatives{c.AtMidpoint[0],  c.AtMidpoint[1],
                                                   c.AtMidpoint[2],  c.AtMidpoint[3],
                                                   -c.AtMidpoint[2], -c.AtMidpoint[3]};
    const IntervalScalar s{offset};
    IVec3 residual = coefficient(-c.Over[4], OvalOrder) - over[OvalOrder];
    for (std::size_t k = OvalOrder; k-- > 0;) {
        residual = coefficient(derivatives[k], k) - at[k] + s * residual;
    }
    return Length(residual).GetUpper();
}

// --- Direct chart composition for fitted pcurves on cones -----------------

/// A circle or an ellipse against a cone's slant-height chart, in the
/// cone's frame F = [X Y K], K its axis as the chart takes it:
///     S(u, v) - O = F (rho cos u, rho sin u, v cos a), rho = R + v sin a,
///     c(t) - O = F (Ĉ + P̂ cos t + Q̂ sin t) + e(t),
/// where Ĉ, P̂ and Q̂ are any doubles (the conic's coordinates in the frame,
/// to rounding) and e(t) = E_C + E_P cos t + E_Q sin t is what they leave,
/// enclosed from the stored data, so |e(t)| <= |E_C| + |E_P| + |E_Q|, the
/// Slack. Then |c(t) - S(p(t))| <= ||F||_2 |ĉ(t) - ŝ(t)| + Slack, every
/// term of ĉ - ŝ a scalar series: no vector product per Taylor order.
/// ||F||_2 is at most the square root of the largest absolute row sum of
/// the enclosed Gram matrix F^T F (Gershgorin), about 1 for the cone's
/// nearly orthonormal frame.
struct ConeResidualFrame {
    std::array<double, 3> Center;
    std::array<double, 3> P;
    std::array<double, 3> Q;
    Interval Radius;
    Interval Sine;
    Interval Cosine;
    double Scale;
    double Slack;
    /// The pcurve's enclosure, for its jets at each span's midpoint.
    std::shared_ptr<const SplineEnclosure<2>> Spline;
};

/// The conic's centre and conjugate semi-diameters, enclosed.
struct EnclosedOval {
    IVec3 Center;
    IVec3 P;
    IVec3 Q;
};

/// The enclosed centre and semi-diameters of a circle or an ellipse;
/// nothing for any other curve.
[[nodiscard]] std::optional<EnclosedOval> EnclosedOvalOf(const Curve& curve)
{
    if (const Circle* c = curve.Target<Circle>()) {
        const auto g = Enclosed(*c);
        return EnclosedOval{ToVec(g.Center), g.Radius * g.XAxis, g.Radius * g.YAxis};
    }
    if (const Ellipse* e = curve.Target<Ellipse>()) {
        const auto g = Enclosed(*e);
        return EnclosedOval{ToVec(g.Center), g.MajorRadius * g.XAxis, g.MinorRadius * g.YAxis};
    }
    return std::nullopt;
}

/// The midpoint of each enclosed component: a coordinate guess, any
/// double serves.
[[nodiscard]] std::array<double, 3> Guess(const IVec3& v)
{
    const auto middle = [](const Interval& i) { return 0.5 * (i.GetLower() + i.GetUpper()); };
    return {middle(v.X.Value), middle(v.Y.Value), middle(v.Z.Value)};
}

/// F x for a coordinate triple x.
[[nodiscard]] IVec3 FrameTimes(const std::array<IVec3, 3>& f, const std::array<double, 3>& x)
{
    return IntervalScalar{x[0]} * f[0] + IntervalScalar{x[1]} * f[1] + IntervalScalar{x[2]} * f[2];
}

/// 1 / n for n = 0 (unused) to OvalOrder, and 1 / n!, enclosed once.
struct Reciprocals {
    std::array<Interval, OvalOrder + 1> Of;
    std::array<Interval, OvalOrder + 1> Factorial;
};

/// The reciprocals, enclosed once on first use.
[[nodiscard]] const Reciprocals& ReciprocalsUpTo()
{
    static const Reciprocals r = [] {
        Reciprocals made{};
        Interval factorial{1.0};
        made.Of[0] = Interval{1.0};
        made.Factorial[0] = Interval{1.0};
        for (std::size_t n = 1; n <= OvalOrder; ++n) {
            made.Of[n] = Interval{1.0} / Interval{static_cast<double>(n)};
            factorial = factorial * Interval{static_cast<double>(n)};
            made.Factorial[n] = Interval{1.0} / factorial;
        }
        return made;
    }();
    return r;
}

/// A bound, per local coordinate, on the residual's sixth Taylor
/// coefficient at every parameter m + s of a span within one knot span:
/// the conic's, (|P̂| + |Q̂|) / 6!, plus the chart's. The cubic (u, v) has
/// its k-th derivatives over the span from those at m, by Taylor's formula
/// over the offsets s; with mu_k bounding |u^(k)| / k! there, the
/// coefficients of cos u and sin u about any point of the span are at most
/// those of exp(sum mu_k s^k) (cos and sin of u0 + d take the even and the
/// odd terms of the series of d, and |cos u0|, |sin u0| <= 1), and the
/// radius R + v sin a's at most rho_j, |R + v sin a| for j = 0 and
/// |sin a v^(j)| / j! above. The height v cos a has no sixth coefficient.
[[nodiscard]] std::array<Interval, 3> ConeRemainder(const ConeResidualFrame& f,
                                                    const CurveJet<2>& jet, const Interval& offset)
{
    const Reciprocals& inverse = ReciprocalsUpTo();
    constexpr std::size_t cubic = 4;
    const auto magnitude = [](const Interval& x) {
        return Interval{std::max(std::abs(x.GetLower()), std::abs(x.GetUpper()))};
    };
    // u^(k) and v^(k) over the span: sum over j >= k of the j-th at m
    // times s^(j - k) / (j - k)!, by Horner from the top.
    std::array<Interval, cubic> angle{};
    std::array<Interval, cubic> radius{};
    for (std::size_t k = 0; k < cubic; ++k) {
        Interval u = jet[cubic - 1].X.Value;
        Interval v = jet[cubic - 1].Y.Value;
        for (std::size_t j = cubic - 1; j-- > k;) {
            const Interval step = offset * inverse.Of[j + 1 - k];
            u = jet[j].X.Value + step * u;
            v = jet[j].Y.Value + step * v;
        }
        angle[k] = magnitude(u) * inverse.Factorial[k];
        radius[k] = k == 0 ? magnitude(f.Radius + f.Sine * v)
                           : magnitude(f.Sine) * magnitude(v) * inverse.Factorial[k];
    }
    std::array<Interval, OvalOrder + 1> majorant{};
    majorant[0] = Interval{1.0};
    for (std::size_t n = 1; n <= OvalOrder; ++n) {
        Interval sum{0.0};
        for (std::size_t k = 1; k <= std::min(n, cubic - 1); ++k) {
            sum = sum + Interval{static_cast<double>(k)} * angle[k] * majorant[n - k];
        }
        majorant[n] = sum * inverse.Of[n];
    }
    Interval chart{0.0};
    for (std::size_t j = 0; j < cubic; ++j) {
        chart = chart + radius[j] * majorant[OvalOrder - j];
    }
    std::array<Interval, 3> r{};
    for (std::size_t i = 0; i < r.size(); ++i) {
        const Interval conic = (magnitude(Interval{f.P[i]}) + magnitude(Interval{f.Q[i]})) *
                               inverse.Factorial[OvalOrder];
        const double bound = (i < 2 ? conic + chart : conic).GetUpper();
        r[i] = Interval{-bound, bound};
    }
    return r;
}

/// Whether the closed span lies within the knot span holding m, so that
/// the pcurve is one cubic polynomial over it (Bisect's spans start cut at
/// every knot; this checks it rather than assume it).
[[nodiscard]] bool WithinKnotSpan(const BasicBSplineCurve<IntervalScalar, 2>& c,
                                  const Interval& span, const double m)
{
    const std::size_t k = FindSpan(c.Knots, c.Degree, c.Poles.size(), m);
    return c.Knots[k] <= span.GetLower() && span.GetUpper() <= c.Knots[k + 1];
}

/// The cone-chart residual proof's data: only for a circle or an ellipse,
/// a cone, and a continuous polynomial cubic pcurve with simple interior
/// knots, as OvalResidualOf selects. The chart is analytic everywhere, its
/// apex included (only its inverse is singular there), so the composed
/// series holds on every span within a knot span.
[[nodiscard]] std::optional<ConeResidualFrame>
ConeResidualOf(const Curve& curve, const Surface& surface, const Curve2d& pcurve)
{
    const Cone* cone = surface.Target<Cone>();
    if (cone == nullptr) {
        return std::nullopt;
    }
    const std::optional<EnclosedOval> oval = EnclosedOvalOf(curve);
    const auto* spline = pcurve.Target<BSplineCurve2d>();
    if (!oval || spline == nullptr || spline->Degree != 3 || IsRational(*spline)) {
        return std::nullopt;
    }
    const Interval domain = Domain(*spline);
    for (std::size_t k = 1; k < spline->Knots.size(); ++k) {
        const double t = spline->Knots[k];
        // STEREON-LINT-ALLOW(epsilon): exact knot multiplicity, not a tolerance
        if (domain.GetLower() < t && t < domain.GetUpper() && t == spline->Knots[k - 1]) {
            return std::nullopt;
        }
    }
    const auto g = Enclosed(*cone);
    const std::array<IVec3, 3> f{g.XAxis, g.YAxis, Axis(g)};
    const auto local = [&](const IVec3& v) {
        return Guess(IVec3{Dot(f[0], v), Dot(f[1], v), Dot(f[2], v)});
    };
    const IVec3 offset = oval->Center - ToVec(g.Origin);
    ConeResidualFrame frame{local(offset),
                            local(oval->P),
                            local(oval->Q),
                            g.Radius.Value,
                            sin(g.SemiAngle).Value,
                            cos(g.SemiAngle).Value,
                            0.0,
                            0.0,
                            nullptr};
    const Interval slack = Length(offset - FrameTimes(f, frame.Center)) +
                           Length(oval->P - FrameTimes(f, frame.P)) +
                           Length(oval->Q - FrameTimes(f, frame.Q));
    double rows = 0.0;
    for (const IVec3& row : f) {
        Interval sum{0.0};
        for (const IVec3& column : f) {
            const Interval gram = Dot(row, column).Value;
            sum = sum + Interval{std::max(std::abs(gram.GetLower()), std::abs(gram.GetUpper()))};
        }
        rows = std::max(rows, sum.GetUpper());
    }
    frame.Scale = std::nextafter(std::sqrt(rows), Infinity);
    frame.Slack = slack.GetUpper();
    std::optional<SplineEnclosure<2>> enclosure = SplineEnclosureOf(*spline);
    if (!enclosure || !(std::isfinite(frame.Scale) && std::isfinite(frame.Slack))) {
        return std::nullopt;
    }
    frame.Spline = std::make_shared<const SplineEnclosure<2>>(std::move(*enclosure));
    return frame;
}

/// cos and sin over x by their Lipschitz bound about the middle c of x:
/// within |x - c| of the enclosed value at c. Tight for the narrow
/// intervals of a midpoint, and loose but valid over a span, where only
/// the remainder's coefficient, times s^6, takes it.
[[nodiscard]] std::array<Interval, 2> CosSinNear(const Interval& x)
{
    const double c = 0.5 * (x.GetLower() + x.GetUpper());
    const double reach = std::nextafter(std::max(c - x.GetLower(), x.GetUpper() - c), Infinity);
    const Interval wobble{-reach, reach};
    return {Intersection(Around(std::cos(c)) + wobble, Interval{-1.0, 1.0}),
            Intersection(Around(std::sin(c)) + wobble, Interval{-1.0, 1.0})};
}

/// Taylor coefficients [0, top] of cos(q) and sin(q), q a cubic given by
/// its raw derivatives, by OvalTrig's recurrence over plain intervals.
struct ConeTrig {
    std::array<Interval, OvalOrder + 1> Cos;
    std::array<Interval, OvalOrder + 1> Sin;
};

/// cos q and sin q to order `top`, with a_k the Taylor coefficients of q:
/// c_n = -(1/n) sum_k k a_k s_(n-k) and s_n = (1/n) sum_k k a_k c_(n-k),
/// from the enclosed values at the expansion point.
[[nodiscard]] ConeTrig ConeTrigOf(const std::array<Interval, 4>& q, const std::size_t top)
{
    const Reciprocals& inverse = ReciprocalsUpTo();
    ConeTrig r{};
    const auto [cosine, sine] = CosSinNear(q[0]);
    r.Cos[0] = cosine;
    r.Sin[0] = sine;
    const std::array<Interval, 3> rate{q[1], q[2], q[3] * Interval{0.5}};
    for (std::size_t n = 1; n <= top; ++n) {
        Interval sn{0.0};
        Interval cs{0.0};
        for (std::size_t k = 1; k <= std::min(n, rate.size()); ++k) {
            sn = sn + rate[k - 1] * r.Cos[n - k];
            cs = cs - rate[k - 1] * r.Sin[n - k];
        }
        r.Sin[n] = sn * inverse.Of[n];
        r.Cos[n] = cs * inverse.Of[n];
    }
    return r;
}

/// The cubic's radius R + v sin a and height v cos a as Taylor series,
/// from the pcurve's raw derivatives; zero above the third order.
struct ConeSlant {
    std::array<Interval, 4> Radius;
    std::array<Interval, 4> Height;
};

/// The radius and height series of a pcurve jet, its derivatives over
/// their factorials.
[[nodiscard]] ConeSlant ConeSlantOf(const ConeResidualFrame& f, const CurveJet<2>& q)
{
    const Reciprocals& inverse = ReciprocalsUpTo();
    ConeSlant r{};
    for (std::size_t j = 0; j < r.Radius.size(); ++j) {
        const Interval slant = q[j].Y.Value * inverse.Factorial[j];
        r.Radius[j] = j == 0 ? f.Radius + f.Sine * slant : f.Sine * slant;
        r.Height[j] = f.Cosine * slant;
    }
    return r;
}

/// The chart's local coordinates along the pcurve, Taylor coefficient k of
/// (rho cos u, rho sin u, v cos a): Cauchy products of the series.
[[nodiscard]] std::array<Interval, 3>
ConeChartCoefficient(const ConeSlant& slant, const ConeTrig& trig, const std::size_t k)
{
    Interval along{0.0};
    Interval across{0.0};
    for (std::size_t j = 0; j <= std::min(k, slant.Radius.size() - 1); ++j) {
        along = along + slant.Radius[j] * trig.Cos[k - j];
        across = across + slant.Radius[j] * trig.Sin[k - j];
    }
    return {along, across, k < slant.Height.size() ? slant.Height[k] : Interval{0.0}};
}

/// The bound over a span within one knot span, midpoint m, offsets s:
/// the residual's Taylor polynomial of the fifth order at m, every
/// coefficient the conic's less the chart's, plus the sixth coefficient
/// enclosed over the span times s^6 (Taylor's integral remainder, as
/// OvalResidualBound), each component bounded by its even part in s^2
/// and |s| times its odd part, both by Horner over s^2 in [0, max s^2]. The conic's coefficients at
/// m are Ĉ + P̂ cos m + Q̂ sin m and its derivatives, which repeat every four orders; the sixth over
/// the span is -(P̂ cos t + Q̂ sin t) / 6!.
[[nodiscard]] double ConeResidualBound(const ConeResidualFrame& f, const double m,
                                       const Interval& offset)
{
    const CurveJet<2> jet = f.Spline->JetAt(m);
    std::array<Interval, 4> at{};
    for (std::size_t k = 0; k < at.size(); ++k) {
        at[k] = jet[k].X.Value;
    }
    const ConeTrig trigAt = ConeTrigOf(at, OvalOrder - 1);
    const auto [cm, sm] = CosSinNear(Interval{m});
    const ConeSlant slantAt = ConeSlantOf(f, jet);
    const std::array<Interval, 3> remainder = ConeRemainder(f, jet, offset);
    std::array<std::array<Interval, 3>, OvalOrder> chart{};
    for (std::size_t k = 0; k < OvalOrder; ++k) {
        chart[k] = ConeChartCoefficient(slantAt, trigAt, k);
    }
    const Reciprocals& inverse = ReciprocalsUpTo();
    const double reach = std::max(std::abs(offset.GetLower()), std::abs(offset.GetUpper()));
    const Interval square{0.0, (Interval{reach} * Interval{reach}).GetUpper()};
    const auto magnitude = [](const Interval& x) {
        return std::max(std::abs(x.GetLower()), std::abs(x.GetUpper()));
    };
    std::array<Interval, 3> residual{};
    for (std::size_t i = 0; i < 3; ++i) {
        const Interval center{f.Center[i]};
        const Interval along{f.P[i]};
        const Interval across{f.Q[i]};
        const Interval turn = along * cm + across * sm; // c - C at m, and its 4th derivative
        const Interval rate = across * cm - along * sm; // c' at m, and its 5th derivative
        const std::array<Interval, OvalOrder> derivative{center + turn, rate, -turn,
                                                         -rate,         turn, rate};
        std::array<Interval, OvalOrder + 1> coefficient{};
        for (std::size_t k = 0; k < OvalOrder; ++k) {
            coefficient[k] = derivative[k] * inverse.Factorial[k] - chart[k][i];
        }
        coefficient[OvalOrder] = remainder[i];
        // The even and the odd part in w = s^2 >= 0, which keeps the signs
        // of the even terms that an interval Horner form in s loses: about
        // a factor 4 on the quartic error bump of an interpolant.
        Interval even = coefficient[OvalOrder];
        for (std::size_t k = OvalOrder; k >= 2; k -= 2) {
            even = coefficient[k - 2] + square * even;
        }
        Interval odd = coefficient[OvalOrder - 1];
        for (std::size_t k = OvalOrder - 1; k >= 3; k -= 2) {
            odd = coefficient[k - 2] + square * odd;
        }
        residual[i] = Interval{magnitude(even)} + Interval{reach} * Interval{magnitude(odd)};
    }
    Interval squares{0.0};
    for (const Interval& r : residual) {
        squares = squares + Squared(Interval{r.GetUpper()});
    }
    const double local = std::nextafter(std::sqrt(squares.GetUpper()), Infinity);
    return (Interval{f.Scale} * Interval{local} + Interval{f.Slack}).GetUpper();
}

/// The cone chart's bound over a span when it proves the target there;
/// nothing for no cone frame, a span not inside one knot span, or a bound
/// above the target, which the general forms then try.
[[nodiscard]] std::optional<double> ConeSpanBound(const ConeResidualFrame* cone,
                                                  const Interval& span, const double m,
                                                  const Interval& offset, const double target)
{
    if (cone == nullptr || !(span.GetLower() < m && m < span.GetUpper()) ||
        !WithinKnotSpan(cone->Spline->Derivs.front(), span, m)) {
        return std::nullopt;
    }
    const double upper = ConeResidualBound(*cone, m, offset);
    if (!(std::isfinite(upper) && upper <= target)) {
        return std::nullopt;
    }
    return upper;
}

/// What a span proves about |c(t) - S(p(t))| over it.
struct SpanBounds {
    /// A bound over the whole span: the smaller of the mean-value form's and
    /// the Taylor form's, the second only where the first misses the target.
    double Upper;
    /// A deviation that certainly occurs, at the midpoint: the least
    /// magnitude of f(m)'s enclosure. A witness that no certificate below it
    /// exists.
    double Witness;
};

/// Bounds on f(t) = c(t) - S(p(t)) over the span from its midpoint m, s = t - m.
///
/// The mean-value form, |f(m) + f'(span) s|, shrinks with the square of
/// the span. Where it misses the target, the Taylor form of the third order
/// with its remainder in integral form, which holds for vectors:
///     sum over k <= 3 of |f_k(m)| |s|^k + sup |f_4| |s|^4,
/// f_k = f^(k) / k!. The coefficients up to the third are evaluated at m,
/// where c and S(p) nearly cancel and their enclosures are tight; only the
/// remainder is enclosed over the span. That matters: f's derivatives are
/// differences of the curve's and the surface's, each varying over the
/// span by much more than their difference, so whichever order is enclosed
/// over the span carries that variation. Enclosing the third, as the form
/// of issue #155 first did, left a remainder of about 0.5 r^4 on the
/// ellipse's fitted pcurve, just over the target at a knot span's width, and
/// every knot span was halved; with the fourth enclosed, a knot span
/// certifies whole. Valid where c and S(p) are four times differentiable
/// over the span: within one polynomial piece of each B-spline curve, which
/// Bisect's seeding at the knots guarantees, and on a B-spline surface
/// within one knot span each way, which SmoothOver decides. A span whose
/// pcurve reaches another knot span has the mean-value form alone.
[[nodiscard]] SpanBounds BoundsOver(const CurveTrace& c, const PcurveTrace& p,
                                    const SurfaceTrace& s, const Interval& span,
                                    const double target, const OvalResidualFrame* oval,
                                    const ConeResidualFrame* cone)
{
    constexpr auto order = static_cast<std::size_t>(TaylorOrder);
    const double m = 0.5 * (span.GetLower() + span.GetUpper());
    const Interval offset = OffsetOver(span, m);
    if (const std::optional<double> upper = ConeSpanBound(cone, span, m, offset, target)) {
        return {*upper, 0.0};
    }
    const SpanJets<2> pcurve = p.Jets(span);
    const SpanJets<3> curve = c.Jets(span);
    if (oval != nullptr && span.GetLower() < m && m < span.GetUpper()) {
        const double upper = OvalResidualBound(*oval, curve, pcurve, offset);
        if (std::isfinite(upper) && upper <= target) {
            // An upper bound is sufficient; only the general path needs a
            // lower witness when it cannot certify the whole span.
            return {upper, 0.0};
        }
    }
    const CurveJet<3> curveAt = Coefficients(curve.AtMidpoint);
    const CurveJet<2> pcurveAt = Coefficients(pcurve.AtMidpoint);
    const CurveJet<2> pcurveOver = Coefficients(pcurve.Over);
    // The higher partials are asked for at once where the surface has them:
    // the mean-value form alone seldom meets the target there, and asking
    // twice would enclose the lower ones twice (ADR-0066).
    const bool smooth = s.HasTaylor || (s.SmoothOver && s.SmoothOver(ToPoint(pcurveOver[0])));
    const SurfaceJet at = s.Jet(ToPoint(pcurveAt[0]), smooth ? TaylorOrder - 1 : 0);
    const IVec3 f0 = curveAt[0] - ToVec(at.Point);
    const CurveJet<3> curveOver = Coefficients(curve.Over);
    const SurfaceJet over = s.Jet(ToPoint(pcurveOver[0]), smooth ? TaylorOrder : 1);
    const IVec3 slope = curveOver[1] - (over.Partial[1][0] * pcurveOver[1].X +
                                        over.Partial[0][1] * pcurveOver[1].Y);
    SpanBounds bounds{Length(f0 + slope * IntervalScalar{offset}).GetUpper(),
                      Length(f0).GetLower()};
    if (bounds.Upper <= target || !smooth) {
        return bounds;
    }
    const std::array<IVec3, TaylorOrder + 1> surfaceAt = Composed(at, pcurveAt, 1, order - 1);
    const IVec3 remainder = curveOver[order] - Composed(over, pcurveOver, order, order)[order];
    const Interval reach{std::max(std::abs(offset.GetLower()), std::abs(offset.GetUpper()))};
    Interval taylor{Length(f0).GetUpper()};
    Interval power{1.0};
    for (std::size_t k = 1; k <= order; ++k) {
        power = power * reach;
        const IVec3 fk = k < order ? curveAt[k] - surfaceAt[k] : remainder;
        taylor = taylor + Interval{Length(fk).GetUpper()} * power;
    }
    bounds.Upper = std::min(bounds.Upper, taylor.GetUpper());
    return bounds;
}

/// Whether a B-spline pcurve's poles all lie in the box, and so the curve: its
/// weights are positive, which its trace requires. False for any other curve.
[[nodiscard]] bool PolesWithin(const Curve2d& pcurve, const Box2& box)
{
    const auto* spline = pcurve.Target<BSplineCurve2d>();
    return spline != nullptr &&
           std::ranges::all_of(spline->Poles, [&](const Point2& p) { return Contains(box, p); });
}

/// Whether the pcurve stays in a B-spline surface's domain over the range: at
/// once when its poles do, otherwise by enclosing it over pieces halved until each lies within the
/// domain widened by 2^-40 of its width, which covers the enclosures' rounding at a pcurve along an
/// edge. Beyond its domain the surface has no point, so a bound would speak of nothing. False when
/// a piece is certainly outside, or cannot be settled within the budget. True for any other
/// surface: their charts are defined everywhere.
[[nodiscard]] bool StaysInDomain(const Curve2d& pcurve, const PcurveTrace& p,
                                 const Surface& surface, const Interval& range)
{
    const auto* patch = surface.Target<BSplineSurface>();
    if (patch == nullptr) {
        return true;
    }
    constexpr std::size_t budget = std::size_t{1} << 16;
    const Box2 domain = Domain(*patch);
    const Box2 widened{Inflated(domain.X, 0x1p-40 * Width(domain.X)),
                       Inflated(domain.Y, 0x1p-40 * Width(domain.Y))};
    if (PolesWithin(pcurve, widened)) {
        return true;
    }
    std::vector<Interval> work{range};
    for (const double b : p.Breaks) {
        if (work.back().GetLower() < b && b < work.back().GetUpper()) {
            const Interval whole = work.back();
            work.back() = Interval{whole.GetLower(), b};
            work.emplace_back(b, whole.GetUpper());
        }
    }
    for (std::size_t pieces = 0; !work.empty(); ++pieces) {
        const Interval span = work.back();
        work.pop_back();
        const SpanJets<2> jets = p.Jets(span);
        if (Contains(widened.X, jets.Over[0].X.Value) &&
            Contains(widened.Y, jets.Over[0].Y.Value)) {
            continue;
        }
        const double m = 0.5 * (span.GetLower() + span.GetUpper());
        const bool outside = !Intersects(widened.X, jets.AtMidpoint[0].X.Value) ||
                             !Intersects(widened.Y, jets.AtMidpoint[0].Y.Value);
        if (outside || pieces >= budget || !(span.GetLower() < m && m < span.GetUpper())) {
            return false;
        }
        work.emplace_back(span.GetLower(), m);
        work.emplace_back(m, span.GetUpper());
    }
    return true;
}

/// The breaks of either operand strictly inside the range, sorted, without
/// repeats: the seams of the starting spans.
[[nodiscard]] std::vector<double> BreaksWithin(const CurveTrace& c, const PcurveTrace& p,
                                               const Interval& range)
{
    std::vector<double> breaks;
    for (const std::vector<double>* list : {&c.Breaks, &p.Breaks}) {
        for (const double b : *list) {
            if (range.GetLower() < b && b < range.GetUpper()) {
                breaks.push_back(b);
            }
        }
    }
    std::ranges::sort(breaks);
    breaks.erase(std::ranges::unique(breaks).begin(), breaks.end());
    return breaks;
}

[[nodiscard]] std::string Number(const double x)
{
    std::array<char, 32> buffer{};
    const std::to_chars_result r = std::to_chars(buffer.data(), buffer.data() + buffer.size(), x);
    return std::string(buffer.data(), r.ptr);
}

/// Spans bisected until each is within the target, starting from the range
/// cut at every break of the curve and the pcurve, so that each span lies
/// in one polynomial piece of both and the Taylor form holds on it; each
/// span's bound is the smaller of that form's and the mean-value form's,
/// both rigorous. A stack, so the memory stays logarithmic in the number of
/// spans of each starting piece. A span whose midpoint deviates by
/// more than the target for certain ends the search at once: no
/// subdivision can certify what a point already refutes. A span that can
/// no longer be split (its midpoint is one of its ends) or the budget
/// running out ends it too, which is where a target below the rounding of
/// the enclosures leads.
[[nodiscard]] Result<DeviationCertificate>
Bisect(const CurveTrace& c, const PcurveTrace& p, const SurfaceTrace& s, const Interval& range,
       const double target, const OvalResidualFrame* oval, const ConeResidualFrame* cone)
{
    STEREON_PROFILE_SCOPE("Deviation: subdivide");
    constexpr std::size_t SpanBudget = std::size_t{1} << 18;
    // The starting pieces, pushed last first so that the first is checked
    // first, as when the range was one piece.
    std::vector<double> cuts = BreaksWithin(c, p, range);
    cuts.insert(cuts.begin(), range.GetLower());
    cuts.push_back(range.GetUpper());
    STEREON_PROFILE_COUNTER("Deviation starting spans", cuts.size() - 1);
    std::vector<Interval> work;
    for (std::size_t k = cuts.size() - 1; k > 0; --k) {
        work.emplace_back(cuts[k - 1], cuts[k]);
    }
    DeviationCertificate certificate;
    std::size_t spans = 0;
    for (; !work.empty(); ++spans) {
        const Interval span = work.back();
        work.pop_back();
        const SpanBounds local = BoundsOver(c, p, s, span, target, oval, cone);
        if (local.Upper <= target) {
            certificate.Bound = std::max(certificate.Bound, local.Upper);
            ++certificate.Spans;
            continue;
        }
        const double m = 0.5 * (span.GetLower() + span.GetUpper());
        if (local.Witness > target) {
            STEREON_PROFILE_COUNTER("Deviation visited spans", spans + 1);
            STEREON_PROFILE_COUNTER("Deviation accepted spans", certificate.Spans);
            STEREON_PROFILE_COUNTER("Deviation split spans", spans - certificate.Spans);
            STEREON_PROFILE_COUNTER("Deviation outcome", 1); // witnessed violation
            return Fail(ErrorCode::CertificationFailed,
                        "CertifyDeviation: at t = " + Number(m) + " the deviation is at least " +
                            Number(local.Witness) + " mm, above the target " + Number(target) +
                            " mm");
        }
        if (spans >= SpanBudget || !(span.GetLower() < m && m < span.GetUpper())) {
            STEREON_PROFILE_COUNTER("Deviation visited spans", spans + 1);
            STEREON_PROFILE_COUNTER("Deviation accepted spans", certificate.Spans);
            STEREON_PROFILE_COUNTER("Deviation split spans", spans - certificate.Spans);
            STEREON_PROFILE_COUNTER("Deviation outcome", spans >= SpanBudget ? 2 : 3);
            return Fail(ErrorCode::CertificationFailed,
                        "CertifyDeviation: over [" + Number(span.GetLower()) + ", " +
                            Number(span.GetUpper()) + "] the deviation is bounded by " +
                            Number(local.Upper) + " mm, above the target " + Number(target) +
                            " mm, after " + Number(static_cast<double>(spans)) + " spans");
        }
        work.emplace_back(m, span.GetUpper());
        work.emplace_back(span.GetLower(), m);
    }
    STEREON_PROFILE_COUNTER("Deviation visited spans", spans);
    STEREON_PROFILE_COUNTER("Deviation accepted spans", certificate.Spans);
    STEREON_PROFILE_COUNTER("Deviation split spans", spans - certificate.Spans);
    STEREON_PROFILE_COUNTER("Deviation outcome", 0); // success
    return certificate;
}

// --- The closed-form certificate ------------------------------------------

/// A curve in space of the form K0 + Kc cos t + Ks sin t + Kt t, with each
/// coefficient enclosed: what lines, circles and ellipses are, and what a
/// plane composed with any of their plane forms is, and a cylinder composed
/// with a ruling or a unit-speed turn, or other elementary surfaces along
/// their eligible unit-speed chart sections. The deviation of two such curves is
/// the same form in the coefficient differences, so a bound over a whole
/// range needs no subdivision: the analytic identity the generic
/// mean-value forms rediscover span by span (issue #155) is used directly.
struct TrigForm {
    IVec3 Constant;
    IVec3 Cosine;
    IVec3 Sine;
    IVec3 Linear;
};

[[nodiscard]] IVec3 ToVector(const IPoint3& p)
{
    return {p.X, p.Y, p.Z};
}

[[nodiscard]] std::optional<TrigForm> TrigFormOf(const Curve& curve)
{
    if (const Line* line = curve.Target<Line>()) {
        const BasicLine<IntervalScalar, 3> l = Enclosed(*line);
        return TrigForm{ToVector(l.Origin), {}, {}, l.Direction};
    }
    if (const Circle* circle = curve.Target<Circle>()) {
        const BasicCircle<IntervalScalar, 3> c = Enclosed(*circle);
        return TrigForm{ToVector(c.Center), c.Radius * c.XAxis, c.Radius * c.YAxis, {}};
    }
    if (const Ellipse* ellipse = curve.Target<Ellipse>()) {
        const BasicEllipse<IntervalScalar, 3> e = Enclosed(*ellipse);
        return TrigForm{ToVector(e.Center), e.MajorRadius * e.XAxis, e.MinorRadius * e.YAxis, {}};
    }
    return std::nullopt;
}

/// The plane curve as K0 + Kc cos t + Ks sin t + Kt t in the plane.
struct PlaneTrigForm {
    IVec2 Constant;
    IVec2 Cosine;
    IVec2 Sine;
    IVec2 Linear;
};

[[nodiscard]] std::optional<PlaneTrigForm> PlaneTrigFormOf(const Curve2d& pcurve)
{
    if (const Line2d* line = pcurve.Target<Line2d>()) {
        const BasicLine<IntervalScalar, 2> l = Enclosed(*line);
        return PlaneTrigForm{{l.Origin.X, l.Origin.Y}, {}, {}, l.Direction};
    }
    if (const Circle2d* circle = pcurve.Target<Circle2d>()) {
        const BasicCircle<IntervalScalar, 2> c = Enclosed(*circle);
        return PlaneTrigForm{{c.Center.X, c.Center.Y}, c.Radius * c.XAxis, c.Radius * c.YAxis, {}};
    }
    if (const Ellipse2d* ellipse = pcurve.Target<Ellipse2d>()) {
        const BasicEllipse<IntervalScalar, 2> e = Enclosed(*ellipse);
        return PlaneTrigForm{
            {e.Center.X, e.Center.Y}, e.MajorRadius * e.XAxis, e.MinorRadius * e.YAxis, {}};
    }
    return std::nullopt;
}

/// The plane O + u X + v Y along a plane curve: affine, so each coefficient
/// maps through the plane's axes.
[[nodiscard]] TrigForm OnPlane(const Plane& plane, const PlaneTrigForm& p)
{
    const BasicPlane<IntervalScalar> s = Enclosed(plane);
    const auto map = [&s](const IVec2& w) { return w.X * s.XAxis + w.Y * s.YAxis; };
    return {ToVector(s.Origin) + map(p.Constant), map(p.Cosine), map(p.Sine), map(p.Linear)};
}

/// The cylinder O + R (cos u X + sin u Y) + v A along a line (u0 + a t,
/// v0 + b t) of its parameter plane, when that is of the form: a ruling,
/// a = 0, is O + R (cos u0 X + sin u0 Y) + v0 A + b t A; a unit-speed turn,
/// a = +-1 and b = 0, is O + v0 A + R (cos u0 X + sin u0 Y) cos t
/// + a R (cos u0 Y - sin u0 X) sin t. Other lines are helices, not of the
/// form, and are left to the generic certificate.
[[nodiscard]] std::optional<TrigForm> OnCylinder(const Cylinder& cylinder, const Line2d& line)
{
    const double a = line.Direction.X;
    const double b = line.Direction.Y;
    const BasicCylinder<IntervalScalar> s = Enclosed(cylinder);
    const IVec3 axis = Axis(s);
    const IntervalScalar u0{line.Origin.X};
    const IntervalScalar v0{line.Origin.Y};
    const IntervalScalar c = cos(u0);
    const IntervalScalar n = sin(u0);
    const IVec3 radial = s.Radius * (c * s.XAxis + n * s.YAxis);
    if (a == 0.0) { // STEREON-LINT-ALLOW(epsilon): the exact form, not a tolerance
        return TrigForm{ToVector(s.Origin) + radial + v0 * axis, {}, {}, IntervalScalar{b} * axis};
    }
    if ((a == 1.0 || a == -1.0) && b == 0.0) { // STEREON-LINT-ALLOW(epsilon): the exact form
        const IVec3 turned = s.Radius * (c * s.YAxis - n * s.XAxis);
        return TrigForm{ToVector(s.Origin) + v0 * axis, radial, IntervalScalar{a} * turned, {}};
    }
    return std::nullopt;
}

/// Rotate the coefficient vectors of K0 + U cos(theta) + V sin(theta)
/// by the actual pcurve's phase and signed unit rate.
[[nodiscard]] TrigForm UnitTurn(const IVec3& origin, const IVec3& u, const IVec3& v,
                                const IntervalScalar& phase, const double sense)
{
    const IntervalScalar c = cos(phase);
    const IntervalScalar s = sin(phase);
    return {origin, c * u + s * v, IntervalScalar{sense} * (c * v - s * u), {}};
}

/// A sphere at constant latitude v0 along u = u0 + a t, a = +-1.
/// Angle addition gives S(p(t)) = C + R sin(v0) A + Kc cos(t) + Ks sin(t),
/// where Kc = R cos(v0) (cos(u0) X + sin(u0) Y) and
/// Ks = a R cos(v0) (cos(u0) Y - sin(u0) X). Enclose the coefficients
/// of the supplied pcurve, not the closest point of the implicit sphere.
/// Other parameter rates or nonconstant latitude keep the generic proof.
[[nodiscard]] std::optional<TrigForm> OnSphere(const Sphere& sphere, const Line2d& line)
{
    const double a = line.Direction.X;
    const double b = line.Direction.Y;
    if ((a == 1.0 || a == -1.0) && b == 0.0) { // STEREON-LINT-ALLOW(epsilon): the exact form
        const BasicSphere<IntervalScalar> s = Enclosed(sphere);
        const IntervalScalar u0{line.Origin.X};
        const IntervalScalar v0{line.Origin.Y};
        const IntervalScalar c = cos(u0);
        const IntervalScalar n = sin(u0);
        const IntervalScalar radius = s.Radius * cos(v0);
        const IVec3 radial = radius * (c * s.XAxis + n * s.YAxis);
        const IVec3 turned = radius * (c * s.YAxis - n * s.XAxis);
        const IVec3 center = ToVector(s.Center) + (s.Radius * sin(v0)) * Axis(s);
        return TrigForm{center, radial, IntervalScalar{a} * turned, {}};
    }
    if (a == 0.0 && (b == 1.0 || b == -1.0)) { // STEREON-LINT-ALLOW(epsilon): the exact form
        const BasicSphere<IntervalScalar> s = Enclosed(sphere);
        const IntervalScalar u0{line.Origin.X};
        const IVec3 radial = s.Radius * (cos(u0) * s.XAxis + sin(u0) * s.YAxis);
        return UnitTurn(ToVector(s.Center), radial, s.Radius * Axis(s),
                        IntervalScalar{line.Origin.Y}, b);
    }
    return std::nullopt;
}

/// A cone at constant v is a parallel; at constant u its ruling is
/// affine in v. The formula uses the cone's actual slant-height chart.
[[nodiscard]] std::optional<TrigForm> OnCone(const Cone& cone, const Line2d& line)
{
    const double a = line.Direction.X;
    const double b = line.Direction.Y;
    const BasicCone<IntervalScalar> s = Enclosed(cone);
    const IntervalScalar u0{line.Origin.X};
    const IntervalScalar v0{line.Origin.Y};
    const IntervalScalar sn = sin(s.SemiAngle);
    const IntervalScalar cs = cos(s.SemiAngle);
    const IVec3 axis = Axis(s);
    const IntervalScalar radius = s.Radius + v0 * sn;
    const IVec3 origin = ToVector(s.Origin) + (v0 * cs) * axis;
    if ((a == 1.0 || a == -1.0) && b == 0.0) { // STEREON-LINT-ALLOW(epsilon): the exact form
        return UnitTurn(origin, radius * s.XAxis, radius * s.YAxis, u0, a);
    }
    if (a == 0.0) { // STEREON-LINT-ALLOW(epsilon): the exact form
        const IVec3 radial = cos(u0) * s.XAxis + sin(u0) * s.YAxis;
        const IVec3 direction = IntervalScalar{b} * (sn * radial + cs * axis);
        return TrigForm{origin + radius * radial, {}, {}, direction};
    }
    return std::nullopt;
}

/// A ring torus has parallel and meridian circles. Horn and spindle
/// configurations retain the generic proof, including singular charts.
[[nodiscard]] std::optional<TrigForm> OnTorus(const Torus& torus, const Line2d& line)
{
    if (torus.MajorRadius <= torus.MinorRadius) {
        return std::nullopt;
    }
    const double a = line.Direction.X;
    const double b = line.Direction.Y;
    const BasicTorus<IntervalScalar> s = Enclosed(torus);
    const IntervalScalar u0{line.Origin.X};
    const IntervalScalar v0{line.Origin.Y};
    const IVec3 axis = Axis(s);
    if ((a == 1.0 || a == -1.0) && b == 0.0) { // STEREON-LINT-ALLOW(epsilon): the exact form
        const IntervalScalar radius = s.MajorRadius + s.MinorRadius * cos(v0);
        const IVec3 origin = ToVector(s.Center) + (s.MinorRadius * sin(v0)) * axis;
        return UnitTurn(origin, radius * s.XAxis, radius * s.YAxis, u0, a);
    }
    if (a == 0.0 && (b == 1.0 || b == -1.0)) { // STEREON-LINT-ALLOW(epsilon): the exact form
        const IVec3 radial = cos(u0) * s.XAxis + sin(u0) * s.YAxis;
        return UnitTurn(ToVector(s.Center) + s.MajorRadius * radial, s.MinorRadius * radial,
                        s.MinorRadius * axis, v0, b);
    }
    return std::nullopt;
}

/// Ellipsoid parallels and meridians are ellipses with their coefficient
/// vectors determined by the fixed chart coordinate, not by projection.
[[nodiscard]] std::optional<TrigForm> OnEllipsoid(const Ellipsoid& ellipsoid, const Line2d& line)
{
    const double a = line.Direction.X;
    const double b = line.Direction.Y;
    const BasicEllipsoid<IntervalScalar> s = Enclosed(ellipsoid);
    const IntervalScalar u0{line.Origin.X};
    const IntervalScalar v0{line.Origin.Y};
    const IVec3 axis = s.C * Axis(s);
    const IVec3 x = s.A * s.XAxis;
    const IVec3 y = s.B * s.YAxis;
    if ((a == 1.0 || a == -1.0) && b == 0.0) { // STEREON-LINT-ALLOW(epsilon): the exact form
        const IntervalScalar latitude = cos(v0);
        return UnitTurn(ToVector(s.Center) + sin(v0) * axis, latitude * x, latitude * y, u0, a);
    }
    if (a == 0.0 && (b == 1.0 || b == -1.0)) { // STEREON-LINT-ALLOW(epsilon): the exact form
        return UnitTurn(ToVector(s.Center), cos(u0) * x + sin(u0) * y, axis, v0, b);
    }
    return std::nullopt;
}

[[nodiscard]] std::optional<TrigForm> TrigFormOf(const Surface& surface, const Curve2d& pcurve)
{
    if (const Plane* plane = surface.Target<Plane>()) {
        if (const std::optional<PlaneTrigForm> p = PlaneTrigFormOf(pcurve)) {
            return OnPlane(*plane, *p);
        }
        return std::nullopt;
    }
    if (const Cylinder* cylinder = surface.Target<Cylinder>()) {
        if (const Line2d* line = pcurve.Target<Line2d>()) {
            return OnCylinder(*cylinder, *line);
        }
    }
    if (const Line2d* line = pcurve.Target<Line2d>()) {
        if (const Sphere* sphere = surface.Target<Sphere>()) {
            return OnSphere(*sphere, *line);
        }
        if (const Cone* cone = surface.Target<Cone>()) {
            return OnCone(*cone, *line);
        }
        if (const Torus* torus = surface.Target<Torus>()) {
            return OnTorus(*torus, *line);
        }
        if (const Ellipsoid* ellipsoid = surface.Target<Ellipsoid>()) {
            return OnEllipsoid(*ellipsoid, *line);
        }
    }
    return std::nullopt;
}

/// An upper bound on sup_t |a cos t + b sin t|, the largest singular value
/// of the 3 x 2 matrix [a b]: the root of the larger eigenvalue of its Gram
/// matrix, (p + q) / 2 + sqrt(((p - q) / 2)^2 + r^2) with p = a.a, q = b.b
/// and r = a.b. Every operation is enclosed and every root rounded up, so
/// the result bounds it for every a and b in their enclosures. It is
/// |a| exactly when a and b are orthogonal and of one length, as when a
/// circle runs a set distance off a parallel or at a phase error along it,
/// where |a| + |b| is twice that.
[[nodiscard]] double TurnBound(const IVec3& a, const IVec3& b)
{
    Interval p{0.0};
    Interval q{0.0};
    Interval r{0.0};
    for (const auto& [x, y] : {std::pair{a.X, b.X}, std::pair{a.Y, b.Y}, std::pair{a.Z, b.Z}}) {
        p = p + Squared(x.Value);
        q = q + Squared(y.Value);
        r = r + x.Value * y.Value;
    }
    const Interval half{0.5};
    const Interval spread = Squared((p - q) * half) + Squared(r);
    const double root = std::nextafter(std::sqrt(spread.GetUpper()), Infinity);
    const Interval largest = (p + q) * half + Interval{root};
    return std::nextafter(std::sqrt(std::max(0.0, largest.GetUpper())), Infinity);
}

/// A bound on sup |c(t) - S(p(t))| over the range when both sides are trig
/// forms: |dK0| + |dKc| + |dKs| + |dKt| max |t|, every term rounded up,
/// since |cos t| and |sin t| are at most 1. Where that misses the target,
/// the cosine and sine terms are bounded together instead (TurnBound),
/// which can be up to sqrt(2) times smaller, and twice as small for a
/// circle a set distance off its parallel; the bound that passes as it did
/// keeps its value. Nothing when either side is not of the form.
[[nodiscard]] std::optional<double> ClosedFormBound(const Curve& curve, const Surface& surface,
                                                    const Curve2d& pcurve, const Interval& range,
                                                    const double target)
{
    const std::optional<TrigForm> c = TrigFormOf(curve);
    if (!c) {
        return std::nullopt;
    }
    const std::optional<TrigForm> s = TrigFormOf(surface, pcurve);
    if (!s) {
        return std::nullopt;
    }
    const double reach = std::max(std::abs(range.GetLower()), std::abs(range.GetUpper()));
    const IVec3 cosine = c->Cosine - s->Cosine;
    const IVec3 sine = c->Sine - s->Sine;
    const Interval constant{Length(c->Constant - s->Constant).GetUpper()};
    const Interval linear = Interval{Length(c->Linear - s->Linear).GetUpper()} * Interval{reach};
    const Interval total =
        constant + Interval{Length(cosine).GetUpper()} + Interval{Length(sine).GetUpper()} + linear;
    if (total.GetUpper() <= target) {
        return total.GetUpper();
    }
    const Interval together = constant + Interval{TurnBound(cosine, sine)} + linear;
    return std::min(total.GetUpper(), together.GetUpper());
}

// --- Homogeneous Bernstein residual for rational single-span operands ----

using ResidualBernstein = std::vector<Interval>;
using HomogeneousBernstein = std::array<ResidualBernstein, 4>;

/// Limit the direct coefficient proof to small composed degrees.
constexpr std::size_t ResidualDegreeLimit = 40;

/// Exact binomial coefficients for n<=40, computed in binary64 with
/// integer intermediates below 2^53; divisions are exact integers.
[[nodiscard]] double ResidualChoose(const std::size_t n, const std::size_t k)
{
    double value = 1.0;
    const auto count = std::min(k, n - k);
    for (std::size_t i = 0; i < count; ++i) {
        value = value * static_cast<double>(n - i) / static_cast<double>(i + 1);
    }
    return value;
}

/// Bernstein product; every coefficient operation is outward-rounded.
[[nodiscard]] ResidualBernstein ResidualProduct(const ResidualBernstein& a,
                                                const ResidualBernstein& b)
{
    const auto p = a.size() - 1;
    const auto q = b.size() - 1;
    ResidualBernstein result(p + q + 1, Interval{0.0});
    for (std::size_t i = 0; i <= p; ++i) {
        for (std::size_t j = 0; j <= q; ++j) {
            const double n = ResidualChoose(p, i) * ResidualChoose(q, j);
            const Interval scale = Interval{n} / Interval{ResidualChoose(p + q, i + j)};
            result[i + j] = result[i + j] + a[i] * b[j] * scale;
        }
    }
    return result;
}

/// Difference of equal-degree Bernstein coefficient arrays.
[[nodiscard]] ResidualBernstein ResidualDifference(const ResidualBernstein& a,
                                                   const ResidualBernstein& b)
{
    ResidualBernstein result;
    for (std::size_t i = 0; i < a.size(); ++i) {
        result.push_back(a[i] - b[i]);
    }
    return result;
}

/// A clamped, single-span spline over its own parameter interval.
[[nodiscard]] bool ResidualBezier(const std::vector<double>& knots, const int degree,
                                  const std::size_t count, const Interval& domain)
{
    const auto n = static_cast<std::size_t>(degree) + 1;
    if (count != n || knots.size() != 2 * n || !domain.IsBounded() || Width(domain) <= 0.0) {
        return false;
    }
    return std::ranges::count(knots, domain.GetLower()) == static_cast<std::ptrdiff_t>(n) &&
           std::ranges::count(knots, domain.GetUpper()) == static_cast<std::ptrdiff_t>(n);
}

/// Curve homogeneous Bernstein coordinates, with weight in slot three.
template <std::size_t D>
[[nodiscard]] HomogeneousBernstein ResidualCurve(const BasicBSplineCurve<double, D>& c)
{
    HomogeneousBernstein h;
    for (std::size_t i = 0; i < c.Poles.size(); ++i) {
        const Interval w{c.Weights.empty() ? 1.0 : c.Weights[i]};
        for (std::size_t k = 0; k < D; ++k) {
            h[k].push_back(w * Interval{c.Poles[i][k]});
        }
        h[3].push_back(w);
    }
    return h;
}

/// Homogeneous image of a rational parameter curve under an affine plane.
[[nodiscard]] HomogeneousBernstein ResidualPlane(const Plane& plane, const HomogeneousBernstein& uv)
{
    HomogeneousBernstein h;
    h[3] = uv[3];
    for (std::size_t k = 0; k < 3; ++k) {
        for (std::size_t i = 0; i < uv[3].size(); ++i) {
            const Interval p = Interval{plane.Origin[k]} * uv[3][i];
            const Interval u = Interval{plane.XAxis[k]} * uv[0][i];
            const Interval v = Interval{plane.YAxis[k]} * uv[1][i];
            h[k].push_back(p + u + v);
        }
    }
    return h;
}

/// Evaluate a homogeneous Bernstein basis B_i^p(U/W) W^p.
/// This is C(p,i) U^i (W-U)^(p-i), without interval division.
[[nodiscard]] ResidualBernstein ResidualBasis(const ResidualBernstein& u,
                                              const ResidualBernstein& w, const std::size_t p,
                                              const std::size_t i)
{
    const auto complement = ResidualDifference(w, u);
    ResidualBernstein result{Interval{ResidualChoose(p, i)}};
    for (std::size_t j = 0; j < p; ++j) {
        result = ResidualProduct(result, j < i ? u : complement);
    }
    return result;
}

/// Admit only an original unit-square Bezier patch and a parameter curve
/// whose Cartesian poles lie within that square. Positive pcurve weights
/// then prove its entire image remains in the original chart.
[[nodiscard]] bool ResidualPatch(const BSplineSurface& s, const BSplineCurve2d& p,
                                 const std::size_t spaceDegree)
{
    const Interval unit{0.0, 1.0};
    const auto degree = static_cast<std::size_t>(p.Degree * (s.DegreeU + s.DegreeV));
    if (degree + spaceDegree > ResidualDegreeLimit) {
        return false;
    }
    const bool u = ResidualBezier(s.KnotsU, s.DegreeU, PoleCountU(s), unit);
    const bool v = ResidualBezier(s.KnotsV, s.DegreeV, PoleCountV(s), unit);
    const auto inside = [&](const Point2& x) { return Contains(unit, x.X) && Contains(unit, x.Y); };
    return u && v && std::ranges::all_of(p.Poles, inside);
}

/// Compose the original homogeneous tensor patch with the original
/// parameter curve, in Bernstein form. Both rational denominators are
/// retained, and the result is scaled by W_p^(p+q).
[[nodiscard]] HomogeneousBernstein ResidualSurface(const BSplineSurface& s,
                                                   const HomogeneousBernstein& uv)
{
    const auto net = HomogeneousOf(s);
    const auto p = static_cast<std::size_t>(s.DegreeU);
    const auto q = static_cast<std::size_t>(s.DegreeV);
    const auto degree = (uv[3].size() - 1) * (p + q);
    HomogeneousBernstein h;
    for (auto& coordinate : h) {
        coordinate.resize(degree + 1, Interval{0.0});
    }
    for (std::size_t i = 0; i <= p; ++i) {
        const auto u = ResidualBasis(uv[0], uv[3], p, i);
        for (std::size_t j = 0; j <= q; ++j) {
            const auto v = ResidualBasis(uv[1], uv[3], q, j);
            const auto basis = ResidualProduct(u, v);
            const auto& pole = net.Poles[i * (q + 1) + j];
            for (std::size_t k = 0; k < h.size(); ++k) {
                for (std::size_t l = 0; l < basis.size(); ++l) {
                    h[k][l] = h[k][l] + pole[k] * basis[l];
                }
            }
        }
    }
    return h;
}

/// Bound C-S = (N_c W_s - N_s W_c)/(W_c W_s) using the convex hull
/// of the cross-multiplied Bernstein residual and a strict weight bound.
[[nodiscard]] std::optional<double> ResidualBound(const HomogeneousBernstein& c,
                                                  const HomogeneousBernstein& s)
{
    const auto w = ResidualProduct(c[3], s[3]);
    double lower = Infinity;
    for (const auto& coefficient : w) {
        lower = std::min(lower, coefficient.GetLower());
    }
    if (!(lower > 0.0) || !std::isfinite(lower)) {
        return std::nullopt;
    }
    std::array<ResidualBernstein, 3> residual;
    for (std::size_t k = 0; k < residual.size(); ++k) {
        residual[k] = ResidualDifference(ResidualProduct(c[k], s[3]), ResidualProduct(s[k], c[3]));
    }
    double bound = 0.0;
    for (std::size_t i = 0; i < w.size(); ++i) {
        const IVec3 r{IntervalScalar{residual[0][i]}, IntervalScalar{residual[1][i]},
                      IntervalScalar{residual[2][i]}};
        bound = std::max(bound, (Length(r) / Interval{lower}).GetUpper());
    }
    return std::isfinite(bound) ? std::optional<double>{bound} : std::nullopt;
}

/// Select the exact homogeneous composition for an eligible rational pair.
[[nodiscard]] std::optional<HomogeneousBernstein>
ResidualImage(const Surface& surface, const BSplineCurve2d& p, const std::size_t spaceDegree)
{
    const auto uv = ResidualCurve(p);
    if (const auto* plane = surface.Target<Plane>()) {
        return ResidualPlane(*plane, uv);
    }
    const auto* patch = surface.Target<BSplineSurface>();
    if (patch && ResidualPatch(*patch, p, spaceDegree)) {
        return ResidualSurface(*patch, uv);
    }
    return std::nullopt;
}

/// Whether every weight is finite and positive (vacuously, for none): the
/// residual's enclosures start from Interval{w}, which a NaN would break,
/// and its denominator bound needs positive weights.
[[nodiscard]] bool ResidualWeights(const std::vector<double>& weights)
{
    return std::ranges::all_of(weights, [](const double w) { return std::isfinite(w) && w > 0.0; });
}

/// A whole-domain proof also holds on every requested subrange. This
/// optimization is attempted only for rational operands with finite
/// positive weights; polynomial certification keeps its existing code
/// path, and other weights are left to the trace, which refuses them.
[[nodiscard]] std::optional<double> RationalBezierBound(const Curve& curve, const Surface& surface,
                                                        const Curve2d& pcurve)
{
    const auto* c = curve.Target<BSplineCurve>();
    const auto* p = pcurve.Target<BSplineCurve2d>();
    if (!c || !p || (!IsRational(*c) && !IsRational(*p))) {
        return std::nullopt;
    }
    const auto* patch = surface.Target<BSplineSurface>();
    if (!ResidualWeights(c->Weights) || !ResidualWeights(p->Weights) ||
        (patch != nullptr && !ResidualWeights(patch->Weights))) {
        return std::nullopt;
    }
    const auto domain = Domain(*c);
    const auto degree = static_cast<std::size_t>(c->Degree);
    const auto total = degree + static_cast<std::size_t>(p->Degree);
    const bool cb = ResidualBezier(c->Knots, c->Degree, c->Poles.size(), domain);
    const bool pb = ResidualBezier(p->Knots, p->Degree, p->Poles.size(), Domain(*p));
    if (Domain(*p) != domain || total > ResidualDegreeLimit || !cb || !pb) {
        return std::nullopt;
    }
    const auto image = ResidualImage(surface, *p, degree);
    return image ? ResidualBound(ResidualCurve(*c), *image) : std::nullopt;
}

/// A B-spline is evaluated only within its domain; the closed forms
/// anywhere.
[[nodiscard]] bool CoversRange(const Curve& curve, const Interval& range)
{
    const BSplineCurve* spline = curve.Target<BSplineCurve>();
    return spline == nullptr || Contains(Domain(*spline), range);
}

[[nodiscard]] bool CoversRange(const Curve2d& pcurve, const Interval& range)
{
    const BSplineCurve2d* spline = pcurve.Target<BSplineCurve2d>();
    return spline == nullptr || Contains(Domain(*spline), range);
}

/// CertifyDeviation's InvalidInput cases: geometry that is not finite, an
/// empty or unbounded range, a target not finite and positive, a range
/// leaving a B-spline's domain. The bounds below are maxima, which drop a
/// NaN: without the first check a rational curve of NaN poles was certified
/// on a plane with the bound 0.
[[nodiscard]] Result<void> CheckDeviationInput(const Curve& curve, const Surface& surface,
                                               const Curve2d& pcurve, const Interval& range,
                                               const double target)
{
    if (!Detail::HasFiniteData(curve) || !Detail::HasFiniteData(surface) ||
        !Detail::HasFiniteData(pcurve)) {
        return Fail(ErrorCode::InvalidInput, "CertifyDeviation: the geometry must be finite");
    }
    if (range.IsEmpty() || !range.IsBounded()) {
        return Fail(ErrorCode::InvalidInput, "CertifyDeviation: the range must be bounded");
    }
    if (!(std::isfinite(target) && target > 0.0)) {
        return Fail(ErrorCode::InvalidInput,
                    "CertifyDeviation: the target must be finite and positive");
    }
    if (!CoversRange(curve, range) || !CoversRange(pcurve, range)) {
        return Fail(ErrorCode::InvalidInput,
                    "CertifyDeviation: the range leaves a B-spline's domain");
    }
    return {};
}

} // namespace

Result<DeviationCertificate> CertifyDeviation(const Curve& curve, const Surface& surface,
                                              const Curve2d& pcurve, const Interval& range,
                                              const double target)
{
    STEREON_PROFILE_SCOPE("Deviation: full certificate");
    STEREON_TRY_VOID(CheckDeviationInput(curve, surface, pcurve, range, target));
    // A coefficient proof uses the actual stored rational curves and surfaces.
    if (const auto bound = RationalBezierBound(curve, surface, pcurve); bound && *bound <= target) {
        return DeviationCertificate{*bound, 1};
    }
    // A cone-chart proof shares its pcurve enclosure with the generic trace.
    const auto cone = ConeResidualOf(curve, surface, pcurve);
    const std::optional<CurveTrace> c = TraceOf(curve);
    const std::optional<PcurveTrace> p = cone ? SplineTrace(cone->Spline) : TraceOf(pcurve);
    const std::optional<SurfaceTrace> s = TraceOf(surface);
    if (!c || !p || !s) {
        return Fail(ErrorCode::NotSupported,
                    "CertifyDeviation: interval evaluation covers lines, conics and B-splines "
                    "(rational ones with finite positive weights) on planes, cylinders, cones, "
                    "spheres, tori, ellipsoids and B-spline surfaces");
    }
    if (!StaysInDomain(pcurve, *p, surface, range)) {
        return Fail(ErrorCode::InvalidInput,
                    "CertifyDeviation: the pcurve leaves the B-spline surface's domain");
    }
    // Eligible analytic chart sections have a bound over the whole range
    // in one step; one
    // that exceeds the target goes to the bisection, which can also find a
    // witness against it.
    if (const std::optional<double> bound = ClosedFormBound(curve, surface, pcurve, range, target);
        bound && *bound <= target) {
        STEREON_PROFILE_COUNTER("Deviation closed-form success", 1);
        return DeviationCertificate{*bound, 1};
    }
    const auto oval = OvalResidualOf(curve, surface, pcurve);
    return Bisect(*c, *p, *s, range, target, oval ? &*oval : nullptr, cone ? &*cone : nullptr);
}

namespace Detail {

/// Enclose the residual using only the closed-form trigonometric coefficients.
/// Refuse invalid ranges, nonpositive targets, unsupported operands or bounds
/// above target; unlike CertifyDeviation, this probe never subdivides.
std::optional<DeviationCertificate>
TryClosedFormDeviation(const Curve& curve, const Surface& surface, const Curve2d& pcurve,
                       const Interval& range, const double target)
{
    if (!CheckDeviationInput(curve, surface, pcurve, range, target)) {
        return std::nullopt;
    }
    // The coefficient sum alone, as before: a fit's analytical parallel is
    // accepted on the bound it always was, so its pcurve does not change.
    const auto bound = ClosedFormBound(curve, surface, pcurve, range, Infinity);
    if (bound && std::isfinite(*bound) && *bound <= target) {
        return DeviationCertificate{*bound, 1};
    }
    return std::nullopt;
}

std::optional<EnclosedHomogeneousJet> HomogeneousJetAt(const Surface& surface, const double u,
                                                       const double v)
{
    const BSplineSurface* spline = surface.Target<BSplineSurface>();
    if (spline == nullptr) {
        return std::nullopt;
    }
    const std::optional<SurfaceEnclosure> e = EnclosureOf(*spline);
    if (!e) {
        return std::nullopt;
    }
    return EnclosedHomogeneousJet{ValueAt(*e->Nets[0][0], u, v), ValueAt(*e->Nets[1][0], u, v),
                                  ValueAt(*e->Nets[0][1], u, v)};
}

} // namespace Detail

} // namespace Stereon
