// SPDX-FileCopyrightText: 2026 Onur Tuncer and Stereon contributors
// SPDX-License-Identifier: MPL-2.0
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

// CertifyDeviation against an evaluator that shares no code with the kernel:
// the geometry from its definitions (B-splines by the Cox-de Boor recursion
// of their definition, frames by their cross product), in long double.
// Random curves, surfaces of every built-in type and random pcurves; the
// curve is near the pcurve's image by construction, and targets lie on both
// sides of the deviation sampled. Every certificate issued must cover that
// deviation: one below it is a false proof.

#include <catch2/catch_test_macros.hpp>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <numbers>
#include <random>
#include <vector>

import Stereon.Surface;

using namespace Stereon;

namespace {

/// More precise than the kernel's double where the platform has it; the
/// slack below follows its rounding.
using Real = long double;

/// A vector of the oracle's own.
struct Triple {
    Real X = 0;
    Real Y = 0;
    Real Z = 0;
};

/// The sum.
Triple operator+(const Triple& a, const Triple& b)
{
    return {a.X + b.X, a.Y + b.Y, a.Z + b.Z};
}

/// A multiple.
Triple operator*(const Real s, const Triple& a)
{
    return {s * a.X, s * a.Y, s * a.Z};
}

/// The cross product.
Triple Cross(const Triple& a, const Triple& b)
{
    return {a.Y * b.Z - a.Z * b.Y, a.Z * b.X - a.X * b.Z, a.X * b.Y - a.Y * b.X};
}

/// The distance between two points.
Real Distance(const Triple& a, const Triple& b)
{
    const Triple d = a + Real{-1} * b;
    return std::sqrt(d.X * d.X + d.Y * d.Y + d.Z * d.Z);
}

/// A kernel point or vector as the oracle's, a planar one with Z zero.
template <typename V>
Triple From(const V& v)
{
    if constexpr (requires { v.Z; }) {
        return {v.X, v.Y, v.Z};
    } else {
        return {v.X, v.Y, 0};
    }
}

/// The basis function N_{i,p}(t) by its defining recursion, t in the knot
/// interval `span`; a term over an empty support is zero.
Real Basis(const std::vector<double>& knots, const std::size_t i, const std::size_t p, const Real t,
           const std::size_t span)
{
    if (p == 0) {
        return i == span ? 1 : 0;
    }
    const Real rise = Real{knots[i + p]} - knots[i];
    const Real fall = Real{knots[i + p + 1]} - knots[i + 1];
    Real sum = 0;
    if (rise > 0) {
        sum += (t - knots[i]) / rise * Basis(knots, i, p - 1, t, span);
    }
    if (fall > 0) {
        sum += (knots[i + p + 1] - t) / fall * Basis(knots, i + 1, p - 1, t, span);
    }
    return sum;
}

/// The interval of positive length that holds t, the last one at the end.
std::size_t SpanOf(const std::vector<double>& knots, const std::size_t p, const Real t)
{
    std::size_t span = p;
    for (std::size_t k = p; k + p + 1 < knots.size(); ++k) {
        if (knots[k] < knots[k + 1] && t >= knots[k]) {
            span = k;
        }
    }
    return span;
}

/// A B-spline curve of either dimension.
template <typename S>
Triple SplinePoint(const S& c, const Real t)
{
    const auto p = static_cast<std::size_t>(c.Degree);
    const std::size_t span = SpanOf(c.Knots, p, t);
    Triple sum;
    Real weight = 0;
    for (std::size_t i = span - p; i <= span; ++i) {
        const Real b = Basis(c.Knots, i, p, t, span) * (c.Weights.empty() ? 1.0 : c.Weights[i]);
        sum = sum + b * From(c.Poles[i]);
        weight += b;
    }
    return 1 / weight * sum;
}

/// A tensor-product B-spline surface.
Triple SplinePoint(const BSplineSurface& s, const Triple& uv)
{
    const auto p = static_cast<std::size_t>(s.DegreeU);
    const auto q = static_cast<std::size_t>(s.DegreeV);
    const std::size_t countV = s.KnotsV.size() - q - 1;
    const std::size_t u = SpanOf(s.KnotsU, p, uv.X);
    const std::size_t v = SpanOf(s.KnotsV, q, uv.Y);
    Triple sum;
    Real weight = 0;
    for (std::size_t i = u - p; i <= u; ++i) {
        for (std::size_t j = v - q; j <= v; ++j) {
            const std::size_t k = i * countV + j;
            const Real b = Basis(s.KnotsU, i, p, uv.X, u) * Basis(s.KnotsV, j, q, uv.Y, v) *
                           (s.Weights.empty() ? 1.0 : s.Weights[k]);
            sum = sum + b * From(s.Poles[k]);
            weight += b;
        }
    }
    return 1 / weight * sum;
}

/// A line, a circle or an ellipse, in space or in the plane.
template <typename L, typename C, typename E, typename S, typename Erased>
Triple CurvePoint(const Erased& curve, const Real t)
{
    if (const auto* line = curve.template Target<L>()) {
        return From(line->Origin) + t * From(line->Direction);
    }
    if (const auto* circle = curve.template Target<C>()) {
        return From(circle->Center) + Real{circle->Radius} * (std::cos(t) * From(circle->XAxis) +
                                                              std::sin(t) * From(circle->YAxis));
    }
    if (const auto* ellipse = curve.template Target<E>()) {
        return From(ellipse->Center) + ellipse->MajorRadius * std::cos(t) * From(ellipse->XAxis) +
               ellipse->MinorRadius * std::sin(t) * From(ellipse->YAxis);
    }
    const auto* spline = curve.template Target<S>();
    REQUIRE(spline != nullptr);
    return spline != nullptr ? SplinePoint(*spline, t) : Triple{};
}

/// A curve in space.
Triple PointOf(const Curve& curve, const Real t)
{
    return CurvePoint<Line, Circle, Ellipse, BSplineCurve>(curve, t);
}

/// A plane curve, Z zero.
Triple PointOf(const Curve2d& curve, const Real t)
{
    return CurvePoint<Line2d, Circle2d, Ellipse2d, BSplineCurve2d>(curve, t);
}

/// cos u X + sin u Y in a surface's frame, its axes scaled.
template <typename G>
Triple Around(const G& g, const Real u, const Real x, const Real y)
{
    return x * std::cos(u) * From(g.XAxis) + y * std::sin(u) * From(g.YAxis);
}

/// The axis of a surface of revolution, along X x Y or against it.
template <typename G>
Triple AxisOf(const G& g)
{
    return Real{g.RightHanded ? 1.0 : -1.0} * Cross(From(g.XAxis), From(g.YAxis));
}

/// The surface's point from its definition.
Triple PointOf(const Surface& surface, const Triple& uv)
{
    const Real u = uv.X;
    const Real v = uv.Y;
    if (const auto* g = surface.Target<Plane>()) {
        return From(g->Origin) + u * From(g->XAxis) + v * From(g->YAxis);
    }
    if (const auto* g = surface.Target<Cylinder>()) {
        return From(g->Origin) + Around(*g, u, g->Radius, g->Radius) + v * AxisOf(*g);
    }
    if (const auto* g = surface.Target<Cone>()) {
        const Real r = g->Radius + v * std::sin(Real{g->SemiAngle});
        return From(g->Origin) + Around(*g, u, r, r) +
               v * std::cos(Real{g->SemiAngle}) * AxisOf(*g);
    }
    if (const auto* g = surface.Target<Sphere>()) {
        const Real r = g->Radius * std::cos(v);
        return From(g->Center) + Around(*g, u, r, r) + g->Radius * std::sin(v) * AxisOf(*g);
    }
    if (const auto* g = surface.Target<Torus>()) {
        const Real r = g->MajorRadius + g->MinorRadius * std::cos(v);
        return From(g->Center) + Around(*g, u, r, r) + g->MinorRadius * std::sin(v) * AxisOf(*g);
    }
    if (const auto* g = surface.Target<Ellipsoid>()) {
        return From(g->Center) + Around(*g, u, g->A * std::cos(v), g->B * std::cos(v)) +
               g->C * std::sin(v) * AxisOf(*g);
    }
    const auto* patch = surface.Target<BSplineSurface>();
    REQUIRE(patch != nullptr);
    return patch != nullptr ? SplinePoint(*patch, uv) : Triple{};
}

/// Draws that are the same on every platform, which the standard's
/// distributions are not.
class Draws {
public:
    /// A sequence of its own per seed.
    explicit Draws(const std::uint64_t seed)
        : m_Engine(seed)
    {}

    /// Evenly from [low, high).
    double Within(const double low, const double high)
    {
        return low + (high - low) * (static_cast<double>(m_Engine() >> 11U) * 0x1p-53);
    }

    /// An index below `count`.
    std::size_t Below(const std::size_t count)
    {
        return static_cast<std::size_t>(m_Engine() % count);
    }

    /// True once in `count` draws on average.
    bool OneIn(const std::size_t count) { return Below(count) == 0; }

    /// A point within `reach` of p in each coordinate.
    Point3 Near(const Point3& p, const double reach)
    {
        const double x = Within(-reach, reach);
        const double y = Within(-reach, reach);
        return {p.X + x, p.Y + y, p.Z + Within(-reach, reach)};
    }

private:
    std::mt19937_64 m_Engine;
};

/// Clamped knots over [0, 1]; the inner ones of any multiplicity up to the
/// degree when `repeated`, which leaves the spline only continuous.
std::vector<double> Knots(Draws& draws, const std::size_t degree, const std::size_t pieces,
                          const bool repeated)
{
    std::vector<double> knots(degree + 1, 0.0);
    for (std::size_t i = 1; i < pieces; ++i) {
        const double at =
            (static_cast<double>(i) + draws.Within(-0.2, 0.2)) / static_cast<double>(pieces);
        knots.insert(knots.end(), repeated ? 1 + draws.Below(degree) : 1, at);
    }
    knots.insert(knots.end(), degree + 1, 1.0);
    return knots;
}

/// Weights from 1/4 to 4.
std::vector<double> Weights(Draws& draws, const std::size_t count)
{
    std::vector<double> weights;
    for (std::size_t i = 0; i < count; ++i) {
        weights.push_back(std::exp2(draws.Within(-2.0, 2.0)));
    }
    return weights;
}

/// A surface and the parameters drawn on it.
struct Chart {
    Surface Base;
    Interval U;
    Interval V;
};

/// A B-spline patch roughly over the unit square, scaled.
Chart RandomPatch(Draws& draws, const double scale)
{
    BSplineSurface s;
    const std::size_t p = 1 + draws.Below(4);
    const std::size_t q = 1 + draws.Below(4);
    s.DegreeU = static_cast<int>(p);
    s.DegreeV = static_cast<int>(q);
    s.KnotsU = Knots(draws, p, 1 + draws.Below(3), draws.OneIn(3));
    s.KnotsV = Knots(draws, q, 1 + draws.Below(3), draws.OneIn(3));
    const std::size_t countU = s.KnotsU.size() - p - 1;
    const std::size_t countV = s.KnotsV.size() - q - 1;
    for (std::size_t i = 0; i < countU; ++i) {
        for (std::size_t j = 0; j < countV; ++j) {
            const Point3 grid{scale * static_cast<double>(i) / static_cast<double>(countU),
                              scale * static_cast<double>(j) / static_cast<double>(countV), 0.0};
            s.Poles.push_back(draws.Near(grid, 0.2 * scale));
        }
    }
    if (draws.OneIn(2)) {
        s.Weights = Weights(draws, countU * countV);
    }
    return {Surface{s}, {0.0, 1.0}, {0.0, 1.0}};
}

/// A surface of any built-in type in a random frame.
Chart RandomChart(Draws& draws, const double scale)
{
    const Real a = draws.Within(0.0, 6.0);
    const Real b = draws.Within(-1.5, 1.5);
    const Vec3 x{static_cast<double>(std::cos(a) * std::cos(b)),
                 static_cast<double>(std::sin(a) * std::cos(b)), static_cast<double>(-std::sin(b))};
    const Vec3 y{static_cast<double>(-std::sin(a)), static_cast<double>(std::cos(a)), 0.0};
    const Point3 o = draws.Near({}, 9.0 * scale);
    const bool right = draws.OneIn(2);
    const Interval turn{-1.0, 7.0};
    const Interval height{-scale, scale};
    const Interval latitude{-1.3, 1.3};
    const double other = scale * draws.Within(0.3, 2.0);
    switch (draws.Below(8)) {
    case 0:
        return {Surface{Plane{o, x, y}}, {-5 * scale, 5 * scale}, {-5 * scale, 5 * scale}};
    case 1:
        return {Surface{Cylinder{o, scale, x, y, right}}, turn, height};
    case 2:
        return {Surface{Cone{o, scale, draws.Within(0.05, 1.4), x, y, right}}, turn, height};
    case 3:
        return {Surface{Sphere{o, scale, x, y, right}}, turn, latitude};
    case 4:
        return {Surface{Torus{o, 2.0 * scale, draws.Within(0.1, 1.9) * scale, x, y, right}}, turn,
                latitude};
    case 5:
        return {Surface{Ellipsoid{o, scale, other, 0.5 * other, x, y, right}}, turn, latitude};
    default:
        return RandomPatch(draws, scale);
    }
}

/// A line, a circle or a B-spline that stays inside the chart's box.
Curve2d RandomPcurve(Draws& draws, const Chart& chart)
{
    const double du = 0.3 * Width(chart.U);
    const double dv = 0.3 * Width(chart.V);
    const Point2 middle{Midpoint(chart.U) + du * draws.Within(-0.5, 0.5),
                        Midpoint(chart.V) + dv * draws.Within(-0.5, 0.5)};
    const std::size_t kind = draws.Below(5);
    if (kind == 0) {
        return Curve2d{
            Line2d{middle, Vec2{du * draws.Within(-1.0, 1.0), dv * draws.Within(-1.0, 1.0)}}};
    }
    if (kind == 1) {
        const double radius = std::min(du, dv) * draws.Within(0.1, 1.0);
        return Curve2d{Circle2d{middle, radius, Vec2{1.0, 0.0}, Vec2{0.0, 1.0}}};
    }
    BSplineCurve2d c;
    const std::size_t p = 1 + draws.Below(5);
    c.Degree = static_cast<int>(p);
    c.Knots = Knots(draws, p, 1 + draws.Below(4), draws.OneIn(2));
    for (std::size_t i = 0; i + p + 1 < c.Knots.size(); ++i) {
        c.Poles.push_back(Point2{middle.X + du * draws.Within(-1.0, 1.0),
                                 middle.Y + dv * draws.Within(-1.0, 1.0)});
    }
    if (kind == 4) {
        c.Weights = Weights(draws, c.Poles.size());
    }
    return Curve2d{c};
}

/// A B-spline whose poles are the image of the pcurve at the knots' averages,
/// moved by up to `noise`: near the image, and never quite on it.
BSplineCurve RandomCurve(Draws& draws, const Chart& chart, const Curve2d& pcurve,
                         const double noise)
{
    BSplineCurve c;
    const std::size_t p = 1 + draws.Below(5);
    c.Degree = static_cast<int>(p);
    c.Knots = Knots(draws, p, 1 + draws.Below(12), draws.OneIn(2));
    for (std::size_t i = 0; i + p + 1 < c.Knots.size(); ++i) {
        Real average = 0;
        for (std::size_t j = 1; j <= p; ++j) {
            average += Real{c.Knots[i + j]} / static_cast<Real>(p);
        }
        const Triple at = PointOf(chart.Base, PointOf(pcurve, std::min(average, Real{1})));
        c.Poles.push_back(draws.Near(
            {static_cast<double>(at.X), static_cast<double>(at.Y), static_cast<double>(at.Z)},
            noise));
    }
    if (draws.OneIn(6)) {
        c.Weights = Weights(draws, c.Poles.size());
    }
    return c;
}

/// The largest deviation at 160 even parameters and at the curve's knots:
/// never more than the true one, but for the oracle's rounding.
Real SampledDeviation(const BSplineCurve& curve, const Chart& chart, const Curve2d& pcurve)
{
    const Curve erased{curve};
    std::vector<Real> at(curve.Knots.begin(), curve.Knots.end());
    for (int i = 0; i <= 160; ++i) {
        at.push_back(Real(i) / 160);
    }
    Real largest = 0;
    for (const Real t : at) {
        largest = std::max(largest,
                           Distance(PointOf(erased, t), PointOf(chart.Base, PointOf(pcurve, t))));
    }
    return largest;
}

/// What a run of random cases found.
struct Tally {
    std::size_t Accepted = 0;
    std::size_t Certifiable = 0;
    std::size_t CertifiableAccepted = 0;
};

/// One random case: no certificate may be below the sampled deviation. A
/// target a fifth above it may still fail; four times above is counted.
void CheckCase(Draws& draws, Tally& tally)
{
    const double scale = std::exp2(draws.Within(-4.0, 7.0));
    const Chart chart = RandomChart(draws, scale);
    const Curve2d pcurve = RandomPcurve(draws, chart);
    const BSplineCurve curve =
        RandomCurve(draws, chart, pcurve, scale * std::exp2(draws.Within(-30.0, 0.0)));
    const Real deviation = SampledDeviation(curve, chart, pcurve);
    const Real slack = 4096 * std::numeric_limits<Real>::epsilon() * 20 * scale;
    for (const double factor : {0.3, 0.9, 1.2, 4.0}) {
        const double target = factor * static_cast<double>(deviation);
        const auto certificate =
            CertifyDeviation(Curve{curve}, chart.Base, pcurve, Interval{0.0, 1.0}, target);
        tally.Certifiable += factor > 2.0 ? 1 : 0;
        if (certificate) {
            ++tally.Accepted;
            tally.CertifiableAccepted += factor > 2.0 ? 1 : 0;
            INFO("bound " << certificate->Bound << ", target " << target << ", sampled deviation "
                          << static_cast<double>(deviation));
            CHECK(certificate->Bound >= deviation - slack);
        }
    }
}

/// Runs the cases of one seed.
void CheckCases(const std::uint64_t seed, const std::size_t count)
{
    CAPTURE(seed);
    Draws draws(seed);
    Tally tally;
    for (std::size_t k = 0; k < count; ++k) {
        CAPTURE(k);
        CheckCase(draws, tally);
    }
    // The test would be idle if the certificate refused everything.
    CHECK(tally.Accepted > count);
    CHECK(tally.CertifiableAccepted > tally.Certifiable / 2);
}

} // namespace

/// Fixed seeds, so that a failure repeats: on every pull request.
TEST_CASE("no certificate is below an independent evaluator's deviation",
          "[surface][certify][oracle]")
{
    for (const std::uint64_t seed : {1U, 2U, 3U, 4U}) {
        CheckCases(seed, 250);
    }
}

/// Seeds of the day's own, many more cases: the weekly robustness run.
TEST_CASE("no certificate is below an independent evaluator's deviation, at length",
          "[.][exhaustive][surface][certify][oracle]")
{
    std::random_device device;
    for (int round = 0; round < 40; ++round) {
        CheckCases(device(), 1000);
    }
}
