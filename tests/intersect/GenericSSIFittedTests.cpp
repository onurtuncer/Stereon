// SPDX-FileCopyrightText: 2026 Onur Tuncer and Stereon contributors
// SPDX-License-Identifier: MPL-2.0
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

// v0.2 blocker 5: the generic SSI publishes fitted smooth curves, not
// polylines. A branch of two B-spline surfaces is a cubic B-spline in space
// and on both surfaces, C^2 inside (simple knots) and, when it closes, C^2
// across its closure (periodic); its three curves share one parameter and
// one knot vector (ADR-0009 section 2), its pcurves stay in the surfaces'
// domains, and its certificate (ADR-0009 section 4, ADR-0010) bounds its
// deviation from both surfaces over the whole range.
//
// The certificate is not trusted here: every branch is sampled densely and
// each sample is projected by Newton's method onto both surfaces and onto
// the true intersection, the latter in the plane through the sample normal
// to the intersection (the normal-plane constraint). The projections owe
// nothing to the marching or the fit. Where the intersection has a closed
// form, the samples are held to it too.

#include <catch2/catch_test_macros.hpp>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <iterator>
#include <optional>
#include <vector>

import Stereon.Intersect;

#include "Checks.hpp"

using Stereon::Box2;
using Stereon::BSplineCurve;
using Stereon::BSplineCurve2d;
using Stereon::BSplineSurface;
using Stereon::Context;
using Stereon::IntersectionBranch;
using Stereon::Interval;
using Stereon::Point2;
using Stereon::Point3;
using Stereon::Surface;
using Stereon::SurfaceSurfaceIntersection;
using Stereon::Vec3;

namespace {

const Context ctx = Context::Default();

/// Samples per branch for the independent checks.
constexpr std::size_t DenseSamples = 1000;

/// A bilinear sheet through the origin point o spanned by the edges eu, ev.
BSplineSurface Sheet(const Point3& o, const Vec3& eu, const Vec3& ev)
{
    const std::vector<Point3> poles{o, o + ev, o + eu, o + eu + ev};
    const std::vector<double> knots{0.0, 0.0, 1.0, 1.0};
    const auto made = Stereon::MakeBSplineSurface(1, 1, knots, knots, poles, {});
    REQUIRE(made.has_value());
    return *made;
}

/// The plane z = h over the unit square.
BSplineSurface Flat(const double h, const Vec3& shift = {})
{
    return Sheet(Point3{0.0, 0.0, h} + shift, Vec3{1.0, 0.0, 0.0}, Vec3{0.0, 1.0, 0.0});
}

/// z = (x - 1/2)^2 + (y - 1/2)^2 over the unit square, biquadratic, moved
/// by `shift`.
BSplineSurface Paraboloid(const Vec3& shift = {})
{
    const std::array<double, 3> a{0.25, -0.25, 0.25};
    std::vector<Point3> poles;
    for (std::size_t i = 0; i < 3; ++i) {
        for (std::size_t j = 0; j < 3; ++j) {
            poles.push_back(Point3{static_cast<double>(i) / 2.0, static_cast<double>(j) / 2.0,
                                   a.at(i) + a.at(j)} +
                            shift);
        }
    }
    const std::vector<double> knots{0.0, 0.0, 0.0, 1.0, 1.0, 1.0};
    const auto made = Stereon::MakeBSplineSurface(2, 2, knots, knots, poles, {});
    REQUIRE(made.has_value());
    return *made;
}

/// The paraboloid with knots inserted along both directions: the same
/// surface, in nine Bezier patches.
BSplineSurface KnottedParaboloid()
{
    auto s = Stereon::InsertKnot(Paraboloid(), Stereon::ParameterDirection::U, 0.37);
    REQUIRE(s.has_value());
    s = Stereon::InsertKnot(*s, Stereon::ParameterDirection::U, 0.71);
    REQUIRE(s.has_value());
    s = Stereon::InsertKnot(*s, Stereon::ParameterDirection::V, 0.61);
    REQUIRE(s.has_value());
    return *s;
}

/// The unit cylinder about the y axis for y in [-1, 1], exact: a rational
/// quadratic circle of nine poles in u (double knots at the quarters), its
/// seam at u = 0 on the +x axis, linear in v.
BSplineSurface Cylinder()
{
    const double w = std::sqrt(0.5);
    const std::array<std::array<double, 2>, 9> xz{{{1.0, 0.0},
                                                   {1.0, 1.0},
                                                   {0.0, 1.0},
                                                   {-1.0, 1.0},
                                                   {-1.0, 0.0},
                                                   {-1.0, -1.0},
                                                   {0.0, -1.0},
                                                   {1.0, -1.0},
                                                   {1.0, 0.0}}};
    std::vector<Point3> poles;
    std::vector<double> weights;
    for (std::size_t i = 0; i < xz.size(); ++i) {
        for (const double y : {-1.0, 1.0}) {
            poles.push_back({xz.at(i)[0], y, xz.at(i)[1]});
            weights.push_back(i % 2 == 1 ? w : 1.0);
        }
    }
    const std::vector<double> knotsU{0.0, 0.0,  0.0,  0.25, 0.25, 0.5,
                                     0.5, 0.75, 0.75, 1.0,  1.0,  1.0};
    const std::vector<double> knotsV{0.0, 0.0, 1.0, 1.0};
    const auto made = Stereon::MakeBSplineSurface(2, 1, knotsU, knotsV, poles, weights);
    REQUIRE(made.has_value());
    return *made;
}

/// The plane y = 0.3 x + 0.2 z + 0.1 over x and z in [-1.5, 1.5]: it cuts
/// the cylinder in one ellipse across the seam and every double knot.
BSplineSurface Oblique()
{
    return Sheet(Point3{-1.5, 0.1 - 0.45 - 0.3, -1.5}, Vec3{3.0, 0.9, 0.0}, Vec3{0.0, 0.6, 3.0});
}

/// The B-spline surface's parameter domain.
[[nodiscard]] Box2 DomainOf(const Surface& s)
{
    const BSplineSurface* spline = s.Target<BSplineSurface>();
    REQUIRE(spline != nullptr);
    return Domain(*spline);
}

/// The point moved into the box, coordinate by coordinate.
[[nodiscard]] Point2 ClampedInto(const Point2& p, const Box2& box)
{
    return {std::clamp(p.X, box.X.GetLower(), box.X.GetUpper()),
            std::clamp(p.Y, box.Y.GetLower(), box.Y.GetUpper())};
}

/// The distance from p to the surface, by Newton's method on the gradient
/// of |S - p|^2 / 2 from uv, kept in the domain.
[[nodiscard]] double DistanceToSurface(const Surface& s, const Point3& p, Point2 uv)
{
    const Box2 domain = DomainOf(s);
    for (int k = 0; k < 50; ++k) {
        const Vec3 r = Eval(s, uv) - p;
        const Vec3 su = Deriv(s, uv, 1, 0);
        const Vec3 sv = Deriv(s, uv, 0, 1);
        const double f = Dot(su, r);
        const double g = Dot(sv, r);
        const double a = Dot(su, su) + Dot(Deriv(s, uv, 2, 0), r);
        const double b = Dot(su, sv) + Dot(Deriv(s, uv, 1, 1), r);
        const double d = Dot(sv, sv) + Dot(Deriv(s, uv, 0, 2), r);
        const double det = a * d - b * b;
        if (!(std::abs(det) > 0.0)) {
            break;
        }
        const double du = (d * f - b * g) / det;
        const double dv = (a * g - b * f) / det;
        uv = ClampedInto(Point2{uv.X - du, uv.Y - dv}, domain);
        if (std::abs(du) + std::abs(dv) <= 1e-15) {
            break;
        }
    }
    return Distance(Eval(s, uv), p);
}

/// The foot of p on the true intersection, and the sine of the angle
/// between the surfaces there.
struct Foot {
    double Distance;
    double Sine;
};

/// The point of the intersection in the plane through p normal to the
/// intersection's tangent N_A x N_B: Newton's method on S_A(a) - S_B(b) = 0,
/// (S_A(a) - p) . T = 0 from the pcurves' parameters.
[[nodiscard]] std::optional<Foot> FootOnIntersection(const Surface& sa, const Surface& sb,
                                                     const Point3& p, Point2 a, Point2 b)
{
    const Box2 da = DomainOf(sa);
    const Box2 db = DomainOf(sb);
    for (int k = 0; k < 60; ++k) {
        const Vec3 au = Deriv(sa, a, 1, 0);
        const Vec3 av = Deriv(sa, a, 0, 1);
        const Vec3 bu = Deriv(sb, b, 1, 0);
        const Vec3 bv = Deriv(sb, b, 0, 1);
        const Vec3 t = Cross(Cross(au, av), Cross(bu, bv));
        const Vec3 r = Eval(sa, a) - Eval(sb, b);
        const std::array<double, 4> f{r.X, r.Y, r.Z, Dot(Eval(sa, a) - p, t)};
        // Columns a_u, a_v, -b_u, -b_v; the plane's row holds T fixed.
        std::array<std::array<double, 5>, 4> m{{{au.X, av.X, -bu.X, -bv.X, -f[0]},
                                                {au.Y, av.Y, -bu.Y, -bv.Y, -f[1]},
                                                {au.Z, av.Z, -bu.Z, -bv.Z, -f[2]},
                                                {Dot(au, t), Dot(av, t), 0.0, 0.0, -f[3]}}};
        for (std::size_t c = 0; c < 4; ++c) {
            std::size_t pivot = c;
            for (std::size_t r2 = c + 1; r2 < 4; ++r2) {
                if (std::abs(m.at(r2).at(c)) > std::abs(m.at(pivot).at(c))) {
                    pivot = r2;
                }
            }
            std::swap(m.at(c), m.at(pivot));
            if (!(std::abs(m.at(c).at(c)) > 0.0)) {
                return std::nullopt;
            }
            for (std::size_t r2 = 0; r2 < 4; ++r2) {
                if (r2 != c) {
                    const double factor = m.at(r2).at(c) / m.at(c).at(c);
                    for (std::size_t k2 = c; k2 < 5; ++k2) {
                        m.at(r2).at(k2) -= factor * m.at(c).at(k2);
                    }
                }
            }
        }
        std::array<double, 4> step{};
        for (std::size_t c = 0; c < 4; ++c) {
            step.at(c) = m.at(c).at(4) / m.at(c).at(c);
        }
        a = ClampedInto(Point2{a.X + step[0], a.Y + step[1]}, da);
        b = ClampedInto(Point2{b.X + step[2], b.Y + step[3]}, db);
        if (std::abs(step[0]) + std::abs(step[1]) + std::abs(step[2]) + std::abs(step[3]) <=
            1e-15) {
            break;
        }
    }
    const Vec3 na = Normalized(Cross(Deriv(sa, a, 1, 0), Deriv(sa, a, 0, 1)));
    const Vec3 nb = Normalized(Cross(Deriv(sb, b, 1, 0), Deriv(sb, b, 0, 1)));
    if (!(Distance(Eval(sa, a), Eval(sb, b)) <= 1e-12)) {
        return std::nullopt;
    }
    return Foot{Distance(Eval(sa, a), p), Length(Cross(na, nb))};
}

/// Whether every interior knot is simple: the cubic is C^2 inside.
[[nodiscard]] bool SimpleInteriorKnots(const std::vector<double>& knots, const int degree,
                                       const std::size_t poleCount)
{
    const auto p = static_cast<std::size_t>(degree);
    for (std::size_t k = p + 1; k + 1 < poleCount + 1; ++k) {
        if (!(knots.at(k) > knots.at(k - 1))) {
            return false;
        }
    }
    return true;
}

/// Whether every pole of the pcurve lies in the box: the pcurve then does,
/// by the convex hull property.
[[nodiscard]] bool PolesInside(const BSplineCurve2d& c, const Box2& box)
{
    return std::ranges::all_of(c.Poles, [&](const Point2& q) {
        return box.X.GetLower() <= q.X && q.X <= box.X.GetUpper() && box.Y.GetLower() <= q.Y &&
               q.Y <= box.Y.GetUpper();
    });
}

/// The representation the branch must have: three non-rational cubics on
/// one knot vector, C^2 inside, pcurves in the domains, certified within
/// the resolution.
void CheckRepresentation(const IntersectionBranch& branch, const Surface& a, const Surface& b)
{
    REQUIRE(branch.IsCertified());
    REQUIRE(branch.Bound <= ctx.GetResolution());
    const BSplineCurve* space = branch.Curve3d.Target<BSplineCurve>();
    const BSplineCurve2d* onA = branch.OnA.Target<BSplineCurve2d>();
    const BSplineCurve2d* onB = branch.OnB.Target<BSplineCurve2d>();
    REQUIRE(space != nullptr);
    REQUIRE(onA != nullptr);
    REQUIRE(onB != nullptr);
    CHECK(space->Degree == 3);
    CHECK(onA->Degree == 3);
    CHECK(onB->Degree == 3);
    CHECK(space->Weights.empty());
    CHECK(onA->Weights.empty());
    CHECK(onB->Weights.empty());
    CHECK(onA->Knots == space->Knots);
    CHECK(onB->Knots == space->Knots);
    CHECK(Domain(*space) == branch.Range);
    CHECK(SimpleInteriorKnots(space->Knots, space->Degree, space->Poles.size()));
    CHECK(PolesInside(*onA, DomainOf(a)));
    CHECK(PolesInside(*onB, DomainOf(b)));
}

/// The independent deviation check: dense samples, each projected onto both
/// surfaces and onto the true intersection.
void CheckDeviation(const IntersectionBranch& branch, const Surface& a, const Surface& b)
{
    double worstSurface = 0.0;
    double worstPcurve = 0.0;
    double worstCurve = 0.0;
    for (const double t : IntersectTest::SamplesOf(branch.Range, DenseSamples)) {
        const Point3 p = Eval(branch.Curve3d, t);
        const Point2 pa = Eval(branch.OnA, t);
        const Point2 pb = Eval(branch.OnB, t);
        worstPcurve = std::max({worstPcurve, Distance(p, Eval(a, pa)), Distance(p, Eval(b, pb))});
        worstSurface =
            std::max({worstSurface, DistanceToSurface(a, p, pa), DistanceToSurface(b, p, pb)});
        const std::optional<Foot> foot = FootOnIntersection(a, b, p, pa, pb);
        REQUIRE(foot.has_value());
        REQUIRE(foot->Sine > 0.0);
        // A point within d of two planes at angle theta is within
        // 2 d / sin(theta) of their line.
        worstCurve = std::max(worstCurve, foot->Distance * foot->Sine / 2.0);
    }
    INFO("pcurve deviation " << worstPcurve << ", surface distance " << worstSurface
                             << ", from the intersection (scaled) " << worstCurve << ", bound "
                             << branch.Bound);
    CHECK(worstPcurve <= branch.Bound);
    CHECK(worstSurface <= branch.Bound);
    CHECK(worstCurve <= branch.Bound);
}

/// Whether the branch closes on itself.
[[nodiscard]] bool Closes(const IntersectionBranch& branch)
{
    return Distance(Eval(branch.Curve3d, branch.Range.GetLower()),
                    Eval(branch.Curve3d, branch.Range.GetUpper())) <= ctx.GetResolution();
}

/// A closed branch is C^2 across its closure, in space and on both surfaces.
void CheckClosure(const IntersectionBranch& branch)
{
    const BSplineCurve* space = branch.Curve3d.Target<BSplineCurve>();
    const BSplineCurve2d* onA = branch.OnA.Target<BSplineCurve2d>();
    const BSplineCurve2d* onB = branch.OnB.Target<BSplineCurve2d>();
    REQUIRE(space != nullptr);
    REQUIRE(onA != nullptr);
    REQUIRE(onB != nullptr);
    const double t0 = branch.Range.GetLower();
    const double t1 = branch.Range.GetUpper();
    for (const int order : {1, 2}) {
        const Vec3 d0 = Deriv(*space, t0, order);
        const Vec3 d1 = Deriv(*space, t1, order);
        INFO("order " << order);
        CHECK(Length(d1 - d0) <= 1e-8 * std::max(1.0, Length(d0)));
        for (const BSplineCurve2d* c : {onA, onB}) {
            const auto e0 = Deriv(*c, t0, order);
            const auto e1 = Deriv(*c, t1, order);
            CHECK(std::hypot(e1.X - e0.X, e1.Y - e0.Y) <=
                  1e-8 * std::max(1.0, std::hypot(e0.X, e0.Y)));
        }
    }
}

/// Run the pair both ways and hold every branch to the contract.
std::vector<SurfaceSurfaceIntersection> BothWays(const Surface& a, const Surface& b,
                                                 const std::size_t branches)
{
    std::vector<SurfaceSurfaceIntersection> results;
    for (const bool swapped : {false, true}) {
        const Surface& first = swapped ? b : a;
        const Surface& second = swapped ? a : b;
        const auto result = Intersect(first, second, ctx);
        INFO((swapped ? "swapped: " : "") << IntersectTest::ErrorText(result));
        REQUIRE(result.has_value());
        REQUIRE(result->Branches.size() == branches);
        for (const IntersectionBranch& branch : result->Branches) {
            CheckRepresentation(branch, first, second);
            CheckDeviation(branch, first, second);
            if (Closes(branch)) {
                CheckClosure(branch);
            }
        }
        results.push_back(*result);
    }
    return results;
}

} // namespace

/// A closed transverse branch: a periodic C^2 cubic on its closed form.
TEST_CASE("a transverse generic SSI loop is a certified periodic cubic",
          "[intersect][generic][fitted]")
{
    // z = 0.1 meets the paraboloid in the circle of radius sqrt(0.1) about
    // (1/2, 1/2): one closed branch, crossing no boundary.
    constexpr double h = 0.1;
    for (const auto& result : BothWays(Surface{Flat(h)}, Surface{Paraboloid()}, 1)) {
        const IntersectionBranch& branch = result.Branches.front();
        REQUIRE(Closes(branch));
        for (const double t : IntersectTest::SamplesOf(branch.Range, DenseSamples)) {
            const Point3 p = Eval(branch.Curve3d, t);
            CHECK(std::abs(std::hypot(p.X - 0.5, p.Y - 0.5) - std::sqrt(h)) <= 2.0 * branch.Bound);
            CHECK(std::abs(p.Z - h) <= branch.Bound);
        }
    }
}

/// ADR-0066: the samples are spaced for the cubic they carry. Spaced so that
/// their chords met the bound, the loop took 1161 poles, not 292.
TEST_CASE("a fitted SSI loop takes the samples a cubic needs, not a polyline's",
          "[intersect][generic][fitted][spacing]")
{
    for (const auto& result : BothWays(Surface{Flat(0.1)}, Surface{Paraboloid()}, 1)) {
        const auto* space = result.Branches.front().Curve3d.Target<BSplineCurve>();
        REQUIRE(space != nullptr);
        CHECK(space->Poles.size() <= 400);
    }
}

/// MR: knot insertion leaves the fitted branch on the same closed form.
TEST_CASE("a fitted SSI branch is the same across inserted knot lines",
          "[intersect][generic][fitted][knot]")
{
    // MR: knot insertion leaves the surface, so the intersection, unchanged;
    // the loop now crosses knot lines u = 0.37, 0.71 and v = 0.61.
    constexpr double h = 0.1;
    for (const auto& result : BothWays(Surface{Flat(h)}, Surface{KnottedParaboloid()}, 1)) {
        const IntersectionBranch& branch = result.Branches.front();
        for (const double t : IntersectTest::SamplesOf(branch.Range, DenseSamples)) {
            const Point3 p = Eval(branch.Curve3d, t);
            CHECK(std::abs(std::hypot(p.X - 0.5, p.Y - 0.5) - std::sqrt(h)) <= 2.0 * branch.Bound);
        }
    }
}

/// A near-tangent transverse loop is still a certified C^2 cubic.
TEST_CASE("a small loop near the paraboloid's bottom is a certified cubic",
          "[intersect][generic][fitted][near-tangent]")
{
    // At h = 1e-3 the surfaces cross at a slope of 2 sqrt(h), about 3.6
    // degrees: a near-tangent loop 0.063 across.
    constexpr double h = 1e-3;
    BothWays(Surface{Flat(h)}, Surface{Paraboloid()}, 1);
}

/// Fitted half-branches share their node's point exactly.
TEST_CASE("open fitted branches end exactly where their nodes are",
          "[intersect][generic][fitted][node]")
{
    // z = (u - 1/2)(v - 1/2) against z = 0: four half lines meeting at a
    // proved node (GenericSSINodeTests.cpp); each starts or ends at the
    // node's point exactly, so adjacent topology shares one point.
    const std::vector<Point3> poles{
        {0.0, 0.0, 0.25}, {0.0, 1.0, -0.25}, {1.0, 0.0, -0.25}, {1.0, 1.0, 0.25}};
    const std::vector<double> knots{0.0, 0.0, 1.0, 1.0};
    const auto saddle = Stereon::MakeBSplineSurface(1, 1, knots, knots, poles, {});
    REQUIRE(saddle.has_value());
    for (const auto& result : BothWays(Surface{Flat(0.0)}, Surface{*saddle}, 4)) {
        std::vector<Point3> ends;
        for (const IntersectionBranch& branch : result.Branches) {
            const BSplineCurve* c = branch.Curve3d.Target<BSplineCurve>();
            REQUIRE(c != nullptr);
            ends.push_back(c->Poles.front());
            ends.push_back(c->Poles.back());
        }
        const Point3 node{0.5, 0.5, 0.0};
        std::vector<Point3> atNode;
        std::ranges::copy_if(ends, std::back_inserter(atNode), [&](const Point3& p) {
            return Distance(p, node) <= ctx.GetResolution();
        });
        REQUIRE(atNode.size() == 4);
        for (const Point3& p : atNode) {
            CHECK(p == atNode.front());
        }
    }
}

/// A rational surface, its seam and double knots: fitted cubic pieces.
TEST_CASE("a rational cylinder's section across its seam is fitted on both sides",
          "[intersect][generic][fitted][seam][rational]")
{
    // The ellipse x^2 + z^2 = 1, y = 0.3 x + 0.2 z + 0.1 crosses the
    // cylinder's seam at u = 0 and its double knots at the quarters. The
    // trace cuts it at the seam, so it comes back as one open branch from
    // seam to seam, or as pieces, each a fitted cubic.
    const Surface cylinder{Cylinder()};
    const Surface plane{Oblique()};
    for (const bool swapped : {false, true}) {
        const auto result =
            swapped ? Intersect(plane, cylinder, ctx) : Intersect(cylinder, plane, ctx);
        INFO(IntersectTest::ErrorText(result));
        REQUIRE(result.has_value());
        REQUIRE_FALSE(result->Branches.empty());
        REQUIRE(IntersectTest::ConnectivityOf(*result, ctx.GetResolution()).Curves == 1);
        const Surface& first = swapped ? plane : cylinder;
        const Surface& second = swapped ? cylinder : plane;
        for (const IntersectionBranch& branch : result->Branches) {
            CheckRepresentation(branch, first, second);
            CheckDeviation(branch, first, second);
            for (const double t : IntersectTest::SamplesOf(branch.Range, DenseSamples)) {
                const Point3 p = Eval(branch.Curve3d, t);
                CHECK(std::abs(std::hypot(p.X, p.Z) - 1.0) <= 2.0 * branch.Bound);
                CHECK(std::abs(p.Y - (0.3 * p.X + 0.2 * p.Z + 0.1)) <= 2.0 * branch.Bound);
            }
        }
    }
}

/// A fitted branch moved back from about the origin stays certified.
TEST_CASE("a fitted branch far from the origin keeps its certificate",
          "[intersect][generic][fitted][translation]")
{
    // The marcher fits about the origin and moves the poles back: the moved
    // cubic must still pass the independent checks.
    const Vec3 shift{1000.0, -250.0, 125.0};
    BothWays(Surface{Flat(0.1, shift)}, Surface{Paraboloid(shift)}, 1);
}
