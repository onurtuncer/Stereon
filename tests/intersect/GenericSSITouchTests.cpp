// SPDX-FileCopyrightText: 2026 Onur Tuncer and Stereon contributors
// SPDX-License-Identifier: MPL-2.0
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

// Isolated touches in the generic SSI (ADR-0010): polynomial and rational
// B-spline surfaces meeting at one point where they share a tangent plane and
// part on every side. Each answer is held to a closed form written here: one
// point, no branch, its parameters on both surfaces, and a bound within the
// resolution for an exact touch. The same answer, moved accordingly, under
// exchange of the surfaces, reversal and transposition of parameters, a far
// translation and scaling by powers of two (ADR-0053, MR-01 to MR-04). Near
// events: a gap within the tolerance with the surfaces apart is a declared
// touch (ADR-0050); a small loop of the zero set wider than the resolution is
// never reported as a point; four tolerances apart is proved empty. A touch
// on a knot line of either surface, or on a crossing of two, is one point
// (issue #384), the same under knot insertion; a touch on a cut of the
// requested domain is a declared exclusion and fails closed.

#include <catch2/catch_test_macros.hpp>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <functional>
#include <limits>
#include <numbers>
#include <string>
#include <utility>
#include <vector>

import Stereon.Intersect;

#include "Checks.hpp"

using Stereon::Box2;
using Stereon::BSplineSurface;
using Stereon::Context;
using Stereon::ErrorCode;
using Stereon::ParameterDirection;
using Stereon::Point2;
using Stereon::Point3;
using Stereon::Surface;

namespace {

const Context ctx = Context::Default();
/// A pair tolerance ten resolutions wide, as for the tangencies.
constexpr double tolerance = 1e-4;
constexpr double Pi = std::numbers::pi;

/// z = alpha x'^2 + beta y'^2 over the unit square, x' = x - 1/2, biquadratic:
/// the Bernstein coefficients of x'^2 over [0, 1] are 1/4, -1/4 and 1/4.
BSplineSurface Bowl(const double alpha, const double beta, const double lift = 0.0)
{
    constexpr std::array<double, 3> square{0.25, -0.25, 0.25};
    std::vector<Point3> poles;
    for (std::size_t i = 0; i < 3; ++i) {
        for (std::size_t j = 0; j < 3; ++j) {
            poles.push_back({static_cast<double>(i) / 2.0, static_cast<double>(j) / 2.0,
                             lift + alpha * square.at(i) + beta * square.at(j)});
        }
    }
    const std::vector<double> knots{0.0, 0.0, 0.0, 1.0, 1.0, 1.0};
    const auto made = Stereon::MakeBSplineSurface(2, 2, knots, knots, poles, {});
    REQUIRE(made.has_value());
    return *made;
}

/// z = (u - 1/2)^2 + (v - 1/2)^4: an isolated touch whose relative
/// Hessian at the zero has rank one. The exact Bernstein coefficients
/// are alternating +/-1/4 and +/-1/16, respectively.
BSplineSurface QuarticBowl()
{
    constexpr std::array<double, 3> square{0.25, -0.25, 0.25};
    constexpr std::array<double, 5> fourth{0.0625, -0.0625, 0.0625, -0.0625, 0.0625};
    std::vector<Point3> poles;
    for (std::size_t i = 0; i < square.size(); ++i) {
        for (std::size_t j = 0; j < fourth.size(); ++j) {
            poles.push_back({static_cast<double>(i) / 2.0, static_cast<double>(j) / 4.0,
                             square.at(i) + fourth.at(j)});
        }
    }
    const std::vector<double> u{0.0, 0.0, 0.0, 1.0, 1.0, 1.0};
    const std::vector<double> v{0.0, 0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0, 1.0};
    const auto made = Stereon::MakeBSplineSurface(2, 4, u, v, poles, {});
    REQUIRE(made.has_value());
    return *made;
}

/// A bilinear plane through `origin`, spanned by x and y over the unit
/// square, lx and ly long.
BSplineSurface PlanePatch(const Point3& origin, const Point3& x, const Point3& y, const double lx,
                          const double ly)
{
    std::vector<Point3> poles;
    for (const double i : {0.0, 1.0}) {
        for (const double j : {0.0, 1.0}) {
            poles.push_back({origin.X + i * lx * x.X + j * ly * y.X,
                             origin.Y + i * lx * x.Y + j * ly * y.Y,
                             origin.Z + i * lx * x.Z + j * ly * y.Z});
        }
    }
    const std::vector<double> knots{0.0, 0.0, 1.0, 1.0};
    const auto made = Stereon::MakeBSplineSurface(1, 1, knots, knots, poles, {});
    REQUIRE(made.has_value());
    return *made;
}

/// z = height over [-1, 2]^2: wider than the bowls.
BSplineSurface Wide(const double height)
{
    return PlanePatch({-1.0, -1.0, height}, {1.0, 0.0, 0.0}, {0.0, 1.0, 0.0}, 3.0, 3.0);
}

/// The rational quadratic arc of the unit circle from angle a0 to a1.
struct CircleArc {
    std::array<std::array<double, 2>, 3> Poles;
    std::array<double, 3> Weights;
};

/// The arc's ends, its tangents' meeting point, and the cosine of half the
/// span as the middle weight.
CircleArc ArcOf(const double a0, const double a1)
{
    const double half = 0.5 * (a1 - a0);
    const double middle = 0.5 * (a0 + a1);
    const double c = std::cos(half);
    return {{{{std::cos(a0), std::sin(a0)},
              {std::cos(middle) / c, std::sin(middle) / c},
              {std::cos(a1), std::sin(a1)}}},
            {1.0, c, 1.0}};
}

/// A patch of the unit sphere about `centre`: longitudes of the arc `turn`
/// about the z axis, latitudes from -40 to 40 degrees, exact, the products of
/// the two arcs' poles and weights.
BSplineSurface SpherePatch(const Point3& centre, const CircleArc& turn)
{
    const CircleArc latitude = ArcOf(-2.0 * Pi / 9.0, 2.0 * Pi / 9.0);
    std::vector<Point3> poles;
    std::vector<double> weights;
    for (std::size_t i = 0; i < 3; ++i) {
        for (std::size_t j = 0; j < 3; ++j) {
            const auto [cx, cy] = turn.Poles.at(i);
            const auto [rho, z] = latitude.Poles.at(j);
            poles.push_back({centre.X + rho * cx, centre.Y + rho * cy, centre.Z + z});
            weights.push_back(turn.Weights.at(i) * latitude.Weights.at(j));
        }
    }
    const std::vector<double> knots{0.0, 0.0, 0.0, 1.0, 1.0, 1.0};
    const auto made = Stereon::MakeBSplineSurface(2, 2, knots, knots, poles, weights);
    REQUIRE(made.has_value());
    return *made;
}

/// The unit sphere about the origin near (1, 0, 0): longitudes -40 to 40.
BSplineSurface EastCap()
{
    return SpherePatch({0.0, 0.0, 0.0}, ArcOf(-2.0 * Pi / 9.0, 2.0 * Pi / 9.0));
}

/// The unit sphere about (2, 0, 0) near (1, 0, 0): longitudes 140 to 220.
BSplineSurface WestCap()
{
    return SpherePatch({2.0, 0.0, 0.0}, ArcOf(7.0 * Pi / 9.0, 11.0 * Pi / 9.0));
}

/// The plane x = 1 over y, z in [-1.5, 1.5].
BSplineSurface Wall()
{
    return PlanePatch({1.0, -1.5, -1.5}, {0.0, 1.0, 0.0}, {0.0, 0.0, 1.0}, 3.0, 3.0);
}

// --- Transformations of the input -----------------------------------------

/// The surface with every pole moved by f: a NURBS surface follows exactly.
BSplineSurface Mapped(BSplineSurface s, const std::function<Point3(const Point3&)>& f)
{
    for (Point3& p : s.Poles) {
        p = f(p);
    }
    return s;
}

/// The number of poles along v.
std::size_t CountV(const BSplineSurface& s)
{
    return s.KnotsV.size() - static_cast<std::size_t>(s.DegreeV) - 1;
}

/// The same surface, u running backwards: poles reversed along u.
BSplineSurface ReversedU(const BSplineSurface& s)
{
    const std::size_t nv = CountV(s);
    const std::size_t nu = s.Poles.size() / nv;
    std::vector<Point3> poles(s.Poles.size());
    std::vector<double> weights(s.Weights.size());
    for (std::size_t i = 0; i < nu; ++i) {
        for (std::size_t j = 0; j < nv; ++j) {
            poles[(nu - 1 - i) * nv + j] = s.Poles[i * nv + j];
            if (!weights.empty()) {
                weights[(nu - 1 - i) * nv + j] = s.Weights[i * nv + j];
            }
        }
    }
    std::vector<double> knots;
    for (auto k = s.KnotsU.rbegin(); k != s.KnotsU.rend(); ++k) {
        knots.push_back(1.0 - *k);
    }
    const auto made =
        Stereon::MakeBSplineSurface(s.DegreeU, s.DegreeV, knots, s.KnotsV, poles, weights);
    REQUIRE(made.has_value());
    return *made;
}

/// The same surface, u and v exchanged.
BSplineSurface Transposed(const BSplineSurface& s)
{
    const std::size_t nv = CountV(s);
    const std::size_t nu = s.Poles.size() / nv;
    std::vector<Point3> poles(s.Poles.size());
    std::vector<double> weights(s.Weights.size());
    for (std::size_t i = 0; i < nu; ++i) {
        for (std::size_t j = 0; j < nv; ++j) {
            poles[j * nu + i] = s.Poles[i * nv + j];
            if (!weights.empty()) {
                weights[j * nu + i] = s.Weights[i * nv + j];
            }
        }
    }
    const auto made =
        Stereon::MakeBSplineSurface(s.DegreeV, s.DegreeU, s.KnotsV, s.KnotsU, poles, weights);
    REQUIRE(made.has_value());
    return *made;
}

/// A translation and a scale applied to space, and its inverse.
struct Motion {
    double Scale = 1.0;
    Point3 Shift{0.0, 0.0, 0.0};
    /// The point moved.
    [[nodiscard]] Point3 Forward(const Point3& p) const
    {
        return {Scale * p.X + Shift.X, Scale * p.Y + Shift.Y, Scale * p.Z + Shift.Z};
    }
    /// The moved point taken back.
    [[nodiscard]] Point3 Back(const Point3& p) const
    {
        return {(p.X - Shift.X) / Scale, (p.Y - Shift.Y) / Scale, (p.Z - Shift.Z) / Scale};
    }
};

/// The context with its resolution and ceiling scaled by a power of two,
/// the ceiling moved first when both grow.
Context Scaled(const double scale)
{
    const double resolution = ctx.GetResolution() * scale;
    const double ceiling = ctx.GetToleranceCeiling() * scale;
    return scale >= 1.0 ? ctx.WithToleranceCeiling(ceiling).WithResolution(resolution)
                        : ctx.WithResolution(resolution).WithToleranceCeiling(ceiling);
}

/// The result is the closed form, moved: one point at the touch, no branch,
/// its bound within `bound`, its parameters on both surfaces at it.
void CheckTouch(const Stereon::SurfaceSurfaceIntersection& r, const Surface& a, const Surface& b,
                const Point3& touch, const Motion& motion, const double resolution,
                const double bound)
{
    REQUIRE(r.Overlaps.empty());
    REQUIRE(r.Branches.empty());
    REQUIRE(r.Points.size() == 1);
    const Stereon::IntersectionPoint& p = r.Points.front();
    REQUIRE(p.Bound <= bound);
    const double largest =
        std::max({std::abs(motion.Shift.X), std::abs(motion.Shift.Y), std::abs(motion.Shift.Z)}) +
        4.0 * motion.Scale;
    const double rounding = 8.0 * std::numeric_limits<double>::epsilon() * largest;
    INFO("point (" << p.Position.X << ", " << p.Position.Y << ", " << p.Position.Z << ")");
    REQUIRE(Distance(motion.Back(p.Position), touch) <= 4.0 * resolution / motion.Scale);
    REQUIRE(Distance(Eval(a, p.OnA), p.Position) <= p.Bound + rounding);
    REQUIRE(Distance(Eval(b, p.OnB), p.Position) <= p.Bound + rounding);
}

/// Intersect the moved surfaces with the tolerance and resolution scaled
/// alike, in both orders, and check each against the moved touch.
void CheckMoved(const BSplineSurface& sa, const BSplineSurface& sb, const Point3& touch,
                const Motion& motion)
{
    const auto move = [&](const Point3& p) { return motion.Forward(p); };
    const Surface a{Mapped(sa, move)};
    const Surface b{Mapped(sb, move)};
    const Context scaled = Scaled(motion.Scale);
    for (const bool swapped : {false, true}) {
        INFO("scale " << motion.Scale << " shift (" << motion.Shift.X << ", " << motion.Shift.Y
                      << ", " << motion.Shift.Z << ")" << (swapped ? " swapped" : ""));
        const auto result = swapped ? Intersect(b, Box2::Everything(), a, Box2::Everything(),
                                                tolerance * motion.Scale, scaled)
                                    : Intersect(a, Box2::Everything(), b, Box2::Everything(),
                                                tolerance * motion.Scale, scaled);
        INFO(IntersectTest::ErrorText(result));
        REQUIRE(result.has_value());
        CheckTouch(*result, swapped ? b : a, swapped ? a : b, touch, motion, scaled.GetResolution(),
                   scaled.GetResolution());
    }
}

/// The surface with knots inserted, each once (Boehm's algorithm): the same
/// surface, its poles exact in doubles where the data are dyadic.
BSplineSurface WithKnots(BSplineSurface s, const std::vector<double>& u,
                         const std::vector<double>& v)
{
    for (const double k : u) {
        auto inserted = Stereon::InsertKnot(s, ParameterDirection::U, k);
        REQUIRE(inserted.has_value());
        s = std::move(*inserted);
    }
    for (const double k : v) {
        auto inserted = Stereon::InsertKnot(s, ParameterDirection::V, k);
        REQUIRE(inserted.has_value());
        s = std::move(*inserted);
    }
    return s;
}

/// A closed rational angular chart times a quadratic meridian:
/// r(v) = 1 - (v - 1/2)^2, z(v) = v - 1/2. Against x = 1 its
/// only common point is East: positive weights imply angular x <= 1,
/// with equality only at the seam, and r <= 1, with equality at v = 1/2.
BSplineSurface SeamBelly()
{
    const std::array<std::array<double, 2>, 9> circle{{{1.0, 0.0},
                                                       {1.0, 1.0},
                                                       {0.0, 1.0},
                                                       {-1.0, 1.0},
                                                       {-1.0, 0.0},
                                                       {-1.0, -1.0},
                                                       {0.0, -1.0},
                                                       {1.0, -1.0},
                                                       {1.0, 0.0}}};
    constexpr std::array<double, 3> radial{0.75, 1.25, 0.75};
    constexpr std::array<double, 3> axial{-0.5, 0.0, 0.5};
    const double middleWeight = std::sqrt(0.5);
    std::vector<Point3> poles;
    std::vector<double> weights;
    for (std::size_t i = 0; i < circle.size(); ++i) {
        for (std::size_t j = 0; j < radial.size(); ++j) {
            poles.push_back(
                {radial.at(j) * circle.at(i)[0], radial.at(j) * circle.at(i)[1], axial.at(j)});
            weights.push_back(i % 2 == 0 ? 1.0 : middleWeight);
        }
    }
    const std::vector<double> u{0.0, 0.0, 0.0, 0.25, 0.25, 0.5, 0.5, 0.75, 0.75, 1.0, 1.0, 1.0};
    const std::vector<double> v{0.0, 0.0, 0.0, 1.0, 1.0, 1.0};
    const auto made = Stereon::MakeBSplineSurface(2, 2, u, v, poles, weights);
    REQUIRE(made.has_value());
    return *made;
}

const Point3 BowlBottom{0.5, 0.5, 0.0};
const Point3 East{1.0, 0.0, 0.0};

} // namespace

/// A polynomial touch at a bowl's bottom, and two bowls back to back.
TEST_CASE("a polynomial bowl touching a plane, or another bowl, is one point",
          "[intersect][generic][touch]")
{
    // Before isolated touches were settled, these failed closed.
    CheckMoved(Bowl(1.0, 2.0), Wide(0.0), BowlBottom, {});
    CheckMoved(Bowl(1.0, 1.0), Bowl(-2.0, -1.0), BowlBottom, {});
}

/// Rational touches: an exact sphere on a plane, and two exact spheres.
TEST_CASE("an exact sphere touching a plane, or another sphere, is one point",
          "[intersect][generic][touch][rational]")
{
    CheckMoved(EastCap(), Wall(), East, {});
    CheckMoved(EastCap(), WestCap(), East, {});
}

/// MR-01 to MR-04 on the touch fixtures.
TEST_CASE("touch answers move with the surfaces", "[intersect][generic][touch][metamorphic]")
{
    SECTION("MR-01: translations, exact in binary")
    {
        for (const Point3 shift : {Point3{16.0, -32.0, 8.0}, Point3{1024.0, -2048.0, 512.0},
                                   Point3{-4096.0, 256.0, 1024.0}}) {
            CheckMoved(Bowl(1.0, 2.0), Wide(0.0), BowlBottom, {1.0, shift});
            CheckMoved(EastCap(), WestCap(), East, {1.0, shift});
        }
    }
    SECTION("MR-03: scaling by powers of two, with the tolerance and resolution")
    {
        for (const int k : {-6, 3, 10}) {
            CheckMoved(Bowl(1.0, 1.0), Bowl(-2.0, -1.0), BowlBottom,
                       {std::ldexp(1.0, k), Point3{}});
            CheckMoved(EastCap(), Wall(), East, {std::ldexp(1.0, k), Point3{}});
        }
    }
    SECTION("MR-04: reversed and transposed parameters leave the point in place")
    {
        CheckMoved(ReversedU(Bowl(1.0, 2.0)), Transposed(Wide(0.0)), BowlBottom, {});
        CheckMoved(Transposed(ReversedU(EastCap())), ReversedU(WestCap()), East, {});
    }
    // MR-02, the exchange of the surfaces, is in every CheckMoved.
}

/// Near events: gaps within and beyond the tolerance, on either side.
TEST_CASE("a gap within the tolerance apart is a declared touch; a wider loop is never a point",
          "[intersect][generic][touch][near-event]")
{
    const Surface bowl{Bowl(1.0, 2.0)};
    for (const bool swapped : {false, true}) {
        INFO((swapped ? "swapped" : "in order"));
        const auto run = [&](const double height) {
            const Surface flat{Wide(height)};
            return swapped ? Intersect(flat, Box2::Everything(), bowl, Box2::Everything(),
                                       tolerance, ctx)
                           : Intersect(bowl, Box2::Everything(), flat, Box2::Everything(),
                                       tolerance, ctx);
        };
        SECTION("half a tolerance below the bottom: apart, a declared touch")
        {
            const auto result = run(-0.5 * tolerance);
            INFO(IntersectTest::ErrorText(result));
            REQUIRE(result.has_value());
            REQUIRE(result->Branches.empty());
            REQUIRE(result->Points.size() == 1);
            const Stereon::IntersectionPoint& p = result->Points.front();
            REQUIRE(p.Bound <= tolerance);
            REQUIRE(p.Bound >= 0.5 * tolerance - 4.0 * ctx.GetResolution());
            REQUIRE(std::abs(p.Position.X - 0.5) <= 4.0 * ctx.GetResolution());
            REQUIRE(std::abs(p.Position.Y - 0.5) <= 4.0 * ctx.GetResolution());
        }
        SECTION("four tolerances below: proved apart")
        {
            const auto result = run(-4.0 * tolerance);
            INFO(IntersectTest::ErrorText(result));
            REQUIRE(result.has_value());
            REQUIRE(result->IsEmpty());
        }
        SECTION("half a tolerance above: a loop of radius about 0.007, never a point")
        {
            const double height = 0.5 * tolerance;
            const auto result = run(height);
            INFO(IntersectTest::ErrorText(result));
            if (result) {
                REQUIRE(result->Points.empty());
                REQUIRE_FALSE(result->Branches.empty());
                for (const Stereon::IntersectionBranch& branch : result->Branches) {
                    for (const double t : IntersectTest::SamplesOf(branch.Range, 32)) {
                        const Point3 q = Eval(branch.Curve3d, t);
                        const double x = q.X - 0.5;
                        const double y = q.Y - 0.5;
                        REQUIRE(std::abs(x * x + 2.0 * y * y - height) <=
                                4.0 * ctx.GetResolution());
                    }
                }
            } else {
                REQUIRE(result.error().GetCode() == ErrorCode::IntersectionFailed);
            }
        }
    }
}

/// Issue #384: a touch on a knot line is in no single Bezier patch; the
/// proof runs on boxes tiled by the patches around it. The bowl's bottom
/// (1/2, 1/2) is at the plane's parameters (1/2, 1/2) of [-1, 2]^2, so a
/// knot at 1/2 of either surface runs through the touch.
TEST_CASE("a touch on a knot line of either surface is one point",
          "[intersect][generic][touch][knot]")
{
    const BSplineSurface bowl = Bowl(1.0, 2.0);
    const BSplineSurface flat = Wide(0.0);
    SECTION("the bowl's bottom on a knot line, and on a crossing of two")
    {
        // Before knot lines were settled, the first of these failed closed.
        CheckMoved(WithKnots(bowl, {0.5}, {}), flat, BowlBottom, {});
        CheckMoved(WithKnots(bowl, {}, {0.5}), flat, BowlBottom, {});
        CheckMoved(WithKnots(bowl, {0.5}, {0.5}), flat, BowlBottom, {});
    }
    SECTION("the plane's knot lines under the foot, one and both")
    {
        CheckMoved(bowl, WithKnots(flat, {0.5}, {}), BowlBottom, {});
        CheckMoved(bowl, WithKnots(flat, {0.5}, {0.5}), BowlBottom, {});
    }
    SECTION("knot lines of both surfaces through the touch")
    {
        CheckMoved(WithKnots(bowl, {0.5}, {0.5}), WithKnots(flat, {0.5}, {0.5}), BowlBottom, {});
    }
    SECTION("two bowls back to back, each with its bottom on a knot line")
    {
        CheckMoved(WithKnots(Bowl(1.0, 1.0), {0.5}, {}), WithKnots(Bowl(-2.0, -1.0), {}, {0.5}),
                   BowlBottom, {});
    }
    SECTION("a rational sphere touching its tangent plane on a simple knot")
    {
        const BSplineSurface cap = WithKnots(EastCap(), {0.5}, {0.5});
        CheckMoved(cap, Wall(), East, {});
        CheckMoved(cap, WithKnots(Wall(), {0.5}, {}), East, {});
    }
    SECTION("a double knot at the touch, multiplicity the degree, exact")
    {
        CheckMoved(WithKnots(bowl, {0.5, 0.5}, {}), flat, BowlBottom, {});
    }
    SECTION("knot insertion as a metamorphic relation: the answer is unchanged")
    {
        for (const double k : {0.125, 0.25, 0.375, 0.5, 0.625, 0.75, 0.875}) {
            CheckMoved(WithKnots(bowl, {k}, {}), WithKnots(flat, {}, {k}), BowlBottom, {});
        }
    }
    SECTION("MR-01 and MR-03: the knotted surfaces moved and scaled")
    {
        const BSplineSurface knotted = WithKnots(bowl, {0.5}, {0.5});
        for (const Point3 shift : {Point3{16.0, -32.0, 8.0}, Point3{1024.0, -2048.0, 512.0}}) {
            CheckMoved(knotted, WithKnots(flat, {0.5}, {}), BowlBottom, {1.0, shift});
        }
        for (const int k : {-6, 3, 10}) {
            CheckMoved(knotted, flat, BowlBottom, {std::ldexp(1.0, k), Point3{}});
        }
    }
    SECTION("MR-01: an exact rigid rotation of the knotted surfaces")
    {
        const auto rotate = [](const Point3& p) -> Point3 { return {p.Z, p.X, p.Y}; };
        const BSplineSurface knotted = WithKnots(bowl, {0.5}, {0.5});
        CheckMoved(Mapped(knotted, rotate), Mapped(WithKnots(flat, {0.5}, {}), rotate),
                   rotate(BowlBottom), {});
    }
    SECTION("MR-04: reversed and transposed parameters leave the point in place")
    {
        const BSplineSurface knotted = WithKnots(bowl, {0.5}, {0.5});
        CheckMoved(ReversedU(knotted), flat, BowlBottom, {});
        CheckMoved(Transposed(knotted), WithKnots(flat, {}, {0.5}), BowlBottom, {});
        CheckMoved(Transposed(ReversedU(knotted)), Transposed(WithKnots(flat, {0.5}, {0.5})),
                   BowlBottom, {});
    }
}

/// Near events on the knotted bowl: as on the plain one, a gap within the
/// tolerance is a declared touch, four tolerances below is proved apart, and
/// a loop above is never a point.
TEST_CASE("near a touch on a knot line: declared within the tolerance, apart beyond it",
          "[intersect][generic][touch][knot][near-event]")
{
    const Surface bowl{WithKnots(Bowl(1.0, 2.0), {0.5}, {0.5})};
    for (const bool swapped : {false, true}) {
        INFO((swapped ? "swapped" : "in order"));
        const auto run = [&](const double height) {
            const Surface flat{WithKnots(Wide(height), {0.5}, {})};
            return swapped ? Intersect(flat, Box2::Everything(), bowl, Box2::Everything(),
                                       tolerance, ctx)
                           : Intersect(bowl, Box2::Everything(), flat, Box2::Everything(),
                                       tolerance, ctx);
        };
        SECTION("half a tolerance below the bottom: apart, a declared touch")
        {
            const auto result = run(-0.5 * tolerance);
            INFO(IntersectTest::ErrorText(result));
            REQUIRE(result.has_value());
            REQUIRE(result->Branches.empty());
            REQUIRE(result->Overlaps.empty());
            REQUIRE(result->Points.size() == 1);
            const Stereon::IntersectionPoint& p = result->Points.front();
            REQUIRE(p.Bound <= tolerance);
            REQUIRE(p.Bound >= 0.5 * tolerance - 4.0 * ctx.GetResolution());
            REQUIRE(std::abs(p.Position.X - 0.5) <= 4.0 * ctx.GetResolution());
            REQUIRE(std::abs(p.Position.Y - 0.5) <= 4.0 * ctx.GetResolution());
        }
        SECTION("four tolerances below: proved apart")
        {
            const auto result = run(-4.0 * tolerance);
            INFO(IntersectTest::ErrorText(result));
            REQUIRE(result.has_value());
            REQUIRE(result->IsEmpty());
        }
        SECTION("half a tolerance above: a loop, never a point")
        {
            const auto result = run(0.5 * tolerance);
            INFO(IntersectTest::ErrorText(result));
            if (result) {
                REQUIRE(result->Points.empty());
                REQUIRE(result->Overlaps.empty());
                REQUIRE_FALSE(result->Branches.empty());
            } else {
                REQUIRE(result.error().GetCode() == ErrorCode::IntersectionFailed);
            }
        }
    }
}

/// A declared exclusion: a touch on a cut of the requested domain has no box
/// of the searched domain strictly about it, and fails closed.
TEST_CASE("a touch on a cut of the requested domain fails closed",
          "[intersect][generic][touch][special]")
{
    const Surface bowl{WithKnots(Bowl(1.0, 2.0), {0.5}, {})};
    const Surface flat{Wide(0.0)};
    const Box2 half{Stereon::Interval{0.0, 0.5}, Stereon::Interval{0.0, 1.0}};
    for (const bool swapped : {false, true}) {
        const auto result = swapped
                                ? Intersect(flat, Box2::Everything(), bowl, half, tolerance, ctx)
                                : Intersect(bowl, half, flat, Box2::Everything(), tolerance, ctx);
        INFO(IntersectTest::ErrorText(result));
        REQUIRE_FALSE(result.has_value());
        REQUIRE(result.error().GetCode() == ErrorCode::IntersectionFailed);
    }
}

/// Issue #383: the north pole is a collapsed parameter edge. Use exact
/// endpoint coordinates so the test does not depend on cos(pi/2) rounding.
TEST_CASE("a rational spherical sector touching a plane at its pole is one point",
          "[intersect][generic][touch][rational][pole]")
{
    const CircleArc turn = ArcOf(-Pi / 4.0, Pi / 4.0);
    const std::array<double, 3> rho{1.0, 1.0, 0.0};
    const std::array<double, 3> z{0.0, 1.0, 1.0};
    const std::array<double, 3> w{1.0, std::sqrt(0.5), 1.0};
    std::vector<Point3> poles;
    std::vector<double> weights;
    for (std::size_t i = 0; i < 3; ++i) {
        for (std::size_t j = 0; j < 3; ++j) {
            poles.push_back(
                {rho.at(j) * turn.Poles.at(i)[0], rho.at(j) * turn.Poles.at(i)[1], z.at(j)});
            weights.push_back(turn.Weights.at(i) * w.at(j));
        }
    }
    const std::vector<double> knots{0.0, 0.0, 0.0, 1.0, 1.0, 1.0};
    const auto cap = Stereon::MakeBSplineSurface(2, 2, knots, knots, poles, weights);
    REQUIRE(cap.has_value());
    const Point3 north{0.0, 0.0, 1.0};
    CheckMoved(*cap, Wide(1.0), north, {});
    CheckMoved(Transposed(ReversedU(*cap)), Wide(1.0), north, {});
    CheckMoved(ReversedU(Transposed(*cap)), Wide(1.0), north, {});

    // General rigid motion, and a power-of-two change of spatial units.
    const auto rotate = [](const Point3& p) -> Point3 {
        return {0.6 * p.X - 0.48 * p.Y + 0.64 * p.Z, 0.8 * p.X + 0.36 * p.Y - 0.48 * p.Z,
                0.8 * p.Y + 0.6 * p.Z};
    };
    CheckMoved(Mapped(*cap, rotate), Mapped(Wide(1.0), rotate), rotate(north), {});
    CheckMoved(*cap, Wide(1.0), north, {8.0, {16.0, -32.0, 8.0}});

    // Insert a double knot at 1/2 in v by rational de Casteljau.
    // The endpoint is unchanged and the refined pieces share their midpoint.
    std::vector<Point3> refinedPoles;
    std::vector<double> refinedWeights;
    for (std::size_t i = 0; i < 3; ++i) {
        const auto blend = [](const Point3& a, double wa, const Point3& b, double wb) {
            return Point3{(wa * a.X + wb * b.X) / (wa + wb), (wa * a.Y + wb * b.Y) / (wa + wb),
                          (wa * a.Z + wb * b.Z) / (wa + wb)};
        };
        const Point3& a = poles.at(3 * i);
        const Point3& b = poles.at(3 * i + 1);
        const Point3& d = poles.at(3 * i + 2);
        const double wa = weights.at(3 * i);
        const double wb = weights.at(3 * i + 1);
        const double wd = weights.at(3 * i + 2);
        const Point3 ab = blend(a, wa, b, wb);
        const Point3 bd = blend(b, wb, d, wd);
        const double wab = 0.5 * (wa + wb);
        const double wbd = 0.5 * (wb + wd);
        refinedPoles.insert(refinedPoles.end(), {a, ab, blend(ab, wab, bd, wbd), bd, d});
        refinedWeights.insert(refinedWeights.end(), {wa, wab, 0.5 * (wab + wbd), wbd, wd});
    }
    const std::vector<double> refinedKnots{0.0, 0.0, 0.0, 0.5, 0.5, 1.0, 1.0, 1.0};
    const auto refined =
        Stereon::MakeBSplineSurface(2, 2, knots, refinedKnots, refinedPoles, refinedWeights);
    REQUIRE(refined.has_value());
    CheckMoved(*refined, Wide(1.0), north, {});

    // A small positive gap and a sub-resolution intersection may be settled
    // at the pole, but a resolved section must never become a point.
    const double resolution = ctx.GetResolution();
    CheckMoved(*cap, Wide(1.0 + 0.25 * resolution), north, {});
    CheckMoved(*cap, Wide(1.0 - 0.03125 * resolution * resolution), north, {});
    const Surface sphere{*cap};
    for (const bool swapped : {false, true}) {
        const auto run = [&](double height) {
            const Surface flat{Wide(height)};
            return swapped ? Intersect(flat, Box2::Everything(), sphere, Box2::Everything(),
                                       tolerance, ctx)
                           : Intersect(sphere, Box2::Everything(), flat, Box2::Everything(),
                                       tolerance, ctx);
        };
        const auto apart = run(1.0 + 4.0 * tolerance);
        REQUIRE(apart.has_value());
        REQUIRE(apart->IsEmpty());
        const auto section = run(1.0 - 0.5 * tolerance);
        if (section) {
            REQUIRE(section->Points.empty());
            REQUIRE_FALSE(section->Branches.empty());
        } else {
            REQUIRE(section.error().GetCode() == ErrorCode::IntersectionFailed);
        }
    }
}

/// The closed chart has one spatial support point at two equivalent seam parameters.
TEST_CASE("a rational closed chart touching a plane on its seam is one point",
          "[intersect][generic][touch][seam]")
{
    CheckMoved(SeamBelly(), Wall(), East, {});
    CheckMoved(Transposed(ReversedU(SeamBelly())), Wall(), East, {});
    CheckMoved(SeamBelly(), Wall(), East, {8.0, {16.0, -32.0, 64.0}});
    const auto shear = [](const Point3 p) { return Point3{p.X + 0.5 * p.Y, p.Y, p.Z}; };
    CheckMoved(Mapped(SeamBelly(), shear), Mapped(Wall(), shear), shear(East), {});
}

/// Moving the cover inward produces a resolved section, not an isolated touch.
TEST_CASE("a resolved section beside a closed seam is never reported as one point",
          "[intersect][generic][touch][seam][near-event]")
{
    const Surface belly{SeamBelly()};
    const Surface plane{Mapped(Wall(), [](Point3 p) {
        p.X -= 0x1p-12;
        return p;
    })};
    for (const bool swapped : {false, true}) {
        const auto& a = swapped ? plane : belly;
        const auto& b = swapped ? belly : plane;
        const auto result = Intersect(a, Box2::Everything(), b, Box2::Everything(), tolerance, ctx);
        if (result) {
            REQUIRE(result->Points.empty());
            REQUIRE_FALSE(result->Branches.empty());
        } else {
            REQUIRE(result.error().GetCode() == ErrorCode::IntersectionFailed);
        }
    }
}

/// The independent oracle is a sum of two nonnegative even powers,
/// vanishing only at the centre. Positive-definite Hessian tests alone
/// cannot certify this contact. No branch or overlap may be published.
TEST_CASE("a rank-one quartic touch against a plane is one point",
          "[intersect][generic][touch][higher-order]")
{
    CheckMoved(QuarticBowl(), Wide(0.0), BowlBottom, {});
}

/// Exact rigid motion, scale, operand and parameter changes preserve the
/// reduced polynomial and its unique spatial zero.
TEST_CASE("rank-one quartic contacts survive exact chart and frame changes",
          "[intersect][generic][touch][higher-order][metamorphic]")
{
    CheckMoved(Transposed(ReversedU(QuarticBowl())), Wide(0.0), BowlBottom, {});
    CheckMoved(QuarticBowl(), Wide(0.0), BowlBottom, {8.0, {16.0, -32.0, 8.0}});
    const auto rotate = [](const Point3& p) { return Point3{p.Z, p.X, p.Y}; };
    CheckMoved(Mapped(QuarticBowl(), rotate), Mapped(Wide(0.0), rotate), rotate(BowlBottom), {});
}

/// Moving the affine cover off the exact support creates either a gap
/// or a resolved loop. Neither is a single point.
TEST_CASE("quartic contact offsets are not exact isolated contacts",
          "[intersect][generic][touch][higher-order][near-event]")
{
    const Surface bowl{QuarticBowl()};
    for (const bool swapped : {false, true}) {
        const Surface below{Wide(-0.015625)};
        const Surface above{Wide(0.015625)};
        const auto run = [&](const Surface& flat) {
            return swapped ? Intersect(flat, Box2::Everything(), bowl, Box2::Everything(),
                                       tolerance, ctx)
                           : Intersect(bowl, Box2::Everything(), flat, Box2::Everything(),
                                       tolerance, ctx);
        };
        const auto gap = run(below);
        if (gap) {
            REQUIRE(gap->IsEmpty());
        } else {
            REQUIRE(gap.error().GetCode() == ErrorCode::IntersectionFailed);
        }
        const auto loop = run(above);
        if (loop) {
            REQUIRE(loop->Points.empty());
            REQUIRE(loop->Overlaps.empty());
            REQUIRE_FALSE(loop->Branches.empty());
        } else {
            REQUIRE(loop.error().GetCode() == ErrorCode::IntersectionFailed);
        }
    }
}

/// Independent mixed polynomial h=(1+y/4)x^2+3xy^2+3y^4,
/// x=u-1/2-shift, y=v-1/2. For |y|<=1/2, A>=7/8 and
/// 4AC-B^2=y^4(12A-9)>0 off y=0. All control values are dyadic.
BSplineSurface MixedQuarticBowl(const double shift = 0.0, const double quartic = 3.0)
{
    constexpr std::array<double, 3> square{0.25, -0.25, 0.25};
    constexpr std::array<double, 3> linear{-0.5, 0.0, 0.5};
    constexpr std::array<double, 5> threeSquare{0.75, 0.0, -0.25, 0.0, 0.75};
    constexpr std::array<double, 5> fourth{0.0625, -0.0625, 0.0625, -0.0625, 0.0625};
    std::vector<Point3> poles;
    for (std::size_t i = 0; i < square.size(); ++i) {
        const double x = linear[i] - shift;
        const double x2 = square[i] - 2.0 * shift * linear[i] + shift * shift;
        for (std::size_t j = 0; j < threeSquare.size(); ++j) {
            const double v = static_cast<double>(j) / 4.0;
            const double a = 1.0 + (v - 0.5) / 4.0;
            poles.push_back({static_cast<double>(i) / 2.0, v,
                             a * x2 + x * threeSquare[j] + quartic * fourth[j]});
        }
    }
    const std::vector<double> u{0.0, 0.0, 0.0, 1.0, 1.0, 1.0};
    const std::vector<double> v{0.0, 0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0, 1.0};
    const auto made = Stereon::MakeBSplineSurface(2, 4, u, v, poles, {});
    REQUIRE(made.has_value());
    return *made;
}

/// A nonconstant transverse coefficient and a moving stationary manifold.
TEST_CASE("mixed quartic contacts reduce to a unique isolated zero",
          "[intersect][generic][touch][higher-order]")
{
    CheckMoved(MixedQuarticBowl(), Wide(0.0), BowlBottom, {});
    CheckMoved(MixedQuarticBowl(0.125), Wide(0.0), Point3{0.625, 0.5, 0.0}, {});
    CheckMoved(Transposed(ReversedU(MixedQuarticBowl())), Wide(0.0), BowlBottom, {});
    CheckMoved(MixedQuarticBowl(), Wide(0.0), BowlBottom, {8.0, {16.0, -32.0, 8.0}});
}

/// Exact Boehm insertion through the singularity must preserve the
/// result for either operand, including both refined parameter directions.
TEST_CASE("mixed quartic contacts survive midpoint knot refinement",
          "[intersect][generic][touch][higher-order][metamorphic]")
{
    const auto bowl = WithKnots(MixedQuarticBowl(), {0.5}, {0.5});
    const auto cover = WithKnots(Wide(0.0), {0.5}, {0.5});
    CheckMoved(bowl, Wide(0.0), BowlBottom, {});
    CheckMoved(MixedQuarticBowl(), cover, BowlBottom, {});
    CheckMoved(bowl, cover, BowlBottom, {});
    CheckMoved(Transposed(ReversedU(bowl)), cover, BowlBottom, {});
}

/// A sign-changing reduced discriminant and nonzero constant Taylor term
/// cannot be certified as an isolated quartic minimum. The generic fallback
/// may find branches or explicitly refuse, but never return a point alone.
TEST_CASE("reduced quartic sign failures cannot publish an isolated point",
          "[intersect][generic][touch][higher-order][near-event]")
{
    for (const bool offset : {false, true}) {
        const Surface s{MixedQuarticBowl(0.0, offset ? 3.0 : 2.25)};
        const Surface cover{Wide(offset ? 0.015625 : 0.0)};
        for (const bool swapped : {false, true}) {
            const auto& a = swapped ? cover : s;
            const auto& b = swapped ? s : cover;
            const auto r = Intersect(a, Box2::Everything(), b, Box2::Everything(), tolerance, ctx);
            if (r) {
                REQUIRE(r->Overlaps.empty());
                REQUIRE_FALSE(r->Branches.empty());
            } else {
                REQUIRE(r.error().GetCode() == ErrorCode::IntersectionFailed);
            }
        }
    }
}

namespace {

/// Centered x=2u-1, y=2v-1. Exact degree-four Bernstein coefficients
/// for x^4 and 3x^2 are respectively alternating +/-1 and [3,0,-1,0,3].
/// h=x^4+y^4+9 cross*x^2*y^2+tail*x^4*y^4.
BSplineSurface RankZeroBowl(const double cross, const double tail = 0.0)
{
    constexpr std::array<double, 5> fourth{1.0, -1.0, 1.0, -1.0, 1.0};
    constexpr std::array<double, 5> tripleSquare{3.0, 0.0, -1.0, 0.0, 3.0};
    std::vector<Point3> poles;
    for (std::size_t i = 0; i < fourth.size(); ++i) {
        for (std::size_t j = 0; j < fourth.size(); ++j) {
            poles.push_back({static_cast<double>(i) / 4.0, static_cast<double>(j) / 4.0,
                             fourth[i] + fourth[j] + cross * tripleSquare[i] * tripleSquare[j] +
                                 tail * fourth[i] * fourth[j]});
        }
    }
    const std::vector<double> knots{0.0, 0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0, 1.0};
    const auto made = Stereon::MakeBSplineSurface(4, 4, knots, knots, poles, {});
    REQUIRE(made.has_value());
    return *made;
}

} // namespace

/// The exact independent oracle is x^4+y^4, with zero Hessian at the root.
TEST_CASE("a fully degenerate quartic minimum is one isolated SSI point",
          "[intersect][generic][touch][higher-order][rank-zero]")
{
    CheckMoved(RankZeroBowl(0.0), Wide(0.0), BowlBottom, {});
}

/// x^4+y^4-(9/8)x^2*y^2 >= (7/16)(x^4+y^4).
/// The additional eighth-degree term is nonnegative throughout the chart.
TEST_CASE("a mixed quartic minimum with higher order terms is one point",
          "[intersect][generic][touch][higher-order][rank-zero]")
{
    CheckMoved(RankZeroBowl(-0.125, 0.25), Wide(0.0), BowlBottom, {});
}

/// Exact refinement, orientation and frame changes preserve the blow-up proof.
TEST_CASE("rank-zero contacts survive exact chart and frame changes",
          "[intersect][generic][touch][higher-order][rank-zero][metamorphic]")
{
    const auto bowl = RankZeroBowl(-0.125, 0.25);
    const auto plane = Wide(0.0);
    CheckMoved(Transposed(ReversedU(bowl)), plane, BowlBottom, {});
    CheckMoved(bowl, plane, BowlBottom, {8.0, {16.0, -32.0, 8.0}});
    const auto rotate = [](const Point3& p) { return Point3{p.Z, p.X, p.Y}; };
    CheckMoved(Mapped(bowl, rotate), Mapped(plane, rotate), rotate(BowlBottom), {});
    CheckMoved(WithKnots(bowl, {0.5}, {0.5}), WithKnots(plane, {0.5}, {0.5}), BowlBottom, {});
}

/// A sign-changing quartic has four real lines through the origin.
/// A positive cover offset on the pure quartic creates a resolved loop.
/// Neither can be certified by the isolated-point path.
TEST_CASE("rank-zero nonisolated zero sets cannot become one point",
          "[intersect][generic][touch][higher-order][rank-zero][near-event]")
{
    for (const bool offset : {false, true}) {
        const Surface s{RankZeroBowl(offset ? 0.0 : -0.25)};
        const Surface p{Wide(offset ? 0.015625 : 0.0)};
        for (const bool swapped : {false, true}) {
            const auto& a = swapped ? p : s;
            const auto& b = swapped ? s : p;
            const auto r = Intersect(a, Box2::Everything(), b, Box2::Everything(), tolerance, ctx);
            if (r) {
                REQUIRE(r->Overlaps.empty());
                REQUIRE_FALSE(r->Branches.empty());
            } else {
                REQUIRE(r.error().GetCode() == ErrorCode::IntersectionFailed);
            }
        }
    }
}

namespace {

/// Independent dyadic Bernstein fixtures for the remaining singularities.
/// The quartic is positive definite, the cubic factors into three lines,
/// the cusp is y^2=2x^3, and the mixed node has a repeated line factor.
enum class HigherKind { Quartic, Triple, Cusp, Mixed };

/// Construct exact dyadic Bernstein fixtures for the supported singularity classes.
BSplineSurface HigherGraph(const HigherKind kind)
{
    constexpr std::array<double, 3> l2{-0.5, 0.0, 0.5};
    constexpr std::array<double, 3> q2{0.25, -0.25, 0.25};
    constexpr std::array<double, 5> q4{0.75, 0.0, -0.25, 0.0, 0.75};
    constexpr std::array<double, 5> c4{-0.125, 0.0625, 0.0, -0.0625, 0.125};
    constexpr std::array<double, 5> f4{0.0625, -0.0625, 0.0625, -0.0625, 0.0625};
    const int du = kind == HigherKind::Quartic || kind == HigherKind::Cusp ? 4 : 2;
    const int dv = kind == HigherKind::Quartic ? 4 : 2;
    const auto height = [&](std::size_t i, std::size_t j) {
        switch (kind) {
        case HigherKind::Quartic:
            return f4[i] + f4[j] + q4[i] * q4[j];
        case HigherKind::Triple:
            return q2[i] * l2[j] - l2[i] * q2[j];
        case HigherKind::Cusp:
            return q2[j] - 2.0 * c4[i];
        case HigherKind::Mixed:
            return q2[i] * l2[j];
        }
        return 0.0;
    };
    std::vector<Point3> poles;
    for (std::size_t i = 0; i <= static_cast<std::size_t>(du); ++i) {
        for (std::size_t j = 0; j <= static_cast<std::size_t>(dv); ++j) {
            const double z = height(i, j);
            poles.push_back({static_cast<double>(i) / du, static_cast<double>(j) / dv, z});
        }
    }
    std::vector<double> u(static_cast<std::size_t>(du + 1), 0.0);
    u.insert(u.end(), static_cast<std::size_t>(du + 1), 1.0);
    std::vector<double> v(static_cast<std::size_t>(dv + 1), 0.0);
    v.insert(v.end(), static_cast<std::size_t>(dv + 1), 1.0);
    const auto made = Stereon::MakeBSplineSurface(du, dv, u, v, poles, {});
    REQUIRE(made.has_value());
    return *made;
}

/// Evaluate the independent canonical implicit polynomial at a spatial witness.
double HigherResidual(const HigherKind kind, const Point3& p)
{
    const double x = p.X - 0.5;
    const double y = p.Y - 0.5;
    switch (kind) {
    case HigherKind::Triple:
        return x * y * (x - y);
    case HigherKind::Cusp:
        return y * y - 2.0 * x * x * x;
    case HigherKind::Mixed:
        return x * x * y;
    default:
        return x * x * x * x + y * y * y * y + 9.0 * x * x * y * y;
    }
}

/// Enumerate the expected distinct boundary endpoints of the canonical branches.
std::vector<Point3> HigherEnds(const HigherKind kind)
{
    if (kind == HigherKind::Cusp) {
        return {{1, 0, 0}, {1, 1, 0}};
    }
    std::vector<Point3> ends{{0, 0.5, 0}, {1, 0.5, 0}, {0.5, 0, 0}, {0.5, 1, 0}};
    if (kind == HigherKind::Triple) {
        ends.insert(ends.end(), {{0, 0, 0}, {1, 1, 0}});
    }
    return ends;
}

/// Verify every distinct external endpoint and every half-branch's common
/// singular endpoint, its contact type and the original pcurve witnesses.
void CheckHigherGraph(const HigherKind kind, const BSplineSurface& graph,
                      const BSplineSurface& plane)
{
    const Surface a{graph};
    const Surface b{plane};
    const auto ends = HigherEnds(kind);
    const double eps = 8.0 * ctx.GetResolution();
    for (const bool swapped : {false, true}) {
        const Surface& first = swapped ? b : a;
        const Surface& second = swapped ? a : b;
        const auto all = Box2::Everything();
        const auto r = Intersect(first, all, second, all, tolerance, ctx);
        INFO(IntersectTest::ErrorText(r));
        REQUIRE(r.has_value());
        REQUIRE(r->Points.empty());
        REQUIRE(r->Overlaps.empty());
        REQUIRE(r->Branches.size() == ends.size());
        std::vector<std::size_t> hits(ends.size(), 0);
        std::size_t tangencies = 0;
        for (const auto& branch : r->Branches) {
            REQUIRE(branch.Bound <= ctx.GetResolution());
            const double lo = branch.Range.GetLower();
            const double hi = branch.Range.GetUpper();
            const auto p = Eval(branch.Curve3d, lo);
            const auto q = Eval(branch.Curve3d, hi);
            const bool fromNode = Distance(p, BowlBottom) <= eps;
            REQUIRE(fromNode != (Distance(q, BowlBottom) <= eps));
            const Point3 end = fromNode ? q : p;
            const auto matches = [&](const Point3& e) { return Distance(e, end) <= eps; };
            const auto it = std::ranges::find_if(ends, matches);
            REQUIRE(it != ends.end());
            ++hits[static_cast<std::size_t>(it - ends.begin())];
            const bool tangent = kind == HigherKind::Mixed && std::abs(end.X - 0.5) <= eps;
            const auto contact =
                tangent ? Stereon::ContactType::Tangential : Stereon::ContactType::Crossing;
            REQUIRE(branch.Contact == contact);
            tangencies += tangent ? 1U : 0U;
            for (const double fraction : {0.0, 0.25, 0.5, 0.75, 1.0}) {
                const double t = lo + fraction * (hi - lo);
                const auto at = Eval(branch.Curve3d, t);
                REQUIRE(std::abs(HigherResidual(kind, at)) <= eps);
                REQUIRE(std::abs(at.Z) <= eps);
                REQUIRE(Distance(Eval(first, Eval(branch.OnA, t)), at) <= eps);
                REQUIRE(Distance(Eval(second, Eval(branch.OnB, t)), at) <= eps);
            }
        }
        REQUIRE(std::ranges::all_of(hits, [](std::size_t n) { return n == 1; }));
        REQUIRE(tangencies == (kind == HigherKind::Mixed ? 2U : 0U));
    }
}

} // namespace

/// A positive binary quartic has only its center as a zero, including under chart changes.
TEST_CASE("rank-zero positive binary quartic has one isolated contact",
          "[intersect][generic][touch][higher-order]")
{
    const auto bowl = HigherGraph(HigherKind::Quartic);
    CheckMoved(bowl, Wide(0.0), BowlBottom, {});
    CheckMoved(Transposed(ReversedU(bowl)), Wide(0.0), BowlBottom, {8.0, {16, -32, 8}});
    const auto refined = WithKnots(bowl, {0.5}, {0.5});
    const auto cover = WithKnots(Wide(0.0), {0.5}, {0.5});
    CheckMoved(refined, cover, BowlBottom, {});
}

/// The three distinct linear factors yield six half-branches incident at the shared node.
TEST_CASE("a triple transverse node has six distinct incident half-branches",
          "[intersect][generic][node][higher-order]")
{
    const auto graph = HigherGraph(HigherKind::Triple);
    CheckHigherGraph(HigherKind::Triple, graph, Wide(0.0));
    CheckHigherGraph(HigherKind::Triple, Transposed(ReversedU(graph)), Wide(0.0));
}

/// The semicubical cusp has two half-branches and two distinct boundary endpoints.
TEST_CASE("a semicubical cusp has two half-branches ending at its singularity",
          "[intersect][generic][node][higher-order]")
{
    const auto graph = HigherGraph(HigherKind::Cusp);
    CheckHigherGraph(HigherKind::Cusp, graph, Wide(0.0));
    CheckHigherGraph(HigherKind::Cusp, Transposed(ReversedU(graph)), Wide(0.0));
}

/// The repeated linear factor produces tangent branches while the simple factor crosses.
TEST_CASE("a mixed repeated-factor node has two tangent and two crossing half-branches",
          "[intersect][generic][node][higher-order]")
{
    const auto graph = HigherGraph(HigherKind::Mixed);
    CheckHigherGraph(HigherKind::Mixed, graph, Wide(0.0));
    CheckHigherGraph(HigherKind::Mixed, Transposed(ReversedU(graph)), Wide(0.0));
}

/// The actual certified triple node, cusp and mixed node must not expose
/// a smooth derivative at the common singular endpoint (ADR-0063).
TEST_CASE("higher-order SSI singular endpoints carry no usable derivative",
          "[intersect][generic][node][higher-order][linearization]")
{
    using Stereon::DerivativeStatus;
    for (const HigherKind kind : {HigherKind::Triple, HigherKind::Cusp, HigherKind::Mixed}) {
        const Surface a{HigherGraph(kind)};
        const Surface b{Wide(0.0)};
        for (const bool swapped : {false, true}) {
            const Surface& first = swapped ? b : a;
            const Surface& second = swapped ? a : b;
            const auto all = Box2::Everything();
            const auto result = Intersect(first, all, second, all, tolerance, ctx);
            REQUIRE(result.has_value());
            REQUIRE(result->Branches.size() == HigherEnds(kind).size());

            Stereon::ParameterSet parameters;
            const auto p = *parameters.Add("pole", Stereon::ParameterQuantity::Length, 1.0);
            Stereon::SensitivityContext sensitivity(std::move(parameters));
            REQUIRE(sensitivity.SetSeed(std::vector<double>{1.0}).has_value());
            const std::vector<double> adjoint(Stereon::BranchPointValues, 1.0);
            REQUIRE(sensitivity.SetAdjoint(adjoint).has_value());
            const std::vector<Stereon::SurfaceBinding> bindings{
                {p, Stereon::SurfaceComponent::PoleZ, 0}};
            for (std::size_t i = 0; i < result->Branches.size(); ++i) {
                const auto& branch = result->Branches[i];
                const double lo = branch.Range.GetLower();
                const double hi = branch.Range.GetUpper();
                const double t = Distance(Eval(branch.Curve3d, lo), BowlBottom) <
                                         Distance(Eval(branch.Curve3d, hi), BowlBottom)
                                     ? lo
                                     : hi;
                REQUIRE(Distance(Eval(branch.Curve3d, t), BowlBottom) <= branch.Bound);
                const std::array<Stereon::BranchSample, 1> samples{{{i, t}}};
                const auto jvp = Stereon::IntersectJvp(first, bindings, second, {}, *result,
                                                       samples, sensitivity);
                const auto vjp = Stereon::IntersectVjp(first, bindings, second, {}, *result,
                                                       samples, sensitivity);
                INFO("kind " << static_cast<int>(kind) << " swapped " << swapped << " branch "
                             << i);
                INFO(IntersectTest::ErrorText(jvp));
                INFO(IntersectTest::ErrorText(vjp));
                REQUIRE(jvp.has_value());
                REQUIRE(vjp.has_value());
                for (const auto* product : {&*jvp, &*vjp}) {
                    CHECK((product->GetStatus() == DerivativeStatus::Nondifferentiable ||
                           product->GetStatus() == DerivativeStatus::Indeterminate));
                    CHECK_FALSE(product->GetValues().has_value());
                }
            }
        }
    }
}
