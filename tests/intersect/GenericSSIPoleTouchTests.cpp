// SPDX-FileCopyrightText: 2026 Onur Tuncer and Stereon contributors
// SPDX-License-Identifier: MPL-2.0
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

// Isolated touches no single Bezier patch holds (ADR-0010): at a pole of an
// exact rational sphere, where its parameterization is singular, on a knot
// line or a crossing of two, and on the seam where a full sphere's chart
// closes (src/intersect/TouchAcross.hpp). The owner's principle of
// 2026-12-06: an answer may not depend on how a surface is parametrised, so a
// touch answers wherever its parameters lie. Each answer is held to a closed
// form written here: one point, no branch, its bound within the resolution
// for an exact touch, its parameters on both surfaces at it. The same answer
// under exchange of the surfaces, reversed and transposed parameters,
// translation (far too) and scaling by powers of two (ADR-0053, MR-01 to
// MR-04), Boehm's knot insertion at and near the touch, and turns of the
// sphere's frame that move the touch onto or off its pole or seam. Near
// events: half a tolerance apart is a declared touch (ADR-0050), four
// tolerances apart is proved empty, half a tolerance across is never a point.
// Still failing closed, as declared: a touch on a cut of the requested
// domain, a zero pair tolerance, and a degenerate relative form.

#include <catch2/catch_test_macros.hpp>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <functional>
#include <limits>
#include <numbers>
#include <vector>

import Stereon.Intersect;

#include "Checks.hpp"

using Stereon::Box2;
using Stereon::BSplineSurface;
using Stereon::Context;
using Stereon::ErrorCode;
using Stereon::Interval;
using Stereon::Point3;
using Stereon::Surface;

namespace {

const Context ctx = Context::Default();
/// A pair tolerance ten resolutions wide, as for the other touches.
constexpr double tolerance = 1e-4;
constexpr double HalfRoot = std::numbers::sqrt2 / 2.0;

/// A B-spline surface, which must be valid.
BSplineSurface Made(const int du, const int dv, const std::vector<double>& ku,
                    const std::vector<double>& kv, const std::vector<Point3>& poles,
                    const std::vector<double>& weights)
{
    const auto made = Stereon::MakeBSplineSurface(du, dv, ku, kv, poles, weights);
    REQUIRE(made.has_value());
    return *made;
}

/// The exact rational sphere of the NURBS corpus: a full circle of four
/// quarter arcs in u, from the seam at longitude 0, and the half circle from
/// the south pole (v = 0) to the north one (v = 1) in v, with the equator on
/// its double knot v = 1/2. The first and last rows along v collapse to the
/// poles. Its poles are integers times the radius.
BSplineSurface Sphere(const Point3& centre, const double radius)
{
    const std::array<std::array<double, 2>, 9> circle{
        {{1, 0}, {1, 1}, {0, 1}, {-1, 1}, {-1, 0}, {-1, -1}, {0, -1}, {1, -1}, {1, 0}}};
    const std::array<double, 9> wu{1.0, HalfRoot, 1.0, HalfRoot, 1.0, HalfRoot, 1.0, HalfRoot, 1.0};
    const std::array<std::array<double, 2>, 5> half{{{0, -1}, {1, -1}, {1, 0}, {1, 1}, {0, 1}}};
    const std::array<double, 5> wv{1.0, HalfRoot, 1.0, HalfRoot, 1.0};
    std::vector<Point3> poles;
    std::vector<double> weights;
    for (std::size_t i = 0; i < circle.size(); ++i) {
        for (std::size_t j = 0; j < half.size(); ++j) {
            const auto [cx, cy] = circle.at(i);
            const auto [rho, z] = half.at(j);
            poles.push_back({centre.X + radius * rho * cx, centre.Y + radius * rho * cy,
                             centre.Z + radius * z});
            weights.push_back(wu.at(i) * wv.at(j));
        }
    }
    return Made(2, 2, {0.0, 0.0, 0.0, 0.25, 0.25, 0.5, 0.5, 0.75, 0.75, 1.0, 1.0, 1.0},
                {0.0, 0.0, 0.0, 0.5, 0.5, 1.0, 1.0, 1.0}, poles, weights);
}

/// The unit sphere about the origin.
BSplineSurface UnitSphere()
{
    return Sphere({0.0, 0.0, 0.0}, 1.0);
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
    return Made(1, 1, {0.0, 0.0, 1.0, 1.0}, {0.0, 0.0, 1.0, 1.0}, poles, {});
}

/// The plane through p with unit normal x cross y, 4 by 4 about p.
BSplineSurface TangentPlane(const Point3& p, const Point3& x, const Point3& y)
{
    return PlanePatch(
        {p.X - 2.0 * x.X - 2.0 * y.X, p.Y - 2.0 * x.Y - 2.0 * y.Y, p.Z - 2.0 * x.Z - 2.0 * y.Z}, x,
        y, 4.0, 4.0);
}

/// z = height over [-2, 2]^2.
BSplineSurface Level(const double height)
{
    return PlanePatch({-2.0, -2.0, height}, {1.0, 0.0, 0.0}, {0.0, 1.0, 0.0}, 4.0, 4.0);
}

/// z = alpha x'^2 + beta y'^2 over the unit square, x' = x - 1/2, biquadratic
/// in one Bezier patch: the Bernstein coefficients of x'^2 are 1/4, -1/4,
/// 1/4.
BSplineSurface Bowl(const double alpha, const double beta)
{
    constexpr std::array<double, 3> square{0.25, -0.25, 0.25};
    std::vector<Point3> poles;
    for (std::size_t i = 0; i < 3; ++i) {
        for (std::size_t j = 0; j < 3; ++j) {
            poles.push_back({static_cast<double>(i) / 2.0, static_cast<double>(j) / 2.0,
                             alpha * square.at(i) + beta * square.at(j)});
        }
    }
    const std::vector<double> knots{0.0, 0.0, 0.0, 1.0, 1.0, 1.0};
    return Made(2, 2, knots, knots, poles, {});
}

/// z = x'^4 + y'^4 over the unit square, biquartic: the Bernstein
/// coefficients of (t - 1/2)^4 are (-1)^k / 16, the blossom at k ones and
/// 4 - k zeros. Its relative form against a plane at the bottom is zero.
BSplineSurface QuarticBowl()
{
    std::vector<Point3> poles;
    for (int i = 0; i <= 4; ++i) {
        for (int j = 0; j <= 4; ++j) {
            const double si = i % 2 == 0 ? 1.0 : -1.0;
            const double sj = j % 2 == 0 ? 1.0 : -1.0;
            poles.push_back({i / 4.0, j / 4.0, (si + sj) / 16.0});
        }
    }
    const std::vector<double> knots{0.0, 0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0, 1.0};
    return Made(4, 4, knots, knots, poles, {});
}

// --- Transformations of the input -------------------------------------------

/// The number of poles along v.
std::size_t CountV(const BSplineSurface& s)
{
    return s.KnotsV.size() - static_cast<std::size_t>(s.DegreeV) - 1;
}

/// The number of poles along u.
std::size_t CountU(const BSplineSurface& s)
{
    return s.Poles.size() / CountV(s);
}

/// The surface with every pole moved by f: a NURBS surface follows exactly
/// where f is exact on the poles.
BSplineSurface Mapped(BSplineSurface s, const std::function<Point3(const Point3&)>& f)
{
    for (Point3& p : s.Poles) {
        p = f(p);
    }
    return s;
}

/// The surface turned about the origin by the matrix with these rows.
BSplineSurface Turned(const BSplineSurface& s, const std::array<Point3, 3>& rows)
{
    return Mapped(s, [&](const Point3& p) {
        const auto dot = [&](const Point3& r) { return r.X * p.X + r.Y * p.Y + r.Z * p.Z; };
        return Point3{dot(rows[0]), dot(rows[1]), dot(rows[2])};
    });
}

/// The same surface, u running backwards: poles reversed along u.
BSplineSurface ReversedU(const BSplineSurface& s)
{
    const std::size_t nv = CountV(s);
    const std::size_t nu = CountU(s);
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
    return Made(s.DegreeU, s.DegreeV, knots, s.KnotsV, poles, weights);
}

/// The same surface, u and v exchanged.
BSplineSurface Transposed(const BSplineSurface& s)
{
    const std::size_t nv = CountV(s);
    const std::size_t nu = CountU(s);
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
    return Made(s.DegreeV, s.DegreeU, s.KnotsV, s.KnotsU, poles, weights);
}

using Homogeneous = std::array<double, 4>;

/// Boehm's insertion of t into one line of homogeneous poles of degree p,
/// t in the span [knots[k], knots[k + 1]).
std::vector<Homogeneous> InsertedLine(const std::vector<Homogeneous>& line,
                                      const std::vector<double>& knots, const std::size_t p,
                                      const std::size_t k, const double t)
{
    std::vector<Homogeneous> out(line.size() + 1);
    for (std::size_t i = 0; i < out.size(); ++i) {
        if (i + p <= k) {
            out[i] = line[i];
        } else if (i >= k + 1) {
            out[i] = line[i - 1];
        } else {
            const double alpha = (t - knots[i]) / (knots[i + p] - knots[i]);
            for (std::size_t c = 0; c < 4; ++c) {
                out[i].at(c) = alpha * line[i].at(c) + (1.0 - alpha) * line[i - 1].at(c);
            }
        }
    }
    return out;
}

/// The span of a knot vector holding t: knots[k] <= t < knots[k + 1].
std::size_t SpanOf(const std::vector<double>& knots, const std::size_t p, const std::size_t n,
                   const double t)
{
    std::size_t k = p;
    while (k + 1 < n && knots[k + 1] <= t) {
        ++k;
    }
    REQUIRE(knots[k] <= t);
    REQUIRE(t < knots[k + 1]);
    return k;
}

/// One line of a surface's poles along u (alongU) or v, homogeneous.
std::vector<Homogeneous> LineOf(const BSplineSurface& s, const bool alongU, const std::size_t line)
{
    const std::size_t nv = CountV(s);
    std::vector<Homogeneous> h(alongU ? CountU(s) : nv);
    for (std::size_t i = 0; i < h.size(); ++i) {
        const std::size_t at = alongU ? i * nv + line : line * nv + i;
        const double w = s.Weights.empty() ? 1.0 : s.Weights[at];
        const Point3& q = s.Poles[at];
        h[i] = {w * q.X, w * q.Y, w * q.Z, w};
    }
    return h;
}

/// Boehm's insertion of the knot t once along u (alongU) or v, in
/// homogeneous coordinates: the same surface, one more line of poles.
BSplineSurface Inserted(const BSplineSurface& s, const bool alongU, const double t)
{
    const auto p = static_cast<std::size_t>(alongU ? s.DegreeU : s.DegreeV);
    const std::vector<double>& knots = alongU ? s.KnotsU : s.KnotsV;
    const std::size_t nu = CountU(s);
    const std::size_t nv = CountV(s);
    const std::size_t n = alongU ? nu : nv;
    const std::size_t k = SpanOf(knots, p, n, t);
    const std::size_t nv2 = alongU ? nv : nv + 1;
    std::vector<Point3> poles((alongU ? nu + 1 : nu) * nv2);
    std::vector<double> weights(s.Weights.empty() ? 0 : poles.size());
    for (std::size_t line = 0; line < (alongU ? nv : nu); ++line) {
        const std::vector<Homogeneous> out = InsertedLine(LineOf(s, alongU, line), knots, p, k, t);
        for (std::size_t i = 0; i < out.size(); ++i) {
            const std::size_t at = alongU ? i * nv2 + line : line * nv2 + i;
            poles[at] = {out[i][0] / out[i][3], out[i][1] / out[i][3], out[i][2] / out[i][3]};
            if (!weights.empty()) {
                weights[at] = out[i][3];
            }
        }
    }
    std::vector<double> refined = knots;
    refined.insert(refined.begin() + static_cast<std::ptrdiff_t>(k) + 1, t);
    return Made(s.DegreeU, s.DegreeV, alongU ? refined : s.KnotsU, alongU ? s.KnotsV : refined,
                poles, weights);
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

/// The context with its resolution and ceiling scaled by a power of two.
Context Scaled(const double scale)
{
    const double resolution = ctx.GetResolution() * scale;
    const double ceiling = ctx.GetToleranceCeiling() * scale;
    return scale >= 1.0 ? ctx.WithToleranceCeiling(ceiling).WithResolution(resolution)
                        : ctx.WithResolution(resolution).WithToleranceCeiling(ceiling);
}

using Result = Stereon::Result<Stereon::SurfaceSurfaceIntersection>;

/// The result is the closed form, moved: one point at the touch, no branch,
/// its bound within the resolution, its parameters on both surfaces at it.
void CheckTouch(const Result& result, const Surface& a, const Surface& b, const Point3& touch,
                const Motion& motion, const double resolution)
{
    INFO(IntersectTest::ErrorText(result));
    REQUIRE(result.has_value());
    const auto& r = *result;
    REQUIRE(r.Overlaps.empty());
    REQUIRE(r.Branches.empty());
    REQUIRE(r.Points.size() == 1);
    const Stereon::IntersectionPoint& p = r.Points.front();
    INFO("point (" << p.Position.X << ", " << p.Position.Y << ", " << p.Position.Z << ") bound "
                   << p.Bound);
    REQUIRE(p.Bound <= resolution);
    const double largest =
        std::max({std::abs(motion.Shift.X), std::abs(motion.Shift.Y), std::abs(motion.Shift.Z)}) +
        4.0 * motion.Scale;
    const double rounding = 8.0 * std::numeric_limits<double>::epsilon() * largest;
    REQUIRE(Distance(motion.Back(p.Position), touch) <= 4.0 * resolution / motion.Scale);
    REQUIRE(Distance(Eval(a, p.OnA), p.Position) <= p.Bound + rounding);
    REQUIRE(Distance(Eval(b, p.OnB), p.Position) <= p.Bound + rounding);
}

/// Intersect the moved surfaces, the tolerance and resolution scaled alike,
/// in both orders (MR-02), and hold each answer to the moved touch.
void CheckMoved(const BSplineSurface& sa, const BSplineSurface& sb, const Point3& touch,
                const Motion& motion = {})
{
    const auto move = [&](const Point3& p) { return motion.Forward(p); };
    const Surface a{Mapped(sa, move)};
    const Surface b{Mapped(sb, move)};
    const Context scaled = Scaled(motion.Scale);
    for (const bool swapped : {false, true}) {
        INFO("scale " << motion.Scale << " shift (" << motion.Shift.X << ", " << motion.Shift.Y
                      << ", " << motion.Shift.Z << ")" << (swapped ? " swapped" : ""));
        const Result result = swapped ? Intersect(b, Box2::Everything(), a, Box2::Everything(),
                                                  tolerance * motion.Scale, scaled)
                                      : Intersect(a, Box2::Everything(), b, Box2::Everything(),
                                                  tolerance * motion.Scale, scaled);
        CheckTouch(result, swapped ? b : a, swapped ? a : b, touch, motion, scaled.GetResolution());
    }
}

/// Both orders fail closed.
void CheckRefused(const BSplineSurface& sa, const Box2& da, const BSplineSurface& sb,
                  const Box2& db, const double pairTolerance)
{
    const Surface a{sa};
    const Surface b{sb};
    for (const bool swapped : {false, true}) {
        INFO((swapped ? "swapped" : "in order"));
        const Result result = swapped ? Intersect(b, db, a, da, pairTolerance, ctx)
                                      : Intersect(a, da, b, db, pairTolerance, ctx);
        INFO(IntersectTest::ErrorText(result));
        REQUIRE_FALSE(result.has_value());
        REQUIRE(result.error().GetCode() == ErrorCode::IntersectionFailed);
    }
}

const Point3 North{0.0, 0.0, 1.0};
const Point3 South{0.0, 0.0, -1.0};
const Point3 BowlBottom{0.5, 0.5, 0.0};
const Point3 Ex{1.0, 0.0, 0.0};
const Point3 Ey{0.0, 1.0, 0.0};
const Point3 Ez{0.0, 0.0, 1.0};

/// The unit sphere's point on its seam meridian (longitude 0, u = 0) at the
/// latitude with sine 3/5, and a unit frame of the tangent plane there.
const Point3 OnSeam{0.8, 0.0, 0.6};
const Point3 SeamAcross{-0.6, 0.0, 0.8};
/// The unit sphere's point on its equator (v = 1/2, a double knot) at the
/// longitude with tangent 4/3, inside the first quarter arc.
const Point3 OnEquator{0.6, 0.8, 0.0};
const Point3 EquatorAlong{-0.8, 0.6, 0.0};

/// The bowl z = x'^2 + 2 y'^2 with its bottom on the knot line u = 1/2.
BSplineSurface KnotBowl()
{
    return Inserted(Bowl(1.0, 2.0), true, 0.5);
}

/// The bowl with its bottom on a crossing of two knot lines.
BSplineSurface CrossedBowl()
{
    return Inserted(Inserted(Bowl(1.0, 2.0), true, 0.5), false, 0.5);
}

/// Rows of turns of the sphere about its centre. (x, y, z) -> (y, z, x)
/// takes its point (1, 0, 0), on the seam and the equator, to the north
/// touch; (x, y, z) -> (x, z, -y) takes (0, -1, 0), on the knot line
/// u = 3/4 and the equator, there; the rational turn with third row
/// (0.48, 0.64, 0.6) takes a point inside a Bezier patch there.
const std::array<Point3, 3> OntoSeam{{{0.0, 1.0, 0.0}, {0.0, 0.0, 1.0}, {1.0, 0.0, 0.0}}};
const std::array<Point3, 3> OntoKnot{{{1.0, 0.0, 0.0}, {0.0, 0.0, 1.0}, {0.0, -1.0, 0.0}}};
const std::array<Point3, 3> OffPole{{{0.8, -0.6, 0.0}, {0.36, 0.48, -0.8}, {0.48, 0.64, 0.6}}};
/// The turn about y taking the sphere's north pole to OnSeam.
const std::array<Point3, 3> PoleOntoSeam{{{0.6, 0.0, 0.8}, {0.0, 1.0, 0.0}, {-0.8, 0.0, 0.6}}};

} // namespace

// --- At a pole ----------------------------------------------------------------

/// A plane touching the exact sphere at its north pole, at its south pole,
/// and two spheres touching pole to pole: C_u vanishes there, so no
/// parameterization's projection is one to one. Red before TouchAcross.hpp.
TEST_CASE("a plane touching an exact sphere at a pole, or two spheres pole to pole, is one point",
          "[intersect][generic][touch][pole]")
{
    CheckMoved(UnitSphere(), Level(1.0), North);
    CheckMoved(UnitSphere(), Level(-1.0), South);
    CheckMoved(UnitSphere(), Sphere({0.0, 0.0, 2.0}, 1.0), North);
}

/// MR-01 to MR-04, knot insertion and frame turns on the pole touches.
TEST_CASE("pole touches move with the surfaces", "[intersect][generic][touch][pole][metamorphic]")
{
    SECTION("MR-01: translations, far included, exact on the integer poles")
    {
        for (const Point3 shift :
             {Point3{16.0, -32.0, 8.0}, Point3{480000.0, -300000.0, 210000.0}}) {
            CheckMoved(UnitSphere(), Level(1.0), North, {1.0, shift});
        }
        CheckMoved(UnitSphere(), Sphere({0.0, 0.0, 2.0}, 1.0), North,
                   {1.0, Point3{-4096.0, 256.0, 1024.0}});
    }
    SECTION("MR-03: scaling by powers of two, with the tolerance and resolution")
    {
        for (const int k : {-6, 10}) {
            CheckMoved(UnitSphere(), Level(1.0), North, {std::ldexp(1.0, k), Point3{}});
        }
        CheckMoved(UnitSphere(), Sphere({0.0, 0.0, 2.0}, 1.0), North, {0x1p3, Point3{}});
    }
    SECTION("MR-04: reversed and transposed parameters, the pole on a side of u")
    {
        CheckMoved(Transposed(UnitSphere()), Level(1.0), North);
        CheckMoved(ReversedU(UnitSphere()), Transposed(Level(-1.0)), South);
        CheckMoved(Transposed(ReversedU(UnitSphere())), Sphere({0.0, 0.0, 2.0}, 1.0), North);
    }
    SECTION("Boehm's knot insertion: a meridian through the fan, a parallel near the pole")
    {
        CheckMoved(Inserted(UnitSphere(), true, 0.125), Level(1.0), North);
        CheckMoved(Inserted(UnitSphere(), false, 1.0 - 0x1p-10), Level(1.0), North);
        CheckMoved(Inserted(UnitSphere(), false, 0x1p-9), Level(-1.0), South);
    }
    SECTION("turns of the sphere move the touch off its pole: onto the seam, onto a knot line, "
            "inside a patch")
    {
        CheckMoved(Turned(UnitSphere(), OntoSeam), Level(1.0), North);
        CheckMoved(Turned(UnitSphere(), OntoKnot), Level(1.0), North);
        CheckMoved(Turned(UnitSphere(), OffPole), Level(1.0), North);
    }
}

/// Near events at a pole, in both orders.
TEST_CASE("near a pole: apart within the tolerance a touch, apart beyond it empty, across never "
          "a point",
          "[intersect][generic][touch][pole][near-event]")
{
    const Surface sphere{UnitSphere()};
    for (const bool swapped : {false, true}) {
        INFO((swapped ? "swapped" : "in order"));
        const auto run = [&](const double height) {
            const Surface flat{Level(height)};
            return swapped ? Intersect(flat, Box2::Everything(), sphere, Box2::Everything(),
                                       tolerance, ctx)
                           : Intersect(sphere, Box2::Everything(), flat, Box2::Everything(),
                                       tolerance, ctx);
        };
        SECTION("half a tolerance above the pole: apart, a declared touch")
        {
            const Result result = run(1.0 + 0.5 * tolerance);
            INFO(IntersectTest::ErrorText(result));
            REQUIRE(result.has_value());
            REQUIRE(result->Branches.empty());
            REQUIRE(result->Points.size() == 1);
            const Stereon::IntersectionPoint& p = result->Points.front();
            REQUIRE(p.Bound <= tolerance);
            REQUIRE(p.Bound >= 0.5 * tolerance - 4.0 * ctx.GetResolution());
            REQUIRE(std::abs(p.Position.X) <= 4.0 * ctx.GetResolution());
            REQUIRE(std::abs(p.Position.Y) <= 4.0 * ctx.GetResolution());
            REQUIRE(std::abs(p.Position.Z - 1.0) <= tolerance);
        }
        SECTION("four tolerances above: proved apart")
        {
            const Result result = run(1.0 + 4.0 * tolerance);
            INFO(IntersectTest::ErrorText(result));
            REQUIRE(result.has_value());
            REQUIRE(result->IsEmpty());
        }
        SECTION("half a tolerance below: a circle of radius about 0.01, never a point")
        {
            const double height = 1.0 - 0.5 * tolerance;
            const Result result = run(height);
            INFO(IntersectTest::ErrorText(result));
            if (result) {
                REQUIRE(result->Points.empty());
                REQUIRE_FALSE(result->Branches.empty());
                for (const Stereon::IntersectionBranch& branch : result->Branches) {
                    for (const double t : IntersectTest::SamplesOf(branch.Range, 32)) {
                        const Point3 q = Eval(branch.Curve3d, t);
                        REQUIRE(std::abs(q.Z - height) <= 4.0 * ctx.GetResolution());
                        REQUIRE(std::abs(q.X * q.X + q.Y * q.Y + q.Z * q.Z - 1.0) <=
                                8.0 * ctx.GetResolution());
                    }
                }
            } else {
                REQUIRE(result.error().GetCode() == ErrorCode::IntersectionFailed);
            }
        }
    }
}

// --- On knot lines --------------------------------------------------------------

/// The bowl's bottom on a knot line, and on a crossing of two: no single
/// Bezier patch holds a box about it. Before TouchAcross.hpp both failed
/// closed (GenericSSITouchTests.cpp pinned the first).
TEST_CASE("a bowl touching a plane on a knot line, or on a crossing of two, is one point",
          "[intersect][generic][touch][knot]")
{
    CheckMoved(KnotBowl(), Level(0.0), BowlBottom);
    CheckMoved(CrossedBowl(), Level(0.0), BowlBottom);
}

/// MR-01 to MR-04 and knot insertion on the knot-line touches.
TEST_CASE("knot-line touches move with the surfaces",
          "[intersect][generic][touch][knot][metamorphic]")
{
    SECTION("MR-01: translations, far included, exact on the poles")
    {
        CheckMoved(KnotBowl(), Level(0.0), BowlBottom,
                   {1.0, Point3{480000.0, -300000.0, 210000.0}});
        CheckMoved(CrossedBowl(), Level(0.0), BowlBottom, {1.0, Point3{1024.0, -2048.0, 512.0}});
    }
    SECTION("MR-03: scaling by powers of two")
    {
        CheckMoved(CrossedBowl(), Level(0.0), BowlBottom, {0x1p-6, Point3{}});
        CheckMoved(KnotBowl(), Level(0.0), BowlBottom, {0x1p10, Point3{}});
    }
    SECTION("MR-04: reversed and transposed parameters")
    {
        CheckMoved(ReversedU(KnotBowl()), Transposed(Level(0.0)), BowlBottom);
        CheckMoved(Transposed(CrossedBowl()), Level(0.0), BowlBottom);
    }
    SECTION("Boehm's knot insertion near the bottom, and a second time at it")
    {
        CheckMoved(Inserted(Bowl(1.0, 2.0), true, 0.5 + 0x1p-9), Level(0.0), BowlBottom);
        CheckMoved(Inserted(Bowl(1.0, 2.0), false, 0.5 - 0x1p-12), Level(0.0), BowlBottom);
        CheckMoved(Inserted(KnotBowl(), true, 0.5), Level(0.0), BowlBottom);
    }
}

/// Near events on a knot line, in both orders.
TEST_CASE("near a knot-line touch: apart within the tolerance a touch, apart beyond it empty, "
          "across never a point",
          "[intersect][generic][touch][knot][near-event]")
{
    const Surface bowl{KnotBowl()};
    for (const bool swapped : {false, true}) {
        INFO((swapped ? "swapped" : "in order"));
        const auto run = [&](const double height) {
            const Surface flat{Level(height)};
            return swapped ? Intersect(flat, Box2::Everything(), bowl, Box2::Everything(),
                                       tolerance, ctx)
                           : Intersect(bowl, Box2::Everything(), flat, Box2::Everything(),
                                       tolerance, ctx);
        };
        SECTION("half a tolerance below the bottom: apart, a declared touch")
        {
            const Result result = run(-0.5 * tolerance);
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
            const Result result = run(-4.0 * tolerance);
            INFO(IntersectTest::ErrorText(result));
            REQUIRE(result.has_value());
            REQUIRE(result->IsEmpty());
        }
        SECTION("half a tolerance above: a loop about 0.007 wide, never a point")
        {
            const double height = 0.5 * tolerance;
            const Result result = run(height);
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

// --- On a seam --------------------------------------------------------------------

/// A plane touching the sphere on its seam meridian, and on its equator's
/// double knot: across the seam the touch's patches lie at both ends of u.
TEST_CASE("a plane touching an exact sphere on its seam, or on its equator's knot line, is one "
          "point",
          "[intersect][generic][touch][seam]")
{
    CheckMoved(UnitSphere(), TangentPlane(OnSeam, Ey, SeamAcross), OnSeam);
    CheckMoved(UnitSphere(), TangentPlane(OnEquator, EquatorAlong, Ez), OnEquator);
    // Both at once: on the seam at the equator.
    CheckMoved(UnitSphere(), TangentPlane(Ex, Ey, Ez), Ex);
}

/// MR-01 to MR-04, knot insertion and a frame turn on the seam touches.
TEST_CASE("seam touches move with the surfaces", "[intersect][generic][touch][seam][metamorphic]")
{
    SECTION("MR-01 and MR-03: a binary translation and scaling")
    {
        CheckMoved(UnitSphere(), TangentPlane(OnSeam, Ey, SeamAcross), OnSeam,
                   {1.0, Point3{64.0, -32.0, 16.0}});
        CheckMoved(UnitSphere(), TangentPlane(OnEquator, EquatorAlong, Ez), OnEquator,
                   {0x1p-4, Point3{}});
    }
    SECTION("MR-04: reversed and transposed parameters")
    {
        CheckMoved(ReversedU(UnitSphere()), TangentPlane(OnSeam, Ey, SeamAcross), OnSeam);
        CheckMoved(Transposed(UnitSphere()), TangentPlane(OnEquator, EquatorAlong, Ez), OnEquator);
    }
    SECTION("Boehm's knot insertion just past the seam")
    {
        CheckMoved(Inserted(UnitSphere(), true, 0x1p-12), TangentPlane(OnSeam, Ey, SeamAcross),
                   OnSeam);
    }
    SECTION("a turn of the sphere moves the seam touch onto its pole")
    {
        CheckMoved(Turned(UnitSphere(), PoleOntoSeam), TangentPlane(OnSeam, Ey, SeamAcross),
                   OnSeam);
    }
}

// --- Still failing closed --------------------------------------------------------

/// Refusals that stay: declared exclusions and a degenerate relative form.
TEST_CASE("declared exclusions and a degenerate relative form still fail closed",
          "[intersect][generic][touch][pole][special]")
{
    const Box2 whole = Box2::Everything();
    SECTION("a touch on a cut of the requested domain")
    {
        // The bowl's bottom on the cut u = 1/2; the north pole on the cuts
        // u = 0 and 1/2 of half the sphere's fan.
        CheckRefused(Bowl(1.0, 2.0), Box2{Interval{0.0, 0.5}, Interval{0.0, 1.0}}, Level(0.0),
                     whole, tolerance);
        CheckRefused(UnitSphere(), Box2{Interval{0.0, 0.5}, Interval{0.0, 1.0}}, Level(1.0), whole,
                     tolerance);
    }
    SECTION("a pair tolerance of zero")
    {
        CheckRefused(UnitSphere(), whole, Level(1.0), whole, 0.0);
        CheckRefused(KnotBowl(), whole, Level(0.0), whole, 0.0);
    }
    SECTION("a degenerate relative form: z = x'^4 + y'^4 on its tangent plane")
    {
        CheckRefused(QuarticBowl(), whole, Level(0.0), whole, tolerance);
    }
}
