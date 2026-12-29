// SPDX-FileCopyrightText: 2026 Onur Tuncer and Stereon contributors
// SPDX-License-Identifier: MPL-2.0
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

// A tangency along a curve between two rational surfaces of revolution: a
// full-turn unit cylinder about the z axis, four quarter arcs with double
// knots and a seam, and a patch of the unit sphere about the origin. They
// touch along the equator, and the sphere's patch decides which part of it:
// inside one quarter of the cylinder, across one of its knot lines, or
// across its seam. The closed form is the arc of the unit circle z = 0
// between the patch's two longitudes.
//
// The cylinder uses the same rounded middle weight on both sides of
// each join. The Cartesian derivatives agree exactly (issue #384).

#include <catch2/catch_test_macros.hpp>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <numbers>
#include <string>
#include <utility>
#include <vector>

import Stereon.Intersect;

#include "Checks.hpp"

namespace {
using Stereon::Box2;
using Stereon::BSplineSurface;
using Stereon::Context;
using Stereon::Point3;
using Stereon::Surface;
const Context ctx = Context::Default();
constexpr double tolerance = 1e-6;
constexpr double Pi = std::numbers::pi;

/// A rational quadratic arc of the unit circle: poles and weights.
struct Arc {
    std::array<std::array<double, 2>, 3> P;
    std::array<double, 3> W;
};
/// The arc of the unit circle from angle a0 to a1, under a half turn.
Arc ArcOf(const double a0, const double a1)
{
    const double half = 0.5 * (a1 - a0);
    const double middle = 0.5 * (a0 + a1);
    const double c = std::cos(half);
    return {{{{std::cos(a0), std::sin(a0)},
              {std::cos(middle) / c, std::sin(middle) / c},
              {std::cos(a1), std::sin(a1)}}},
            {1.0, c, 1.0}};
}

/// The unit cylinder about the z axis from z0 to z1, a full turn in four
/// quarter arcs: double knots at the quarters, a seam at angle zero.
BSplineSurface FullCylinder(const double z0, const double z1)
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
    const double middle = 0.5 * std::numbers::sqrt2;
    std::vector<Point3> poles;
    std::vector<double> weights;
    for (std::size_t i = 0; i < circle.size(); ++i) {
        for (const double z : {z0, z1}) {
            poles.push_back(Point3{circle.at(i)[0], circle.at(i)[1], z});
            weights.push_back(i % 2 == 0 ? 1.0 : middle);
        }
    }
    const std::vector<double> ku{0.0, 0.0, 0.0, 0.25, 0.25, 0.5, 0.5, 0.75, 0.75, 1.0, 1.0, 1.0};
    const std::vector<double> kv{0.0, 0.0, 1.0, 1.0};
    const auto made = Stereon::MakeBSplineSurface(2, 1, ku, kv, poles, weights);
    REQUIRE(made.has_value());
    return *made;
}

/// Multiplying the upper row's weights by two reparametrizes the axial
/// coordinate by v -> 2v/(1+v). The cylinder and its circular sections stay
/// the same. The equator now lies at v = 1/3 instead of v = 1/2.
BSplineSurface AxialChart()
{
    BSplineSurface s = FullCylinder(-0.5, 0.5);
    for (std::size_t k = 1; k < s.Weights.size(); k += 2) {
        s.Weights[k] *= 2.0;
    }
    return s;
}

/// The unit sphere between two longitudes and two latitudes, biquadratic
/// rational, one span each way.
BSplineSurface SpherePatch(const double lon0, const double lon1, const double lat0,
                           const double lat1)
{
    const Arc around = ArcOf(lon0, lon1);
    const Arc up = ArcOf(lat0, lat1); // (rho, z)
    std::vector<Point3> poles;
    std::vector<double> weights;
    for (std::size_t i = 0; i < 3; ++i) {
        for (std::size_t j = 0; j < 3; ++j) {
            poles.push_back({up.P.at(j)[0] * around.P.at(i)[0], up.P.at(j)[0] * around.P.at(i)[1],
                             up.P.at(j)[1]});
            weights.push_back(around.W.at(i) * up.W.at(j));
        }
    }
    const std::vector<double> k{0.0, 0.0, 0.0, 1.0, 1.0, 1.0};
    const auto made = Stereon::MakeBSplineSurface(2, 2, k, k, poles, weights);
    REQUIRE(made.has_value());
    return *made;
}
/// A closed rational annulus, with a quadratic trough at v=1/2:
/// radius 1+v, z=(v-1/2)^2. The same nine circle rows may start at
/// any quarter, relocating the seam without changing the surface.
BSplineSurface AnnularTrough(const std::size_t phase, const bool reversed = false)
{
    const std::array<std::array<double, 2>, 8> circle{{{1.0, 0.0},
                                                       {1.0, 1.0},
                                                       {0.0, 1.0},
                                                       {-1.0, 1.0},
                                                       {-1.0, 0.0},
                                                       {-1.0, -1.0},
                                                       {0.0, -1.0},
                                                       {1.0, -1.0}}};
    std::vector<Point3> poles;
    std::vector<double> weights;
    for (std::size_t i = 0; i <= circle.size(); ++i) {
        const std::size_t row = reversed ? circle.size() - i : i;
        const auto& xy = circle.at((row + phase) % circle.size());
        for (std::size_t j = 0; j < 3; ++j) {
            const double radius = 1.0 + 0.5 * static_cast<double>(j);
            poles.push_back({radius * xy[0], radius * xy[1], j == 1 ? -0.25 : 0.25});
            weights.push_back(i % 2 == 0 ? 1.0 : 0.5 * std::numbers::sqrt2);
        }
    }
    const std::vector<double> ku{0.0, 0.0, 0.0, 0.25, 0.25, 0.5, 0.5, 0.75, 0.75, 1.0, 1.0, 1.0};
    const std::vector<double> kv{0.0, 0.0, 0.0, 1.0, 1.0, 1.0};
    const auto made = Stereon::MakeBSplineSurface(2, 2, ku, kv, poles, weights);
    REQUIRE(made.has_value());
    return *made;
}

/// An affine cover that contains the full projected annulus.
BSplineSurface AnnulusCover()
{
    const std::vector<double> k{0.0, 0.0, 1.0, 1.0};
    const std::vector<Point3> poles{
        {-3.0, -3.0, 0.0}, {-3.0, 3.0, 0.0}, {3.0, -3.0, 0.0}, {3.0, 3.0, 0.0}};
    const auto made = Stereon::MakeBSplineSurface(1, 1, k, k, poles);
    REQUIRE(made.has_value());
    return *made;
}

/// One closed connected tangent cycle, independent of chart cuts and
/// branch orientation. Count each spatial join twice and one full turn.
void CheckClosedValley(const Stereon::SurfaceSurfaceIntersection& r, const Surface& a,
                       const Surface& b, const double height = 0.0)
{
    const double reach = 4.0 * ctx.GetResolution();
    REQUIRE(r.Points.empty());
    REQUIRE(r.Overlaps.empty());
    REQUIRE_FALSE(r.Branches.empty());
    REQUIRE(IntersectTest::ConnectivityOf(r, reach).Curves == 1);
    std::vector<Point3> ends;
    double total = 0.0;
    for (const auto& branch : r.Branches) {
        REQUIRE(branch.Contact == Stereon::ContactType::Tangential);
        REQUIRE(branch.IsCertified());
        REQUIRE(branch.Bound <= std::max(tolerance, ctx.GetResolution()));
        REQUIRE(IntersectTest::PcurveDeviation(branch, a, b, 128) <= branch.Bound + 1e-12);
        const Point3 first = Eval(branch.Curve3d, branch.Range.GetLower());
        ends.push_back(first);
        ends.push_back(Eval(branch.Curve3d, branch.Range.GetUpper()));
        double previous = std::atan2(first.Y, first.X);
        double angle = 0.0;
        double travel = 0.0;
        for (const double t : IntersectTest::SamplesOf(branch.Range, 128)) {
            const Point3 p = Eval(branch.Curve3d, t);
            REQUIRE(std::abs(std::hypot(p.X, p.Y) - 1.5) <= reach);
            REQUIRE(std::abs(p.Z - height) <= reach);
            const double current = std::atan2(p.Y, p.X);
            const double step = std::remainder(current - previous, 2.0 * Pi);
            angle += step;
            travel += std::abs(step);
            previous = current;
        }
        REQUIRE(travel - std::abs(angle) <= 8.0 * reach);
        total += std::abs(angle);
    }
    REQUIRE(std::abs(total - 2.0 * Pi) <= 8.0 * reach);
    for (const Point3& end : ends) {
        const auto meets = [&](const Point3& p) { return Distance(p, end) <= reach; };
        const auto joins = std::ranges::count_if(ends, meets);
        REQUIRE(joins == 2);
    }
}

/// The result is one tangential branch along the equator between the two
/// longitudes: certified within the pair tolerance on both surfaces, its
/// ends at the patch's sides, every sample on the unit circle z = 0.
void CheckEquator(const Stereon::SurfaceSurfaceIntersection& r, const Surface& a, const Surface& b,
                  const double lon0, const double lon1)
{
    const double resolution = ctx.GetResolution();
    REQUIRE(r.Overlaps.empty());
    REQUIRE(r.Points.empty());
    REQUIRE(r.Branches.size() == 1);
    const Stereon::IntersectionBranch& branch = r.Branches.front();
    REQUIRE(branch.Contact == Stereon::ContactType::Tangential);
    REQUIRE(branch.Transition == Stereon::SideTransition::Unresolved);
    REQUIRE(branch.IsCertified());
    REQUIRE(branch.Bound <= std::max(resolution, tolerance));
    REQUIRE(IntersectTest::PcurveDeviation(branch, a, b, 64) <= branch.Bound + 1e-12);
    const double reach = 4.0 * resolution;
    const auto at = [](const double lon) { return Point3{std::cos(lon), std::sin(lon), 0.0}; };
    Point3 first = Eval(branch.Curve3d, branch.Range.GetLower());
    Point3 last = Eval(branch.Curve3d, branch.Range.GetUpper());
    if (Distance(first, at(lon1)) < Distance(first, at(lon0))) {
        std::swap(first, last);
    }
    REQUIRE(Distance(first, at(lon0)) <= reach);
    REQUIRE(Distance(last, at(lon1)) <= reach);
    for (const double t : IntersectTest::SamplesOf(branch.Range, 64)) {
        const Point3 p = Eval(branch.Curve3d, t);
        REQUIRE(std::abs(std::hypot(p.X, p.Y) - 1.0) <= reach);
        REQUIRE(std::abs(p.Z) <= reach);
        const double lon = std::atan2(p.Y, p.X);
        REQUIRE(lon >= lon0 - reach);
        REQUIRE(lon <= lon1 + reach);
    }
}

} // namespace

/// The sphere's patch inside one quarter of the cylinder: both surfaces
/// rational, the valley from one side of the patch to the other. Before the
/// search's budget grew with the regions a trace settles, and the valley's
/// band with the room the curvature leaves, this ran out of budget on the
/// pairs beside the valley.
TEST_CASE("a rational cylinder and a sphere patch touch along an arc of the equator",
          "[intersect][generic][tangent][revolved]")
{
    const double lon0 = Pi / 4.0 - Pi / 7.0;
    const double lon1 = Pi / 4.0 + Pi / 7.0;
    const Surface cylinder{FullCylinder(-0.5, 0.5)};
    const Surface sphere{SpherePatch(lon0, lon1, -Pi / 6.0, Pi / 6.0)};
    for (const bool swapped : {false, true}) {
        CAPTURE(swapped);
        const auto r = swapped ? Intersect(sphere, Box2::Everything(), cylinder, Box2::Everything(),
                                           tolerance, ctx)
                               : Intersect(cylinder, Box2::Everything(), sphere, Box2::Everything(),
                                           tolerance, ctx);
        INFO(IntersectTest::ErrorText(r));
        REQUIRE(r.has_value());
        CheckEquator(*r, swapped ? sphere : cylinder, swapped ? cylinder : sphere, lon0, lon1);
    }
}

/// The same valley across a rational knot line: the Cartesian one-sided
/// derivatives agree even though the homogeneous derivatives need not.
TEST_CASE("a valley across an exactly Cartesian C1 rational knot answers",
          "[intersect][generic][tangent][revolved][knot]")
{
    const double lon0 = Pi / 2.0 - Pi / 7.0;
    const double lon1 = Pi / 2.0 + Pi / 7.0;
    BSplineSurface chart;
    SECTION("constant transverse weights")
    {
        chart = FullCylinder(-0.5, 0.5);
    }
    SECTION("MR-04: rational axial chart")
    {
        chart = AxialChart();
    }
    const Surface cylinder{chart};
    const Surface sphere{SpherePatch(lon0, lon1, -Pi / 6.0, Pi / 6.0)};
    for (const bool swapped : {false, true}) {
        CAPTURE(swapped);
        const auto r = swapped ? Intersect(sphere, Box2::Everything(), cylinder, Box2::Everything(),
                                           tolerance, ctx)
                               : Intersect(cylinder, Box2::Everything(), sphere, Box2::Everything(),
                                           tolerance, ctx);
        INFO(IntersectTest::ErrorText(r));
        REQUIRE(r.has_value());
        CheckEquator(*r, swapped ? sphere : cylinder, swapped ? cylinder : sphere, lon0, lon1);
    }
}

/// The covering cylinder's two true pcurve endpoints represent the same
/// spatial point on its seam. A complete result has two certified arcs,
/// one on each side, joined exactly once in space. A single pcurve spanning
/// the discontinuity, a truncated arc, or duplicated coverage is wrong.
TEST_CASE("a valley through a rational cover seam gives two joined certified arcs",
          "[intersect][generic][tangent][revolved][cover-seam]")
{
    const double lon = Pi / 7.0;
    const double reach = 4.0 * ctx.GetResolution();
    BSplineSurface chart;
    SECTION("constant transverse weights")
    {
        chart = FullCylinder(-0.5, 0.5);
    }
    SECTION("MR-04: rational axial chart")
    {
        chart = AxialChart();
    }
    const Surface cylinder{chart};
    const Surface sphere{SpherePatch(-lon, lon, -Pi / 6.0, Pi / 6.0)};
    for (const bool swapped : {false, true}) {
        CAPTURE(swapped);
        const auto& a = swapped ? sphere : cylinder;
        const auto& b = swapped ? cylinder : sphere;
        const auto r = Intersect(a, Box2::Everything(), b, Box2::Everything(), tolerance, ctx);
        INFO(IntersectTest::ErrorText(r));
        REQUIRE(r.has_value());
        REQUIRE(r->Points.empty());
        REQUIRE(r->Overlaps.empty());
        REQUIRE(r->Branches.size() == 2);
        REQUIRE(IntersectTest::ConnectivityOf(*r, reach).Curves == 1);
        std::array<std::size_t, 2> outer{};
        std::array<std::size_t, 2> seam{};
        double totalAngle = 0.0;
        for (const auto& branch : r->Branches) {
            REQUIRE(branch.Contact == Stereon::ContactType::Tangential);
            REQUIRE(branch.Transition == Stereon::SideTransition::Unresolved);
            REQUIRE(branch.IsCertified());
            REQUIRE(branch.Bound <= std::max(ctx.GetResolution(), tolerance));
            REQUIRE(IntersectTest::PcurveDeviation(branch, a, b, 128) <= branch.Bound + 1e-12);
            const auto& onCylinder = swapped ? branch.OnB : branch.OnA;
            const auto classify = [&](const double t) {
                const Point3 p = Eval(branch.Curve3d, t);
                const auto uv = Eval(onCylinder, t);
                if (Distance(p, Point3{1.0, 0.0, 0.0}) <= reach) {
                    const bool lower = std::abs(uv.X) <= reach;
                    const bool upper = std::abs(uv.X - 1.0) <= reach;
                    REQUIRE(lower != upper);
                    ++seam[upper ? 1 : 0];
                } else {
                    const bool lower =
                        Distance(p, Point3{std::cos(lon), -std::sin(lon), 0.0}) <= reach;
                    const bool upper =
                        Distance(p, Point3{std::cos(lon), std::sin(lon), 0.0}) <= reach;
                    REQUIRE(lower != upper);
                    ++outer[upper ? 1 : 0];
                }
            };
            classify(branch.Range.GetLower());
            classify(branch.Range.GetUpper());
            const Point3 first = Eval(branch.Curve3d, branch.Range.GetLower());
            const Point3 last = Eval(branch.Curve3d, branch.Range.GetUpper());
            totalAngle += std::abs(std::atan2(last.Y, last.X) - std::atan2(first.Y, first.X));
            for (const double t : IntersectTest::SamplesOf(branch.Range, 128)) {
                const Point3 p = Eval(branch.Curve3d, t);
                REQUIRE(std::abs(std::hypot(p.X, p.Y) - 1.0) <= reach);
                REQUIRE(std::abs(p.Z) <= reach);
                REQUIRE(std::abs(std::atan2(p.Y, p.X)) <= lon + reach);
                const auto uv = Eval(onCylinder, t);
                REQUIRE(uv.X >= -reach);
                REQUIRE(uv.X <= 1.0 + reach);
            }
        }
        REQUIRE(outer[0] == 1);
        REQUIRE(outer[1] == 1);
        REQUIRE(seam[0] == 1);
        REQUIRE(seam[1] == 1);
        REQUIRE(std::abs(totalAngle - 2.0 * lon) <= 8.0 * reach);
    }
}

/// A full periodic source valley against a regular cover. Both seams
/// describe the same circle and both operand orders must answer.
TEST_CASE("a closed annular tangential valley survives seam relocation",
          "[intersect][generic][tangent][periodic][closed-valley]")
{
    const Surface cover{AnnulusCover()};
    for (const std::size_t phase : {std::size_t{0}, std::size_t{2}}) {
        const Surface annulus{AnnularTrough(phase)};
        for (const bool swapped : {false, true}) {
            CAPTURE(phase, swapped);
            const auto& a = swapped ? cover : annulus;
            const auto& b = swapped ? annulus : cover;
            const auto r = Intersect(a, Box2::Everything(), b, Box2::Everything(), tolerance, ctx);
            INFO(IntersectTest::ErrorText(r));
            REQUIRE(r.has_value());
            CheckClosedValley(*r, a, b);
        }
    }
}

/// Reversing the source, inserting a knot or moving both surfaces leaves
/// the same closed circle. Check the pcurves in their actual charts.
TEST_CASE("a closed valley survives reversal, knot insertion and rigid motion",
          "[intersect][generic][tangent][periodic][closed-valley][metamorphic]")
{
    BSplineSurface source = AnnularTrough(0);
    BSplineSurface plane = AnnulusCover();
    double height = 0.0;
    SECTION("MR-04: reverse the periodic parameter")
    {
        source = AnnularTrough(0, true);
    }
    SECTION("MR-04: insert a knot inside the first quarter")
    {
        const auto refined = Stereon::InsertKnot(source, Stereon::ParameterDirection::U, 0.125);
        REQUIRE(refined.has_value());
        source = *refined;
    }
    SECTION("MR-01: quarter turn and axial translation")
    {
        height = 8.0;
        for (auto* patch : {&source, &plane}) {
            for (Point3& p : patch->Poles) {
                p = Point3{-p.Y, p.X, p.Z + height};
            }
        }
    }
    const Surface annulus{source};
    const Surface cover{plane};
    for (const bool swapped : {false, true}) {
        CAPTURE(swapped);
        const auto& a = swapped ? cover : annulus;
        const auto& b = swapped ? annulus : cover;
        const auto r = Intersect(a, Box2::Everything(), b, Box2::Everything(), tolerance, ctx);
        INFO(IntersectTest::ErrorText(r));
        REQUIRE(r.has_value());
        CheckClosedValley(*r, a, b, height);
    }
}
