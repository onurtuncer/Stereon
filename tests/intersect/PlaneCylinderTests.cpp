// SPDX-FileCopyrightText: 2026 Onur Tuncer and Stereon contributors
// SPDX-License-Identifier: MPL-2.0
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

// The plane–cylinder handler (the Boolean prototype's M3, ADR-0010,
// ADR-0029): a circle across the axis, two rulings, one tangent ruling or a
// proved separation along it, and an ellipse otherwise, every branch on the
// cylinder's angle with its pcurve on each surface; the ellipse's pcurve on
// the cylinder is a B-spline within the resolution of the sinusoid.

#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <numbers>
#include <string>
#include <vector>

import Stereon.Intersect;

#include "Checks.hpp"

using Catch::Matchers::WithinAbs;
using IntersectTest::ctx;
using IntersectTest::PcurveDeviation;
using Stereon::Box2;
using Stereon::Circle;
using Stereon::ContactType;
using Stereon::Cylinder;
using Stereon::Ellipse;
using Stereon::Interval;
using Stereon::Plane;
using Stereon::Point3;
using Stereon::SideTransition;
using Stereon::Surface;
using Stereon::Vec3;

namespace {

constexpr double pi = std::numbers::pi;

/// Radius 5 about z.
const Surface aboutZ{Cylinder{Point3{}, 5.0, Vec3{1.0, 0.0, 0.0}, Vec3{0.0, 1.0, 0.0}, true}};
/// Radius 5 about x, its angle from y towards z.
const Surface aboutX{Cylinder{Point3{}, 5.0, Vec3{0.0, 1.0, 0.0}, Vec3{0.0, 0.0, 1.0}, true}};

Surface Horizontal(const double z)
{
    return Surface{Plane{Point3{0.0, 0.0, z}, Vec3{1.0, 0.0, 0.0}, Vec3{0.0, 1.0, 0.0}}};
}

/// Independently intersect the cylinder's generator at each returned angle
/// with the plane, rather than deriving an oracle from the ellipse axes.
void CheckNearNormalSection(const Plane& plane, const Cylinder& cylinder)
{
    const Surface a{plane};
    const Surface b{cylinder};
    const Vec3 normal = Cross(plane.XAxis, plane.YAxis);
    const double gamma = Dot(normal, Axis(cylinder));
    for (const bool swapped : {false, true}) {
        const auto result = swapped ? Intersect(b, a, ctx) : Intersect(a, b, ctx);
        INFO(IntersectTest::ErrorText(result));
        REQUIRE(result.has_value());
        REQUIRE(result->Branches.size() == 1);
        REQUIRE(result->Points.empty());
        REQUIRE(result->Overlaps.empty());
        const auto& section = result->Branches.front();
        REQUIRE(section.Contact == ContactType::Crossing);
        REQUIRE(section.IsCertified());
        REQUIRE(section.Bound <= ctx.GetResolution());
        const auto& onCylinder = swapped ? section.OnA : section.OnB;
        CHECK_THAT(Eval(onCylinder, section.Range.GetLower()).X, WithinAbs(0.0, 1e-12));
        CHECK_THAT(Eval(onCylinder, section.Range.GetUpper()).X,
                   WithinAbs(Stereon::CirclePeriod, 1e-12));
        CHECK(PcurveDeviation(section, swapped ? b : a, swapped ? a : b, 128) <=
              ctx.GetResolution());
        for (const double t : IntersectTest::SamplesOf(section.Range, 128)) {
            const double u = Eval(onCylinder, t).X;
            const Point3 foot = Eval(cylinder, Stereon::Point2{u, 0.0});
            const double v = Dot(plane.Origin - foot, normal) / gamma;
            const Point3 expected = Eval(cylinder, Stereon::Point2{u, v});
            CHECK(Distance(Eval(section.Curve3d, t), expected) <= ctx.GetResolution());
        }
    }
}

} // namespace

TEST_CASE("a plane across the axis cuts a circle on the cylinder's angle", "[intersect][cylinder]")
{
    const auto result = Intersect(Horizontal(3.0), aboutZ, ctx);
    REQUIRE(result.has_value());
    REQUIRE(result->Branches.size() == 1);
    const Stereon::IntersectionBranch& branch = result->Branches.front();
    const Circle* circle = branch.Curve3d.Target<Circle>();
    REQUIRE(circle != nullptr);
    REQUIRE(circle->Radius == 5.0);
    REQUIRE(Distance(circle->Center, Point3{0.0, 0.0, 3.0}) == 0.0);
    REQUIRE(branch.Contact == ContactType::Crossing);
    REQUIRE(branch.Transition == SideTransition::OppositeSide);
    REQUIRE(branch.Range == Interval{0.0, Stereon::CirclePeriod});
    REQUIRE(branch.OnA.Target<Stereon::Circle2d>() != nullptr);
    REQUIRE(branch.OnB.Target<Stereon::Line2d>() != nullptr);
    REQUIRE(PcurveDeviation(branch, Horizontal(3.0), aboutZ) <= 1e-14);
    REQUIRE(branch.IsCertified());
    REQUIRE(branch.Bound <= ctx.GetResolution());

    // Half the angular domain: half the circle. Outside the height: nothing.
    const Box2 half{Interval{0.0, pi}, Interval::Everything()};
    REQUIRE(
        Intersect(Horizontal(3.0), Box2::Everything(), aboutZ, half, ctx)->Branches.front().Range ==
        Interval{0.0, pi});
    const Box2 above{Interval{0.0, Stereon::CirclePeriod}, Interval{5.0, 9.0}};
    REQUIRE(Intersect(Horizontal(3.0), Box2::Everything(), aboutZ, above, ctx)->IsEmpty());
}

/// Replay the AD counterexample with independently normalised frames and
/// near-normal perturbations, at two scales and in both cylinder handednesses.
/// Require consistent radial phase and certified surface agreement.
TEST_CASE("near-normal plane cylinder sections retain their radial phase",
          "[intersect][cylinder][regression]")
{
    // AD release evidence, PR #456: RapidCheck seed 12330031907314958284.
    // Independently normalised proportional vectors need not give bitwise
    // parallel stored frames. Perturbations cover nearby genuine ellipses.
    const Vec3 axis{-21.0 / 8.0, -14.0 / 8.0, -21.0 / 8.0};
    const Vec3 normal{-27.0 / 8.0, -18.0 / 8.0, -27.0 / 8.0};
    for (const double scale : {1.0, 8.0}) {
        const Point3 origin{-5.0 * scale, -5.0 * scale, -5.0 * scale};
        const Point3 planeOrigin = origin + scale * Vec3{-5.0, -5.0, -5.0};
        for (const double perturbation : {0.0, 0x1p-26, 0x1p-40, 0x1p-50}) {
            const Plane plane =
                IntersectTest::PlaneWithNormal(planeOrigin, normal + Vec3{perturbation, 0.0, 0.0});
            Cylinder cylinder = IntersectTest::CylinderAbout(origin, axis, scale);
            CheckNearNormalSection(plane, cylinder);
            cylinder.RightHanded = false;
            CheckNearNormalSection(plane, cylinder);
        }
    }
}

TEST_CASE("a left-handed cylinder's circle agrees on both surfaces", "[intersect][cylinder]")
{
    const Surface inward{Cylinder{Point3{}, 5.0, Vec3{1.0, 0.0, 0.0}, Vec3{0.0, 1.0, 0.0}, false}};
    const auto result = Intersect(Horizontal(3.0), inward, ctx);
    REQUIRE(result->Branches.size() == 1);
    REQUIRE(PcurveDeviation(result->Branches.front(), Horizontal(3.0), inward) <= 1e-14);
    REQUIRE(Intersect(inward, Horizontal(3.0), ctx)->Branches.size() == 1);
}

TEST_CASE("a plane along the axis cuts two rulings, in order of angle", "[intersect][cylinder]")
{
    const auto result = Intersect(Horizontal(2.0), aboutX, ctx);
    REQUIRE(result.has_value());
    REQUIRE(result->Branches.size() == 2);
    double previous = -1.0;
    for (const Stereon::IntersectionBranch& branch : result->Branches) {
        const Stereon::Line* line = branch.Curve3d.Target<Stereon::Line>();
        REQUIRE(line != nullptr);
        REQUIRE_THAT(std::abs(line->Direction.X), WithinAbs(1.0, 1e-15));
        REQUIRE_THAT(line->Origin.Z, WithinAbs(2.0, 1e-14));
        REQUIRE_THAT(std::abs(line->Origin.Y), WithinAbs(std::sqrt(21.0), 1e-14));
        REQUIRE(branch.Contact == ContactType::Crossing);
        REQUIRE(branch.Transition == SideTransition::OppositeSide);
        REQUIRE(PcurveDeviation(branch, Horizontal(2.0), aboutX) <= 1e-13);
        const double u = branch.OnB.Target<Stereon::Line2d>()->Origin.X;
        REQUIRE(u > previous);
        previous = u;
    }

    // Clipped by the cylinder's height and the plane's box.
    const Box2 planeBox{Interval{-1.0, 4.0}, Interval{-9.0, 9.0}};
    const Box2 cylinderBox{Interval{0.0, Stereon::CirclePeriod}, Interval{1.0, 7.0}};
    const auto clipped = Intersect(Horizontal(2.0), planeBox, aboutX, cylinderBox, ctx);
    REQUIRE(clipped->Branches.size() == 2);
    for (const Stereon::IntersectionBranch& branch : clipped->Branches) {
        REQUIRE_THAT(branch.Range.GetLower(), WithinAbs(1.0, 1e-14));
        REQUIRE_THAT(branch.Range.GetUpper(), WithinAbs(4.0, 1e-14));
        REQUIRE(branch.IsCertified());
        REQUIRE(branch.Bound < 1e-12);
    }
}

TEST_CASE("a plane touching the cylinder gives one tangent ruling, same side",
          "[intersect][cylinder]")
{
    const auto result = Intersect(Horizontal(5.0), aboutX, ctx);
    REQUIRE(result.has_value());
    REQUIRE(result->Branches.size() == 1);
    const Stereon::IntersectionBranch& branch = result->Branches.front();
    REQUIRE(branch.Contact == ContactType::Tangential);
    REQUIRE(branch.Transition == SideTransition::SameSide);
    REQUIRE(Distance(branch.Curve3d.Target<Stereon::Line>()->Origin, Point3{0.0, 0.0, 5.0}) <=
            1e-14);
    REQUIRE(PcurveDeviation(branch, Horizontal(5.0), aboutX) <= 1e-13);
    // From below as well.
    REQUIRE(Intersect(Horizontal(-5.0), aboutX, ctx)->Branches.front().Contact ==
            ContactType::Tangential);
}

TEST_CASE("a plane along the axis beyond the radius is proved separate", "[intersect][cylinder]")
{
    REQUIRE(Intersect(Horizontal(5.0004), aboutX, ctx)->IsEmpty());
    REQUIRE(Intersect(Horizontal(-7.0), aboutX, ctx)->IsEmpty());
    REQUIRE(Intersect(aboutX, Horizontal(5.0004), ctx)->IsEmpty());
}

TEST_CASE("an oblique plane cuts an ellipse, exact on the plane and fitted on the cylinder",
          "[intersect][cylinder]")
{
    const Surface oblique{IntersectTest::PlaneWithNormal(Point3{}, Vec3{0.0, 1.0, 1.0})};
    const auto result = Intersect(oblique, aboutZ, ctx);
    INFO(IntersectTest::ErrorText(result));
    REQUIRE(result.has_value());
    REQUIRE(result->Branches.size() == 1);
    const Stereon::IntersectionBranch& branch = result->Branches.front();
    const Ellipse* ellipse = branch.Curve3d.Target<Ellipse>();
    REQUIRE(ellipse != nullptr);
    REQUIRE_THAT(ellipse->MajorRadius, WithinAbs(5.0 * std::sqrt(2.0), 1e-14));
    REQUIRE(ellipse->MinorRadius == 5.0);
    REQUIRE(Distance(ellipse->Center, Point3{}) <= 1e-15);
    REQUIRE(branch.OnA.Target<Stereon::Ellipse2d>() != nullptr);
    REQUIRE(branch.OnB.Target<Stereon::BSplineCurve2d>() != nullptr);
    REQUIRE_THAT(Width(branch.Range), WithinAbs(Stereon::CirclePeriod, 1e-14));
    // Certified over the whole turn, the fitted pcurve included.
    REQUIRE(branch.IsCertified());
    REQUIRE(branch.Bound <= ctx.GetResolution());
    // The exact pcurve on the plane, the fitted one on the cylinder.
    for (const double t : IntersectTest::SamplesOf(branch.Range, 500)) {
        const Point3 p = Eval(branch.Curve3d, t);
        REQUIRE(Distance(p, Eval(oblique, Eval(branch.OnA, t))) <= 1e-13);
        REQUIRE(Distance(p, Eval(aboutZ, Eval(branch.OnB, t))) <= ctx.GetResolution());
        const Stereon::Point2 uv = Eval(branch.OnB, t);
        REQUIRE(uv.X >= -1e-12);
        REQUIRE(uv.X <= Stereon::CirclePeriod + 1e-12);
    }

    // Half the angular domain.
    const Box2 half{Interval{0.0, pi}, Interval::Everything()};
    const auto part = Intersect(oblique, Box2::Everything(), aboutZ, half, ctx);
    REQUIRE(part->Branches.size() == 1);
    REQUIRE_THAT(Width(part->Branches.front().Range), WithinAbs(pi, 1e-14));
    // Heights the ellipse never reaches (it stays within |z| <= 5).
    const Box2 above{Interval{0.0, Stereon::CirclePeriod}, Interval{6.0, 9.0}};
    REQUIRE(Intersect(oblique, Box2::Everything(), aboutZ, above, ctx)->IsEmpty());
}

TEST_CASE("ellipse pcurve work is bounded before converting or allocating its samples",
          "[intersect][cylinder]")
{
    const Surface oblique{IntersectTest::PlaneWithNormal(Point3{}, Vec3{0.0, 1.0, 1.0})};
    // The first count is finite but beyond the work budget, the second beyond
    // size_t, and the last underflows the spacing calculation to zero.
    for (const double resolution : {1e-20, 1e-100, std::numeric_limits<double>::denorm_min()}) {
        const auto result = Intersect(oblique, aboutZ, ctx.WithResolution(resolution));
        REQUIRE_FALSE(result.has_value());
        REQUIRE(result.error().GetCode() == Stereon::ErrorCode::CertificationFailed);
        REQUIRE(std::string(result.error().GetMessage()).find("sample budget") !=
                std::string::npos);
    }
}

TEST_CASE("the cylinder first gives the same branches with the sides swapped",
          "[intersect][cylinder]")
{
    const Surface oblique{
        IntersectTest::PlaneWithNormal(Point3{1.0, 2.0, 3.0}, Vec3{1.0, 0.0, 2.0})};
    const auto swapped = Intersect(aboutZ, oblique, ctx);
    INFO(IntersectTest::ErrorText(swapped));
    REQUIRE(swapped.has_value());
    REQUIRE(swapped->Branches.size() == 1);
    REQUIRE(swapped->Branches.front().OnA.Target<Stereon::BSplineCurve2d>() != nullptr);
    REQUIRE(swapped->Branches.front().OnB.Target<Stereon::Ellipse2d>() != nullptr);
    REQUIRE(PcurveDeviation(swapped->Branches.front(), aboutZ, oblique, 300) <=
            ctx.GetResolution());
}

TEST_CASE("bounded plane patches cannot receive uncut conic branches",
          "[intersect][cylinder][regression]")
{
    const Box2 central{Interval{-0.1, 0.1}, Interval{-0.1, 0.1}};
    const auto inside = Intersect(Horizontal(0.0), central, aboutZ, Box2::Everything(), ctx);
    REQUIRE(inside.has_value());
    REQUIRE(inside->IsEmpty());

    const Box2 partial{Interval{-1.0, 1.0}, Interval{4.0, 6.0}};
    const auto circle = Intersect(Horizontal(0.0), partial, aboutZ, Box2::Everything(), ctx);
    REQUIRE(circle.has_value());
    REQUIRE(circle->Branches.size() == 1);
    const auto& arc = circle->Branches.front();
    CHECK_THAT(arc.Range.GetLower(), WithinAbs(std::acos(0.2), 1e-14));
    CHECK_THAT(arc.Range.GetUpper(), WithinAbs(std::acos(-0.2), 1e-14));
    CHECK(arc.IsCertified());
    CHECK(PcurveDeviation(arc, Horizontal(0.0), aboutZ) <= ctx.GetResolution());

    const Surface oblique{IntersectTest::PlaneWithNormal(Point3{}, Vec3{0.0, 1.0, 1.0})};
    const auto ellipse = Intersect(oblique, central, aboutZ, Box2::Everything(), ctx);
    REQUIRE(ellipse.has_value());
    REQUIRE(ellipse->IsEmpty());
}

TEST_CASE("plane cylinder circles clip across the seam and against both domains",
          "[intersect][cylinder][regression]")
{
    const Surface plane = Horizontal(3.0);
    const Box2 right{Interval{0.0, 6.0}, Interval{-6.0, 6.0}};
    const auto result = Intersect(plane, right, aboutZ, Box2::Everything(), ctx);
    REQUIRE(result);
    REQUIRE(result->Branches.size() == 2);
    CHECK_THAT(result->Branches[0].Range.GetLower(), WithinAbs(0.0, 1e-14));
    CHECK_THAT(result->Branches[0].Range.GetUpper(), WithinAbs(pi / 2.0, 1e-14));
    CHECK_THAT(result->Branches[1].Range.GetLower(), WithinAbs(3.0 * pi / 2.0, 1e-14));
    CHECK_THAT(result->Branches[1].Range.GetUpper(), WithinAbs(2.0 * pi, 1e-14));
    const auto swapped = Intersect(aboutZ, Box2::Everything(), plane, right, ctx);
    REQUIRE(swapped);
    REQUIRE(swapped->Branches.size() == result->Branches.size());
    for (std::size_t i = 0; i < result->Branches.size(); ++i) {
        CHECK(result->Branches[i].IsCertified());
        CHECK(swapped->Branches[i].Range == result->Branches[i].Range);
        CHECK(PcurveDeviation(swapped->Branches[i], aboutZ, plane) <= ctx.GetResolution());
    }
    const Box2 shifted{Interval{-pi, pi}, Interval{2.0, 4.0}};
    const auto continuous = Intersect(plane, right, aboutZ, shifted, ctx);
    REQUIRE(continuous);
    REQUIRE(continuous->Branches.size() == 1);
    CHECK_THAT(continuous->Branches[0].Range.GetLower(), WithinAbs(-pi / 2.0, 1e-14));
    CHECK_THAT(continuous->Branches[0].Range.GetUpper(), WithinAbs(pi / 2.0, 1e-14));
    const Box2 angular{Interval{pi / 4.0, 3.0 * pi / 4.0}, Interval{2.0, 4.0}};
    const auto cut = Intersect(plane, right, aboutZ, angular, ctx);
    REQUIRE(cut);
    REQUIRE(cut->Branches.size() == 1);
    CHECK_THAT(cut->Branches[0].Range.GetLower(), WithinAbs(pi / 4.0, 1e-14));
    CHECK_THAT(cut->Branches[0].Range.GetUpper(), WithinAbs(pi / 2.0, 1e-14));
}

TEST_CASE("plane cylinder clipping retains a singleton touch and proves an exterior miss",
          "[intersect][cylinder][regression]")
{
    const Surface plane = Horizontal(0.0);
    const Box2 touch{Interval{-6.0, -5.0}, Interval{-1.0, 1.0}};
    const auto result = Intersect(plane, touch, aboutZ, Box2::Everything(), ctx);
    REQUIRE(result);
    REQUIRE(result->Branches.size() == 1);
    const auto& point = result->Branches.front();
    CHECK(point.Range.GetLower() == point.Range.GetUpper());
    CHECK_THAT(point.Range.GetLower(), WithinAbs(pi, 1e-14));
    CHECK(point.IsCertified());
    const Box2 singleton{Interval{pi}, Interval::Everything()};
    const auto one = Intersect(plane, touch, aboutZ, singleton, ctx);
    REQUIRE(one);
    REQUIRE(one->Branches.size() == 1);
    CHECK(one->Branches.front().Range == Interval{pi});
    const Box2 corner{Interval{4.0, 6.0}, Interval{4.0, 6.0}};
    const auto miss = Intersect(plane, corner, aboutZ, Box2::Everything(), ctx);
    REQUIRE(miss);
    CHECK(miss->IsEmpty());
}

TEST_CASE("clipped circular sections agree with a dense independent box-membership oracle",
          "[intersect][cylinder][property]")
{
    // Translation and power-of-two scaling preserve these input frames.
    // Off-boundary samples test completeness as well as reported geometry.
    for (const double scale : {0.5, 1.0, 8.0}) {
        const Point3 center{8.0, -4.0, 2.0};
        const Surface cylinder{Cylinder{center, 5.0 * scale, Vec3{1, 0, 0}, Vec3{0, 1, 0}}};
        const Surface plane{Plane{center, Vec3{0, 1, 0}, Vec3{-1, 0, 0}}};
        for (const double left : {-4.0, -1.0, 1.0}) {
            const Box2 box{Interval{left * scale, 4.5 * scale},
                           Interval{-4.5 * scale, 2.0 * scale}};
            const auto result = Intersect(plane, box, cylinder, Box2::Everything(), ctx);
            REQUIRE(result);
            for (const auto& branch : result->Branches) {
                CHECK(branch.IsCertified());
                CHECK(PcurveDeviation(branch, plane, cylinder) <= ctx.GetResolution());
            }
            constexpr int samples = 257;
            for (int k = 0; k < samples; ++k) {
                const double t = 2.0 * pi * (k + 0.5) / samples;
                const double x = 5.0 * scale * std::sin(t);
                const double y = -5.0 * scale * std::cos(t);
                const bool expected = Contains(box.X, x) && Contains(box.Y, y);
                const bool found = std::ranges::any_of(result->Branches, [&](const auto& branch) {
                    return Contains(branch.Range, t);
                });
                CHECK(found == expected);
            }
        }
    }
}

TEST_CASE("plane cylinder sections use one representative of a repeated angular chart",
          "[intersect][cylinder][regression]")
{
    const double infinity = std::numeric_limits<double>::infinity();
    for (const Interval request :
         {Interval{-infinity, -pi}, Interval{-3 * pi, pi}, Interval{-3 * pi, infinity}}) {
        const Box2 box{request, Interval{-6, 6}};
        const auto result = Intersect(Horizontal(0), Box2::Everything(), aboutZ, box, ctx);
        REQUIRE(result);
        REQUIRE(result->Branches.size() == 1);
        CHECK(result->Branches.front().Range == Interval{-3 * pi, -pi});
    }
    // The face box supplied by ImprintBodies includes a resolution margin
    // outside both seam uses. The branch must close on the actual face seam.
    const double margin = ctx.GetResolution();
    const Box2 padded{Interval{-margin, Stereon::CirclePeriod + margin}, Interval{-6, 6}};
    const auto disc = Intersect(Horizontal(0), Box2::Everything(), aboutZ, padded, ctx);
    REQUIRE(disc);
    REQUIRE(disc->Branches.size() == 1);
    CHECK(disc->Branches.front().Range == Interval{0, Stereon::CirclePeriod});

    const Box2 remote{Interval{1e100, infinity}, Interval::Everything()};
    const auto unresolved = Intersect(Horizontal(0), Box2::Everything(), aboutZ, remote, ctx);
    REQUIRE_FALSE(unresolved);
    CHECK(unresolved.error().GetCode() == Stereon::ErrorCode::CertificationFailed);
}

TEST_CASE("plane cylinder rulings retain their lifted angular coordinates",
          "[intersect][cylinder][regression]")
{
    const Surface plane{Plane{Point3{}, Vec3{1, 0, 0}, Vec3{0, 0, 1}}};
    const Box2 box{Interval{1.5 * pi, 3.5 * pi}, Interval{-1, 1}};
    const auto result = Intersect(plane, Box2::Everything(), aboutZ, box, ctx);
    REQUIRE(result);
    REQUIRE(result->Branches.size() == 2);
    for (const auto& branch : result->Branches) {
        const Stereon::Point2 uv = Eval(branch.OnB, 0.0);
        CHECK(Contains(box.X, uv.X));
        CHECK(PcurveDeviation(branch, plane, aboutZ) <= ctx.GetResolution());
    }
}
