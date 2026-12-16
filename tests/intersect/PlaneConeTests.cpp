// SPDX-FileCopyrightText: 2026 Onur Tuncer and Stereon contributors
// SPDX-License-Identifier: MPL-2.0
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

// A plane across a cone in an ellipse (issue #155, PlaneCone.cpp): the
// exact ellipse, its exact pcurve on the plane, and a fitted pcurve on the
// cone certified through the cone chart's residual series. The ellipse is
// checked against an independent closed form, the generators' crossings of
// the plane, w = h / (n . g(u)); each configuration outside the closed
// form's margins must reach the fallback, the parametric-implicit trace,
// whose branches are fitted B-splines, never an Ellipse. The corpus family
// curved-ssi/plane-cone is counted fixture by fixture.

#include "Json.hpp"

#include <catch2/catch_test_macros.hpp>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <filesystem>
#include <numbers>
#include <string>
#include <vector>

import Stereon.Intersect;

#include "Checks.hpp"

using IntersectTest::ctx;
using Stereon::Box2;
using Stereon::BSplineCurve2d;
using Stereon::Cone;
using Stereon::ContactType;
using Stereon::Ellipse;
using Stereon::IntersectionBranch;
using Stereon::Interval;
using Stereon::Plane;
using Stereon::Point3;
using Stereon::Surface;
using Stereon::SurfaceSurfaceIntersection;
using Stereon::Vec3;

namespace {

constexpr double pi = std::numbers::pi;
/// One unit in the last place at 2 pi.
const double ulp = std::nextafter(2.0 * pi, 8.0) - 2.0 * pi;
const Vec3 X{1.0, 0.0, 0.0};
const Vec3 Y{0.0, 1.0, 0.0};
const Vec3 Z{0.0, 0.0, 1.0};
const Box2 baseTurn{Interval{0.0, 2.0 * pi}, Interval{-8.0, 8.0}};

/// A plane through `at` whose normal leans `tilt` from the z axis toward
/// the direction `heading` in the xy plane.
Plane Tilted(const Point3& at, const double tilt, const double heading)
{
    const Vec3 n{std::sin(tilt) * std::cos(heading), std::sin(tilt) * std::sin(heading),
                 std::cos(tilt)};
    return IntersectTest::PlaneWithNormal(at, n);
}

/// The plane's point on the generator at angle u, by the independent
/// closed form: A + w g(u), w = n . (O - A) / n . g(u).
Point3 OnGenerator(const Plane& plane, const Cone& cone, const double u)
{
    const Vec3 n = Normalized(Cross(plane.XAxis, plane.YAxis));
    const Vec3 k = Axis(cone);
    const Vec3 g =
        std::sin(cone.SemiAngle) * (std::cos(u) * cone.XAxis + std::sin(u) * cone.YAxis) +
        std::cos(cone.SemiAngle) * k;
    const Point3 apex = Apex(cone);
    return apex + (Dot(n, plane.Origin - apex) / Dot(n, g)) * g;
}

/// Whether a result came from the closed form: one branch, an Ellipse.
bool FromClosedForm(const SurfaceSurfaceIntersection& r)
{
    return r.Branches.size() == 1 && r.Points.empty() &&
           r.Branches.front().Curve3d.Target<Ellipse>() != nullptr;
}

/// The section, in both orders: one certified crossing whose ellipse holds
/// every generator's crossing of the plane, whose pcurves agree with the
/// ellipse within the resolution, and whose cone pcurve runs over the base
/// turn from seam to seam. The swapped order has the same curve with its
/// pcurves exchanged.
void RequireSection(const Plane& plane, const Cone& cone, const Box2& coneBox)
{
    const Surface a{plane};
    const Surface b{cone};
    const auto result = Intersect(a, Box2::Everything(), b, coneBox, ctx);
    REQUIRE(result.has_value());
    REQUIRE(FromClosedForm(*result));
    const IntersectionBranch& branch = result->Branches.front();
    CHECK(branch.Contact == ContactType::Crossing);
    CHECK(branch.Bound <= ctx.GetResolution());
    CHECK(IntersectTest::PcurveDeviation(branch, a, b, 4096) <= ctx.GetResolution());
    const Ellipse* section = branch.Curve3d.Target<Ellipse>();
    REQUIRE(section != nullptr);
    const Ellipse& e = *section;
    const double scale = e.MajorRadius;
    for (int k = 0; k < 64; ++k) {
        const Point3 p = OnGenerator(plane, cone, 2.0 * pi * k / 64.0);
        const Vec3 w = p - e.Center;
        const double x = Dot(w, e.XAxis) / e.MajorRadius;
        const double y = Dot(w, e.YAxis) / e.MinorRadius;
        CHECK(std::abs(x * x + y * y - 1.0) <= 1e-12 * 64.0);
        CHECK(std::abs(Dot(w, Cross(e.XAxis, e.YAxis))) <= 1e-12 * scale);
    }
    const Interval range = branch.Range;
    // The pcurve's end poles lie on the seam exactly; its evaluation there
    // is within the basis's rounding of them.
    const auto* spline = branch.OnB.Target<BSplineCurve2d>();
    REQUIRE(spline != nullptr);
    CHECK(spline->Poles.front().X == 0.0);
    CHECK(spline->Poles.back().X == 2.0 * pi);
    CHECK(std::abs(Eval(branch.OnB, range.GetLower()).X) <= 4.0 * ulp);
    CHECK(std::abs(Eval(branch.OnB, range.GetUpper()).X - 2.0 * pi) <= 4.0 * ulp);
    const auto swapped = Intersect(b, coneBox, a, Box2::Everything(), ctx);
    REQUIRE(swapped.has_value());
    REQUIRE(FromClosedForm(*swapped));
    const IntersectionBranch& other = swapped->Branches.front();
    const Ellipse* otherSection = other.Curve3d.Target<Ellipse>();
    REQUIRE(otherSection != nullptr);
    CHECK(*otherSection == e);
    CHECK(other.Range == range);
    CHECK(other.Bound == branch.Bound);
    for (const double t : IntersectTest::SamplesOf(range, 16)) {
        CHECK(Eval(other.OnA, t) == Eval(branch.OnB, t));
        CHECK(Eval(other.OnB, t) == Eval(branch.OnA, t));
    }
}

/// The fallback answered: no Ellipse branch, whatever the trace concluded.
void RequireFallback(const Surface& a, const Box2& boxA, const Surface& b, const Box2& boxB)
{
    for (const bool swap : {false, true}) {
        const auto result =
            swap ? Intersect(b, boxB, a, boxA, ctx) : Intersect(a, boxA, b, boxB, ctx);
        if (result) {
            for (const IntersectionBranch& branch : result->Branches) {
                CHECK(branch.Curve3d.Target<Ellipse>() == nullptr);
            }
        }
    }
}

const Cone upright{Point3{}, 0.0, pi / 6.0, X, Y, true};

} // namespace

/// Regular oblique sections across cone variants, tilts and headings give
/// the exact ellipse, a certified cone pcurve and the same answer swapped.
TEST_CASE("oblique plane-cone sections are exact ellipses with certified pcurves",
          "[intersect][surface-surface][plane-cone]")
{
    const Cone leftHanded{Point3{1.0, -2.0, 0.5}, 0.0, pi / 6.0, Y, X, false};
    const Cone opensDown{Point3{}, 0.0, -pi / 5.0, X, Y, true};
    const Cone frustum{Point3{0.5, 0.25, -1.0}, 1.5, pi / 7.0, X, Y, true};
    for (const double tilt : {0.05, 0.3, 0.55}) {
        for (const double heading : {0.0, 1.0, 2.5, 4.0}) {
            INFO("tilt " << tilt << " heading " << heading);
            RequireSection(Tilted(Point3{0.0, 0.0, 3.0}, tilt, heading), upright, baseTurn);
            // The lower nappe, where u is the radial part's angle turned by pi.
            RequireSection(Tilted(Point3{0.0, 0.0, -3.0}, tilt, heading), upright, baseTurn);
            RequireSection(Tilted(Point3{1.0, -2.0, 3.5}, tilt, heading), leftHanded, baseTurn);
            RequireSection(Tilted(Point3{0.0, 0.0, -2.5}, tilt * 0.8, heading), opensDown,
                           baseTurn);
            RequireSection(Tilted(Point3{0.5, 0.25, 0.5}, tilt, heading), frustum, baseTurn);
        }
    }
}

/// Sections far from the origin and with large ellipses stay closed-form.
TEST_CASE("far and large plane-cone sections certify in the closed form",
          "[intersect][surface-surface][plane-cone]")
{
    const Point3 far{1.0e3, -2.0e3, 5.0e2};
    const Cone placed{far, 0.0, pi / 6.0, X, Y, true};
    const Box2 tall{Interval{0.0, 2.0 * pi}, Interval{-800.0, 800.0}};
    RequireSection(Tilted(far + 300.0 * Z, 0.6, 1.3), placed, tall);
    RequireSection(Tilted(far - 150.0 * Z, 0.3, 5.0), placed, tall);
}

/// Trimmed charts, near-parabolas, hyperbolas, near-apex planes and normals
/// near the axis give no closed-form ellipse in either order.
TEST_CASE("plane-cone configurations outside the closed form reach the fallback",
          "[intersect][surface-surface][plane-cone]")
{
    const Surface cone{upright};
    const Surface plane{Tilted(Point3{0.0, 0.0, 3.0}, 0.5, 0.7)};
    SECTION("a cone box other than the base turn in u")
    {
        RequireFallback(plane, Box2::Everything(), cone,
                        Box2{Interval{1.0, 1.0 + 2.0 * pi}, Interval{-8.0, 8.0}});
        RequireFallback(plane, Box2::Everything(), cone,
                        Box2{Interval{0.0, pi}, Interval{-8.0, 8.0}});
    }
    SECTION("a cone box that cuts the section in v")
    {
        RequireFallback(plane, Box2::Everything(), cone,
                        Box2{Interval{0.0, 2.0 * pi}, Interval{-8.0, 3.4}});
    }
    SECTION("a plane box that cuts the section")
    {
        RequireFallback(plane, Box2{Interval{-1.0, 1.0}, Interval{-1.0, 1.0}}, cone, baseTurn);
    }
    SECTION("near a parabola, and a hyperbola")
    {
        RequireFallback(Surface{Tilted(Point3{0.0, 0.0, 1.0}, pi / 3.0 - 1e-3, 0.4)},
                        Box2::Everything(), cone, baseTurn);
        RequireFallback(Surface{Tilted(Point3{0.0, 0.0, 1.0}, 1.2, 0.4)}, Box2::Everything(), cone,
                        baseTurn);
    }
    SECTION("a plane within a few tolerances of the apex, the chart's pole")
    {
        const double near = 4.0 * ctx.GetResolution();
        RequireFallback(Surface{Tilted(Point3{0.0, 0.0, near}, 0.3, 0.2)}, Box2::Everything(), cone,
                        baseTurn);
    }
    SECTION("a normal within 2^-16 of the axis, next to the coaxial circle")
    {
        RequireFallback(Surface{Tilted(Point3{0.0, 0.0, 2.0}, 1e-6, 0.2)}, Box2::Everything(), cone,
                        baseTurn);
    }
}

/// The curved-ssi plane-cone corpus: the 12 tilted fixtures take the closed
/// form and the 24 others the existing handlers.
TEST_CASE("the closed form answers the oblique corpus sections and only those",
          "[intersect][surface-surface][plane-cone][corpus]")
{
    const std::filesystem::path folder =
        std::filesystem::path(STEREON_CORPUS_DIR) / "curved-ssi" / "plane-cone";
    std::size_t closed = 0;
    std::size_t other = 0;
    for (const auto& entry : std::filesystem::directory_iterator(folder)) {
        if (entry.path().extension() != ".json") {
            continue;
        }
        const auto c = StereonTest::ReadJsonFile(entry.path());
        const std::string name = entry.path().stem().string();
        INFO(name);
        const auto& s = c["inputs"]["surfaces"];
        const auto vec = [](const StereonTest::JsonValue& v) {
            return Vec3{v[0].AsNumber(), v[1].AsNumber(), v[2].AsNumber()};
        };
        const auto point = [&](const StereonTest::JsonValue& v) {
            const Vec3 w = vec(v);
            return Point3{w.X, w.Y, w.Z};
        };
        const Surface plane{Plane{point(s[0]["origin"]), vec(s[0]["x_axis"]), vec(s[0]["y_axis"])}};
        const Surface cone{Cone{point(s[1]["origin"]), s[1]["radius"].AsNumber(),
                                s[1]["semi_angle"].AsNumber(), vec(s[1]["x_axis"]),
                                vec(s[1]["y_axis"]), true}};
        const auto& box = s[1]["box"];
        const Box2 coneBox{Interval{box[0][0].AsNumber(), box[0][1].AsNumber()},
                           Interval{box[1][0].AsNumber(), box[1][1].AsNumber()}};
        const auto result = Intersect(plane, Box2::Everything(), cone, coneBox,
                                      c["inputs"]["tolerance"].AsNumber(), ctx);
        REQUIRE(result.has_value());
        if (FromClosedForm(*result)) {
            CHECK(name.starts_with("tilted-"));
            ++closed;
        } else {
            // The apex, perpendicular, lower-nappe and beyond-box sections
            // have their own closed forms (ElementaryPairs.cpp): PlaneThroughApex
            // and the coaxial circles.
            CHECK_FALSE(name.starts_with("tilted-"));
            ++other;
        }
    }
    CHECK(closed == 12);
    CHECK(other == 24);
}
