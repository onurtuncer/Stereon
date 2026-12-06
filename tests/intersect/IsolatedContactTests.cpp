// SPDX-FileCopyrightText: 2026 Onur Tuncer and Stereon contributors
// SPDX-License-Identifier: MPL-2.0
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

// Isolated contacts of analytic surfaces off any common axis, which the
// parametric-implicit trace proves by convexity (ADR-0010, ADR-0029): f =
// F(S(u, v)) is strictly convex or concave over a box about its critical
// point and keeps one sign on the box's edges, so the box holds the contact
// alone. Every expected point is a closed form worked in its comment: the
// surfaces' extreme points along a common normal, where one lies on the
// other's side. Each configuration runs in both operand orders, translated
// far out, scaled by powers of two and turned by an exact permutation of
// the axes.

#include <catch2/catch_test_macros.hpp>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <functional>
#include <limits>
#include <numbers>
#include <string>
#include <vector>

import Stereon.Intersect;

#include "Checks.hpp"

using IntersectTest::ctx;
using Stereon::Box2;
using Stereon::Cone;
using Stereon::Cylinder;
using Stereon::Ellipsoid;
using Stereon::Interval;
using Stereon::Plane;
using Stereon::Point3;
using Stereon::Sphere;
using Stereon::Surface;
using Stereon::Torus;
using Stereon::Vec3;

namespace {

constexpr double pi = std::numbers::pi;

/// An exact placement: a permutation of the axes, a dyadic shift and scale.
struct Placement {
    const char* Name;
    Vec3 X;
    Vec3 Y;
    Vec3 Shift;
    double Scale;

    /// The local axis's direction.
    [[nodiscard]] Vec3 Z() const { return Cross(X, Y); }
    /// The point at local coordinates (x, y, z).
    [[nodiscard]] Point3 At(const double x, const double y, const double z) const
    {
        return Point3{} + Shift + Scale * (x * X + y * Y + z * Z());
    }
    /// A local direction.
    [[nodiscard]] Vec3 Along(const double x, const double y, const double z) const
    {
        return x * X + y * Y + z * Z();
    }
};

const std::array<Placement, 4> Placements{{
    {"origin", {1.0, 0.0, 0.0}, {0.0, 1.0, 0.0}, {}, 1.0},
    {"permuted", {0.0, 1.0, 0.0}, {0.0, 0.0, 1.0}, {}, 1.0},
    {"far", {0.0, 0.0, 1.0}, {1.0, 0.0, 0.0}, {480000.5, -300000.25, 210000.75}, 1.0},
    {"scaled 2^4", {1.0, 0.0, 0.0}, {0.0, 1.0, 0.0}, {-64.0, 32.0, 16.0}, 0x1p4},
}};

/// A configuration: its two surfaces and boxes, built in a placement, and
/// its points of contact in local coordinates.
struct Configuration {
    const char* Name;
    std::function<std::array<Surface, 2>(const Placement&)> Build;
    std::array<Box2, 2> Boxes;
    std::vector<std::array<double, 3>> Points;
};

/// A cylinder about the local z direction, bounded along it.
Surface CylinderZ(const Placement& p, const double x, const double y, const double r)
{
    return Surface{Cylinder{p.At(x, y, 0.0), p.Scale * r, p.X, p.Y, true}};
}

/// A torus of radii 3 and 1 about the local z axis, centred at (x, y, z).
Surface TorusAt(const Placement& p, const double x, const double y, const double z)
{
    return Surface{Torus{p.At(x, y, z), p.Scale * 3.0, p.Scale * 1.0, p.X, p.Y, true}};
}

/// The ellipsoid of semi-axes 4, 3 and 2 along the local axes, at (x, 0, 0).
Surface EllipsoidAt(const Placement& p, const double x)
{
    return Surface{
        Ellipsoid{p.At(x, 0.0, 0.0), p.Scale * 4.0, p.Scale * 3.0, p.Scale * 2.0, p.X, p.Y, true}};
}

const Box2 All = Box2::Everything();
const Box2 Bounded{Interval{0.0, 2.0 * pi}, Interval{-8.0, 8.0}};

/// The closed-form configurations.
std::vector<Configuration> Configurations()
{
    return {
        // The plane x = 4 against the torus's outer equator, radius 4.
        {"plane on the torus's outer equator",
         [](const Placement& p) {
             return std::array{Surface{Plane{p.At(4.0, 0.0, 0.0), p.Y, p.Z()}},
                               TorusAt(p, 0, 0, 0)};
         },
         {All, All},
         {{4.0, 0.0, 0.0}}},
        // A cylinder of radius 1/2 about (4.5, 0): its nearest point to the
        // torus's axis, (4, 0, 0), is the outer equator's.
        {"cylinder outside the torus",
         [](const Placement& p) {
             return std::array{CylinderZ(p, 4.5, 0.0, 0.5), TorusAt(p, 0, 0, 0)};
         },
         {Bounded, All},
         {{4.0, 0.0, 0.0}}},
        // A cylinder of radius 3/2 about (1/2, 0) in the hole: its farthest
        // point from the torus's axis, (2, 0, 0), is the inner equator's.
        {"cylinder in the torus's hole",
         [](const Placement& p) {
             return std::array{CylinderZ(p, 0.5, 0.0, 1.5), TorusAt(p, 0, 0, 0)};
         },
         {Bounded, All},
         {{2.0, 0.0, 0.0}}},
        // The cylinder of radius 4 round the ellipsoid touches the ends of
        // its long axis, the only points 4 from the z axis.
        {"cylinder round the ellipsoid's long axis",
         [](const Placement& p) {
             return std::array{CylinderZ(p, 0.0, 0.0, 4.0), EllipsoidAt(p, 0.0)};
         },
         {Bounded, All},
         {{4.0, 0.0, 0.0}, {-4.0, 0.0, 0.0}}},
        // Two equal ellipsoids 8 apart along their long axes touch at the
        // midpoint, (4, 0, 0), symmetric in the plane x = 4.
        {"ellipsoids end to end",
         [](const Placement& p) { return std::array{EllipsoidAt(p, 0.0), EllipsoidAt(p, 8.0)}; },
         {All, All},
         {{4.0, 0.0, 0.0}}},
        // Two equal tori 8 apart in their common plane: symmetric in x = 4,
        // where both reach their outer equators.
        {"tori side by side",
         [](const Placement& p) { return std::array{TorusAt(p, 0, 0, 0), TorusAt(p, 8, 0, 0)}; },
         {All, All},
         {{4.0, 0.0, 0.0}}},
        // The torus and the ellipsoid centred at (8, 0, 0): both reach
        // x = 4 only at (4, 0, 0), the torus from below, the ellipsoid above.
        {"torus beside the ellipsoid",
         [](const Placement& p) { return std::array{TorusAt(p, 0, 0, 0), EllipsoidAt(p, 8.0)}; },
         {All, All},
         {{4.0, 0.0, 0.0}}},
        // The sphere of radius 4 about the ellipsoid's centre touches the
        // ends of its long axis, the ellipsoid's only points 4 from it.
        {"sphere round the ellipsoid's long axis",
         [](const Placement& p) {
             return std::array{Surface{Sphere{p.At(0, 0, 0), p.Scale * 4.0, p.X, p.Y, true}},
                               EllipsoidAt(p, 0.0)};
         },
         {All, All},
         {{4.0, 0.0, 0.0}, {-4.0, 0.0, 0.0}}},
    };
}

/// The result is the configuration's points of contact: no branch, every
/// expected point found once on both surfaces at its parameters, each
/// bound within the pair tolerance.
void CheckContacts(const Stereon::SurfaceSurfaceIntersection& result, const Surface& a,
                   const Surface& b, const Placement& p,
                   const std::vector<std::array<double, 3>>& points, const double tolerance)
{
    REQUIRE(result.Branches.empty());
    REQUIRE(result.Overlaps.empty());
    REQUIRE(result.Points.size() == points.size());
    for (const auto& q : points) {
        const Point3 expected = p.At(q[0], q[1], q[2]);
        const auto found = std::ranges::find_if(result.Points, [&](const auto& point) {
            return Distance(point.Position, expected) <= point.Bound + 1e-9 * p.Scale;
        });
        REQUIRE(found != result.Points.end());
        CHECK(found->Bound <= tolerance);
        CHECK(Distance(Eval(a, found->OnA), found->Position) <= tolerance);
        CHECK(Distance(Eval(b, found->OnB), found->Position) <= tolerance);
    }
}

} // namespace

/// Closed forms: isolated contacts are proved points, in both orders.
TEST_CASE("an isolated contact off any common axis is a proved point",
          "[intersect][elementary][contact]")
{
    for (const Configuration& c : Configurations()) {
        for (const Placement& p : Placements) {
            CAPTURE(c.Name, p.Name);
            const auto [a, b] = c.Build(p);
            const double tolerance = 1e-5 * p.Scale;
            for (const bool swapped : {false, true}) {
                CAPTURE(swapped);
                const auto result = swapped
                                        ? Intersect(b, c.Boxes[1], a, c.Boxes[0], tolerance, ctx)
                                        : Intersect(a, c.Boxes[0], b, c.Boxes[1], tolerance, ctx);
                INFO(IntersectTest::ErrorText(result));
                REQUIRE(result.has_value());
                CheckContacts(*result, swapped ? b : a, swapped ? a : b, p, c.Points, tolerance);
            }
        }
    }
}

/// A gap within the resolution is a proved separation or a contact
/// declared within it; a gap past it a proved separation; an overlap a
/// small loop, which the trace follows since no point within the
/// resolution holds it.
TEST_CASE("a near contact is declared within the tolerance, a near overlap traced",
          "[intersect][elementary][contact]")
{
    const Placement& p = Placements[0];
    const Surface torus = TorusAt(p, 0, 0, 0);
    // 5e-6 clear of the outer equator, under the tolerance 1e-5.
    const Surface near{Plane{p.At(4.0 + 5e-6, 0.0, 0.0), p.Y, p.Z()}};
    // The trace may prove the gap, or declare the contact within it.
    const auto touch = Intersect(near, All, torus, All, 1e-5, ctx);
    INFO(IntersectTest::ErrorText(touch));
    REQUIRE(touch.has_value());
    REQUIRE(touch->Branches.empty());
    REQUIRE(touch->Points.size() <= 1);
    for (const auto& point : touch->Points) {
        CHECK(point.Bound <= 1e-5);
        CHECK(Distance(point.Position, p.At(4.0, 0.0, 0.0)) <= 1e-5);
    }
    // 1e-3 clear: apart.
    const Surface clear{Plane{p.At(4.001, 0.0, 0.0), p.Y, p.Z()}};
    const auto apart = Intersect(clear, All, torus, All, 1e-5, ctx);
    INFO(IntersectTest::ErrorText(apart));
    REQUIRE(apart.has_value());
    REQUIRE(apart->IsEmpty());
    // 1e-4 inside: the plane cuts a loop of about sqrt(2e-4) across round
    // (4, 0, 0), on both surfaces, no point.
    const Surface cut{Plane{p.At(4.0 - 1e-4, 0.0, 0.0), p.Y, p.Z()}};
    const auto loop = Intersect(cut, All, torus, All, 1e-5, ctx);
    INFO(IntersectTest::ErrorText(loop));
    REQUIRE(loop.has_value());
    REQUIRE(loop->Points.empty());
    REQUIRE(IntersectTest::ConnectivityOf(*loop).Curves == 1);
    for (const Stereon::IntersectionBranch& branch : loop->Branches) {
        REQUIRE(branch.IsCertified());
        REQUIRE(Distance(Eval(branch.Curve3d, branch.Range.GetLower()), p.At(4.0, 0.0, 0.0)) <=
                0.05);
    }
}

/// Closed forms: a node within the tolerance joins the traced branches. The
/// plane x = 2 against the torus of radii 3 and 1 is Bernoulli's
/// lemniscate, (sqrt(4 + y^2) - 3)^2 + z^2 = 1, through (2, 0, 0) twice and
/// out to (2, +-sqrt(12), 0); the cylinder of radius 3 round the ellipsoid
/// of semi-axes 4, 3 and 2 meets it where x^2 / 16 + (9 - x^2) / 9 +
/// z^2 / 4 = 1, z^2 = 7 x^2 / 36, two ellipses crossing at (0, +-3, 0).
TEST_CASE("a node within the tolerance joins the traced branches",
          "[intersect][elementary][contact]")
{
    struct Node {
        const char* Name;
        std::function<std::array<Surface, 2>(const Placement&)> Build;
        std::array<Box2, 2> Boxes;
        std::size_t Curves;
        std::vector<std::array<double, 3>> Witnesses;
    };
    const double w = std::sqrt(12.0);
    const std::vector<Node> nodes{
        {"lemniscate",
         [](const Placement& p) {
             return std::array{Surface{Plane{p.At(2.0, 0.0, 0.0), p.Y, p.Z()}},
                               TorusAt(p, 0, 0, 0)};
         },
         {All, All},
         1,
         {{2.0, 0.0, 0.0}, {2.0, w, 0.0}, {2.0, -w, 0.0}}},
        {"cylinder round the ellipsoid's middle axis",
         [](const Placement& p) {
             return std::array{CylinderZ(p, 0.0, 0.0, 3.0), EllipsoidAt(p, 0.0)};
         },
         {Bounded, All},
         1,
         {{0.0, 3.0, 0.0}, {0.0, -3.0, 0.0}, {3.0, 0.0, std::sqrt(7.0) / 2.0}}},
    };
    for (const Node& n : nodes) {
        for (const Placement& p : Placements) {
            CAPTURE(n.Name, p.Name);
            const auto [a, b] = n.Build(p);
            const double tolerance = 1e-5 * p.Scale;
            for (const bool swapped : {false, true}) {
                CAPTURE(swapped);
                const auto result = swapped
                                        ? Intersect(b, n.Boxes[1], a, n.Boxes[0], tolerance, ctx)
                                        : Intersect(a, n.Boxes[0], b, n.Boxes[1], tolerance, ctx);
                INFO(IntersectTest::ErrorText(result));
                REQUIRE(result.has_value());
                REQUIRE(result->Points.empty());
                REQUIRE(IntersectTest::ConnectivityOf(*result, 2.0 * tolerance).Curves == n.Curves);
                for (const Stereon::IntersectionBranch& branch : result->Branches) {
                    REQUIRE(branch.IsCertified());
                }
                for (const auto& q : n.Witnesses) {
                    const Point3 x = p.At(q[0], q[1], q[2]);
                    double nearest = std::numeric_limits<double>::infinity();
                    for (const Stereon::IntersectionBranch& branch : result->Branches) {
                        for (const double t : IntersectTest::SamplesOf(branch.Range, 2000)) {
                            nearest = std::min(nearest, Distance(Eval(branch.Curve3d, t), x));
                        }
                    }
                    CHECK(nearest <= 1e-2 * p.Scale);
                }
            }
        }
    }
}
