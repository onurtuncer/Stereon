// SPDX-FileCopyrightText: 2026 Onur Tuncer and Stereon contributors
// SPDX-License-Identifier: MPL-2.0
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

// Everyday touching shapes, native and as rational B-splines: the limit that
// docs/planning/v0.2-supported-domain.md declares in section 7. Every pair
// here touches, along a line or circle or at one point, so an empty result is
// wrong. The native pairs must answer. Their B-spline forms may be refused
// with IntersectionFailed, and where they answer, the answer must be the
// contact: one tangential branch of the closed form's length on the closed
// form's curve, or one point on it.

#include <catch2/catch_test_macros.hpp>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <functional>
#include <numbers>
#include <string>
#include <vector>

import Stereon.Intersect;

#include "Checks.hpp"

using Stereon::Box2;
using Stereon::BSplineSurface;
using Stereon::ContactType;
using Stereon::Context;
using Stereon::Cylinder;
using Stereon::ErrorCode;
using Stereon::Interval;
using Stereon::Plane;
using Stereon::Point3;
using Stereon::Sphere;
using Stereon::Surface;
using Stereon::SurfaceSurfaceIntersection;
using Stereon::Torus;
using Stereon::Vec3;

namespace {

const Context ctx = Context::Default();
constexpr double tolerance = 1e-4;
constexpr double Pi = std::numbers::pi;
constexpr double Degree = Pi / 180.0;
const Vec3 ex{1.0, 0.0, 0.0};
const Vec3 ey{0.0, 1.0, 0.0};
const Vec3 ez{0.0, 0.0, 1.0};

/// A surface and the box of its parameters that is asked for.
struct Side {
    Surface Of;
    Box2 Domain;
};

/// A pole of a profile in the half plane: distance from the axis, height, weight.
using ProfilePole = std::array<double, 3>;

/// A profile turned once about the axis through `centre` along z: the
/// nine-pole quadratic circle, its seam at the angle `seam`.
Side Turned(const std::vector<ProfilePole>& profile, const std::vector<double>& knots,
            const int degree, const double seam, const Point3& centre)
{
    std::vector<Point3> poles;
    std::vector<double> weights;
    for (int i = 0; i < 9; ++i) {
        const double angle = seam + (i % 8) * Pi / 4.0;
        const double reach = i % 2 == 0 ? 1.0 : std::numbers::sqrt2;
        const double weight = i % 2 == 0 ? 1.0 : std::numbers::sqrt2 / 2.0;
        for (const auto& [radius, height, w] : profile) {
            poles.push_back({centre.X + radius * reach * std::cos(angle),
                             centre.Y + radius * reach * std::sin(angle), centre.Z + height});
            weights.push_back(w * weight);
        }
    }
    const auto made = Stereon::MakeBSplineSurface(
        2, degree, {0.0, 0.0, 0.0, 0.25, 0.25, 0.5, 0.5, 0.75, 0.75, 1.0, 1.0, 1.0}, knots, poles,
        weights);
    REQUIRE(made.has_value());
    return {Surface{*made}, Box2::Everything()};
}

/// A cylinder of height 2 as a B-spline.
Side SplineCylinder(const double radius, const double seam, const Point3& centre)
{
    return Turned({{radius, -1.0, 1.0}, {radius, 1.0, 1.0}}, {0.0, 0.0, 1.0, 1.0}, 1, seam, centre);
}

/// A whole sphere as a B-spline.
Side SplineSphere(const double radius, const double seam, const Point3& centre)
{
    const double w = std::numbers::sqrt2 / 2.0;
    return Turned({{0.0, -radius, 1.0},
                   {radius, -radius, w},
                   {radius, 0.0, 1.0},
                   {radius, radius, w},
                   {0.0, radius, 1.0}},
                  {0.0, 0.0, 0.0, 0.5, 0.5, 1.0, 1.0, 1.0}, 2, seam, centre);
}

/// A whole torus about the origin as a B-spline.
Side SplineTorus(const double major, const double minor)
{
    const double w = std::numbers::sqrt2 / 2.0;
    const double out = major + minor;
    const double in = major - minor;
    return Turned({{out, 0.0, 1.0},
                   {out, minor, w},
                   {major, minor, 1.0},
                   {in, minor, w},
                   {in, 0.0, 1.0},
                   {in, -minor, w},
                   {major, -minor, 1.0},
                   {out, -minor, w},
                   {out, 0.0, 1.0}},
                  {0.0, 0.0, 0.0, 0.25, 0.25, 0.5, 0.5, 0.75, 0.75, 1.0, 1.0, 1.0}, 2, 0.0,
                  Point3{});
}

/// A flat square patch of half width `half` about `centre`, as a B-spline.
Side SplinePatch(const Point3& centre, const Vec3& u, const Vec3& v, const double half)
{
    std::vector<Point3> poles;
    for (const double s : {-half, half}) {
        for (const double t : {-half, half}) {
            poles.push_back(centre + (s * u + t * v));
        }
    }
    const auto made =
        Stereon::MakeBSplineSurface(1, 1, {0.0, 0.0, 1.0, 1.0}, {0.0, 0.0, 1.0, 1.0}, poles, {});
    REQUIRE(made.has_value());
    return {Surface{*made}, Box2::Everything()};
}

/// A native cylinder of height 2.
Side NativeCylinder(const double radius, const Point3& centre)
{
    return {Surface{Cylinder{centre, radius, ex, ey}},
            Box2{Interval{0.0, 2.0 * Pi}, Interval{-1.0, 1.0}}};
}

/// A whole native sphere.
Side NativeSphere(const double radius, const Point3& centre)
{
    return {Surface{Sphere{centre, radius, ex, ey}}, Box2::Everything()};
}

/// A whole native torus about the origin.
Side NativeTorus(const double major, const double minor)
{
    return {Surface{Torus{Point3{}, major, minor, ex, ey}}, Box2::Everything()};
}

/// A native plane over a square of half width `half`.
Side NativePatch(const Point3& centre, const Vec3& u, const Vec3& v, const double half)
{
    return {Surface{Plane{centre, u, v}}, Box2{Interval{-half, half}, Interval{-half, half}}};
}

/// The contact in closed form: its length, zero for a point, and how far a
/// point is from it.
struct Contact {
    double Length;
    std::function<double(const Point3&)> Off;
};

/// The line of length 2 through `at` along z.
Contact LineAt(const Point3& at)
{
    return {2.0, [at](const Point3& p) { return std::hypot(p.X - at.X, p.Y - at.Y); }};
}
/// The circle about the z axis.
Contact CircleOf(const double radius, const double height)
{
    return {2.0 * Pi * radius, [=](const Point3& p) {
                return std::hypot(std::hypot(p.X, p.Y) - radius, p.Z - height);
            }};
}
/// The one point `at`.
Contact PointAt(const Point3& at)
{
    return {0.0, [at](const Point3& p) { return Length(p - at); }};
}

/// Holds an answer to the contact.
void CheckContact(const SurfaceSurfaceIntersection& r, const Contact& contact)
{
    CHECK(r.Overlaps.empty());
    if (contact.Length == 0.0) {
        CHECK(r.Branches.empty());
        REQUIRE(r.Points.size() == 1);
        CHECK(contact.Off(r.Points.front().Position) <= tolerance);
        return;
    }
    CHECK(r.Points.empty());
    REQUIRE(r.Branches.size() == 1);
    const Stereon::IntersectionBranch& branch = r.Branches.front();
    CHECK(branch.Contact == ContactType::Tangential);
    CHECK(branch.IsCertified());
    double length = 0.0;
    double off = 0.0;
    Point3 last = Eval(branch.Curve3d, branch.Range.GetLower());
    for (const double t : IntersectTest::SamplesOf(branch.Range, 512)) {
        const Point3 p = Eval(branch.Curve3d, t);
        length += Length(p - last);
        off = std::max(off, contact.Off(p));
        last = p;
    }
    CHECK(off <= tolerance);
    CHECK(std::abs(length - contact.Length) <= 1e-3 * contact.Length);
}

/// Both orders (MR-02). A refusal is allowed only where `mayRefuse`, and only
/// as IntersectionFailed; returns how many of the two orders answered.
int Check(const Side& a, const Side& b, const Contact& contact, const bool mayRefuse)
{
    int answered = 0;
    for (const bool swapped : {false, true}) {
        INFO((swapped ? "swapped" : "in order"));
        const Side& s = swapped ? b : a;
        const Side& t = swapped ? a : b;
        const auto r = Intersect(s.Of, s.Domain, t.Of, t.Domain, tolerance, ctx);
        INFO(IntersectTest::ErrorText(r));
        if (r) {
            CheckContact(*r, contact);
            ++answered;
        } else {
            CHECK(mayRefuse);
            CHECK(r.error().GetCode() == ErrorCode::IntersectionFailed);
        }
    }
    return answered;
}

} // namespace

/// The native forms answer: an elementary pair has its contact in closed form.
TEST_CASE("everyday native shapes that touch answer with their contact",
          "[intersect][touching-shapes]")
{
    const Point3 o{};
    const Side wall = NativePatch({1.0, 0.0, 0.0}, ey, ez, 2.0);
    CHECK(Check(NativeCylinder(1.0, o), wall, LineAt({1.0, 0.0, 0.0}), false) == 2);
    CHECK(Check(NativeCylinder(1.0, o), NativeCylinder(1.0, {2.0, 0.0, 0.0}),
                LineAt({1.0, 0.0, 0.0}), false) == 2);
    CHECK(Check(NativeCylinder(1.0, {1.0, 0.0, 0.0}), NativeCylinder(2.0, o),
                LineAt({2.0, 0.0, 0.0}), false) == 2);
    CHECK(Check(NativeSphere(1.0, o), NativeCylinder(1.0, o), CircleOf(1.0, 0.0), false) == 2);
    CHECK(Check(NativeTorus(2.0, 0.5), NativePatch({0.0, 0.0, 0.5}, ex, ey, 4.0),
                CircleOf(2.0, 0.5), false) == 2);
    CHECK(Check(NativeSphere(2.5, o), NativeTorus(2.0, 0.5), CircleOf(2.5, 0.0), false) == 2);
    CHECK(Check(NativeSphere(1.0, o), NativeSphere(1.0, {2.0, 0.0, 0.0}), PointAt({1.0, 0.0, 0.0}),
                false) == 2);
    CHECK(Check(NativeSphere(1.0, o), wall, PointAt({1.0, 0.0, 0.0}), false) == 2);
}

/// The B-spline forms of the same pairs, the contact on a seam and off it:
/// most are refused in v0.2. None may come back empty, which would say the
/// surfaces are apart, and none may be wrong. A refusal that turns into the
/// right answer passes.
TEST_CASE("everyday NURBS shapes that touch are refused or answered, never reported apart",
          "[intersect][generic][tangent][touch][touching-shapes]")
{
    const Point3 o{};
    const Side wall = SplinePatch({1.0, 0.0, 0.0}, ey, ez, 2.0);
    const Contact line = LineAt({1.0, 0.0, 0.0});
    const Contact point = PointAt({1.0, 0.0, 0.0});
    const double off = 30.0 * Degree;
    SECTION("a cylinder on a plane answers")
    {
        CHECK(Check(SplineCylinder(1.0, 0.0, o), wall, line, false) == 2);
        CHECK(Check(SplineCylinder(1.0, off, o), wall, line, false) == 2);
    }
    SECTION("two cylinders side by side")
    {
        Check(SplineCylinder(1.0, 0.0, o), SplineCylinder(1.0, Pi, {2.0, 0.0, 0.0}), line, true);
        Check(SplineCylinder(1.0, off, o), SplineCylinder(1.0, 140.0 * Degree, {2.0, 0.0, 0.0}),
              line, true);
    }
    SECTION("a cylinder inside a cylinder")
    {
        const Contact inner = LineAt({2.0, 0.0, 0.0});
        Check(SplineCylinder(1.0, 0.0, {1.0, 0.0, 0.0}), SplineCylinder(2.0, 0.0, o), inner, true);
        Check(SplineCylinder(1.0, off, {1.0, 0.0, 0.0}), SplineCylinder(2.0, 50.0 * Degree, o),
              inner, true);
    }
    SECTION("a ball in a cylinder")
    {
        const Contact circle = CircleOf(1.0, 0.0);
        Check(SplineSphere(1.0, 0.0, o), SplineCylinder(1.0, 0.0, o), circle, true);
        Check(SplineSphere(1.0, 0.0, o), SplineCylinder(1.0, off, o), circle, true);
    }
    SECTION("a torus under a plane, and around a ball")
    {
        Check(SplineTorus(2.0, 0.5), SplinePatch({0.0, 0.0, 0.5}, ex, ey, 4.0), CircleOf(2.0, 0.5),
              true);
        Check(SplineSphere(2.5, 0.0, o), SplineTorus(2.0, 0.5), CircleOf(2.5, 0.0), true);
    }
    SECTION("two balls")
    {
        Check(SplineSphere(1.0, 0.0, o), SplineSphere(1.0, Pi, {2.0, 0.0, 0.0}), point, true);
        Check(SplineSphere(1.0, off, o), SplineSphere(1.0, 140.0 * Degree, {2.0, 0.0, 0.0}), point,
              true);
    }
    SECTION("a ball on a plane")
    {
        Check(SplineSphere(1.0, 0.0, o), wall, point, true);
        Check(SplineSphere(1.0, off, o), wall, point, true);
    }
}
