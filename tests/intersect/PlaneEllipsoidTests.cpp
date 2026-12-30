// SPDX-FileCopyrightText: 2026 Onur Tuncer and Stereon contributors
// SPDX-License-Identifier: MPL-2.0
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

// A plane against an ellipsoid (ADR-0048 §3.3). The configuration is
// decided exactly on the input doubles: a plane 2^-40 beyond a vertex is
// apart, one at it touches, one 2^-40 inside cuts a section. A section is
// an exact ellipse with its exact pcurve on the plane and a fitted pcurve
// on the ellipsoid, certified within the resolution and cut at the chart's
// seam; a plane through a pole of the chart fails closed. With equal
// semi-axes the sections lie on the sphere.

#include "RapidCheck.hpp"

#include <catch2/catch_test_macros.hpp>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <numbers>
#include <string>
#include <vector>

import Stereon.Intersect;

#include "Checks.hpp"

using IntersectTest::ctx;
using Stereon::Box2;
using Stereon::ContactType;
using Stereon::Ellipse;
using Stereon::Ellipsoid;
using Stereon::ErrorCode;
using Stereon::IntersectionBranch;
using Stereon::Interval;
using Stereon::Plane;
using Stereon::Point2;
using Stereon::Point3;
using Stereon::SideTransition;
using Stereon::Sphere;
using Stereon::Surface;
using Stereon::SurfaceSurfaceIntersection;
using Stereon::Vec3;

namespace {

constexpr double pi = std::numbers::pi;
const Vec3 X{1.0, 0.0, 0.0};
const Vec3 Y{0.0, 1.0, 0.0};
const Vec3 Z{0.0, 0.0, 1.0};

/// The ellipsoid about the origin with semi-axes 3, 2 and 1 along x, y, z.
const Ellipsoid stretched{Point3{}, 3.0, 2.0, 1.0, X, Y};

Surface Horizontal(const double z)
{
    return Surface{Plane{Point3{0.0, 0.0, z}, X, Y}};
}

/// (x / A)² + (y / B)² + (z / C)² - 1 in the ellipsoid's frame.
double Level(const Ellipsoid& e, const Point3& p)
{
    const Vec3 w = p - e.Center;
    const double x = Dot(w, e.XAxis) / e.A;
    const double y = Dot(w, e.YAxis) / e.B;
    const double z = Dot(w, Axis(e)) / e.C;
    return x * x + y * y + z * z - 1.0;
}

/// Every branch certified, crossing, its 3D curve an ellipse, and its
/// curve and pcurves agreeing with both surfaces along it; its points on
/// the plane and on the ellipsoid's implicit equation. Returns the total
/// angle the branches cover.
double RequireSections(const SurfaceSurfaceIntersection& result, const Surface& a, const Surface& b,
                       const Ellipsoid& e, const Plane& plane)
{
    double covered = 0.0;
    for (const IntersectionBranch& branch : result.Branches) {
        REQUIRE(branch.IsCertified());
        REQUIRE(branch.Bound <= ctx.GetResolution());
        REQUIRE(branch.Contact == ContactType::Crossing);
        REQUIRE(branch.Transition == SideTransition::OppositeSide);
        REQUIRE(branch.Curve3d.Target<Ellipse>() != nullptr);
        REQUIRE(IntersectTest::PcurveDeviation(branch, a, b) <= ctx.GetResolution());
        const Vec3 n = Normalized(Cross(plane.XAxis, plane.YAxis));
        for (const double t : IntersectTest::SamplesOf(branch.Range, 32)) {
            const Point3 p = Eval(branch.Curve3d, t);
            REQUIRE(std::abs(Dot(p - plane.Origin, n)) <= 1e-12 * (1.0 + Length(p - Point3{})));
            REQUIRE(std::abs(Level(e, p)) <= 1e-12);
        }
        covered += branch.Range.GetUpper() - branch.Range.GetLower();
    }
    return covered;
}

} // namespace

TEST_CASE("a horizontal plane cuts an ellipsoid in a scaled copy of its equator",
          "[intersect][ellipsoid][plane-ellipsoid]")
{
    // At height z the section is the ellipse of semi-axes 3 k and 2 k,
    // k = sqrt(1 - z²), about (0, 0, z). It goes round the axis, so it
    // crosses the chart's seam once: one branch, the whole turn.
    for (const double z : {0.0, 0.5, -0.75}) {
        INFO("z = " << z);
        const Surface plane = Horizontal(z);
        const auto result = Intersect(plane, Surface{stretched}, ctx);
        INFO(IntersectTest::ErrorText(result));
        REQUIRE(result.has_value());
        REQUIRE(result->Points.empty());
        REQUIRE(result->Branches.size() == 1);
        const double covered =
            RequireSections(*result, plane, Surface{stretched}, stretched, *plane.Target<Plane>());
        REQUIRE(std::abs(covered - 2.0 * pi) <= 1e-12);
        const Ellipse& section = *result->Branches.front().Curve3d.Target<Ellipse>();
        const double k = std::sqrt(1.0 - z * z);
        REQUIRE(std::abs(section.MajorRadius - 3.0 * k) <= 1e-14);
        REQUIRE(std::abs(section.MinorRadius - 2.0 * k) <= 1e-14);
        REQUIRE(Distance(section.Center, Point3{0.0, 0.0, z}) <= 1e-14);
        // The pcurve on the ellipsoid keeps the latitude asin(z).
        const IntersectionBranch& branch = result->Branches.front();
        if (z == 0.0) {
            REQUIRE(branch.OnB.Target<Stereon::Line2d>() != nullptr);
        }
        for (const double t : IntersectTest::SamplesOf(branch.Range, 16)) {
            const Point2 uv = Eval(branch.OnB, t);
            REQUIRE(std::abs(uv.Y - std::asin(z)) <= 1e-9);
            REQUIRE(uv.X >= 0.0);
            REQUIRE(uv.X <= 2.0 * pi);
        }
    }
}

TEST_CASE("a plane is apart from, touches or cuts an ellipsoid, decided exactly",
          "[intersect][ellipsoid][plane-ellipsoid]")
{
    const double gap = 0x1p-40;
    // Over the pole (0, 0, 1).
    const auto apart = Intersect(Horizontal(1.0 + gap), Surface{stretched}, ctx);
    REQUIRE(apart.has_value());
    REQUIRE(apart->IsEmpty());
    const auto touch = Intersect(Horizontal(1.0), Surface{stretched}, ctx);
    INFO(IntersectTest::ErrorText(touch));
    REQUIRE(touch.has_value());
    REQUIRE(touch->Branches.empty());
    REQUIRE(touch->Points.size() == 1);
    REQUIRE(Distance(touch->Points.front().Position, Point3{0.0, 0.0, 1.0}) <= 1e-15);
    REQUIRE(std::abs(touch->Points.front().OnB.Y - pi / 2.0) <= 1e-15);
    const auto inside = Intersect(Horizontal(1.0 - gap), Surface{stretched}, ctx);
    INFO(IntersectTest::ErrorText(inside));
    REQUIRE(inside.has_value());
    REQUIRE(inside->Branches.size() == 1);
    const Surface near = Horizontal(1.0 - gap);
    RequireSections(*inside, near, Surface{stretched}, stretched, *near.Target<Plane>());

    // Beside the end of the longest semi-axis, the plane x = 3.
    const auto beside = [](const double x) { return Surface{Plane{Point3{x, 0.0, 0.0}, Y, Z}}; };
    REQUIRE(Intersect(beside(3.0 + gap), Surface{stretched}, ctx)->IsEmpty());
    const auto vertex = Intersect(beside(3.0), Surface{stretched}, ctx);
    REQUIRE(vertex.has_value());
    REQUIRE(vertex->Points.size() == 1);
    REQUIRE(Distance(vertex->Points.front().Position, Point3{3.0, 0.0, 0.0}) <= 1e-15);
}

TEST_CASE("an oblique plane through an ellipsoid is cut at the chart's seam",
          "[intersect][ellipsoid][plane-ellipsoid]")
{
    // The plane x + y + 2 z = 1/2, tilted across every axis. Its section
    // misses both poles; it crosses the seam, the half-plane y = 0, x > 0,
    // wherever it does, and the branches between cover the whole turn.
    const Plane tilted = IntersectTest::PlaneWithNormal(Point3{0.5, 0.0, 0.0}, Vec3{1.0, 1.0, 2.0});
    const auto result = Intersect(Surface{tilted}, Surface{stretched}, ctx);
    INFO(IntersectTest::ErrorText(result));
    REQUIRE(result.has_value());
    REQUIRE_FALSE(result->Branches.empty());
    for (const auto& branch : result->Branches) {
        CHECK(branch.OnB.Target<Stereon::BSplineCurve2d>() != nullptr);
    }
    const double covered =
        RequireSections(*result, Surface{tilted}, Surface{stretched}, stretched, tilted);
    REQUIRE(std::abs(covered - 2.0 * pi) <= 1e-12);

    // The other way round: the same branches, the pcurves exchanged.
    const auto swapped = Intersect(Surface{stretched}, Surface{tilted}, ctx);
    REQUIRE(swapped.has_value());
    REQUIRE(swapped->Branches.size() == result->Branches.size());
    for (std::size_t i = 0; i < result->Branches.size(); ++i) {
        const IntersectionBranch& p = result->Branches[i];
        const IntersectionBranch& q = swapped->Branches[i];
        for (const double t : IntersectTest::SamplesOf(p.Range, 8)) {
            REQUIRE(Distance(Eval(p.OnA, t), Eval(q.OnB, t)) <= 1e-15);
            REQUIRE(Distance(Eval(p.OnB, t), Eval(q.OnA, t)) <= 1e-15);
        }
    }
}

TEST_CASE("a plane through a pole of the ellipsoid's chart fails closed",
          "[intersect][ellipsoid][plane-ellipsoid]")
{
    // The plane x = y holds the axis, so both poles: there the section's
    // longitude has no value, and no pcurve in the chart can follow it.
    const Plane through = IntersectTest::PlaneWithNormal(Point3{}, Vec3{1.0, -1.0, 0.0});
    const auto result = Intersect(Surface{through}, Surface{stretched}, ctx);
    REQUIRE_FALSE(result.has_value());
    REQUIRE(result.error().GetCode() == ErrorCode::IntersectionFailed);
}

TEST_CASE("a plane within rounding of a pole fails closed as one through it",
          "[intersect][ellipsoid][plane-ellipsoid][regression]")
{
    // CI's counterexample of 2026-11-07 (gcc16-release, gcc16-asan and
    // macOS): the plane was made through the south pole of the sphere of
    // radius 3/2 about (-2, -2, -2), but its frame, normalised from
    // (-1, 4, 2) / 8, is rounded, so it misses the pole by a unit in the
    // last place. The exact pole test on the rounded plane then says no,
    // and the section's pcurve cannot be fitted within the budget so near
    // the pole. That failed with CertificationFailed, which the oracle did
    // not expect; it is IntersectionFailed, as for a plane exactly through
    // a pole.
    const Point3 center{-2.0, -2.0, -2.0};
    const Plane plane = IntersectTest::PlaneWithNormal(center + Vec3{0.25, -0.375, -0.625},
                                                       Vec3{-0.125, 0.5, 0.25});
    const auto result =
        Intersect(Surface{plane}, Surface{Ellipsoid{center, 1.5, 1.5, 1.5, X, Y}}, ctx);
    REQUIRE_FALSE(result.has_value());
    REQUIRE(result.error().GetCode() == ErrorCode::IntersectionFailed);
}

TEST_CASE("a bounded plane box keeps the section's stretches inside it",
          "[intersect][ellipsoid][plane-ellipsoid]")
{
    // The equator, x² / 9 + y² / 4 = 1, against the plane's box [0, 4] x
    // [-4, 4]: the half with x >= 0, from (0, -2) round to (0, 2).
    const Surface plane = Horizontal(0.0);
    const Box2 half{Interval{0.0, 4.0}, Interval{-4.0, 4.0}};
    const auto result = Intersect(plane, half, Surface{stretched}, Domain(Surface{stretched}), ctx);
    INFO(IntersectTest::ErrorText(result));
    REQUIRE(result.has_value());
    REQUIRE_FALSE(result->Branches.empty());
    double covered = 0.0;
    for (const IntersectionBranch& branch : result->Branches) {
        REQUIRE(branch.IsCertified());
        for (const double t : IntersectTest::SamplesOf(branch.Range, 16)) {
            REQUIRE(Eval(branch.OnA, t).X >= -1e-12);
        }
        covered += branch.Range.GetUpper() - branch.Range.GetLower();
    }
    REQUIRE(std::abs(covered - pi) <= 1e-9);
}

/// The PR-238 plane rounded off the pole: the ellipsoid still refuses, while the
/// sphere answers the coaxial circle through its tilted chart's pole (question 5).
TEST_CASE("a plane made through a pole and rounded off it fails closed on the ellipsoid, answers "
          "on the sphere",
          "[intersect][ellipsoid][plane-ellipsoid]")
{
    // The property below found it (CI seed 1794158452, shrunk): this plane
    // passes through the south pole (-2, -2, -2.5) exactly, but its frame
    // is normalised, so the rounded plane misses the pole by a unit in the
    // last place and the exact pole test cannot see it. A seam crossing then
    // lands on the pole to rounding, where the longitude's rate is 0 / 0,
    // and the interpolation's InvalidInput escaped. The ellipsoid fails
    // closed (a plane within rounding of an ellipsoid's pole). On the
    // sphere the section is a coaxial circle through a pole of its tilted
    // chart, answered by the owner's decision of 2026-12-06 (question 5):
    // cut at the pole and certified on both surfaces.
    const Point3 center{-2.0, -2.0, -2.0};
    const double r = 0.5;
    const Plane plane = IntersectTest::PlaneWithNormal(
        center + Vec3{-1.0 / 16.0, -0.5, -9.0 / 16.0}, Vec3{-15.0 / 8.0, 0.25, -0.125});
    const auto onEllipsoid =
        Intersect(Surface{plane}, Surface{Ellipsoid{center, r, r, r, X, Y}}, ctx);
    INFO(IntersectTest::ErrorText(onEllipsoid));
    REQUIRE_FALSE(onEllipsoid.has_value());
    CHECK(onEllipsoid.error().GetCode() == ErrorCode::IntersectionFailed);
    const Surface sphere{Sphere{center, r, X, Y}};
    const auto onSphere = Intersect(Surface{plane}, sphere, ctx);
    INFO(IntersectTest::ErrorText(onSphere));
    REQUIRE(onSphere.has_value());
    REQUIRE(onSphere->Points.empty());
    REQUIRE(onSphere->Overlaps.empty());
    REQUIRE_FALSE(onSphere->Branches.empty());
    const Point3 pole = center - r * Cross(X, Y);
    const Vec3 n = Cross(plane.XAxis, plane.YAxis);
    double covered = 0.0;
    double nearestPole = std::numeric_limits<double>::infinity();
    for (const IntersectionBranch& branch : onSphere->Branches) {
        REQUIRE(branch.IsCertified());
        REQUIRE(branch.Bound <= ctx.GetResolution());
        REQUIRE(IntersectTest::PcurveDeviation(branch, Surface{plane}, sphere, 512) <=
                ctx.GetResolution());
        for (const double t : IntersectTest::SamplesOf(branch.Range, 16)) {
            const Point3 p = Eval(branch.Curve3d, t);
            REQUIRE(std::abs(Distance(p, center) - r) <= ctx.GetResolution());
            REQUIRE(std::abs(Dot(p - plane.Origin, n)) / Length(n) <= ctx.GetResolution());
        }
        for (const double t : {branch.Range.GetLower(), branch.Range.GetUpper()}) {
            nearestPole = std::min(nearestPole, Distance(Eval(branch.Curve3d, t), pole));
        }
        covered += branch.Range.GetUpper() - branch.Range.GetLower();
    }
    // One whole circle, cut at the pole it passes.
    CHECK(std::abs(covered - 2.0 * pi) <= 1e-9);
    CHECK(nearestPole <= ctx.GetResolution());
}

/// Windows debug CI seed 1797433043 (issue #424): the unnormalised plane
/// passes through the south pole, but its stored frame is rounded. The
/// sphere answers: the section is a circle through a pole of its chart,
/// cut there and certified on both surfaces (question 5, #461), as for the
/// PR-238 plane above. Before #461 it refused on Windows while the
/// equal-axis ellipsoid answered. The ellipsoid may still refuse.
TEST_CASE("a pole-adjacent plane answers on the sphere; the equal-axis ellipsoid may refuse",
          "[intersect][ellipsoid][plane-ellipsoid][regression]")
{
    const Point3 center{0.125, -0.25, -2.0};
    const double r = 0.75;
    const Vec3 offset{-0.8125, -0.8125, -0.75};
    const Vec3 normal{0.5, -0.5, -0.375};
    const Plane plane = IntersectTest::PlaneWithNormal(center + offset, normal);
    const Surface flat{plane};
    const Surface ellipsoid{Ellipsoid{center, r, r, r, X, Y}};
    const Surface sphere{Sphere{center, r, X, Y}};
    const Vec3 n = Cross(plane.XAxis, plane.YAxis);
    // The circle's radius from the plane's distance to the centre, not from
    // any traced branch.
    const double offCentre = std::abs(Dot(center - plane.Origin, n)) / Length(n);
    const double circle = std::sqrt(r * r - offCentre * offCentre);
    const Point3 pole = center - r * Cross(X, Y);
    for (const bool onSphere : {false, true}) {
        const Surface& s = onSphere ? sphere : ellipsoid;
        INFO((onSphere ? "sphere" : "ellipsoid"));
        const auto result = Intersect(flat, s, ctx);
        INFO(IntersectTest::ErrorText(result));
        if (!result) {
            REQUIRE_FALSE(onSphere);
            REQUIRE(result.error().GetCode() == ErrorCode::IntersectionFailed);
            continue;
        }
        REQUIRE(result->Points.empty());
        REQUIRE(result->Overlaps.empty());
        REQUIRE_FALSE(result->Branches.empty());
        double length = 0.0;
        double nearestPole = std::numeric_limits<double>::infinity();
        for (const auto& branch : result->Branches) {
            REQUIRE(branch.IsCertified());
            REQUIRE(branch.Bound <= ctx.GetResolution());
            REQUIRE(IntersectTest::PcurveDeviation(branch, flat, s, 512) <= ctx.GetResolution());
            Point3 previous = Eval(branch.Curve3d, branch.Range.GetLower());
            for (const double t : IntersectTest::SamplesOf(branch.Range, 256)) {
                const Point3 p = Eval(branch.Curve3d, t);
                REQUIRE(std::abs(Distance(p, center) - r) <= ctx.GetResolution());
                REQUIRE(std::abs(Dot(p - plane.Origin, n)) / Length(n) <= ctx.GetResolution());
                length += Distance(previous, p);
                previous = p;
            }
            for (const double t : {branch.Range.GetLower(), branch.Range.GetUpper()}) {
                nearestPole = std::min(nearestPole, Distance(Eval(branch.Curve3d, t), pole));
            }
        }
        // One whole circle and no more: the sampled chords' length is the
        // circumference to within the chords' sag.
        CHECK(std::abs(length - 2.0 * pi * circle) <= 1e-3 * circle);
        if (onSphere) {
            // Cut at the pole it passes.
            CHECK(nearestPole <= ctx.GetResolution());
        }
    }
}

TEST_CASE("with equal semi-axes a plane's section lies on the sphere",
          "[intersect][ellipsoid][plane-ellipsoid][property]")
{
    // ADR-0048's oracle: an ellipsoid of equal semi-axes cut by a plane
    // gives the circle the sphere gives, as an ellipse of equal radii; its
    // points lie on the sphere and the plane. Either may fail closed where
    // the other decides (a plane through a pole of the ellipsoid's chart).
    rc::prop("for planes and spheres on dyadic coordinates", [] {
        const auto coordinate = [] { return *rc::gen::inRange(-16, 17) / 8.0; };
        const Point3 center{coordinate(), coordinate(), coordinate()};
        const double r = *rc::gen::inRange(4, 25) / 8.0;
        const Vec3 normal{coordinate(), coordinate(), coordinate()};
        RC_PRE(normal != Vec3{});
        const Plane plane = IntersectTest::PlaneWithNormal(
            center + Vec3{coordinate() / 2.0, coordinate() / 2.0, coordinate() / 2.0}, normal);
        const Ellipsoid ellipsoid{center, r, r, r, X, Y};
        const auto result = Intersect(Surface{plane}, Surface{ellipsoid}, ctx);
        if (!result) {
            RC_ASSERT(result.error().GetCode() == ErrorCode::IntersectionFailed);
            return;
        }
        // Both implementations may independently refuse a pole-adjacent chart.
        // Still check every ellipse witness against the independent sphere oracle
        // before comparing the two handlers' topology.
        for (const IntersectionBranch& branch : result->Branches) {
            RC_ASSERT(branch.IsCertified());
            for (const double t : IntersectTest::SamplesOf(branch.Range, 16)) {
                const Point3 p = Eval(branch.Curve3d, t);
                RC_ASSERT(std::abs(Distance(p, center) - r) <= 1e-12 * (1.0 + r));
            }
        }
        const auto onSphere = Intersect(Surface{plane}, Surface{Sphere{center, r, X, Y}}, ctx);
        if (!onSphere) {
            RC_ASSERT(onSphere.error().GetCode() == ErrorCode::IntersectionFailed);
            return;
        }
        if (onSphere->Points.empty()) {
            RC_ASSERT(result->Points.empty());
            RC_ASSERT(result->Branches.empty() == onSphere->Branches.empty());
        } else {
            // The ellipsoid decides exactly; the sphere may declare contact
            // within the pair tolerance (ADR-0029). Topology need not agree
            // inside that band. Prove the band independently, and validate
            // every declared point instead of ignoring the discrepancy.
            const Vec3 n = Cross(plane.XAxis, plane.YAxis);
            const double height = std::abs(Dot(center - plane.Origin, n)) / Length(n);
            const double rounding = 64.0 * std::numeric_limits<double>::epsilon() *
                                    (1.0 + r + Length(center - plane.Origin));
            RC_ASSERT(std::abs(height - r) <= ctx.GetResolution() + rounding);
            RC_ASSERT(onSphere->Branches.empty());
            for (const auto& point : onSphere->Points) {
                RC_ASSERT(std::abs(Distance(point.Position, center) - r) <=
                          ctx.GetResolution() + rounding);
                RC_ASSERT(std::abs(Dot(point.Position - plane.Origin, n)) / Length(n) <=
                          ctx.GetResolution() + rounding);
            }
        }
    });
}

TEST_CASE("every plane through an ellipsoid turned at random gives certified sections or fails "
          "closed",
          "[intersect][ellipsoid][plane-ellipsoid][property]")
{
    rc::prop("for planes and ellipsoids on dyadic coordinates", [] {
        const auto coordinate = [] { return *rc::gen::inRange(-16, 17) / 8.0; };
        const auto semi = [] { return *rc::gen::inRange(4, 25) / 8.0; };
        const Point3 center{coordinate(), coordinate(), coordinate()};
        const Vec3 axis{coordinate(), coordinate(), coordinate()};
        const Vec3 normal{coordinate(), coordinate(), coordinate()};
        RC_PRE(axis != Vec3{} && normal != Vec3{});
        const auto frame = IntersectTest::CylinderAbout(center, axis, 1.0);
        const Ellipsoid ellipsoid{center, semi(), semi(), semi(), frame.XAxis, frame.YAxis};
        const Plane plane = IntersectTest::PlaneWithNormal(
            center + Vec3{coordinate() / 2.0, coordinate() / 2.0, coordinate() / 2.0}, normal);
        const auto result = Intersect(Surface{plane}, Surface{ellipsoid}, ctx);
        if (!result) {
            RC_ASSERT(result.error().GetCode() == ErrorCode::IntersectionFailed);
            RC_CLASSIFY(true, "failed closed");
            return;
        }
        RC_CLASSIFY(!result->Branches.empty(), "section");
        RC_CLASSIFY(result->IsEmpty(), "apart");
        double covered = 0.0;
        for (const IntersectionBranch& branch : result->Branches) {
            RC_ASSERT(branch.IsCertified());
            RC_ASSERT(IntersectTest::PcurveDeviation(branch, Surface{plane}, Surface{ellipsoid}) <=
                      ctx.GetResolution());
            for (const double t : IntersectTest::SamplesOf(branch.Range, 16)) {
                RC_ASSERT(std::abs(Level(ellipsoid, Eval(branch.Curve3d, t))) <= 1e-11);
                const Point2 uv = Eval(branch.OnB, t);
                RC_ASSERT(uv.X >= 0.0 && uv.X <= 2.0 * pi);
            }
            covered += branch.Range.GetUpper() - branch.Range.GetLower();
        }
        if (!result->Branches.empty()) {
            RC_ASSERT(std::abs(covered - 2.0 * pi) <= 1e-12);
        }
    });
}

/// The section grazes the chart's seam and crosses it twice within 5e-8 of the
/// ellipse's angle. Every branch's longitude must stay in [0, 2 pi], also
/// between the fitted samples.
TEST_CASE("a section's pcurve stays in the base turn where it ends on the seam",
          "[intersect][ellipsoid][plane-ellipsoid][regression]")
{
    // Found by the property above (RC_PARAMS="seed=5765506662430724138"): the
    // pcurve ended on the seam at u = -1.7e-25.
    const Point3 center{-2.0, -2.0, -2.0};
    const auto frame = IntersectTest::CylinderAbout(center, Vec3{-0.75, -1.125, -1.5}, 1.0);
    const Ellipsoid ellipsoid{center, 1.875, 0.625, 0.5, frame.XAxis, frame.YAxis};
    const Plane plane =
        IntersectTest::PlaneWithNormal(center + Vec3{0.1875, -1.0, -0.75}, Vec3{-1.25, 0.0, 0.625});
    const auto result = Intersect(Surface{plane}, Surface{ellipsoid}, ctx);
    INFO(IntersectTest::ErrorText(result));
    REQUIRE(result);
    REQUIRE_FALSE(result->Branches.empty());
    for (const IntersectionBranch& branch : result->Branches) {
        CHECK(branch.IsCertified());
        for (const double t : IntersectTest::SamplesOf(branch.Range, 1024)) {
            const double u = Eval(branch.OnB, t).X;
            CAPTURE(t, u, branch.Range.GetLower(), branch.Range.GetUpper());
            CHECK(u >= 0.0);
            CHECK(u <= 2.0 * pi);
        }
    }
}

/// Planes that touch the half-plane of the seam, y = 0 and x > 0, to 2^-k and
/// cross it twice near the touch or miss it. Every branch's longitude stays in
/// [0, 2 pi], from either side of the seam.
TEST_CASE("a section that grazes the seam from either side stays in the base turn",
          "[intersect][ellipsoid][plane-ellipsoid][regression]")
{
    const Ellipsoid ellipsoid{Point3{}, 2.0, 1.5, 1.0, X, Y};
    std::size_t branches = 0;
    for (const double latitude : {0.5, -0.5}) {
        for (const double side : {3.0, -3.0}) {
            for (int k = 4; k <= 54; ++k) {
                for (const double sign : {1.0, -1.0}) {
                    CAPTURE(latitude, side, k, sign);
                    const Point3 touch{2.0 * std::cos(latitude), 0.0, std::sin(latitude)};
                    const Vec3 along{-2.0 * std::sin(latitude), sign * std::ldexp(1.0, -k),
                                     std::cos(latitude)};
                    const Plane plane =
                        IntersectTest::PlaneWithNormal(touch, Cross(along, Vec3{-1.0, side, 0.0}));
                    const auto result = Intersect(Surface{plane}, Surface{ellipsoid}, ctx);
                    INFO(IntersectTest::ErrorText(result));
                    REQUIRE(result);
                    for (const IntersectionBranch& branch : result->Branches) {
                        ++branches;
                        CHECK(branch.IsCertified());
                        double lo = 0.0;
                        double hi = 2.0 * pi;
                        for (const double t : IntersectTest::SamplesOf(branch.Range, 1024)) {
                            const double u = Eval(branch.OnB, t).X;
                            lo = std::min(lo, u);
                            hi = std::max(hi, u);
                        }
                        CHECK(lo == 0.0);
                        CHECK(hi == 2.0 * pi);
                    }
                }
            }
        }
    }
    CHECK(branches >= 408);
}

TEST_CASE("plane ellipsoid tangency uses the evaluator's rounded axis",
          "[intersect][ellipsoid][plane-ellipsoid][regression]")
{
    const double a = std::sqrt(0.5);
    for (const bool handed : {true, false}) {
        const Ellipsoid e{Point3{}, 3.0, 2.0, 1.0, Vec3{a, a, 0.0}, Vec3{-a, a, 0.0}, handed};
        const Surface surface{e};
        for (const double side : {-1.0, 1.0}) {
            const Point3 pole = e.Center + side * e.C * Axis(e);
            const Surface plane = Horizontal(pole.Z);
            for (const bool swapped : {false, true}) {
                const auto result =
                    swapped ? Intersect(surface, plane, ctx) : Intersect(plane, surface, ctx);
                INFO(IntersectTest::ErrorText(result));
                REQUIRE(result.has_value());
                REQUIRE(result->Branches.empty());
                REQUIRE(result->Points.size() == 1);
                REQUIRE(Distance(result->Points.front().Position, pole) <= ctx.GetResolution());
            }
            const double outside = std::nextafter(
                pole.Z, side * Axis(e).Z > 0.0 ? std::numeric_limits<double>::infinity()
                                               : -std::numeric_limits<double>::infinity());
            const auto apart = Intersect(Horizontal(outside), surface, ctx);
            REQUIRE(apart.has_value());
            REQUIRE(apart->IsEmpty());
        }
    }
}

TEST_CASE("plane ellipsoid pole contacts survive restricted longitude boxes",
          "[intersect][ellipsoid][plane-ellipsoid][regression]")
{
    const Surface surface{stretched};
    const Box2 planeBox{Interval{-4.0, 4.0}, Interval{-4.0, 4.0}};
    for (const double side : {-1.0, 1.0}) {
        const Surface plane = Horizontal(side);
        const Box2 box{Interval{1.0, 2.0}, Interval{-pi / 2.0, pi / 2.0}};
        for (const bool swapped : {false, true}) {
            const auto result = swapped ? Intersect(surface, box, plane, planeBox, ctx)
                                        : Intersect(plane, planeBox, surface, box, ctx);
            INFO(IntersectTest::ErrorText(result));
            REQUIRE(result.has_value());
            REQUIRE(result->Branches.empty());
            REQUIRE(result->Points.size() == 1);
            const auto& point = result->Points.front();
            const Point2 uv = swapped ? point.OnA : point.OnB;
            REQUIRE(Contains(box.X, uv.X));
            REQUIRE(Contains(box.Y, uv.Y));
            REQUIRE(Distance(Eval(surface, uv), point.Position) <= ctx.GetResolution());
        }
        const Box2 noPole{box.X, Interval{-pi / 4.0, pi / 4.0}};
        const auto excluded = Intersect(plane, planeBox, surface, noPole, ctx);
        REQUIRE(excluded.has_value());
        REQUIRE(excluded->IsEmpty());
        const Box2 away{Interval{1.0, 2.0}, Interval{1.0, 2.0}};
        const auto outsidePlane = Intersect(plane, away, surface, box, ctx);
        REQUIRE(outsidePlane.has_value());
        REQUIRE(outsidePlane->IsEmpty());
    }
}

TEST_CASE("equal-axis ellipsoid exact separation and sphere tolerant contact are distinct",
          "[intersect][ellipsoid][plane-ellipsoid][regression]")
{
    // CI seed 8908293537530491705, its shrunk dyadic construction. The
    // mathematical plane is tangent; rounding its frame puts it just
    // outside the exact ellipsoid while the sphere declares contact.
    const Point3 center{-2.0, -2.0, -2.0};
    const Plane plane = IntersectTest::PlaneWithNormal(center + Vec3{-11.0 / 16.0, -0.75, -0.375},
                                                       Vec3{-0.25, -0.75, -0.375});
    const auto exact =
        Intersect(Surface{plane}, Surface{Ellipsoid{center, 1.0, 1.0, 1.0, X, Y}}, ctx);
    const auto tolerant = Intersect(Surface{plane}, Surface{Sphere{center, 1.0, X, Y}}, ctx);
    REQUIRE(exact.has_value());
    REQUIRE(tolerant.has_value());
    CHECK(exact->IsEmpty());
    REQUIRE(tolerant->Points.size() == 1);
    CHECK(std::abs(Distance(tolerant->Points.front().Position, center) - 1.0) <=
          ctx.GetResolution());
}
