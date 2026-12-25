// SPDX-FileCopyrightText: 2026 Onur Tuncer and Stereon contributors
// SPDX-License-Identifier: MPL-2.0
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

// Tangencies of a B-spline surface, polynomial or rational, against each
// analytic surface (v0.2 acceptance ledger, blocker 7; supported domain,
// section 6): an isolated touch, where the surfaces share a tangent plane
// at one point and their relative second form is definite there, and a
// tangency along a curve. Each answer is held to a closed form written here:
// the touch point, or the curve of contact and its ends. Both orders, and
// the surfaces moved together (ADR-0053, MR-01 to MR-03).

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

using Stereon::Box2;
using Stereon::BSplineSurface;
using Stereon::Cone;
using Stereon::Context;
using Stereon::Cylinder;
using Stereon::Ellipsoid;
using Stereon::ErrorCode;
using Stereon::Plane;
using Stereon::Point3;
using Stereon::Sphere;
using Stereon::Surface;
using Stereon::Torus;
using Stereon::Vec3;

namespace {

constexpr double tolerance = 1e-4;

const Vec3 ex{1.0, 0.0, 0.0};
const Vec3 ey{0.0, 1.0, 0.0};
const Vec3 ez{0.0, 0.0, 1.0};

/// A rotation, a power-of-two scale and a translation of space: p goes to
/// Scale R p + Shift.
struct Motion {
    double Scale = 1.0;
    Vec3 Shift{0.0, 0.0, 0.0};
    std::array<std::array<double, 3>, 3> R{{{1.0, 0.0, 0.0}, {0.0, 1.0, 0.0}, {0.0, 0.0, 1.0}}};
    /// Rotated direction.
    [[nodiscard]] Vec3 Dir(const Vec3& v) const
    {
        return {R[0][0] * v.X + R[0][1] * v.Y + R[0][2] * v.Z,
                R[1][0] * v.X + R[1][1] * v.Y + R[1][2] * v.Z,
                R[2][0] * v.X + R[2][1] * v.Y + R[2][2] * v.Z};
    }
    /// Moved point: rotated, scaled and shifted.
    [[nodiscard]] Point3 Of(const Point3& p) const
    {
        const Vec3 r = Dir(Vec3{p.X, p.Y, p.Z});
        return {Scale * r.X + Shift.X, Scale * r.Y + Shift.Y, Scale * r.Z + Shift.Z};
    }
    /// Point moved back: the inverse of Of.
    [[nodiscard]] Point3 Back(const Point3& p) const
    {
        const Vec3 d{(p.X - Shift.X) / Scale, (p.Y - Shift.Y) / Scale, (p.Z - Shift.Z) / Scale};
        return {R[0][0] * d.X + R[1][0] * d.Y + R[2][0] * d.Z,
                R[0][1] * d.X + R[1][1] * d.Y + R[2][1] * d.Z,
                R[0][2] * d.X + R[1][2] * d.Y + R[2][2] * d.Z};
    }
    /// Policy with the tolerance scaled with the motion.
    [[nodiscard]] Context Policy() const
    {
        const Context base = Context::Default();
        const double resolution = base.GetResolution() * Scale;
        const double ceiling = base.GetToleranceCeiling() * Scale;
        return Scale >= 1.0 ? base.WithToleranceCeiling(ceiling).WithResolution(resolution)
                            : base.WithResolution(resolution).WithToleranceCeiling(ceiling);
    }
};

/// Point offset from p by x a + y b + z c.
[[nodiscard]] Point3 Along(const Point3& p, const Vec3& a, const double x, const Vec3& b,
                           const double y, const Vec3& c, const double z)
{
    return {p.X + x * a.X + y * b.X + z * c.X, p.Y + x * a.Y + y * b.Y + z * c.Y,
            p.Z + x * a.Z + y * b.Z + z * c.Z};
}

/// B-spline surface from degrees, knots and poles (weights optional).
[[nodiscard]] BSplineSurface Made(const int pu, const int pv, const std::vector<double>& ku,
                                  const std::vector<double>& kv, const std::vector<Point3>& poles,
                                  const std::vector<double>& weights, const Motion& m)
{
    std::vector<Point3> moved;
    for (const Point3& p : poles) {
        moved.push_back(m.Of(p));
    }
    const auto made = Stereon::MakeBSplineSurface(pu, pv, ku, kv, moved, weights);
    REQUIRE(made.has_value());
    return *made;
}

/// p + x t1 + y t2 + (kx x^2 + ky y^2) n over x, y in [-a, a]: biquadratic.
[[nodiscard]] BSplineSurface Bowl(const Point3& p, const Vec3& t1, const Vec3& t2, const Vec3& n,
                                  const double kx, const double ky, const double a, const Motion& m)
{
    const std::array<double, 3> x{-a, 0.0, a};
    const std::array<double, 3> sq{a * a, -a * a, a * a};
    std::vector<Point3> poles;
    for (std::size_t i = 0; i < 3; ++i) {
        for (std::size_t j = 0; j < 3; ++j) {
            poles.push_back(Along(p, t1, x.at(i), t2, x.at(j), n, kx * sq.at(i) + ky * sq.at(j)));
        }
    }
    const std::vector<double> knots{0.0, 0.0, 0.0, 1.0, 1.0, 1.0};
    return Made(2, 2, knots, knots, poles, {}, m);
}

/// The plane p + x t1 + y t2 over x, y in [-a, a]: bilinear.
[[nodiscard]] BSplineSurface Flat(const Point3& p, const Vec3& t1, const Vec3& t2, const double a,
                                  const Motion& m)
{
    std::vector<Point3> poles;
    for (const double x : {-a, a}) {
        for (const double y : {-a, a}) {
            poles.push_back(Along(p, t1, x, t2, y, ez, 0.0));
        }
    }
    const std::vector<double> knots{0.0, 0.0, 1.0, 1.0};
    return Made(1, 1, knots, knots, poles, {}, m);
}

/// The elliptic cylinder (sx cos t, sy sin t, z), z in [z0, z1], over the
/// angles [first, first + quarters * pi / 2]: rational quadratic in u, one
/// quarter turn a span, double knots between them; linear in v.
[[nodiscard]] BSplineSurface Tube(const double sx, const double sy, const double first,
                                  const int quarters, const double z0, const double z1,
                                  const Motion& m)
{
    const double w = std::sqrt(0.5);
    std::vector<Point3> poles;
    std::vector<double> weights;
    std::vector<double> ku{0.0, 0.0, 0.0};
    const auto at = [&](const double t, const double scale) {
        return std::array{scale * sx * std::cos(t), scale * sy * std::sin(t)};
    };
    for (int q = 0; q < quarters; ++q) {
        const double t = first + q * (std::numbers::pi / 2.0);
        const auto rim = at(t, 1.0);
        const auto corner = at(t + std::numbers::pi / 4.0, std::sqrt(2.0));
        for (const auto& [xy, weight] : {std::pair{rim, 1.0}, std::pair{corner, w}}) {
            for (const double z : {z0, z1}) {
                poles.push_back({xy[0], xy[1], z});
                weights.push_back(weight);
            }
        }
        if (q > 0) {
            ku.push_back(static_cast<double>(q));
            ku.push_back(static_cast<double>(q));
        }
    }
    const auto last = at(first + quarters * (std::numbers::pi / 2.0), 1.0);
    for (const double z : {z0, z1}) {
        poles.push_back({last[0], last[1], z});
        weights.push_back(1.0);
    }
    for (int k = 0; k < 3; ++k) {
        ku.push_back(static_cast<double>(quarters));
    }
    return Made(2, 1, ku, {0.0, 0.0, 1.0, 1.0}, poles, weights, m);
}

/// The biquadratic rational patch of the sphere of radius r about c over
/// longitudes and latitudes in [-pi/4, pi/4], its middle on the +x axis.
[[nodiscard]] BSplineSurface SpherePatch(const Point3& c, const double r, const Motion& m)
{
    const double w = std::sqrt(0.5);
    const double s = std::sqrt(2.0);
    // The arc (cos t, sin t) over [-pi/4, pi/4]: its ends, and the corner
    // (sqrt 2, 0) of weight cos(pi/4).
    const std::array<std::array<double, 2>, 3> arc{std::array{w, -w}, std::array{s, 0.0},
                                                   std::array{w, w}};
    const std::array<double, 3> weight{1.0, w, 1.0};
    std::vector<Point3> poles;
    std::vector<double> weights;
    for (std::size_t i = 0; i < 3; ++i) {     // Longitude.
        for (std::size_t j = 0; j < 3; ++j) { // Latitude.
            // (cos lat cos lon, cos lat sin lon, sin lat): the products of
            // the two arcs' homogeneous points.
            const double radial = arc.at(j)[0];
            poles.push_back({c.X + r * radial * arc.at(i)[0], c.Y + r * radial * arc.at(i)[1],
                             c.Z + r * arc.at(j)[1]});
            weights.push_back(weight.at(i) * weight.at(j));
        }
    }
    const std::vector<double> knots{0.0, 0.0, 0.0, 1.0, 1.0, 1.0};
    return Made(2, 2, knots, knots, poles, weights, m);
}

enum class Kind { Touch, Tangent };

/// A fixture: the B-spline and the analytic surface, and the closed form.
struct Case {
    std::string Name;
    std::function<BSplineSurface(const Motion&)> Spline;
    std::function<Surface(const Motion&)> Analytic;
    Kind Contact;
    Point3 Touch;                                  // Kind::Touch.
    std::function<double(const Point3&)> OffCurve; // Kind::Tangent, in unmoved space.
    std::vector<Point3> Witnesses;                 // Kind::Tangent: points on the curve.
};

constexpr double alpha = 0.5;

/// Isolated touches.
std::vector<Case> TouchCases()
{
    std::vector<Case> out;
    const double sa = std::sin(alpha);
    const double ca = std::cos(alpha);
    out.push_back(
        {"bowl on a plane",
         [](const Motion& m) { return Bowl({0.0, 0.0, 0.0}, ex, ey, ez, 1.0, 1.0, 1.0, m); },
         [](const Motion& m) {
             return Surface{Plane{m.Of({0.0, 0.0, 0.0}), m.Dir(ex), m.Dir(ey)}};
         },
         Kind::Touch,
         {0.0, 0.0, 0.0},
         {},
         {}});
    out.push_back(
        {"bowl on a cylinder's top line",
         [](const Motion& m) { return Bowl({0.0, 0.0, 0.0}, ex, ey, ez, 1.0, 1.0, 1.0, m); },
         [](const Motion& m) {
             return Surface{Cylinder{m.Of({0.0, 0.0, -1.0}), m.Scale, m.Dir(ey), m.Dir(ez), true}};
         },
         Kind::Touch,
         {0.0, 0.0, 0.0},
         {},
         {}});
    out.push_back({"bowl on a cone's side",
                   [=](const Motion& m) {
                       return Bowl({1.0, 0.0, 0.0}, Vec3{sa, 0.0, ca}, ey, Vec3{ca, 0.0, -sa}, 1.0,
                                   1.0, 0.5, m);
                   },
                   [=](const Motion& m) {
                       return Surface{
                           Cone{m.Of({0.0, 0.0, 0.0}), m.Scale, alpha, m.Dir(ex), m.Dir(ey), true}};
                   },
                   Kind::Touch,
                   {1.0, 0.0, 0.0},
                   {},
                   {}});
    out.push_back({"plane on a sphere's equator",
                   [](const Motion& m) { return Flat({0.0, 0.0, 0.0}, ex, ey, 2.0, m); },
                   [](const Motion& m) {
                       return Surface{
                           Sphere{m.Of({0.0, 0.0, 1.0}), m.Scale, m.Dir(ex), m.Dir(ez), true}};
                   },
                   Kind::Touch,
                   {0.0, 0.0, 0.0},
                   {},
                   {}});
    out.push_back({"plane on a sphere's pole",
                   [](const Motion& m) { return Flat({0.0, 0.0, 0.0}, ex, ey, 2.0, m); },
                   [](const Motion& m) {
                       return Surface{
                           Sphere{m.Of({0.0, 0.0, 1.0}), m.Scale, m.Dir(ex), m.Dir(ey), true}};
                   },
                   Kind::Touch,
                   {0.0, 0.0, 0.0},
                   {},
                   {}});
    out.push_back({"plane on an ellipsoid off its poles",
                   [](const Motion& m) { return Flat({0.0, 0.0, 0.0}, ex, ey, 3.0, m); },
                   [](const Motion& m) {
                       return Surface{Ellipsoid{m.Of({0.0, 0.0, 1.0}), 2.0 * m.Scale, m.Scale,
                                                1.5 * m.Scale, m.Dir(ex), m.Dir(ez), true}};
                   },
                   Kind::Touch,
                   {0.0, 0.0, 0.0},
                   {},
                   {}});
    out.push_back({"plane on an ellipsoid's pole",
                   [](const Motion& m) { return Flat({0.0, 0.0, 0.0}, ex, ey, 3.0, m); },
                   [](const Motion& m) {
                       return Surface{Ellipsoid{m.Of({0.0, 0.0, 1.5}), 2.0 * m.Scale, m.Scale,
                                                1.5 * m.Scale, m.Dir(ex), m.Dir(ey), true}};
                   },
                   Kind::Touch,
                   {0.0, 0.0, 0.0},
                   {},
                   {}});
    out.push_back({"plane on a torus's outer equator",
                   [](const Motion& m) { return Flat({0.0, 0.0, 0.0}, ex, ey, 2.0, m); },
                   [](const Motion& m) {
                       return Surface{Torus{m.Of({0.0, 0.0, -4.0}), 3.0 * m.Scale, m.Scale,
                                            m.Dir(ey), m.Dir(ez), true}};
                   },
                   Kind::Touch,
                   {0.0, 0.0, 0.0},
                   {},
                   {}});
    out.push_back(
        {"bowl in a torus's hole on its inner equator",
         [](const Motion& m) { return Bowl({0.0, 0.0, 0.0}, ex, ey, ez, 1.0, 1.0, 0.5, m); },
         [](const Motion& m) {
             // Axis x, the inner equator's lowest point at the
             // origin: the torus's outward normal there is +z.
             return Surface{
                 Torus{m.Of({0.0, 0.0, 2.0}), 3.0 * m.Scale, m.Scale, m.Dir(ey), m.Dir(ez), true}};
         },
         Kind::Touch,
         {0.0, 0.0, 0.0},
         {},
         {}});
    out.push_back({"rational sphere patch on a plane",
                   [](const Motion& m) { return SpherePatch({-1.0, 0.0, 0.0}, 1.0, m); },
                   [](const Motion& m) {
                       return Surface{Plane{m.Of({0.0, 0.0, 0.0}), m.Dir(ey), m.Dir(ez)}};
                   },
                   Kind::Touch,
                   {0.0, 0.0, 0.0},
                   {},
                   {}});
    out.push_back({"rational sphere patch on a sphere",
                   [](const Motion& m) { return SpherePatch({-1.0, 0.0, 0.0}, 1.0, m); },
                   [](const Motion& m) {
                       return Surface{Sphere{m.Of({2.0, 0.0, 0.0}), 2.0 * m.Scale, m.Dir(ex),
                                             m.Dir(ey), true}};
                   },
                   Kind::Touch,
                   {0.0, 0.0, 0.0},
                   {},
                   {}});
    return out;
}

/// Tangencies along a curve.
std::vector<Case> TangentCases()
{
    std::vector<Case> out;
    const double sa = std::sin(alpha);
    const double ca = std::cos(alpha);
    out.push_back(
        {"trough lying on a plane",
         [](const Motion& m) { return Bowl({0.0, 0.0, 0.0}, ex, ey, ez, 0.0, 1.0, 1.0, m); },
         [](const Motion& m) {
             return Surface{Plane{m.Of({0.0, 0.0, 0.0}), m.Dir(ex), m.Dir(ey)}};
         },
         Kind::Tangent,
         {},
         [](const Point3& p) { return std::max(std::abs(p.Y), std::abs(p.Z)); },
         {Point3{-1.0, 0.0, 0.0}, Point3{1.0, 0.0, 0.0}}});
    out.push_back({"rational cylinder lying on a plane",
                   [](const Motion& m) {
                       // The quarter of the unit tube about z centred on -y.
                       return Tube(1.0, 1.0, -0.75 * std::numbers::pi, 1, -1.0, 1.0, m);
                   },
                   [](const Motion& m) {
                       return Surface{Plane{m.Of({0.0, -1.0, 0.0}), m.Dir(ex), m.Dir(ez)}};
                   },
                   Kind::Tangent,
                   {},
                   [](const Point3& p) { return std::max(std::abs(p.X), std::abs(p.Y + 1.0)); },
                   {Point3{0.0, -1.0, -1.0}, Point3{0.0, -1.0, 1.0}}});
    out.push_back({"plane on a cylinder along its top line",
                   [](const Motion& m) { return Flat({0.0, 0.0, 0.0}, ex, ey, 2.0, m); },
                   [](const Motion& m) {
                       return Surface{
                           Cylinder{m.Of({0.0, 0.0, -1.0}), m.Scale, m.Dir(ey), m.Dir(ez), true}};
                   },
                   Kind::Tangent,
                   {},
                   [](const Point3& p) { return std::max(std::abs(p.Y), std::abs(p.Z)); },
                   {Point3{-2.0, 0.0, 0.0}, Point3{2.0, 0.0, 0.0}}});
    out.push_back(
        {"plane on a cone along a generator",
         [=](const Motion& m) { return Flat({1.0, 0.0, 0.0}, Vec3{sa, 0.0, ca}, ey, 1.0, m); },
         [=](const Motion& m) {
             return Surface{
                 Cone{m.Of({0.0, 0.0, 0.0}), m.Scale, alpha, m.Dir(ex), m.Dir(ey), true}};
         },
         Kind::Tangent,
         {},
         [=](const Point3& p) {
             // The generator (1 + t sin a, 0, t cos a).
             const double t = (p.X - 1.0) * sa + p.Z * ca;
             return std::hypot(p.X - (1.0 + t * sa), p.Y, p.Z - t * ca);
         },
         {Point3{1.0 - sa, 0.0, -ca}, Point3{1.0 + sa, 0.0, ca}}});
    out.push_back({"rational tube about a sphere's equator",
                   [](const Motion& m) { return Tube(1.0, 1.0, 0.0, 1, -0.5, 0.5, m); },
                   [](const Motion& m) {
                       return Surface{
                           Sphere{m.Of({0.0, 0.0, 0.0}), m.Scale, m.Dir(ex), m.Dir(ey), true}};
                   },
                   Kind::Tangent,
                   {},
                   [](const Point3& p) {
                       return std::max(std::abs(std::hypot(p.X, p.Y) - 1.0), std::abs(p.Z));
                   },
                   {Point3{1.0, 0.0, 0.0}, Point3{0.0, 1.0, 0.0}}});
    out.push_back({"rational elliptic tube about an ellipsoid's equator",
                   [](const Motion& m) { return Tube(2.0, 1.0, 0.0, 1, -0.5, 0.5, m); },
                   [](const Motion& m) {
                       return Surface{Ellipsoid{m.Of({0.0, 0.0, 0.0}), 2.0 * m.Scale, m.Scale,
                                                0.75 * m.Scale, m.Dir(ex), m.Dir(ey), true}};
                   },
                   Kind::Tangent,
                   {},
                   [](const Point3& p) {
                       return std::max(std::abs(std::hypot(p.X / 2.0, p.Y) - 1.0), std::abs(p.Z));
                   },
                   {Point3{2.0, 0.0, 0.0}, Point3{0.0, 1.0, 0.0}}});
    out.push_back({"plane on a torus's top circle",
                   [](const Motion& m) { return Flat({0.0, 0.0, 1.0}, ex, ey, 6.0, m); },
                   [](const Motion& m) {
                       return Surface{Torus{m.Of({0.0, 0.0, 0.0}), 3.0 * m.Scale, m.Scale,
                                            m.Dir(ex), m.Dir(ey), true}};
                   },
                   Kind::Tangent,
                   {},
                   [](const Point3& p) {
                       return std::max(std::abs(std::hypot(p.X, p.Y) - 3.0), std::abs(p.Z - 1.0));
                   },
                   {Point3{3.0, 0.0, 1.0}, Point3{-3.0, 0.0, 1.0}}});
    out.push_back({"rational tube about a torus's outer equator",
                   [](const Motion& m) { return Tube(4.0, 4.0, 0.0, 1, -0.5, 0.5, m); },
                   [](const Motion& m) {
                       return Surface{Torus{m.Of({0.0, 0.0, 0.0}), 3.0 * m.Scale, m.Scale,
                                            m.Dir(ex), m.Dir(ey), true}};
                   },
                   Kind::Tangent,
                   {},
                   [](const Point3& p) {
                       return std::max(std::abs(std::hypot(p.X, p.Y) - 4.0), std::abs(p.Z));
                   },
                   {Point3{4.0, 0.0, 0.0}, Point3{0.0, 4.0, 0.0}}});
    out.push_back({"rational tube in a torus's hole along its inner equator",
                   [](const Motion& m) { return Tube(2.0, 2.0, 0.0, 1, -0.5, 0.5, m); },
                   [](const Motion& m) {
                       return Surface{Torus{m.Of({0.0, 0.0, 0.0}), 3.0 * m.Scale, m.Scale,
                                            m.Dir(ex), m.Dir(ey), true}};
                   },
                   Kind::Tangent,
                   {},
                   [](const Point3& p) {
                       return std::max(std::abs(std::hypot(p.X, p.Y) - 2.0), std::abs(p.Z));
                   },
                   {Point3{2.0, 0.0, 0.0}, Point3{0.0, 2.0, 0.0}}});
    return out;
}

/// All fixtures: touches, then tangencies.
std::vector<Case> Cases()
{
    std::vector<Case> out = TouchCases();
    for (Case& c : TangentCases()) {
        out.push_back(std::move(c));
    }
    return out;
}

/// How the pair was answered, in a line.
std::string Outcome(const Stereon::Result<Stereon::SurfaceSurfaceIntersection>& r)
{
    if (!r) {
        return "error " + std::to_string(static_cast<int>(r.error().GetCode())) + ": " +
               std::string(r.error().GetMessage());
    }
    std::string s = std::to_string(r->Branches.size()) + " branches (";
    for (const auto& b : r->Branches) {
        s += b.Contact == Stereon::ContactType::Tangential ? "T" : "X";
        s += b.IsCertified() ? "c " : "u ";
    }
    s += "), " + std::to_string(r->Points.size()) + " points, " +
         std::to_string(r->Overlaps.size()) + " overlaps";
    return s;
}

/// Intersection of a fixture under a motion, in either operand order.
[[nodiscard]] Stereon::Result<Stereon::SurfaceSurfaceIntersection>
Run(const Case& c, const Motion& m, const bool swapped)
{
    const Surface spline{c.Spline(m)};
    const Surface other = c.Analytic(m);
    const Box2 all = Box2::Everything();
    const Context policy = m.Policy();
    return swapped ? Intersect(other, all, spline, all, tolerance * m.Scale, policy)
                   : Intersect(spline, all, other, all, tolerance * m.Scale, policy);
}

/// The closed form, moved: one point at the touch, or one tangential branch
/// (in one or more pieces) along the curve of contact through every witness.
/// `mayRefuse`: or a refusal, IntersectionFailed, never another answer.
void Check(const Case& c, const Motion& m, const bool swapped, const bool mayRefuse = false)
{
    INFO(c.Name << " scale " << m.Scale << " shift (" << m.Shift.X << ", " << m.Shift.Y << ", "
                << m.Shift.Z << ")" << (swapped ? " swapped" : ""));
    const auto r = Run(c, m, swapped);
    INFO(Outcome(r));
    if (mayRefuse && !r) {
        REQUIRE(r.error().GetCode() == ErrorCode::IntersectionFailed);
        return;
    }
    REQUIRE(r.has_value());
    REQUIRE(r->Overlaps.empty());
    const double resolution = m.Policy().GetResolution();
    if (c.Contact == Kind::Touch) {
        REQUIRE(r->Branches.empty());
        REQUIRE(r->Points.size() == 1);
        const Stereon::IntersectionPoint& p = r->Points.front();
        REQUIRE(p.Bound <= std::max(resolution, tolerance * m.Scale));
        REQUIRE(Distance(m.Back(p.Position), c.Touch) <= 4.0 * resolution / m.Scale);
        // The parameters reported on the analytic surface are the point's,
        // also where they come from the point and not from the chart (a
        // touch at a pole): its own evaluation there is within the bound.
        const Point3 onAnalytic = Eval(c.Analytic(m), swapped ? p.OnA : p.OnB);
        REQUIRE(Distance(onAnalytic, p.Position) <= p.Bound + 1e-12 * m.Scale);
        return;
    }
    REQUIRE(r->Points.empty());
    REQUIRE(!r->Branches.empty());
    for (const Stereon::IntersectionBranch& branch : r->Branches) {
        REQUIRE(branch.Contact == Stereon::ContactType::Tangential);
        REQUIRE(branch.IsCertified());
        REQUIRE(branch.Bound <= std::max(resolution, tolerance * m.Scale));
        for (const double t : IntersectTest::SamplesOf(branch.Range, 64)) {
            REQUIRE(c.OffCurve(m.Back(Eval(branch.Curve3d, t))) <= 4.0 * resolution / m.Scale);
        }
    }
    for (const Point3& w : c.Witnesses) {
        double nearest = std::numeric_limits<double>::infinity();
        for (const Stereon::IntersectionBranch& branch : r->Branches) {
            for (const double t : IntersectTest::SamplesOf(branch.Range, 1024)) {
                nearest = std::min(nearest, Distance(m.Back(Eval(branch.Curve3d, t)), w));
            }
        }
        REQUIRE(nearest <= 1e-2);
    }
}

/// A rotation about (1, 2, 2) / 3 by the angle whose cosine is 3/5, in
/// doubles (Rodrigues' formula), so that no frame stays on the axes.
Motion Turned(const Vec3& shift)
{
    const std::array<double, 3> k{1.0 / 3.0, 2.0 / 3.0, 2.0 / 3.0};
    const double c = 0.6;
    const double s = 0.8;
    Motion m;
    m.Shift = shift;
    const std::array<std::array<double, 3>, 3> cross{
        {{0.0, -k[2], k[1]}, {k[2], 0.0, -k[0]}, {-k[1], k[0], 0.0}}};
    for (std::size_t i = 0; i < 3; ++i) {
        for (std::size_t j = 0; j < 3; ++j) {
            m.R[i][j] = (i == j ? c : 0.0) + s * cross[i][j] + (1.0 - c) * k[i] * k[j];
        }
    }
    return m;
}

/// The fixtures not answered yet: they fail closed.
bool Refused(const Case& c)
{
    // The quarter of the outer equator is 2 pi long: proving the flanks of
    // its valley apart takes more pairs than the search's budget.
    return c.Name == "rational tube about a torus's outer equator";
}

} // namespace

/// Each answered fixture matches its closed form in both orders.
TEST_CASE("B-spline against analytic tangencies answer as their closed forms say",
          "[intersect][spline-analytic][tangent]")
{
    // Before the generic search took these, every one failed closed.
    for (const Case& c : Cases()) {
        if (Refused(c)) {
            continue;
        }
        for (const bool swapped : {false, true}) {
            Check(c, {}, swapped);
        }
    }
}

/// Answered fixtures under translation, rotation and scaling (MR-01, MR-03).
TEST_CASE("B-spline against analytic tangencies move with the surfaces",
          "[intersect][spline-analytic][tangent][metamorphic]")
{
    for (const Case& c : Cases()) {
        if (Refused(c)) {
            continue;
        }
        SECTION("MR-01: a translation exact in binary, " + c.Name)
        {
            for (const bool swapped : {false, true}) {
                Check(c, {1.0, Vec3{16.0, -32.0, 8.0}}, swapped);
            }
        }
        SECTION("MR-01: a rigid rotation off the axes, and a translation, " + c.Name)
        {
            // Rounded into the doubles, the rotated surfaces are no longer
            // exactly tangent, and the generic search refuses such contacts
            // between two B-splines too: the closed form, or a refusal.
            for (const bool swapped : {false, true}) {
                Check(c, Turned(Vec3{0.0, 0.0, 0.0}), swapped, true);
                Check(c, Turned(Vec3{3.0, -5.0, 7.0}), swapped, true);
            }
        }
        SECTION("MR-03: scaling by powers of two, " + c.Name)
        {
            for (const int k : {-4, 6}) {
                Check(c, {std::ldexp(1.0, k), Vec3{0.0, 0.0, 0.0}}, false);
            }
        }
    }
}

/// Fixtures not settled yet refuse with IntersectionFailed.
TEST_CASE("B-spline against analytic tangencies not settled yet fail closed",
          "[intersect][spline-analytic][tangent]")
{
    for (const Case& c : Cases()) {
        if (!Refused(c)) {
            continue;
        }
        for (const bool swapped : {false, true}) {
            INFO(c.Name << (swapped ? " swapped" : ""));
            const auto r = Run(c, {}, swapped);
            INFO(Outcome(r));
            REQUIRE(!r.has_value());
            REQUIRE(r.error().GetCode() == ErrorCode::IntersectionFailed);
        }
    }
}

/// Hidden: prints the outcome of every fixture in both orders.
TEST_CASE("inventory of B-spline against analytic tangencies", "[.inventory]")
{
    for (const Case& c : Cases()) {
        for (const bool swapped : {false, true}) {
            WARN(c.Name << (swapped ? " (swapped): " : ": ") << Outcome(Run(c, {}, swapped)));
        }
    }
}

namespace {

using Answer = Stereon::Result<Stereon::SurfaceSurfaceIntersection>;

/// Every branch a certified crossing (a contact resolved as transverse).
bool AllCrossings(const Stereon::SurfaceSurfaceIntersection& r)
{
    return std::ranges::all_of(r.Branches, [](const Stereon::IntersectionBranch& b) {
        return b.Contact == Stereon::ContactType::Crossing && b.IsCertified();
    });
}

/// Near a touch, the gap h: within the tolerance apart, a declared touch;
/// four tolerances apart, nothing; within the tolerance across, a loop
/// wider than the resolution, never a point; four tolerances across,
/// crossings or a refusal.
void CheckNearTouch(const std::function<Answer(double, bool)>& run)
{
    for (const bool swapped : {false, true}) {
        INFO((swapped ? "swapped" : "in order"));
        {
            // Proved apart by the trace, or a touch declared within the
            // tolerance by the generic search (ADR-0050): never a branch.
            const Answer r = run(-0.5 * tolerance, swapped);
            INFO("half a tolerance apart: " << Outcome(r));
            REQUIRE(r.has_value());
            REQUIRE(r->Branches.empty());
            REQUIRE(r->Points.size() <= 1);
            for (const Stereon::IntersectionPoint& p : r->Points) {
                REQUIRE(p.Bound <= tolerance);
            }
        }
        {
            const Answer r = run(-4.0 * tolerance, swapped);
            INFO("four tolerances apart: " << Outcome(r));
            REQUIRE(r.has_value());
            REQUIRE(r->IsEmpty());
        }
        for (const double h : {0.5 * tolerance, 4.0 * tolerance}) {
            const Answer r = run(h, swapped);
            INFO("across by " << h << ": " << Outcome(r));
            if (r) {
                REQUIRE(r->Points.empty());
                REQUIRE(!r->Branches.empty());
                REQUIRE(AllCrossings(*r));
            } else {
                REQUIRE(r.error().GetCode() == ErrorCode::IntersectionFailed);
            }
        }
    }
}

/// Near a tangency along a curve: within the tolerance apart, a declared
/// tangency; four tolerances apart, nothing; across, a declared tangency
/// within the tolerance or crossings, and crossings or a refusal beyond it.
void CheckNearTangency(const std::function<Answer(double, bool)>& run)
{
    for (const bool swapped : {false, true}) {
        INFO((swapped ? "swapped" : "in order"));
        {
            // Proved apart by the trace, or a tangency declared within the
            // tolerance by the generic search (ADR-0050).
            const Answer r = run(-0.5 * tolerance, swapped);
            INFO("half a tolerance apart: " << Outcome(r));
            REQUIRE(r.has_value());
            REQUIRE(r->Points.empty());
            for (const Stereon::IntersectionBranch& b : r->Branches) {
                REQUIRE(b.Contact == Stereon::ContactType::Tangential);
                REQUIRE(b.IsCertified());
                REQUIRE(b.Bound <= tolerance);
            }
        }
        {
            const Answer r = run(-4.0 * tolerance, swapped);
            INFO("four tolerances apart: " << Outcome(r));
            REQUIRE(r.has_value());
            REQUIRE(r->IsEmpty());
        }
        {
            const Answer r = run(0.5 * tolerance, swapped);
            INFO("half a tolerance across: " << Outcome(r));
            REQUIRE(r.has_value());
            REQUIRE(r->Points.empty());
            REQUIRE(!r->Branches.empty());
            for (const Stereon::IntersectionBranch& b : r->Branches) {
                REQUIRE(b.IsCertified());
                REQUIRE(b.Bound <= tolerance);
            }
        }
        {
            const Answer r = run(4.0 * tolerance, swapped);
            INFO("four tolerances across: " << Outcome(r));
            if (r) {
                REQUIRE(r->Points.empty());
                REQUIRE(AllCrossings(*r));
            } else {
                REQUIRE(r.error().GetCode() == ErrorCode::IntersectionFailed);
            }
        }
    }
}

/// Intersection of a spline and another surface in either order.
Answer Pair(const Surface& spline, const Surface& other, const bool swapped)
{
    const Box2 all = Box2::Everything();
    const Context ctx = Context::Default();
    return swapped ? Intersect(other, all, spline, all, tolerance, ctx)
                   : Intersect(spline, all, other, all, tolerance, ctx);
}

} // namespace

/// Touches moved within and beyond the tolerance, either way.
TEST_CASE("near a B-spline touching an analytic surface: declared within the tolerance",
          "[intersect][spline-analytic][tangent][near-event]")
{
    const Surface bowl{Bowl({0.0, 0.0, 0.0}, ex, ey, ez, 1.0, 1.0, 1.0, {})};
    const Surface flat{Flat({0.0, 0.0, 0.0}, ex, ey, 2.0, {})};
    SECTION("a bowl and a plane z = h")
    {
        CheckNearTouch([&](const double h, const bool swapped) {
            return Pair(bowl, Surface{Plane{{0.0, 0.0, h}, ex, ey}}, swapped);
        });
    }
    SECTION("a plane and a sphere whose lowest point is at z = -h, off its poles")
    {
        CheckNearTouch([&](const double h, const bool swapped) {
            return Pair(flat, Surface{Sphere{{0.0, 0.0, 1.0 - h}, 1.0, ex, ez, true}}, swapped);
        });
    }
    SECTION("a plane and a torus whose top is at z = h, on its outer equator")
    {
        CheckNearTouch([&](const double h, const bool swapped) {
            return Pair(flat, Surface{Torus{{0.0, 0.0, -4.0 + h}, 3.0, 1.0, ey, ez, true}},
                        swapped);
        });
    }
}

/// Tangencies moved within and beyond the tolerance, either way.
TEST_CASE("near a B-spline tangent to an analytic surface along a curve",
          "[intersect][spline-analytic][tangent][near-event]")
{
    SECTION("a trough and a plane z = h")
    {
        const Surface trough{Bowl({0.0, 0.0, 0.0}, ex, ey, ez, 0.0, 1.0, 1.0, {})};
        CheckNearTangency([&](const double h, const bool swapped) {
            return Pair(trough, Surface{Plane{{0.0, 0.0, h}, ex, ey}}, swapped);
        });
    }
    SECTION("a rational tube and a sphere of radius 1 + h inside it")
    {
        const Surface tube{Tube(1.0, 1.0, 0.0, 1, -0.5, 0.5, {})};
        CheckNearTangency([&](const double h, const bool swapped) {
            return Pair(tube, Surface{Sphere{{0.0, 0.0, 0.0}, 1.0 + h, ex, ey, true}}, swapped);
        });
    }
}
