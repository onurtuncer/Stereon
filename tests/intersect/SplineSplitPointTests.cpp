// SPDX-FileCopyrightText: 2026 Onur Tuncer and Stereon contributors
// SPDX-License-Identifier: MPL-2.0
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

// Issue #478: a simple crossing of a B-spline curve and a surface must not
// depend on where the Bernstein search happens to halve a segment. A
// rational cubic is sent through a known point of each analytic surface at
// a steep angle, the point at a dyadic parameter of its one segment (1/2,
// 1/4, 3/4, 3/8), where a halving lands on the root exactly. The crossing
// must be found, decided, at that parameter and point; and the same curve
// reversed, or with the point away from shallow dyadic splits, must give
// the same point.

#include <catch2/catch_test_macros.hpp>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <string_view>
#include <vector>

import Stereon.Intersect;

#include "Checks.hpp"

using IntersectTest::ctx;
using Stereon::BSplineCurve;
using Stereon::Cone;
using Stereon::ContactType;
using Stereon::CurveSurfacePoint;
using Stereon::Cylinder;
using Stereon::Ellipsoid;
using Stereon::Plane;
using Stereon::Point2;
using Stereon::Point3;
using Stereon::Sphere;
using Stereon::Surface;
using Stereon::Torus;
using Stereon::Vec3;

namespace {

const Vec3 FrameX{2.0 / 3.0, 2.0 / 3.0, 1.0 / 3.0};
const Vec3 FrameY{-2.0 / 3.0, 1.0 / 3.0, 2.0 / 3.0};
const Point3 Base{0.25, -0.5, 0.75};

/// A point of the surface and a direction across it there: the normal
/// S_u x S_v, by central differences of Eval, leant along S_u.
template <typename S>
std::pair<Point3, Vec3> Across(const S& s, const Point2& at)
{
    const double h = 0x1p-20;
    const Vec3 su = (Eval(s, Point2{at.X + h, at.Y}) - Eval(s, Point2{at.X - h, at.Y})) / (2 * h);
    const Vec3 sv = (Eval(s, Point2{at.X, at.Y + h}) - Eval(s, Point2{at.X, at.Y - h})) / (2 * h);
    return {Eval(s, at), Normalized(Cross(su, sv)) + 0.375 * Normalized(su)};
}

/// A rational cubic Bezier along d, bent a little, with its point at the
/// parameter `at` on `point`; reversed, the same curve run the other way.
BSplineCurve CubicThrough(const Point3& point, const Vec3& d, const double at, const bool reversed)
{
    const Vec3 side = Normalized(Cross(d, Vec3{0.25, 1.0, -0.5}));
    std::vector<Point3> poles{Point3{} - 0.5 * d, Point3{} - 0.125 * d + 0.125 * side,
                              Point3{} + 0.25 * d - 0.0625 * side, Point3{} + 0.5 * d};
    std::vector<double> weights{1.0, 1.25, 0.75, 1.0};
    auto made =
        Stereon::MakeBSplineCurve(3, {0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0}, poles, weights);
    REQUIRE(made.has_value());
    const Vec3 shift = point - Eval(*made, at);
    for (Point3& pole : made->Poles) {
        pole = pole + shift;
    }
    if (reversed) {
        std::ranges::reverse(made->Poles);
        std::ranges::reverse(made->Weights);
    }
    return *made;
}

/// The curve crosses the surface at `at`, decided, on the point; no other
/// point of the result is undecided.
template <typename S>
void RequireCrossing(const S& surface, const BSplineCurve& curve, const double at,
                     const Point3& point)
{
    const auto met = Intersect(Stereon::Curve{curve}, Surface{surface}, ctx);
    INFO(IntersectTest::ErrorText(met));
    REQUIRE(met.has_value());
    REQUIRE(met->Overlaps.empty());
    std::size_t here = 0;
    for (const CurveSurfacePoint& p : met->Points) {
        REQUIRE(p.Decided);
        REQUIRE(p.Contact == ContactType::Crossing);
        if (Length(p.Position - point) <= 1e-9) {
            ++here;
            REQUIRE(std::abs(p.Parameter - at) <= 1e-9);
        }
    }
    REQUIRE(here == 1);
}

/// The crossing at each dyadic parameter, forwards and reversed, and at a
/// nearby binary64 parameter off every dyadic grid through depth 20.
template <typename S>
void CheckSurface(const std::string_view name, const S& surface, const Point2& uv)
{
    CAPTURE(name);
    const auto [point, d] = Across(surface, uv);
    for (const double at : {0.5, 0.25, 0.75, 0.375}) {
        CAPTURE(at);
        const auto forward = CubicThrough(point, d, at, false);
        const auto reversed = CubicThrough(point, d, at, true);
        for (const double t : {0.0, 0.125, 0.375, 0.5, 0.75, 1.0}) {
            REQUIRE(Length(Eval(forward, t) - Eval(reversed, 1.0 - t)) <= 1e-12);
        }
        RequireCrossing(surface, forward, at, point);
        RequireCrossing(surface, reversed, 1.0 - at, point);
        // Every finite binary64 is dyadic; require distance from shallow grids.
        const double beside = at + 0.01;
        const double grid = std::ldexp(beside, 20);
        REQUIRE(std::abs(grid - std::round(grid)) > 0.1);
        RequireCrossing(surface, CubicThrough(point, d, beside, false), beside, point);
    }
}

} // namespace

/// Issue #478's fixture and its neighbours on the degree-12 torus form.
TEST_CASE("a rational cubic's crossing of a torus at a halving point is found",
          "[intersect][spline-surface][split-point][regression]")
{
    CheckSurface("torus", Torus{Base, 3.0, 0.75, FrameX, FrameY, true}, Point2{0.7, 0.9});
}

/// The same on the forms of lower degree, which the search serves too.
TEST_CASE("a rational cubic's crossing of a quadric at a halving point is found",
          "[intersect][spline-surface][split-point][regression]")
{
    CheckSurface("plane", Plane{Base, FrameX, FrameY}, Point2{0.3, -0.2});
    CheckSurface("sphere", Sphere{Base, 1.5, FrameX, FrameY, true}, Point2{0.7, 0.4});
    CheckSurface("cylinder", Cylinder{Base, 1.25, FrameX, FrameY, true}, Point2{0.7, 0.4});
    CheckSurface("cone", Cone{Base, 1.0, 0.375, FrameX, FrameY, true}, Point2{0.7, 0.5});
    CheckSurface("ellipsoid", Ellipsoid{Base, 2.0, 1.5, 1.25, FrameX, FrameY, true},
                 Point2{0.7, 0.4});
}
