// SPDX-FileCopyrightText: 2026 Onur Tuncer and Stereon contributors
// SPDX-License-Identifier: MPL-2.0
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

// What ClosestApproach claims as proved, where rounding could undo it: lines
// parallel up to rounding, B-splines far from the space's origin, and the
// lower bound of a search that ran out of its budget. The oracles are closed
// forms in long double or the same geometry near the origin.

#include <catch2/catch_test_macros.hpp>

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <numbers>
#include <random>
#include <vector>

import Stereon.Intersect;

using namespace Stereon;

namespace {

using Real = long double;
using Triple = std::array<Real, 3>;

const Context ctx;
constexpr double infinity = std::numeric_limits<double>::infinity();
const Interval everything{-infinity, infinity};

/// Numbers from std::mt19937_64 alone: the standard distributions differ
/// between libraries.
class Draws {
public:
    /// Draws from this seed on.
    explicit Draws(const unsigned long long seed)
        : _engine(seed)
    {}

    /// A number in [low, high).
    double Within(const double low, const double high)
    {
        return low + (high - low) * (static_cast<double>(_engine() >> 11U) * 0x1p-53);
    }

    /// A vector with components in [-1, 1).
    Vec3 Vector() { return {Within(-1.0, 1.0), Within(-1.0, 1.0), Within(-1.0, 1.0)}; }

private:
    std::mt19937_64 _engine;
};

/// The scalar product in long double.
Real Inner(const Triple& a, const Triple& b)
{
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
}

/// The vector product in long double.
Triple Outer(const Triple& a, const Triple& b)
{
    return {a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]};
}

/// A kernel vector in long double.
Triple Exact(const Vec3& v)
{
    return {v.X, v.Y, v.Z};
}

/// The least distance of two segments: the best of the lines' common
/// perpendicular, where both domains hold it, and the foot from each end.
Real LeastDistance(const Line& a, const Interval& da, const Line& b, const Interval& db)
{
    const Triple u = Exact(a.Direction);
    const Triple v = Exact(b.Direction);
    Triple w{};
    w[0] = Real{b.Origin.X} - a.Origin.X;
    w[1] = Real{b.Origin.Y} - a.Origin.Y;
    w[2] = Real{b.Origin.Z} - a.Origin.Z;
    const auto at = [&](const Real s, const Real t) {
        Triple d{};
        for (std::size_t k = 0; k < 3; ++k) {
            d[k] = s * u[k] - t * v[k] - w[k];
        }
        return std::sqrt(Inner(d, d));
    };
    const auto held = [](const Real x, const Interval& i) {
        return std::clamp(x, Real{i.GetLower()}, Real{i.GetUpper()});
    };
    const Triple n = Outer(u, v);
    const Real nn = Inner(n, n);
    Real best = nn > 0
                    ? at(held(Inner(Outer(w, v), n) / nn, da), held(Inner(Outer(w, u), n) / nn, db))
                    : std::numeric_limits<Real>::infinity();
    for (const double s : {da.GetLower(), da.GetUpper()}) {
        best = std::min(best, at(s, held((s * Inner(u, v) - Inner(w, v)) / Inner(v, v), db)));
    }
    for (const double t : {db.GetLower(), db.GetUpper()}) {
        best = std::min(best, at(held((t * Inner(u, v) + Inner(w, u)) / Inner(u, u), da), t));
    }
    return best;
}

/// A B-spline of the degree with two interior knots, its poles a random walk
/// from `start`.
BSplineCurve RandomSpline(Draws& draws, const int degree, const Point3& start)
{
    BSplineCurve curve;
    curve.Degree = degree;
    curve.Knots.assign(static_cast<std::size_t>(degree) + 1, 0.0);
    curve.Knots.push_back(0.4);
    curve.Knots.push_back(0.7);
    curve.Knots.insert(curve.Knots.end(), static_cast<std::size_t>(degree) + 1, 1.0);
    Point3 pole = start;
    for (int k = 0; k < degree + 3; ++k) {
        curve.Poles.push_back(pole);
        pole = pole + 2.0 * draws.Vector();
    }
    return curve;
}

/// The curve moved.
BSplineCurve Moved(BSplineCurve curve, const Vec3& by)
{
    for (Point3& p : curve.Poles) {
        p = p + by;
    }
    return curve;
}

} // namespace

/// Parallel up to rounding, so that Newton's steps in doubles lost their
/// way: a pair was called the unique minimum 0.8 mm farther than it.
TEST_CASE("segments parallel up to rounding: the nearest pair is the nearest",
          "[intersect][closest-approach][regression]")
{
    Draws draws(1);
    int wrong = 0;
    double worst = 0.0;
    for (int k = 0; k < 4000; ++k) {
        const Vec3 d = draws.Vector() + Vec3{0.0, 0.0, 1.5};
        const double tilt = std::pow(10.0, draws.Within(-17.0, -2.0));
        const Line a{Point3{} + 3.0 * draws.Vector(), d};
        const Line b{Point3{} + 3.0 * draws.Vector(),
                     draws.Within(-2.0, 2.0) * d + tilt * draws.Vector()};
        const double s = draws.Within(-5.0, 5.0);
        const double t = draws.Within(-5.0, 5.0);
        const Interval da{s, s + draws.Within(0.1, 5.0)};
        const Interval db{t, t + draws.Within(0.1, 5.0)};
        const auto r = ClosestApproach(Curve{a}, da, Curve{b}, db, ctx);
        REQUIRE(r);
        const double off = std::abs(static_cast<double>(r->Distance - LeastDistance(a, da, b, db)));
        worst = std::max(worst, off);
        wrong += off > 1e-11 || r->Uniqueness == ApproachUniqueness::Undecided ? 1 : 0;
    }
    CAPTURE(worst);
    CHECK(wrong == 0);
}

/// Whole lines parallel up to rounding meet their common perpendicular so far
/// out that no double places it: the answer is not called proved, and its
/// distance is still one the lines reach.
TEST_CASE("lines whose nearest points lie beyond the resolution are left undecided",
          "[intersect][closest-approach][regression]")
{
    const Vec3 d{1.0, 0.0, 0.0};
    const Line a{Point3{}, d};
    const Line b{Point3{0.0, 1.0, 3.0}, Vec3{1.0, 1e-16, 0.0}};
    const auto far = ClosestApproach(Curve{a}, everything, Curve{b}, everything, ctx);
    REQUIRE(far);
    CHECK(far->Uniqueness == ApproachUniqueness::Undecided);
    CHECK(far->Distance >= 3.0);
    CHECK(far->Distance <= std::sqrt(10.0) + 1e-12);
    // At a tilt of 1e-6 they are a kilometre out, and placed.
    const Line c{Point3{0.0, 1.0, 3.0}, Vec3{1.0, 1e-6, 0.0}};
    const auto near = ClosestApproach(Curve{a}, everything, Curve{c}, everything, ctx);
    REQUIRE(near);
    CHECK(near->Uniqueness == ApproachUniqueness::Unique);
    CHECK(std::abs(near->Distance - 3.0) <= 1e-9);
    CHECK(std::abs(near->ParameterA + 1e6) <= 1e-3);
}

/// Far out, the coordinates' rounding made the search drop every box, and it
/// crashed. A translation that the doubles hold exactly changes nothing.
TEST_CASE("a B-spline far from the origin has the closest approach it has near it",
          "[intersect][closest-approach][spline][regression]")
{
    Draws draws(3);
    const Vec3 away{0x1p20, -0x1p20, 0x1p19};
    for (int k = 0; k < 120; ++k) {
        CAPTURE(k);
        // Poles on a grid of 2^-20, which the translation keeps.
        const auto snapped = [](BSplineCurve c) {
            for (Point3& p : c.Poles) {
                p = Point3{std::round(p.X * 0x1p20) * 0x1p-20, std::round(p.Y * 0x1p20) * 0x1p-20,
                           std::round(p.Z * 0x1p20) * 0x1p-20};
            }
            return c;
        };
        const BSplineCurve a = snapped(RandomSpline(draws, 2 + k % 3, Point3{}));
        const BSplineCurve b =
            snapped(RandomSpline(draws, 2 + k % 2, Point3{} + 4.0 * draws.Vector()));
        const auto near = ClosestApproach(Curve{a}, Curve{b}, ctx);
        const auto far = ClosestApproach(Curve{Moved(a, away)}, Curve{Moved(b, away)}, ctx);
        REQUIRE(near);
        REQUIRE(far);
        CHECK(far->Uniqueness == near->Uniqueness);
        CHECK(std::abs(far->Distance - near->Distance) <= 1e-8);
        CHECK(far->LowerBound <= near->Distance + 1e-8);
        CHECK(near->LowerBound <= far->Distance + 1e-8);
    }
}

/// Two circles on one axis are all equally near, and the search runs out of
/// its budget on them: its lower bound had left out the boxes it never
/// searched and came out above the distance.
TEST_CASE("the lower bound of a set of minimisers is not above their distance",
          "[intersect][closest-approach][regression]")
{
    const Vec3 x{1.0, 0.0, 0.0};
    const Vec3 y{0.0, 1.0, 0.0};
    const auto check = [&](const double p, const double q, const double rise, const double from) {
        CAPTURE(p, q, rise);
        const double turn = 2.0 * std::numbers::pi;
        const auto r = ClosestApproach(
            Curve{Circle{Point3{}, p, x, y}}, Interval{from, from + 1.001 * turn},
            Curve{Circle{Point3{0.0, 0.0, rise}, q, x, y}}, Interval{0.0, turn}, ctx);
        REQUIRE(r);
        CHECK(r->Uniqueness == ApproachUniqueness::NotUnique);
        const double exact = std::hypot(p - q, rise);
        CHECK(r->LowerBound <= exact);
        CHECK(r->LowerBound >= exact - 1e-3);
        CHECK(std::abs(r->Distance - exact) <= 1e-8);
    };
    // The case a random run found: the bound was 2.7e-10 above.
    check(1.0821257639941926, 1.7257859181556694, 0.85778575348102669, 0.032109189776934777);
    Draws draws(5);
    for (int k = 0; k < 12; ++k) {
        const double p = draws.Within(0.5, 4.0);
        const double q = draws.Within(0.5, 4.0);
        check(p, q, draws.Within(-2.0, 2.0), 0.0);
    }
}
