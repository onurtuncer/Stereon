// SPDX-FileCopyrightText: 2026 Onur Tuncer and Stereon contributors
// SPDX-License-Identifier: MPL-2.0
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

// The completeness of the analytic surface pairs: nothing the two surfaces
// share is missing from a result.
//
// The oracle shares no code with the kernel. It evaluates one surface in long
// double and the other's signed distance, and finds points of the
// intersection as sign changes along a grid of parameter lines. Every such
// point must lie on the result. The pairs are placed at random, almost
// tangent, or with the corner of a requested box almost on the other surface.
//
// Two of the cases below were answered "separate" although the surfaces cut
// each other: a turned cylinder whose axis runs along the plane up to
// rounding, and a cone that a plane touches along a generator.

#include <catch2/catch_test_macros.hpp>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <numbers>
#include <random>
#include <vector>

import Stereon.Intersect;

using namespace Stereon;

namespace {

using Real = long double;
constexpr double pi = std::numbers::pi;
constexpr double turn = 2.0 * pi;

const Context ctx;

/// A vector in long double, for the oracle alone.
struct Vector {
    Real X = 0;
    Real Y = 0;
    Real Z = 0;

    /// The sum.
    friend Vector operator+(const Vector& a, const Vector& b)
    {
        return {a.X + b.X, a.Y + b.Y, a.Z + b.Z};
    }
    /// The difference.
    friend Vector operator-(const Vector& a, const Vector& b)
    {
        return {a.X - b.X, a.Y - b.Y, a.Z - b.Z};
    }
    /// The vector scaled.
    friend Vector operator*(const Real s, const Vector& a) { return {s * a.X, s * a.Y, s * a.Z}; }
};

/// The scalar product.
Real Inner(const Vector& a, const Vector& b)
{
    return a.X * b.X + a.Y * b.Y + a.Z * b.Z;
}

/// The vector product.
Vector Outer(const Vector& a, const Vector& b)
{
    return {a.Y * b.Z - a.Z * b.Y, a.Z * b.X - a.X * b.Z, a.X * b.Y - a.Y * b.X};
}

/// The vector's length.
Real Norm(const Vector& a)
{
    return std::sqrt(Inner(a, a));
}

/// The vector at length one.
Vector Unit(const Vector& a)
{
    return (1 / Norm(a)) * a;
}

/// Draws from std::mt19937_64 alone: the standard distributions differ
/// between libraries.
class Draws {
public:
    /// Draws from this seed on.
    explicit Draws(const std::uint64_t seed)
        : _engine(seed)
    {}

    /// A number in [low, high).
    double Within(const double low, const double high)
    {
        return low + (high - low) * (static_cast<double>(_engine() >> 11U) * 0x1p-53);
    }

    /// An integer below count.
    std::size_t Below(const std::size_t count)
    {
        return static_cast<std::size_t>(_engine() % count);
    }

private:
    std::mt19937_64 _engine;
};

/// The six analytic surfaces.
enum class Kind : std::uint8_t { Plane, Cylinder, Cone, Sphere, Torus, Ellipsoid };

/// A surface as the oracle knows it: its kind, up to three sizes (a cone's
/// second is its half angle), its frame and the requested box.
struct Shape {
    Kind Type = Kind::Plane;
    std::array<double, 3> Size{};
    Vector Origin;
    Vector X;
    Vector Y;
    Vector Z;
    Box2 Box;
};

/// The point of the shape at (u, v), by the kernel's parametrisations.
Vector PointOn(const Shape& s, const Real u, const Real v)
{
    const auto at = [&](const Real x, const Real y, const Real z) {
        return s.Origin + x * s.X + y * s.Y + z * s.Z;
    };
    const Real a = s.Size[0];
    const Real b = s.Size[1];
    const auto round = [&](const Real r, const Real z) {
        return at(r * std::cos(u), r * std::sin(u), z);
    };
    switch (s.Type) {
    case Kind::Plane:
        return at(u, v, 0);
    case Kind::Cylinder:
        return round(a, v);
    case Kind::Cone:
        return round(a + v * std::sin(b), v * std::cos(b));
    case Kind::Sphere:
        return round(a * std::cos(v), a * std::sin(v));
    case Kind::Torus:
        return round(a + b * std::cos(v), b * std::sin(v));
    default:
        return at(a * std::cos(v) * std::cos(u), b * std::cos(v) * std::sin(u),
                  s.Size[2] * std::sin(v));
    }
}

/// The point in the shape's own frame.
Vector Local(const Shape& s, const Vector& p)
{
    const Vector d = p - s.Origin;
    return {Inner(d, s.X), Inner(d, s.Y), Inner(d, s.Z)};
}

/// A function whose zeros are the shape, and near it about the distance.
Real Over(const Shape& s, const Vector& p)
{
    const Vector l = Local(s, p);
    const Real rho = std::hypot(l.X, l.Y);
    const Real a = s.Size[0];
    const Real b = s.Size[1];
    const Real c = s.Size[2];
    switch (s.Type) {
    case Kind::Plane:
        return l.Z;
    case Kind::Cylinder:
        return rho - a;
    case Kind::Cone:
        return rho * std::cos(b) - std::abs(a * std::cos(b) + l.Z * std::sin(b));
    case Kind::Sphere:
        return Norm(l) - a;
    case Kind::Torus:
        return std::hypot(rho - a, l.Z) - b;
    default: {
        const Vector q{l.X / a, l.Y / b, l.Z / c};
        const Vector slope{2 * q.X / a, 2 * q.Y / b, 2 * q.Z / c};
        return (Inner(q, q) - 1) / std::max(Norm(slope), Real{1e-6L});
    }
    }
}

/// The unit normal near the shape, by differences.
Vector NormalOf(const Shape& s, const Vector& p)
{
    const Real h = 1e-6L * (1 + Norm(p));
    const auto slope = [&](const Vector& d) { return Over(s, p + d) - Over(s, p - d); };
    return Unit({slope({h, 0, 0}), slope({0, h, 0}), slope({0, 0, h})});
}

/// The shape's parameters at a point of it.
std::array<Real, 2> ParametersOf(const Shape& s, const Vector& p)
{
    const Vector l = Local(s, p);
    const Real angle = std::atan2(l.Y, l.X);
    const auto sine = [](const Real x) { return std::asin(std::clamp(x, Real{-1}, Real{1})); };
    switch (s.Type) {
    case Kind::Plane:
        return {l.X, l.Y};
    case Kind::Cylinder:
        return {angle, l.Z};
    case Kind::Cone: {
        const Real v = l.Z / std::cos(Real{s.Size[1]});
        const bool beyond = s.Size[0] + v * std::sin(Real{s.Size[1]}) < 0;
        return {beyond ? std::atan2(-l.Y, -l.X) : angle, v};
    }
    case Kind::Sphere:
        return {angle, sine(l.Z / s.Size[0])};
    case Kind::Torus:
        return {angle, std::atan2(l.Z, std::hypot(l.X, l.Y) - s.Size[0])};
    default:
        return {std::atan2(l.Y / s.Size[1], l.X / s.Size[0]), sine(l.Z / s.Size[2])};
    }
}

/// Whether x lies inside the range by a margin, an angle up to whole turns.
bool WellInside(const Real x, const Interval& range, const bool angle)
{
    constexpr Real margin = 1e-3L;
    if (angle && Width(range) >= turn) {
        return true;
    }
    for (int k = angle ? -2 : 0; k <= (angle ? 2 : 0); ++k) {
        const Real at = x + k * 2 * std::numbers::pi_v<Real>;
        if (at >= range.GetLower() + margin && at <= range.GetUpper() - margin) {
            return true;
        }
    }
    return false;
}

/// Whether a point of the shape lies well inside its requested box.
bool InBox(const Shape& s, const Vector& p)
{
    const std::array<Real, 2> uv = ParametersOf(s, p);
    return WellInside(uv[0], s.Box.X, s.Type != Kind::Plane) &&
           WellInside(uv[1], s.Box.Y, s.Type == Kind::Torus);
}

/// The kernel's surface. The oracle's frame takes the rounded values.
Surface Built(Shape& s)
{
    const Point3 o{static_cast<double>(s.Origin.X), static_cast<double>(s.Origin.Y),
                   static_cast<double>(s.Origin.Z)};
    const Vec3 x{static_cast<double>(s.X.X), static_cast<double>(s.X.Y),
                 static_cast<double>(s.X.Z)};
    const Vec3 y{static_cast<double>(s.Y.X), static_cast<double>(s.Y.Y),
                 static_cast<double>(s.Y.Z)};
    s.Origin = {o.X, o.Y, o.Z};
    s.X = {x.X, x.Y, x.Z};
    s.Y = {y.X, y.Y, y.Z};
    s.Z = Outer(s.X, s.Y);
    const auto& [a, b, c] = s.Size;
    switch (s.Type) {
    case Kind::Plane:
        return Surface{Plane{o, x, y}};
    case Kind::Cylinder:
        return Surface{Cylinder{o, a, x, y}};
    case Kind::Cone:
        return Surface{Cone{o, a, b, x, y}};
    case Kind::Sphere:
        return Surface{Sphere{o, a, x, y}};
    case Kind::Torus:
        return Surface{Torus{o, a, b, x, y}};
    default:
        return Surface{Ellipsoid{o, a, b, c, x, y}};
    }
}

/// A random unit vector.
Vector Direction(Draws& draws)
{
    const double z = draws.Within(-1.0, 1.0);
    const double angle = draws.Within(0.0, turn);
    const double r = std::sqrt(1.0 - z * z);
    return {r * std::cos(angle), r * std::sin(angle), z};
}

/// A part of the range, a seventh to a half of it.
Interval PartOf(Draws& draws, const Interval& range)
{
    const double low = range.GetLower() + Width(range) * draws.Within(0.0, 0.5);
    return {low, low + Width(range) * draws.Within(0.15, 0.5)};
}

/// The whole box of a kind: lengths three times the size either way.
Box2 WholeBox(const Kind type, const double size)
{
    const Interval length{-3.0 * size, 3.0 * size};
    const Interval angle{0.0, turn};
    switch (type) {
    case Kind::Plane:
        return {length, length};
    case Kind::Cylinder:
    case Kind::Cone:
        return {angle, length};
    case Kind::Torus:
        return {angle, angle};
    default:
        return {angle, Interval{-pi / 2.0, pi / 2.0}};
    }
}

/// A random shape of a size between 0.3 and 10 near the origin, over its
/// whole box or a part.
Shape RandomShape(Draws& draws)
{
    Shape s;
    s.Type = static_cast<Kind>(draws.Below(6));
    const double size = std::pow(10.0, draws.Within(-0.5, 1.0));
    s.Size = {size, size * draws.Within(0.4, 2.0), size * draws.Within(0.4, 2.0)};
    if (s.Type == Kind::Cone) {
        s.Size[1] = draws.Within(0.1, 1.3);
    }
    if (s.Type == Kind::Torus) {
        s.Size[1] = size * draws.Within(0.15, 0.9);
    }
    s.Z = Direction(draws);
    s.X = Unit(Outer(s.Z, Direction(draws)));
    s.Y = Outer(s.Z, s.X);
    s.Origin = {draws.Within(-4.0, 4.0), draws.Within(-4.0, 4.0), draws.Within(-4.0, 4.0)};
    s.Box = WholeBox(s.Type, size);
    if (draws.Below(3) == 0) {
        s.Box = {PartOf(draws, s.Box.X), PartOf(draws, s.Box.Y)};
    }
    return s;
}

/// How a pair is placed.
enum class Placing : std::uint8_t { Random, Tangent, Corner };

/// A pair, and the parameters on the first shape where they were brought
/// together.
struct Pair {
    Shape A;
    Shape B;
    std::array<Real, 2> Near{};
    Placing How = Placing::Random;
};

/// Turns and moves b so that its point q with normal nb comes to p on a
/// shape with normal na, `gap` past it.
void Press(Draws& draws, Shape& b, const Vector& q, const Vector& nb, const Vector& p,
           const Vector& na, const double gap)
{
    const Vector b1 = Unit(Outer(nb, Direction(draws)));
    const Vector b2 = Outer(nb, b1);
    const Vector a1 = Unit(Outer(na, Direction(draws)));
    const Vector a2 = Outer(na, a1);
    const auto turned = [&](const Vector& w) {
        return Inner(w, nb) * na + Inner(w, b1) * a1 + Inner(w, b2) * a2;
    };
    b.X = turned(b.X);
    b.Y = turned(b.Y);
    b.Origin = p + Real{gap} * na + turned(b.Origin - q);
}

/// A random pair: as they fall, tangent up to a gap of 1e-9 to 0.03, or with
/// a corner of the first one's box on the second up to such a gap.
Pair RandomPair(Draws& draws)
{
    Pair pair{RandomShape(draws), RandomShape(draws), {}, static_cast<Placing>(draws.Below(3))};
    Shape& a = pair.A;
    Shape& b = pair.B;
    const auto within = [&](const Interval& i) { return draws.Within(i.GetLower(), i.GetUpper()); };
    const auto end = [&](const Interval& i) {
        return draws.Below(2) == 0 ? i.GetLower() : i.GetUpper();
    };
    pair.Near = {within(a.Box.X), within(a.Box.Y)};
    const Vector q = PointOn(b, within(b.Box.X), within(b.Box.Y));
    const double size = draws.Below(5) == 0 ? 0.0 : std::pow(10.0, draws.Within(-9.0, -1.5));
    const double gap = draws.Below(2) == 0 ? size : -size;
    if (pair.How == Placing::Tangent) {
        const Vector p = PointOn(a, pair.Near[0], pair.Near[1]);
        const Real side = draws.Below(2) == 0 ? 1 : -1;
        Press(draws, b, q, side * NormalOf(b, q), p, NormalOf(a, p), gap);
    } else if (pair.How == Placing::Corner) {
        pair.Near = {end(a.Box.X), end(a.Box.Y)};
        const Vector p = PointOn(a, pair.Near[0], pair.Near[1]);
        b.Origin = b.Origin + (p - q) + Real{gap} * NormalOf(b, q);
    }
    return pair;
}

/// A point of the intersection, and the sine of the angle the surfaces cross
/// at there: a curve within the resolution of both may be that much over the
/// sine away.
struct Witness {
    Point3 At;
    double Sine;
};

/// Adds the crossing between two parameter pairs of `a` where b's function
/// changes sign, by bisection, if it lies well inside b's box. A change of
/// sign within rounding is no evidence.
void AddCrossing(std::vector<Witness>& witnesses, const Pair& pair, const std::array<Real, 2>& from,
                 const std::array<Real, 2>& to)
{
    const auto point = [&](const Real t) {
        return PointOn(pair.A, from[0] + t * (to[0] - from[0]), from[1] + t * (to[1] - from[1]));
    };
    const Real first = Over(pair.B, point(0));
    const Real last = Over(pair.B, point(1));
    if ((first > 0) == (last > 0) || std::min(std::abs(first), std::abs(last)) < 1e-12L) {
        return;
    }
    Real low = 0;
    Real high = 1;
    for (int k = 0; k < 64; ++k) {
        const Real middle = (low + high) / 2;
        ((Over(pair.B, point(middle)) > 0) == (first > 0) ? low : high) = middle;
    }
    const Vector p = point(low);
    if (std::abs(Over(pair.B, p)) > 1e-10L || !InBox(pair.B, p)) {
        return;
    }
    const Real sine = Norm(Outer(NormalOf(pair.A, p), NormalOf(pair.B, p)));
    witnesses.push_back(
        {Point3{static_cast<double>(p.X), static_cast<double>(p.Y), static_cast<double>(p.Z)},
         static_cast<double>(sine)});
}

/// The crossings along a grid of parameter lines, and along rays from where
/// the surfaces were brought together, which find a small loop.
std::vector<Witness> Witnesses(const Pair& pair)
{
    constexpr int count = 30;
    std::vector<Witness> witnesses;
    const Box2& box = pair.A.Box;
    const auto on = [](const Interval& i, const int k) {
        return i.GetLower() + (Real{i.GetUpper()} - i.GetLower()) * k / count;
    };
    for (int i = 0; i <= count; ++i) {
        for (int j = 0; j < count; ++j) {
            AddCrossing(witnesses, pair, {on(box.X, i), on(box.Y, j)},
                        {on(box.X, i), on(box.Y, j + 1)});
            AddCrossing(witnesses, pair, {on(box.X, j), on(box.Y, i)},
                        {on(box.X, j + 1), on(box.Y, i)});
        }
    }
    const auto held = [](const Real x, const Interval& i) {
        return std::clamp(x, Real{i.GetLower()}, Real{i.GetUpper()});
    };
    for (int k = 0; pair.How == Placing::Tangent && k < 8; ++k) {
        const Real angle = k * std::numbers::pi_v<Real> / 4 + 0.1L;
        for (const Real reach : {1e-3L, 1e-2L, 5e-2L}) {
            AddCrossing(witnesses, pair, pair.Near,
                        {held(pair.Near[0] + reach * std::cos(angle), box.X),
                         held(pair.Near[1] + reach * std::sin(angle), box.Y)});
        }
    }
    return witnesses;
}

/// The distance from a point to a branch: the nearest of 400 samples, then
/// the stretch on either side of it searched by thirds. A closed branch's
/// ends are one point, so at an end both stretches are searched.
double DistanceTo(const IntersectionBranch& branch, const Point3& p)
{
    constexpr int count = 400;
    const double low = branch.Range.GetLower();
    const double step = Width(branch.Range) / count;
    const auto distance = [&](const double t) { return Distance(Eval(branch.Curve3d, t), p); };
    const auto sample = [&](const int i) {
        return i == count ? branch.Range.GetUpper() : low + i * step;
    };
    int nearest = 0;
    double least = distance(sample(0));
    for (int i = 1; i <= count; ++i) {
        const double d = distance(sample(i));
        nearest = d < least ? i : nearest;
        least = std::min(least, d);
    }
    const auto search = [&](double a, double b) {
        for (int k = 0; k < 50; ++k) {
            const double first = a + (b - a) / 3.0;
            const double second = b - (b - a) / 3.0;
            const bool left = distance(first) < distance(second);
            (left ? b : a) = left ? second : first;
        }
        return distance(0.5 * (a + b));
    };
    if (nearest == 0 || nearest == count) {
        return std::min(search(sample(0), sample(1)), search(sample(count - 1), sample(count)));
    }
    return search(sample(nearest - 1), sample(nearest + 1));
}

/// Whether the result has a branch or a point where the witness is. A
/// point's bound is not allowed for: a point may not stand for a curve. A
/// touch declared along a curve stands for both sides of it.
bool Covers(const SurfaceSurfaceIntersection& result, const Witness& witness)
{
    const double allowed = 4.0 * ctx.GetResolution() / std::max(witness.Sine, 1e-3);
    return std::ranges::any_of(result.Points,
                               [&](const IntersectionPoint& p) {
                                   return Distance(p.Position, witness.At) <= allowed;
                               }) ||
           std::ranges::any_of(result.Branches, [&](const IntersectionBranch& b) {
               return DistanceTo(b, witness.At) <= allowed;
           });
}

/// Random pairs of one seed: where the kernel answers, every witness is on
/// the result. A refusal is no wrong answer, but most answer.
void CheckCases(const std::uint64_t seed, const int count)
{
    CAPTURE(seed);
    Draws draws(seed);
    int answered = 0;
    for (int k = 0; k < count; ++k) {
        CAPTURE(k);
        Pair pair = RandomPair(draws);
        const Surface a = Built(pair.A);
        const Surface b = Built(pair.B);
        const auto result = k % 2 == 0 ? Intersect(a, pair.A.Box, b, pair.B.Box, ctx)
                                       : Intersect(b, pair.B.Box, a, pair.A.Box, ctx);
        answered += result ? 1 : 0;
        if (!result || !result->Overlaps.empty()) {
            continue;
        }
        const std::vector<Witness> witnesses = Witnesses(pair);
        const auto lost =
            std::ranges::count_if(witnesses, [&](const Witness& w) { return !Covers(*result, w); });
        INFO("kinds " << static_cast<int>(pair.A.Type) << " and " << static_cast<int>(pair.B.Type)
                      << ", placing " << static_cast<int>(pair.How) << ", " << witnesses.size()
                      << " witnesses, " << result->Branches.size() << " branches, "
                      << result->Points.size() << " points");
        CHECK(lost == 0);
    }
    CHECK(answered > count / 2);
}

/// A kernel vector.
Vec3 Rounded(const Vector& a)
{
    return {static_cast<double>(a.X), static_cast<double>(a.Y), static_cast<double>(a.Z)};
}

/// Checks that a plane at `tilt` to the axis of a turned cylinder, at part
/// of its radius from the axis, cuts it in two long branches, in both orders.
void CheckTwoRulings(Draws& draws, const double tilt)
{
    const Vector axis = Direction(draws);
    const Vector f = Unit(Outer(axis, Direction(draws)));
    const Vector h = Outer(axis, f);
    const double radius = draws.Within(0.5, 8.0);
    const Real angle = draws.Within(0.0, turn);
    const Vec3 x = Rounded(std::cos(angle) * f + std::sin(angle) * h);
    const Vec3 y = Rounded(std::cos(angle) * h - std::sin(angle) * f);
    const Point3 o{draws.Within(-20.0, 20.0), draws.Within(-20.0, 20.0), draws.Within(-20.0, 20.0)};
    const Vector normal = std::cos(Real{tilt}) * f + std::sin(Real{tilt}) * axis;
    const Vector across = Unit(Outer(normal, Direction(draws)));
    const double height = radius * draws.Within(-0.9, 0.9);
    const Surface cylinder{Cylinder{o, radius, x, y}};
    const Surface plane{
        Plane{o + height * Rounded(normal), Rounded(across), Rounded(Outer(normal, across))}};
    const Box2 around{Interval{0.0, turn}, Interval{-10.0, 10.0}};
    const Box2 wide{Interval{-60.0, 60.0}, Interval{-60.0, 60.0}};
    const double apart = std::sqrt(radius * radius - height * height);
    for (const bool exchanged : {false, true}) {
        CAPTURE(tilt, exchanged, radius, height);
        const auto result = exchanged ? Intersect(cylinder, around, plane, wide, ctx)
                                      : Intersect(plane, wide, cylinder, around, ctx);
        REQUIRE(result);
        CHECK(result->Points.empty());
        // A seam of the cylinder may cut a slanted branch.
        REQUIRE(result->Branches.size() >= 2);
        for (const double side : {-1.0, 1.0}) {
            for (const double along : {-9.0, 0.0, 9.0}) {
                const Witness w{o + height * Rounded(f) + side * apart * Rounded(h) +
                                    along * Rounded(axis),
                                1.0};
                CHECK(Covers(*result, w));
            }
        }
    }
}

} // namespace

/// Random pairs, few enough for every pull request.
TEST_CASE("analytic pairs: every point an independent evaluator finds is on the result",
          "[intersect][analytic][oracle]")
{
    for (std::uint64_t seed = 1; seed <= 2; ++seed) {
        CheckCases(seed, 24);
    }
}

/// The same over 3,000 pairs, in the weekly Robustness job.
TEST_CASE("analytic pairs: the independent evaluator over many seeds",
          "[.][exhaustive][intersect][analytic][oracle]")
{
    for (std::uint64_t seed = 101; seed <= 200; ++seed) {
        CheckCases(seed, 30);
    }
}

/// The cylinder turned at random, so that its axis lies along the plane only
/// up to rounding: answered "separate" one time in five before.
TEST_CASE("a plane along a turned cylinder's axis, exactly or up to rounding, cuts two rulings",
          "[intersect][analytic][regression]")
{
    Draws draws(7);
    for (int k = 0; k < 40; ++k) {
        for (const double tilt : {0.0, 1e-15, 1e-13, 1e-9}) {
            CheckTwoRulings(draws, tilt);
        }
    }
}

/// The generator lies on the side the plane's normal decides; the opposite one
/// was taken for half of the normals.
TEST_CASE("a plane touching a cone along a generator, whichever way its normal points",
          "[intersect][analytic][regression]")
{
    const double angle = pi / 6.0;
    const Vec3 x{1.0, 0.0, 0.0};
    const Vec3 y{0.0, 1.0, 0.0};
    const Vec3 along{std::sin(angle), 0.0, std::cos(angle)};
    const Surface cone{Cone{Point3{}, 1.0, angle, x, y}};
    const Point3 touch{1.0, 0.0, 0.0};
    // The generator at u = 0, inside a box that leaves out its opposite, and
    // outside one that holds the opposite alone.
    const Interval height{-0.5, 2.0};
    const Box2 wide{Interval{-5.0, 5.0}, Interval{-5.0, 5.0}};
    for (const bool flipped : {false, true}) {
        CAPTURE(flipped);
        const Surface plane{flipped ? Plane{touch, along, y} : Plane{touch, y, along}};
        const auto here = Intersect(cone, {Interval{-1.0, 1.0}, height}, plane, wide, ctx);
        REQUIRE(here);
        REQUIRE(here->Branches.size() == 1);
        CHECK(here->Branches.front().Contact == ContactType::Tangential);
        CHECK(DistanceTo(here->Branches.front(), touch) <= 1e-9);
        const auto there = Intersect(cone, {Interval{2.0, 4.0}, height}, plane, wide, ctx);
        REQUIRE(there);
        CHECK(there->Branches.empty());
        CHECK(there->Points.empty());
    }
}

/// The apex is within the tolerance of the plane, the meeting far from it.
TEST_CASE("a plane near a cone's apex and all but along a generator is not the apex alone",
          "[intersect][analytic][regression]")
{
    const double angle = pi / 6.0;
    const Vec3 x{1.0, 0.0, 0.0};
    const Vec3 y{0.0, 1.0, 0.0};
    const Surface cone{Cone{Point3{}, 1.0, angle, x, y}};
    // Turned by 1e-9 off the generator and 1e-7 inside the cone.
    const double turned = angle + 1e-9;
    const Vec3 along{std::sin(turned), 0.0, std::cos(turned)};
    const Point3 inside{1.0 - 1e-7, 0.0, 0.0};
    const Surface plane{Plane{inside, along, y}};
    const auto result = Intersect(cone, {Interval{0.0, turn}, Interval{-0.5, 2.0}}, plane,
                                  {Interval{-5.0, 5.0}, Interval{-5.0, 5.0}}, ctx);
    REQUIRE(result);
    REQUIRE(result->Branches.size() == 1);
    CHECK(DistanceTo(result->Branches.front(), Point3{1.0, 0.0, 0.0}) <= ctx.GetResolution());
}
