// SPDX-FileCopyrightText: 2026 Onur Tuncer and Stereon contributors
// SPDX-License-Identifier: MPL-2.0
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

// The completeness of the B-spline search, and meetings in one point.
//
// The oracle shares no code with the search: it evaluates a patch by the
// Cox-de Boor recursion in long double, and finds points of the
// intersection with a plane patch as sign changes of the height over the
// plane along a grid of parameter lines. Every such point must lie on the
// result. Planes are placed at a random height, just beneath the height's
// maximum (a small loop) and just past a corner (a sliver).
//
// Where two patches meet only at a corner, the result is a point of contact:
// an empty result claims a separation (ADR-0029), and was returned.

#include <catch2/catch_test_macros.hpp>

#include <algorithm>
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

const Context ctx;
const Interval unit{0.0, 1.0};
const Box2 whole{unit, unit};

/// The bilinear patch with these corners: (0, 0), (0, 1), (1, 0), (1, 1).
BSplineSurface Bilinear(const Point3& a, const Point3& b, const Point3& c, const Point3& d)
{
    const std::vector<double> knots{0.0, 0.0, 1.0, 1.0};
    return {1, 1, knots, knots, {a, b, c, d}, {}};
}

/// The non-zero basis functions' sum over poles in one direction, by the
/// defining recursion: N_{i,p}(t) for t in the knot interval `span`.
Real Basis(const std::vector<double>& knots, const std::size_t i, const std::size_t p, const Real t,
           const std::size_t span)
{
    if (p == 0) {
        return i == span ? 1 : 0;
    }
    const Real rise = Real{knots[i + p]} - knots[i];
    const Real fall = Real{knots[i + p + 1]} - knots[i + 1];
    const Real first = rise > 0 ? (t - knots[i]) / rise * Basis(knots, i, p - 1, t, span) : 0;
    const Real second =
        fall > 0 ? (knots[i + p + 1] - t) / fall * Basis(knots, i + 1, p - 1, t, span) : 0;
    return first + second;
}

/// The interval of positive length that holds t, the last one at the end.
std::size_t SpanOf(const std::vector<double>& knots, const std::size_t p, const Real t)
{
    std::size_t span = p;
    for (std::size_t k = p; k + p + 1 < knots.size(); ++k) {
        if (knots[k] < knots[k + 1] && t >= knots[k]) {
            span = k;
        }
    }
    return span;
}

/// The patch at (u, v), rounded to a kernel point at the end only.
Point3 Evaluate(const BSplineSurface& s, const Real u, const Real v)
{
    const auto p = static_cast<std::size_t>(s.DegreeU);
    const auto q = static_cast<std::size_t>(s.DegreeV);
    const std::size_t countV = s.KnotsV.size() - q - 1;
    const std::size_t spanU = SpanOf(s.KnotsU, p, u);
    const std::size_t spanV = SpanOf(s.KnotsV, q, v);
    Real x = 0;
    Real y = 0;
    Real z = 0;
    Real weight = 0;
    for (std::size_t i = spanU - p; i <= spanU; ++i) {
        const Real alongU = Basis(s.KnotsU, i, p, u, spanU);
        for (std::size_t j = spanV - q; j <= spanV; ++j) {
            const std::size_t k = i * countV + j;
            const Real b =
                alongU * Basis(s.KnotsV, j, q, v, spanV) * (s.Weights.empty() ? 1.0 : s.Weights[k]);
            x += b * s.Poles[k].X;
            y += b * s.Poles[k].Y;
            z += b * s.Poles[k].Z;
            weight += b;
        }
    }
    return {static_cast<double>(x / weight), static_cast<double>(y / weight),
            static_cast<double>(z / weight)};
}

/// Draws that are the same on every platform.
class Draws {
public:
    /// A sequence of its own per seed.
    explicit Draws(const std::uint64_t seed)
        : m_Engine(seed)
    {}

    /// Evenly from [low, high).
    double Within(const double low, const double high)
    {
        return low + (high - low) * (static_cast<double>(m_Engine() >> 11U) * 0x1p-53);
    }

    /// An index below `count`.
    std::size_t Below(const std::size_t count)
    {
        return static_cast<std::size_t>(m_Engine() % count);
    }

private:
    std::mt19937_64 m_Engine;
};

/// Clamped knots over [0, 1] with simple inner knots.
std::vector<double> Knots(Draws& draws, const std::size_t degree, const std::size_t pieces)
{
    std::vector<double> knots(degree + 1, 0.0);
    for (std::size_t i = 1; i < pieces; ++i) {
        knots.push_back((static_cast<double>(i) + draws.Within(-0.25, 0.25)) /
                        static_cast<double>(pieces));
    }
    knots.insert(knots.end(), degree + 1, 1.0);
    return knots;
}

/// The i-th pole's place along one direction, its knots' average.
double Place(const std::vector<double>& knots, const std::size_t degree, const std::size_t i)
{
    double sum = 0.0;
    for (std::size_t j = 1; j <= degree; ++j) {
        sum += knots[i + j];
    }
    return sum / static_cast<double>(degree);
}

/// A curved patch over the unit square, rational half the time.
BSplineSurface RandomPatch(Draws& draws)
{
    BSplineSurface s;
    const std::size_t p = 1 + draws.Below(3);
    const std::size_t q = 1 + draws.Below(3);
    s.DegreeU = static_cast<int>(p);
    s.DegreeV = static_cast<int>(q);
    s.KnotsU = Knots(draws, p, 1 + draws.Below(3));
    s.KnotsV = Knots(draws, q, 1 + draws.Below(3));
    const double height = draws.Within(0.05, 0.4);
    const bool rational = draws.Below(2) == 0;
    for (std::size_t i = 0; i + p + 1 < s.KnotsU.size(); ++i) {
        for (std::size_t j = 0; j + q + 1 < s.KnotsV.size(); ++j) {
            s.Poles.push_back(
                {Place(s.KnotsU, p, i), Place(s.KnotsV, q, j), draws.Within(-height, height)});
            if (rational) {
                s.Weights.push_back(draws.Within(0.4, 2.5));
            }
        }
    }
    return s;
}

/// The plane z = Height + SlopeX (x - 1/2) + SlopeY (y - 1/2).
struct Level {
    double SlopeX;
    double SlopeY;
    double Height;

    /// How far a point lies above the plane, along z.
    [[nodiscard]] double Over(const Point3& p) const
    {
        return p.Z - SlopeX * (p.X - 0.5) - SlopeY * (p.Y - 0.5) - Height;
    }

    /// A patch of the plane well past the unit square.
    [[nodiscard]] BSplineSurface Patch() const
    {
        const auto at = [&](const double x, const double y) {
            return Point3{x, y, Height + SlopeX * (x - 0.5) + SlopeY * (y - 0.5)};
        };
        return Bilinear(at(-0.6, -0.6), at(-0.6, 1.6), at(1.6, -0.6), at(1.6, 1.6));
    }
};

/// A parameter pair of the oracle's.
struct Parameters {
    Real U;
    Real V;
};

/// The parameters of the height's maximum, from the grid's best by steps
/// halved until they are below 1e-10.
Parameters Highest(const BSplineSurface& s, const Level& level)
{
    Parameters best{0, 0};
    double value = level.Over(Evaluate(s, 0, 0));
    const auto attempt = [&](const Real u, const Real v) {
        const Parameters at{std::clamp(u, Real{0}, Real{1}), std::clamp(v, Real{0}, Real{1})};
        const double h = level.Over(Evaluate(s, at.U, at.V));
        const bool higher = h > value;
        if (higher) {
            best = at;
            value = h;
        }
        return higher;
    };
    for (int i = 0; i <= 24; ++i) {
        for (int j = 0; j <= 24; ++j) {
            attempt(Real(i) / 24, Real(j) / 24);
        }
    }
    for (Real h = Real{1} / 24; h > 1e-10L;) {
        const Parameters at = best;
        const bool moved = attempt(at.U + h, at.V) || attempt(at.U - h, at.V) ||
                           attempt(at.U, at.V + h) || attempt(at.U, at.V - h);
        h = moved ? h : h / 2;
    }
    return best;
}

/// The plane through the patch: at a random height, just beneath the height's
/// maximum, or just past a corner, by 1e-10 to 1e-2; `from` is a point of the
/// part cut off.
Level RandomLevel(Draws& draws, const BSplineSurface& s, Parameters& from)
{
    Level level{draws.Within(-0.3, 0.3), draws.Within(-0.3, 0.3), 0.0};
    const std::size_t kind = draws.Below(3);
    from = {draws.Within(0.1, 0.9), draws.Within(0.1, 0.9)};
    if (kind == 0) {
        level.Height = level.Over(Evaluate(s, from.U, from.V));
        return level;
    }
    from = kind == 1
               ? Highest(s, level)
               : Parameters{static_cast<Real>(draws.Below(2)), static_cast<Real>(draws.Below(2))};
    level.Height =
        level.Over(Evaluate(s, from.U, from.V)) - std::pow(10.0, draws.Within(-10.0, -2.0));
    return level;
}

/// A point of the intersection, and the sine of the angle the surfaces cross
/// at there: a curve within the resolution of both surfaces may be that much
/// over the sine away.
struct Witness {
    Point3 At;
    double Sine;
};

/// The patch's unit normal by differences.
Vec3 NormalAt(const BSplineSurface& s, const Parameters& at)
{
    const Real h = 1e-5L;
    const Real u = std::clamp(at.U, h, 1 - h);
    const Real v = std::clamp(at.V, h, 1 - h);
    return Normalized(Cross(Evaluate(s, u + h, v) - Evaluate(s, u - h, v),
                            Evaluate(s, u, v + h) - Evaluate(s, u, v - h)));
}

/// Adds the crossing between two parameter pairs where the height changes
/// sign, by bisection.
void AddCrossing(std::vector<Witness>& witnesses, const BSplineSurface& s, const Level& level,
                 const Parameters& a, const Parameters& b)
{
    const auto at = [&](const Real t) {
        return Parameters{a.U + t * (b.U - a.U), a.V + t * (b.V - a.V)};
    };
    const auto above = [&](const Real t) {
        const Parameters p = at(t);
        return level.Over(Evaluate(s, p.U, p.V)) > 0.0;
    };
    const bool start = above(0);
    if (start == above(1)) {
        return;
    }
    Real low = 0;
    Real high = 1;
    for (int k = 0; k < 60; ++k) {
        const Real middle = (low + high) / 2;
        (above(middle) == start ? low : high) = middle;
    }
    const Parameters p = at(low);
    const Vec3 plane = Normalized(Vec3{-level.SlopeX, -level.SlopeY, 1.0});
    witnesses.push_back({Evaluate(s, p.U, p.V), Length(Cross(NormalAt(s, p), plane))});
}

/// The crossings along a grid of parameter lines, and along rays from
/// `from`, which find a loop or a sliver smaller than the grid's cells.
std::vector<Witness> Witnesses(const BSplineSurface& s, const Level& level, const Parameters& from)
{
    constexpr int count = 24;
    std::vector<Witness> witnesses;
    const auto add = [&](const Parameters& a, const Parameters& b) {
        AddCrossing(witnesses, s, level, a, b);
    };
    for (int i = 0; i <= count; ++i) {
        for (int j = 0; j < count; ++j) {
            const Real along = Real(i) / count;
            const Real low = Real(j) / count;
            const Real high = Real(j + 1) / count;
            add({along, low}, {along, high});
            add({low, along}, {high, along});
        }
    }
    for (int k = 0; k < 8; ++k) {
        const Real angle = k * std::numbers::pi_v<Real> / 4;
        add(from, {std::clamp(from.U + std::cos(angle) / 20, Real{0}, Real{1}),
                   std::clamp(from.V + std::sin(angle) / 20, Real{0}, Real{1})});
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
    for (int i = 1; i <= count; ++i) {
        nearest = distance(sample(i)) < distance(sample(nearest)) ? i : nearest;
    }
    const auto search = [&](double a, double b) {
        for (int k = 0; k < 60; ++k) {
            const double first = a + (b - a) / 3.0;
            const double second = b - (b - a) / 3.0;
            (distance(first) < distance(second) ? b : a) =
                distance(first) < distance(second) ? second : first;
        }
        return distance(0.5 * (a + b));
    };
    if (nearest == 0 || nearest == count) {
        return std::min(search(sample(0), sample(1)), search(sample(count - 1), sample(count)));
    }
    return search(sample(nearest - 1), sample(nearest + 1));
}

/// Whether the result has a branch or a point where the witness is.
bool Covers(const SurfaceSurfaceIntersection& result, const Witness& witness)
{
    const double allowed = 3.0 * ctx.GetResolution() / std::max(witness.Sine, 1e-2);
    return std::ranges::any_of(result.Points,
                               [&](const IntersectionPoint& p) {
                                   return Distance(p.Position, witness.At) <= allowed + p.Bound;
                               }) ||
           std::ranges::any_of(result.Branches, [&](const IntersectionBranch& b) {
               return DistanceTo(b, witness.At) <= allowed;
           });
}

/// Random patches and planes of one seed: where the search answers, every
/// witness is on the result. A refusal is no wrong answer, but most answer.
void CheckCases(const std::uint64_t seed, const int count)
{
    CAPTURE(seed);
    Draws draws(seed);
    int answered = 0;
    for (int k = 0; k < count; ++k) {
        CAPTURE(k);
        const BSplineSurface patch = RandomPatch(draws);
        Parameters from{};
        const Level level = RandomLevel(draws, patch, from);
        const Surface a{patch};
        const Surface b{level.Patch()};
        const auto result =
            k % 2 == 0 ? Intersect(a, whole, b, whole, ctx) : Intersect(b, whole, a, whole, ctx);
        if (!result) {
            continue;
        }
        ++answered;
        const std::vector<Witness> witnesses = Witnesses(patch, level, from);
        const auto lost =
            std::ranges::count_if(witnesses, [&](const Witness& w) { return !Covers(*result, w); });
        INFO(witnesses.size() << " witnesses, " << result->Branches.size() << " branches, "
                              << result->Points.size() << " points");
        CHECK(lost == 0);
    }
    CHECK(answered > count / 2);
}

/// Checks that the two meet in one point of contact, at `at`, both ways.
void CheckPoint(const Surface& a, const Box2& domainA, const Surface& b, const Box2& domainB,
                const Point3& at)
{
    for (const bool exchanged : {false, true}) {
        CAPTURE(exchanged);
        const auto result = exchanged ? Intersect(b, domainB, a, domainA, ctx)
                                      : Intersect(a, domainA, b, domainB, ctx);
        REQUIRE(result);
        CHECK(result->Branches.empty());
        CHECK(result->Overlaps.empty());
        REQUIRE(result->Points.size() == 1);
        const IntersectionPoint& p = result->Points.front();
        CHECK(Distance(p.Position, at) <= 1e-9 + p.Bound);
        CHECK(p.Bound <= ctx.GetResolution());
        CHECK(Distance(Eval(exchanged ? b : a, p.OnA), p.Position) <= ctx.GetResolution());
        CHECK(Distance(Eval(exchanged ? a : b, p.OnB), p.Position) <= ctx.GetResolution());
    }
}

const Surface square{Bilinear({0.0, 0.0, 0.0}, {0.0, 1.0, 0.0}, {1.0, 0.0, 0.0}, {1.0, 1.0, 0.0})};

} // namespace

/// Fixed seeds, on every pull request.
TEST_CASE("no piece of a B-spline intersection is lost", "[intersect][nurbs-ssi][oracle]")
{
    for (const std::uint64_t seed : {1U, 2U}) {
        CheckCases(seed, 16);
    }
}

/// New seeds and many more cases, in the weekly robustness run.
TEST_CASE("no piece of a B-spline intersection is lost, at length",
          "[.][exhaustive][intersect][nurbs-ssi][oracle]")
{
    std::random_device device;
    for (int round = 0; round < 30; ++round) {
        CheckCases(device(), 100);
    }
}

/// A corner standing on the other patch, on a wall through it, and two
/// patches that share a corner: one point each, where the result was empty.
TEST_CASE("B-splines that meet only at a corner meet in a point",
          "[intersect][nurbs-ssi][regression]")
{
    CheckPoint(
        square, whole,
        Surface{Bilinear({0.5, 0.5, 0.0}, {0.9, 0.5, 0.6}, {0.5, 0.9, 0.6}, {0.9, 0.9, 1.2})},
        whole, {0.5, 0.5, 0.0});
    CheckPoint(
        square, whole,
        Surface{Bilinear({2.0, -2.0, -1.0}, {2.0, -2.0, 1.0}, {-2.0, 2.0, -1.0}, {-2.0, 2.0, 1.0})},
        whole, {0.0, 0.0, 0.0});
    CheckPoint(
        square, whole,
        Surface{Bilinear({1.0, 1.0, 0.0}, {1.0, 2.0, 0.3}, {2.0, 1.0, 0.4}, {2.0, 2.0, 0.5})},
        whole, {1.0, 1.0, 0.0});
}

/// The same against analytic surfaces, whose trace leaves the corner to the
/// B-spline search.
TEST_CASE("a B-spline corner on an analytic surface is a point",
          "[intersect][nurbs-ssi][regression]")
{
    const Vec3 x{1.0, 0.0, 0.0};
    const Vec3 y{0.0, 1.0, 0.0};
    const Vec3 z{0.0, 0.0, 1.0};
    const Surface wedge{
        Bilinear({1.0, 0.0, 0.0}, {1.5, 0.6, 0.1}, {1.5, -0.6, 0.1}, {2.0, 0.0, 0.2})};
    const Interval wide{-2.0, 2.0};
    CheckPoint(wedge, whole, Surface{Plane{{1.0, 0.0, 0.0}, y, z}}, {wide, wide}, {1.0, 0.0, 0.0});
    CheckPoint(wedge, whole, Surface{Cylinder{{0.0, 0.0, -1.0}, 1.0, x, y}},
               {Interval{-3.0, 3.0}, Interval{0.0, 2.0}}, {1.0, 0.0, 0.0});
}

/// A wall moved through the corner: apart before it, a point while the
/// piece cut off is shorter than the join, a branch after.
TEST_CASE("a sliver at a B-spline's corner is a point, then a branch",
          "[intersect][nurbs-ssi][regression]")
{
    const auto wall = [](const double c) {
        return Surface{Bilinear({c + 2.0, -2.0, -1.0}, {c + 2.0, -2.0, 1.0}, {c - 2.0, 2.0, -1.0},
                                {c - 2.0, 2.0, 1.0})};
    };
    for (const double before : {-1e-3, -1e-9}) {
        CAPTURE(before);
        const auto result = Intersect(square, whole, wall(before), whole, ctx);
        REQUIRE(result);
        CHECK(result->IsEmpty());
    }
    CheckPoint(square, whole, wall(1e-9), whole, {0.5e-9, 0.5e-9, 0.0});
    for (const double after : {1e-6, 1e-3}) {
        CAPTURE(after);
        const auto result = Intersect(square, whole, wall(after), whole, ctx);
        REQUIRE(result);
        CHECK(result->Branches.size() == 1);
        CHECK(result->Points.empty());
    }
}
