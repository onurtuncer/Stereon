// SPDX-FileCopyrightText: 2026 Onur Tuncer and Stereon contributors
// SPDX-License-Identifier: MPL-2.0
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

// Tangencies along a curve that span more than one Bezier patch, in the
// generic SSI (ADR-0010): the valley's foot crossing and running along knot
// lines of the surface it lies on, the valley crossing knot lines of its own
// surface across it, and a valley lying exactly on one of them. An answer may
// not depend on how a surface is parametrised: inserting a knot (Boehm's
// algorithm) must never turn an answer into a refusal, so every case here is
// a surface of GenericSSITangentTests.cpp with knots inserted, and each answer
// is held to the same closed form written here, never derived from the
// kernel's path: one tangential branch, its two ends, the curve every sample
// lies on, and a certificate within the pair tolerance. MR-01 to MR-04 and
// knot insertion as a metamorphic relation (ADR-0053), and near events
// within and beyond the tolerance. What stays out of scope fails closed: a
// valley whose ends lie where both domains end, a valley along a knot line
// across which the surface is only proved continuous (a rational circle's
// double knot), and a valley that turns along a parameter line of both
// surfaces.

#include <catch2/catch_test_macros.hpp>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <functional>
#include <limits>
#include <numbers>
#include <string>
#include <utility>
#include <vector>

import Stereon.Intersect;

#include "Checks.hpp"

using Stereon::Box2;
using Stereon::BSplineSurface;
using Stereon::Context;
using Stereon::ErrorCode;
using Stereon::ParameterDirection;
using Stereon::Point3;
using Stereon::Surface;

namespace {

const Context ctx = Context::Default();
/// A pair tolerance ten resolutions wide, as in GenericSSITangentTests.cpp.
constexpr double tolerance = 1e-4;
constexpr double Pi = std::numbers::pi;

// --- Surfaces ------------------------------------------------------------------

/// The binomial coefficient C(n, k), as a double.
double Binomial(const std::size_t n, const std::size_t k)
{
    double c = 1.0;
    for (std::size_t i = 1; i <= k; ++i) {
        c = c * static_cast<double>(n + 1 - i) / static_cast<double>(i);
    }
    return c;
}

/// The Bernstein coefficients of degree n over t in [0, 1] of (t - 1/2)^p.
std::vector<double> BernsteinOfPower(const std::size_t n, const std::size_t p)
{
    std::vector<double> b(n + 1, 0.0);
    for (std::size_t r = 0; r <= p; ++r) {
        const double a = Binomial(p, r) * std::pow(-0.5, static_cast<double>(p - r));
        for (std::size_t i = r; i <= n; ++i) {
            b[i] += a * Binomial(i, r) / Binomial(n, r);
        }
    }
    return b;
}

/// The graph z = sum c[p][q] x'^p y'^q, x' = x - 1/2 and y' = y - 1/2, over
/// the unit square, of degrees (n, m), x = u and y = v: one Bezier patch.
BSplineSurface PolynomialGraph(const std::size_t n, const std::size_t m,
                               const std::vector<std::vector<double>>& c,
                               const std::vector<double>& weightsV = {})
{
    std::vector<Point3> poles;
    std::vector<double> weights;
    for (std::size_t i = 0; i <= n; ++i) {
        for (std::size_t j = 0; j <= m; ++j) {
            double z = 0.0;
            for (std::size_t p = 0; p < c.size(); ++p) {
                for (std::size_t q = 0; q < c[p].size(); ++q) {
                    z += c[p][q] * BernsteinOfPower(n, p)[i] * BernsteinOfPower(m, q)[j];
                }
            }
            poles.push_back({static_cast<double>(i) / static_cast<double>(n),
                             static_cast<double>(j) / static_cast<double>(m), z});
            if (!weightsV.empty()) {
                weights.push_back(weightsV.at(j));
            }
        }
    }
    const auto knots = [](const std::size_t d) {
        std::vector<double> k(d + 1, 0.0);
        k.insert(k.end(), d + 1, 1.0);
        return k;
    };
    const auto made = Stereon::MakeBSplineSurface(static_cast<int>(n), static_cast<int>(m),
                                                  knots(n), knots(m), poles, weights);
    REQUIRE(made.has_value());
    return *made;
}

/// z = 4 x'^2, linear in y: tangent to z = 0 along x = 1/2.
BSplineSurface Trough(const std::vector<double>& weightsV = {})
{
    return PolynomialGraph(2, 1, {{0.0}, {0.0}, {4.0}}, weightsV);
}

/// z = (y' - x'^2)^2: tangent to z = 0 along y = 1/2 + (x - 1/2)^2.
BSplineSurface ParabolicValley()
{
    return PolynomialGraph(4, 2, {{0.0, 0.0, 1.0}, {}, {0.0, -2.0}, {}, {1.0}});
}

/// z = height over [-1, 3]^2, bilinear, x = 4u - 1 and y = 4v - 1.
BSplineSurface Wide(const double height)
{
    const std::vector<Point3> poles{
        {-1.0, -1.0, height}, {-1.0, 3.0, height}, {3.0, -1.0, height}, {3.0, 3.0, height}};
    const std::vector<double> knots{0.0, 0.0, 1.0, 1.0};
    const auto made = Stereon::MakeBSplineSurface(1, 1, knots, knots, poles, {});
    REQUIRE(made.has_value());
    return *made;
}

/// z = height over exactly the unit square.
BSplineSurface Flush(const double height)
{
    const std::vector<Point3> poles{
        {0.0, 0.0, height}, {0.0, 1.0, height}, {1.0, 0.0, height}, {1.0, 1.0, height}};
    const std::vector<double> knots{0.0, 0.0, 1.0, 1.0};
    const auto made = Stereon::MakeBSplineSurface(1, 1, knots, knots, poles, {});
    REQUIRE(made.has_value());
    return *made;
}

/// The rational quadratic arc of the unit circle from angle a0 to a1.
struct CircleArc {
    std::array<std::array<double, 2>, 3> Poles;
    std::array<double, 3> Weights;
};

/// The arc from a0 to a1: its ends, the tangents' meeting point, and the
/// cosine of half the span as the middle weight.
CircleArc ArcOf(const double a0, const double a1)
{
    const double half = 0.5 * (a1 - a0);
    const double middle = 0.5 * (a0 + a1);
    const double c = std::cos(half);
    return {{{{std::cos(a0), std::sin(a0)},
              {std::cos(middle) / c, std::sin(middle) / c},
              {std::cos(a1), std::sin(a1)}}},
            {1.0, c, 1.0}};
}

/// The unit cylinder about the x axis, x in [0, 1], over the arc of (y, z)
/// from -150 to -30 degrees, u around and v along the axis: it lies on
/// z = -1 along y = 0, at u = 1/2.
BSplineSurface LyingCylinder()
{
    const CircleArc arc = ArcOf(-5.0 * Pi / 6.0, -Pi / 6.0);
    std::vector<Point3> poles;
    std::vector<double> weights;
    for (std::size_t i = 0; i < 3; ++i) {
        for (const double x : {0.0, 1.0}) {
            const auto [y, z] = arc.Poles.at(i);
            poles.push_back({x, y, z});
            weights.push_back(arc.Weights.at(i));
        }
    }
    const std::vector<double> knotsU{0.0, 0.0, 0.0, 1.0, 1.0, 1.0};
    const std::vector<double> knotsV{0.0, 0.0, 1.0, 1.0};
    const auto made = Stereon::MakeBSplineSurface(2, 1, knotsU, knotsV, poles, weights);
    REQUIRE(made.has_value());
    return *made;
}

/// The same cylinder as two arcs, -150 to -90 and -90 to -30 degrees, meeting
/// at a double knot on the valley: continuous there in its parameters, and
/// C^1 only as far as rounding allows, the middle weights cos 30 degrees
/// rounded.
BSplineSurface TwoArcCylinder()
{
    const CircleArc first = ArcOf(-5.0 * Pi / 6.0, -Pi / 2.0);
    const CircleArc second = ArcOf(-Pi / 2.0, -Pi / 6.0);
    const std::array<std::array<double, 2>, 5> ring{first.Poles[0], first.Poles[1], first.Poles[2],
                                                    second.Poles[1], second.Poles[2]};
    const std::array<double, 5> w{1.0, first.Weights[1], 1.0, second.Weights[1], 1.0};
    std::vector<Point3> poles;
    std::vector<double> weights;
    for (std::size_t i = 0; i < ring.size(); ++i) {
        for (const double x : {0.0, 1.0}) {
            poles.push_back({x, ring.at(i)[0], ring.at(i)[1]});
            weights.push_back(w.at(i));
        }
    }
    const std::vector<double> knotsU{0.0, 0.0, 0.0, 0.5, 0.5, 1.0, 1.0, 1.0};
    const std::vector<double> knotsV{0.0, 0.0, 1.0, 1.0};
    const auto made = Stereon::MakeBSplineSurface(2, 1, knotsU, knotsV, poles, weights);
    REQUIRE(made.has_value());
    return *made;
}

/// z = f^2 for f = x^2 + y^2 - r^2 over the unit square, r^2 = 41/64: tangent
/// to z = 0 along the quarter circle of radius r about the origin, which
/// runs along v where it leaves y = 0 and along u where it leaves x = 0.
BSplineSurface QuarterCircleValley()
{
    // f in x' = x - 1/2 and y' = y - 1/2: x'^2 + x' + y'^2 + y' + 1/2 - r^2.
    constexpr double k = 0.5 - 41.0 / 64.0;
    const std::vector<std::vector<double>> f{{k, 1.0, 1.0}, {1.0}, {1.0}};
    std::vector<std::vector<double>> c(5, std::vector<double>(5, 0.0));
    for (std::size_t p = 0; p < f.size(); ++p) {
        for (std::size_t q = 0; q < f[p].size(); ++q) {
            for (std::size_t r = 0; r < f.size(); ++r) {
                for (std::size_t s = 0; s < f[r].size(); ++s) {
                    c[p + r][q + s] += f[p][q] * f[r][s];
                }
            }
        }
    }
    return PolynomialGraph(4, 4, c);
}

/// A cylinder about the x axis over two rational arcs of the unit circle in
/// (y, z), from -150 degrees to `knot` and from `knot` to -30 degrees,
/// meeting at a double knot: C^1 there only within rounding, each arc's
/// middle weight the cosine of its half span rounded. `bend` scales the
/// second arc's middle weight, a crease when it is not 1.
BSplineSurface TwoArcCylinderAt(const double knot, const double bend = 1.0)
{
    const CircleArc first = ArcOf(-5.0 * Pi / 6.0, knot);
    const CircleArc second = ArcOf(knot, -Pi / 6.0);
    const std::array<std::array<double, 2>, 5> ring{first.Poles[0], first.Poles[1], first.Poles[2],
                                                    second.Poles[1], second.Poles[2]};
    const std::array<double, 5> w{1.0, first.Weights[1], 1.0, bend * second.Weights[1], 1.0};
    std::vector<Point3> poles;
    std::vector<double> weights;
    for (std::size_t i = 0; i < ring.size(); ++i) {
        for (const double x : {0.0, 1.0}) {
            poles.push_back({x, ring.at(i)[0], ring.at(i)[1]});
            weights.push_back(w.at(i));
        }
    }
    const std::vector<double> knotsU{0.0, 0.0, 0.0, 0.5, 0.5, 1.0, 1.0, 1.0};
    const std::vector<double> knotsV{0.0, 0.0, 1.0, 1.0};
    const auto made = Stereon::MakeBSplineSurface(2, 1, knotsU, knotsV, poles, weights);
    REQUIRE(made.has_value());
    return *made;
}

/// The surface with every pole moved by f, weights kept.
BSplineSurface MovedPoles(BSplineSurface s, const std::function<Point3(const Point3&)>& f)
{
    for (Point3& p : s.Poles) {
        p = f(p);
    }
    return s;
}

/// A ring of rational quadratic arcs in a plane: poles and weights along u,
/// the first and last the same, and its knots.
struct Ring {
    std::vector<std::array<double, 2>> Poles;
    std::vector<double> Weights;
    std::vector<double> Knots;
};

/// The whole unit circle as four quarter arcs, every pole and weight exact
/// in doubles: the arcs' weights are (1, 1, 2) and (2, 1, 1) by turns
/// (w0 w2 / w1^2 = 2 = 1 / cos^2 45 degrees), so the curve is C^1 across
/// each double knot and across its seam exactly in the plane, though not in
/// homogeneous coordinates. The seam lies at `quarterTurns` quarter turns.
Ring ExactCircle(const int quarterTurns)
{
    constexpr std::array<std::array<double, 2>, 8> square{{{1.0, 0.0},
                                                           {1.0, 1.0},
                                                           {0.0, 1.0},
                                                           {-1.0, 1.0},
                                                           {-1.0, 0.0},
                                                           {-1.0, -1.0},
                                                           {0.0, -1.0},
                                                           {1.0, -1.0}}};
    constexpr std::array<double, 8> weight{1.0, 1.0, 2.0, 1.0, 1.0, 1.0, 2.0, 1.0};
    Ring ring;
    for (std::size_t k = 0; k <= square.size(); ++k) {
        const std::size_t at = (2 * static_cast<std::size_t>(quarterTurns) + k) % square.size();
        ring.Poles.push_back(square.at(at));
        ring.Weights.push_back(weight.at(at));
    }
    ring.Knots = {0.0, 0.0, 0.0, 0.25, 0.25, 0.5, 0.5, 0.75, 0.75, 1.0, 1.0, 1.0};
    return ring;
}

/// The closed cylinder about the x axis, x in [0, 1] along v, of radius 1
/// over the exact circle with its seam at `quarterTurns` quarter turns: it
/// lies on z = -1 along y = 0, at three quarter turns.
BSplineSurface ClosedCylinder(const int quarterTurns)
{
    const Ring ring = ExactCircle(quarterTurns);
    std::vector<Point3> poles;
    std::vector<double> weights;
    for (std::size_t i = 0; i < ring.Poles.size(); ++i) {
        for (const double x : {0.0, 1.0}) {
            poles.push_back({x, ring.Poles.at(i)[0], ring.Poles.at(i)[1]});
            weights.push_back(ring.Weights.at(i));
        }
    }
    const std::vector<double> knotsV{0.0, 0.0, 1.0, 1.0};
    const auto made = Stereon::MakeBSplineSurface(2, 1, ring.Knots, knotsV, poles, weights);
    REQUIRE(made.has_value());
    return *made;
}

/// The torus about the z axis of major radius 2 and minor radius 1, u
/// around the axis and v around the tube, over two exact circles: it lies
/// on z = -1 along the circle of radius 2, at v = 3/4 for tubeTurns = 0.
BSplineSurface ExactTorus(const int aroundTurns, const int tubeTurns)
{
    const Ring around = ExactCircle(aroundTurns);
    const Ring tube = ExactCircle(tubeTurns);
    std::vector<Point3> poles;
    std::vector<double> weights;
    for (std::size_t i = 0; i < around.Poles.size(); ++i) {
        for (std::size_t j = 0; j < tube.Poles.size(); ++j) {
            const double radius = 2.0 + tube.Poles.at(j)[0];
            poles.push_back({radius * around.Poles.at(i)[0], radius * around.Poles.at(i)[1],
                             tube.Poles.at(j)[1]});
            weights.push_back(around.Weights.at(i) * tube.Weights.at(j));
        }
    }
    const auto made = Stereon::MakeBSplineSurface(2, 2, around.Knots, tube.Knots, poles, weights);
    REQUIRE(made.has_value());
    return *made;
}

/// The plane z = height over [lo, hi]^2, bilinear.
BSplineSurface Square(const double lo, const double hi, const double height)
{
    const std::vector<Point3> poles{
        {lo, lo, height}, {lo, hi, height}, {hi, lo, height}, {hi, hi, height}};
    const std::vector<double> knots{0.0, 0.0, 1.0, 1.0};
    const auto made = Stereon::MakeBSplineSurface(1, 1, knots, knots, poles, {});
    REQUIRE(made.has_value());
    return *made;
}

/// z = f^2 for f = y'^2 - x'^3, x' = x - 1/2 and y' = y - 1/2, over the
/// unit square: tangent to z = 0 along the cuspidal cubic y'^2 = x'^3,
/// whose cusp at the square's middle is a singular point of the curve.
BSplineSurface CuspValley()
{
    // f^2 = y'^4 - 2 x'^3 y'^2 + x'^6.
    std::vector<std::vector<double>> c(7, std::vector<double>(5, 0.0));
    c[0][4] = 1.0;
    c[3][2] = -2.0;
    c[6][0] = 1.0;
    return PolynomialGraph(6, 4, c);
}

/// z = f^2 for f = x'^2 + y'^2 - 1/16 over the unit square: tangent to z = 0
/// along a circle inside the square, a closed valley.
BSplineSurface LoopValley()
{
    std::vector<std::vector<double>> c(5, std::vector<double>(5, 0.0));
    // (x'^2 + y'^2 - k)^2 = x'^4 + y'^4 + 2 x'^2 y'^2 - 2k x'^2 - 2k y'^2 + k^2.
    constexpr double k = 1.0 / 16.0;
    c[4][0] = 1.0;
    c[0][4] = 1.0;
    c[2][2] = 2.0;
    c[2][0] = -2.0 * k;
    c[0][2] = -2.0 * k;
    c[0][0] = k * k;
    return PolynomialGraph(4, 4, c);
}

/// The surface with knots inserted, each once (Boehm's algorithm): the
/// same surface, its poles exact in doubles where the data are dyadic.
BSplineSurface WithKnots(BSplineSurface s, const std::vector<double>& u,
                         const std::vector<double>& v)
{
    for (const double k : u) {
        auto inserted = Stereon::InsertKnot(s, ParameterDirection::U, k);
        REQUIRE(inserted.has_value());
        s = std::move(*inserted);
    }
    for (const double k : v) {
        auto inserted = Stereon::InsertKnot(s, ParameterDirection::V, k);
        REQUIRE(inserted.has_value());
        s = std::move(*inserted);
    }
    return s;
}

/// The closed surface with its chart along u turned to start at u0: the
/// double knot u0 inserted (Boehm's algorithm) where it is not a knot, and
/// the rows of poles and the knots taken from u0 round to u0 again. The same
/// surface, its seam moved to u0's point; its poles exact where the
/// insertion's are.
BSplineSurface Reseamed(BSplineSurface s, const double u0)
{
    if (std::ranges::find(s.KnotsU, u0) == s.KnotsU.end()) {
        auto inserted = Stereon::InsertKnot(s, ParameterDirection::U, u0, 2);
        REQUIRE(inserted.has_value());
        s = std::move(*inserted);
    }
    const std::vector<double>& k = s.KnotsU;
    const std::size_t nv = s.KnotsV.size() - static_cast<std::size_t>(s.DegreeV) - 1;
    const std::size_t nu = s.Poles.size() / nv;
    const auto r = static_cast<std::size_t>(std::ranges::find(k, u0) - k.begin());
    REQUIRE(s.DegreeU == 2);
    REQUIRE(r >= 3);
    std::vector<std::size_t> rows;
    for (std::size_t i = r - 1; i < nu; ++i) {
        rows.push_back(i);
    }
    for (std::size_t i = 1; i < r; ++i) {
        rows.push_back(i);
    }
    std::vector<Point3> poles;
    std::vector<double> weights;
    for (const std::size_t i : rows) {
        for (std::size_t j = 0; j < nv; ++j) {
            poles.push_back(s.Poles.at(i * nv + j));
            if (!s.Weights.empty()) {
                weights.push_back(s.Weights.at(i * nv + j));
            }
        }
    }
    std::vector<double> knots{0.0, 0.0, 0.0};
    for (std::size_t i = r + 2; i < nu; ++i) {
        knots.push_back(k.at(i) - u0);
    }
    knots.push_back(1.0 - u0);
    knots.push_back(1.0 - u0);
    for (std::size_t i = 3; i < r; ++i) {
        knots.push_back(k.at(i) + 1.0 - u0);
    }
    knots.insert(knots.end(), {1.0, 1.0, 1.0});
    const auto made =
        Stereon::MakeBSplineSurface(s.DegreeU, s.DegreeV, knots, s.KnotsV, poles, weights);
    REQUIRE(made.has_value());
    return *made;
}

/// Wide's parameter at x (or y): u = (x + 1) / 4.
constexpr double WideAt(const double x)
{
    return 0.25 * (x + 1.0);
}

/// The plane with knots across the trough's valley x = 1/2 (at y = 1/4, 1/2
/// and 3/4) and one along it, exactly under it (x = 1/2): the valley's foot
/// crosses three knot lines and runs along a fourth.
BSplineSurface KnottedWide(const double height)
{
    return WithKnots(Wide(height), {WideAt(0.5)}, {WideAt(0.25), WideAt(0.5), WideAt(0.75)});
}

// --- Transformations of the input -----------------------------------------

/// The surface with every pole moved by f: a NURBS surface follows exactly.
BSplineSurface Mapped(BSplineSurface s, const std::function<Point3(const Point3&)>& f)
{
    for (Point3& p : s.Poles) {
        p = f(p);
    }
    return s;
}

/// The number of poles along v.
std::size_t CountV(const BSplineSurface& s)
{
    return s.KnotsV.size() - static_cast<std::size_t>(s.DegreeV) - 1;
}

/// The same surface, u running backwards over [0, 1].
BSplineSurface ReversedU(const BSplineSurface& s)
{
    const std::size_t nv = CountV(s);
    const std::size_t nu = s.Poles.size() / nv;
    std::vector<Point3> poles(s.Poles.size());
    std::vector<double> weights(s.Weights.size());
    for (std::size_t i = 0; i < nu; ++i) {
        for (std::size_t j = 0; j < nv; ++j) {
            poles[(nu - 1 - i) * nv + j] = s.Poles[i * nv + j];
            if (!weights.empty()) {
                weights[(nu - 1 - i) * nv + j] = s.Weights[i * nv + j];
            }
        }
    }
    std::vector<double> knots;
    for (auto k = s.KnotsU.rbegin(); k != s.KnotsU.rend(); ++k) {
        knots.push_back(1.0 - *k);
    }
    const auto made =
        Stereon::MakeBSplineSurface(s.DegreeU, s.DegreeV, knots, s.KnotsV, poles, weights);
    REQUIRE(made.has_value());
    return *made;
}

/// The same surface, u and v exchanged.
BSplineSurface Transposed(const BSplineSurface& s)
{
    const std::size_t nv = CountV(s);
    const std::size_t nu = s.Poles.size() / nv;
    std::vector<Point3> poles(s.Poles.size());
    std::vector<double> weights(s.Weights.size());
    for (std::size_t i = 0; i < nu; ++i) {
        for (std::size_t j = 0; j < nv; ++j) {
            poles[j * nu + i] = s.Poles[i * nv + j];
            if (!weights.empty()) {
                weights[j * nu + i] = s.Weights[i * nv + j];
            }
        }
    }
    const auto made =
        Stereon::MakeBSplineSurface(s.DegreeV, s.DegreeU, s.KnotsV, s.KnotsU, poles, weights);
    REQUIRE(made.has_value());
    return *made;
}

/// A translation and a scale applied to space, and its inverse.
struct Motion {
    double Scale = 1.0;
    Point3 Shift{0.0, 0.0, 0.0};
    /// The point moved.
    [[nodiscard]] Point3 Forward(const Point3& p) const
    {
        return {Scale * p.X + Shift.X, Scale * p.Y + Shift.Y, Scale * p.Z + Shift.Z};
    }
    /// The moved point taken back.
    [[nodiscard]] Point3 Back(const Point3& p) const
    {
        return {(p.X - Shift.X) / Scale, (p.Y - Shift.Y) / Scale, (p.Z - Shift.Z) / Scale};
    }
};

/// The context with its resolution and ceiling scaled by a power of two.
Context Scaled(const double scale)
{
    const double resolution = ctx.GetResolution() * scale;
    const double ceiling = ctx.GetToleranceCeiling() * scale;
    return scale >= 1.0 ? ctx.WithToleranceCeiling(ceiling).WithResolution(resolution)
                        : ctx.WithResolution(resolution).WithToleranceCeiling(ceiling);
}

// --- The closed-form oracle -------------------------------------------------

/// The ends of the one branch, and how far a point is from the curve; for
/// a closed curve about the z axis, its ends are unused, and the branches
/// may be opened where a chart's seam crosses it (one connected curve).
struct Expected {
    std::array<Point3, 2> Ends;
    std::function<double(const Point3&)> OffCurve;
    bool Loop = false;
};

/// The line x = 1/2 at height z, y in [0, 1].
Expected TroughLine(const double z = 0.0)
{
    return {{Point3{0.5, 0.0, z}, Point3{0.5, 1.0, z}},
            [z](const Point3& p) { return std::max(std::abs(p.X - 0.5), std::abs(p.Z - z)); }};
}

/// The parabola y = 1/2 + (x - 1/2)^2 on z = 0, x in [0, 1].
Expected Parabola()
{
    return {{Point3{0.0, 0.75, 0.0}, Point3{1.0, 0.75, 0.0}}, [](const Point3& p) {
                const double x = p.X - 0.5;
                return std::max(std::abs(p.Y - 0.5 - x * x), std::abs(p.Z));
            }};
}

/// The cylinder's bottom line y = 0, z = -1, x in [0, 1].
Expected CylinderLine()
{
    return {{Point3{0.0, 0.0, -1.0}, Point3{1.0, 0.0, -1.0}},
            [](const Point3& p) { return std::max(std::abs(p.Y), std::abs(p.Z + 1.0)); }};
}

/// The quarter circle of radius sqrt(41) / 8 about the origin on z = 0,
/// from the x axis to the y axis.
Expected QuarterCircle()
{
    const double r = std::sqrt(41.0) / 8.0;
    return {{Point3{r, 0.0, 0.0}, Point3{0.0, r, 0.0}}, [r](const Point3& p) {
                return std::max(std::abs(std::hypot(p.X, p.Y) - r), std::abs(p.Z));
            }};
}

/// The circle of radius 2 about the z axis on z = -1, closed: both ends at
/// the torus's seam round the axis, (2, 0, -1).
Expected TorusCircle()
{
    return {{Point3{2.0, 0.0, -1.0}, Point3{2.0, 0.0, -1.0}},
            [](const Point3& p) {
                return std::max(std::abs(std::hypot(p.X, p.Y) - 2.0), std::abs(p.Z + 1.0));
            },
            true};
}

/// A branch tangential, certified within the pair tolerance on both
/// surfaces, its bound's cause the right one.
void CheckBranch(const Stereon::IntersectionBranch& branch, const Surface& a, const Surface& b,
                 const Motion& motion, const double resolution, const double pairTolerance)
{
    REQUIRE(branch.Contact == Stereon::ContactType::Tangential);
    REQUIRE(branch.Transition == Stereon::SideTransition::Unresolved);
    REQUIRE(branch.IsCertified());
    REQUIRE(branch.Bound <= std::max(resolution, pairTolerance));
    if (branch.Bound > resolution) {
        REQUIRE(branch.BoundCause == Stereon::ToleranceCause::TolerantCoincidence);
    } else {
        REQUIRE(branch.BoundCause == Stereon::ToleranceCause::CertificateWidening);
    }
    const double largest =
        std::max({std::abs(motion.Shift.X), std::abs(motion.Shift.Y), std::abs(motion.Shift.Z)}) +
        4.0 * motion.Scale;
    const double rounding = 4.0 * std::numeric_limits<double>::epsilon() * largest;
    REQUIRE(IntersectTest::PcurveDeviation(branch, a, b, 64) <=
            branch.Bound + 1e-12 * motion.Scale + rounding);
}

/// A closed curve about the z axis: one connected curve of tangential
/// branches, every sample on it, the branches going once round the axis.
void CheckLoop(const Stereon::SurfaceSurfaceIntersection& r, const Surface& a, const Surface& b,
               const Expected& e, const Motion& motion, const double resolution,
               const double pairTolerance)
{
    REQUIRE(r.Overlaps.empty());
    REQUIRE(r.Points.empty());
    REQUIRE_FALSE(r.Branches.empty());
    REQUIRE(IntersectTest::ConnectivityOf(r, 2.0 * pairTolerance).Curves == 1);
    const double reach = 4.0 * resolution / motion.Scale;
    double turned = 0.0;
    for (const Stereon::IntersectionBranch& branch : r.Branches) {
        CheckBranch(branch, a, b, motion, resolution, pairTolerance);
        const std::vector<double> t = IntersectTest::SamplesOf(branch.Range, 256);
        double previous = 0.0;
        for (std::size_t k = 0; k < t.size(); ++k) {
            const Point3 p = motion.Back(Eval(branch.Curve3d, t[k]));
            REQUIRE(e.OffCurve(p) <= reach);
            const double angle = std::atan2(p.Y, p.X);
            if (k > 0) {
                turned += std::abs(std::remainder(angle - previous, 2.0 * Pi));
            }
            previous = angle;
        }
    }
    REQUIRE(std::abs(turned - 2.0 * Pi) <= 1e-6);
}

/// One tangential branch between the two ends, certified within the pair
/// tolerance on both surfaces, every sample on the curve within a few
/// resolutions (the gap here is zero).
void CheckTangency(const Stereon::SurfaceSurfaceIntersection& r, const Surface& a, const Surface& b,
                   const Expected& e, const Motion& motion, const double resolution,
                   const double pairTolerance)
{
    if (e.Loop) {
        CheckLoop(r, a, b, e, motion, resolution, pairTolerance);
        return;
    }
    REQUIRE(r.Overlaps.empty());
    REQUIRE(r.Points.empty());
    REQUIRE(r.Branches.size() == 1);
    const Stereon::IntersectionBranch& branch = r.Branches.front();
    CheckBranch(branch, a, b, motion, resolution, pairTolerance);
    const double reach = 4.0 * resolution / motion.Scale;
    Point3 first = motion.Back(Eval(branch.Curve3d, branch.Range.GetLower()));
    Point3 last = motion.Back(Eval(branch.Curve3d, branch.Range.GetUpper()));
    if (Distance(first, e.Ends[1]) < Distance(first, e.Ends[0])) {
        std::swap(first, last);
    }
    INFO("branch from (" << first.X << ", " << first.Y << ", " << first.Z << ") to (" << last.X
                         << ", " << last.Y << ", " << last.Z << ")");
    REQUIRE(Distance(first, e.Ends[0]) <= reach);
    REQUIRE(Distance(last, e.Ends[1]) <= reach);
    for (const double t : IntersectTest::SamplesOf(branch.Range, 64)) {
        REQUIRE(e.OffCurve(motion.Back(Eval(branch.Curve3d, t))) <= reach);
    }
}

/// Intersect the moved surfaces, tolerance and resolution scaled alike, in
/// both orders (MR-02), and check each against the moved closed form.
void CheckMoved(const BSplineSurface& sa, const BSplineSurface& sb, const Expected& e,
                const Motion& motion = {})
{
    const auto move = [&](const Point3& p) { return motion.Forward(p); };
    const Surface a{Mapped(sa, move)};
    const Surface b{Mapped(sb, move)};
    const Context scaled = Scaled(motion.Scale);
    for (const bool swapped : {false, true}) {
        INFO("scale " << motion.Scale << " shift (" << motion.Shift.X << ", " << motion.Shift.Y
                      << ", " << motion.Shift.Z << ")" << (swapped ? " swapped" : ""));
        const auto result = swapped ? Intersect(b, Box2::Everything(), a, Box2::Everything(),
                                                tolerance * motion.Scale, scaled)
                                    : Intersect(a, Box2::Everything(), b, Box2::Everything(),
                                                tolerance * motion.Scale, scaled);
        INFO(IntersectTest::ErrorText(result));
        REQUIRE(result.has_value());
        CheckTangency(*result, swapped ? b : a, swapped ? a : b, e, motion, scaled.GetResolution(),
                      tolerance * motion.Scale);
    }
}

/// Both orders fail closed with IntersectionFailed.
void CheckRefused(const BSplineSurface& sa, const BSplineSurface& sb)
{
    const Surface a{sa};
    const Surface b{sb};
    for (const bool swapped : {false, true}) {
        INFO((swapped ? "swapped" : "in order"));
        const auto result =
            swapped ? Intersect(b, Box2::Everything(), a, Box2::Everything(), tolerance, ctx)
                    : Intersect(a, Box2::Everything(), b, Box2::Everything(), tolerance, ctx);
        INFO(IntersectTest::ErrorText(result));
        REQUIRE_FALSE(result.has_value());
        REQUIRE(result.error().GetCode() == ErrorCode::IntersectionFailed);
    }
}

} // namespace

/// Case 1: the valley's foot crosses knot lines of the surface it lies on,
/// and runs along one.
TEST_CASE("a tangency whose foot crosses and follows the other surface's knot lines",
          "[intersect][generic][tangent][multipatch]")
{
    SECTION("the trough on a plane cut by knots across and along its valley")
    {
        // Before the trace reached across Bezier patches, this failed closed.
        CheckMoved(Trough(), KnottedWide(0.0), TroughLine());
    }
    SECTION("the parabola's valley across the plane's knot lines in both directions")
    {
        CheckMoved(ParabolicValley(),
                   WithKnots(Wide(0.0), {WideAt(0.25), WideAt(0.5), WideAt(0.75)}, {WideAt(0.625)}),
                   Parabola());
    }
    SECTION("an exact rational cylinder of several patches on a plane of several")
    {
        CheckMoved(WithKnots(LyingCylinder(), {0.25, 0.75}, {0.5}),
                   WithKnots(Wide(-1.0), {WideAt(0.25), WideAt(0.5)}, {WideAt(0.0)}),
                   CylinderLine());
    }
}

/// Case 2: the valley leaves its own surface's Bezier patch across it, into
/// the neighbouring one.
TEST_CASE("a tangency crossing its own surface's knot lines across the valley",
          "[intersect][generic][tangent][multipatch]")
{
    SECTION("the parabola crossing v = 5/8 twice")
    {
        CheckMoved(WithKnots(ParabolicValley(), {}, {0.625}), Wide(0.0), Parabola());
    }
    SECTION("the parabola touching v = 1/2 at its vertex, with knots along it too")
    {
        CheckMoved(WithKnots(ParabolicValley(), {0.5}, {0.5, 0.625}), Wide(0.0), Parabola());
    }
}

/// Case 3: the valley lies exactly on a knot line of its own surface.
TEST_CASE("a tangency along a knot line of its own surface",
          "[intersect][generic][tangent][multipatch]")
{
    SECTION("the trough with a knot at its bottom line")
    {
        CheckMoved(WithKnots(Trough(), {0.5}, {}), Wide(0.0), TroughLine());
    }
    SECTION("the rational cylinder with a knot at its bottom line, on a cut plane")
    {
        CheckMoved(WithKnots(LyingCylinder(), {0.5}, {}),
                   WithKnots(Wide(-1.0), {WideAt(0.5)}, {WideAt(0.0)}), CylinderLine());
    }
    SECTION("both surfaces with a knot line on the valley, the trough weighted along it")
    {
        CheckMoved(WithKnots(Trough({1.0, 3.0}), {0.5}, {0.5}), KnottedWide(0.0), TroughLine());
    }
}

/// Knot insertion as a metamorphic relation: one knot inserted at a time,
/// on either surface, at the valley and away from it, across and along it,
/// leaves the answer unchanged.
TEST_CASE("inserting a knot leaves a tangency's answer unchanged",
          "[intersect][generic][tangent][multipatch][metamorphic]")
{
    struct Insertion {
        bool OnTrough;
        ParameterDirection Direction;
        double Value;
    };
    const std::vector<Insertion> insertions{
        {true, ParameterDirection::U, 0.5},           {true, ParameterDirection::U, 0.375},
        {true, ParameterDirection::U, 0.6875},        {true, ParameterDirection::V, 0.5},
        {true, ParameterDirection::V, 0.25},          {false, ParameterDirection::U, WideAt(0.5)},
        {false, ParameterDirection::U, WideAt(0.25)}, {false, ParameterDirection::V, WideAt(0.5)},
        {false, ParameterDirection::V, WideAt(0.0)},  {false, ParameterDirection::V, WideAt(1.0)},
    };
    for (const Insertion& k : insertions) {
        INFO((k.OnTrough ? "trough" : "plane")
             << (k.Direction == ParameterDirection::U ? " u = " : " v = ") << k.Value);
        BSplineSurface trough = Trough();
        BSplineSurface plane = Wide(0.0);
        BSplineSurface& target = k.OnTrough ? trough : plane;
        auto inserted = Stereon::InsertKnot(target, k.Direction, k.Value);
        REQUIRE(inserted.has_value());
        target = std::move(*inserted);
        CheckMoved(trough, plane, TroughLine());
    }
    // Twice at the valley: a knot of the degree's multiplicity, C^1 exactly
    // on the doubles.
    auto twice = Stereon::InsertKnot(Trough(), ParameterDirection::U, 0.5, 2);
    REQUIRE(twice.has_value());
    CheckMoved(*twice, Wide(0.0), TroughLine());
}

/// MR-01, MR-03 and MR-04 on multi-patch fixtures; MR-02 is in every
/// CheckMoved.
TEST_CASE("multi-patch tangency answers move with the surfaces",
          "[intersect][generic][tangent][multipatch][metamorphic]")
{
    const BSplineSurface trough = WithKnots(Trough(), {0.5}, {0.5});
    SECTION("MR-01: translations, exact in binary, including far placement")
    {
        for (const Point3 shift : {Point3{16.0, -32.0, 8.0}, Point3{1024.0, -2048.0, 512.0},
                                   Point3{-4096.0, 256.0, 1024.0}}) {
            CheckMoved(trough, KnottedWide(0.0), TroughLine(), {1.0, shift});
        }
        CheckMoved(WithKnots(LyingCylinder(), {0.5}, {}),
                   WithKnots(Wide(-1.0), {WideAt(0.5)}, {WideAt(0.0)}), CylinderLine(),
                   {1.0, Point3{1024.0, -2048.0, 512.0}});
    }
    SECTION("MR-03: scaling by powers of two, with the tolerance and resolution")
    {
        for (const int k : {-6, 3, 10}) {
            CheckMoved(WithKnots(ParabolicValley(), {}, {0.625}), KnottedWide(0.0), Parabola(),
                       {std::ldexp(1.0, k), Point3{}});
        }
    }
    SECTION("MR-04: reversed and transposed parameters leave the curves in place")
    {
        CheckMoved(ReversedU(trough), KnottedWide(0.0), TroughLine());
        CheckMoved(Transposed(trough), Transposed(KnottedWide(0.0)), TroughLine());
        CheckMoved(Transposed(ReversedU(WithKnots(ParabolicValley(), {}, {0.625}))),
                   Transposed(KnottedWide(0.0)), Parabola());
    }
}

/// Near events on knotted surfaces: within the tolerance, a declared
/// tangency; four tolerances below, proved apart; four above, two crossings
/// or a refusal, never a tangency.
TEST_CASE("near a multi-patch tangency: within the tolerance declared, beyond it crossings or "
          "nothing",
          "[intersect][generic][tangent][multipatch][near-event]")
{
    const Surface trough{WithKnots(Trough(), {0.5}, {0.5})};
    for (const bool swapped : {false, true}) {
        INFO((swapped ? "swapped" : "in order"));
        const auto run = [&](const double height) {
            const Surface flat{KnottedWide(height)};
            return swapped ? Intersect(flat, Box2::Everything(), trough, Box2::Everything(),
                                       tolerance, ctx)
                           : Intersect(trough, Box2::Everything(), flat, Box2::Everything(),
                                       tolerance, ctx);
        };
        SECTION("within the tolerance, above and below: a declared tangency")
        {
            for (const double height : {0.5 * tolerance, -0.5 * tolerance}) {
                INFO("height " << height);
                const auto result = run(height);
                INFO(IntersectTest::ErrorText(result));
                REQUIRE(result.has_value());
                REQUIRE(result->Branches.size() == 1);
                const Stereon::IntersectionBranch& branch = result->Branches.front();
                REQUIRE(branch.Contact == Stereon::ContactType::Tangential);
                REQUIRE(branch.Transition == Stereon::SideTransition::Unresolved);
                REQUIRE(branch.IsCertified());
                REQUIRE(branch.Bound <= tolerance);
                for (const double t : IntersectTest::SamplesOf(branch.Range, 64)) {
                    const Point3 p = Eval(branch.Curve3d, t);
                    REQUIRE(std::abs(p.X - 0.5) <= 4.0 * ctx.GetResolution());
                    REQUIRE(std::min(std::abs(p.Z), std::abs(p.Z - height)) <=
                            4.0 * ctx.GetResolution());
                }
                IntersectTest::CheckToleranceEvidence(*result, tolerance);
            }
        }
        SECTION("four tolerances below: proved apart")
        {
            const auto result = run(-4.0 * tolerance);
            INFO(IntersectTest::ErrorText(result));
            REQUIRE(result.has_value());
            REQUIRE(result->IsEmpty());
        }
        SECTION("four tolerances above: two crossing lines, or a refusal, never a tangency")
        {
            const double height = 4.0 * tolerance;
            const auto result = run(height);
            INFO(IntersectTest::ErrorText(result));
            if (result) {
                REQUIRE(result->Branches.size() == 2);
                const double x = 0.5 * std::sqrt(height);
                for (const Stereon::IntersectionBranch& branch : result->Branches) {
                    REQUIRE(branch.Contact == Stereon::ContactType::Crossing);
                    for (const double t : IntersectTest::SamplesOf(branch.Range, 64)) {
                        const Point3 p = Eval(branch.Curve3d, t);
                        REQUIRE(std::abs(std::abs(p.X - 0.5) - x) <= 4.0 * ctx.GetResolution());
                        REQUIRE(std::abs(p.Z - height) <= 4.0 * ctx.GetResolution());
                    }
                }
            } else {
                REQUIRE(result.error().GetCode() == ErrorCode::IntersectionFailed);
            }
        }
    }
}

/// What stays out of scope fails closed.
TEST_CASE("multi-patch tangencies outside the declared geometry fail closed",
          "[intersect][generic][tangent][multipatch][special]")
{
    SECTION("the valley's ends where both domains end, with knots on both surfaces")
    {
        // A declared exclusion: neither surface is a graph over the other
        // past the ends.
        CheckRefused(WithKnots(Trough(), {0.5}, {0.5}), WithKnots(Flush(0.0), {0.5}, {0.5}));
    }
    SECTION("a valley along a double knot with a crease beyond rounding")
    {
        // The second arc's middle weight is off by 2^-30 of itself: the
        // jump in the partial across the knot is proved far larger than a
        // rounding, so no box may reach across it (TangentPieces.hpp).
        CheckRefused(TwoArcCylinderAt(-Pi / 2.0, 1.0 + 0x1p-30), Wide(-1.0));
    }
    SECTION("a valley with a cusp inside both surfaces")
    {
        // A singular point of the curve of tangency: no step is proved
        // across it.
        CheckRefused(CuspValley(), Wide(0.0));
    }
    SECTION("a closed valley inside both surfaces")
    {
        // It reaches no knot line of S along it from which to trace.
        CheckRefused(LoopValley(), Wide(0.0));
    }
}

/// The rounded weights of the double knot pinned as a refusal by #376: the
/// proved jump in the partial across the knot, a few roundings, is allowed
/// for in every enclosure (TangentPieces.hpp, "Allowances at joints"),
/// along the valley, beside it, and under it on the other surface.
TEST_CASE("a tangency along a knot line smooth only within rounding",
          "[intersect][generic][tangent][multipatch][rounded]")
{
    SECTION("the valley along a rational double knot, cos 30 degrees rounded")
    {
        CheckMoved(TwoArcCylinder(), Wide(-1.0), CylinderLine());
    }
    SECTION("the double knot beside the valley, five degrees away")
    {
        CheckMoved(TwoArcCylinderAt(-95.0 * Pi / 180.0), Wide(-1.0), CylinderLine());
    }
    SECTION("the foot along the other surface's rounded double knot")
    {
        // The cylinder of radius 1 inside one of radius 2 about (0, 0, 1),
        // x in [-1, 2], its double knot under their common line.
        const BSplineSurface outer = MovedPoles(TwoArcCylinder(), [](const Point3& p) {
            return Point3{3.0 * p.X - 1.0, 2.0 * p.Y, 2.0 * p.Z + 1.0};
        });
        CheckMoved(LyingCylinder(), outer, CylinderLine());
    }
    SECTION("knot insertion: along the axis, beside the valley, and on the plane")
    {
        CheckMoved(WithKnots(TwoArcCylinder(), {0.25}, {0.5}), Wide(-1.0), CylinderLine());
        CheckMoved(TwoArcCylinder(), WithKnots(Wide(-1.0), {WideAt(0.0)}, {WideAt(0.5)}),
                   CylinderLine());
    }
}

/// A closed chart's seam on, beside and away from the valley, of either
/// surface: a box reaches across the seam as across a knot line, its pieces
/// beyond relabelled (TangentPieces.hpp, "Across seams").
TEST_CASE("a tangency on a closed chart's seam or beside or across it",
          "[intersect][generic][tangent][multipatch][seam]")
{
    SECTION("an exact closed cylinder on a plane, the seam a quarter turn away or more")
    {
        // A knot along the axis keeps #371's seam ruling out of it.
        for (const int turns : {0, 1, 2}) {
            INFO("seam at " << turns << " quarter turns");
            CheckMoved(WithKnots(ClosedCylinder(turns), {}, {0.5}), Wide(-1.0), CylinderLine());
        }
    }
    SECTION("the seam on the valley")
    {
        CheckMoved(WithKnots(ClosedCylinder(3), {}, {0.5}), Wide(-1.0), CylinderLine());
        // Without the knot, #371's seam ruling answers it, as before.
        CheckMoved(ClosedCylinder(3), Wide(-1.0), CylinderLine());
    }
    SECTION("a torus on a plane: the valley round the axis across its seam")
    {
        CheckMoved(ExactTorus(0, 0), Square(-3.0, 3.0, -1.0), TorusCircle());
    }
    SECTION("a torus on a plane: the valley on the tube's seam")
    {
        CheckMoved(ExactTorus(1, 3), Square(-3.0, 3.0, -1.0), TorusCircle());
    }
}

/// Turning the closed chart moves its seam onto, beside and off the valley:
/// the same surface, the same answer.
TEST_CASE("turning a closed chart leaves a tangency's answer unchanged",
          "[intersect][generic][tangent][multipatch][seam][metamorphic]")
{
    for (const double u0 : {0.75, 0.75 - 0x1p-5, 0.75 - 0x1p-8, 0.75 + 0x1p-12, 0.125}) {
        INFO("seam at u0 = " << u0);
        CheckMoved(WithKnots(Reseamed(ClosedCylinder(0), u0), {}, {0.5}), Wide(-1.0),
                   CylinderLine());
    }
}

/// The quarter-circle valley pinned as a refusal by #376: it runs along v
/// where it leaves y = 0 and along u where it leaves x = 0, so the trace
/// hands over from one parameter across to the other on the way
/// (TangentBranch.hpp, "Turning").
TEST_CASE("a tangency that turns from one parameter line to the other",
          "[intersect][generic][tangent][multipatch][turning]")
{
    SECTION("the quarter circle on a plane")
    {
        CheckMoved(QuarterCircleValley(), Wide(0.0), QuarterCircle());
    }
    SECTION("knot insertion, across and along the turn")
    {
        CheckMoved(WithKnots(QuarterCircleValley(), {0.5}, {0.25}), Wide(0.0), QuarterCircle());
        CheckMoved(QuarterCircleValley(), KnottedWide(0.0), QuarterCircle());
    }
    SECTION("MR-04: reversed and transposed parameters")
    {
        CheckMoved(ReversedU(QuarterCircleValley()), Wide(0.0), QuarterCircle());
        CheckMoved(Transposed(QuarterCircleValley()), Transposed(Wide(0.0)), QuarterCircle());
    }
}

/// MR-01 and MR-03 on the seam, rounding and turning fixtures; MR-02 is in
/// every CheckMoved.
TEST_CASE("answers on seams and rounded or turning valleys move with the surfaces",
          "[intersect][generic][tangent][multipatch][metamorphic]")
{
    const BSplineSurface seam = WithKnots(ClosedCylinder(3), {}, {0.5});
    SECTION("MR-01: translations, exact in binary, including far placement")
    {
        for (const Point3 shift : {Point3{16.0, -32.0, 8.0}, Point3{1024.0, -2048.0, 512.0}}) {
            CheckMoved(seam, Wide(-1.0), CylinderLine(), {1.0, shift});
            CheckMoved(TwoArcCylinder(), Wide(-1.0), CylinderLine(), {1.0, shift});
            CheckMoved(QuarterCircleValley(), Wide(0.0), QuarterCircle(), {1.0, shift});
        }
    }
    SECTION("MR-03: scaling by powers of two, with the tolerance and resolution")
    {
        for (const int k : {-6, 3}) {
            CheckMoved(seam, Wide(-1.0), CylinderLine(), {std::ldexp(1.0, k), Point3{}});
            CheckMoved(TwoArcCylinder(), Wide(-1.0), CylinderLine(),
                       {std::ldexp(1.0, k), Point3{}});
            CheckMoved(QuarterCircleValley(), Wide(0.0), QuarterCircle(),
                       {std::ldexp(1.0, k), Point3{}});
        }
    }
}

/// Near events on the seam, rounding and turning fixtures: within the
/// tolerance, a declared tangency; four tolerances below, proved apart; four
/// above, crossings or a refusal, never a tangency. Both orders.
TEST_CASE("near tangencies on seams and rounded or turning valleys",
          "[intersect][generic][tangent][multipatch][near-event]")
{
    struct Fixture {
        const char* Name;
        BSplineSurface Curved;
        std::function<BSplineSurface(double)> Flat;
        double Base;
    };
    const std::vector<Fixture> fixtures{
        {"seam", WithKnots(ClosedCylinder(3), {}, {0.5}), Wide, -1.0},
        {"rounded", TwoArcCylinder(), Wide, -1.0},
        {"turning", QuarterCircleValley(), Wide, 0.0},
    };
    for (const Fixture& f : fixtures) {
        for (const bool swapped : {false, true}) {
            INFO(f.Name << (swapped ? " swapped" : " in order"));
            const Surface curved{f.Curved};
            const auto run = [&](const double offset) {
                const Surface flat{f.Flat(f.Base + offset)};
                return swapped ? Intersect(flat, Box2::Everything(), curved, Box2::Everything(),
                                           tolerance, ctx)
                               : Intersect(curved, Box2::Everything(), flat, Box2::Everything(),
                                           tolerance, ctx);
            };
            for (const double offset : {0.5 * tolerance, -0.5 * tolerance}) {
                INFO("offset " << offset);
                const auto result = run(offset);
                INFO(IntersectTest::ErrorText(result));
                REQUIRE(result.has_value());
                REQUIRE(result->Branches.size() == 1);
                const Stereon::IntersectionBranch& branch = result->Branches.front();
                REQUIRE(branch.Contact == Stereon::ContactType::Tangential);
                REQUIRE(branch.Transition == Stereon::SideTransition::Unresolved);
                REQUIRE(branch.IsCertified());
                REQUIRE(branch.Bound <= tolerance);
                IntersectTest::CheckToleranceEvidence(*result, tolerance);
            }
            {
                // The plane four tolerances below each curved surface.
                const auto result = run(-4.0 * tolerance);
                INFO("apart: " << IntersectTest::ErrorText(result));
                REQUIRE(result.has_value());
                REQUIRE(result->IsEmpty());
            }
            {
                const auto result = run(4.0 * tolerance);
                INFO("crossing: " << IntersectTest::ErrorText(result));
                if (result) {
                    REQUIRE(result->Branches.size() == 2);
                    for (const Stereon::IntersectionBranch& branch : result->Branches) {
                        REQUIRE(branch.Contact == Stereon::ContactType::Crossing);
                    }
                } else {
                    REQUIRE(result.error().GetCode() == ErrorCode::IntersectionFailed);
                }
            }
        }
    }
}
