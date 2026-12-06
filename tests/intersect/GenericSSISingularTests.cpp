// SPDX-FileCopyrightText: 2026 Onur Tuncer and Stereon contributors
// SPDX-License-Identifier: MPL-2.0
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

// Higher-order singularities in the generic SSI (ADR-0010): branch points
// where the height's Hessian is degenerate, so that no transverse node is
// proved there. Three lines through a point (six half-branches), a cusp (two)
// and two parabolas tangent at a point (four), each against a plane, the
// plane polynomial or rational. Each answer is held to a closed form written
// here: the point, the ends of its branches on the domain's boundary, the
// curve every sample lies on. The same answer, moved accordingly, under
// exchange of the surfaces, reversal and transposition of parameters, a far
// translation and scaling by powers of two (ADR-0053, MR-01 to MR-04). A
// degenerate isolated touch and a curve of singular points fail closed.

#include <catch2/catch_test_macros.hpp>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <functional>
#include <limits>
#include <string>
#include <vector>

import Stereon.Intersect;

#include "Checks.hpp"

using Stereon::Box2;
using Stereon::BSplineSurface;
using Stereon::Context;
using Stereon::ErrorCode;
using Stereon::Point3;
using Stereon::Surface;

namespace {

const Context ctx = Context::Default();
constexpr double tolerance = 1e-6;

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

/// The graph z = sum c[p][q] x'^p y'^q over the unit square, of degrees
/// (n, m), x = u and y = v.
BSplineSurface PolynomialGraph(const std::size_t n, const std::size_t m,
                               const std::vector<std::vector<double>>& c)
{
    std::vector<Point3> poles;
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
        }
    }
    const auto knots = [](const std::size_t d) {
        std::vector<double> k(d + 1, 0.0);
        k.insert(k.end(), d + 1, 1.0);
        return k;
    };
    const auto made = Stereon::MakeBSplineSurface(static_cast<int>(n), static_cast<int>(m),
                                                  knots(n), knots(m), poles, {});
    REQUIRE(made.has_value());
    return *made;
}

/// z = x'^2 y' - x' y'^2 = x' y' (x' - y'): the lines x' = 0, y' = 0 and
/// x' = y' through the centre.
BSplineSurface ThreeLines()
{
    return PolynomialGraph(2, 2, {{}, {0.0, 0.0, -1.0}, {0.0, 1.0}});
}

/// z = y'^2 - x'^3: the cusp y'^2 = x'^3, x' >= 0.
BSplineSurface Cusp()
{
    return PolynomialGraph(3, 2, {{0.0, 0.0, 1.0}, {}, {}, {-1.0}});
}

/// z = y'^2 - x'^4 = (y' - x'^2)(y' + x'^2): two parabolas tangent at the
/// centre.
BSplineSurface Tacnode()
{
    return PolynomialGraph(4, 2, {{0.0, 0.0, 1.0}, {}, {}, {}, {-1.0}});
}

/// z = x'^4 + y'^4: a touch of the plane at the centre, its Hessian zero.
BSplineSurface FlatBottom()
{
    return PolynomialGraph(4, 4, {{0.0, 0.0, 0.0, 0.0, 1.0}, {}, {}, {}, {1.0}});
}

/// z = (x'^2 - y'^2)^2: tangent to the plane along both diagonals.
BSplineSurface Diagonals()
{
    return PolynomialGraph(4, 4, {{0.0, 0.0, 0.0, 0.0, 1.0}, {}, {0.0, 0.0, -2.0}, {}, {1.0}});
}

/// z = 0 over [-1, 2]^2, bilinear; rational with the weights given, which
/// reparameterize it and keep it the plane.
BSplineSurface Flat(const std::vector<double>& weights = {})
{
    const std::vector<Point3> poles{
        {-1.0, -1.0, 0.0}, {-1.0, 2.0, 0.0}, {2.0, -1.0, 0.0}, {2.0, 2.0, 0.0}};
    const std::vector<double> knots{0.0, 0.0, 1.0, 1.0};
    const auto made = Stereon::MakeBSplineSurface(1, 1, knots, knots, poles, weights);
    REQUIRE(made.has_value());
    return *made;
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

/// The same surface, u running backwards: poles reversed along u.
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

/// The context with its resolution and ceiling scaled by a power of two,
/// the ceiling moved first when both grow.
Context Scaled(const double scale)
{
    const double resolution = ctx.GetResolution() * scale;
    const double ceiling = ctx.GetToleranceCeiling() * scale;
    return scale >= 1.0 ? ctx.WithToleranceCeiling(ceiling).WithResolution(resolution)
                        : ctx.WithResolution(resolution).WithToleranceCeiling(ceiling);
}

// --- The closed-form oracle -------------------------------------------------

/// What a case must answer: the point, the ends of its branches, and how
/// far a point is from the closed-form curve, all in the input's own space.
struct Expected {
    Point3 Node;
    std::vector<Point3> Ends;
    std::function<double(const Point3&)> OffCurve;
};

/// The three lines on z = 0, ending on the unit square's sides and corners.
Expected Lines()
{
    return {{0.5, 0.5, 0.0},
            {Point3{0.5, 0.0, 0.0}, Point3{0.5, 1.0, 0.0}, Point3{0.0, 0.5, 0.0},
             Point3{1.0, 0.5, 0.0}, Point3{0.0, 0.0, 0.0}, Point3{1.0, 1.0, 0.0}},
            [](const Point3& p) {
                const double x = p.X - 0.5;
                const double y = p.Y - 0.5;
                return std::max(std::abs(p.Z),
                                std::min({std::abs(x), std::abs(y), std::abs(x - y)}));
            }};
}

/// y'^2 = x'^3 on z = 0, its two halves ending on x = 1 at y' = +-2^-3/2.
Expected CuspCurve()
{
    const double y = std::pow(0.5, 1.5);
    return {{0.5, 0.5, 0.0},
            {Point3{1.0, 0.5 + y, 0.0}, Point3{1.0, 0.5 - y, 0.0}},
            [](const Point3& p) {
                const double x = p.X - 0.5;
                const double yy = p.Y - 0.5;
                return std::max(std::abs(p.Z), std::abs(yy * yy - x * x * x));
            }};
}

/// y' = +-x'^2 on z = 0, ending on x = 0 and x = 1 at y' = +-1/4.
Expected Parabolas()
{
    return {{0.5, 0.5, 0.0},
            {Point3{0.0, 0.75, 0.0}, Point3{0.0, 0.25, 0.0}, Point3{1.0, 0.75, 0.0},
             Point3{1.0, 0.25, 0.0}},
            [](const Point3& p) {
                const double x = p.X - 0.5;
                const double y = p.Y - 0.5;
                return std::max(std::abs(p.Z), std::abs(std::abs(y) - x * x));
            }};
}

/// The result is the closed form, moved: one certified branch per end, each
/// from the point, every sample on the curve, one connected curve.
void CheckSingular(const Stereon::SurfaceSurfaceIntersection& r, const Surface& a, const Surface& b,
                   const Expected& e, const Motion& motion, const double resolution)
{
    REQUIRE(r.Overlaps.empty());
    REQUIRE(r.Points.empty());
    REQUIRE(r.Branches.size() == e.Ends.size());
    REQUIRE(IntersectTest::ConnectivityOf(r, 1e-9 * motion.Scale).Curves == 1);
    const double reach = 4.0 * resolution / motion.Scale;
    const double largest =
        std::max({std::abs(motion.Shift.X), std::abs(motion.Shift.Y), std::abs(motion.Shift.Z)}) +
        3.0 * motion.Scale;
    const double rounding = 4.0 * std::numeric_limits<double>::epsilon() * largest;
    std::vector<bool> matched(e.Ends.size(), false);
    for (const Stereon::IntersectionBranch& branch : r.Branches) {
        REQUIRE(branch.IsCertified());
        REQUIRE(branch.Bound <= resolution);
        REQUIRE(IntersectTest::PcurveDeviation(branch, a, b, 64) <=
                branch.Bound + 1e-12 * motion.Scale + rounding);
        Point3 first = motion.Back(Eval(branch.Curve3d, branch.Range.GetLower()));
        Point3 last = motion.Back(Eval(branch.Curve3d, branch.Range.GetUpper()));
        if (Distance(last, e.Node) < Distance(first, e.Node)) {
            std::swap(first, last);
        }
        INFO("branch from (" << first.X << ", " << first.Y << ", " << first.Z << ") to (" << last.X
                             << ", " << last.Y << ", " << last.Z << ")");
        REQUIRE(Distance(first, e.Node) <= reach);
        bool found = false;
        for (std::size_t k = 0; k < e.Ends.size(); ++k) {
            if (!matched[k] && Distance(last, e.Ends[k]) <= reach) {
                matched[k] = found = true;
                break;
            }
        }
        REQUIRE(found);
        for (const double t : IntersectTest::SamplesOf(branch.Range, 64)) {
            REQUIRE(e.OffCurve(motion.Back(Eval(branch.Curve3d, t))) <= reach);
        }
    }
}

/// Intersect the moved surfaces with the tolerance and resolution scaled
/// alike, in both orders, and check each against the moved closed form.
void CheckMoved(const BSplineSurface& sa, const BSplineSurface& sb, const Expected& e,
                const Motion& motion)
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
        CheckSingular(*result, swapped ? b : a, swapped ? a : b, e, motion, scaled.GetResolution());
    }
}

} // namespace

/// Three lines through a point: six half-branches, the Hessian zero there.
TEST_CASE("three lines through a point end six branches there", "[intersect][generic][singular]")
{
    // Before higher-order singularities were settled, this failed closed.
    CheckMoved(ThreeLines(), Flat(), Lines(), {});
}

/// A cusp and a tacnode against a plane, polynomial and rational.
TEST_CASE("a cusp and two tangent parabolas end their branches at the singular point",
          "[intersect][generic][singular]")
{
    CheckMoved(Cusp(), Flat(), CuspCurve(), {});
    CheckMoved(Tacnode(), Flat(), Parabolas(), {});
    CheckMoved(ThreeLines(), Flat({1.0, 3.0, 2.0, 6.0}), Lines(), {});
}

/// MR-01 to MR-04 on the singular fixtures.
TEST_CASE("singular answers move with the surfaces", "[intersect][generic][singular][metamorphic]")
{
    SECTION("MR-01: translations, exact in binary")
    {
        for (const Point3 shift : {Point3{16.0, -32.0, 8.0}, Point3{-4096.0, 256.0, 1024.0}}) {
            CheckMoved(ThreeLines(), Flat(), Lines(), {1.0, shift});
        }
    }
    SECTION("MR-03: scaling by powers of two, with the tolerance and resolution")
    {
        for (const int k : {-6, 10}) {
            CheckMoved(Cusp(), Flat(), CuspCurve(), {std::ldexp(1.0, k), Point3{}});
        }
    }
    SECTION("MR-04: reversed and transposed parameters leave the curves in place")
    {
        CheckMoved(ReversedU(ThreeLines()), Transposed(Flat()), Lines(), {});
        CheckMoved(Transposed(Tacnode()), ReversedU(Flat()), Parabolas(), {});
    }
    // MR-02, the exchange of the surfaces, is in every CheckMoved.
}

TEST_CASE("TMPTAC", "[tmptac]")
{
    CheckMoved(Tacnode(), Flat(), Parabolas(), {});
}

TEST_CASE("TMPRAT", "[tmprat]")
{
    CheckMoved(ThreeLines(), Flat({1.0, 3.0, 2.0, 6.0}), Lines(), {});
}

/// Sub-cases the proof does not settle, failing closed.
TEST_CASE("singularities the proof does not settle fail closed",
          "[intersect][generic][singular][special]")
{
    const Surface flat{Flat()};
    for (const BSplineSurface& s : {FlatBottom(), Diagonals()}) {
        const Surface other{s};
        for (const bool swapped : {false, true}) {
            const auto result = swapped ? Intersect(flat, Box2::Everything(), other,
                                                    Box2::Everything(), tolerance, ctx)
                                        : Intersect(other, Box2::Everything(), flat,
                                                    Box2::Everything(), tolerance, ctx);
            INFO(IntersectTest::ErrorText(result));
            REQUIRE_FALSE(result.has_value());
            REQUIRE(result.error().GetCode() == ErrorCode::IntersectionFailed);
        }
    }
}
