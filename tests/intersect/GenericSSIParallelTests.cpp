// SPDX-FileCopyrightText: 2026 Onur Tuncer and Stereon contributors
// SPDX-License-Identifier: MPL-2.0
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

// ADR-0007, G1, for the generic SSI search per patch pair: the same bytes,
// error messages included, with the serial scheduler and with 1, 2, 8 and
// 32 threads, twice each. The fixtures cover a search whose pending pairs
// are all walked in parallel (transverse branches over many Bezier patches,
// a rational surface across its seam and double knots), one whose pairs
// defer to the serial search (a transverse node, settled by the node proof
// and carving later pairs), and one that fails closed.

#include <catch2/catch_test_macros.hpp>

#include <array>
#include <bit>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <string>
#include <vector>

import Stereon.Intersect;

using Stereon::Box2;
using Stereon::BSplineSurface;
using Stereon::Context;
using Stereon::Interval;
using Stereon::Point3;
using Stereon::Scheduler;
using Stereon::Surface;
using Stereon::Vec3;

namespace {

/// The serial scheduler: the reference of every comparison.
Context Serial()
{
    return Context::Default().WithScheduler(Scheduler::Serial);
}

/// The parallel scheduler on a pool of `count` threads.
Context Threads(const unsigned count)
{
    return Context::Default().WithScheduler(Scheduler::Parallel).WithThreadCount(count);
}

/// A bilinear sheet through o spanned by eu and ev.
BSplineSurface Sheet(const Point3& o, const Vec3& eu, const Vec3& ev)
{
    const std::vector<Point3> poles{o, o + ev, o + eu, o + eu + ev};
    const std::vector<double> knots{0.0, 0.0, 1.0, 1.0};
    const auto made = Stereon::MakeBSplineSurface(1, 1, knots, knots, poles, {});
    REQUIRE(made.has_value());
    return *made;
}

/// z = (x - 1/2)^2 + (y - 1/2)^2 over the unit square, biquadratic, with
/// knots inserted at every tenth along both directions: the same surface
/// in a hundred Bezier patches, so that the search starts with more pending
/// pairs than its frontier.
BSplineSurface FinelyKnottedParaboloid()
{
    const std::array<double, 3> a{0.25, -0.25, 0.25};
    std::vector<Point3> poles;
    for (std::size_t i = 0; i < 3; ++i) {
        for (std::size_t j = 0; j < 3; ++j) {
            poles.push_back(
                {static_cast<double>(i) / 2.0, static_cast<double>(j) / 2.0, a.at(i) + a.at(j)});
        }
    }
    const std::vector<double> knots{0.0, 0.0, 0.0, 1.0, 1.0, 1.0};
    auto s = Stereon::MakeBSplineSurface(2, 2, knots, knots, poles, {});
    REQUIRE(s.has_value());
    for (const auto direction : {Stereon::ParameterDirection::U, Stereon::ParameterDirection::V}) {
        for (int k = 1; k < 10; ++k) {
            s = Stereon::InsertKnot(*s, direction, 0.1 * k);
            REQUIRE(s.has_value());
        }
    }
    return *s;
}

/// The unit cylinder about the y axis for y in [-1, 1], exact: a rational
/// quadratic circle of nine poles in u (double knots at the quarters).
BSplineSurface Cylinder()
{
    const double w = std::sqrt(0.5);
    const std::array<std::array<double, 2>, 9> xz{{{1.0, 0.0},
                                                   {1.0, 1.0},
                                                   {0.0, 1.0},
                                                   {-1.0, 1.0},
                                                   {-1.0, 0.0},
                                                   {-1.0, -1.0},
                                                   {0.0, -1.0},
                                                   {1.0, -1.0},
                                                   {1.0, 0.0}}};
    std::vector<Point3> poles;
    std::vector<double> weights;
    for (std::size_t i = 0; i < xz.size(); ++i) {
        for (const double y : {-1.0, 1.0}) {
            poles.push_back({xz.at(i)[0], y, xz.at(i)[1]});
            weights.push_back(i % 2 == 1 ? w : 1.0);
        }
    }
    const std::vector<double> knotsU{0.0, 0.0,  0.0,  0.25, 0.25, 0.5,
                                     0.5, 0.75, 0.75, 1.0,  1.0,  1.0};
    const std::vector<double> knotsV{0.0, 0.0, 1.0, 1.0};
    const auto made = Stereon::MakeBSplineSurface(2, 1, knotsU, knotsV, poles, weights);
    REQUIRE(made.has_value());
    return *made;
}

/// z = x' y', bilinear over the unit square: a transverse node with the
/// plane z = 0 at its centre.
BSplineSurface Saddle()
{
    const std::vector<Point3> poles{
        {0.0, 0.0, 0.25}, {0.0, 1.0, -0.25}, {1.0, 0.0, -0.25}, {1.0, 1.0, 0.25}};
    const std::vector<double> knots{0.0, 0.0, 1.0, 1.0};
    const auto made = Stereon::MakeBSplineSurface(1, 1, knots, knots, poles, {});
    REQUIRE(made.has_value());
    return *made;
}

/// The plane z = h over the unit square.
BSplineSurface Flat(const double h)
{
    return Sheet({0.0, 0.0, h}, {1.0, 0.0, 0.0}, {0.0, 1.0, 0.0});
}

/// A double's bit pattern, appended.
void Bits(std::vector<std::uint64_t>& out, const double x)
{
    out.push_back(std::bit_cast<std::uint64_t>(x));
}

/// The result as bit patterns: every point; every branch's range, kind,
/// bound and its three curves at seventeen parameters across the range;
/// or the error's code and message, character by character.
std::vector<std::uint64_t> Fingerprint(const Surface& a, const Surface& b, const double tolerance,
                                       const Context& ctx)
{
    const auto result = Intersect(a, Box2::Everything(), b, Box2::Everything(), tolerance, ctx);
    std::vector<std::uint64_t> out;
    if (!result) {
        out.push_back(0xE000 + static_cast<std::uint64_t>(result.error().GetCode()));
        for (const char c : std::string{result.error().GetMessage()}) {
            out.push_back(static_cast<unsigned char>(c));
        }
        return out;
    }
    for (const auto& p : result->Points) {
        for (const double x : {p.Position.X, p.Position.Y, p.Position.Z, p.OnA.X, p.OnA.Y, p.OnB.X,
                               p.OnB.Y, p.Bound}) {
            Bits(out, x);
        }
    }
    for (const auto& branch : result->Branches) {
        const double lo = branch.Range.GetLower();
        const double hi = branch.Range.GetUpper();
        for (const double x : {lo, hi, branch.Bound}) {
            Bits(out, x);
        }
        out.push_back(static_cast<std::uint64_t>(branch.Contact));
        out.push_back(static_cast<std::uint64_t>(branch.Transition));
        out.push_back(static_cast<std::uint64_t>(branch.BoundCause));
        for (int k = 0; k <= 16; ++k) {
            const double t = k == 16 ? hi : lo + (hi - lo) * (k / 16.0);
            const auto p = Eval(branch.Curve3d, t);
            const auto pa = Eval(branch.OnA, t);
            const auto pb = Eval(branch.OnB, t);
            for (const double x : {p.X, p.Y, p.Z, pa.X, pa.Y, pb.X, pb.Y}) {
                Bits(out, x);
            }
        }
    }
    out.push_back(result->Points.size());
    out.push_back(result->Branches.size());
    out.push_back(result->Overlaps.size());
    return out;
}

/// The serial fingerprint, and the same at every thread count, twice.
void CheckThreadCounts(const Surface& a, const Surface& b, const double tolerance)
{
    const std::vector<std::uint64_t> reference = Fingerprint(a, b, tolerance, Serial());
    for (const unsigned count : {1U, 2U, 8U, 32U}) {
        CAPTURE(count);
        REQUIRE(Fingerprint(a, b, tolerance, Threads(count)) == reference);
        REQUIRE(Fingerprint(a, b, tolerance, Threads(count)) == reference);
    }
}

} // namespace

/// Pending pairs past the frontier from the start: every walk clean and
/// taken as it stands.
TEST_CASE("a parallel generic SSI over many patch pairs gives the serial bytes",
          "[intersect][generic][determinism]")
{
    const Surface bowl{FinelyKnottedParaboloid()};
    const Surface tilted{Sheet({-0.25, -0.25, 0.08}, {1.5, 0.0, 0.06}, {0.0, 1.5, 0.03})};
    const auto serial =
        Intersect(bowl, Box2::Everything(), tilted, Box2::Everything(), 1e-7, Serial());
    REQUIRE(serial.has_value());
    REQUIRE_FALSE(serial->Branches.empty());
    CheckThreadCounts(bowl, tilted, 1e-7);
    CheckThreadCounts(tilted, bowl, 1e-7);
}

/// A rational surface across its seam and double knots, one chain.
TEST_CASE("a parallel generic SSI across a rational seam gives the serial bytes",
          "[intersect][generic][determinism]")
{
    const Surface cylinder{Cylinder()};
    const Surface oblique{Sheet({-1.5, 0.1 - 0.45 - 0.3, -1.5}, {3.0, 0.9, 0.0}, {0.0, 0.6, 3.0})};
    const auto serial =
        Intersect(cylinder, Box2::Everything(), oblique, Box2::Everything(), 1e-7, Serial());
    REQUIRE(serial.has_value());
    REQUIRE_FALSE(serial->Branches.empty());
    CheckThreadCounts(cylinder, oblique, 1e-7);
}

/// A transverse node: four chains assembled in parallel.
TEST_CASE("a parallel generic SSI that settles a node gives the serial bytes",
          "[intersect][generic][determinism]")
{
    const Surface saddle{Saddle()};
    const Surface plane{Flat(0.0)};
    const auto serial =
        Intersect(saddle, Box2::Everything(), plane, Box2::Everything(), 1e-7, Serial());
    REQUIRE(serial.has_value());
    REQUIRE(serial->Branches.size() == 4);
    CheckThreadCounts(saddle, plane, 1e-7);
    CheckThreadCounts(plane, saddle, 1e-7);
}

/// Walks that defer to the serial search, and the serial error at the end.
TEST_CASE("a parallel generic SSI that fails closed fails as the serial one",
          "[intersect][generic][determinism]")
{
    const Surface a{Flat(0.0)};
    const Surface b{Flat(1e-7)};
    const auto serial = Intersect(a, Box2::Everything(), b, Box2::Everything(), 1e-6, Serial());
    REQUIRE_FALSE(serial.has_value());
    CheckThreadCounts(a, b, 1e-6);
}
