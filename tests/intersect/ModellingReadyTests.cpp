// SPDX-FileCopyrightText: 2026 Onur Tuncer and Stereon contributors
// SPDX-License-Identifier: MPL-2.0
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

// The obligations of ADR-0060's modelling-ready record (bench/ModellingReady.hpp),
// which decide whether a case of a B2.M benchmark row counts as qualified:
// a record built by hand from a closed form meets them, and each defect
// the ADR names for the adapter is rejected under its own counter.

#include "Json.hpp"

#include <catch2/catch_test_macros.hpp>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <filesystem>
#include <functional>
#include <limits>
#include <map>
#include <numbers>
#include <optional>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

import Stereon.Intersect;

#include "../../bench/IntersectCases.hpp"
#include "../../bench/ModellingReady.hpp"

namespace {

namespace M = StereonBench::B2::M;
using Stereon::Box2;
using Stereon::Interval;
using Stereon::Point2;
using Stereon::Point3;
using Stereon::Vec3;
using StereonBench::B2::Shape;
using StereonBench::B2::SsiCase;

constexpr double pi = std::numbers::pi;

/// The plane z = 0 against the unit sphere about the origin: the unit
/// circle, at the sphere's parameters (t, 0) and the plane's (cos t, sin t).
SsiCase PlaneSphere(const Box2& onSphere)
{
    const Vec3 x{1.0, 0.0, 0.0};
    const Vec3 y{0.0, 1.0, 0.0};
    return {"plane-sphere/equator",
            Stereon::Surface{Stereon::Plane{Point3{0.0, 0.0, 0.0}, x, y}},
            Box2{Interval{-2.0, 2.0}, Interval{-2.0, 2.0}},
            Stereon::Surface{Stereon::Sphere{Point3{0.0, 0.0, 0.0}, 1.0, x, y}},
            onSphere,
            1e-6,
            1.0,
            Point3{0.0, 0.0, 0.0},
            {Shape{1, 0, false, true}},
            {}};
}

/// The sphere's whole chart.
const Box2 WholeSphere{Interval{0.0, 2.0 * pi}, Interval{-pi / 2.0, pi / 2.0}};

/// The closed form as a record, on the angle t in [0, 2 pi].
M::Answer Equator()
{
    M::Answer answer;
    answer.Done = true;
    answer.Branches.push_back({[](const double t) { return Point3{std::cos(t), std::sin(t), 0.0}; },
                               [](const double t) { return Point2{std::cos(t), std::sin(t)}; },
                               [](const double t) { return Point2{t, 0.0}; }, 0.0, 2.0 * pi, true,
                               true, 0.0, 2.0 * pi});
    return answer;
}

/// The score of one case's record alone.
M::Score Scored(const SsiCase& c, const M::Answer& answer)
{
    M::Score score;
    M::ScoreCase(c, answer, score);
    return score;
}

} // namespace

/// Oracle: the closed-form circle. It meets every obligation, so the case
/// counts as qualified and no counter moves.
TEST_CASE("a closed-form modelling-ready record qualifies its case",
          "[intersect][benchmark][modelling-ready]")
{
    const M::Score score = Scored(PlaneSphere(WholeSphere), Equator());
    REQUIRE(score.Manifest == 1.0);
    REQUIRE(score.Qualified == 1.0);
    REQUIRE(score.Failures() == 0.0);
}

/// Each defect leaves the case unqualified, under the counter that names it
/// and no other.
TEST_CASE("a defective modelling-ready record is rejected under its own counter",
          "[intersect][benchmark][modelling-ready]")
{
    const SsiCase c = PlaneSphere(WholeSphere);
    M::Answer answer = Equator();

    SECTION("a pcurve is omitted")
    {
        answer.Branches[0].OnB = {};
        const M::Score score = Scored(c, answer);
        REQUIRE(score.MissingPcurves == 1.0);
        REQUIRE(score.Failures() == 1.0);
        REQUIRE(score.Qualified == 0.0);
    }
    SECTION("a pcurve runs on another parameter than the curve")
    {
        // The same locus, a quarter turn ahead: every sampled point is still
        // on the circle, and none is the curve's point at that parameter.
        answer.Branches[0].OnB = [](const double t) { return Point2{t + pi / 2.0, 0.0}; };
        const M::Score score = Scored(c, answer);
        REQUIRE(score.CorrespondenceFailures == 1.0);
        REQUIRE(score.Failures() == 1.0);
        REQUIRE(score.Qualified == 0.0);
    }
    SECTION("the curve lies off a surface by more than the tolerance")
    {
        // Twice the reach: the tolerance asked for, or the resolution.
        const double off = 2.0 * M::Reach(c);
        answer.Branches[0].Curve = [off](const double t) {
            return Point3{std::cos(t), std::sin(t), off};
        };
        const M::Score score = Scored(c, answer);
        REQUIRE(score.CorrespondenceFailures == 1.0);
        REQUIRE(score.Qualified == 0.0);
    }
    SECTION("a pcurve does not cover the branch's range")
    {
        answer.Branches[0].CoversA = false;
        const M::Score score = Scored(c, answer);
        REQUIRE(score.RangeFailures == 1.0);
        REQUIRE(score.Failures() == 1.0);
        REQUIRE(score.Qualified == 0.0);
    }
    SECTION("an unbounded branch where a requested box is bounded")
    {
        answer.Branches[0].Last = std::numeric_limits<double>::infinity();
        const M::Score score = Scored(c, answer);
        REQUIRE(score.RangeFailures == 1.0);
        REQUIRE(score.Qualified == 0.0);
    }
    SECTION("a pcurve leaves the requested box")
    {
        // Half the sphere is requested: the whole circle is not inside it.
        const SsiCase half = PlaneSphere(Box2{Interval{0.0, pi}, Interval{-pi / 2.0, pi / 2.0}});
        const M::Score score = Scored(half, answer);
        REQUIRE(score.DomainFailures == 1.0);
        REQUIRE(score.Failures() == 1.0);
        REQUIRE(score.Qualified == 0.0);
    }
    SECTION("a contact's parameters are another point's")
    {
        answer.Branches.clear();
        answer.Contacts.push_back({Point3{1.0, 0.0, 0.0}, Point2{1.0, 0.0}, Point2{pi, 0.0}});
        const M::Score score = Scored(c, answer);
        REQUIRE(score.ContactFailures == 1.0);
        REQUIRE(score.Qualified == 0.0);
    }
    SECTION("no answer is not an empty answer")
    {
        const M::Score score = Scored(c, M::Answer{});
        REQUIRE(score.CoverageFailures == 1.0);
        REQUIRE(score.Qualified == 0.0);
    }
    SECTION("output the record cannot carry")
    {
        answer.Unrepresented = 2;
        const M::Score score = Scored(c, answer);
        REQUIRE(score.CoverageFailures == 2.0);
        REQUIRE(score.Qualified == 0.0);
    }
    SECTION("a failed conversion")
    {
        answer.ConversionFailures = 1;
        const M::Score score = Scored(c, answer);
        REQUIRE(score.ConversionFailures == 1.0);
        REQUIRE(score.Qualified == 0.0);
    }
}

/// A periodic parameter may be reported on another lift of the chart when
/// the requested box is the whole turn: the same record a turn further on
/// still qualifies.
TEST_CASE("a pcurve on another lift of a whole periodic box qualifies",
          "[intersect][benchmark][modelling-ready]")
{
    M::Answer answer = Equator();
    answer.Branches[0].OnB = [](const double t) { return Point2{t - 2.0 * pi, 0.0}; };
    const M::Score score = Scored(PlaneSphere(WholeSphere), answer);
    REQUIRE(score.Failures() == 0.0);
    REQUIRE(score.Qualified == 1.0);
}

/// An overlap of the case needs the regions it covers on both surfaces: a
/// library that reports nothing, or a flag alone, does not cover the case.
TEST_CASE("an overlap without its regions is a coverage failure",
          "[intersect][benchmark][modelling-ready]")
{
    SsiCase c = PlaneSphere(WholeSphere);
    c.Readings = {Shape{0, 0, true, true}};
    M::Answer answer;
    answer.Done = true;

    REQUIRE(Scored(c, answer).CoverageFailures == 1.0);
    answer.OverlapFlagOnly = true;
    REQUIRE(Scored(c, answer).CoverageFailures == 1.0);
    answer.OverlapWithDomains = true;
    const M::Score score = Scored(c, answer);
    REQUIRE(score.CoverageFailures == 0.0);
    REQUIRE(score.Qualified == 1.0);
}
