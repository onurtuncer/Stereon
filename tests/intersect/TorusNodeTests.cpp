// SPDX-FileCopyrightText: 2026 Onur Tuncer and Stereon contributors
// SPDX-License-Identifier: MPL-2.0
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

// The plane at the inner radius of a ring torus (RS-0003), beyond the corpus
// fixtures of SurfaceCorpusTests.cpp: equivalent frames, scales, the resolved
// sections on either side of the node, and the inputs the closed form leaves
// to the trace.

#include <catch2/catch_test_macros.hpp>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <numbers>
#include <string>
#include <vector>

import Stereon.Intersect;

#include "Checks.hpp"

using IntersectTest::ctx;
using Stereon::Box2;
using Stereon::Interval;
using Stereon::Plane;
using Stereon::Point3;
using Stereon::Surface;
using Stereon::SurfaceSurfaceIntersection;
using Stereon::Torus;
using Stereon::Vec3;

namespace {

const Vec3 X{1.0, 0.0, 0.0};
const Vec3 Y{0.0, 1.0, 0.0};
const Vec3 Z{0.0, 0.0, 1.0};

struct Section {
    std::string Name;
    Plane Flat;
    Torus Ring;
};

/// The plane x = 2 and the torus (3, 1) about z: the node is at (2, 0, 0).
const Plane flat{Point3{2.0, 0.0, 0.0}, Y, Z};
const Torus ring{Point3{}, 3.0, 1.0, X, Y, true};

/// How far a point is from the torus, from its implicit form.
double OffTorus(const Torus& torus, const Point3& p)
{
    const Vec3 d = p - torus.Center;
    const Vec3 axis = Cross(torus.XAxis, torus.YAxis);
    const double z = Dot(d, axis);
    const double rho = Length(d - z * axis);
    return std::abs(std::hypot(rho - torus.MajorRadius, z) - torus.MinorRadius);
}

/// Every branch certified, its curve and pcurves agreeing, and its points on
/// the plane and the torus by their own equations.
void CheckOnBoth(const SurfaceSurfaceIntersection& result, const Section& s, const bool swapped)
{
    const Surface plane{s.Flat};
    const Surface torus{s.Ring};
    const double resolution = ctx.GetResolution();
    const Vec3 normal = Cross(s.Flat.XAxis, s.Flat.YAxis);
    for (const Stereon::IntersectionBranch& branch : result.Branches) {
        CHECK(branch.IsCertified());
        CHECK(branch.Bound <= resolution);
        CHECK(IntersectTest::PcurveDeviation(branch, swapped ? torus : plane,
                                             swapped ? plane : torus, 200) <= resolution);
        double worst = 0.0;
        for (const double t : IntersectTest::SamplesOf(branch.Range, 200)) {
            const Point3 p = Eval(branch.Curve3d, t);
            worst = std::max(worst, OffTorus(s.Ring, p));
            worst = std::max(worst, std::abs(Dot(p - s.Flat.Origin, normal)));
        }
        CHECK(worst <= resolution);
    }
}

/// The section's plane and torus intersected over their whole charts, the
/// torus first when swapped.
Stereon::Result<SurfaceSurfaceIntersection> Meet(const Section& s, const bool swapped)
{
    const Surface plane{s.Flat};
    const Surface torus{s.Ring};
    return swapped ? Intersect(torus, plane, ctx) : Intersect(plane, torus, ctx);
}

/// The coincidence distance for joining branch ends: well below the gap of
/// the resolved sections tested here, and exact joins need none.
constexpr double joined = 1e-9;

/// In both operand orders: four certified branches forming one connected
/// curve with one degree-four node.
void RequireNode(const Section& s)
{
    for (const bool swapped : {false, true}) {
        CAPTURE(s.Name, swapped);
        const auto result = Meet(s, swapped);
        INFO(IntersectTest::ErrorText(result));
        REQUIRE(result.has_value());
        CHECK(result->Branches.size() == 4);
        CHECK(result->Points.empty());
        CHECK(result->Overlaps.empty());
        const auto shape = IntersectTest::ConnectivityOf(*result, joined);
        CHECK(shape.Curves == 1);
        CHECK(shape.Nodes == 1);
        CheckOnBoth(*result, s, swapped);
    }
}

} // namespace

/// The stored frames may differ in sign, handedness and order; the node and
/// its four branches may not.
TEST_CASE("the inner torus node answers in every equivalent Cartesian frame",
          "[intersect][surface-surface][torus-node]")
{
    RequireNode({"plane normal reversed", {flat.Origin, Z, Y}, ring});
    RequireNode({"plane axes reversed", {flat.Origin, -Y, -Z}, ring});
    RequireNode({"plane origin off the node", {Point3{2.0, 7.25, -4.5}, Y, Z}, ring});
    RequireNode({"left-handed torus", flat, {Point3{}, 3.0, 1.0, X, Y, false}});
    RequireNode({"torus Y axis reversed", flat, {Point3{}, 3.0, 1.0, X, -Y, true}});
    RequireNode({"axes permuted", {Point3{0.0, 2.0, 0.0}, X, Z}, {Point3{}, 3.0, 1.0, Y, Z, true}});
}

/// The certificates hold from sections of a few thousandths to thousands of
/// millimetres, and at the smallest supported ratio R - r = r.
TEST_CASE("the inner torus node answers across scales and radius ratios",
          "[intersect][surface-surface][torus-node]")
{
    for (const double scale : {0x1p-10, 0x1p-4, 0x1p10}) {
        RequireNode({"scale " + std::to_string(scale),
                     {Point3{2.0 * scale, 0.0, 0.0}, Y, Z},
                     {Point3{}, 3.0 * scale, scale, X, Y, true}});
    }
    RequireNode({"R - r = r, the limit of the derivative bound",
                 {Point3{1.0, 0.0, 0.0}, Y, Z},
                 {Point3{}, 2.0, 1.0, X, Y, true}});
    RequireNode({"a thin tube",
                 {Point3{64.0 - 0x1p-6, 0.0, 0.0}, Y, Z},
                 {Point3{}, 64.0, 0x1p-6, X, Y, true}});
}

/// Nearer the axis than the node the section is two ovals, farther out one
/// closed curve. Neither may be reported as a node. Very close to the node
/// the trace may refuse; an answer must still have the right topology.
TEST_CASE("a plane beside the inner torus node keeps its resolved topology",
          "[intersect][surface-surface][torus-node]")
{
    for (const double gap : {1e-3, 1e-5, 1e-9, 0x1p-51}) {
        for (const double offset : {-gap, gap}) {
            const Section s{
                "beside the node", {Point3{2.0 + offset, 0.0, 0.0}, flat.XAxis, flat.YAxis}, ring};
            for (const bool swapped : {false, true}) {
                CAPTURE(offset, swapped);
                const auto result = Meet(s, swapped);
                INFO(IntersectTest::ErrorText(result));
                if (!result) {
                    CHECK(gap < 1e-5);
                    const auto code = result.error().GetCode();
                    CHECK((code == Stereon::ErrorCode::IntersectionFailed ||
                           code == Stereon::ErrorCode::CertificationFailed));
                    continue;
                }
                CHECK(result->Points.empty());
                const auto shape = IntersectTest::ConnectivityOf(*result, joined);
                CHECK(shape.Curves == (offset < 0.0 ? 2U : 1U));
                CHECK(shape.Nodes == 0);
                CheckOnBoth(*result, s, swapped);
            }
        }
    }
}

/// The limits of the closed form, each the same exact node, answer through
/// the trace: its node test proves the saddle within rounding of zero and
/// owns a box of it, the four branches ending on its edges within the
/// tolerance of one another (ADR-0029), so they join at the tolerance, not
/// exactly. Each branch is still certified on both surfaces.
TEST_CASE("an inner torus node outside the closed form answers through the trace",
          "[intersect][surface-surface][torus-node]")
{
    const std::vector<Section> sections{
        {"node at -X", {Point3{-2.0, 0.0, 0.0}, Y, Z}, ring},
        {"node at +Y", {Point3{0.0, 2.0, 0.0}, X, Z}, ring},
        {"node at -Y", {Point3{0.0, -2.0, 0.0}, X, Z}, ring},
        {"plane frame turned in its plane",
         {flat.Origin, Vec3{0.0, 0.6, 0.8}, Vec3{0.0, -0.8, 0.6}},
         ring},
        {"R - r < r", {Point3{0.5, 0.0, 0.0}, Y, Z}, {Point3{}, 1.5, 1.0, X, Y, true}},
    };
    const double near = 2.0 * ctx.GetResolution();
    for (const Section& s : sections) {
        for (const bool swapped : {false, true}) {
            CAPTURE(s.Name, swapped);
            const auto result = Meet(s, swapped);
            INFO(IntersectTest::ErrorText(result));
            REQUIRE(result.has_value());
            CHECK(result->Points.empty());
            CHECK(result->Overlaps.empty());
            const auto shape = IntersectTest::ConnectivityOf(*result, near);
            CHECK(shape.Curves == 1);
            CHECK(shape.Nodes == 1);
            CheckOnBoth(*result, s, swapped);
        }
    }
    const Box2 bounded{Interval{-100.0, 100.0}, Interval{-100.0, 100.0}};
    const auto trimmed = Intersect(Surface{flat}, bounded, Surface{ring}, Box2::Everything(), ctx);
    INFO(IntersectTest::ErrorText(trimmed));
    REQUIRE(trimmed.has_value());
    const auto shape = IntersectTest::ConnectivityOf(*trimmed, near);
    CHECK(shape.Curves == 1);
    CHECK(shape.Nodes == 1);
    CheckOnBoth(*trimmed, {"bounded", flat, ring}, false);
}

/// A trim that excludes the node must not report one: the trace answers with
/// the rest of each lobe.
TEST_CASE("a torus trimmed short of the inner node gives two arcs",
          "[intersect][surface-surface][torus-node]")
{
    // The tube angle stops before pi, where the node is.
    const Box2 outer{Interval{0.0, 2.0 * std::numbers::pi}, Interval{0.0, 3.0}};
    const auto result = Intersect(Surface{flat}, Box2::Everything(), Surface{ring}, outer, ctx);
    INFO(IntersectTest::ErrorText(result));
    REQUIRE(result.has_value());
    CHECK(result->Points.empty());
    const auto shape = IntersectTest::ConnectivityOf(*result, joined);
    CHECK(shape.Curves == 2);
    CHECK(shape.Nodes == 0);
    CheckOnBoth(*result, {"trimmed", flat, ring}, false);
}

/// The surfaces are tangent at the node, so exactly the four branch ends
/// there are Nondifferentiable, and no other sample is.
TEST_CASE("the inner torus node has no derivative", "[intersect][surface-surface][torus-node]")
{
    const Surface plane{flat};
    const Surface torus{ring};
    const auto result = Intersect(plane, torus, ctx);
    REQUIRE(result.has_value());
    const Point3 node{2.0, 0.0, 0.0};
    std::size_t ends = 0;
    for (std::size_t k = 0; k < result->Branches.size(); ++k) {
        for (const double t : {0.0, 0.5, 1.0}) {
            CAPTURE(k, t);
            const bool atNode = Distance(Eval(result->Branches[k].Curve3d, t), node) <= joined;
            const auto sample = Linearize(plane, torus, *result, Stereon::BranchSample{k, t});
            REQUIRE(sample.has_value());
            CHECK((sample->Status == Stereon::DerivativeStatus::Nondifferentiable) == atNode);
            ends += atNode ? 1 : 0;
        }
    }
    CHECK(ends == 4);
}
