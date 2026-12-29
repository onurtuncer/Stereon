// SPDX-FileCopyrightText: 2026 Onur Tuncer and Stereon contributors
// SPDX-License-Identifier: MPL-2.0
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

// Every case of corpus/curved-ssi/ and corpus/nurbs-ssi/, in both orders: the
// pairs with a cone, a torus or an ellipsoid, and the pairs of B-spline
// surfaces (ADR-0010's corpus), whose answers come from closed forms in
// tools/generate_surface_corpus.py and tools/generate_nurbs_corpus.py. A
// result has the case's curves and points, passes through every witness and
// stays on both surfaces. A case that names may_fail_closed may instead
// refuse with an error, never answer wrongly.

#include "Json.hpp"

#include <catch2/catch_test_macros.hpp>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <filesystem>
#include <limits>
#include <string>
#include <utility>
#include <vector>

import Stereon.Intersect;

#include "Checks.hpp"

using Stereon::Box2;
using Stereon::ContactType;
using Stereon::ErrorCode;
using Stereon::Interval;
using Stereon::Point3;
using Stereon::Surface;
using Stereon::Vec3;
using StereonTest::JsonValue;

namespace {

const std::filesystem::path corpus = std::filesystem::path(STEREON_CORPUS_DIR);

/// Segments per branch when a witness is looked for.
constexpr std::size_t Samples = 2048;
/// How near a witness must lie to the result, per unit of the case's scale:
/// well above the sagitta of the samples, far below any feature of a case.
constexpr double WitnessReach = 1e-3;

Point3 PointOf(const JsonValue& v)
{
    return Point3{v[0].AsNumber(), v[1].AsNumber(), v[2].AsNumber()};
}

Vec3 VectorOf(const JsonValue& v)
{
    return Vec3{v[0].AsNumber(), v[1].AsNumber(), v[2].AsNumber()};
}

std::vector<double> NumbersOf(const JsonValue& v)
{
    std::vector<double> numbers;
    for (const JsonValue& n : v.AsArray()) {
        numbers.push_back(n.AsNumber());
    }
    return numbers;
}

/// A B-spline surface from its degrees, knots, poles row by row and
/// optional weights, as tools/generate_nurbs_corpus.py writes it.
Surface SplineOf(const JsonValue& s)
{
    std::vector<Point3> poles;
    for (const JsonValue& p : s["poles"].AsArray()) {
        poles.push_back(PointOf(p));
    }
    auto made = Stereon::MakeBSplineSurface(
        static_cast<int>(s["degree_u"].AsNumber()), static_cast<int>(s["degree_v"].AsNumber()),
        NumbersOf(s["knots_u"]), NumbersOf(s["knots_v"]), std::move(poles),
        s.Has("weights") ? NumbersOf(s["weights"]) : std::vector<double>{});
    REQUIRE(made.has_value());
    return Surface{*std::move(made)};
}

Surface SurfaceOf(const JsonValue& s)
{
    const std::string& type = s["type"].AsString();
    if (type == "bspline") {
        return SplineOf(s);
    }
    const Vec3 x = VectorOf(s["x_axis"]);
    const Vec3 y = VectorOf(s["y_axis"]);
    if (type == "plane") {
        return Surface{Stereon::Plane{PointOf(s["origin"]), x, y}};
    }
    if (type == "sphere") {
        return Surface{Stereon::Sphere{PointOf(s["center"]), s["radius"].AsNumber(), x, y, true}};
    }
    if (type == "cylinder") {
        return Surface{Stereon::Cylinder{PointOf(s["origin"]), s["radius"].AsNumber(), x, y, true}};
    }
    if (type == "cone") {
        return Surface{Stereon::Cone{PointOf(s["origin"]), s["radius"].AsNumber(),
                                     s["semi_angle"].AsNumber(), x, y, true}};
    }
    if (type == "torus") {
        return Surface{Stereon::Torus{PointOf(s["center"]), s["major"].AsNumber(),
                                      s["minor"].AsNumber(), x, y, true}};
    }
    return Surface{Stereon::Ellipsoid{PointOf(s["center"]), s["a"].AsNumber(), s["b"].AsNumber(),
                                      s["c"].AsNumber(), x, y, true}};
}

Box2 BoxOf(const JsonValue& s)
{
    if (!s.Has("box")) {
        return Box2::Everything();
    }
    const JsonValue& box = s["box"];
    return Box2{Interval{box[0][0].AsNumber(), box[0][1].AsNumber()},
                Interval{box[1][0].AsNumber(), box[1][1].AsNumber()}};
}

double DistanceToSegment(const Point3& p, const Point3& a, const Point3& b)
{
    const Vec3 along = b - a;
    const double square = Dot(along, along);
    if (square == 0.0) {
        return Distance(p, a);
    }
    const double s = std::clamp(Dot(p - a, along) / square, 0.0, 1.0);
    return Distance(p, a + s * along);
}

/// How far a point is from the nearest component of a result.
double DistanceToResult(const Stereon::SurfaceSurfaceIntersection& r, const Point3& p)
{
    double nearest = std::numeric_limits<double>::infinity();
    for (const Stereon::IntersectionPoint& point : r.Points) {
        nearest = std::min(nearest, Distance(p, point.Position));
    }
    for (const Stereon::IntersectionBranch& branch : r.Branches) {
        const std::vector<double> t = IntersectTest::SamplesOf(branch.Range, Samples);
        Point3 previous = Eval(branch.Curve3d, t.front());
        for (std::size_t k = 1; k < t.size(); ++k) {
            const Point3 next = Eval(branch.Curve3d, t[k]);
            nearest = std::min(nearest, DistanceToSegment(p, previous, next));
            previous = next;
        }
    }
    return nearest;
}

void CheckResult(const Stereon::SurfaceSurfaceIntersection& r, const JsonValue& expected,
                 const Surface& a, const Surface& b, const double tolerance, const double scale)
{
    if (expected["overlap"].AsBool()) {
        CHECK_FALSE(r.Overlaps.empty());
        CHECK(r.Branches.empty());
        CHECK(r.Points.empty());
        for (const auto& overlap : r.Overlaps) {
            CHECK(overlap.FullDomain);
            CHECK(overlap.Distance <= std::max(tolerance, IntersectTest::ctx.GetResolution()));
            const auto da = overlap.OnA;
            for (const double u : {0.25, 0.5, 0.75}) {
                for (const double v : {0.25, 0.5, 0.75}) {
                    const Stereon::Point2 uv{
                        da.X.IsBounded() ? da.X.GetLower() + u * Width(da.X) : u,
                        da.Y.IsBounded() ? da.Y.GetLower() + v * Width(da.Y) : v};
                    CHECK(Distance(Eval(a, uv), Eval(b, Mapped(overlap.AToB, uv))) <=
                          std::max(tolerance, IntersectTest::ctx.GetResolution()));
                }
            }
        }
        return;
    }
    CHECK(r.Overlaps.empty());
    CHECK(r.Points.size() == static_cast<std::size_t>(expected["points"].AsNumber()));
    const auto connectivity = IntersectTest::ConnectivityOf(r, 2.0 * tolerance);
    CHECK(connectivity.Curves == static_cast<std::size_t>(expected["curves"].AsNumber()));
    if (expected.Has("nodes")) {
        CHECK(connectivity.Nodes == static_cast<std::size_t>(expected["nodes"].AsNumber()));
    }
    const ContactType contact = expected["contact"].AsString() == "tangential"
                                    ? ContactType::Tangential
                                    : ContactType::Crossing;
    for (const Stereon::IntersectionBranch& branch : r.Branches) {
        CHECK(branch.Contact == contact);
        CHECK(branch.IsCertified());
        CHECK(branch.Bound <= std::max(tolerance, IntersectTest::ctx.GetResolution()));
        CHECK(IntersectTest::PcurveDeviation(branch, a, b, 100) <= branch.Bound + tolerance);
    }
    for (const JsonValue& witness : expected["witnesses"].AsArray()) {
        INFO("witness " << witness[0].AsNumber() << ' ' << witness[1].AsNumber() << ' '
                        << witness[2].AsNumber());
        CHECK(DistanceToResult(r, PointOf(witness)) <= WitnessReach * scale);
    }
}

bool FailsClosed(const ErrorCode code)
{
    return code == ErrorCode::IntersectionFailed || code == ErrorCode::CertificationFailed ||
           code == ErrorCode::NotSupported || code == ErrorCode::NotImplemented;
}

enum class Gate : std::uint8_t { Safety, Completeness, Both };

void CheckCase(const JsonValue& c, const bool swapped, const Gate gate = Gate::Both)
{
    INFO(c["id"].AsString() << (swapped ? " swapped" : ""));
    const JsonValue& surfaces = c["inputs"]["surfaces"];
    const JsonValue& first = surfaces[swapped ? 1 : 0];
    const JsonValue& second = surfaces[swapped ? 0 : 1];
    const Surface a = SurfaceOf(first);
    const Surface b = SurfaceOf(second);
    const double tolerance = c["inputs"]["tolerance"].AsNumber();
    const auto result = Intersect(a, BoxOf(first), b, BoxOf(second), tolerance, IntersectTest::ctx);
    const JsonValue& expected = c["expected"];
    if (!result) {
        INFO(IntersectTest::ErrorText(result));
        CHECK(FailsClosed(result.error().GetCode()));
        if (gate != Gate::Safety) {
            CHECK(expected.Has("may_fail_closed"));
        }
        return;
    }
    if (gate == Gate::Completeness) {
        return;
    }
    IntersectTest::CheckToleranceEvidence(*result, tolerance);
    CheckResult(*result, expected, a, b, tolerance, c["inputs"]["scale"].AsNumber());
}

std::vector<std::filesystem::path> CaseFiles(const std::string& suite)
{
    std::vector<std::filesystem::path> files;
    for (const auto& entry : std::filesystem::recursive_directory_iterator(corpus / suite)) {
        if (entry.path().extension() == ".json") {
            files.push_back(entry.path());
        }
    }
    std::ranges::sort(files);
    return files;
}

} // namespace

/// Require the three principal-radius sections in every corpus frame and scale, in both orders.
TEST_CASE("a sphere at a principal radius of a triaxial ellipsoid resolves in both orders",
          "[.][principal-section][intersect][surface-surface][corpus]")
{
    std::size_t count = 0;
    for (const auto& file : CaseFiles("curved-ssi/sphere-ellipsoid")) {
        const auto name = file.stem().string();
        if (name.starts_with("touching-short-axis-") || name.starts_with("touching-long-axis-") ||
            name.starts_with("node-")) {
            const auto c = StereonTest::ReadJsonFile(file);
            INFO(c["id"].AsString());
            REQUIRE_FALSE(c["expected"].Has("may_fail_closed"));
            CheckCase(c, false);
            CheckCase(c, true);
            ++count;
        }
    }
    CHECK(count == 18);
}

/// The exact inner support section of a ring torus has two lobes joined
/// at one degree-four node. Check both sides of each lobe, not just the node
/// witness. The four exact axis-aligned corpus placements use dyadic input
/// and carry no mark; the rounded tilted placement is still marked.
TEST_CASE("an exact inner-radius plane section of a ring torus has one node",
          "[intersect][surface-surface][corpus][torus-node]")
{
    std::size_t count = 0;
    for (const auto& file : CaseFiles("curved-ssi/plane-torus")) {
        const auto name = file.stem().string();
        if (!name.starts_with("node-") || name.starts_with("node-tilted-")) {
            continue;
        }
        const auto c = StereonTest::ReadJsonFile(file);
        INFO(c["id"].AsString());
        REQUIRE_FALSE(c["expected"].Has("may_fail_closed"));
        const auto& input = c["inputs"];
        const auto& surfaces = input["surfaces"];
        const auto& torus = surfaces[1];
        const Point3 center = PointOf(torus["center"]);
        const double major = torus["major"].AsNumber();
        const double minor = torus["minor"].AsNumber();
        const double d = major - minor;
        const double y = std::sqrt((major - d) * (major + d));
        const double tolerance = input["tolerance"].AsNumber();
        for (const bool swapped : {false, true}) {
            CAPTURE(swapped);
            const auto& first = surfaces[swapped ? 1 : 0];
            const auto& second = surfaces[swapped ? 0 : 1];
            const auto a = SurfaceOf(first);
            const auto b = SurfaceOf(second);
            const auto result =
                Intersect(a, BoxOf(first), b, BoxOf(second), tolerance, IntersectTest::ctx);
            INFO(IntersectTest::ErrorText(result));
            REQUIRE(result.has_value());
            const auto connectivity = IntersectTest::ConnectivityOf(*result, 2.0 * tolerance);
            CHECK(connectivity.Curves == 1);
            CHECK(connectivity.Nodes == 1);
            CHECK(result->Points.empty());
            CHECK(result->Overlaps.empty());
            IntersectTest::CheckToleranceEvidence(*result, tolerance);
            CheckResult(*result, c["expected"], a, b, tolerance, input["scale"].AsNumber());
            for (const double side : {-1.0, 1.0}) {
                for (const double height : {-minor, minor}) {
                    const Point3 witness = center + Vec3{d, side * y, height};
                    CHECK(DistanceToResult(*result, witness) <=
                          WitnessReach * input["scale"].AsNumber());
                }
            }
        }
        ++count;
    }
    REQUIRE(count == 4);
}

/// The outer support plane of a ring torus has exactly one contact:
/// at u=0, v=0 in the original frame. The corpus supplies the independent
/// transformed witnesses at two scales and three placements, in both orders.
TEST_CASE("a ring torus outer support plane has exactly one contact",
          "[intersect][surface-surface][corpus][torus-support]")
{
    std::size_t count = 0;
    for (const auto& file : CaseFiles("curved-ssi/plane-torus")) {
        if (!file.stem().string().starts_with("touching-")) {
            continue;
        }
        const auto c = StereonTest::ReadJsonFile(file);
        INFO(c["id"].AsString());
        REQUIRE_FALSE(c["expected"].Has("may_fail_closed"));
        const auto& input = c["inputs"];
        const auto& surfaces = input["surfaces"];
        const double tolerance = input["tolerance"].AsNumber();
        for (const bool swapped : {false, true}) {
            CAPTURE(swapped);
            const auto& first = surfaces[swapped ? 1 : 0];
            const auto& second = surfaces[swapped ? 0 : 1];
            const auto a = SurfaceOf(first);
            const auto b = SurfaceOf(second);
            const auto result =
                Intersect(a, BoxOf(first), b, BoxOf(second), tolerance, IntersectTest::ctx);
            REQUIRE(result.has_value());
            REQUIRE(result->Points.size() == 1);
            REQUIRE(result->Branches.empty());
            REQUIRE(result->Overlaps.empty());
            const auto& point = result->Points.front();
            CHECK(Distance(Eval(a, point.OnA), point.Position) <= tolerance);
            CHECK(Distance(Eval(b, point.OnB), point.Position) <= tolerance);
            CheckResult(*result, c["expected"], a, b, tolerance, input["scale"].AsNumber());
        }
        ++count;
    }
    REQUIRE(count == 6);
}

/// Isolated contacts off any common axis, proved by the trace's convexity
/// test (IsolatedContactTests.cpp): the cylinder of radius 4 round the
/// ellipsoid of semi-axes 4, 3 and 2 at the ends of its long axis, the
/// cylinder of radius 1/2 about (4.5, 0) on the torus's outer equator, and
/// two such ellipsoids end to end at (4, 0, 0). Every placement and both
/// scales, in both orders: at scale 100 the tolerance stays 1e-5 at 400,
/// which the proof meets from its exact centre.
TEST_CASE("isolated contacts off a common axis answer in both orders",
          "[intersect][surface-surface][corpus][contact]")
{
    std::size_t count = 0;
    for (const char* regime :
         {"cylinder-ellipsoid/touching-long-axis-", "cylinder-torus/touching-outside-",
          "ellipsoid-ellipsoid/shifted-x-touching-"}) {
        for (const char* placement : {"origin", "far", "tilted"}) {
            for (const char* scale : {"-x1.json", "-x100.json"}) {
                const auto file = corpus / "curved-ssi" / (std::string(regime) + placement + scale);
                const auto c = StereonTest::ReadJsonFile(file);
                INFO(c["id"].AsString());
                REQUIRE_FALSE(c["expected"].Has("may_fail_closed"));
                CheckCase(c, false);
                CheckCase(c, true);
                ++count;
            }
        }
    }
    REQUIRE(count == 18);
}

/// The cylinder of radius 3 about z meets the ellipsoid of semi-axes 4, 3
/// and 2 in one curve crossing itself at (0, +-3, 0), where the cylinder
/// holds the ellipsoid's middle axis: two nodes off any common axis. The
/// exact placements, at both scales and in both orders, answer through the
/// trace's node test (the tilted one rounds the saddle off zero, two arcs
/// a hair apart, which it refuses). Their branches join at the tolerance.
TEST_CASE("nodes off a common axis answer in both orders",
          "[intersect][surface-surface][corpus][contact]")
{
    std::size_t count = 0;
    for (const char* placement : {"origin", "far"}) {
        for (const char* scale : {"-x1.json", "-x100.json"}) {
            const auto file = corpus / "curved-ssi" /
                              (std::string("cylinder-ellipsoid/node-") + placement + scale);
            const auto c = StereonTest::ReadJsonFile(file);
            INFO(c["id"].AsString());
            REQUIRE_FALSE(c["expected"].Has("may_fail_closed"));
            CheckCase(c, false);
            CheckCase(c, true);
            ++count;
        }
    }
    REQUIRE(count == 4);
}

/// The offset cylinder encloses the cone axis. Both nappes meet it in
/// disjoint closed curves. Exercise the trace and its fitted pcurves at
/// both scales, including the translated and tilted frames.
TEST_CASE("the offset cylinder crosses both cone nappes in either order",
          "[intersect][surface-surface][corpus][cylinder-cone]")
{
    const auto family = corpus / "curved-ssi" / "cylinder-cone";
    for (const char* placement : {"origin", "far", "tilted"}) {
        for (const char* scale : {"-x1.json", "-x100.json"}) {
            const auto file = family / (std::string("cone-axis-inside-") + placement + scale);
            const auto c = StereonTest::ReadJsonFile(file);
            INFO(c["id"].AsString());
            REQUIRE_FALSE(c["expected"].Has("may_fail_closed"));
            CheckCase(c, false);
            CheckCase(c, true);
        }
    }
}

/// The plane x = a touches the ellipsoid of semi-axes a, b and c at the end
/// of its long axis, (a, 0, 0) in its frame, and nowhere else: x / a = 1
/// leaves y = z = 0. The exact placements (the tilted one would round the
/// touch into a small ellipse or a miss) answer one point, in both orders.
TEST_CASE("a plane at the end of an ellipsoid's long axis touches it once",
          "[intersect][surface-surface][corpus]")
{
    std::size_t count = 0;
    for (const auto& file : CaseFiles("curved-ssi/plane-ellipsoid")) {
        if (!file.stem().string().starts_with("x-touching-")) {
            continue;
        }
        const auto c = StereonTest::ReadJsonFile(file);
        INFO(c["id"].AsString());
        REQUIRE_FALSE(c["expected"].Has("may_fail_closed"));
        REQUIRE(c["expected"]["points"].AsNumber() == 1.0);
        CheckCase(c, false);
        CheckCase(c, true);
        ++count;
    }
    REQUIRE(count == 4);
}

/// Do not collapse a resolved inward section or an outward gap to one point.
/// The older general trace may still refuse; any success must have the
/// independent expected topology.
TEST_CASE("a plane offset from the torus support is not an isolated contact",
          "[intersect][surface-surface][torus-support]")
{
    const Surface torus{Stereon::Torus{Point3{0, 0, 0}, 3, 1, Vec3{1, 0, 0}, Vec3{0, 1, 0}, true}};
    const double tolerance = 1e-5;
    for (const double offset : {-0.001, 0.001}) {
        const Surface plane{
            Stereon::Plane{Point3{4.0 + offset, 0, 0}, Vec3{0, 1, 0}, Vec3{0, 0, 1}}};
        for (const bool swapped : {false, true}) {
            CAPTURE(offset, swapped);
            const auto& a = swapped ? torus : plane;
            const auto& b = swapped ? plane : torus;
            const auto result = Intersect(a, Box2::Everything(), b, Box2::Everything(), tolerance,
                                          IntersectTest::ctx);
            if (!result) {
                CHECK(FailsClosed(result.error().GetCode()));
                continue;
            }
            CHECK(result->Points.empty());
            CHECK(result->Overlaps.empty());
            if (offset > 0) {
                CHECK(result->Branches.empty());
            } else {
                CHECK(IntersectTest::ConnectivityOf(*result, 2 * tolerance).Curves == 1);
            }
        }
    }
}

/// Check all six placements and scales against the tangent-line witnesses in both operand orders.
TEST_CASE("the closed cylinder seam gives one tangent ruling in both operand orders",
          "[intersect][surface-surface][nurbs][ruled-seam]")
{
    std::size_t count = 0;
    for (const auto& file : CaseFiles("nurbs-ssi")) {
        if (file.parent_path().filename() == "cylinder-plane" &&
            file.stem().string().starts_with("tangent-line-")) {
            const auto c = StereonTest::ReadJsonFile(file);
            REQUIRE_FALSE(c["expected"].Has("may_fail_closed"));
            INFO(c["id"].AsString());
            const auto& input = c["inputs"];
            const auto& surfaces = input["surfaces"];
            const double tolerance = input["tolerance"].AsNumber();
            for (const bool swapped : {false, true}) {
                CAPTURE(swapped);
                const auto& first = surfaces[swapped ? 1 : 0];
                const auto& second = surfaces[swapped ? 0 : 1];
                const auto a = SurfaceOf(first);
                const auto b = SurfaceOf(second);
                const auto r =
                    Intersect(a, BoxOf(first), b, BoxOf(second), tolerance, IntersectTest::ctx);
                REQUIRE(r.has_value());
                REQUIRE(r->Branches.size() == 1);
                CHECK(r->Branches.front().Transition == Stereon::SideTransition::Unresolved);
                IntersectTest::CheckToleranceEvidence(*r, tolerance);
                CheckResult(*r, c["expected"], a, b, tolerance, input["scale"].AsNumber());
            }
            ++count;
        }
    }
    REQUIRE(count == 6);
}

/// The six pole-contact placements and scales answer in both orders; they
/// are reference fixtures since their refusal marks came off (issue #383).
TEST_CASE("collapsed rational poles resolve in every corpus placement and scale",
          "[intersect][surface-surface][nurbs][pole-contact]")
{
    std::size_t count = 0;
    for (const auto& file : CaseFiles("nurbs-ssi/sphere-plane")) {
        if (!file.stem().string().starts_with("pole-contact-")) {
            continue;
        }
        const auto c = StereonTest::ReadJsonFile(file);
        INFO(c["id"].AsString());
        const auto& input = c["inputs"];
        const auto& surfaces = input["surfaces"];
        const double tolerance = input["tolerance"].AsNumber();
        for (const bool swapped : {false, true}) {
            CAPTURE(swapped);
            const auto& first = surfaces[swapped ? 1 : 0];
            const auto& second = surfaces[swapped ? 0 : 1];
            const auto a = SurfaceOf(first);
            const auto b = SurfaceOf(second);
            const auto r =
                Intersect(a, BoxOf(first), b, BoxOf(second), tolerance, IntersectTest::ctx);
            REQUIRE(r.has_value());
            REQUIRE(r->Points.size() == 1);
            const auto& point = r->Points.front();
            CHECK(point.Bound <= IntersectTest::ctx.GetResolution());
            CHECK(Distance(Eval(a, point.OnA), point.Position) <= point.Bound + tolerance);
            CHECK(Distance(Eval(b, point.OnB), point.Position) <= point.Bound + tolerance);
            CheckResult(*r, c["expected"], a, b, tolerance, input["scale"].AsNumber());
        }
        ++count;
    }
    REQUIRE(count == 6);
}

/// The plane one tolerance below the bicubic bump maximum has a regular
/// closed loop, not an isolated touch. Require the actual six corpus
/// inputs, including rounded tilted and far placements, in both orders.
TEST_CASE("all tiny bump-plane loops resolve as one certified closed crossing",
          "[intersect][surface-surface][nurbs][tiny-loop]")
{
    std::size_t count = 0;
    for (const auto& file : CaseFiles("nurbs-ssi/bump-plane")) {
        if (!file.stem().string().starts_with("loop-1e-5-")) {
            continue;
        }
        const auto c = StereonTest::ReadJsonFile(file);
        INFO(c["id"].AsString());
        REQUIRE_FALSE(c["expected"].Has("may_fail_closed"));
        const auto& input = c["inputs"];
        const auto& surfaces = input["surfaces"];
        const double tolerance = input["tolerance"].AsNumber();
        for (const bool swapped : {false, true}) {
            CAPTURE(swapped);
            const auto& first = surfaces[swapped ? 1 : 0];
            const auto& second = surfaces[swapped ? 0 : 1];
            const Surface a = SurfaceOf(first);
            const Surface b = SurfaceOf(second);
            const auto r =
                Intersect(a, BoxOf(first), b, BoxOf(second), tolerance, IntersectTest::ctx);
            INFO(IntersectTest::ErrorText(r));
            REQUIRE(r.has_value());
            REQUIRE(r->Branches.size() == 1);
            REQUIRE(r->Points.empty());
            REQUIRE(r->Overlaps.empty());
            const auto& loop = r->Branches.front();
            REQUIRE(loop.Contact == ContactType::Crossing);
            REQUIRE(loop.IsCertified());
            CHECK(loop.Bound <= IntersectTest::ctx.GetResolution());
            CHECK(Distance(Eval(loop.Curve3d, loop.Range.GetLower()),
                           Eval(loop.Curve3d, loop.Range.GetUpper())) <=
                  IntersectTest::ctx.GetResolution());
            IntersectTest::CheckToleranceEvidence(*r, tolerance);
            CheckResult(*r, c["expected"], a, b, tolerance, input["scale"].AsNumber());
        }
        ++count;
    }
    REQUIRE(count == 6);
}

/// Check both operand orders against the two-ruling oracle when the plane cuts the cylinder.
TEST_CASE("a secant of the closed rational cylinder retains both crossing rulings",
          "[intersect][surface-surface][nurbs][ruled-seam]")
{
    const auto file = corpus / "nurbs-ssi/cylinder-plane/two-lines-tilted-x1.json";
    const auto c = StereonTest::ReadJsonFile(file);
    CheckCase(c, false);
    CheckCase(c, true);
}

TEST_CASE("each curved-ssi configuration, tilted, is answered as its closed form says",
          "[intersect][surface-surface][corpus]")
{
    // One placement of each configuration, the one that found the most, in
    // one order: the whole suite takes minutes in a debug build.
    std::size_t count = 0;
    for (const std::filesystem::path& file : CaseFiles("curved-ssi")) {
        if (file.stem().string().ends_with("-tilted-x1")) {
            CheckCase(StereonTest::ReadJsonFile(file), false);
            ++count;
        }
    }
    REQUIRE(count >= 100);
}

// A refusal is a completeness issue; an incorrect success is always a failure.
// Keep this gate outside [!mayfail], including while completeness is unfinished.
TEST_CASE("no nurbs-ssi configuration is answered wrongly",
          "[intersect][surface-surface][corpus][nurbs][safety]")
{
    std::size_t count = 0;
    for (const std::filesystem::path& file : CaseFiles("nurbs-ssi")) {
        if (file.stem().string().ends_with("-tilted-x1")) {
            CheckCase(StereonTest::ReadJsonFile(file), false, Gate::Safety);
            ++count;
        }
    }
    REQUIRE(count >= 15);
}

// A full circle crosses the spline chart's duplicated endpoints. A pcurve
// that interpolates across that join leaves the spatial intersection.
TEST_CASE("rational SSI circles certify across a closed spline chart",
          "[intersect][surface-surface][corpus][nurbs][regression]")
{
    for (const char* family : {"cylinder-plane", "sphere-plane"}) {
        for (const char* fixture : {"circle-origin-x1.json", "circle-tilted-x1.json"}) {
            const JsonValue c = StereonTest::ReadJsonFile(corpus / "nurbs-ssi" / family / fixture);
            CheckCase(c, false);
            CheckCase(c, true);
        }
    }
}

// Far from the origin (poles near (480000, -300000, 210000)) the rational
// surfaces' homogeneous enclosures widen the weight by a margin scaled to
// the coordinates, a deviation bound of about 0.007 mm at any span width.
// The branches are certified on the surfaces moved about the origin, then
// moved back with their rounding; CheckCase measures them against the
// input surfaces. The origin placement is the same configuration
// translated (MR-01): both must answer as the closed form says.
TEST_CASE("far-placed rational SSI branches certify against the input surfaces",
          "[intersect][surface-surface][corpus][nurbs][regression]")
{
    for (const char* fixture : {"cylinder-plane/circle", "cylinder-plane/two-lines",
                                "cylinder-cylinder/two-loops", "sphere-plane/circle"}) {
        for (const char* placement : {"-far-x1.json", "-origin-x1.json"}) {
            const JsonValue c = StereonTest::ReadJsonFile(corpus / "nurbs-ssi" /
                                                          (std::string(fixture) + placement));
            CheckCase(c, false);
            CheckCase(c, true);
        }
    }
}

// Every tilted configuration is answered, or refused as its fixture
// documents (may_fail_closed). The tag [!mayfail] stood here while tilted
// cases were refused without one; the last, sphere-plane/near-pole, is
// answered since the search encloses a patch's partials about the patch.
TEST_CASE("only documented nurbs-ssi configurations are refused",
          "[intersect][surface-surface][corpus][nurbs]")
{
    std::size_t count = 0;
    for (const std::filesystem::path& file : CaseFiles("nurbs-ssi")) {
        if (file.stem().string().ends_with("-tilted-x1")) {
            CheckCase(StereonTest::ReadJsonFile(file), false, Gate::Completeness);
            ++count;
        }
    }
    REQUIRE(count >= 15);
}

TEST_CASE("every curved-ssi corpus case is answered as its closed form says",
          "[.][exhaustive][surface-surface][corpus][ssi-corpus]")
{
    const std::vector<std::filesystem::path> files = CaseFiles("curved-ssi");
    REQUIRE(files.size() >= 600);
    for (const std::filesystem::path& file : files) {
        const JsonValue c = StereonTest::ReadJsonFile(file);
        CheckCase(c, false);
        CheckCase(c, true);
    }
}

// Every placement and scale, both ways: a refusal only where the fixture
// documents one (may_fail_closed), and no wrong answer.
TEST_CASE("every nurbs-ssi corpus case is answered as its closed form says",
          "[.][exhaustive][surface-surface][corpus][nurbs][ssi-corpus]")
{
    const std::vector<std::filesystem::path> files = CaseFiles("nurbs-ssi");
    REQUIRE(files.size() >= 90);
    for (const std::filesystem::path& file : files) {
        const JsonValue c = StereonTest::ReadJsonFile(file);
        CheckCase(c, false);
        CheckCase(c, true);
    }
}

// The v0.2 release scope is the reference subset. Hard cases still run
// through the exhaustive safety test below in both operand orders.
TEST_CASE("every v0.2 NURBS SSI reference case resolves to its closed-form answer",
          "[.][nurbs-ssi-release]")
{
    std::size_t count = 0;
    for (const auto& file : CaseFiles("nurbs-ssi")) {
        const JsonValue c = StereonTest::ReadJsonFile(file);
        if (!c["expected"].Has("may_fail_closed")) {
            CheckCase(c, false);
            CheckCase(c, true);
            ++count;
        }
    }
    REQUIRE(count >= 84);
}

TEST_CASE("no nurbs-ssi corpus case is answered wrongly, both ways",
          "[.][exhaustive][surface-surface][corpus][nurbs][safety]")
{
    const std::vector<std::filesystem::path> files = CaseFiles("nurbs-ssi");
    REQUIRE(files.size() >= 90);
    for (const std::filesystem::path& file : files) {
        const JsonValue c = StereonTest::ReadJsonFile(file);
        CheckCase(c, false, Gate::Safety);
        CheckCase(c, true, Gate::Safety);
    }
}
