// SPDX-FileCopyrightText: 2026 Onur Tuncer and Stereon contributors
// SPDX-License-Identifier: MPL-2.0

#include <catch2/catch_test_macros.hpp>

#include <cmath>
#include <numbers>

import Stereon.Surface;

using namespace Stereon;
using namespace Stereon::Detail;

namespace {
const Vec3 x{1.0, 0.0, 0.0};
const Vec3 y{0.0, 1.0, 0.0};
const Vec3 z{0.0, 0.0, 1.0};
const AnalyticOvalData equator{Point3{}, {x, y, z}, Point3{}, x, y};
constexpr double target = 1e-9;
} // namespace

/// Same cases as the exact-rational RS-0002 oracle.
TEST_CASE("native oval Fourier certificate matches rational oracle cases", "[surface][oval-proof]")
{
    auto data = equator;
    REQUIRE(ProveAnalyticOval(data, target).has_value());
    data.Frame = {Vec3{2.0, 0.0, 0.0}, Vec3{0.125, 3.0, 0.0}, Vec3{0.0, 0.0, -4.0}};
    data.Center = Point3{1048576.0, -2097152.0, 4194304.0};
    data.OvalCenter = data.Center;
    data.Cosine = data.Frame[0];
    data.Sine = data.Frame[1];
    REQUIRE(ProveAnalyticOval(data, target).has_value());
    data = equator;
    data.OvalCenter = Point3{0.0, 0.0, 0.6};
    data.Cosine = Vec3{0.8, 0.0, 0.0};
    data.Sine = Vec3{0.0, 0.8, 0.0};
    const auto latitude = ProveAnalyticOval(data, target);
    REQUIRE(latitude.has_value());
    CHECK(latitude->Bound >= 3.84e-17);
    data = equator;
    data.Sine = Vec3{0.0, 0.8, 0.6};
    REQUIRE(ProveAnalyticOval(data, target).has_value());
    data = equator;
    data.OvalCenter = Point3{0.0, 0.0, 0.01};
    CHECK_FALSE(ProveAnalyticOval(data, target).has_value());
    const AnalyticOvalCoefficients wrongPhase{Vec3{}, y, -x};
    const AnalyticOvalCoefficients wrongAmplitude{Vec3{}, 0.9 * x, y};
    CHECK_FALSE(ProveAnalyticOval(equator, target, &wrongPhase).has_value());
    CHECK_FALSE(ProveAnalyticOval(equator, target, &wrongAmplitude).has_value());
    data = equator;
    data.Sine = z;
    CHECK_FALSE(ProveAnalyticOval(data, target).has_value());
    data = equator;
    data.Frame[1] = x;
    CHECK_FALSE(ProveAnalyticOval(data, target).has_value());
}

/// Enclose analytic chart values, Jacobian and parameter derivatives.
TEST_CASE("native oval chart jet encloses independent tilted-section samples",
          "[surface][oval-proof]")
{
    const Curve circle{Circle{Point3{}, 1.0, x, Vec3{0.0, 0.8, 0.6}}};
    const Surface sphere{Sphere{Point3{}, 1.0, x, y, true}};
    const auto proof = ProveAnalyticOval(circle, sphere, target);
    REQUIRE(proof.has_value());
    const auto jet = EncloseAnalyticOval(proof->Map, Interval{0.2, 0.7});
    REQUIRE(jet.has_value());
    for (int i = 0; i <= 100; ++i) {
        const double t = 0.2 + 0.5 * static_cast<double>(i) / 100.0;
        const double a = std::cos(t);
        const double b = 0.8 * std::sin(t);
        const double c = 0.6 * std::sin(t);
        const double rho = std::hypot(a, b);
        const double r2 = rho * rho + c * c;
        CHECK(Contains(jet->Value.X, std::atan2(b, a)));
        CHECK(Contains(jet->Value.Y, std::atan2(c, rho)));
        CHECK(Contains(jet->Du[0], -b / (rho * rho)));
        CHECK(Contains(jet->Du[1], a / (rho * rho)));
        CHECK(Contains(jet->Dv[0], -c * a / (r2 * rho)));
        CHECK(Contains(jet->Dv[1], -c * b / (r2 * rho)));
        CHECK(Contains(jet->Dv[2], rho / r2));
        CHECK(Contains(jet->AlongU, 0.8 / (rho * rho)));
        CHECK(Contains(jet->AlongV, 0.6 * std::cos(t) / rho));
    }
    CHECK_FALSE(EncloseAnalyticOval(proof->Map, Interval{-0.1, 0.1}).has_value());
}

/// Every parameter is accounted for; uncertain boundary brackets never
/// become a claimed complete clipping result.
TEST_CASE("native oval clipping encloses box crossings with explicit fallback",
          "[surface][oval-proof]")
{
    const auto proof = ProveAnalyticOval(equator, target);
    REQUIRE(proof.has_value());
    const Box2 box{Interval{0.4, 0.6}, Interval{-0.1, 0.1}};
    const auto inside = ClipAnalyticOval(proof->Map, Interval{0.45, 0.55}, box, 1e-5, 1024);
    REQUIRE(inside.Complete);
    const auto clipped = ClipAnalyticOval(proof->Map, Interval{0.2, 0.8}, box, 1e-5, 1024);
    REQUIRE_FALSE(clipped.Complete);
    REQUIRE_FALSE(clipped.Spans.empty());
    CHECK(clipped.Spans.front().Range.GetLower() == 0.2);
    CHECK(clipped.Spans.back().Range.GetUpper() == 0.8);
    bool sawInside = false;
    bool sawOutside = false;
    for (const auto& s : clipped.Spans) {
        if (s.Kind == OvalClipKind::Inside) {
            sawInside = true;
            CHECK(Contains(box.X, s.Range));
        } else if (s.Kind == OvalClipKind::Outside) {
            sawOutside = true;
            CHECK_FALSE(Intersects(box.X, s.Range));
        }
    }
    CHECK(sawInside);
    CHECK(sawOutside);
    const auto exhausted = ClipAnalyticOval(proof->Map, Interval{0.2, 0.8}, box, 1e-5, 0);
    CHECK_FALSE(exhausted.Complete);
    REQUIRE(exhausted.Spans.size() == 1);
    CHECK(exhausted.Spans.front().Kind == OvalClipKind::Unresolved);
}

/// A signed local lift crosses the positive-X seam without claiming a
/// continuous canonical longitude. The original canonical refusal remains.
TEST_CASE("oval local seam chart and binary64 samples remain enclosed", "[surface][oval-proof]")
{
    const auto proof = ProveAnalyticOval(equator, target);
    REQUIRE(proof.has_value());
    constexpr auto chart = OvalLongitudeChart::SeamCentered;
    const Interval range{-0.1, 0.1};
    CHECK_FALSE(EncloseAnalyticOval(proof->Map, range).has_value());
    const auto jet = EncloseAnalyticOval(proof->Map, range, chart);
    REQUIRE(jet.has_value());
    CHECK(Contains(jet->Value.X, range));
    CHECK(Contains(jet->Value.Y, 0.0));
    CHECK(Contains(jet->AlongU, 1.0));
    for (int i = -10; i <= 10; ++i) {
        const double parameter = static_cast<double>(i) / 100.0;
        const auto sample = EvaluateAnalyticOval(proof->Map, parameter, chart);
        REQUIRE(sample.has_value());
        CHECK(Contains(sample->Enclosure.Value.X, parameter));
        CHECK(Contains(sample->Enclosure.Value.X, sample->Value.X));
        CHECK(Contains(sample->Enclosure.Value.Y, sample->Value.Y));
        CHECK(Contains(sample->Enclosure.AlongU, sample->Tangent.X));
        CHECK(Contains(sample->Enclosure.AlongV, sample->Tangent.Y));
        CHECK(std::abs(sample->Value.X - parameter) < 1e-12);
    }
    const Box2 box{Interval{-0.2, 0.2}, Interval{-0.1, 0.1}};
    CHECK(ClipAnalyticOval(proof->Map, range, box, 1e-5, 64, chart).Complete);
    CHECK_FALSE(EncloseAnalyticOval(proof->Map, Interval{1.5, 1.7}, chart).has_value());
}
