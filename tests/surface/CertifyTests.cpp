// SPDX-FileCopyrightText: 2026 Onur Tuncer and Stereon contributors
// SPDX-License-Identifier: MPL-2.0
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

// Certificates (ADR-0009 section 4, the Boolean prototype's M4):
// IntervalScalar is a Scalar whose every result encloses the exact one, its
// sine and cosine enclose their extrema, the geometry templates evaluate
// over it, and CertifyDeviation bounds a curve's deviation from a surface
// along a pcurve over a whole range, refusing what it cannot bound.

#include "TrigonometryReference.hpp"

#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <functional>
#include <limits>
#include <numbers>
#include <string>
#include <utility>
#include <vector>

import Stereon.Surface;

using Catch::Matchers::WithinAbs;
using Stereon::Circle;
using Stereon::Curve;
using Stereon::Curve2d;
using Stereon::Cylinder;
using Stereon::ErrorCode;
using Stereon::Interval;
using Stereon::IntervalScalar;
using Stereon::Line;
using Stereon::Line2d;
using Stereon::Plane;
using Stereon::Point2;
using Stereon::Point3;
using Stereon::Surface;
using Stereon::Vec2;
using Stereon::Vec3;

namespace {

constexpr double pi = std::numbers::pi;

const Surface xy{Plane{Point3{}, Vec3{1.0, 0.0, 0.0}, Vec3{0.0, 1.0, 0.0}}};
const Surface aboutZ{Cylinder{Point3{}, 5.0, Vec3{1.0, 0.0, 0.0}, Vec3{0.0, 1.0, 0.0}, true}};

bool Encloses(const IntervalScalar& s, const double x)
{
    return Contains(s.Value, x);
}

} // namespace

TEST_CASE("IntervalScalar is a Scalar whose results enclose the exact ones", "[surface][certify]")
{
    STATIC_REQUIRE(Stereon::Scalar<IntervalScalar>);
    REQUIRE(IntervalScalar{} == IntervalScalar{0.0});
    const IntervalScalar a{0.1};
    const IntervalScalar b{0.2};
    REQUIRE(Encloses(a + b, 0.1 + 0.2));
    REQUIRE(Encloses(a + b, 0.3)); // The exact sum, which the double 0.1 + 0.2 misses.
    REQUIRE(Encloses(a * b, 0.02));
    REQUIRE(Encloses(a / b, 0.5));
    REQUIRE(Encloses(-a, -0.1));
    REQUIRE(Encloses(sqrt(IntervalScalar{2.0}), std::sqrt(2.0)));
    // The certain ordering: undecided when the intervals meet.
    REQUIRE(a < b);
    REQUIRE_FALSE(IntervalScalar{Interval{0.0, 1.0}} < IntervalScalar{Interval{0.5, 2.0}});
    REQUIRE_FALSE(IntervalScalar{Interval{0.5, 2.0}} < IntervalScalar{Interval{0.0, 1.0}});
}

TEST_CASE("the trigonometric enclosures cover the extrema inside a span", "[surface][certify]")
{
    const auto over = [](const double lower, const double upper) {
        return IntervalScalar{Interval{lower, upper}};
    };
    // A span through pi/2 reaches 1; one through 3 pi/2 reaches -1.
    REQUIRE(sin(over(1.0, 2.0)).Value.GetUpper() >= 1.0);
    REQUIRE(sin(over(4.0, 5.0)).Value.GetLower() <= -1.0);
    REQUIRE(cos(over(3.0, 3.2)).Value.GetLower() <= -1.0);
    REQUIRE(cos(over(-0.1, 0.1)).Value.GetUpper() >= 1.0);
    // A span short of an extremum stays short of it.
    REQUIRE(cos(over(0.1, 0.2)).Value.GetUpper() < 1.0);
    REQUIRE(sin(over(0.1, 0.2)).Value.GetLower() > 0.0);
    // Negative angles, as a branch starting before a cylinder's seam has.
    REQUIRE(sin(over(-2.0, -1.0)).Value.GetLower() <= -1.0);
    REQUIRE(cos(over(-3.2, -3.0)).Value.GetLower() <= -1.0);
    REQUIRE(cos(over(-0.2, -0.1)).Value.GetUpper() < 1.0);
    // A whole period is everything; a point is tight.
    REQUIRE(sin(over(0.0, 7.0)).Value == Interval{-1.0, 1.0});
    REQUIRE(Width(sin(IntervalScalar{0.7}).Value) < 1e-15);
    REQUIRE(Encloses(sin(IntervalScalar{0.7}), std::sin(0.7)));
    // Every sample of a span lies within its enclosure.
    for (int k = 0; k <= 100; ++k) {
        const double t = 0.3 + 2.5 * k / 100.0;
        REQUIRE(Encloses(sin(over(0.3, 2.8)), std::sin(t)));
        REQUIRE(Encloses(cos(over(0.3, 2.8)), std::cos(t)));
    }
}

/// The enclosures trust the platform's libm to a few units in the last
/// place. The reference values come from no libm, so this holds each
/// platform's own to that, near the zeros and the extrema above all.
TEST_CASE("the function enclosures hold with this platform's libm", "[surface][certify][libm]")
{
    const auto holds = [](const IntervalScalar& s, const double below, const double above) {
        return Encloses(s, below) && Encloses(s, above);
    };
    for (const StereonTest::TrigonometryRow& row : StereonTest::circularReference) {
        CAPTURE(row.Argument);
        const IntervalScalar x{row.Argument};
        CHECK(holds(sin(x), row.FirstBelow, row.FirstAbove));
        CHECK(holds(cos(x), row.SecondBelow, row.SecondAbove));
    }
    for (const StereonTest::TrigonometryRow& row : StereonTest::hyperbolicReference) {
        CAPTURE(row.Argument);
        const IntervalScalar x{row.Argument};
        CHECK(holds(sinh(x), row.FirstBelow, row.FirstAbove));
        CHECK(holds(cosh(x), row.SecondBelow, row.SecondAbove));
    }
}

/// A radicand below zero throughout has no root: the result bounds nothing,
/// so no certificate can rest on it.
TEST_CASE("the root of a negative enclosure bounds nothing", "[surface][certify]")
{
    const double unbounded = std::numeric_limits<double>::infinity();
    CHECK(sqrt(IntervalScalar{Interval{-2.0, -1.0}}).Value == Interval{0.0, unbounded});
    CHECK(sqrt(IntervalScalar{Interval{}}).Value == Interval{0.0, unbounded});
    CHECK(sqrt(IntervalScalar{0.0}).Value == Interval{0.0});
    CHECK(sqrt(IntervalScalar{Interval{-1.0, 4.0}}).Value.GetUpper() < 2.1);
}

TEST_CASE("a circle evaluated over a parameter interval encloses its points", "[surface][certify]")
{
    const Circle circle{Point3{1.0, 2.0, 3.0}, 2.5, Vec3{0.0, 1.0, 0.0}, Vec3{0.0, 0.0, 1.0}};
    const Stereon::BasicCircle<IntervalScalar, 3> wide{
        {IntervalScalar{1.0}, IntervalScalar{2.0}, IntervalScalar{3.0}},
        IntervalScalar{2.5},
        {IntervalScalar{0.0}, IntervalScalar{1.0}, IntervalScalar{0.0}},
        {IntervalScalar{0.0}, IntervalScalar{0.0}, IntervalScalar{1.0}}};
    const Interval span{0.4, 1.1};
    const auto p = Eval(wide, IntervalScalar{span});
    const auto d = Deriv(wide, IntervalScalar{span}, 1);
    for (int k = 0; k <= 50; ++k) {
        const double t = span.GetLower() + Width(span) * k / 50.0;
        const Point3 q = Eval(circle, t);
        const Vec3 v = Deriv(circle, t, 1);
        REQUIRE((Encloses(p.X, q.X) && Encloses(p.Y, q.Y) && Encloses(p.Z, q.Z)));
        REQUIRE((Encloses(d.X, v.X) && Encloses(d.Y, v.Y) && Encloses(d.Z, v.Z)));
    }
}

TEST_CASE("a line on a plane and a circle on a cylinder are certified to tiny bounds",
          "[surface][certify]")
{
    const Curve line{Line{Point3{1.0, 2.0, 0.0}, Normalized(Vec3{3.0, 4.0, 0.0})}};
    const Curve2d onPlane{Line2d{Point2{1.0, 2.0}, Vec2{0.6, 0.8}}};
    const auto flat = CertifyDeviation(line, xy, onPlane, Interval{-10.0, 10.0}, 1e-6);
    REQUIRE(flat.has_value());
    REQUIRE(flat->Bound <= 1e-13);

    const Curve circle{
        Circle{Point3{0.0, 0.0, 3.0}, 5.0, Vec3{1.0, 0.0, 0.0}, Vec3{0.0, 1.0, 0.0}}};
    const Curve2d onCylinder{Line2d{Point2{0.0, 3.0}, Vec2{1.0, 0.0}}};
    const auto round = CertifyDeviation(circle, aboutZ, onCylinder, Interval{0.0, 2.0 * pi}, 1e-5);
    REQUIRE(round.has_value());
    // A circle along a unit-speed turn is of the closed form, so the whole
    // turn is proved at once and the bound is the rounding of the
    // coefficients, where the bisection needed 4096 spans to get within the
    // target (issue #155).
    REQUIRE(round->Bound <= 1e-13);
    REQUIRE(round->Spans == 1);
}

namespace {

/// The largest |c(t) - S(p(t))| at n + 1 parameters of the range: what
/// every proved bound must be at least.
double SampledDeviation(const Curve& c, const Surface& s, const Curve2d& p, const Interval& range,
                        const int n = 2000)
{
    double worst = 0.0;
    for (int k = 0; k <= n; ++k) {
        const double t = range.GetLower() + Width(range) * k / n;
        worst = std::max(worst, Distance(Eval(c, t), Eval(s, Eval(p, t))));
    }
    return worst;
}

} // namespace

TEST_CASE("the closed-form certificate never bounds below the deviation", "[surface][certify]")
{
    // Pcurves moved off their curves by known amounts: the one-step bound
    // must cover the sampled deviation at every amount, and the result must
    // agree with what the bisection proves or refutes.
    const Curve circle{
        Circle{Point3{0.0, 0.0, 3.0}, 5.0, Vec3{1.0, 0.0, 0.0}, Vec3{0.0, 1.0, 0.0}}};
    const Curve ellipse{Stereon::Ellipse{Point3{1.0, -2.0, 0.0}, 4.0, 1.5, Vec3{0.6, 0.8, 0.0},
                                         Vec3{-0.8, 0.6, 0.0}}};
    for (const double off : {0.0, 1e-9, 1e-7, 3e-6, 1e-4}) {
        INFO("offset " << off);
        const Interval turn{-1.0, 2.0 * pi - 1.0};
        const std::vector<std::pair<Curve, std::pair<Surface, Curve2d>>> cases{
            {circle, {aboutZ, Curve2d{Line2d{Point2{0.0, 3.0 + off}, Vec2{1.0, 0.0}}}}},
            {circle, {aboutZ, Curve2d{Line2d{Point2{off, 3.0}, Vec2{1.0, 0.0}}}}},
            {ellipse,
             {xy, Curve2d{Stereon::Ellipse2d{Point2{1.0 + off, -2.0}, 4.0, 1.5, Vec2{0.6, 0.8},
                                             Vec2{-0.8, 0.6}}}}},
            {ellipse,
             {xy, Curve2d{Stereon::Ellipse2d{Point2{1.0, -2.0}, 4.0 + off, 1.5, Vec2{0.6, 0.8},
                                             Vec2{-0.8, 0.6}}}}},
        };
        for (const auto& [curve, onto] : cases) {
            const auto& [surface, pcurve] = onto;
            const double sampled = SampledDeviation(curve, surface, pcurve, turn);
            const auto loose = CertifyDeviation(curve, surface, pcurve, turn, 1.0);
            REQUIRE(loose.has_value());
            REQUIRE(loose->Bound >= sampled);
            const auto tight = CertifyDeviation(curve, surface, pcurve, turn, 1e-5);
            REQUIRE(tight.has_value() == (sampled <= 1e-5));
            if (tight) {
                REQUIRE(tight->Bound >= sampled);
                REQUIRE(tight->Bound <= 1e-5);
            }
        }
    }
}

TEST_CASE("a helix on a cylinder is left to the bisection", "[surface][certify]")
{
    // u = t / 2 is a line of the parameter plane but not a unit-speed turn:
    // its image is not of the closed form, so the bisection proves it.
    const Curve circle{
        Circle{Point3{0.0, 0.0, 3.0}, 5.0, Vec3{1.0, 0.0, 0.0}, Vec3{0.0, 1.0, 0.0}}};
    const Curve2d slow{Line2d{Point2{0.0, 3.0}, Vec2{0.5, 0.0}}};
    const auto result = CertifyDeviation(circle, aboutZ, slow, Interval{0.0, 1.0}, 1e-5);
    REQUIRE_FALSE(result.has_value()); // the curves part: the circle runs twice as fast
    REQUIRE(result.error().GetCode() == ErrorCode::CertificationFailed);
}

TEST_CASE("a pcurve off its curve fails certification, or is bounded above its error",
          "[surface][certify]")
{
    // The circle sits at height 3; the pcurve claims 3.001.
    const Curve circle{
        Circle{Point3{0.0, 0.0, 3.0}, 5.0, Vec3{1.0, 0.0, 0.0}, Vec3{0.0, 1.0, 0.0}}};
    const Curve2d wrong{Line2d{Point2{0.0, 3.001}, Vec2{1.0, 0.0}}};
    const auto failed = CertifyDeviation(circle, aboutZ, wrong, Interval{0.0, 2.0 * pi}, 1e-5);
    REQUIRE_FALSE(failed.has_value());
    REQUIRE(failed.error().GetCode() == ErrorCode::CertificationFailed);
    const auto loose = CertifyDeviation(circle, aboutZ, wrong, Interval{0.0, 2.0 * pi}, 2e-3);
    REQUIRE(loose.has_value());
    REQUIRE(loose->Bound >= 1e-3);
    REQUIRE(loose->Bound <= 2e-3);
}

TEST_CASE("B-spline curves and pcurves are certified through their poles", "[surface][certify]")
{
    // A cubic through samples of a line, as a pcurve and as a 3D curve.
    std::vector<Point2> samples2d;
    std::vector<Point3> samples3d;
    for (int k = 0; k <= 8; ++k) {
        const double t = k / 8.0;
        samples2d.emplace_back(1.0 + 3.0 * t, 2.0 + 4.0 * t);
        samples3d.emplace_back(1.0 + 3.0 * t, 2.0 + 4.0 * t, 0.0);
    }
    const auto fit2d = Interpolate(samples2d, 3, Stereon::Parametrization::Uniform);
    const auto fit3d = Interpolate(samples3d, 3, Stereon::Parametrization::Uniform);
    REQUIRE((fit2d.has_value() && fit3d.has_value()));
    const Curve line{Line{Point3{1.0, 2.0, 0.0}, Vec3{3.0, 4.0, 0.0}}};
    const Curve2d onPlane{Line2d{Point2{1.0, 2.0}, Vec2{3.0, 4.0}}};
    const Interval unit{0.0, 1.0};
    const auto splinePcurve = CertifyDeviation(line, xy, Curve2d{fit2d->Curve}, unit, 1e-6);
    REQUIRE(splinePcurve.has_value());
    REQUIRE(splinePcurve->Bound <= 1e-6);
    const auto splineCurve = CertifyDeviation(Curve{fit3d->Curve}, xy, onPlane, unit, 1e-6);
    REQUIRE(splineCurve.has_value());
    REQUIRE(splineCurve->Bound <= 1e-6);
    REQUIRE(splineCurve->Bound < 1e-9);
}

TEST_CASE("certification covers parallels on cones, spheres and tori", "[surface][certify]")
{
    const Vec3 x{1.0, 0.0, 0.0};
    const Vec3 y{0.0, 1.0, 0.0};
    const Interval turn{0.0, 2.0 * std::numbers::pi};
    const Curve2d parallel{Line2d{Point2{0.0, 0.5}, Vec2{1.0, 0.0}}};
    const auto check = [&](const Surface& surface, const Circle& circle) {
        const auto certificate = CertifyDeviation(Curve{circle}, surface, parallel, turn, 1e-9);
        INFO((certificate ? std::string() : std::string(certificate.error().GetMessage())));
        REQUIRE(certificate.has_value());
        REQUIRE(certificate->Bound <= 1e-9);
        REQUIRE(certificate->Spans == 1);
    };
    // The sphere's latitude 0.5, the torus's tube angle 0.5, the cone's
    // generator distance 0.5.
    check(Surface{Stereon::Sphere{Point3{}, 2.0, x, y, true}},
          Circle{Point3{0.0, 0.0, 2.0 * std::sin(0.5)}, 2.0 * std::cos(0.5), x, y});
    check(Surface{Stereon::Torus{Point3{}, 3.0, 1.0, x, y, true}},
          Circle{Point3{0.0, 0.0, std::sin(0.5)}, 3.0 + std::cos(0.5), x, y});
    const double a = std::numbers::pi / 6.0;
    check(Surface{Stereon::Cone{Point3{}, 1.0, a, x, y, true}},
          Circle{Point3{0.0, 0.0, 0.5 * std::cos(a)}, 1.0 + 0.5 * std::sin(a), x, y});
}

/// Verify one-span certification against angle addition for both chart orientations.
TEST_CASE("spherical parallels certify in one span with phase and orientation",
          "[surface][certify][sphere-parallel]")
{
    const Vec3 x{1.0, 0.0, 0.0};
    const Vec3 y{0.0, 1.0, 0.0};
    // Both longitude directions, handednesses, and nonzero latitude and
    // phase. The analytic oracle comes from the angle addition formula,
    // not from projecting the circle back to the sphere.
    for (const bool rightHanded : {false, true}) {
        for (const double sense : {-1.0, 1.0}) {
            for (const double latitude : {-0.5, 0.0, 0.5}) {
                const double phase = 0.25;
                const Point3 center{1.0, -2.0, 3.0};
                const double height = (rightHanded ? 1.0 : -1.0) * 2.0 * std::sin(latitude);
                const Vec3 radial{std::cos(phase), std::sin(phase), 0.0};
                const Vec3 tangent{-sense * std::sin(phase), sense * std::cos(phase), 0.0};
                const Surface sphere{Stereon::Sphere{center, 2.0, x, y, rightHanded}};
                const Point3 circleCenter = center + Vec3{0.0, 0.0, height};
                const Circle geometry{circleCenter, 2.0 * std::cos(latitude), radial, tangent};
                const Curve circle{geometry};
                const Curve2d parallel{Line2d{Point2{phase, latitude}, Vec2{sense, 0.0}}};
                const Interval range{-0.5, 2.0 * pi - 0.5};
                const auto certificate = CertifyDeviation(circle, sphere, parallel, range, 1e-7);
                REQUIRE(certificate.has_value());
                CHECK(certificate->Bound <= 1e-7);
                CHECK(certificate->Spans == 1);
            }
        }
    }
}

/// Verify a known translation bound and reject wrong fixed-parameter correspondence.
TEST_CASE("spherical parallel certificate preserves fixed parameter correspondence",
          "[surface][certify][sphere-parallel]")
{
    const Vec3 x{1.0, 0.0, 0.0};
    const Vec3 y{0.0, 1.0, 0.0};
    const Surface sphere{Stereon::Sphere{Point3{}, 2.0, x, y, true}};
    const Interval turn{0.0, 2.0 * pi};
    const Curve displaced{Circle{Point3{0.0, 0.0, 0.001}, 2.0, x, y}};
    const Curve2d parallel{Line2d{Point2{}, Vec2{1.0, 0.0}}};
    // The exact residual is a constant translation in z.
    const auto loose = CertifyDeviation(displaced, sphere, parallel, turn, 0.002);
    REQUIRE(loose.has_value());
    CHECK(loose->Bound >= 0.001);
    CHECK(loose->Bound <= 0.002);
    CHECK(loose->Spans == 1);
    const auto tight = CertifyDeviation(displaced, sphere, parallel, turn, 1e-5);
    REQUIRE_FALSE(tight.has_value());
    CHECK(tight.error().GetCode() == ErrorCode::CertificationFailed);

    // These parameter curves follow the very same geometric equator,
    // but at the wrong phase, direction or speed. Set membership is not
    // sufficient to certify fixed-parameter correspondence.
    const Curve equator{Circle{Point3{}, 2.0, x, y}};
    const std::array wrongPcurves{
        Line2d{Point2{0.01, 0.0}, Vec2{1.0, 0.0}}, Line2d{Point2{}, Vec2{-1.0, 0.0}},
        Line2d{Point2{}, Vec2{0.5, 0.0}}, Line2d{Point2{}, Vec2{1.0, 0.01}}};
    for (const Line2d& wrong : wrongPcurves) {
        const auto failed = CertifyDeviation(equator, sphere, Curve2d{wrong}, turn, 1e-5);
        REQUIRE_FALSE(failed.has_value());
        CHECK(failed.error().GetCode() == ErrorCode::CertificationFailed);
    }
}

/// Certify a fitted nonparallel spherical pcurve against an analytic tilted
/// circle, including an independent pointwise residual check and a bad fit.
TEST_CASE("fitted tilted spherical pcurves retain their deviation certificate",
          "[surface][certify][sphere-fitted]")
{
    const Vec3 x{1.0, 0.0, 0.0};
    const Vec3 y{0.0, 1.0, 0.0};
    const double tilt = 0.3;
    const double phase = 0.25;
    const Vec3 tiltedY{0.0, std::cos(tilt), std::sin(tilt)};
    const Vec3 radial = std::cos(phase) * x + std::sin(phase) * tiltedY;
    const Vec3 tangent = -std::sin(phase) * x + std::cos(phase) * tiltedY;
    const Curve circle{Circle{Point3{}, 2.0, radial, tangent}};
    const Interval range{0.0, 1.0};
    for (const bool rightHanded : {false, true}) {
        const double sign = rightHanded ? 1.0 : -1.0;
        const Surface sphere{Stereon::Sphere{Point3{}, 2.0, x, y, rightHanded}};
        std::vector<Point2> samples;
        for (int k = 0; k <= 128; ++k) {
            const double angle = phase + static_cast<double>(k) / 128.0;
            samples.emplace_back(std::atan2(std::cos(tilt) * std::sin(angle), std::cos(angle)),
                                 sign * std::asin(std::sin(tilt) * std::sin(angle)));
        }
        const auto fit = Interpolate(samples, 3, Stereon::Parametrization::Uniform);
        REQUIRE(fit.has_value());
        const Curve2d pcurve{fit->Curve};
        const auto certificate = CertifyDeviation(circle, sphere, pcurve, range, 1e-5);
        REQUIRE(certificate.has_value());
        CHECK(certificate->Bound >= SampledDeviation(circle, sphere, pcurve, range));
        CHECK(certificate->Bound <= 1e-5);
        for (Point2& uv : samples) {
            uv.Y += 0.01;
        }
        const auto badFit = Interpolate(samples, 3, Stereon::Parametrization::Uniform);
        REQUIRE(badFit.has_value());
        const Curve2d displaced{badFit->Curve};
        const auto failed = CertifyDeviation(circle, sphere, displaced, range, 1e-5);
        REQUIRE_FALSE(failed.has_value());
        CHECK(failed.error().GetCode() == ErrorCode::CertificationFailed);
    }
}

/// Independent chart-section formulas for elementary surfaces, with
/// signed unit-rate meridians, an ellipsoid parallel and a cone ruling.
/// Check the actual correspondence, not membership in the same surface.
TEST_CASE("elementary chart sections certify without subdivision", "[surface][certify]")
{
    const Vec3 x{1.0, 0.0, 0.0};
    const Vec3 y{0.0, 1.0, 0.0};
    const Vec3 z{0.0, 0.0, 1.0};
    const Surface sphere{Stereon::Sphere{Point3{}, 2.0, x, y, true}};
    const Surface torus{Stereon::Torus{Point3{}, 3.0, 1.0, x, y, true}};
    const Surface ellipsoid{Stereon::Ellipsoid{Point3{}, 4.0, 3.0, 2.0, x, y, true}};
    const double angle = pi / 6.0;
    const Surface cone{Stereon::Cone{Point3{}, 2.0, angle, x, y, true}};
    const Interval range{-0.5, 0.5};
    const auto check = [&](const Curve& curve, const Surface& surface, const Curve2d& pcurve) {
        const auto certificate = CertifyDeviation(curve, surface, pcurve, range, 1e-7);
        REQUIRE(certificate.has_value());
        CHECK(certificate->Spans == 1);
        CHECK(certificate->Bound <= 1e-7);
        CHECK(certificate->Bound >= SampledDeviation(curve, surface, pcurve, range));
    };
    for (const double sense : {-1.0, 1.0}) {
        const Curve2d meridian{Line2d{Point2{}, Vec2{0.0, sense}}};
        check(Curve{Circle{Point3{}, 2.0, x, sense * z}}, sphere, meridian);
        check(Curve{Circle{Point3{3.0, 0.0, 0.0}, 1.0, x, sense * z}}, torus, meridian);
        check(Curve{Stereon::Ellipse{Point3{}, 4.0, 2.0, x, sense * z}}, ellipsoid, meridian);
        const Curve2d parallel{Line2d{Point2{0.0, 0.25}, Vec2{sense, 0.0}}};
        const double c = std::cos(0.25);
        const double s = std::sin(0.25);
        const Point3 center{0.0, 0.0, 2.0 * s};
        const Curve section{Stereon::Ellipse{center, 4.0 * c, 3.0 * c, x, sense * y}};
        check(section, ellipsoid, parallel);
        const Curve wrong{Circle{Point3{}, 2.0, x, -sense * z}};
        const auto failed = CertifyDeviation(wrong, sphere, meridian, range, 1e-7);
        REQUIRE_FALSE(failed.has_value());
        CHECK(failed.error().GetCode() == ErrorCode::CertificationFailed);
    }
    const Curve ruling{Line{Point3{2.0, 0.0, 0.0}, std::sin(angle) * x + std::cos(angle) * z}};
    const Curve2d generator{Line2d{Point2{}, Vec2{0.0, 1.0}}};
    check(ruling, cone, generator);
}

/// The tolerant tangent circle of a sphere and a coaxial cylinder lies a
/// set distance d off one surface along its whole turn: the cosine and
/// sine coefficients of the residual are orthogonal and d long each. The
/// one-step bound must prove d within a target just above it (issue #155:
/// their sum, 2 d, did not, and the bisection took 25 ms a case), and
/// must still refuse a target just below it, a wrong phase or a wrong
/// speed. Every bound is checked against independent samples.
TEST_CASE("a circle a set distance off a parallel certifies in one step",
          "[surface][certify][sphere-parallel]")
{
    const Vec3 x{1.0, 0.0, 0.0};
    const Vec3 y{0.0, 1.0, 0.0};
    const double radius = 2.0;
    const Interval turn{0.0, 2.0 * pi};
    const Interval piece{0.3, 2.5};
    for (const Point3 centre : {Point3{}, Point3{480000.0, -300000.0, 210000.0}}) {
        const Surface sphere{Stereon::Sphere{centre, radius, x, y, true}};
        for (const double d : {1e-5, 1e-3, 1e-2}) {
            for (const double across : {-0.99 * d, 0.99 * d}) {
                INFO("centre x " << centre.X << ", tolerance " << d << ", across " << across);
                const Curve circle{Circle{centre, radius + across, x, y}};
                const Curve2d equator{Line2d{Point2{}, Vec2{1.0, 0.0}}};
                // The bound is on the curves as real geometry. A sample is
                // two points evaluated in doubles, each coordinate within a
                // unit in the last place of its magnitude, so far from the
                // origin a sampled distance can exceed the true one by a
                // few such units; the bound owes the samples no more.
                const double magnitude =
                    std::max({std::abs(centre.X), std::abs(centre.Y), std::abs(centre.Z)}) + radius;
                const double rounding = 4.0 * std::numeric_limits<double>::epsilon() * magnitude;
                for (const Interval& range : {turn, piece}) {
                    const double sampled = SampledDeviation(circle, sphere, equator, range);
                    const auto proved = CertifyDeviation(circle, sphere, equator, range, d);
                    REQUIRE(proved.has_value());
                    CHECK(proved->Spans == 1);
                    CHECK(proved->Bound >= sampled - rounding);
                    CHECK(proved->Bound >= std::abs(across) * (1.0 - 1e-9));
                    CHECK(proved->Bound <= d);
                }
                const auto below =
                    CertifyDeviation(circle, sphere, equator, turn, 0.98 * std::abs(across));
                REQUIRE_FALSE(below.has_value());
                CHECK(below.error().GetCode() == ErrorCode::CertificationFailed);
                // The same circle on the equator at the wrong phase or speed
                // deviates by far more than the target: refused.
                for (const Line2d wrong :
                     {Line2d{Point2{0.01, 0.0}, Vec2{1.0, 0.0}}, Line2d{Point2{}, Vec2{-1.0, 0.0}},
                      Line2d{Point2{}, Vec2{0.5, 0.0}}}) {
                    const auto failed = CertifyDeviation(circle, sphere, Curve2d{wrong}, turn, d);
                    REQUIRE_FALSE(failed.has_value());
                    CHECK(failed.error().GetCode() == ErrorCode::CertificationFailed);
                }
            }
        }
    }
    // A cylinder of the other radius along the same circle: its unit-speed
    // turn has the same residual form.
    const Surface cylinder{Cylinder{Point3{}, radius, x, y, true}};
    const Curve circle{Circle{Point3{0.0, 0.0, 0.5}, radius - 0.0099, x, y}};
    const Curve2d turnAt{Line2d{Point2{0.0, 0.5}, Vec2{1.0, 0.0}}};
    const auto proved = CertifyDeviation(circle, cylinder, turnAt, turn, 0.01);
    REQUIRE(proved.has_value());
    CHECK(proved->Spans == 1);
    CHECK(proved->Bound >= SampledDeviation(circle, cylinder, turnAt, turn));
}

/// A phase error of the pcurve along a parallel moves every point by the
/// same chord, 2 r sin(delta / 2): the one-step bound proves it within a
/// target just above that, and never below the sampled deviation of an
/// ellipse whose residual coefficients are neither orthogonal nor equal.
TEST_CASE("the one-step bound follows the residual's largest stretch", "[surface][certify]")
{
    const Vec3 x{1.0, 0.0, 0.0};
    const Vec3 y{0.0, 1.0, 0.0};
    const Interval turn{0.0, 2.0 * pi};
    const Curve circle{Circle{Point3{0.0, 0.0, 3.0}, 5.0, x, y}};
    for (const double delta : {1e-7, 1e-5, 1e-3}) {
        INFO("phase error " << delta);
        const Curve2d late{Line2d{Point2{delta, 3.0}, Vec2{1.0, 0.0}}};
        const double chord = 2.0 * 5.0 * std::sin(0.5 * delta);
        const auto proved = CertifyDeviation(circle, aboutZ, late, turn, 1.01 * chord);
        REQUIRE(proved.has_value());
        CHECK(proved->Spans == 1);
        CHECK(proved->Bound >= SampledDeviation(circle, aboutZ, late, turn));
    }
    const Curve ellipse{Stereon::Ellipse{Point3{1.0, -2.0, 0.0}, 4.0, 1.5, Vec3{0.6, 0.8, 0.0},
                                         Vec3{-0.8, 0.6, 0.0}}};
    for (const double off : {1e-6, 1e-4, 1e-2}) {
        INFO("offset " << off);
        const Curve2d skewed{Stereon::Ellipse2d{Point2{1.0, -2.0}, 4.0 + off, 1.5 - 0.5 * off,
                                                Vec2{0.6, 0.8}, Vec2{-0.8, 0.6}}};
        const double sampled = SampledDeviation(ellipse, xy, skewed, turn, 20000);
        const auto proved = CertifyDeviation(ellipse, xy, skewed, turn, 1.2 * off);
        REQUIRE(proved.has_value());
        CHECK(proved->Spans == 1);
        CHECK(proved->Bound >= sampled);
    }
}

/// Compare the direct residual certificate against independent analytic
/// ellipsoid sections, including translated/reflected frames and an
/// incorrect fitted chart. The generic fallback remains valid too.
TEST_CASE("fitted ellipsoid chart residual encloses sampled deviation", "[surface][certify]")
{
    const Vec3 x{1.0, 0.0, 0.0};
    const Vec3 y{0.0, 1.0, 0.0};
    const double tilt = 0.4;
    const double cs = std::cos(tilt);
    const double sn = std::sin(tilt);
    const Interval range{0.0, 1.0};
    for (const bool rightHanded : {false, true}) {
        const double sign = rightHanded ? 1.0 : -1.0;
        const Point3 center{12.0, -8.0, 4.0};
        const Surface ellipsoid{Stereon::Ellipsoid{center, 4.0, 3.0, 2.0, x, y, rightHanded}};
        const Vec3 minor{0.0, 3.0 * cs, sign * 2.0 * sn};
        const Curve ellipse{
            Stereon::Ellipse{center, 4.0, Stereon::Length(minor), x, Stereon::Normalized(minor)}};
        std::vector<Point2> samples;
        for (int k = 0; k <= 64; ++k) {
            const double t = static_cast<double>(k) / 64.0;
            samples.emplace_back(std::atan2(cs * std::sin(t), std::cos(t)),
                                 std::asin(sn * std::sin(t)));
        }
        const auto fitted = Interpolate(samples, 3, Stereon::Parametrization::Uniform);
        REQUIRE(fitted.has_value());
        const Curve2d pcurve{fitted->Curve};
        const auto certificate = CertifyDeviation(ellipse, ellipsoid, pcurve, range, 1e-5);
        REQUIRE(certificate.has_value());
        CHECK(certificate->Bound >= SampledDeviation(ellipse, ellipsoid, pcurve, range, 10000));
        CHECK(certificate->Bound <= 1e-5);
        for (Point2& uv : samples) {
            uv.X += 0.01;
        }
        const auto wrong = Interpolate(samples, 3, Stereon::Parametrization::Uniform);
        REQUIRE(wrong.has_value());
        const Curve2d displaced{wrong->Curve};
        const auto failed = CertifyDeviation(ellipse, ellipsoid, displaced, range, 1e-5);
        REQUIRE_FALSE(failed.has_value());
        CHECK(failed.error().GetCode() == ErrorCode::CertificationFailed);
    }
}

/// An ellipse on a cone with its fitted pcurve: the cone chart's residual
/// series bounds the sampled deviation from above, for both handednesses,
/// both signs of the angle and a cone with a reference radius; a pcurve
/// displaced, out of phase or running at the wrong speed is refused.
TEST_CASE("fitted cone chart residual encloses sampled deviation", "[surface][certify]")
{
    const Vec3 x{1.0, 0.0, 0.0};
    const Vec3 y{0.0, 1.0, 0.0};
    const double angle = pi / 6.0;
    // A section of the cone by a plane, its chart parameters from the
    // inverse chart, fitted and certified.
    for (const bool rightHanded : {true, false}) {
        for (const double semi : {angle, -angle}) {
            for (const double radius : {0.0, 1.5}) {
                INFO("right-handed " << rightHanded << " semi-angle " << semi << " radius "
                                     << radius);
                const Stereon::Cone cone{Point3{2.0, -1.0, 0.5}, radius, semi, x, y, rightHanded};
                const Surface surface{cone};
                const Vec3 k = Axis(cone);
                const double sn = std::sin(semi);
                const double cs = std::cos(semi);
                // The points apex + w(u) g(u), w(u) = w0 / (1 + e cos u),
                // |e| < 1, are where a plane across the axis meets the
                // generators g(u): an ellipse round the axis.
                const Point3 apex = Apex(cone);
                const double w0 = 3.0;
                const double e = 0.25;
                const auto pointAt = [&](const double u) {
                    const Vec3 g = sn * (std::cos(u) * x + std::sin(u) * y) + cs * k;
                    return apex + (w0 / (1.0 + e * std::cos(u))) * g;
                };
                // The ellipse's centre and principal axes from its vertices.
                const Point3 a0 = pointAt(0.0);
                const Point3 a1 = pointAt(pi);
                const Point3 center = a0 + 0.5 * (a1 - a0);
                const double majorRadius = 0.5 * Distance(a0, a1);
                const Vec3 xe = Normalized(a0 - center);
                // Across the plane of symmetry, where the cone meets the
                // line through the centre along y.
                const Vec3 ye = y;
                const Vec3 d = center - apex;
                const double height = Dot(d, k);
                const double minorRadius = std::sqrt((height / cs) * (height / cs) - Dot(d, d));
                const Curve ellipse{Stereon::Ellipse{center, majorRadius, minorRadius, xe, ye}};
                std::vector<Point2> samples;
                const int count = 96;
                for (int i = 0; i <= count; ++i) {
                    const double t = 2.0 * pi * i / count;
                    const Point3 p = Eval(ellipse, t);
                    const Vec3 r = p - cone.Origin;
                    const double along = Dot(r, k) / cs;
                    const double nappe = radius + along * sn > 0.0 ? 1.0 : -1.0;
                    double u = std::atan2(nappe * Dot(r, y), nappe * Dot(r, x));
                    if (!samples.empty()) {
                        u += 2.0 * pi * std::round((samples.back().X - u) / (2.0 * pi));
                    }
                    samples.emplace_back(u, along);
                }
                const Interval range{0.0, 2.0 * pi};
                const auto fitted = Interpolate(samples, 3, Stereon::Parametrization::Uniform);
                REQUIRE(fitted.has_value());
                const auto pcurve = Stereon::Reparametrized(fitted->Curve, range);
                REQUIRE(pcurve.has_value());
                const Curve2d onCone{*pcurve};
                const double sampled = SampledDeviation(ellipse, surface, onCone, range, 20000);
                REQUIRE(sampled < 1e-5);
                const auto certificate = CertifyDeviation(ellipse, surface, onCone, range, 1e-5);
                REQUIRE(certificate.has_value());
                CHECK(certificate->Bound >= sampled);
                CHECK(certificate->Bound <= 1e-5);
                // Displaced, out of phase, or at the wrong speed: refused.
                std::vector<Point2> displaced = samples;
                for (Point2& uv : displaced) {
                    uv.Y += 1e-3;
                }
                const auto shifted = Interpolate(displaced, 3, Stereon::Parametrization::Uniform);
                REQUIRE(shifted.has_value());
                const auto off = Stereon::Reparametrized(shifted->Curve, range);
                REQUIRE(off.has_value());
                const auto refused = CertifyDeviation(ellipse, surface, Curve2d{*off}, range, 1e-5);
                REQUIRE_FALSE(refused.has_value());
                CHECK(refused.error().GetCode() == ErrorCode::CertificationFailed);
                const auto late =
                    Stereon::Reparametrized(fitted->Curve, Interval{0.01, 0.01 + 2.0 * pi});
                REQUIRE(late.has_value());
                const auto phase = CertifyDeviation(ellipse, surface, Curve2d{*late},
                                                    Interval{0.01, 2.0 * pi}, 1e-5);
                REQUIRE_FALSE(phase.has_value());
                const auto fast =
                    Stereon::Reparametrized(fitted->Curve, Interval{0.0, 2.0 * pi - 0.01});
                REQUIRE(fast.has_value());
                const auto speed = CertifyDeviation(ellipse, surface, Curve2d{*fast},
                                                    Interval{0.0, 2.0 * pi - 0.01}, 1e-5);
                REQUIRE_FALSE(speed.has_value());
            }
        }
    }
}

/// A triple interior knot is outside the simple-knot direct path. The
/// two cubic Bezier pieces parameterize the same equator with u=t, so
/// the existing piecewise generic certificate must still succeed.
TEST_CASE("oval residual proof retains the repeated-knot fallback", "[surface][certify]")
{
    const Vec3 x{1.0, 0.0, 0.0};
    const Vec3 y{0.0, 1.0, 0.0};
    const Surface sphere{Stereon::Sphere{Point3{}, 2.0, x, y, true}};
    const Curve circle{Circle{Point3{}, 2.0, x, y}};
    const std::vector<double> knots{0, 0, 0, 0, 0.5, 0.5, 0.5, 1, 1, 1, 1};
    std::vector<Point2> poles;
    for (int k = 0; k <= 6; ++k) {
        poles.emplace_back(static_cast<double>(k) / 6.0, 0.0);
    }
    const auto spline = Stereon::MakeBSplineCurve(3, knots, poles);
    REQUIRE(spline.has_value());
    const Curve2d pcurve{*spline};
    const Interval range{0.0, 1.0};
    const auto certificate = CertifyDeviation(circle, sphere, pcurve, range, 1e-6);
    REQUIRE(certificate.has_value());
    CHECK(certificate->Bound >= SampledDeviation(circle, sphere, pcurve, range));
    CHECK(certificate->Bound <= 1e-6);
}

TEST_CASE("certification refuses what it cannot bound", "[surface][certify]")
{
    const Curve line{Line{Point3{}, Vec3{1.0, 0.0, 0.0}}};
    const Curve2d onPlane{Line2d{Point2{}, Vec2{1.0, 0.0}}};
    // A parabola as the pcurve has no interval trace.
    const Curve2d parabola{Stereon::Parabola2d{Point2{}, 1.0, Vec2{1.0, 0.0}, Vec2{0.0, 1.0}}};
    REQUIRE(CertifyDeviation(line, xy, parabola, Interval{0.0, 1.0}, 1e-6).error().GetCode() ==
            ErrorCode::NotSupported);
    REQUIRE(CertifyDeviation(line, xy, onPlane, Interval::Everything(), 1e-6).error().GetCode() ==
            ErrorCode::InvalidInput);
    REQUIRE(CertifyDeviation(line, xy, onPlane, Interval{0.0, 1.0}, 0.0).error().GetCode() ==
            ErrorCode::InvalidInput);
}

TEST_CASE("certification handles the edges of its input", "[surface][certify]")
{
    const Curve line{Line{Point3{1.0, 2.0, 0.0}, Vec3{3.0, 4.0, 0.0}}};
    const Curve2d onPlane{Line2d{Point2{1.0, 2.0}, Vec2{3.0, 4.0}}};
    // A range of one parameter: one span, the point's own enclosure.
    const auto point = CertifyDeviation(line, xy, onPlane, Interval{0.5, 0.5}, 1e-6);
    REQUIRE(point.has_value());
    REQUIRE(point->Spans == 1);
    REQUIRE(point->Bound <= 1e-14);
    // A range too narrow to split below a target under the rounding floor:
    // the failure names the span and the bound it reached.
    const auto floor = CertifyDeviation(line, xy, onPlane, Interval{0.5, 0.5 + 1e-15}, 1e-300);
    REQUIRE_FALSE(floor.has_value());
    REQUIRE(floor.error().GetCode() == ErrorCode::CertificationFailed);
    REQUIRE(std::string(floor.error().GetMessage()).find("after") != std::string::npos);
    // A pcurve off its curve fails on the first span, by a witness point.
    const Curve2d wrong{Line2d{Point2{1.0, 2.5}, Vec2{3.0, 4.0}}};
    const auto witness = CertifyDeviation(line, xy, wrong, Interval{0.0, 1.0}, 1e-6);
    REQUIRE_FALSE(witness.has_value());
    REQUIRE(std::string(witness.error().GetMessage()).find("at least") != std::string::npos);
}

/// Low-degree curves retain the original certificate and domain guard;
/// a rational curve with the wrong parameter correspondence is refuted.
TEST_CASE("B-splines of low degree are certified and their parameter correspondence checked",
          "[surface][certify]")
{
    std::vector<Point2> samples;
    for (int k = 0; k <= 6; ++k) {
        samples.emplace_back(1.0 + 3.0 * k / 6.0, 2.0 + 4.0 * k / 6.0);
    }
    const Curve line{Line{Point3{1.0, 2.0, 0.0}, Vec3{3.0, 4.0, 0.0}}};
    for (const int degree : {1, 2}) {
        const auto fit = Interpolate(samples, degree, Stereon::Parametrization::Uniform);
        REQUIRE(fit.has_value());
        const auto certificate =
            CertifyDeviation(line, xy, Curve2d{fit->Curve}, Interval{0.0, 1.0}, 1e-6);
        REQUIRE(certificate.has_value());
        REQUIRE(certificate->Bound <= 1e-6);
        // Outside the spline's domain: refused, never evaluated.
        REQUIRE(CertifyDeviation(line, xy, Curve2d{fit->Curve}, Interval{0.0, 1.5}, 1e-6)
                    .error()
                    .GetCode() == ErrorCode::InvalidInput);
    }
    const auto rational = Stereon::MakeBSplineCurve(
        1, {0.0, 0.0, 1.0, 1.0}, std::vector<Point2>{Point2{1.0, 2.0}, Point2{4.0, 6.0}},
        std::vector<double>{1.0, 2.0});
    REQUIRE(rational.has_value());
    // Same geometric line, but unequal weights change its parameterization.
    const auto mismatch = CertifyDeviation(line, xy, Curve2d{*rational}, Interval{0.0, 1.0}, 1e-6);
    REQUIRE_FALSE(mismatch.has_value());
    REQUIRE(mismatch.error().GetCode() == ErrorCode::CertificationFailed);
    const auto loose = CertifyDeviation(line, xy, Curve2d{*rational}, Interval{0.0, 1.0}, 1.0);
    REQUIRE(loose.has_value());
    REQUIRE(loose->Bound >= SampledDeviation(line, xy, Curve2d{*rational}, Interval{0.0, 1.0}));
}

namespace {

/// The quarter circle of radius r about (0, 0, z) as a rational quadratic,
/// poles r (1, 0), r (1, 1), r (0, 1) and weights 1, 1, 2: the tangent
/// half-angle form ((1 - t^2), 2 t) / (1 + t^2), angle 2 atan t, exactly.
Stereon::BSplineCurve QuarterCircle(const double r, const double z)
{
    const auto made = Stereon::MakeBSplineCurve(
        2, {0.0, 0.0, 0.0, 1.0, 1.0, 1.0}, std::vector<Point3>{{r, 0.0, z}, {r, r, z}, {0.0, r, z}},
        std::vector<double>{1.0, 1.0, 2.0});
    REQUIRE(made.has_value());
    return *made;
}

/// The same quarter circle in a plane's parameters.
Stereon::BSplineCurve2d QuarterCircle2d(const double r, const Point2 shift)
{
    const auto made = Stereon::MakeBSplineCurve(2, {0.0, 0.0, 0.0, 1.0, 1.0, 1.0},
                                                std::vector<Point2>{{r + shift.X, shift.Y},
                                                                    {r + shift.X, r + shift.Y},
                                                                    {shift.X, r + shift.Y}},
                                                std::vector<double>{1.0, 1.0, 2.0});
    REQUIRE(made.has_value());
    return *made;
}

} // namespace

/// The tangent half-angle quarter circle matches cos and sin of 2 atan t.
TEST_CASE("a rational quadratic quarter circle evaluates to its closed form", "[surface][certify]")
{
    // The oracle the rational certificates below rest on.
    const Stereon::BSplineCurve arc = QuarterCircle(5.0, 3.0);
    for (int k = 0; k <= 64; ++k) {
        const double t = k / 64.0;
        const double angle = 2.0 * std::atan(t);
        const Point3 p = Eval(arc, t);
        CHECK_THAT(p.X, WithinAbs(5.0 * std::cos(angle), 1e-13));
        CHECK_THAT(p.Y, WithinAbs(5.0 * std::sin(angle), 1e-13));
        CHECK_THAT(p.Z, WithinAbs(3.0, 1e-13));
    }
}

/// A rational curve against a cylinder's turn: the bound brackets the exact
/// largest chord within 0.1 %, and a target 0.1 % below it is refuted.
TEST_CASE("a rational arc against a uniform turn is bounded by the closed-form chord",
          "[surface][certify]")
{
    // The arc at angle 2 atan t and the cylinder's line u = pi t / 2,
    // v = 3 lie on one circle of radius 5, a chord 10 sin(d / 2) apart for
    // the angle d(t) = 2 atan t - pi t / 2 >= 0, largest where
    // 2 / (1 + t^2) = pi / 2, at t* = sqrt(4 / pi - 1).
    const Curve arc{QuarterCircle(5.0, 3.0)};
    const Curve2d turn{Line2d{Point2{0.0, 3.0}, Vec2{pi / 2.0, 0.0}}};
    const Interval unit{0.0, 1.0};
    const double peak = std::sqrt(4.0 / pi - 1.0);
    const double chord = 10.0 * std::sin((2.0 * std::atan(peak) - pi * peak / 2.0) / 2.0);
    REQUIRE(chord > 0.7);
    const auto proved = CertifyDeviation(arc, aboutZ, turn, unit, 1.001 * chord);
    REQUIRE(proved.has_value());
    CHECK(proved->Bound >= chord);
    CHECK(proved->Bound <= 1.001 * chord);
    const auto refuted = CertifyDeviation(arc, aboutZ, turn, unit, 0.999 * chord);
    REQUIRE_FALSE(refuted.has_value());
    CHECK(refuted.error().GetCode() == ErrorCode::CertificationFailed);
}

/// Rational curve and rational pcurve on rigidly placed planes (metamorphic
/// under rigid motion), and a rational curve on a rational surface patch.
TEST_CASE("a rational arc certifies on rotated planes and on a rational cylinder patch",
          "[surface][certify]")
{
    // The arc in a plane and the same arc as the plane's rational pcurve:
    // equal but for rounding, for every rigid placement of the plane and
    // the arc (a metamorphic relation: the bound is invariant to rounding).
    const Stereon::BSplineCurve2d onPlane = QuarterCircle2d(5.0, Point2{});
    const Interval unit{0.0, 1.0};
    const std::vector<std::pair<Vec3, Vec3>> frames{
        {Vec3{1.0, 0.0, 0.0}, Vec3{0.0, 1.0, 0.0}},
        {Vec3{0.6, 0.8, 0.0}, Vec3{0.0, 0.0, 1.0}},
        {Normalized(Vec3{1.0, 1.0, 1.0}), Normalized(Vec3{1.0, -1.0, 0.0})}};
    const Point3 origin{-2.0, 7.0, 1.5};
    for (const auto& [x, y] : frames) {
        const Surface plane{Plane{origin, x, y}};
        std::vector<Point3> poles;
        for (const Point2& q : onPlane.Poles) {
            poles.push_back(origin + q.X * x + q.Y * y);
        }
        const auto placed = Stereon::MakeBSplineCurve(2, onPlane.Knots, poles, onPlane.Weights);
        REQUIRE(placed.has_value());
        const auto c = CertifyDeviation(Curve{*placed}, plane, Curve2d{onPlane}, unit, 1e-9);
        REQUIRE(c.has_value());
        CHECK(c->Bound <= 1e-9);
        CHECK(c->Bound >= SampledDeviation(Curve{*placed}, plane, Curve2d{onPlane}, unit));
    }
    // The quarter cylinder of radius 5 and height 6 as a rational surface,
    // quadratic around and linear along: its line v = 1/2 is the arc at
    // height 3, with the same weights.
    std::vector<Point3> poles;
    std::vector<double> weights;
    for (const Point3& p : QuarterCircle(5.0, 0.0).Poles) {
        for (const double z : {0.0, 6.0}) {
            poles.push_back({p.X, p.Y, z});
        }
    }
    for (const double w : {1.0, 1.0, 2.0}) {
        weights.insert(weights.end(), {w, w});
    }
    const auto patch = Stereon::MakeBSplineSurface(2, 1, {0.0, 0.0, 0.0, 1.0, 1.0, 1.0},
                                                   {0.0, 0.0, 1.0, 1.0}, poles, weights);
    REQUIRE(patch.has_value());
    const Curve2d along{Line2d{Point2{0.0, 0.5}, Vec2{1.0, 0.0}}};
    const auto onPatch =
        CertifyDeviation(Curve{QuarterCircle(5.0, 3.0)}, Surface{*patch}, along, unit, 1e-6);
    REQUIRE(onPatch.has_value());
    CHECK(onPatch->Bound <= 1e-6);
}

/// A rational pcurve a known distance off its curve fails the tight target
/// and is bounded at or above that distance at a loose one.
TEST_CASE("a rational pcurve shifted off its arc is refuted, or bounded above the shift",
          "[surface][certify]")
{
    // A rational curve moves with its poles (affine invariance): the pcurve
    // with every pole shifted by (0, 1e-3) is the arc shifted by 1e-3,
    // exactly that far from it on the plane at every parameter.
    const Curve arc{QuarterCircle(5.0, 0.0)};
    const Curve2d shifted{QuarterCircle2d(5.0, Point2{0.0, 1e-3})};
    const Interval unit{0.0, 1.0};
    const auto refuted = CertifyDeviation(arc, xy, shifted, unit, 1e-6);
    REQUIRE_FALSE(refuted.has_value());
    CHECK(refuted.error().GetCode() == ErrorCode::CertificationFailed);
    const auto loose = CertifyDeviation(arc, xy, shifted, unit, 2e-3);
    REQUIRE(loose.has_value());
    CHECK(loose->Bound >= 1e-3);
    CHECK(loose->Bound <= 2e-3);
}

/// Zero, negative and NaN weights on the curve or the pcurve, and a
/// rational spline lacking a derivative curve: NotSupported.
TEST_CASE("a rational B-spline without positive weights is refused", "[surface][certify]")
{
    // A weight of zero or below lets the denominator vanish: no bounded
    // quotient, so the certificate refuses rather than guess. Built as
    // aggregates, since MakeBSplineCurve refuses such weights itself.
    const std::vector<double> knots{0.0, 0.0, 0.0, 1.0, 1.0, 1.0};
    const Curve arc{QuarterCircle(5.0, 0.0)};
    const Interval unit{0.0, 1.0};
    for (const double bad : {0.0, -0.5, std::nan("")}) {
        INFO("weight " << bad);
        const Stereon::BSplineCurve2d pcurve{
            2, knots, {Point2{5.0, 0.0}, Point2{5.0, 5.0}, Point2{0.0, 5.0}}, {1.0, bad, 2.0}};
        CHECK(CertifyDeviation(arc, xy, Curve2d{pcurve}, unit, 1e-3).error().GetCode() ==
              ErrorCode::NotSupported);
        const Stereon::BSplineCurve curve{
            2,
            knots,
            {Point3{5.0, 0.0, 0.0}, Point3{5.0, 5.0, 0.0}, Point3{0.0, 5.0, 0.0}},
            {1.0, bad, 2.0}};
        const Curve2d onPlane{QuarterCircle2d(5.0, Point2{})};
        CHECK(CertifyDeviation(Curve{curve}, xy, onPlane, unit, 1e-3).error().GetCode() ==
              ErrorCode::NotSupported);
    }
    // A rational cubic with a triple interior knot: its second derivative
    // curve cannot be formed, and must not be taken as zero.
    std::vector<Point2> poles;
    for (int k = 0; k <= 6; ++k) {
        poles.emplace_back(k / 6.0, 0.0);
    }
    const auto joined = Stereon::MakeBSplineCurve(3, {0, 0, 0, 0, 0.5, 0.5, 0.5, 1, 1, 1, 1}, poles,
                                                  std::vector<double>{1, 2, 1, 1, 1, 2, 1});
    REQUIRE(joined.has_value());
    const Curve line{Line{Point3{}, Vec3{1.0, 0.0, 0.0}}};
    CHECK(CertifyDeviation(line, xy, Curve2d{*joined}, unit, 1e-3).error().GetCode() ==
          ErrorCode::NotSupported);
}

/// A pole, a knot or a plane's origin that is not finite, on each operand of
/// a pair the certificate accepts: InvalidInput. With a NaN for a pole the
/// homogeneous residual's maximum dropped it and the bound came out as 0.
TEST_CASE("certification refuses geometry that is not finite", "[surface][certify][adr-0006]")
{
    const std::vector<double> knots{0.0, 0.0, 0.0, 1.0, 1.0, 1.0};
    const std::vector<double> edge{0.0, 0.0, 1.0, 1.0};
    const Interval unit{0.0, 1.0};
    const auto code = [&](const Stereon::BSplineCurve& c, const Surface& s,
                          const Stereon::BSplineCurve2d& p) {
        const auto result = CertifyDeviation(Curve{c}, s, Curve2d{p}, unit, 1e-6);
        const auto closed =
            Stereon::Detail::TryClosedFormDeviation(Curve{c}, s, Curve2d{p}, unit, 1e-6);
        return !result && !closed && result.error().GetCode() == ErrorCode::InvalidInput;
    };
    for (const std::vector<double>& weights :
         {std::vector<double>{}, std::vector<double>{1.0, 2.0, 1.0}}) {
        const Stereon::BSplineCurve curve{
            2, knots, {{0.0, 0.0, 0.0}, {0.5, 0.5, 0.0}, {1.0, 0.0, 0.0}}, weights};
        const Stereon::BSplineCurve2d pcurve{
            2, knots, {{0.0, 0.0}, {0.5, 0.5}, {1.0, 0.0}}, weights};
        const Stereon::BSplineSurface patch{
            1, 1, edge, edge, {{0.0, 0.0, 0.0}, {0.0, 1.0, 0.0}, {1.0, 0.0, 0.0}, {1.0, 1.0, 0.0}},
            {}};
        REQUIRE(CertifyDeviation(Curve{curve}, xy, Curve2d{pcurve}, unit, 1e-6));
        REQUIRE(CertifyDeviation(Curve{curve}, Surface{patch}, Curve2d{pcurve}, unit, 1e-6));
        for (const double bad : {std::nan(""), std::numeric_limits<double>::infinity()}) {
            auto brokenCurve = curve;
            brokenCurve.Poles = std::vector<Point3>(3, Point3{bad, bad, bad});
            CHECK(code(brokenCurve, xy, pcurve));
            brokenCurve = curve;
            brokenCurve.Poles[1].Z = bad;
            CHECK(code(brokenCurve, Surface{patch}, pcurve));
            auto brokenPcurve = pcurve;
            brokenPcurve.Poles[1].X = bad;
            CHECK(code(curve, xy, brokenPcurve));
            auto brokenPatch = patch;
            brokenPatch.Poles[3].Z = bad;
            CHECK(code(curve, Surface{brokenPatch}, pcurve));
            CHECK(code(curve, Surface{Plane{{0.0, 0.0, bad}, {1.0, 0.0, 0.0}, {0.0, 1.0, 0.0}}},
                       pcurve));
        }
    }
}

namespace {

/// A biquadratic bump over the unit square with an interior knot in u, so
/// that a pcurve crosses a knot line; rational when asked.
Stereon::BSplineSurface Bump(const bool rational)
{
    std::vector<Stereon::Point3> poles;
    std::vector<double> weights;
    for (int i = 0; i < 4; ++i) {
        for (int j = 0; j < 3; ++j) {
            poles.push_back({i / 3.0, j / 2.0, (i == 1 || i == 2) && j == 1 ? 1.0 : 0.0});
            weights.push_back(j == 1 ? 2.0 : 1.0);
        }
    }
    const std::vector<double> knotsU{0.0, 0.0, 0.0, 0.5, 1.0, 1.0, 1.0};
    const std::vector<double> knotsV{0.0, 0.0, 0.0, 1.0, 1.0, 1.0};
    const auto made = Stereon::MakeBSplineSurface(2, 2, knotsU, knotsV, poles,
                                                  rational ? weights : std::vector<double>{});
    REQUIRE(made.has_value());
    return *made;
}

/// The polyline of `count` chords of the surface along v = 1/2, and its
/// parameters, on a shared parameter u.
std::pair<Stereon::BSplineCurve, Stereon::BSplineCurve2d>
ChordsAlong(const Stereon::Surface& surface, const int count, const double offset)
{
    std::vector<Stereon::Point3> points;
    std::vector<Stereon::Point2> parameters;
    std::vector<double> knots{0.0};
    for (int k = 0; k <= count; ++k) {
        const double u = static_cast<double>(k) / count;
        const Stereon::Point3 p = Eval(surface, Stereon::Point2{u, 0.5});
        points.push_back({p.X, p.Y, p.Z + offset});
        parameters.push_back({u, 0.5});
        knots.push_back(u);
    }
    knots.push_back(1.0);
    const auto curve = Stereon::MakeBSplineCurve(1, knots, points);
    const auto pcurve = Stereon::MakeBSplineCurve(1, knots, parameters);
    REQUIRE(curve.has_value());
    REQUIRE(pcurve.has_value());
    return {*curve, *pcurve};
}

} // namespace

TEST_CASE("chords of a B-spline surface certify across a knot line", "[surface][certify]")
{
    for (const bool rational : {false, true}) {
        const Stereon::Surface surface{Bump(rational)};
        const auto [curve, pcurve] = ChordsAlong(surface, 1024, 0.0);
        const auto c =
            CertifyDeviation(Curve{curve}, surface, Curve2d{pcurve}, Interval{0.0, 1.0}, 1e-5);
        REQUIRE(c.has_value());
        REQUIRE(c->Bound <= 1e-5);
    }
}

/// The degree-d Bernstein net (i, j, 0) reproduces (d u, d v, 0).
/// Opposite displacements of two rows preserve the endpoints and midpoint
/// on the line. The span enclosure must detect the deviation between them.
TEST_CASE("a maximum-degree patch needs its slope over the whole span",
          "[surface][certify][regression]")
{
    constexpr int d = Stereon::BSplineMaxDegree;
    std::vector<double> knots(d + 1, 0.0);
    knots.insert(knots.end(), d + 1, 1.0);
    const Curve line{Line{Point3{0.0, 0.5 * d, 0.0}, Vec3{1.0, 0.0, 0.0}}};
    const Curve2d path{Line2d{Point2{0.0, 0.5}, Vec2{1.0 / d, 0.0}}};
    for (const bool bent : {false, true}) {
        CAPTURE(bent);
        std::vector<Point3> poles;
        for (int i = 0; i <= d; ++i) {
            const double z = i == 1 ? 1.0 : (i == d - 1 ? -1.0 : 0.0);
            for (int j = 0; j <= d; ++j) {
                poles.push_back({static_cast<double>(i), static_cast<double>(j), bent ? z : 0.0});
            }
        }
        const auto patch = Stereon::MakeBSplineSurface(d, d, knots, knots, poles);
        REQUIRE(patch.has_value());
        const auto c = CertifyDeviation(line, Surface{*patch}, path, Interval{0.0, d}, 1e-6);
        if (bent) {
            REQUIRE_FALSE(c.has_value());
            CHECK(c.error().GetCode() == ErrorCode::CertificationFailed);
        } else {
            REQUIRE(c.has_value());
            CHECK(c->Bound <= 1e-6);
        }
    }
}

TEST_CASE("a certificate on a B-spline surface refuses a curve off it", "[surface][certify]")
{
    for (const bool rational : {false, true}) {
        const Stereon::Surface surface{Bump(rational)};
        const auto [curve, pcurve] = ChordsAlong(surface, 256, 1e-3);
        const auto c =
            CertifyDeviation(Curve{curve}, surface, Curve2d{pcurve}, Interval{0.0, 1.0}, 1e-5);
        REQUIRE_FALSE(c.has_value());
        REQUIRE(c.error().GetCode() == ErrorCode::CertificationFailed);
    }
}

TEST_CASE("repeated knots do not turn unavailable derivatives into zero",
          "[surface][certify][regression]")
{
    const std::vector<double> ku{0, 0, 0, .5, .5, 1, 1, 1};
    const std::vector<double> kv{0, 0, 1, 1};
    const std::vector<double> z{0, 0, .25, .5, 1};
    std::vector<Point3> poles;
    for (std::size_t i = 0; i < z.size(); ++i) {
        poles.push_back({static_cast<double>(i) * .25, 0, z[i]});
        poles.push_back({static_cast<double>(i) * .25, 1, z[i]});
    }
    const auto surface = Stereon::MakeBSplineSurface(2, 1, ku, kv, poles);
    REQUIRE(surface.has_value());
    const auto curve = Stereon::MakeBSplineCurve(
        1, {0, 0, 1, 1}, std::vector<Point3>{{.125, .5, 0}, {.375, .5, .125}});
    const auto pc =
        Stereon::MakeBSplineCurve(1, {0, 0, 1, 1}, std::vector<Point2>{{.125, .5}, {.375, .5}});
    REQUIRE(curve.has_value());
    REQUIRE(pc.has_value());
    const auto certificate =
        CertifyDeviation(Curve{*curve}, Surface{*surface}, Curve2d{*pc}, Interval{0, 1}, 1e-6);
    REQUIRE_FALSE(certificate.has_value());
}

/// Two halves of (2x - 1)^2, joined with a corner at t = 1/2: value and slope
/// vanish at each half's middle, and the deviation from the x axis is exactly
/// 1 at the ends. From the second order on, the derivative curves have a
/// basis function of empty support; they were dropped and read as zero, and
/// the spline was certified on the axis with a bound near 4e-14.
TEST_CASE("a corner in a polynomial spline does not hide its deviation",
          "[surface][certify][regression]")
{
    const Interval unit{0.0, 1.0};
    for (int degree = 2; degree <= 5; ++degree) {
        CAPTURE(degree);
        const auto p = static_cast<std::size_t>(degree);
        std::vector<double> knots(p + 1, 0.0);
        knots.insert(knots.end(), p, 0.5);
        knots.insert(knots.end(), p + 1, 1.0);
        Stereon::BSplineCurve bumped{degree, knots, {}, {}};
        Stereon::BSplineCurve flat = bumped;
        Stereon::BSplineCurve2d bumpedPcurve{degree, knots, {}, {}};
        Stereon::BSplineCurve2d flatPcurve = bumpedPcurve;
        for (int i = 0; i <= 2 * degree; ++i) {
            const int k = i <= degree ? i : i - degree;
            const double x = i / (2.0 * degree);
            // The Bernstein ordinates of 4 x^2 - 4 x + 1 at this degree.
            const double y = 4.0 * k * (k - 1) / (degree * (degree - 1.0)) - 4.0 * k / degree + 1.0;
            bumped.Poles.push_back({x, y, 0.0});
            flat.Poles.push_back({x, 0.0, 0.0});
            bumpedPcurve.Poles.push_back({x, y});
            flatPcurve.Poles.push_back({x, 0.0});
        }
        for (const double target : {1e-6, 0.5, 0.99}) {
            CHECK_FALSE(CertifyDeviation(Curve{bumped}, xy, Curve2d{flatPcurve}, unit, target));
            CHECK_FALSE(CertifyDeviation(Curve{flat}, xy, Curve2d{bumpedPcurve}, unit, target));
        }
        // The corner itself is no obstacle: the same spline on its own image,
        // and the deviation with a little room.
        CHECK(CertifyDeviation(Curve{bumped}, xy, Curve2d{bumpedPcurve}, unit, 1e-9));
        const auto above = CertifyDeviation(Curve{bumped}, xy, Curve2d{flatPcurve}, unit, 1.5);
        REQUIRE(above);
        CHECK(above->Bound >= 1.0);
    }
}

/// A pcurve that runs beyond a B-spline patch has no image there. With the
/// patch flat, or the curve resting on its edge, a bound was certified all
/// the same.
TEST_CASE("a pcurve that leaves a B-spline patch is refused", "[surface][certify][regression]")
{
    const std::vector<double> edge{0.0, 0.0, 1.0, 1.0};
    const Interval unit{0.0, 1.0};
    const Surface flat{Stereon::BSplineSurface{
        1,
        1,
        edge,
        edge,
        {{0.0, 0.0, 0.0}, {0.0, 1.0, 0.0}, {1.0, 0.0, 0.0}, {1.0, 1.0, 0.0}},
        {}}};
    const auto along = [&](const double from, const double to, const double v) {
        return CertifyDeviation(Curve{Line{Point3{from, v, 0.0}, Vec3{to - from, 0.0, 0.0}}}, flat,
                                Curve2d{Line2d{Point2{from, v}, Vec2{to - from, 0.0}}}, unit, 1e-6);
    };
    const auto refused = [](const auto& result) {
        return !result && result.error().GetCode() == ErrorCode::InvalidInput;
    };
    // Up to the border, and along it, where rounding leaves the domain.
    CHECK(along(0.0, 1.0, 0.5));
    CHECK(along(0.0, 1.0, 1.0));
    CHECK(along(1.0, 0.0, 0.0));
    for (const double beyond : {1e-9, 0.1, 0.99}) {
        CAPTURE(beyond);
        CHECK(refused(along(0.0, 1.0 + beyond, 0.5)));
        CHECK(refused(along(-beyond, 1.0, 0.5)));
        CHECK(refused(along(0.0, 1.0, 1.0 + beyond)));
    }
    // Out and back in between the ends: a parabola over the border.
    const Stereon::BSplineCurve2d arch{
        2, {0.0, 0.0, 0.0, 1.0, 1.0, 1.0}, {{0.2, 0.5}, {0.5, 1.6}, {0.8, 0.5}}, {}};
    const Stereon::BSplineCurve over{
        2, arch.Knots, {{0.2, 0.5, 0.0}, {0.5, 1.6, 0.0}, {0.8, 0.5, 0.0}}, {}};
    CHECK(refused(CertifyDeviation(Curve{over}, flat, Curve2d{arch}, unit, 1e-6)));
    // The edge x = 1 of z = x^2, the pcurve running on past it.
    const Surface curved{Stereon::BSplineSurface{2,
                                                 1,
                                                 {0.0, 0.0, 0.0, 1.0, 1.0, 1.0},
                                                 edge,
                                                 {{0.0, 0.0, 0.0},
                                                  {0.0, 1.0, 0.0},
                                                  {0.5, 0.0, 0.0},
                                                  {0.5, 1.0, 0.0},
                                                  {1.0, 0.0, 1.0},
                                                  {1.0, 1.0, 1.0}},
                                                 {}}};
    CHECK(refused(CertifyDeviation(Curve{Line{Point3{1.0, 0.0, 1.0}, Vec3{0.0, 1.0, 0.0}}}, curved,
                                   Curve2d{Line2d{Point2{1.0, 0.0}, Vec2{1.0, 1.0}}}, unit, 0.1)));
}

namespace {

/// A surface whose x (alongU) or y (across) is exactly linear in one
/// parameter over knots a short span `h` apart, so that the partial along
/// it is one number, `slope`, at every parameter: the oracle is exact.
struct SteepPatch {
    Stereon::Surface Patch;
    bool AlongU;
    double Slope;
    int PartialDegrees; // the sum of the partial spline's two degrees
    double EndU;
    double EndV;
};

/// The poles are in proportion to the Greville abscissae, small dyadic
/// numbers for these knots, so every pole difference and knot difference is
/// exact in doubles: 3 u / h on one span, u / h with a knot at h.
[[nodiscard]] SteepPatch Steep(const bool interiorKnot, const bool alongU, const double h)
{
    const std::vector<double> shortKnots =
        interiorKnot ? std::vector<double>{0, 0, 0, h, 2 * h, 2 * h, 2 * h}
                     : std::vector<double>{0, 0, 0, 0, h, h, h, h};
    const std::vector<double> steps =
        interiorKnot ? std::vector<double>{0, 0.5, 1.5, 2} : std::vector<double>{0, 1, 2, 3};
    const std::vector<double> unitKnots{0, 0, 0, 0, 1, 1, 1, 1};
    const int shortDegree = interiorKnot ? 2 : 3;
    std::vector<Point3> poles;
    for (std::size_t i = 0; i < 4; ++i) {
        for (std::size_t j = 0; j < 4; ++j) {
            poles.push_back(alongU ? Point3{steps[i], static_cast<double>(j), 0.0}
                                   : Point3{static_cast<double>(i), steps[j], 0.0});
        }
    }
    auto surface = alongU
                       ? Stereon::MakeBSplineSurface(shortDegree, 3, shortKnots, unitKnots, poles)
                       : Stereon::MakeBSplineSurface(3, shortDegree, unitKnots, shortKnots, poles);
    REQUIRE(surface.has_value());
    const double end = shortKnots.back();
    return {Stereon::Surface{*surface},
            alongU,
            (interiorKnot ? 1.0 : 3.0) / h,
            shortDegree - 1 + 3,
            alongU ? end : 1.0,
            alongU ? 1.0 : end};
}

} // namespace

// The margin of a partial derivative's enclosure was sized by the largest
// pole of the surface, not of the partial. Over a knot span h the partial's
// poles are about 1 / h times the surface's, so on a short span the margin
// was a small fraction of the rounding it is there to cover, and the
// enclosure held the exact value only by the outward steps of the interval
// sum, which no bound relates to the basis functions' rounding.
//
// The property is the one the margin is defined by: Detail::PoleBoxMargin
// bounds "how far Eval's rounding can move a computed point", relative to
// the largest pole coordinate of the spline evaluated, and SplineEnclosure
// keeps that magnitude per derivative curve. CertifyDeviation cannot show
// it: its bound meets this enclosure with the hull of the poles and adds
// the roundings of everything after, so the test reads the enclosure itself
// through Detail::HomogeneousJetAt.
//
// A2.2 reaches a basis function of degree p through p recurrence steps of
// at most six rounded operations each, all on non-negative numbers, so its
// relative error is within 6 p units of 2^-53 to first order, and that of a
// product of two within 6 (p + q). The partial here is `slope` exactly, and
// its poles all equal it, so its computed sum can be that far from it,
// relatively: the enclosure has to reach that far both ways.
TEST_CASE("a partial's enclosure covers the worst rounding of its own poles",
          "[surface][certify][regression]")
{
    // The span the defect was found on, 2^-20, among shorter and longer ones.
    for (const double h : {0x1p-1, 0x1p-10, 0x1p-20, 0x1p-30, 0x1p-44}) {
        for (const bool interiorKnot : {false, true}) {
            for (const bool alongU : {true, false}) {
                const SteepPatch patch = Steep(interiorKnot, alongU, h);
                const double reach = 6.0 * patch.PartialDegrees * 0x1p-53 * patch.Slope;
                CAPTURE(h, interiorKnot, alongU, patch.Slope, reach);
                for (int a = 1; a < 8; ++a) {
                    for (int b = 1; b < 8; ++b) {
                        const double u = patch.EndU * a / 8.0;
                        const double v = patch.EndV * b / 8.0;
                        const auto jet = Stereon::Detail::HomogeneousJetAt(patch.Patch, u, v);
                        REQUIRE(jet.has_value());
                        const Interval partial = alongU ? jet->AlongU[0] : jet->AlongV[1];
                        CAPTURE(u, v, partial.GetLower() - patch.Slope,
                                partial.GetUpper() - patch.Slope);
                        // Sound: the exact value is inside.
                        REQUIRE(Contains(partial, patch.Slope));
                        // Proved so: with room for the worst rounding.
                        REQUIRE(partial.GetLower() <= patch.Slope - reach);
                        REQUIRE(partial.GetUpper() >= patch.Slope + reach);
                        // And still a rounding margin, not a loose box.
                        REQUIRE(Width(partial) <= 0x1p-40 * patch.Slope);
                    }
                }
            }
        }
    }
}

TEST_CASE("a steep patch's own value is enclosed within its poles' margin", "[surface][certify]")
{
    // x = 3 u / h exactly, a dyadic number at these parameters: the value's
    // enclosure holds it, within the margin of the surface's own poles.
    const double h = 0x1p-20;
    const SteepPatch patch = Steep(false, true, h);
    for (int a = 0; a <= 8; ++a) {
        const double u = h * a / 8.0;
        const auto jet = Stereon::Detail::HomogeneousJetAt(patch.Patch, u, 0.5);
        REQUIRE(jet.has_value());
        const double x = 3.0 * a / 8.0;
        REQUIRE(Contains(jet->Value[0], x));
        REQUIRE(Contains(jet->Value[3], 1.0));
        REQUIRE(Width(jet->Value[0]) <= 0x1p-40);
    }
}

// --- An exact oracle for the homogeneous jet --------------------------------
//
// The splines below have integer poles and weights, and knots 0, 1 and 2
// only, so every knot difference is 1 or 2 and every basis function at a
// parameter that is a multiple of 1/4 is a dyadic number of a few bits:
// Cox-de Boor's recurrence and the sums over the poles are then exact in
// doubles (at most 8 fractional bits a direction at degree 4, on poles
// below 2^18). Scaling the knots by a power of two scales the partials by
// its inverse, exactly, so the same oracle answers for knot spans of any
// size.

namespace {

using Pole4 = std::array<double, 4>;

/// A tensor-product spline of homogeneous poles (w x, w y, w z, w) on
/// normalised knots.
struct Net {
    int DegreeU = 0;
    int DegreeV = 0;
    std::vector<double> KnotsU;
    std::vector<double> KnotsV;
    std::size_t CountU = 0;
    std::size_t CountV = 0;
    std::vector<Pole4> Poles;
};

/// Clamped knots of the degree on [0, 1], or on [0, 2] with a knot at 1 of
/// the given multiplicity.
[[nodiscard]] std::vector<double> NormalisedKnots(const int degree, const int interior)
{
    std::vector<double> knots(static_cast<std::size_t>(degree + 1), 0.0);
    knots.insert(knots.end(), static_cast<std::size_t>(interior), 1.0);
    knots.insert(knots.end(), static_cast<std::size_t>(degree + 1), interior == 0 ? 1.0 : 2.0);
    return knots;
}

/// The span FindSpan takes: knots[span] <= s < knots[span + 1], the last
/// one that is not empty at the end of the domain.
[[nodiscard]] std::size_t OracleSpan(const std::vector<double>& knots, const std::size_t count,
                                     const double s)
{
    std::size_t span = count - 1;
    while (knots[span] > s || knots[span] == knots[span + 1]) {
        --span;
    }
    return span;
}

/// N_{i,d}(s) on the span, by Cox-de Boor's recurrence from the definition;
/// a term over an empty support is zero.
[[nodiscard]] double OracleBasis(const std::vector<double>& k, const std::size_t i, const int d,
                                 const std::size_t span, const double s)
{
    if (d == 0) {
        return i == span ? 1.0 : 0.0;
    }
    const auto step = static_cast<std::size_t>(d);
    double value = 0.0;
    if (k[i + step] > k[i]) {
        value += (s - k[i]) / (k[i + step] - k[i]) * OracleBasis(k, i, d - 1, span, s);
    }
    if (k[i + step + 1] > k[i + 1]) {
        value += (k[i + step + 1] - s) / (k[i + step + 1] - k[i + 1]) *
                 OracleBasis(k, i + 1, d - 1, span, s);
    }
    return value;
}

/// The partial along one direction (The NURBS Book, eq. 3.8, along each
/// line of poles).
[[nodiscard]] Net PartialAlong(const Net& s, const bool alongU)
{
    const auto d = static_cast<std::size_t>(alongU ? s.DegreeU : s.DegreeV);
    const std::vector<double>& knots = alongU ? s.KnotsU : s.KnotsV;
    Net t = s;
    (alongU ? t.DegreeU : t.DegreeV) -= 1;
    (alongU ? t.CountU : t.CountV) -= 1;
    (alongU ? t.KnotsU : t.KnotsV).assign(knots.begin() + 1, knots.end() - 1);
    t.Poles.clear();
    for (std::size_t i = 0; i < t.CountU; ++i) {
        for (std::size_t j = 0; j < t.CountV; ++j) {
            const std::size_t k = alongU ? i : j;
            const double scale = static_cast<double>(d) / (knots[k + d + 1] - knots[k + 1]);
            const Pole4& low = s.Poles[i * s.CountV + j];
            const Pole4& high = s.Poles[(alongU ? i + 1 : i) * s.CountV + (alongU ? j : j + 1)];
            Pole4 pole{};
            for (std::size_t c = 0; c < pole.size(); ++c) {
                pole[c] = (high[c] - low[c]) * scale;
            }
            t.Poles.push_back(pole);
        }
    }
    return t;
}

/// What a spline is at one parameter, per homogeneous component: its value,
/// the sum of the magnitudes of the terms that make it (the most a relative
/// error of the basis functions can weigh on), and the largest magnitude
/// among the poles that take part.
struct ExactSum {
    Pole4 Value{};
    Pole4 Mass{};
    Pole4 Largest{};
};

[[nodiscard]] ExactSum SumAt(const Net& s, const double u, const double v)
{
    const std::size_t spanU = OracleSpan(s.KnotsU, s.CountU, u);
    const std::size_t spanV = OracleSpan(s.KnotsV, s.CountV, v);
    const auto p = static_cast<std::size_t>(s.DegreeU);
    const auto q = static_cast<std::size_t>(s.DegreeV);
    ExactSum sum;
    for (std::size_t i = spanU - p; i <= spanU; ++i) {
        for (std::size_t j = spanV - q; j <= spanV; ++j) {
            const double basis = OracleBasis(s.KnotsU, i, s.DegreeU, spanU, u) *
                                 OracleBasis(s.KnotsV, j, s.DegreeV, spanV, v);
            const Pole4& pole = s.Poles[i * s.CountV + j];
            for (std::size_t c = 0; c < pole.size(); ++c) {
                sum.Value[c] += basis * pole[c];
                sum.Mass[c] += basis * std::abs(pole[c]);
                sum.Largest[c] = std::max(sum.Largest[c], std::abs(pole[c]));
            }
        }
    }
    return sum;
}

/// A surface on the normalised knots scaled by spanU and spanV, powers of
/// two, with the oracle's net of its homogeneous poles.
struct OraclePatch {
    Stereon::Surface Patch;
    Net Homogeneous;
    double SpanU;
    double SpanV;
};

/// Integer poles from a fixed sequence: x and y of either sign below 2^8, z
/// about 2^12 so that one component's poles dwarf the others', and, when
/// rational, weights from 1 to 4.
[[nodiscard]] OraclePatch MakeOraclePatch(const int degreeU, const int degreeV, const int interiorU,
                                          const int interiorV, const bool rational,
                                          const double spanU, const double spanV)
{
    Net net{degreeU,
            degreeV,
            NormalisedKnots(degreeU, interiorU),
            NormalisedKnots(degreeV, interiorV),
            0,
            0,
            {}};
    net.CountU = net.KnotsU.size() - static_cast<std::size_t>(degreeU) - 1;
    net.CountV = net.KnotsV.size() - static_cast<std::size_t>(degreeV) - 1;
    std::uint32_t state = 0x9E3779B9U + static_cast<std::uint32_t>(degreeU * 64 + degreeV * 16 +
                                                                   interiorU * 4 + interiorV);
    const auto next = [&state](const std::uint32_t below) {
        state = state * 1664525U + 1013904223U;
        return static_cast<double>((state >> 8U) % below);
    };
    std::vector<Point3> poles;
    std::vector<double> weights;
    for (std::size_t i = 0; i < net.CountU * net.CountV; ++i) {
        const Point3 pole{next(513) - 256.0, next(513) - 256.0, 4096.0 + next(65)};
        const double w = rational ? 1.0 + next(4) : 1.0;
        poles.push_back(pole);
        if (rational) {
            weights.push_back(w);
        }
        net.Poles.push_back({w * pole.X, w * pole.Y, w * pole.Z, w});
    }
    std::vector<double> knotsU = net.KnotsU;
    std::vector<double> knotsV = net.KnotsV;
    for (double& k : knotsU) {
        k *= spanU;
    }
    for (double& k : knotsV) {
        k *= spanV;
    }
    auto surface =
        Stereon::MakeBSplineSurface(degreeU, degreeV, std::move(knotsU), std::move(knotsV),
                                    std::move(poles), std::move(weights));
    REQUIRE(surface.has_value());
    return {Stereon::Surface{*surface}, std::move(net), spanU, spanV};
}

/// What a sweep found: how many enclosed components it compared, how many
/// did not cover the exact value with the rounding the basis functions may
/// have, how many were wider than a rounding margin, and the first of each.
struct Tally {
    int Compared = 0;
    int Uncovered = 0;
    int Wide = 0;
    std::string FirstUncovered;
    std::string FirstWide;
};

/// Compare the components of one enclosed spline with the oracle's. `scale`
/// takes the oracle's normalised parameters to the surface's: 1 for the
/// value, the inverse of the knot span for a partial.
void Compare(Tally& tally, const std::array<Interval, 4>& enclosed, const Net& net, const double s,
             const double t, const double scale, const std::string& where)
{
    const ExactSum exact = SumAt(net, s, t);
    // Six rounded operations a recurrence step, a step a degree, in each
    // direction: the relative error of a product of two basis functions.
    const double rounding = 6.0 * (net.DegreeU + net.DegreeV) * 0x1p-53;
    // Narrow on the spline's largest pole of any component, which is all a
    // margin has to be. Poles that are exactly zero are enclosed within a
    // subnormal.
    const double widest = 0x1p-40 * *std::ranges::max_element(exact.Largest) * scale + 0x1p-900;
    for (std::size_t c = 0; c < enclosed.size(); ++c) {
        const double value = exact.Value[c] * scale;
        const double reach = rounding * exact.Mass[c] * scale;
        const auto describe = [&] {
            return where + ", component " + std::to_string(c) + ": [" +
                   std::to_string((enclosed[c].GetLower() - value) / 0x1p-53) + ", " +
                   std::to_string((enclosed[c].GetUpper() - value) / 0x1p-53) +
                   "] units of 2^-53 about the exact value, to reach " +
                   std::to_string(reach / 0x1p-53) + " and stay within " +
                   std::to_string(widest / 0x1p-53);
        };
        ++tally.Compared;
        if (!(enclosed[c].GetLower() <= value - reach && enclosed[c].GetUpper() >= value + reach)) {
            if (tally.Uncovered++ == 0) {
                tally.FirstUncovered = describe();
            }
        }
        if (!(Width(enclosed[c]) <= widest)) {
            if (tally.Wide++ == 0) {
                tally.FirstWide = describe();
            }
        }
    }
}

} // namespace

// The whole of what the mean-value forms start from: the value and both
// first partials, all four homogeneous components, of polynomial and
// rational surfaces of degrees 1 to 4 each way (so partials of degree 0 to
// 3), Bezier and with a knot of multiplicity 1 or the degree, over knot
// spans from 1 down to 2^-45 in either direction or both, at span ends,
// span interiors and on the knot. Each enclosure has to hold the exact
// value with room either way for the worst rounding of the basis functions
// on the terms that make it, and stay as narrow as a rounding margin on its
// own poles.
//
// The second partials are not here: the certificate never evaluates them at
// a point, only takes the hull of their poles, which are interval
// enclosures and need no margin.
TEST_CASE("a B-spline surface's jet covers its rounding on every span, polynomial or rational",
          "[surface][certify][regression]")
{
    struct Spans {
        double U;
        double V;
    };
    const std::array<Spans, 6> spans{{{1.0, 1.0},
                                      {0x1p-12, 1.0},
                                      {1.0, 0x1p-30},
                                      {0x1p-30, 0x1p-12},
                                      {0x1p-45, 0x1p-45},
                                      {0x1p+10, 0x1p-20}}};
    Tally tally;
    for (int degreeU = 1; degreeU <= 4; ++degreeU) {
        for (int degreeV = 1; degreeV <= 4; ++degreeV) {
            for (const int interiorU : {0, 1, degreeU}) {
                for (const int interiorV : {0, 1, degreeV}) {
                    for (const bool rational : {false, true}) {
                        for (const Spans& span : spans) {
                            const OraclePatch patch = MakeOraclePatch(
                                degreeU, degreeV, interiorU, interiorV, rational, span.U, span.V);
                            const Net alongU = PartialAlong(patch.Homogeneous, true);
                            const Net alongV = PartialAlong(patch.Homogeneous, false);
                            const double endU = interiorU == 0 ? 1.0 : 2.0;
                            const double endV = interiorV == 0 ? 1.0 : 2.0;
                            const std::string which =
                                "degrees " + std::to_string(degreeU) + " by " +
                                std::to_string(degreeV) + ", interior knots " +
                                std::to_string(interiorU) + " and " + std::to_string(interiorV) +
                                (rational ? ", rational" : ", polynomial") + ", spans 2^" +
                                std::to_string(std::ilogb(span.U)) + " by 2^" +
                                std::to_string(std::ilogb(span.V));
                            for (int a = 0; a <= 4; ++a) {
                                for (int b = 0; b <= 4; ++b) {
                                    const double s = endU * a / 4.0;
                                    const double t = endV * b / 4.0;
                                    const auto jet = Stereon::Detail::HomogeneousJetAt(
                                        patch.Patch, s * span.U, t * span.V);
                                    if (!jet.has_value()) {
                                        FAIL(which << ": no jet");
                                    }
                                    const std::string at = which + ", at (" + std::to_string(s) +
                                                           ", " + std::to_string(t) + ")";
                                    Compare(tally, jet->Value, patch.Homogeneous, s, t, 1.0,
                                            at + ", the value");
                                    Compare(tally, jet->AlongU, alongU, s, t, 1.0 / span.U,
                                            at + ", the partial along u");
                                    Compare(tally, jet->AlongV, alongV, s, t, 1.0 / span.V,
                                            at + ", the partial along v");
                                }
                            }
                        }
                    }
                }
            }
        }
    }
    // 4 x 4 degrees, 3 x 3 knot vectors, 2 kinds, 6 spans, 5 x 5 parameters;
    // 3 splines of 4 components each.
    REQUIRE(tally.Compared == 16 * 9 * 2 * 6 * 25 * 12);
    CAPTURE(tally.Uncovered, tally.FirstUncovered, tally.Wide, tally.FirstWide);
    CHECK(tally.Uncovered == 0);
    CHECK(tally.Wide == 0);
}

// Poles of both signs that cancel: x = (2 u / h - 1)^2 over one span has
// the partial 4 (2 u / h - 1) / h, zero at the middle of the span as the
// difference of two poles 4 / h in magnitude. The rounding the enclosure
// has to cover there is that of those poles, not of the value it encloses.
TEST_CASE("a partial that vanishes by cancellation is enclosed to its poles' rounding",
          "[surface][certify][regression]")
{
    for (const double h : {1.0, 0x1p-10, 0x1p-20, 0x1p-40}) {
        const std::vector<double> shortKnots{0, 0, 0, h, h, h};
        const std::vector<double> unitKnots{0, 0, 0, 0, 0, 0, 1, 1, 1, 1, 1, 1};
        std::vector<Point3> poles;
        for (const double x : {1.0, -1.0, 1.0}) {
            for (int j = 0; j <= 5; ++j) {
                poles.push_back(Point3{x, static_cast<double>(j), 0.0});
            }
        }
        const auto surface = Stereon::MakeBSplineSurface(2, 5, shortKnots, unitKnots, poles);
        REQUIRE(surface.has_value());
        const auto jet = Stereon::Detail::HomogeneousJetAt(Stereon::Surface{*surface}, h / 2, 0.5);
        REQUIRE(jet.has_value());
        // The partial is of degree 1 by 5, on the poles -4 / h and 4 / h.
        const double reach = 6.0 * 6.0 * 0x1p-53 * (4.0 / h);
        CAPTURE(h, reach, jet->AlongU[0].GetLower(), jet->AlongU[0].GetUpper());
        REQUIRE(jet->AlongU[0].GetLower() <= -reach);
        REQUIRE(jet->AlongU[0].GetUpper() >= reach);
        REQUIRE(Width(jet->AlongU[0]) <= 0x1p-40 * (4.0 / h));
    }
}

/// Positive unequal weights in both curves: the affine plane image must
/// be certified with a whole-span homogeneous residual, not sampled.
TEST_CASE("rational Bezier curves certify their rational plane pcurves",
          "[surface][certify][rational]")
{
    const std::vector<double> knots{0.0, 0.0, 0.0, 1.0, 1.0, 1.0};
    const std::vector<double> weights{1.0, 0.75, 2.0};
    const std::vector<Point3> xyz{{0.0, 0.0, 0.0}, {1.0, 2.0, 0.0}, {2.0, 1.0, 0.0}};
    const std::vector<Point2> uv{{0.0, 0.0}, {1.0, 2.0}, {2.0, 1.0}};
    const auto c = Stereon::MakeBSplineCurve(2, knots, xyz, weights);
    const auto p = Stereon::MakeBSplineCurve(2, knots, uv, weights);
    REQUIRE(c.has_value());
    REQUIRE(p.has_value());
    const Curve curve{*c};
    const Curve2d pcurve{*p};
    const Interval unit{0.0, 1.0};
    const auto cert = CertifyDeviation(curve, xy, pcurve, unit, 1e-8);
    REQUIRE(cert.has_value());
    CHECK(cert->Spans == 1);
    CHECK(cert->Bound <= 1e-8);
    CHECK(cert->Bound + 1e-14 >= SampledDeviation(curve, xy, pcurve, unit));
    auto moved = *p;
    for (auto& pole : moved.Poles) {
        pole.Y += 0.001;
    }
    const Curve2d wrong{moved};
    const auto tight = CertifyDeviation(curve, xy, wrong, unit, 1e-5);
    REQUIRE_FALSE(tight.has_value());
    CHECK(tight.error().GetCode() == ErrorCode::CertificationFailed);
    const auto loose = CertifyDeviation(curve, xy, wrong, unit, 0.002);
    REQUIRE(loose.has_value());
    CHECK(loose->Bound >= SampledDeviation(curve, xy, wrong, unit));
}

/// Original rational tensor patch composed with a polynomial or rational
/// parameter curve. The independent expected curve follows by reducing
/// the linear fractional map 2u/(1+u).
TEST_CASE("rational tensor patch composition certifies both parameter curve types",
          "[surface][certify][rational]")
{
    const std::vector<double> knots{0.0, 0.0, 1.0, 1.0};
    const std::vector<Point3> poles{
        {0.0, 0.0, 0.0}, {0.0, 1.0, 0.0}, {1.0, 0.0, 0.0}, {1.0, 1.0, 0.0}};
    const auto patch = Stereon::MakeBSplineSurface(1, 1, knots, knots, poles, {1.0, 1.0, 2.0, 2.0});
    REQUIRE(patch.has_value());
    const Surface surface{*patch};
    const Interval unit{0.0, 1.0};
    for (const bool rational : {false, true}) {
        const std::vector<Point2> uv{{0.0, 0.5}, {1.0, 0.5}};
        const std::vector<Point3> xyz{{0.0, 0.5, 0.0}, {1.0, 0.5, 0.0}};
        const auto pw = rational ? std::vector<double>{1.0, 2.0} : std::vector<double>{};
        const auto c = Stereon::MakeBSplineCurve(1, knots, xyz, {1.0, rational ? 4.0 : 2.0});
        const auto p = Stereon::MakeBSplineCurve(1, knots, uv, pw);
        REQUIRE(c.has_value());
        REQUIRE(p.has_value());
        const Curve curve{*c};
        const Curve2d pcurve{*p};
        const auto cert = CertifyDeviation(curve, surface, pcurve, unit, 1e-8);
        REQUIRE(cert.has_value());
        CHECK(cert->Spans == 1);
        CHECK(cert->Bound <= 1e-8);
        CHECK(cert->Bound + 1e-14 >= SampledDeviation(curve, surface, pcurve, unit));
    }
}

/// A genuine multi-span NURBS pair exercises the quotient-rule trace,
/// including an interior knot and a subrange with non-knot endpoints.
TEST_CASE("rational multi-span curves certify using homogeneous derivative jets",
          "[surface][certify][rational]")
{
    const std::vector<double> knots{0.0, 0.0, 0.0, 0.5, 1.0, 1.0, 1.0};
    const std::vector<double> weights{1.0, 2.0, 0.75, 1.5};
    const std::vector<Point3> xyz{
        {0.0, 0.0, 0.0}, {1.0, 2.0, 0.0}, {2.0, 1.0, 0.0}, {3.0, 0.0, 0.0}};
    const std::vector<Point2> uv{{0.0, 0.0}, {1.0, 2.0}, {2.0, 1.0}, {3.0, 0.0}};
    const auto c = Stereon::MakeBSplineCurve(2, knots, xyz, weights);
    const auto p = Stereon::MakeBSplineCurve(2, knots, uv, weights);
    REQUIRE(c.has_value());
    REQUIRE(p.has_value());
    const Curve curve{*c};
    const Curve2d pcurve{*p};
    const Interval range{0.125, 0.875};
    const auto cert = CertifyDeviation(curve, xy, pcurve, range, 1e-6);
    REQUIRE(cert.has_value());
    CHECK(cert->Spans >= 2);
    CHECK(cert->Bound <= 1e-6);
    CHECK(cert->Bound + 1e-14 >= SampledDeviation(curve, xy, pcurve, range));
    auto moved = *p;
    moved.Weights[1] *= 2.0;
    const auto wrong = CertifyDeviation(curve, xy, Curve2d{moved}, range, 1e-6);
    REQUIRE_FALSE(wrong.has_value());
    CHECK(wrong.error().GetCode() == ErrorCode::CertificationFailed);
}

namespace {

/// A clamped tensor-product surface over [0, 1]^2 of one degree each way,
/// its inner knots given along u, poles z = height(i, j) over their Greville
/// abscissae, so that x = u and y = v.
Stereon::BSplineSurface GraphOver(const int degree, const std::vector<double>& innerU,
                                  const std::function<double(double, double)>& height,
                                  const std::function<double(double, double)>& weight = {})
{
    const auto clamped = [&](const std::vector<double>& inner) {
        std::vector<double> knots(static_cast<std::size_t>(degree) + 1, 0.0);
        knots.insert(knots.end(), inner.begin(), inner.end());
        knots.insert(knots.end(), static_cast<std::size_t>(degree) + 1, 1.0);
        return knots;
    };
    const auto greville = [&](const std::vector<double>& knots) {
        std::vector<double> at;
        for (std::size_t i = 0; i + static_cast<std::size_t>(degree) + 1 < knots.size(); ++i) {
            double sum = 0.0;
            for (int k = 1; k <= degree; ++k) {
                sum += knots[i + static_cast<std::size_t>(k)];
            }
            at.push_back(sum / degree);
        }
        return at;
    };
    const std::vector<double> knotsU = clamped(innerU);
    const std::vector<double> knotsV = clamped({});
    std::vector<Point3> poles;
    std::vector<double> weights;
    for (const double u : greville(knotsU)) {
        for (const double v : greville(knotsV)) {
            poles.push_back({u, v, height(u, v)});
            if (weight) {
                weights.push_back(weight(u, v));
            }
        }
    }
    const auto made = Stereon::MakeBSplineSurface(degree, degree, knotsU, knotsV, poles, weights);
    REQUIRE(made.has_value());
    return *made;
}

/// A pcurve that bends in the chart, inside it with room to spare.
Curve2d BentPcurve()
{
    const auto made = Stereon::MakeBSplineCurve(
        3, {0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0},
        std::vector<Point2>{{0.1, 0.2}, {0.4, 0.6}, {0.6, 0.3}, {0.9, 0.7}});
    REQUIRE(made.has_value());
    return Curve2d{*made};
}

/// S(p(t)) followed by cubic pieces that match its points and, by central
/// differences, its slopes at equal parameters: C^1, and off it by the
/// fourth power of a piece's width. All of it moved by `shift`.
Curve PiecesAlong(const Surface& s, const Curve2d& p, const int pieces, const Vec3& shift = {})
{
    const auto at = [&](const double t) { return Eval(s, Eval(p, t)) + shift; };
    const double h = 1.0 / pieces;
    const auto third = [&](const double t) {
        constexpr double e = 0x1p-17;
        const double low = std::max(0.0, t - e);
        const double high = std::min(1.0, t + e);
        return (at(high) - at(low)) * (h / (3.0 * (high - low)));
    };
    std::vector<double> knots(4, 0.0);
    std::vector<Point3> poles{at(0.0)};
    for (int k = 0; k < pieces; ++k) {
        const double t0 = k * h;
        const double t1 = (k + 1) * h;
        poles.push_back(at(t0) + third(t0));
        poles.push_back(at(t1) - third(t1));
        if (k + 1 < pieces) {
            knots.insert(knots.end(), 2, t1);
        }
    }
    poles.push_back(at(1.0));
    knots.insert(knots.end(), 4, 1.0);
    const auto made = Stereon::MakeBSplineCurve(3, knots, poles);
    REQUIRE(made.has_value());
    return Curve{*made};
}

/// The largest deviation seen at 1000 equal steps.
double SampledDeviation(const Curve& c, const Surface& s, const Curve2d& p)
{
    double worst = 0.0;
    for (int k = 0; k <= 1000; ++k) {
        const double t = k / 1000.0;
        worst = std::max(worst, Distance(Eval(c, t), Eval(s, Eval(p, t))));
    }
    return worst;
}

/// The heights of the test surfaces: smooth, and curved both ways.
double Wave(const double u, const double v)
{
    return 0.3 * std::sin(3.0 * u) * std::cos(2.0 * v);
}

} // namespace

/// ADR-0066: inside one knot span of the surface the Taylor form applies,
/// so a fitted curve certifies in about one span a piece. The mean-value
/// form alone takes many times as many, and its bound shrinks only with
/// the square of a span.
TEST_CASE("a fitted curve on a B-spline surface certifies in about a span a piece",
          "[surface][certify][taylor]")
{
    const Curve2d p = BentPcurve();
    for (const bool rational : {false, true}) {
        CAPTURE(rational);
        const auto weight = [](const double u, const double v) { return 1.0 + 0.4 * u * v; };
        const Surface s{rational ? GraphOver(3, {}, Wave, weight) : GraphOver(3, {}, Wave)};
        const Curve c = PiecesAlong(s, p, 64);
        const double seen = SampledDeviation(c, s, p);
        const double target = 1e-6;
        REQUIRE(seen < 0.5 * target);
        const auto proved = CertifyDeviation(c, s, p, Interval{0.0, 1.0}, target);
        REQUIRE(proved.has_value());
        CHECK(proved->Bound >= seen);
        CHECK(proved->Bound <= target);
        CHECK(proved->Spans <= 80);
    }
}

/// The bound never falls below a deviation that is there, whatever the
/// degree, and a curve moved by twice the target is refused.
TEST_CASE("certificates on B-spline surfaces of degrees one to five hold their samples",
          "[surface][certify][taylor]")
{
    const Curve2d p = BentPcurve();
    for (int degree = 1; degree <= 5; ++degree) {
        for (const bool rational : {false, true}) {
            CAPTURE(degree, rational);
            const auto weight = [](const double u, const double v) {
                return 1.0 + 0.5 * std::sin(2.0 * u + v);
            };
            const Surface s{rational ? GraphOver(degree, {}, Wave, weight)
                                     : GraphOver(degree, {}, Wave)};
            for (const int pieces : {4, 16, 64}) {
                CAPTURE(pieces);
                const Curve c = PiecesAlong(s, p, pieces);
                const double seen = SampledDeviation(c, s, p);
                const double target = std::max(1.5 * seen, 1e-9);
                const auto proved = CertifyDeviation(c, s, p, Interval{0.0, 1.0}, target);
                REQUIRE(proved.has_value());
                CHECK(proved->Bound >= seen * (1.0 - 1e-6));
                CHECK(proved->Bound <= target);
                const Curve moved = PiecesAlong(s, p, pieces, Vec3{0.0, 0.0, 4.0 * target});
                const auto refused = CertifyDeviation(moved, s, p, Interval{0.0, 1.0}, target);
                REQUIRE_FALSE(refused.has_value());
                CHECK(refused.error().GetCode() == ErrorCode::CertificationFailed);
            }
        }
    }
}

/// z = 0 up to the knot line u = 1/2 and a slope past it. Expanded about a
/// midpoint on the flat side, z would be zero everywhere: a span that
/// reaches the line must not use the Taylor form.
TEST_CASE("a certificate never expands a B-spline surface across its knot line",
          "[surface][certify][taylor]")
{
    const auto kink = [](const double u, double) { return 1e-3 * std::max(0.0, u - 0.5); };
    const Curve flat{Line{Point3{0.0, 0.5, 0.0}, Vec3{1.0, 0.0, 0.0}}};
    const Curve2d along{Line2d{Point2{0.0, 0.5}, Vec2{1.0, 0.0}}};
    for (const int degree : {1, 2, 3}) {
        CAPTURE(degree);
        const std::vector<double> crease(static_cast<std::size_t>(degree), 0.5);
        const Surface s{GraphOver(degree, crease, kink)};
        const auto before = CertifyDeviation(flat, s, along, Interval{0.0, 0.5}, 1e-6);
        REQUIRE(before.has_value());
        // The midpoint of this range is on the flat side and its end past
        // the line by 1e-5 in u, where z is 1e-8.
        const auto past = CertifyDeviation(flat, s, along, Interval{0.0, 0.50001}, 1e-9);
        REQUIRE_FALSE(past.has_value());
        const auto barely = CertifyDeviation(flat, s, along, Interval{0.0, 0.50001}, 2e-8);
        REQUIRE(barely.has_value());
        CHECK(barely->Bound >= 0.99e-8);
        const auto whole = CertifyDeviation(flat, s, along, Interval{0.0, 0.9}, 1e-6);
        REQUIRE_FALSE(whole.has_value());
        CHECK(whole.error().GetCode() == ErrorCode::CertificationFailed);
    }
}
