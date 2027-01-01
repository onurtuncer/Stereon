// SPDX-FileCopyrightText: 2026 Onur Tuncer and Stereon contributors
// SPDX-License-Identifier: MPL-2.0
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

// Derivatives of surface–surface branch points (ADR-0021, section 9; the
// v0.2 gate), with the normal-plane tracking constraint: a sample of a
// branch moves within the plane through it normal to the branch. The
// forward product agrees with the closed form of a plane's circle on a
// sphere; on random planes, spheres and cylinders, exact and traced, its
// Taylor residual against the moved point in the same tracking plane
// decays with the second power of the step, the surfaces' frames turning
// too; the reverse product is its transpose; and a sample without a
// derivative says so: a tangential branch or an overlap is
// Nondifferentiable, an uncertified branch Indeterminate. A plane turning
// about its axes moves the circle it cuts from a sphere as its closed form
// says; a sphere turning about its centre moves no point.

#include "RapidCheck.hpp"

#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <numbers>
#include <span>
#include <string>
#include <tuple>
#include <type_traits>
#include <utility>
#include <vector>

import Stereon.Intersect;

#include "Checks.hpp"

using Catch::Matchers::WithinAbs;
using IntersectTest::ctx;
using Stereon::BranchSample;
using Stereon::Cylinder;
using Stereon::DerivativeStatus;
using Stereon::Ellipsoid;
using Stereon::ErrorCode;
using Stereon::IntersectionBranch;
using Stereon::ParameterId;
using Stereon::ParameterQuantity;
using Stereon::ParameterSet;
using Stereon::Plane;
using Stereon::Point2;
using Stereon::Point3;
using Stereon::SensitivityContext;
using Stereon::Sphere;
using Stereon::Surface;
using Stereon::SurfaceBinding;
using Stereon::SurfaceComponent;
using Stereon::SurfaceSurfaceIntersection;
using Stereon::Vec3;

namespace {

constexpr std::size_t Values = Stereon::BranchPointValues;
constexpr double tau = 2.0 * std::numbers::pi;

Point3& OriginOf(Plane& s)
{
    return s.Origin;
}
Point3& OriginOf(Sphere& s)
{
    return s.Center;
}
Point3& OriginOf(Cylinder& s)
{
    return s.Origin;
}
Point3& OriginOf(Ellipsoid& s)
{
    return s.Center;
}

/// The frame's third axis: a plane's X x Y, any other surface's Axis.
template <typename S>
Vec3 ThirdAxis(const S& s)
{
    if constexpr (std::is_same_v<S, Plane>) {
        return Cross(s.XAxis, s.YAxis);
    } else {
        return Axis(s);
    }
}

/// v turned by the rotation vector w (Rodrigues).
Vec3 Rotated(const Vec3& v, const Vec3& w)
{
    const double angle = Length(w);
    if (angle == 0.0) {
        return v;
    }
    const Vec3 k = w / angle;
    return std::cos(angle) * v + std::sin(angle) * Cross(k, v) +
           ((1.0 - std::cos(angle)) * Dot(k, v)) * k;
}

/// The origin, then the radius where the surface has one, or an
/// ellipsoid's three semi-axes; then the frame's turn about its axes.
template <typename S>
std::vector<SurfaceComponent> ComponentsOf()
{
    std::vector<SurfaceComponent> components{SurfaceComponent::OriginX, SurfaceComponent::OriginY,
                                             SurfaceComponent::OriginZ};
    if constexpr (std::is_same_v<S, Ellipsoid>) {
        components.insert(components.end(),
                          {SurfaceComponent::SemiAxisA, SurfaceComponent::SemiAxisB,
                           SurfaceComponent::SemiAxisC});
    } else if constexpr (!std::is_same_v<S, Plane>) {
        components.push_back(SurfaceComponent::Radius);
    }
    components.insert(components.end(), {SurfaceComponent::RotationX, SurfaceComponent::RotationY,
                                         SurfaceComponent::RotationZ});
    return components;
}

/// The surface moved by d(first + k) along its k-th component.
template <typename S, typename Step>
void MoveSurface(S& surface, const Step& d, const std::size_t first)
{
    OriginOf(surface) = OriginOf(surface) + Vec3{d(first), d(first + 1), d(first + 2)};
    if constexpr (std::is_same_v<S, Ellipsoid>) {
        surface.A += d(first + 3);
        surface.B += d(first + 4);
        surface.C += d(first + 5);
    } else if constexpr (!std::is_same_v<S, Plane>) {
        surface.Radius += d(first + 3);
    }
    // The turn about the origin, along the frame's own axes.
    const std::size_t turn = first + ComponentsOf<S>().size() - 3;
    const Vec3 w =
        d(turn) * surface.XAxis + d(turn + 1) * surface.YAxis + d(turn + 2) * ThirdAxis(surface);
    surface.XAxis = Rotated(surface.XAxis, w);
    surface.YAxis = Rotated(surface.YAxis, w);
}

/// One parameter per component of A, then of B: an Angle for a turn, a
/// Length otherwise.
struct Model {
    SensitivityContext Sensitivity{ParameterSet{}};
    std::vector<SurfaceBinding> BindingsA;
    std::vector<SurfaceBinding> BindingsB;
};

template <typename SA, typename SB>
Model ModelFor(const std::vector<double>& references)
{
    const std::vector<SurfaceComponent> a = ComponentsOf<SA>();
    const std::vector<SurfaceComponent> b = ComponentsOf<SB>();
    ParameterSet set;
    std::vector<ParameterId> ids;
    for (std::size_t k = 0; k < references.size(); ++k) {
        const SurfaceComponent c = k < a.size() ? a[k] : b[k - a.size()];
        const bool turn = c == SurfaceComponent::RotationX || c == SurfaceComponent::RotationY ||
                          c == SurfaceComponent::RotationZ;
        ids.push_back(*set.Add("p" + std::to_string(k),
                               turn ? ParameterQuantity::Angle : ParameterQuantity::Length,
                               references[k]));
    }
    Model model{SensitivityContext(std::move(set)), {}, {}};
    for (std::size_t k = 0; k < a.size(); ++k) {
        model.BindingsA.push_back({ids[k], a[k]});
    }
    for (std::size_t k = 0; k < b.size(); ++k) {
        model.BindingsB.push_back({ids[a.size() + k], b[k]});
    }
    return model;
}

template <typename SA, typename SB>
std::size_t ParameterCount()
{
    return ComponentsOf<SA>().size() + ComponentsOf<SB>().size();
}

SurfaceSurfaceIntersection Meet(const Surface& a, const Surface& b)
{
    auto result = Intersect(a, b, ctx);
    if (!result) {
        RC_FAIL(IntersectTest::ErrorText(result));
    }
    return *std::move(result);
}

/// Samples at the quarter points of every branch's range.
std::vector<BranchSample> SamplesOf(const SurfaceSurfaceIntersection& at)
{
    std::vector<BranchSample> samples;
    for (std::size_t k = 0; k < at.Branches.size(); ++k) {
        const Stereon::Interval range = at.Branches[k].Range;
        for (const double f : {0.2, 0.45, 0.7}) {
            samples.push_back({k, range.GetLower() + f * (range.GetUpper() - range.GetLower())});
        }
    }
    return samples;
}

double Norm(const std::vector<double>& v)
{
    double sum = 0.0;
    for (const double x : v) {
        sum += x * x;
    }
    return std::sqrt(sum);
}

std::pair<std::vector<double>, std::vector<double>> RandomSeed(const std::size_t count)
{
    std::vector<double> references;
    std::vector<double> seed;
    for (std::size_t k = 0; k < count; ++k) {
        references.push_back(*rc::gen::inRange(1, 20) / 10.0);
        seed.push_back(*rc::gen::inRange(-10, 11) / 10.0);
    }
    return {references, seed};
}

Stereon::Box2 Box2Of(const double lo, const double hi)
{
    return Stereon::Box2{Stereon::Interval{lo, hi}, Stereon::Interval{lo, hi}};
}

double Coordinate()
{
    return *rc::gen::inRange(-40, 41) / 8.0;
}

/// A pair of surfaces of the given types and their samples, for a check.
template <typename SA, typename SB>
struct Case {
    SA A;
    SB B;
    SurfaceSurfaceIntersection At;
    std::vector<BranchSample> Samples;
};

template <typename SA, typename SB>
std::vector<double> Jvp(Model& model, const Case<SA, SB>& c, const std::vector<double>& seed)
{
    RC_ASSERT(model.Sensitivity.SetSeed(seed).has_value());
    const auto jvp = Stereon::IntersectJvp(Surface{c.A}, model.BindingsA, Surface{c.B},
                                           model.BindingsB, c.At, c.Samples, model.Sensitivity);
    if (!jvp) {
        RC_FAIL(IntersectTest::ErrorText(jvp));
    }
    RC_ASSERT(jvp->GetStatus() == DerivativeStatus::Valid);
    const auto values = jvp->GetValues();
    return {values->begin(), values->end()};
}

/// The samples' refined points and parameters, laid out as the product's
/// values: x, then u_A, v_A, u_B, v_B.
template <typename SA, typename SB>
std::vector<double> Base(const Case<SA, SB>& c)
{
    std::vector<double> values;
    for (const BranchSample& sample : c.Samples) {
        const auto lin = Stereon::Linearize(Surface{c.A}, Surface{c.B},
                                            c.At.Branches[sample.Branch], sample.Parameter);
        RC_ASSERT(lin.has_value());
        values.insert(values.end(), {lin->Position.X, lin->Position.Y, lin->Position.Z, lin->OnA.X,
                                     lin->OnA.Y, lin->OnB.X, lin->OnB.Y});
    }
    return values;
}

/// The same for the moved surfaces: the point in each sample's tracking
/// plane where they meet, which Newton's method reaches from the sample
/// (Linearize on the moved surfaces, the branch's bound widened to admit
/// the step), held to the moved equations here: on both moved surfaces and
/// in the unmoved tracking plane, to rounding.
template <typename SA, typename SB>
std::vector<double> Moved(const Case<SA, SB>& c, const SA& a, const SB& b)
{
    std::vector<double> values;
    for (const BranchSample& sample : c.Samples) {
        IntersectionBranch branch = c.At.Branches[sample.Branch];
        const Point3 x0 = Eval(branch.Curve3d, sample.Parameter);
        branch.Bound = 1.0;
        const auto lin = Stereon::Linearize(Surface{a}, Surface{b}, branch, sample.Parameter);
        RC_ASSERT(lin.has_value());
        RC_ASSERT(Distance(Eval(a, lin->OnA), Eval(b, lin->OnB)) <= 1e-13);
        RC_ASSERT(std::abs(Dot(lin->Tangent, lin->Position - x0)) <= 1e-13);
        values.insert(values.end(), {lin->Position.X, lin->Position.Y, lin->Position.Z, lin->OnA.X,
                                     lin->OnA.Y, lin->OnB.X, lin->OnB.Y});
    }
    return values;
}

/// The Taylor residual at steps 1e-2 and 1e-3 falls by second order;
/// parameters are compared modulo a turn, which a step never approaches
/// otherwise.
template <typename SA, typename SB>
void RequireTaylor(const Case<SA, SB>& c)
{
    const auto [references, seed] = RandomSeed(ParameterCount<SA, SB>());
    Model model = ModelFor<SA, SB>(references);
    const std::vector<double> jv = Jvp(model, c, seed);
    const std::vector<double> base = Base(c);
    RC_ASSERT(jv.size() == base.size());
    const auto residual = [&](const double h) {
        const auto d = [&](const std::size_t k) { return h * seed[k] * references[k]; };
        SA a = c.A;
        SB b = c.B;
        MoveSurface(a, d, 0);
        MoveSurface(b, d, ComponentsOf<SA>().size());
        const std::vector<double> moved = Moved(c, a, b);
        std::vector<double> r(base.size());
        for (std::size_t i = 0; i < base.size(); ++i) {
            const double difference = moved[i] - base[i];
            r[i] = (i % Values >= 3 ? std::remainder(difference, tau) : difference) - h * jv[i];
        }
        return Norm(r);
    };
    const double coarse = residual(1e-2);
    const double fine = residual(1e-3);
    RC_ASSERT(fine <= coarse / 30.0 + 1e-10 * (1.0 + Norm(base)));
}

/// <J v, w> = <v, J^T w> over every sample.
template <typename SA, typename SB>
void RequireTranspose(const Case<SA, SB>& c)
{
    const auto [references, v] = RandomSeed(ParameterCount<SA, SB>());
    Model model = ModelFor<SA, SB>(references);
    const std::vector<double> jv = Jvp(model, c, v);
    std::vector<double> w;
    for (std::size_t i = 0; i < jv.size(); ++i) {
        w.push_back(*rc::gen::inRange(-10, 11) / 10.0);
    }
    RC_ASSERT(model.Sensitivity.SetAdjoint(w).has_value());
    const auto vjp = Stereon::IntersectVjp(Surface{c.A}, model.BindingsA, Surface{c.B},
                                           model.BindingsB, c.At, c.Samples, model.Sensitivity);
    RC_ASSERT(vjp.has_value());
    RC_ASSERT(vjp->GetStatus() == DerivativeStatus::Valid);
    const auto jtw = *vjp->GetValues();
    double left = 0.0;
    double right = 0.0;
    double scale = 0.0;
    for (std::size_t i = 0; i < jv.size(); ++i) {
        left += jv[i] * w[i];
        scale += std::abs(jv[i] * w[i]);
    }
    for (std::size_t k = 0; k < v.size(); ++k) {
        right += v[k] * jtw[k];
        scale += std::abs(v[k] * jtw[k]);
    }
    RC_ASSERT(std::abs(left - right) <= 1e-12 * (1.0 + scale));
}

/// Every sample well away from a tangency and, for random geometry, from
/// the sphere's poles, where the angle u turns too fast for a fixed step.
template <typename SA, typename SB>
bool WellConditioned(const Case<SA, SB>& c, const double poleReach = 1.2)
{
    for (const BranchSample& sample : c.Samples) {
        const auto lin = Stereon::Linearize(Surface{c.A}, Surface{c.B},
                                            c.At.Branches[sample.Branch], sample.Parameter);
        if (!lin || lin->Status != DerivativeStatus::Valid || lin->Conditioning < 0.25) {
            return false;
        }
        if constexpr (std::is_same_v<SB, Sphere> || std::is_same_v<SB, Ellipsoid>) {
            if (std::abs(lin->OnB.Y) > poleReach) {
                return false;
            }
        }
    }
    return true;
}

/// Up to three samples of each branch away from the sphere's poles: the
/// first of nine points along it whose latitude is within the reach, or
/// none at all when a branch has no such point. An exact circle is cut only
/// at the seam, so a fixed quarter point of its longer piece can sit at the
/// circle's highest latitude; where the samples fall is not this test's
/// subject.
template <typename SA>
std::vector<BranchSample> SamplesAwayFromPoles(const Case<SA, Sphere>& c,
                                               const double poleReach = 1.2)
{
    std::vector<BranchSample> samples;
    for (std::size_t k = 0; k < c.At.Branches.size(); ++k) {
        const Stereon::Interval range = c.At.Branches[k].Range;
        int kept = 0;
        for (int i = 1; i <= 9 && kept < 3; ++i) {
            const double t = range.GetLower() + i / 10.0 * (range.GetUpper() - range.GetLower());
            const auto lin = Stereon::Linearize(Surface{c.A}, Surface{c.B}, c.At.Branches[k], t);
            if (lin && std::abs(lin->OnB.Y) <= poleReach) {
                samples.push_back({k, t});
                ++kept;
            }
        }
        if (kept == 0) {
            return {};
        }
    }
    return samples;
}

/// A random plane cutting a random sphere well inside it: a circle.
Case<Plane, Sphere> RandomPlaneSphere()
{
    const Point3 center{Coordinate(), Coordinate(), Coordinate()};
    const double radius = *rc::gen::inRange(8, 33) / 8.0;
    const Vec3 normal{Coordinate(), Coordinate(), Coordinate()};
    RC_PRE(Length(normal) >= 0.5);
    const double offset = *rc::gen::inRange(-5, 6) / 8.0 * radius;
    const Plane plane =
        IntersectTest::PlaneWithNormal(center + offset * (normal / Length(normal)), normal);
    const Sphere sphere{center, radius, Vec3{1.0, 0.0, 0.0}, Vec3{0.0, 1.0, 0.0}};
    // A circle through a pole of the sphere fails closed (ADR-0009): its
    // pcurve has no chart there. Not this test's subject.
    const Point3 north = center + Vec3{0.0, 0.0, radius};
    const Point3 south = center - Vec3{0.0, 0.0, radius};
    const Vec3 unit = normal / Length(normal);
    RC_PRE(std::abs(Dot(unit, north - plane.Origin)) >= 0.125 * radius &&
           std::abs(Dot(unit, south - plane.Origin)) >= 0.125 * radius);
    Case<Plane, Sphere> c{plane, sphere, Meet(Surface{plane}, Surface{sphere}), {}};
    RC_PRE(!c.At.Branches.empty() && c.At.Overlaps.empty());
    c.Samples = SamplesAwayFromPoles(c);
    RC_PRE(!c.Samples.empty());
    RC_PRE(WellConditioned(c));
    return c;
}

/// A random plane cutting a random ellipsoid in a random frame, well
/// inside it and away from its poles: an exact ellipse, its pcurve on the
/// ellipsoid a certified fit.
Case<Plane, Ellipsoid> RandomPlaneEllipsoid()
{
    const Point3 center{Coordinate(), Coordinate(), Coordinate()};
    const Vec3 axis{Coordinate(), Coordinate(), Coordinate()};
    const Vec3 normal{Coordinate(), Coordinate(), Coordinate()};
    RC_PRE(Length(axis) >= 0.5 && Length(normal) >= 0.5);
    const Cylinder frame = IntersectTest::CylinderAbout(center, axis, 1.0);
    const auto semi = [] { return *rc::gen::inRange(8, 33) / 8.0; };
    const Ellipsoid egg{center, semi(), semi(), semi(), frame.XAxis, frame.YAxis};
    const double reach = std::min({egg.A, egg.B, egg.C});
    const Vec3 unit = normal / Length(normal);
    const Plane plane = IntersectTest::PlaneWithNormal(
        center + (*rc::gen::inRange(-4, 5) / 8.0 * reach) * unit, normal);
    // Away from the poles, where the plane-ellipsoid handler fails closed.
    for (const double side : {1.0, -1.0}) {
        const Point3 pole = center + (side * egg.C) * Axis(egg);
        RC_PRE(std::abs(Dot(unit, pole - plane.Origin)) >= 0.125 * reach);
    }
    Case<Plane, Ellipsoid> c{plane, egg, Meet(Surface{plane}, Surface{egg}), {}};
    RC_PRE(!c.At.Branches.empty() && c.At.Overlaps.empty());
    c.Samples = SamplesOf(c.At);
    RC_PRE(WellConditioned(c));
    return c;
}

/// A random plane across a random cylinder, steep to its axis: an ellipse.
Case<Plane, Cylinder> RandomPlaneCylinder()
{
    const Point3 origin{Coordinate(), Coordinate(), Coordinate()};
    const Vec3 axis{Coordinate(), Coordinate(), Coordinate()};
    const Vec3 normal{Coordinate(), Coordinate(), Coordinate()};
    RC_PRE(Length(axis) >= 0.5 && Length(normal) >= 0.5);
    RC_PRE(std::abs(Dot(axis, normal)) >= 0.5 * Length(axis) * Length(normal));
    const double radius = *rc::gen::inRange(8, 33) / 8.0;
    const Cylinder cylinder = IntersectTest::CylinderAbout(origin, axis, radius);
    const Plane plane = IntersectTest::PlaneWithNormal(
        origin + Vec3{Coordinate(), Coordinate(), Coordinate()}, normal);
    Case<Plane, Cylinder> c{plane, cylinder, Meet(Surface{plane}, Surface{cylinder}), {}};
    RC_PRE(!c.At.Branches.empty() && c.At.Overlaps.empty());
    c.Samples = SamplesOf(c.At);
    RC_PRE(WellConditioned(c));
    return c;
}

/// Cylinders inside a sphere, off its centre: two traced and certified
/// closed curves each. Traced once: a trace per random case would make
/// this test slow, and the products' properties are randomised over the
/// seeds and references instead.
const std::vector<Case<Cylinder, Sphere>>& TracedCases()
{
    static const std::vector<Case<Cylinder, Sphere>> cases = [] {
        std::vector<Case<Cylinder, Sphere>> made;
        const Sphere sphere{Point3{0.5, -1.0, 2.0}, 2.0, Vec3{1.0, 0.0, 0.0}, Vec3{0.0, 1.0, 0.0}};
        for (const auto& [offset, axis, tube] :
             {std::tuple{Vec3{0.5, 0.0, 0.0}, Vec3{0.0, 0.0, 1.0}, 1.0},
              std::tuple{Vec3{0.0, 0.4, 0.3}, Vec3{1.0, 0.5, -0.25}, 0.75}}) {
            const Cylinder cylinder =
                IntersectTest::CylinderAbout(sphere.Center + offset, axis, tube);
            auto at = Stereon::Intersect(Surface{cylinder}, Surface{sphere}, ctx);
            REQUIRE(at.has_value());
            REQUIRE(at->Branches.size() >= 2u);
            for (const IntersectionBranch& branch : at->Branches) {
                REQUIRE(branch.IsCertified());
                REQUIRE(branch.Bound > 0.0);
            }
            Case<Cylinder, Sphere> c{cylinder, sphere, *std::move(at), {}};
            c.Samples = SamplesOf(c.At);
            // Some samples come within 0.3 of a pole: a fixed step 1e-2 stays far
            // from it.
            REQUIRE(WellConditioned(c, 1.4));
            made.push_back(std::move(c));
        }
        return made;
    }();
    return cases;
}

/// One of them, at random.
const Case<Cylinder, Sphere>& RandomTracedCase()
{
    return TracedCases()[static_cast<std::size_t>(*rc::gen::inRange(0, 2))];
}

/// The closed form: the plane z = h cuts the sphere of radius R about the
/// origin in a circle of radius rho = sqrt(R^2 - h^2). Normal to the
/// circle, its point moves radially by rho' = (R R' - h h') / rho and up
/// by h'.
struct CircleCase {
    double Height = 0.6;
    double Radius = 1.5;
    Plane Cut{Point3{0.0, 0.0, 0.6}, Vec3{1.0, 0.0, 0.0}, Vec3{0.0, 1.0, 0.0}};
    Sphere Ball{Point3{}, 1.5, Vec3{1.0, 0.0, 0.0}, Vec3{0.0, 1.0, 0.0}};
};

} // namespace

TEST_CASE("a plane's circle on a sphere moves as its closed form says",
          "[intersect][linearization][branch]")
{
    const CircleCase c;
    const auto at = Stereon::Intersect(Surface{c.Cut}, Surface{c.Ball}, ctx);
    REQUIRE(at.has_value());
    REQUIRE(at->Branches.size() == 1u);
    REQUIRE(at->Branches[0].IsCertified());
    const std::vector<BranchSample> samples = SamplesOf(*at);
    // The plane's height, then the sphere's radius.
    ParameterSet set;
    const ParameterId height = *set.Add("h", ParameterQuantity::Length, 1.0);
    const ParameterId radius = *set.Add("R", ParameterQuantity::Length, 1.0);
    SensitivityContext sensitivity(std::move(set));
    const std::vector<SurfaceBinding> onPlane{{height, SurfaceComponent::OriginZ}};
    const std::vector<SurfaceBinding> onSphere{{radius, SurfaceComponent::Radius}};
    const double rho = std::sqrt(c.Radius * c.Radius - c.Height * c.Height);
    for (const auto& [seed, radial, up] :
         {std::tuple{std::vector<double>{1.0, 0.0}, -c.Height / rho, 1.0},
          std::tuple{std::vector<double>{0.0, 1.0}, c.Radius / rho, 0.0}}) {
        REQUIRE(sensitivity.SetSeed(seed).has_value());
        const auto jvp = Stereon::IntersectJvp(Surface{c.Cut}, onPlane, Surface{c.Ball}, onSphere,
                                               *at, samples, sensitivity);
        REQUIRE(jvp.has_value());
        REQUIRE(jvp->GetStatus() == DerivativeStatus::Valid);
        const auto values = *jvp->GetValues();
        REQUIRE(values.size() == Values * samples.size());
        for (std::size_t k = 0; k < samples.size(); ++k) {
            const auto lin = Stereon::Linearize(Surface{c.Cut}, Surface{c.Ball}, at->Branches[0],
                                                samples[k].Parameter);
            REQUIRE(lin.has_value());
            const Vec3 out{lin->Position.X / rho, lin->Position.Y / rho, 0.0};
            const Vec3 expected = radial * out + Vec3{0.0, 0.0, up};
            CHECK_THAT(values[Values * k], WithinAbs(expected.X, 1e-12));
            CHECK_THAT(values[Values * k + 1], WithinAbs(expected.Y, 1e-12));
            CHECK_THAT(values[Values * k + 2], WithinAbs(expected.Z, 1e-12));
            // On the plane, (u, v) are the point's x and y.
            CHECK_THAT(values[Values * k + 3], WithinAbs(expected.X, 1e-12));
            CHECK_THAT(values[Values * k + 4], WithinAbs(expected.Y, 1e-12));
        }
    }
}

TEST_CASE("a plane turning across a sphere moves its circle as its closed form says",
          "[intersect][linearization][branch]")
{
    // The plane z = h through (0, 0, h) cuts the sphere in the circle of
    // radius rho. Turning it about its XAxis by w gives z - h = w y; about
    // its YAxis, z - h = -w x. A sample (x, y, h) moves in its tracking
    // plane, spanned by the radial r = (x, y, 0) / rho and z, by a r + b z:
    // b = w y (or -w x) from the plane and rho a + h b = 0 from the sphere.
    // About its normal the plane only turns in itself: no point moves, and
    // its (u, v) = (x, y) moves by (y, -x). A sphere turned about its
    // centre is the same sphere: no point moves.
    const CircleCase c;
    const auto at = Stereon::Intersect(Surface{c.Cut}, Surface{c.Ball}, ctx);
    REQUIRE(at.has_value());
    REQUIRE(at->Branches.size() == 1u);
    const std::vector<BranchSample> samples = SamplesOf(*at);
    ParameterSet set;
    const ParameterId w = *set.Add("w", ParameterQuantity::Angle, 1.0);
    SensitivityContext sensitivity(std::move(set));
    REQUIRE(sensitivity.SetSeed(std::vector<double>{1.0}).has_value());
    const double rho = std::sqrt(c.Radius * c.Radius - c.Height * c.Height);
    const auto rate = [&](const std::vector<SurfaceBinding>& onPlane,
                          const std::vector<SurfaceBinding>& onSphere) {
        const auto jvp = Stereon::IntersectJvp(Surface{c.Cut}, onPlane, Surface{c.Ball}, onSphere,
                                               *at, samples, sensitivity);
        REQUIRE(jvp.has_value());
        REQUIRE(jvp->GetStatus() == DerivativeStatus::Valid);
        const auto values = jvp->GetValues();
        return std::vector<double>(values->begin(), values->end());
    };
    const std::vector<double> aboutX = rate({{w, SurfaceComponent::RotationX}}, {});
    const std::vector<double> aboutY = rate({{w, SurfaceComponent::RotationY}}, {});
    const std::vector<double> aboutZ = rate({{w, SurfaceComponent::RotationZ}}, {});
    for (std::size_t k = 0; k < samples.size(); ++k) {
        const auto lin = Stereon::Linearize(Surface{c.Cut}, Surface{c.Ball}, at->Branches[0],
                                            samples[k].Parameter);
        REQUIRE(lin.has_value());
        const double x = lin->Position.X;
        const double y = lin->Position.Y;
        const Vec3 out{x / rho, y / rho, 0.0};
        for (const auto& [values, b] : {std::pair{&aboutX, y}, std::pair{&aboutY, -x}}) {
            const Vec3 expected = (-c.Height * b / rho) * out + Vec3{0.0, 0.0, b};
            CHECK_THAT((*values)[Values * k], WithinAbs(expected.X, 1e-12));
            CHECK_THAT((*values)[Values * k + 1], WithinAbs(expected.Y, 1e-12));
            CHECK_THAT((*values)[Values * k + 2], WithinAbs(expected.Z, 1e-12));
        }
        for (std::size_t i = 0; i < 3; ++i) {
            CHECK_THAT(aboutZ[Values * k + i], WithinAbs(0.0, 1e-12));
        }
        CHECK_THAT(aboutZ[Values * k + 3], WithinAbs(y, 1e-12));
        CHECK_THAT(aboutZ[Values * k + 4], WithinAbs(-x, 1e-12));
    }
    for (const SurfaceComponent turn :
         {SurfaceComponent::RotationX, SurfaceComponent::RotationY, SurfaceComponent::RotationZ}) {
        const std::vector<double> still = rate({}, {{w, turn}});
        for (std::size_t k = 0; k < samples.size(); ++k) {
            for (std::size_t i = 0; i < 3; ++i) {
                CHECK_THAT(still[Values * k + i], WithinAbs(0.0, 1e-12));
            }
        }
    }
}

TEST_CASE("Linearize exposes a branch point's system", "[intersect][linearization][branch]")
{
    const CircleCase c;
    const auto at = Stereon::Intersect(Surface{c.Cut}, Surface{c.Ball}, ctx);
    REQUIRE(at.has_value());
    const IntersectionBranch& branch = at->Branches[0];
    const double t =
        branch.Range.GetLower() + 0.3 * (branch.Range.GetUpper() - branch.Range.GetLower());
    const auto lin = Stereon::Linearize(Surface{c.Cut}, Surface{c.Ball}, branch, t);
    REQUIRE(lin.has_value());
    CHECK(lin->Status == DerivativeStatus::Valid);
    CHECK(Length(lin->Residual) <= 1e-14);
    CHECK_THAT(Length(lin->Tangent), WithinAbs(1.0, 1e-15));
    // The tracking constraint holds at the refined point.
    CHECK_THAT(Dot(lin->Tangent, lin->Position - Eval(branch.Curve3d, t)), WithinAbs(0.0, 1e-14));
    // The angle between a horizontal plane and the sphere at height h has
    // sine rho / R.
    const double rho = std::sqrt(c.Radius * c.Radius - c.Height * c.Height);
    CHECK_THAT(lin->Conditioning, WithinAbs(rho / c.Radius, 1e-12));
    CHECK(Stereon::Linearize(Surface{c.Cut}, Surface{c.Ball}, branch, branch.Range.GetUpper() + 1.0)
              .error()
              .GetCode() == ErrorCode::InvalidInput);
}

TEST_CASE("branch points: second-order Taylor decay and the transpose",
          "[intersect][linearization][branch][property]")
{
    rc::prop("for random planes through spheres", [] { RequireTaylor(RandomPlaneSphere()); });
    rc::prop("for random planes across cylinders", [] { RequireTaylor(RandomPlaneCylinder()); });
    rc::prop("for cylinders through a sphere, traced", [] { RequireTaylor(RandomTracedCase()); });
    rc::prop("for random planes through ellipsoids", [] { RequireTaylor(RandomPlaneEllipsoid()); });
    rc::prop("<J v, w> = <v, J^T w> for ellipsoids",
             [] { RequireTranspose(RandomPlaneEllipsoid()); });
    rc::prop("<J v, w> = <v, J^T w> for spheres", [] { RequireTranspose(RandomPlaneSphere()); });
    rc::prop("<J v, w> = <v, J^T w> for cylinders",
             [] { RequireTranspose(RandomPlaneCylinder()); });
    rc::prop("<J v, w> = <v, J^T w> for traced branches",
             [] { RequireTranspose(RandomTracedCase()); });
}

TEST_CASE("a branch point without a derivative says so and carries none",
          "[intersect][linearization][branch]")
{
    ParameterSet set;
    const ParameterId z = *set.Add("z", ParameterQuantity::Length, 1.0);
    SensitivityContext sensitivity(std::move(set));
    REQUIRE(sensitivity.SetSeed(std::vector<double>{1.0}).has_value());
    const std::vector<SurfaceBinding> bindings{{z, SurfaceComponent::OriginZ}};
    const std::vector<SurfaceBinding> none;
    const auto jvp = [&](const Surface& a, const Surface& b, const SurfaceSurfaceIntersection& at,
                         const std::vector<BranchSample>& samples) {
        return Stereon::IntersectJvp(a, bindings, b, none, at, samples, sensitivity);
    };
    SECTION("a plane tangent to a cylinder along a line: Nondifferentiable")
    {
        const Plane wall = IntersectTest::PlaneWithNormal(Point3{2.0, 0.0, 0.0}, Vec3{1, 0, 0});
        const Cylinder post{Point3{}, 2.0, Vec3{1.0, 0.0, 0.0}, Vec3{0.0, 1.0, 0.0}};
        const auto at = Stereon::Intersect(
            Surface{wall}, Box2Of(-5.0, 5.0), Surface{post},
            Stereon::Box2{Stereon::Interval{0.0, tau}, Stereon::Interval{-5.0, 5.0}}, ctx);
        REQUIRE(at.has_value());
        REQUIRE(at->Branches.size() == 1u);
        REQUIRE(at->Branches[0].Contact == Stereon::ContactType::Tangential);
        const auto result = jvp(Surface{wall}, Surface{post}, *at, SamplesOf(*at));
        REQUIRE(result.has_value());
        CHECK(result->GetStatus() == DerivativeStatus::Nondifferentiable);
        CHECK_FALSE(result->GetValues().has_value());
    }
    SECTION("coincident planes: an overlap, Nondifferentiable")
    {
        const Plane ground{Point3{}, Vec3{1.0, 0.0, 0.0}, Vec3{0.0, 1.0, 0.0}};
        const auto at = Stereon::Intersect(Surface{ground}, Box2Of(-1.0, 1.0), Surface{ground},
                                           Box2Of(-1.0, 1.0), ctx);
        REQUIRE(at.has_value());
        REQUIRE_FALSE(at->Overlaps.empty());
        const auto result = jvp(Surface{ground}, Surface{ground}, *at, {});
        REQUIRE(result.has_value());
        CHECK(result->GetStatus() == DerivativeStatus::Nondifferentiable);
    }
    SECTION("an uncertified branch: Indeterminate")
    {
        const CircleCase c;
        auto at = Stereon::Intersect(Surface{c.Cut}, Surface{c.Ball}, ctx);
        REQUIRE(at.has_value());
        at->Branches[0].Bound = std::numeric_limits<double>::infinity();
        const auto result = jvp(Surface{c.Cut}, Surface{c.Ball}, *at, SamplesOf(*at));
        REQUIRE(result.has_value());
        CHECK(result->GetStatus() == DerivativeStatus::Indeterminate);
    }
}

TEST_CASE("branch products refuse bad input and other surfaces",
          "[intersect][linearization][branch]")
{
    const CircleCase c;
    const auto at = Stereon::Intersect(Surface{c.Cut}, Surface{c.Ball}, ctx);
    REQUIRE(at.has_value());
    ParameterSet set;
    const ParameterId z = *set.Add("z", ParameterQuantity::Length, 1.0);
    SensitivityContext sensitivity(std::move(set));
    REQUIRE(sensitivity.SetSeed(std::vector<double>{1.0}).has_value());
    const std::vector<SurfaceBinding> bindings{{z, SurfaceComponent::OriginZ}};
    const std::vector<SurfaceBinding> none;
    const std::vector<BranchSample> samples = SamplesOf(*at);
    SECTION("a sample of a branch the result does not have")
    {
        const std::vector<BranchSample> missing{{1, 0.0}};
        CHECK(Stereon::IntersectJvp(Surface{c.Cut}, bindings, Surface{c.Ball}, none, *at, missing,
                                    sensitivity)
                  .error()
                  .GetCode() == ErrorCode::InvalidInput);
    }
    SECTION("a result from other geometry: stale")
    {
        Sphere bigger = c.Ball;
        bigger.Radius = 1.6;
        CHECK(Stereon::IntersectJvp(Surface{c.Cut}, bindings, Surface{bigger}, none, *at, samples,
                                    sensitivity)
                  .error()
                  .GetCode() == ErrorCode::InvalidInput);
    }
    SECTION("a radius bound on a plane")
    {
        const std::vector<SurfaceBinding> radius{{z, SurfaceComponent::Radius}};
        CHECK(Stereon::IntersectJvp(Surface{c.Cut}, radius, Surface{c.Ball}, none, *at, samples,
                                    sensitivity)
                  .error()
                  .GetCode() == ErrorCode::InvalidInput);
    }
    SECTION("an adjoint of the wrong length")
    {
        REQUIRE(sensitivity.SetAdjoint(std::vector<double>(Values, 1.0)).has_value());
        CHECK(Stereon::IntersectVjp(Surface{c.Cut}, bindings, Surface{c.Ball}, none, *at, samples,
                                    sensitivity)
                  .error()
                  .GetCode() == ErrorCode::InvalidInput);
    }
    SECTION("a surface with no bindings, an extrusion: NotSupported")
    {
        const Surface extrusion{Stereon::ExtrusionSurface(
            Stereon::Curve{Stereon::Line{Point3{}, Vec3{1.0, 0.0, 0.0}}}, Vec3{0.0, 1.0, 0.0})};
        const auto result = Stereon::IntersectJvp(Surface{c.Cut}, bindings, extrusion, none, *at,
                                                  samples, sensitivity);
        REQUIRE(result.has_value());
        CHECK(result->GetStatus() == DerivativeStatus::NotSupported);
    }
}

TEST_CASE("two B-spline patches' branch moves with a pole as its closed form says",
          "[intersect][linearization][branch][spline-surface]")
{
    // A: the flat bilinear patch z = 0 over the unit square, pole (i, j) at
    // (i, j, 0). B: the vertical patch x = 0.5, (u, v) to (0.5, u, 2 v - 1).
    // They meet along x = 0.5, z = 0. Raising A's pole (1, 1), index 3, by
    // p makes A's height p u v: at the branch point (0.5, y, 0), which the
    // normal-plane constraint keeps at its y, the point rises by 0.5 y,
    // B's v by half that, and nothing else moves.
    const std::vector<double> knots{0.0, 0.0, 1.0, 1.0};
    const auto a = Stereon::MakeBSplineSurface(
        1, 1, knots, knots, {{0.0, 0.0, 0.0}, {0.0, 1.0, 0.0}, {1.0, 0.0, 0.0}, {1.0, 1.0, 0.0}},
        {});
    const auto b = Stereon::MakeBSplineSurface(
        1, 1, knots, knots, {{0.5, 0.0, -1.0}, {0.5, 0.0, 1.0}, {0.5, 1.0, -1.0}, {0.5, 1.0, 1.0}},
        {});
    REQUIRE(a.has_value());
    REQUIRE(b.has_value());
    const auto at = Stereon::Intersect(Surface{*a}, Surface{*b}, ctx);
    INFO(IntersectTest::ErrorText(at));
    REQUIRE(at.has_value());
    REQUIRE_FALSE(at->Branches.empty());
    ParameterSet set;
    const ParameterId p = *set.Add("p", ParameterQuantity::Length, 1.0);
    SensitivityContext sensitivity(std::move(set));
    REQUIRE(sensitivity.SetSeed(std::vector<double>{1.0}).has_value());
    const std::vector<SurfaceBinding> lift{{p, SurfaceComponent::PoleZ, 3}};
    const std::vector<BranchSample> samples = SamplesOf(*at);
    const auto jvp =
        Stereon::IntersectJvp(Surface{*a}, lift, Surface{*b}, {}, *at, samples, sensitivity);
    INFO(IntersectTest::ErrorText(jvp));
    REQUIRE(jvp.has_value());
    REQUIRE(jvp->GetStatus() == DerivativeStatus::Valid);
    const auto values = *jvp->GetValues();
    REQUIRE(values.size() == Values * samples.size());
    for (std::size_t k = 0; k < samples.size(); ++k) {
        const auto lin = Stereon::Linearize(Surface{*a}, Surface{*b},
                                            at->Branches[samples[k].Branch], samples[k].Parameter);
        REQUIRE(lin.has_value());
        const double y = lin->Position.Y;
        CHECK_THAT(values[Values * k], WithinAbs(0.0, 1e-12));
        CHECK_THAT(values[Values * k + 1], WithinAbs(0.0, 1e-12));
        CHECK_THAT(values[Values * k + 2], WithinAbs(0.5 * y, 1e-12));
        CHECK_THAT(values[Values * k + 3], WithinAbs(0.0, 1e-12));
        CHECK_THAT(values[Values * k + 4], WithinAbs(0.0, 1e-12));
        CHECK_THAT(values[Values * k + 5], WithinAbs(0.0, 1e-12));
        CHECK_THAT(values[Values * k + 6], WithinAbs(0.25 * y, 1e-12));
    }
}

/// Moves the cylinder's radius under certified, adaptively sampled
/// cylinder-cone branches, in both operand orders. The forward products must
/// satisfy both differentiated implicit equations and the normal-plane
/// condition at each sample; the reverse product must match their transpose.
TEST_CASE("adaptive cylinder-cone traces retain physical branch sensitivities",
          "[intersect][linearization][branch][trace]")
{
    // The sharp-stretch fixture from ImplicitTraceTests.cpp. The derivative
    // is of the geometric intersection, not of the fitted control points.
    const Vec3 x{1.0, 0.0, 0.0};
    const Vec3 y{0.0, 1.0, 0.0};
    const Cylinder cylinder{Point3{1.0, 0.0, 0.0}, 0.9, x, y, true};
    const Stereon::Cone cone{Point3{}, 0.0, std::numbers::pi / 6.0, x, y, true};
    const Stereon::Box2 box{Stereon::Interval{0.0, tau}, Stereon::Interval{-9.0, 9.0}};
    const Surface a{cylinder};
    const Surface b{cone};
    ParameterSet set;
    const ParameterId radius = *set.Add("radius", ParameterQuantity::Length, 1.0);
    SensitivityContext sensitivity(std::move(set));
    REQUIRE(sensitivity.SetSeed(std::vector<double>{1.0}).has_value());
    const std::vector<SurfaceBinding> binding{{radius, SurfaceComponent::Radius}};
    const std::vector<SurfaceBinding> none;
    for (const bool swapped : {false, true}) {
        CAPTURE(swapped);
        const Surface& first = swapped ? b : a;
        const Surface& second = swapped ? a : b;
        const auto at = Stereon::Intersect(first, box, second, box, ctx);
        REQUIRE(at.has_value());
        REQUIRE_FALSE(at->Branches.empty());
        const auto samples = SamplesOf(*at);
        const auto& bindA = swapped ? none : binding;
        const auto& bindB = swapped ? binding : none;
        const auto jvp =
            Stereon::IntersectJvp(first, bindA, second, bindB, *at, samples, sensitivity);
        REQUIRE(jvp.has_value());
        REQUIRE(jvp->GetStatus() == DerivativeStatus::Valid);
        const auto values = *jvp->GetValues();
        REQUIRE(values.size() == Values * samples.size());
        for (std::size_t k = 0; k < samples.size(); ++k) {
            const auto& sample = samples[k];
            const auto& branch = at->Branches[sample.Branch];
            REQUIRE(branch.IsCertified());
            const auto lin = Stereon::Linearize(first, second, branch, sample.Parameter);
            REQUIRE(lin.has_value());
            REQUIRE(lin->Status == DerivativeStatus::Valid);
            const Point3 p = lin->Position;
            const Vec3 d{values[Values * k], values[Values * k + 1], values[Values * k + 2]};
            // Differentiate the independent implicit equations:
            // (x-1)^2+y^2=r^2 and x^2+y^2-z^2/3=0, with the normal-plane
            // tracking condition. No fitted spline derivative is an oracle.
            CHECK_THAT(Dot(Vec3{p.X - 1.0, p.Y, 0.0}, d), WithinAbs(0.9, 1e-9));
            CHECK_THAT(Dot(Vec3{p.X, p.Y, -p.Z / 3.0}, d), WithinAbs(0.0, 1e-9));
            CHECK_THAT(Dot(lin->Tangent, d), WithinAbs(0.0, 1e-9));
        }
        const std::vector<double> adjoint(values.size(), 0.25);
        REQUIRE(sensitivity.SetAdjoint(adjoint).has_value());
        const auto vjp =
            Stereon::IntersectVjp(first, bindA, second, bindB, *at, samples, sensitivity);
        REQUIRE(vjp.has_value());
        REQUIRE(vjp->GetStatus() == DerivativeStatus::Valid);
        const auto reverse = *vjp->GetValues();
        REQUIRE(reverse.size() == 1);
        double expected = 0.0;
        double scale = 1.0;
        for (const double value : values) {
            expected += 0.25 * value;
            scale += 0.25 * std::abs(value);
        }
        CHECK_THAT(reverse[0], WithinAbs(expected, 1e-12 * scale));
    }
}

TEST_CASE("skewed surface charts qualify branch products in either operand order",
          "[intersect][linearization][branch][regression]")
{
    // A(u,v) = (u+v, epsilon v, 0), B(s,t) = (s, epsilon/2, t).
    // The exact straight branch has normal-plane constraint x = 1.
    // Translating B in y gives x'=(0,1,0), (u',v')=(-1,1)/epsilon.
    for (const int exponent : {10, 21, 40, 51}) {
        for (const bool swapped : {false, true}) {
            INFO("exponent=" << exponent << ", swapped=" << swapped);
            const double epsilon = std::ldexp(1.0, -exponent);
            const std::vector<double> knots{0.0, 0.0, 1.0, 1.0};
            const auto patch = Stereon::MakeBSplineSurface(
                1, 1, knots, knots,
                {{0.0, 0.0, 0.0}, {1.0, epsilon, 0.0}, {1.0, 0.0, 0.0}, {2.0, epsilon, 0.0}}, {});
            REQUIRE(patch.has_value());
            Surface a{*patch};
            Surface b{Plane{Point3{0.0, epsilon / 2.0, 0.0}, Vec3{1, 0, 0}, Vec3{0, 0, 1}}};
            IntersectionBranch branch;
            branch.Curve3d =
                Stereon::Curve{Stereon::Line{Point3{0, epsilon / 2.0, 0}, Vec3{1, 0, 0}}};
            branch.OnA = Stereon::Curve2d{Stereon::Line2d{{-0.5, 0.5}, {1, 0}}};
            branch.OnB = Stereon::Curve2d{Stereon::Line2d{{0, 0}, {1, 0}}};
            branch.Range = Stereon::Interval{0.75, 1.25};
            branch.Bound = 0.0; // Exact substitution proves both pcurves and the 3D line.
            ParameterSet set;
            const auto p = *set.Add("y", ParameterQuantity::Length, 1.0);
            SensitivityContext sensitivity(std::move(set));
            REQUIRE(sensitivity.SetSeed(std::vector<double>{1.0}).has_value());
            std::vector<SurfaceBinding> onA;
            std::vector<SurfaceBinding> onB{{p, SurfaceComponent::OriginY}};
            if (swapped) {
                std::swap(a, b);
                std::swap(branch.OnA, branch.OnB);
                std::swap(onA, onB);
            }
            SurfaceSurfaceIntersection at;
            at.Branches.push_back(branch);
            const std::vector<BranchSample> samples{{0, 1.0}};
            const std::size_t u = swapped ? 5 : 3;
            std::vector<double> adjoint(Values, 0.0);
            adjoint[u + 1] = 1.0;
            REQUIRE(sensitivity.SetAdjoint(adjoint).has_value());
            const auto status = exponent == 51  ? DerivativeStatus::Indeterminate
                                : exponent > 20 ? DerivativeStatus::NearEvent
                                                : DerivativeStatus::Valid;
            const auto linear = Stereon::Linearize(a, b, branch, 1.0);
            REQUIRE(linear.has_value());
            CHECK(linear->Status == status);
            CHECK(linear->Conditioning > 0.0);
            CHECK(linear->Conditioning <= epsilon);
            for (const double endpoint : {0.75, 1.25}) {
                const auto end = Stereon::Linearize(a, b, branch, endpoint);
                REQUIRE(end.has_value());
                CHECK(end->Status == status);
            }
            const auto jvp = Stereon::IntersectJvp(a, onA, b, onB, at, samples, sensitivity);
            const auto vjp = Stereon::IntersectVjp(a, onA, b, onB, at, samples, sensitivity);
            REQUIRE(jvp.has_value());
            REQUIRE(vjp.has_value());
            CHECK(jvp->GetStatus() == status);
            CHECK(vjp->GetStatus() == status);
            if (status == DerivativeStatus::Indeterminate) {
                CHECK_FALSE(jvp->GetValues().has_value());
                CHECK_FALSE(vjp->GetValues().has_value());
                continue;
            }
            const auto values = *jvp->GetValues();
            CHECK_THAT(values[0], WithinAbs(0.0, 1e-12));
            CHECK_THAT(values[1], WithinAbs(1.0, 1e-12));
            CHECK_THAT(values[2], WithinAbs(0.0, 1e-12));
            CHECK_THAT(epsilon * values[u], WithinAbs(-1.0, 1e-12));
            CHECK_THAT(epsilon * values[u + 1], WithinAbs(1.0, 1e-12));
            CHECK_THAT(epsilon * (*vjp->GetValues())[0], WithinAbs(1.0, 1e-12));
        }
    }
}
