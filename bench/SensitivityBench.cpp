// SPDX-FileCopyrightText: 2026 Onur Tuncer and Stereon contributors
// SPDX-License-Identifier: MPL-2.0
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

// What the derivative products cost (ADR-0063, section 6): IntersectJvp for
// one seed and IntersectVjp for one adjoint, each beside the intersection it
// differentiates. Three rows a pair: Primal, Jvp, Vjp. The products start from
// a finished intersection, so their time does not include the primal's. An
// item of a product row is one point; an item of a primal row is one
// intersection.
//
// Reported, never gated: this is the baseline for v0.3. Stereon only, since
// OCCT has no such products.

#include <benchmark/benchmark.h>

#include <array>
#include <cstddef>
#include <cstdint>
#include <numbers>
#include <span>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

import Stereon.Intersect;

using Stereon::Box2;
using Stereon::BranchSample;
using Stereon::Context;
using Stereon::Curve;
using Stereon::Curve2d;
using Stereon::Interval;
using Stereon::Line;
using Stereon::ParameterQuantity;
using Stereon::ParameterSet;
using Stereon::Point2;
using Stereon::Point3;
using Stereon::SensitivityContext;
using Stereon::Surface;
using Stereon::SurfaceBinding;
using Stereon::SurfaceComponent;
using Stereon::Vec2;
using Stereon::Vec3;

namespace {

constexpr double Turn = 2.0 * std::numbers::pi;
constexpr std::size_t BranchPoints = 64;
const Vec3 X{1.0, 0.0, 0.0};
const Vec3 Y{0.0, 1.0, 0.0};
/// A box that bounds the rulings of a cylinder or a cone.
const Box2 Tube{Interval{0.0, Turn}, Interval{-9.0, 9.0}};

/// What a row times.
enum class Product : std::uint8_t { Primal, Jvp, Vjp };

/// The value of a result that must be there; a fixture that fails is an error
/// of this file, not a measurement.
template <typename R>
decltype(auto) Must(R&& result)
{
    if (!result.has_value()) {
        throw std::runtime_error("a sensitivity benchmark's fixture failed");
    }
    return *std::forward<R>(result);
}

/// Times one product of a pair: `intersect` the primal, `jvp` and `vjp` its
/// products under `sensitivity`, `points` the points they answer at.
template <typename Primal, typename Forward, typename Reverse>
void Time(benchmark::State& state, const Product product, SensitivityContext& sensitivity,
          const std::size_t points, const Primal& intersect, const Forward& jvp,
          const Reverse& vjp)
{
    const std::vector<double> ones(sensitivity.GetParameters().GetSize(), 1.0);
    Must(sensitivity.SetSeed(ones).transform([] { return true; }));
    const auto forward = Must(jvp());
    const std::vector<double> adjoint(Must(forward.GetValues()).size(), 1.0);
    Must(sensitivity.SetAdjoint(adjoint).transform([] { return true; }));
    const auto reverse = Must(vjp());
    Must(reverse.GetValues());
    for (auto _ : state) {
        if (product == Product::Primal) {
            benchmark::DoNotOptimize(intersect());
        } else if (product == Product::Jvp) {
            benchmark::DoNotOptimize(jvp());
        } else {
            benchmark::DoNotOptimize(vjp());
        }
    }
    const std::size_t items = product == Product::Primal ? 1 : points;
    state.SetItemsProcessed(state.iterations() * static_cast<std::int64_t>(items));
    state.counters["points"] = static_cast<double>(points);
    state.counters["parameters"] = static_cast<double>(ones.size());
}

/// A length parameter bound to each of the surface's components.
std::pair<SensitivityContext, std::vector<SurfaceBinding>>
Bound(const std::span<const SurfaceComponent> components)
{
    ParameterSet set;
    std::vector<SurfaceBinding> bindings;
    for (const SurfaceComponent component : components) {
        const std::string name = "p" + std::to_string(bindings.size());
        bindings.push_back({Must(set.Add(name, ParameterQuantity::Length, 1.0)), component});
    }
    return {SensitivityContext(std::move(set)), std::move(bindings)};
}

/// Two surfaces, the first bound: 64 points of the first branch.
void Branch(benchmark::State& state, const Product product, const Surface& a, const Box2& boxA,
            const Surface& b, const Box2& boxB, const std::span<const SurfaceComponent> components)
{
    const Context ctx = Context::Default();
    auto [sensitivity, bindings] = Bound(components);
    const auto at = Must(Intersect(a, boxA, b, boxB, ctx));
    const Interval range = at.Branches.at(0).Range;
    std::vector<BranchSample> samples;
    for (std::size_t i = 0; i < BranchPoints; ++i) {
        const double part = (static_cast<double>(i) + 0.375) / static_cast<double>(BranchPoints);
        samples.push_back({0, range.GetLower() + part * (range.GetUpper() - range.GetLower())});
    }
    Time(
        state, product, sensitivity, samples.size(),
        [&] { return Intersect(a, boxA, b, boxB, ctx); },
        [&] { return IntersectJvp(a, bindings, b, {}, at, samples, sensitivity); },
        [&] { return IntersectVjp(a, bindings, b, {}, at, samples, sensitivity); });
}

/// A line against a bound surface: every crossing.
void LineSurface(benchmark::State& state, const Product product, const Surface& surface,
                 const std::span<const SurfaceComponent> components)
{
    const Context ctx = Context::Default();
    const Line line{Point3{-5.0, 0.2, 0.1}, Vec3{1.0, 0.1, 0.05}};
    auto [sensitivity, bindings] = Bound(components);
    const auto at = Must(Intersect(Curve{line}, surface, ctx));
    Time(
        state, product, sensitivity, at.Points.size(),
        [&] { return Intersect(Curve{line}, surface, ctx); },
        [&] { return IntersectJvp(line, {}, surface, bindings, at, sensitivity); },
        [&] { return IntersectVjp(line, {}, surface, bindings, at, sensitivity); });
}

constexpr std::array Placed{SurfaceComponent::OriginX, SurfaceComponent::OriginY,
                            SurfaceComponent::OriginZ, SurfaceComponent::Radius};
constexpr std::array PlacedTorus{SurfaceComponent::OriginX, SurfaceComponent::OriginY,
                                 SurfaceComponent::OriginZ, SurfaceComponent::Radius,
                                 SurfaceComponent::MinorRadius};

const Surface Ball{Stereon::Sphere{Point3{0.3, 0.0, 0.0}, 2.0, X, Y}};
const Surface Ring{Stereon::Torus{Point3{}, 3.0, 1.0, X, Y}};
const Surface Shelf{Stereon::Plane{Point3{0.0, 0.0, 0.3}, X, Y}};
const Surface Tubular{Stereon::Cylinder{Point3{1.0, 0.0, 0.0}, 0.9, X, Y, true}};
const Surface Conical{Stereon::Cone{Point3{}, 0.0, Turn / 12.0, X, Y, true}};

/// A closed form.
void SpherePlane(benchmark::State& state, const Product product)
{
    Branch(state, product, Ball, Box2::Everything(), Shelf, Box2::Everything(), Placed);
}

/// A circle of a torus, a closed form too.
void TorusPlane(benchmark::State& state, const Product product)
{
    Branch(state, product, Ring, Box2::Everything(), Shelf, Box2::Everything(), PlacedTorus);
}

/// A traced and fitted branch.
void CylinderCone(benchmark::State& state, const Product product)
{
    Branch(state, product, Tubular, Tube, Conical, Tube, Placed);
}

/// Two crossings.
void LineSphere(benchmark::State& state, const Product product)
{
    LineSurface(state, product, Ball, Placed);
}

/// Four crossings.
void LineTorus(benchmark::State& state, const Product product)
{
    LineSurface(state, product, Ring, PlacedTorus);
}

/// A circle and an ellipse in the plane, the circle bound: four crossings.
void CircleEllipse(benchmark::State& state, const Product product)
{
    using C = Stereon::PlaneCurveComponent;
    const Context ctx = Context::Default();
    const Curve2d circle{
        Stereon::Circle2d{Point2{0.1, 0.05}, 1.5, Vec2{1.0, 0.0}, Vec2{0.0, 1.0}}};
    const Curve2d ellipse{
        Stereon::Ellipse2d{Point2{}, 2.0, 1.0, Vec2{1.0, 0.0}, Vec2{0.0, 1.0}}};
    ParameterSet set;
    std::vector<Stereon::PlaneCurveBinding> bindings;
    for (const C component : {C::CenterX, C::CenterY, C::Radius}) {
        const std::string name = "p" + std::to_string(bindings.size());
        bindings.push_back({Must(set.Add(name, ParameterQuantity::Length, 1.0)), component});
    }
    SensitivityContext sensitivity(std::move(set));
    const auto at = Must(Intersect(circle, ellipse, ctx));
    Time(
        state, product, sensitivity, at.Points.size(),
        [&] { return Intersect(circle, ellipse, ctx); },
        [&] { return IntersectJvp(circle, bindings, ellipse, {}, at, sensitivity); },
        [&] { return IntersectVjp(circle, bindings, ellipse, {}, at, sensitivity); });
}

/// The three rows of a pair.
#define STEREON_SENSITIVITY_ROWS(function, name)                                                   \
    BENCHMARK_CAPTURE(function, primal, Product::Primal)->Name("Sensitivity/" name "/Primal");     \
    BENCHMARK_CAPTURE(function, jvp, Product::Jvp)->Name("Sensitivity/" name "/Jvp");              \
    BENCHMARK_CAPTURE(function, vjp, Product::Vjp)->Name("Sensitivity/" name "/Vjp")

STEREON_SENSITIVITY_ROWS(SpherePlane, "SurfaceSurface/sphere-plane");
STEREON_SENSITIVITY_ROWS(TorusPlane, "SurfaceSurface/torus-plane");
STEREON_SENSITIVITY_ROWS(CylinderCone, "SurfaceSurface/cylinder-cone");
STEREON_SENSITIVITY_ROWS(LineSphere, "CurveSurface/line-sphere");
STEREON_SENSITIVITY_ROWS(LineTorus, "CurveSurface/line-torus");
STEREON_SENSITIVITY_ROWS(CircleEllipse, "PlaneCurves/circle-ellipse");

} // namespace
