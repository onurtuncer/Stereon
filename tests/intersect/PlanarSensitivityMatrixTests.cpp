// SPDX-FileCopyrightText: 2026 Onur Tuncer and Stereon contributors
// SPDX-License-Identifier: MPL-2.0
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

// ADR-0063, the family matrix of plane-curve sensitivities: every ordered
// pair of the plane curve types with products (line, circle, ellipse,
// hyperbola, parabola, rational B-spline), 36 pairs, each on one fixed
// regular crossing, in every binding either curve has, frame turns, poles
// and weights included. SensitivityMatrixTests.cpp is the same for
// curve-surface and surface-surface pairs; the random properties of
// PlanarLinearizationTests.cpp draw pairs, and so need not meet all of them.
//
// The forward product is held to an oracle that shares no code with it: the
// primal Intersect on the curves moved by +-h and +-h/2,
// Richardson-extrapolated. The reverse product is held to the forward one's
// transpose, entry by entry. No pair may be refused.

#include <catch2/catch_test_macros.hpp>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <functional>
#include <limits>
#include <numbers>
#include <stdexcept>
#include <string>
#include <vector>

import Stereon.Intersect;

#include "Checks.hpp"

using IntersectTest::ctx;
using Stereon::BSplineCurve2d;
using Stereon::Circle2d;
using Stereon::Curve2d;
using Stereon::DerivativeStatus;
using Stereon::Ellipse2d;
using Stereon::Hyperbola2d;
using Stereon::Line2d;
using Stereon::Parabola2d;
using Stereon::ParameterId;
using Stereon::ParameterQuantity;
using Stereon::ParameterSet;
using Stereon::PlanarIntersection;
using Stereon::PlanarPoint;
using Stereon::PlaneCurveBinding;
using Stereon::PlaneCurveComponent;
using Stereon::Point2;
using Stereon::SensitivityContext;
using Stereon::Vec2;

namespace {

using C = PlaneCurveComponent;
constexpr std::size_t Values = Stereon::PlanarPointValues;
constexpr double tau = 2.0 * std::numbers::pi;

/// The vector turned counter-clockwise.
Vec2 Turned(const Vec2& v, const double angle)
{
    const double c = std::cos(angle);
    const double s = std::sin(angle);
    return {c * v.X - s * v.Y, s * v.X + c * v.Y};
}

/// A copy of the curve as the type it was made with.
template <typename T>
T As(const Curve2d& curve)
{
    const T* target = curve.Target<T>();
    if (target == nullptr) {
        throw std::logic_error("the matrix moved a curve as another type");
    }
    return *target;
}

/// One value a parameter moves, and its name in a failure.
struct Slot {
    C Component;
    std::size_t Pole;
    std::string Name;
};

/// A curve type of the matrix: its curve through the origin with its tangent
/// along a direction, and the curve with one slot's value moved by d.
struct Kind {
    std::string Name;
    std::vector<Slot> Slots;
    std::function<Curve2d(double direction)> Make;
    std::function<Curve2d(const Curve2d&, const Slot&, double d)> Move;
};

/// A conic's frame turned so that the local tangent lies along `direction`,
/// and its centre placed so that the local point is the origin.
template <typename Conic>
Conic Through(Conic conic, Point2 Conic::* centre, const Vec2& point, const Vec2& tangent,
              const double direction)
{
    const double angle = direction - std::atan2(tangent.Y, tangent.X);
    conic.XAxis = Turned({1.0, 0.0}, angle);
    conic.YAxis = Turned({0.0, 1.0}, angle);
    const Vec2 offset = Turned(point, angle);
    conic.*centre = Point2{-offset.X, -offset.Y};
    return conic;
}

/// The centre, radius and turn slots every conic shares, moved by d.
template <typename Conic>
void MoveFrame(Conic& conic, Point2 Conic::* centre, const Slot& slot, const double d)
{
    if (slot.Component == C::CenterX) {
        (conic.*centre).X += d;
    } else if (slot.Component == C::CenterY) {
        (conic.*centre).Y += d;
    } else if (slot.Component == C::Rotation) {
        conic.XAxis = Turned(conic.XAxis, d);
        conic.YAxis = Turned(conic.YAxis, d);
    }
}

const Slot CentreX{C::CenterX, 0, "centre x"};
const Slot CentreY{C::CenterY, 0, "centre y"};
const Slot Turn{C::Rotation, 0, "turn"};

/// A line, its direction not a unit vector.
Kind LineKind()
{
    return {"line",
            {{C::OriginX, 0, "origin x"},
             {C::OriginY, 0, "origin y"},
             {C::DirectionX, 0, "direction x"},
             {C::DirectionY, 0, "direction y"}},
            [](const double direction) {
                const Vec2 d = 1.25 * Turned({1.0, 0.0}, direction);
                return Curve2d{Line2d{Point2{-0.5 * d.X, -0.5 * d.Y}, d}};
            },
            [](const Curve2d& curve, const Slot& slot, const double d) {
                Line2d line = As<Line2d>(curve);
                line.Origin.X += slot.Component == C::OriginX ? d : 0.0;
                line.Origin.Y += slot.Component == C::OriginY ? d : 0.0;
                line.Direction.X += slot.Component == C::DirectionX ? d : 0.0;
                line.Direction.Y += slot.Component == C::DirectionY ? d : 0.0;
                return Curve2d{line};
            }};
}

/// A circle crossed at the angle 0.8.
Kind CircleKind()
{
    return {"circle",
            {CentreX, CentreY, {C::Radius, 0, "radius"}, Turn},
            [](const double direction) {
                const double t = 0.8;
                return Curve2d{Through(Circle2d{Point2{}, 1.5, Vec2{}, Vec2{}}, &Circle2d::Center,
                                       {1.5 * std::cos(t), 1.5 * std::sin(t)},
                                       {-std::sin(t), std::cos(t)}, direction)};
            },
            [](const Curve2d& curve, const Slot& slot, const double d) {
                Circle2d circle = As<Circle2d>(curve);
                MoveFrame(circle, &Circle2d::Center, slot, d);
                circle.Radius += slot.Component == C::Radius ? d : 0.0;
                return Curve2d{circle};
            }};
}

/// An ellipse crossed at the angle 0.9.
Kind EllipseKind()
{
    return {"ellipse",
            {CentreX, CentreY, {C::MajorRadius, 0, "major"}, {C::MinorRadius, 0, "minor"}, Turn},
            [](const double direction) {
                const double t = 0.9;
                return Curve2d{Through(Ellipse2d{Point2{}, 2.0, 1.25, Vec2{}, Vec2{}},
                                       &Ellipse2d::Center, {2.0 * std::cos(t), 1.25 * std::sin(t)},
                                       {-2.0 * std::sin(t), 1.25 * std::cos(t)}, direction)};
            },
            [](const Curve2d& curve, const Slot& slot, const double d) {
                Ellipse2d ellipse = As<Ellipse2d>(curve);
                MoveFrame(ellipse, &Ellipse2d::Center, slot, d);
                ellipse.MajorRadius += slot.Component == C::MajorRadius ? d : 0.0;
                ellipse.MinorRadius += slot.Component == C::MinorRadius ? d : 0.0;
                return Curve2d{ellipse};
            }};
}

/// A hyperbola's branch crossed at t = 0.4.
Kind HyperbolaKind()
{
    return {"hyperbola",
            {CentreX, CentreY, {C::MajorRadius, 0, "major"}, {C::MinorRadius, 0, "minor"}, Turn},
            [](const double direction) {
                const double t = 0.4;
                return Curve2d{Through(Hyperbola2d{Point2{}, 1.0, 1.5, Vec2{}, Vec2{}},
                                       &Hyperbola2d::Center, {std::cosh(t), 1.5 * std::sinh(t)},
                                       {std::sinh(t), 1.5 * std::cosh(t)}, direction)};
            },
            [](const Curve2d& curve, const Slot& slot, const double d) {
                Hyperbola2d hyperbola = As<Hyperbola2d>(curve);
                MoveFrame(hyperbola, &Hyperbola2d::Center, slot, d);
                hyperbola.MajorRadius += slot.Component == C::MajorRadius ? d : 0.0;
                hyperbola.MinorRadius += slot.Component == C::MinorRadius ? d : 0.0;
                return Curve2d{hyperbola};
            }};
}

/// A parabola, its vertex bound through the centre's components.
Kind ParabolaKind()
{
    return {"parabola",
            {CentreX, CentreY, {C::FocalLength, 0, "focal length"}, Turn},
            [](const double direction) {
                const double f = 0.75;
                const double t = 0.5;
                return Curve2d{Through(Parabola2d{Point2{}, f, Vec2{}, Vec2{}}, &Parabola2d::Vertex,
                                       {t * t / (4.0 * f), t}, {t / (2.0 * f), 1.0}, direction)};
            },
            [](const Curve2d& curve, const Slot& slot, const double d) {
                Parabola2d parabola = As<Parabola2d>(curve);
                MoveFrame(parabola, &Parabola2d::Vertex, slot, d);
                parabola.FocalLength += slot.Component == C::FocalLength ? d : 0.0;
                return Curve2d{parabola};
            }};
}

/// A rational cubic with every pole and weight bound.
Kind SplineKind()
{
    std::vector<Slot> slots;
    for (std::size_t i = 0; i < 4; ++i) {
        const std::string pole = "pole " + std::to_string(i);
        slots.push_back({C::PoleX, i, pole + " x"});
        slots.push_back({C::PoleY, i, pole + " y"});
        slots.push_back({C::PoleWeight, i, pole + " weight"});
    }
    return {"B-spline", std::move(slots),
            [](const double direction) {
                // Crossed at t = 3/8: its point there goes to the origin and its
                // tangent, by central differences, along the direction.
                const std::vector<double> knots{0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0};
                const std::vector<double> weights{1.0, 1.25, 0.75, 1.0};
                const std::vector<Point2> shape{{-1.5, 0.0}, {-0.5, 0.75}, {0.5, 0.25}, {1.5, 0.5}};
                const auto local = Stereon::MakeBSplineCurve(3, knots, shape, weights);
                REQUIRE(local.has_value());
                const double t = 0.375;
                const Point2 at = Eval(*local, t);
                const Vec2 tangent = Eval(*local, t + 0x1p-20) - Eval(*local, t - 0x1p-20);
                const double angle = direction - std::atan2(tangent.Y, tangent.X);
                std::vector<Point2> poles;
                for (const Point2& p : shape) {
                    const Vec2 q = Turned(p - at, angle);
                    poles.push_back({q.X, q.Y});
                }
                const auto made = Stereon::MakeBSplineCurve(3, knots, poles, weights);
                REQUIRE(made.has_value());
                return Curve2d{*made};
            },
            [](const Curve2d& curve, const Slot& slot, const double d) {
                BSplineCurve2d spline = As<BSplineCurve2d>(curve);
                spline.Poles[slot.Pole].X += slot.Component == C::PoleX ? d : 0.0;
                spline.Poles[slot.Pole].Y += slot.Component == C::PoleY ? d : 0.0;
                spline.Weights[slot.Pole] += slot.Component == C::PoleWeight ? d : 0.0;
                return Curve2d{spline};
            }};
}

/// The six curve types, in the order of the matrix.
std::vector<Kind> Kinds()
{
    return {LineKind(), CircleKind(), EllipseKind(), HyperbolaKind(), ParabolaKind(), SplineKind()};
}

/// The quantity a slot's parameter has.
ParameterQuantity QuantityOf(const C component)
{
    return component == C::Rotation     ? ParameterQuantity::Angle
           : component == C::PoleWeight ? ParameterQuantity::Dimensionless
                                        : ParameterQuantity::Length;
}

/// The values of the crossings of the moved pair, each put in the place of
/// the base crossing nearest to it; two in one place leave another unfilled.
std::vector<double> ValuesNear(const Curve2d& a, const Curve2d& b, const PlanarIntersection& base)
{
    const auto at = Intersect(a, b, ctx);
    INFO(IntersectTest::ErrorText(at));
    REQUIRE(at.has_value());
    REQUIRE(at->Points.size() == base.Points.size());
    std::vector<double> values(Values * base.Points.size(), std::numeric_limits<double>::max());
    for (const PlanarPoint& p : at->Points) {
        const auto distance = [&](const PlanarPoint& q) {
            return std::hypot(p.Position.X - q.Position.X, p.Position.Y - q.Position.Y);
        };
        const auto nearest =
            std::ranges::min_element(base.Points, {}, [&](const auto& q) { return distance(q); });
        const auto k = static_cast<std::size_t>(nearest - base.Points.begin()) * Values;
        values[k] = p.Position.X;
        values[k + 1] = p.Position.Y;
        values[k + 2] = p.ParameterA;
        values[k + 3] = p.ParameterB;
    }
    REQUIRE(std::ranges::max(values) < std::numeric_limits<double>::max());
    return values;
}

/// One ordered pair: regular crossings, the forward product equal to the
/// primal's rate and the reverse one to its transpose in every binding.
void CheckPair(const Kind& first, const Kind& second)
{
    CAPTURE(first.Name, second.Name);
    const Curve2d a = first.Make(0.25);
    const Curve2d b = second.Make(1.75);
    const auto met = Intersect(a, b, ctx);
    INFO(IntersectTest::ErrorText(met));
    REQUIRE(met.has_value());
    REQUIRE(met->Overlaps.empty());
    REQUIRE(std::ranges::any_of(met->Points, [](const PlanarPoint& p) {
        return std::hypot(p.Position.X, p.Position.Y) <= 1e-12;
    }));
    for (const PlanarPoint& p : met->Points) {
        const auto lin = Stereon::Linearize(a, b, p);
        REQUIRE(lin.has_value());
        REQUIRE(lin->Status == DerivativeStatus::Valid);
        REQUIRE(lin->Conditioning >= 0.125);
    }

    ParameterSet set;
    std::vector<PlaneCurveBinding> onA;
    std::vector<PlaneCurveBinding> onB;
    std::vector<Slot> slots = first.Slots;
    slots.insert(slots.end(), second.Slots.begin(), second.Slots.end());
    for (std::size_t k = 0; k < slots.size(); ++k) {
        const ParameterId id =
            *set.Add("p" + std::to_string(k), QuantityOf(slots[k].Component), 1.0);
        (k < first.Slots.size() ? onA : onB).push_back({id, slots[k].Component, slots[k].Pole});
    }
    SensitivityContext sensitivity(std::move(set));
    const std::size_t m = Values * met->Points.size();
    const auto rate = [&](const std::size_t k, const double h) {
        const auto moved = [&](const double d) {
            return k < first.Slots.size() ? ValuesNear(first.Move(a, slots[k], d), b, *met)
                                          : ValuesNear(a, second.Move(b, slots[k], d), *met);
        };
        const std::vector<double> plus = moved(h);
        const std::vector<double> minus = moved(-h);
        std::vector<double> r(m);
        for (std::size_t i = 0; i < m; ++i) {
            const double d = plus[i] - minus[i];
            r[i] = (i % Values >= 2 ? std::remainder(d, tau) : d) / (2.0 * h);
        }
        return r;
    };

    std::vector<std::vector<double>> jacobian;
    for (std::size_t k = 0; k < slots.size(); ++k) {
        CAPTURE(k, slots[k].Name);
        std::vector<double> seed(slots.size(), 0.0);
        seed[k] = 1.0;
        REQUIRE(sensitivity.SetSeed(seed).has_value());
        const auto jvp = Stereon::IntersectJvp(a, onA, b, onB, *met, sensitivity);
        INFO(IntersectTest::ErrorText(jvp));
        REQUIRE(jvp.has_value());
        REQUIRE(jvp->GetStatus() == DerivativeStatus::Valid);
        const auto values = jvp->GetValues();
        REQUIRE(values.has_value());
        REQUIRE(values->size() == m);
        jacobian.emplace_back(values->begin(), values->end());
        const double h = 0x1p-8;
        const std::vector<double> coarse = rate(k, h);
        const std::vector<double> fine = rate(k, 0.5 * h);
        for (std::size_t i = 0; i < m; ++i) {
            const double expected = (4.0 * fine[i] - coarse[i]) / 3.0;
            CAPTURE(i, jacobian[k][i], expected);
            REQUIRE(std::abs(jacobian[k][i] - expected) <= 1e-6 * (1.0 + std::abs(expected)));
        }
    }
    for (std::size_t i = 0; i < m; ++i) {
        CAPTURE(i);
        std::vector<double> adjoint(m, 0.0);
        adjoint[i] = 1.0;
        REQUIRE(sensitivity.SetAdjoint(adjoint).has_value());
        const auto vjp = Stereon::IntersectVjp(a, onA, b, onB, *met, sensitivity);
        REQUIRE(vjp.has_value());
        REQUIRE(vjp->GetStatus() == DerivativeStatus::Valid);
        const auto row = vjp->GetValues();
        REQUIRE(row.has_value());
        REQUIRE(row->size() == slots.size());
        for (std::size_t k = 0; k < slots.size(); ++k) {
            CAPTURE(k, slots[k].Name);
            REQUIRE(std::abs((*row)[k] - jacobian[k][i]) <=
                    1e-12 * (1.0 + std::abs(jacobian[k][i])));
        }
    }
}

} // namespace

/// The 36 ordered pairs, each in every binding of both curves.
TEST_CASE("sensitivity matrix: every ordered pair of plane curve types",
          "[intersect][linearization][planar][matrix]")
{
    const std::vector<Kind> kinds = Kinds();
    REQUIRE(kinds.size() == 6);
    for (const Kind& first : kinds) {
        for (const Kind& second : kinds) {
            DYNAMIC_SECTION(first.Name << " x " << second.Name)
            {
                CheckPair(first, second);
            }
        }
    }
}
