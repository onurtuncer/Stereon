// SPDX-FileCopyrightText: 2026 Onur Tuncer and Stereon contributors
// SPDX-License-Identifier: MPL-2.0
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

// ADR-0063, the family matrix of curve–surface sensitivities: every curve
// type with products (line, circle, ellipse, hyperbola, parabola, B-spline)
// against every surface type with bindings (plane, sphere, cylinder, cone,
// torus, ellipsoid, B-spline), 42 pairs, each on one fixed regular
// crossing, in every binding either operand has, frame turns included.
//
// Per pair and binding the forward product is held to an oracle that
// shares no code with it: the primal Intersect on the geometry moved by
// +-h and +-h/2, Richardson-extrapolated. The reverse product is held to
// the forward one's transpose, entry by entry, from unit seeds and unit
// adjoints. A pair without a usable derivative must be named in
// `Unsupported` with the status it reports; a pair that gains or loses
// support fails here until the table says so.
//
// The same for surface–surface branch points: the 49 ordered pairs of
// those surface types, the second placed through a point of the first at
// a steep angle, on the sample of the result's branches nearest that
// point. The oracle there is the tracked point's own definition, solved
// by Newton's method on the moved surfaces from Eval alone: on both
// surfaces and in the plane through the base point normal to the base
// branch. A pair whose primal Intersect fails closed on its fixture is
// named in `BranchRefusals`.

#include <catch2/catch_test_macros.hpp>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <numbers>
#include <optional>
#include <span>
#include <string>
#include <string_view>
#include <type_traits>
#include <utility>
#include <vector>

import Stereon.Intersect;

#include "Checks.hpp"

using IntersectTest::ctx;
using Stereon::Box2;
using Stereon::BranchSample;
using Stereon::BSplineCurve;
using Stereon::BSplineSurface;
using Stereon::Circle;
using Stereon::Cone;
using Stereon::ConicBinding;
using Stereon::ConicComponent;
using Stereon::CurveSurfaceIntersection;
using Stereon::CurveSurfacePoint;
using Stereon::Cylinder;
using Stereon::DerivativeStatus;
using Stereon::Ellipse;
using Stereon::Ellipsoid;
using Stereon::Hyperbola;
using Stereon::Interval;
using Stereon::Line;
using Stereon::LineBinding;
using Stereon::LineComponent;
using Stereon::Parabola;
using Stereon::ParameterId;
using Stereon::ParameterQuantity;
using Stereon::ParameterSet;
using Stereon::Plane;
using Stereon::Point2;
using Stereon::Point3;
using Stereon::PoleBinding;
using Stereon::PoleComponent;
using Stereon::SensitivityContext;
using Stereon::Sphere;
using Stereon::Surface;
using Stereon::SurfaceBinding;
using Stereon::SurfaceComponent;
using Stereon::SurfaceSurfaceIntersection;
using Stereon::Torus;
using Stereon::Vec3;

namespace {

constexpr std::size_t Values = Stereon::CurveSurfacePointValues;
constexpr double tau = 2.0 * std::numbers::pi;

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

/// A frame (x, y) turned by `angle` about its axis `axis`: 0 its x, 1 its
/// y, 2 the third, z as given.
void Turn(Vec3& x, Vec3& y, const Vec3& z, const int axis, const double angle)
{
    const Vec3 w = angle * (axis == 0 ? x : axis == 1 ? y : z);
    x = Rotated(x, w);
    y = Rotated(y, w);
}

/// One value a parameter moves: its quantity and what to call it.
struct Slot {
    ParameterQuantity Quantity;
    std::string Name;
};

// --- Curves -----------------------------------------------------------

/// The values a parameter can move on this geometry, in binding order.
std::vector<Slot> SlotsOf(const Line&)
{
    return {{ParameterQuantity::Length, "origin x"},    {ParameterQuantity::Length, "origin y"},
            {ParameterQuantity::Length, "origin z"},    {ParameterQuantity::Length, "direction x"},
            {ParameterQuantity::Length, "direction y"}, {ParameterQuantity::Length, "direction z"}};
}

/// One binding per parameter, in the order of the curve's slots.
std::vector<LineBinding> BindingsOf(const Line&, const std::span<const ParameterId> ids)
{
    std::vector<LineBinding> bindings;
    for (std::size_t k = 0; k < ids.size(); ++k) {
        bindings.push_back({ids[k], static_cast<LineComponent>(k)});
    }
    return bindings;
}

/// The geometry moved by d along its k-th slot.
void Move(Line& line, const std::size_t k, const double d)
{
    Vec3 step{};
    (k % 3 == 0 ? step.X : k % 3 == 1 ? step.Y : step.Z) = d;
    if (k < 3) {
        line.Origin = line.Origin + step;
    } else {
        line.Direction = line.Direction + step;
    }
}

/// The conic's components in the order of its parameters: the centre (a
/// parabola's vertex), what radii or focal length it has, its frame's turn.
template <typename C>
std::vector<ConicComponent> ConicComponents()
{
    std::vector<ConicComponent> c{ConicComponent::CenterX, ConicComponent::CenterY,
                                  ConicComponent::CenterZ};
    if constexpr (std::is_same_v<C, Circle>) {
        c.push_back(ConicComponent::Radius);
    } else if constexpr (std::is_same_v<C, Parabola>) {
        c.push_back(ConicComponent::FocalLength);
    } else {
        c.insert(c.end(), {ConicComponent::MajorRadius, ConicComponent::MinorRadius});
    }
    c.insert(c.end(),
             {ConicComponent::RotationX, ConicComponent::RotationY, ConicComponent::RotationZ});
    return c;
}

template <typename C>
concept Conic = std::is_same_v<C, Circle> || std::is_same_v<C, Ellipse> ||
                std::is_same_v<C, Hyperbola> || std::is_same_v<C, Parabola>;

/// The values a parameter can move on this geometry, in binding order.
template <Conic C>
std::vector<Slot> SlotsOf(const C&)
{
    std::vector<Slot> slots;
    for (const ConicComponent c : ConicComponents<C>()) {
        const bool turn = c >= ConicComponent::RotationX && c <= ConicComponent::RotationZ;
        slots.push_back({turn ? ParameterQuantity::Angle : ParameterQuantity::Length,
                         "conic component " + std::to_string(static_cast<int>(c))});
    }
    return slots;
}

/// One binding per parameter, in the order of the curve's slots.
template <Conic C>
std::vector<ConicBinding> BindingsOf(const C&, const std::span<const ParameterId> ids)
{
    std::vector<ConicBinding> bindings;
    const std::vector<ConicComponent> components = ConicComponents<C>();
    for (std::size_t k = 0; k < ids.size(); ++k) {
        bindings.push_back({ids[k], components[k]});
    }
    return bindings;
}

/// A conic's centre; a parabola's vertex.
template <Conic C>
Point3& CenterOf(C& conic)
{
    if constexpr (std::is_same_v<C, Parabola>) {
        return conic.Vertex;
    } else {
        return conic.Center;
    }
}

/// The geometry moved by d along its k-th slot.
template <Conic C>
void Move(C& conic, const std::size_t k, const double d)
{
    const ConicComponent component = ConicComponents<C>()[k];
    switch (component) {
    case ConicComponent::CenterX:
        CenterOf(conic).X += d;
        return;
    case ConicComponent::CenterY:
        CenterOf(conic).Y += d;
        return;
    case ConicComponent::CenterZ:
        CenterOf(conic).Z += d;
        return;
    case ConicComponent::RotationX:
    case ConicComponent::RotationY:
    case ConicComponent::RotationZ:
        Turn(conic.XAxis, conic.YAxis, Cross(conic.XAxis, conic.YAxis),
             static_cast<int>(component) - static_cast<int>(ConicComponent::RotationX), d);
        return;
    default:
        break;
    }
    if constexpr (std::is_same_v<C, Circle>) {
        conic.Radius += d;
    } else if constexpr (std::is_same_v<C, Parabola>) {
        conic.FocalLength += d;
    } else {
        (component == ConicComponent::MajorRadius ? conic.MajorRadius : conic.MinorRadius) += d;
    }
}

/// Four values per pole: x, y, z and the weight.
std::vector<Slot> PoleSlots(const std::size_t poles)
{
    std::vector<Slot> slots;
    for (std::size_t k = 0; k < 4 * poles; ++k) {
        slots.push_back({k % 4 == 3 ? ParameterQuantity::Dimensionless : ParameterQuantity::Length,
                         "pole " + std::to_string(k / 4) + " component " + std::to_string(k % 4)});
    }
    return slots;
}

/// The values a parameter can move on this geometry, in binding order.
std::vector<Slot> SlotsOf(const BSplineCurve& curve)
{
    return PoleSlots(curve.Poles.size());
}

/// One binding per parameter, in the order of the curve's slots.
std::vector<PoleBinding> BindingsOf(const BSplineCurve&, const std::span<const ParameterId> ids)
{
    std::vector<PoleBinding> bindings;
    for (std::size_t k = 0; k < ids.size(); ++k) {
        bindings.push_back({ids[k], k / 4, static_cast<PoleComponent>(k % 4)});
    }
    return bindings;
}

/// A spline's pole moved by d along slot k: a coordinate, or its weight.
template <typename G>
void MovePole(G& spline, const std::size_t k, const double d)
{
    Point3& pole = spline.Poles[k / 4];
    switch (k % 4) {
    case 0:
        pole.X += d;
        return;
    case 1:
        pole.Y += d;
        return;
    case 2:
        pole.Z += d;
        return;
    default:
        spline.Weights[k / 4] += d;
    }
}

/// The geometry moved by d along its k-th slot.
void Move(BSplineCurve& curve, const std::size_t k, const double d)
{
    MovePole(curve, k, d);
}

// --- Surfaces ---------------------------------------------------------

/// An analytic surface's components in the order of its parameters: the
/// origin, its radii, angle or semi-axes, then its frame's turn.
template <typename S>
std::vector<SurfaceComponent> SurfaceComponents()
{
    std::vector<SurfaceComponent> c{SurfaceComponent::OriginX, SurfaceComponent::OriginY,
                                    SurfaceComponent::OriginZ};
    if constexpr (std::is_same_v<S, Ellipsoid>) {
        c.insert(c.end(), {SurfaceComponent::SemiAxisA, SurfaceComponent::SemiAxisB,
                           SurfaceComponent::SemiAxisC});
    } else if constexpr (!std::is_same_v<S, Plane>) {
        c.push_back(SurfaceComponent::Radius);
    }
    if constexpr (std::is_same_v<S, Torus>) {
        c.push_back(SurfaceComponent::MinorRadius);
    }
    if constexpr (std::is_same_v<S, Cone>) {
        c.push_back(SurfaceComponent::SemiAngle);
    }
    c.insert(c.end(), {SurfaceComponent::RotationX, SurfaceComponent::RotationY,
                       SurfaceComponent::RotationZ});
    return c;
}

/// Whether a surface component is an Angle: a semi-angle or a frame turn.
bool IsAngle(const SurfaceComponent c)
{
    return c == SurfaceComponent::SemiAngle ||
           (c >= SurfaceComponent::RotationX && c <= SurfaceComponent::RotationZ);
}

template <typename S>
concept Analytic =
    std::is_same_v<S, Plane> || std::is_same_v<S, Sphere> || std::is_same_v<S, Cylinder> ||
    std::is_same_v<S, Cone> || std::is_same_v<S, Torus> || std::is_same_v<S, Ellipsoid>;

/// The values a parameter can move on this geometry, in binding order.
template <Analytic S>
std::vector<Slot> SlotsOf(const S&)
{
    std::vector<Slot> slots;
    for (const SurfaceComponent c : SurfaceComponents<S>()) {
        slots.push_back({IsAngle(c) ? ParameterQuantity::Angle : ParameterQuantity::Length,
                         "surface component " + std::to_string(static_cast<int>(c))});
    }
    return slots;
}

/// One surface binding per parameter, in the order of the surface's slots.
template <Analytic S>
std::vector<SurfaceBinding> SurfaceBindingsOf(const S&, const std::span<const ParameterId> ids)
{
    std::vector<SurfaceBinding> bindings;
    const std::vector<SurfaceComponent> components = SurfaceComponents<S>();
    for (std::size_t k = 0; k < ids.size(); ++k) {
        bindings.push_back({ids[k], components[k], 0});
    }
    return bindings;
}

/// An analytic surface's origin: its Origin or its Center.
template <Analytic S>
Point3& OriginOf(S& s)
{
    if constexpr (requires { s.Origin; }) {
        return s.Origin;
    } else {
        return s.Center;
    }
}

template <Analytic S>
void Resize(S& s, SurfaceComponent component, double d);

/// The geometry moved by d along its k-th slot.
template <Analytic S>
void Move(S& s, const std::size_t k, const double d)
{
    const SurfaceComponent component = SurfaceComponents<S>()[k];
    switch (component) {
    case SurfaceComponent::OriginX:
        OriginOf(s).X += d;
        return;
    case SurfaceComponent::OriginY:
        OriginOf(s).Y += d;
        return;
    case SurfaceComponent::OriginZ:
        OriginOf(s).Z += d;
        return;
    case SurfaceComponent::RotationX:
    case SurfaceComponent::RotationY:
    case SurfaceComponent::RotationZ: {
        Vec3 third = Cross(s.XAxis, s.YAxis);
        if constexpr (!std::is_same_v<S, Plane>) {
            third = Axis(s);
        }
        Turn(s.XAxis, s.YAxis, third,
             static_cast<int>(component) - static_cast<int>(SurfaceComponent::RotationX), d);
        return;
    }
    default:
        Resize(s, component, d);
    }
}

/// An analytic surface's radius, semi-angle or semi-axis moved by d.
template <Analytic S>
void Resize(S& s, const SurfaceComponent component, const double d)
{
    if constexpr (std::is_same_v<S, Sphere> || std::is_same_v<S, Cylinder>) {
        s.Radius += d;
    } else if constexpr (std::is_same_v<S, Cone>) {
        (component == SurfaceComponent::Radius ? s.Radius : s.SemiAngle) += d;
    } else if constexpr (std::is_same_v<S, Torus>) {
        (component == SurfaceComponent::Radius ? s.MajorRadius : s.MinorRadius) += d;
    } else if constexpr (std::is_same_v<S, Ellipsoid>) {
        (component == SurfaceComponent::SemiAxisA   ? s.A
         : component == SurfaceComponent::SemiAxisB ? s.B
                                                    : s.C) += d;
    }
}

/// The values a parameter can move on this geometry, in binding order.
std::vector<Slot> SlotsOf(const BSplineSurface& surface)
{
    return PoleSlots(surface.Poles.size());
}

/// One surface binding per parameter, in the order of the surface's slots.
std::vector<SurfaceBinding> SurfaceBindingsOf(const BSplineSurface&,
                                              const std::span<const ParameterId> ids)
{
    constexpr std::array components{SurfaceComponent::PoleX, SurfaceComponent::PoleY,
                                    SurfaceComponent::PoleZ, SurfaceComponent::PoleWeight};
    std::vector<SurfaceBinding> bindings;
    for (std::size_t k = 0; k < ids.size(); ++k) {
        bindings.push_back({ids[k], components[k % 4], k / 4});
    }
    return bindings;
}

/// The geometry moved by d along its k-th slot.
void Move(BSplineSurface& surface, const std::size_t k, const double d)
{
    MovePole(surface, k, d);
}

// --- Fixtures ---------------------------------------------------------

const Vec3 FrameX{2.0 / 3.0, 2.0 / 3.0, 1.0 / 3.0};
const Vec3 FrameY{-2.0 / 3.0, 1.0 / 3.0, 2.0 / 3.0};
const Point3 Base{0.25, -0.5, 0.75};

/// A surface of each type on a frame turned off the world's, and the
/// parameters of the point the curves are sent through.
struct PlaneCase {
    Plane Geometry{Base, FrameX, FrameY};
    Point2 At{0.3, -0.2};
};
struct SphereCase {
    Sphere Geometry{Base, 1.5, FrameX, FrameY, true};
    Point2 At{0.7, 0.4};
};
struct CylinderCase {
    Cylinder Geometry{Base, 1.25, FrameX, FrameY, true};
    Point2 At{0.7, 0.4};
};
struct ConeCase {
    Cone Geometry{Base, 1.0, 0.375, FrameX, FrameY, true};
    Point2 At{0.7, 0.5};
};
struct TorusCase {
    Torus Geometry{Base, 3.0, 0.75, FrameX, FrameY, true};
    Point2 At{0.7, 0.9};
};
struct EllipsoidCase {
    Ellipsoid Geometry{Base, 2.0, 1.5, 1.25, FrameX, FrameY, true};
    Point2 At{0.7, 0.4};
};

/// A rational biquadratic Bezier patch over [0, 2]^2 on that frame, with
/// a bump and uneven weights.
BSplineSurface Patch()
{
    const Vec3 z = Cross(FrameX, FrameY);
    const std::array<double, 9> height{0.0, 0.25, 0.0, 0.125, 0.75, 0.25, 0.0, 0.125, -0.125};
    const std::array<double, 9> weight{1.0, 1.25, 1.0, 0.75, 1.5, 1.0, 1.0, 0.875, 1.0};
    std::vector<Point3> poles;
    for (std::size_t i = 0; i < 3; ++i) {
        for (std::size_t j = 0; j < 3; ++j) {
            poles.push_back(Base + static_cast<double>(i) * FrameX +
                            static_cast<double>(j) * FrameY + height.at(3 * i + j) * z);
        }
    }
    const std::vector<double> knots{0.0, 0.0, 0.0, 1.0, 1.0, 1.0};
    const auto made =
        Stereon::MakeBSplineSurface(2, 2, knots, knots, poles, {weight.begin(), weight.end()});
    REQUIRE(made.has_value());
    return *made;
}

/// The frame of a curve sent through the surface at `at`: x along the
/// surface, lifted a little off the normal's plane, and y the normal, so
/// that a conic in it crosses the surface steeply near its angle zero.
struct Through {
    Point3 Point;
    Vec3 X;
    Vec3 Y;
};

/// The frame of curves through the surface's point at `at` (Through).
template <typename S>
Through ThroughOf(const S& surface, const Point2& at)
{
    const S& s = surface;
    const double h = 0x1p-20;
    const Vec3 su = (Eval(s, Point2{at.X + h, at.Y}) - Eval(s, Point2{at.X - h, at.Y})) / (2 * h);
    const Vec3 sv = (Eval(s, Point2{at.X, at.Y + h}) - Eval(s, Point2{at.X, at.Y - h})) / (2 * h);
    const Vec3 n = Normalized(Cross(su, sv));
    const Vec3 e = Normalized(su);
    return {Eval(s, at), Normalized(e + 0.25 * Cross(e, n)), n};
}

/// The curve of each type through the point: built about the origin, then
/// shifted so that its parameter `at` lands there.
template <typename C>
C ShiftedThrough(C curve, const double at, const Point3& point)
{
    const Vec3 shift = point - Eval(curve, at);
    if constexpr (std::is_same_v<C, Line>) {
        curve.Origin = curve.Origin + shift;
    } else if constexpr (std::is_same_v<C, BSplineCurve>) {
        for (Point3& pole : curve.Poles) {
            pole = pole + shift;
        }
    } else {
        CenterOf(curve) = CenterOf(curve) + shift;
    }
    return curve;
}

/// The curve of the tagged type through the frame's point (ShiftedThrough).
Line MakeCurve(const Through& f, const Line*)
{
    return ShiftedThrough(Line{Point3{}, f.Y + 0.375 * f.X}, 0.625, f.Point);
}
/// The curve of the tagged type through the frame's point (ShiftedThrough).
Circle MakeCurve(const Through& f, const Circle*)
{
    return ShiftedThrough(Circle{Point3{}, 0.5, f.X, f.Y}, 0.375, f.Point);
}
/// The curve of the tagged type through the frame's point (ShiftedThrough).
Ellipse MakeCurve(const Through& f, const Ellipse*)
{
    return ShiftedThrough(Ellipse{Point3{}, 0.75, 0.5, f.X, f.Y}, 0.375, f.Point);
}
/// The curve of the tagged type through the frame's point (ShiftedThrough).
Hyperbola MakeCurve(const Through& f, const Hyperbola*)
{
    return ShiftedThrough(Hyperbola{Point3{}, 0.75, 0.5, f.X, f.Y}, 0.25, f.Point);
}
/// The curve of the tagged type through the frame's point (ShiftedThrough).
Parabola MakeCurve(const Through& f, const Parabola*)
{
    return ShiftedThrough(Parabola{Point3{}, 0.5, f.X, f.Y}, 0.5, f.Point);
}
/// The curve of the tagged type through the frame's point (ShiftedThrough).
BSplineCurve MakeCurve(const Through& f, const BSplineCurve*)
{
    const Vec3 d = f.Y + 0.375 * f.X;
    const Vec3 side = Cross(f.X, f.Y);
    const std::vector<Point3> poles{Point3{} - 0.5 * d, Point3{} - 0.125 * d + 0.125 * side,
                                    Point3{} + 0.25 * d - 0.0625 * side, Point3{} + 0.5 * d};
    const auto made = Stereon::MakeBSplineCurve(3, {0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0}, poles,
                                                {1.0, 1.25, 0.75, 1.0});
    REQUIRE(made.has_value());
    return ShiftedThrough(*made, 0.45, f.Point);
}

/// The stretch an open conic is cut over; any other curve, its own domain.
template <typename C, typename S>
Stereon::Result<CurveSurfaceIntersection> Meet(const C& curve, const S& surface)
{
    const Surface s{surface};
    if constexpr (std::is_same_v<C, Hyperbola> || std::is_same_v<C, Parabola>) {
        return Intersect(Stereon::Curve{curve}, Interval{-0.25, 0.875}, s, Domain(s), ctx);
    } else {
        return Intersect(Stereon::Curve{curve}, s, ctx);
    }
}

// --- The matrix -------------------------------------------------------

/// The parameters of a pair, the curve's then the surface's, every
/// reference 1, and their bindings.
template <typename C, typename S>
struct Model {
    std::size_t CurveCount;
    std::vector<Slot> Slots;
    SensitivityContext Sensitivity{ParameterSet{}};
    decltype(BindingsOf(std::declval<C>(), {})) CurveBindings;
    std::vector<SurfaceBinding> SurfaceBindings;

    /// The pair's parameters and bindings, built from both operands' slots.
    Model(const C& curve, const S& surface)
        : CurveCount(SlotsOf(curve).size())
    {
        Slots = SlotsOf(curve);
        const std::vector<Slot> surfaceSlots = SlotsOf(surface);
        Slots.insert(Slots.end(), surfaceSlots.begin(), surfaceSlots.end());
        ParameterSet set;
        std::vector<ParameterId> ids;
        for (std::size_t k = 0; k < Slots.size(); ++k) {
            ids.push_back(*set.Add("p" + std::to_string(k), Slots[k].Quantity, 1.0));
        }
        Sensitivity = SensitivityContext(std::move(set));
        const std::span<const ParameterId> all{ids};
        CurveBindings = BindingsOf(curve, all.first(CurveCount));
        SurfaceBindings = SurfaceBindingsOf(surface, all.subspan(CurveCount));
    }
};

/// The pair moved by d along its parameter k.
template <typename C, typename S>
std::pair<C, S> Moved(C curve, S surface, const std::size_t curveCount, const std::size_t k,
                      const double d)
{
    if (k < curveCount) {
        Move(curve, k, d);
    } else {
        Move(surface, k - curveCount, d);
    }
    return {std::move(curve), std::move(surface)};
}

/// The points' values as the products lay them out: x, then t, u, v.
std::vector<double> ValuesOf(const CurveSurfaceIntersection& at)
{
    std::vector<double> values;
    for (const CurveSurfacePoint& p : at.Points) {
        values.insert(values.end(), {p.Position.X, p.Position.Y, p.Position.Z, p.Parameter,
                                     p.OnSurface.X, p.OnSurface.Y});
    }
    return values;
}

/// The primal points' rate along parameter k, by central differences at h
/// and h / 2, Richardson-extrapolated: fourth order, from Intersect alone.
/// Angles are compared modulo a turn.
template <typename C, typename S>
std::vector<double> PrimalRate(const C& curve, const S& surface, const std::size_t curveCount,
                               const std::size_t k, const std::size_t count)
{
    const auto difference = [&](const double h) {
        const auto [cp, sp] = Moved(curve, surface, curveCount, k, h);
        const auto [cm, sm] = Moved(curve, surface, curveCount, k, -h);
        const auto plus = Meet(cp, sp);
        const auto minus = Meet(cm, sm);
        INFO(IntersectTest::ErrorText(plus));
        INFO(IntersectTest::ErrorText(minus));
        REQUIRE(plus.has_value());
        REQUIRE(minus.has_value());
        const std::vector<double> a = ValuesOf(*plus);
        const std::vector<double> b = ValuesOf(*minus);
        REQUIRE(a.size() == count);
        REQUIRE(b.size() == count);
        std::vector<double> rate(count);
        for (std::size_t i = 0; i < count; ++i) {
            const bool parameter = i % Values >= 3;
            const double d = a[i] - b[i];
            rate[i] = (parameter ? std::remainder(d, tau) : d) / (2.0 * h);
        }
        return rate;
    };
    const double h = 0x1p-7;
    const std::vector<double> coarse = difference(h);
    const std::vector<double> fine = difference(0.5 * h);
    std::vector<double> rate(count);
    for (std::size_t i = 0; i < count; ++i) {
        rate[i] = (4.0 * fine[i] - coarse[i]) / 3.0;
    }
    return rate;
}

/// What a pair's products report in place of a usable derivative.
struct Refusal {
    std::string_view Curve;
    std::string_view Surface;
    DerivativeStatus Status;
};

/// The pairs without a usable derivative on a regular crossing, each with
/// the status its products report. Empty: every one of the 42 has both
/// products.
constexpr std::array<Refusal, 0> Unsupported{};

/// The status the pair is declared to report, or none.
std::optional<DerivativeStatus> RefusalOf(const std::string_view curve,
                                          const std::string_view surface)
{
    for (const Refusal& r : Unsupported) {
        if (r.Curve == curve && r.Surface == surface) {
            return r.Status;
        }
    }
    return std::nullopt;
}

/// One pair: its fixture answers on regular crossings, and its products
/// are the primal's rates and each other's transpose in every binding; or
/// it is a declared refusal and reports that status.
template <typename C, typename S>
void CheckPair(const std::string_view curveName, const std::string_view surfaceName,
               const S& surface, const Point2& at)
{
    CAPTURE(curveName, surfaceName);
    const C curve = MakeCurve(ThroughOf(surface, at), static_cast<const C*>(nullptr));
    const auto met = Meet(curve, surface);
    INFO(IntersectTest::ErrorText(met));
    REQUIRE(met.has_value());
    REQUIRE_FALSE(met->Points.empty());
    REQUIRE(met->Overlaps.empty());
    const Surface erased{surface};
    for (const CurveSurfacePoint& p : met->Points) {
        const auto lin = Stereon::Linearize(curve, erased, p);
        REQUIRE(lin.has_value());
        REQUIRE(lin->Status == DerivativeStatus::Valid);
        REQUIRE(lin->Conditioning >= 0.125);
    }
    Model<C, S> model(curve, surface);
    const std::size_t n = model.Slots.size();
    const std::size_t m = Values * met->Points.size();
    const auto forward = [&](const std::size_t k) {
        std::vector<double> seed(n, 0.0);
        seed[k] = 1.0;
        REQUIRE(model.Sensitivity.SetSeed(seed).has_value());
        return Stereon::IntersectJvp(curve, model.CurveBindings, erased, model.SurfaceBindings,
                                     *met, model.Sensitivity);
    };
    if (const std::optional<DerivativeStatus> refusal = RefusalOf(curveName, surfaceName)) {
        const auto jvp = forward(0);
        REQUIRE(jvp.has_value());
        REQUIRE(jvp->GetStatus() == *refusal);
        REQUIRE_FALSE(jvp->GetValues().has_value());
        return;
    }
    std::vector<std::vector<double>> jacobian;
    for (std::size_t k = 0; k < n; ++k) {
        CAPTURE(k, model.Slots[k].Name);
        const auto jvp = forward(k);
        INFO(IntersectTest::ErrorText(jvp));
        REQUIRE(jvp.has_value());
        REQUIRE(jvp->GetStatus() == DerivativeStatus::Valid);
        const auto values = jvp->GetValues();
        REQUIRE(values.has_value());
        REQUIRE(values->size() == m);
        jacobian.emplace_back(values->begin(), values->end());
        const std::vector<double> rate = PrimalRate(curve, surface, model.CurveCount, k, m);
        for (std::size_t i = 0; i < m; ++i) {
            CAPTURE(i, jacobian[k][i], rate[i]);
            REQUIRE(std::abs(jacobian[k][i] - rate[i]) <= 1e-6 * (1.0 + std::abs(rate[i])));
        }
    }
    for (std::size_t i = 0; i < m; ++i) {
        CAPTURE(i);
        std::vector<double> adjoint(m, 0.0);
        adjoint[i] = 1.0;
        REQUIRE(model.Sensitivity.SetAdjoint(adjoint).has_value());
        const auto vjp = Stereon::IntersectVjp(curve, model.CurveBindings, erased,
                                               model.SurfaceBindings, *met, model.Sensitivity);
        INFO(IntersectTest::ErrorText(vjp));
        REQUIRE(vjp.has_value());
        REQUIRE(vjp->GetStatus() == DerivativeStatus::Valid);
        const auto row = vjp->GetValues();
        REQUIRE(row.has_value());
        REQUIRE(row->size() == n);
        for (std::size_t k = 0; k < n; ++k) {
            CAPTURE(k, model.Slots[k].Name);
            REQUIRE(std::abs((*row)[k] - jacobian[k][i]) <=
                    1e-12 * (1.0 + std::abs(jacobian[k][i])));
        }
    }
}

/// One curve type against all seven surface types.
template <typename C>
void CheckCurve(const std::string_view name)
{
    DYNAMIC_SECTION(name << " x plane")
    {
        CheckPair<C>(name, "plane", PlaneCase{}.Geometry, PlaneCase{}.At);
    }
    DYNAMIC_SECTION(name << " x sphere")
    {
        CheckPair<C>(name, "sphere", SphereCase{}.Geometry, SphereCase{}.At);
    }
    DYNAMIC_SECTION(name << " x cylinder")
    {
        CheckPair<C>(name, "cylinder", CylinderCase{}.Geometry, CylinderCase{}.At);
    }
    DYNAMIC_SECTION(name << " x cone")
    {
        CheckPair<C>(name, "cone", ConeCase{}.Geometry, ConeCase{}.At);
    }
    DYNAMIC_SECTION(name << " x torus")
    {
        CheckPair<C>(name, "torus", TorusCase{}.Geometry, TorusCase{}.At);
    }
    DYNAMIC_SECTION(name << " x ellipsoid")
    {
        CheckPair<C>(name, "ellipsoid", EllipsoidCase{}.Geometry, EllipsoidCase{}.At);
    }
    DYNAMIC_SECTION(name << " x bspline")
    {
        CheckPair<C>(name, "bspline", Patch(), Point2{0.375, 0.625});
    }
}

// --- Surface–surface branch points ------------------------------------

constexpr std::size_t BranchValues = Stereon::BranchPointValues;

/// The second point of each surface type, where it is sent through the
/// first surface's point.
constexpr Point2 PlaneSecond{-0.375, 0.5};
constexpr Point2 SphereSecond{2.125, -0.25};
constexpr Point2 CylinderSecond{2.125, 0.625};
constexpr Point2 ConeSecond{2.125, 0.75};
constexpr Point2 TorusSecond{2.125, 2.0};
constexpr Point2 EllipsoidSecond{2.125, -0.25};
constexpr Point2 PatchSecond{0.625, 0.375};

/// The box a surface is cut over: the rulings of a cylinder or a cone
/// bounded, every other surface whole.
template <typename S>
Box2 BoxOf(const S&)
{
    if constexpr (std::is_same_v<S, Cylinder>) {
        return {Interval{0.0, tau}, Interval{-8.0, 8.0}};
    } else if constexpr (std::is_same_v<S, Cone>) {
        return {Interval{0.0, tau}, Interval{-2.0, 8.0}};
    } else {
        return Box2::Everything();
    }
}

/// The unit normal S_u x S_v at a point, by central differences of Eval.
template <typename S>
Vec3 NormalAt(const S& s, const Point2& at)
{
    const double h = 0x1p-20;
    const Vec3 su = (Eval(s, Point2{at.X + h, at.Y}) - Eval(s, Point2{at.X - h, at.Y})) / (2 * h);
    const Vec3 sv = (Eval(s, Point2{at.X, at.Y + h}) - Eval(s, Point2{at.X, at.Y - h})) / (2 * h);
    return Normalized(Cross(su, sv));
}

/// The surface moved rigidly so that its point at `at` lands on `point`
/// with its normal along `normal`, then spun about that normal.
template <typename S>
S PlacedThrough(S surface, const Point2& at, const Point3& point, const Vec3& normal)
{
    const Point3 q = Eval(surface, at);
    const Vec3 n0 = NormalAt(surface, at);
    const Vec3 axis = Cross(n0, normal);
    const Vec3 w =
        Length(axis) == 0.0 ? Vec3{} : std::atan2(Length(axis), Dot(n0, normal)) * Normalized(axis);
    const Vec3 spin = 0.6875 * normal;
    const auto turned = [&](const Vec3& v) { return Rotated(Rotated(v, w), spin); };
    if constexpr (std::is_same_v<S, BSplineSurface>) {
        for (Point3& pole : surface.Poles) {
            pole = point + turned(pole - q);
        }
    } else {
        OriginOf(surface) = point + turned(OriginOf(surface) - q);
        surface.XAxis = turned(surface.XAxis);
        surface.YAxis = turned(surface.YAxis);
    }
    return surface;
}

/// A 4 x 4 system by Gaussian elimination with partial pivoting.
std::array<double, 4> Solved(std::array<std::array<double, 4>, 4> a, std::array<double, 4> b)
{
    for (std::size_t c = 0; c < 4; ++c) {
        std::size_t pivot = c;
        for (std::size_t r = c + 1; r < 4; ++r) {
            if (std::abs(a[r][c]) > std::abs(a[pivot][c])) {
                pivot = r;
            }
        }
        std::swap(a[c], a[pivot]);
        std::swap(b[c], b[pivot]);
        REQUIRE(a[c][c] != 0.0);
        for (std::size_t r = c + 1; r < 4; ++r) {
            const double f = a[r][c] / a[c][c];
            for (std::size_t k = c; k < 4; ++k) {
                a[r][k] -= f * a[c][k];
            }
            b[r] -= f * b[c];
        }
    }
    std::array<double, 4> x{};
    for (std::size_t c = 4; c-- > 0;) {
        double sum = b[c];
        for (std::size_t k = c + 1; k < 4; ++k) {
            sum -= a[c][k] * x[k];
        }
        x[c] = sum / a[c][c];
    }
    return x;
}

/// The tracked point of two surfaces: on both, and in the plane through
/// `base` normal to `tangent`, by Newton's method from `start` with a
/// Jacobian of central differences of Eval. Its seven values as the
/// products lay them out: x, then u_A, v_A, u_B, v_B.
template <typename A, typename B>
std::array<double, 7> Tracked(const A& a, const B& b, const Point3& base, const Vec3& tangent,
                              std::array<double, 4> z)
{
    const auto residual = [&](const std::array<double, 4>& at) {
        const Point3 pa = Eval(a, Point2{at[0], at[1]});
        const Vec3 d = pa - Eval(b, Point2{at[2], at[3]});
        return std::array<double, 4>{d.X, d.Y, d.Z, Dot(tangent, pa - base)};
    };
    const auto norm = [](const std::array<double, 4>& f) {
        return std::abs(f[0]) + std::abs(f[1]) + std::abs(f[2]) + std::abs(f[3]);
    };
    for (int iteration = 0; iteration < 40 && norm(residual(z)) > 1e-14; ++iteration) {
        const double h = 0x1p-22;
        std::array<std::array<double, 4>, 4> jacobian{};
        for (std::size_t k = 0; k < 4; ++k) {
            std::array<double, 4> plus = z;
            std::array<double, 4> minus = z;
            plus[k] += h;
            minus[k] -= h;
            const std::array<double, 4> fp = residual(plus);
            const std::array<double, 4> fm = residual(minus);
            for (std::size_t r = 0; r < 4; ++r) {
                jacobian[r][k] = (fp[r] - fm[r]) / (2.0 * h);
            }
        }
        std::array<double, 4> f = residual(z);
        for (double& value : f) {
            value = -value;
        }
        const std::array<double, 4> step = Solved(jacobian, f);
        for (std::size_t k = 0; k < 4; ++k) {
            z[k] += step[k];
        }
    }
    REQUIRE(norm(residual(z)) <= 1e-12);
    const Point3 p = Eval(a, Point2{z[0], z[1]});
    return {p.X, p.Y, p.Z, z[0], z[1], z[2], z[3]};
}

/// The sample of the result's branches nearest a point, on 513 parameters
/// a branch, and its distance.
std::pair<BranchSample, double> NearestSample(const SurfaceSurfaceIntersection& result,
                                              const Point3& point)
{
    BranchSample best;
    double distance = std::numeric_limits<double>::infinity();
    for (std::size_t i = 0; i < result.Branches.size(); ++i) {
        // An unbounded branch, a line of two planes, is searched near its
        // parameter zero.
        const double lower = std::max(result.Branches[i].Range.GetLower(), -16.0);
        const double upper = std::min(result.Branches[i].Range.GetUpper(), 16.0);
        for (int k = 1; k < 512; ++k) {
            const double t = lower + (upper - lower) * (k / 512.0);
            const double d = Length(Eval(result.Branches[i].Curve3d, t) - point);
            if (d < distance) {
                distance = d;
                best = {i, t};
            }
        }
    }
    return {best, distance};
}

/// An ordered pair whose primal Intersect fails closed on its fixture, or
/// whose products report a status in place of a usable derivative.
struct BranchRefusal {
    std::string_view A;
    std::string_view B;
    /// Empty: the primal fails closed with IntersectionFailed.
    std::optional<DerivativeStatus> Status;
};

/// The ordered pairs without products on their fixture.
constexpr std::array<BranchRefusal, 0> BranchRefusals{};

/// The pair's entry in BranchRefusals, or none.
const BranchRefusal* BranchRefusalOf(const std::string_view a, const std::string_view b)
{
    const auto found = std::ranges::find_if(
        BranchRefusals, [&](const BranchRefusal& r) { return r.A == a && r.B == b; });
    return found == BranchRefusals.end() ? nullptr : &*found;
}

/// One ordered pair of surface types.
template <typename A, typename B>
void CheckBranchPair(const std::string_view nameA, const std::string_view nameB, const A& a,
                     const Point2& atA, const B& canonicalB, const Point2& atB)
{
    CAPTURE(nameA, nameB);
    const Through f = ThroughOf(a, atA);
    const B b = PlacedThrough(canonicalB, atB, f.Point, Normalized(f.X + 0.3125 * f.Y));
    const Surface erasedA{a};
    const Surface erasedB{b};
    // Two whole planes meet in an unbounded line, which Intersect does not
    // certify and which therefore has no derivative: both are cut over a
    // box. Against any other surface a plane is left whole.
    const bool planes = std::is_same_v<A, Plane> && std::is_same_v<B, Plane>;
    const Box2 square{Interval{-8.0, 8.0}, Interval{-8.0, 8.0}};
    const auto met =
        Intersect(erasedA, planes ? square : BoxOf(a), erasedB, planes ? square : BoxOf(b), ctx);
    const BranchRefusal* refusal = BranchRefusalOf(nameA, nameB);
    INFO(IntersectTest::ErrorText(met));
    if (refusal != nullptr && !refusal->Status) {
        REQUIRE_FALSE(met.has_value());
        REQUIRE(met.error().GetCode() == Stereon::ErrorCode::IntersectionFailed);
        return;
    }
    REQUIRE(met.has_value());
    REQUIRE(met->Overlaps.empty());
    const auto [sample, distance] = NearestSample(*met, f.Point);
    REQUIRE(distance <= 0.0625);
    const std::array<BranchSample, 1> samples{sample};
    CAPTURE(sample.Branch, sample.Parameter, met->Branches[sample.Branch].Range.GetLower(),
            met->Branches[sample.Branch].Range.GetUpper(), met->Branches.size());
    CAPTURE(met->Branches[sample.Branch].Bound,
            static_cast<int>(met->Branches[sample.Branch].Contact));

    std::vector<Slot> slots = SlotsOf(a);
    const std::size_t countA = slots.size();
    const std::vector<Slot> slotsB = SlotsOf(b);
    slots.insert(slots.end(), slotsB.begin(), slotsB.end());
    const std::size_t n = slots.size();
    ParameterSet set;
    std::vector<ParameterId> ids;
    for (std::size_t k = 0; k < n; ++k) {
        ids.push_back(*set.Add("p" + std::to_string(k), slots[k].Quantity, 1.0));
    }
    SensitivityContext sensitivity(std::move(set));
    const std::span<const ParameterId> all{ids};
    const std::vector<SurfaceBinding> bindingsA = SurfaceBindingsOf(a, all.first(countA));
    const std::vector<SurfaceBinding> bindingsB = SurfaceBindingsOf(b, all.subspan(countA));
    const auto forward = [&](const std::size_t k) {
        std::vector<double> seed(n, 0.0);
        seed[k] = 1.0;
        REQUIRE(sensitivity.SetSeed(seed).has_value());
        return Stereon::IntersectJvp(erasedA, bindingsA, erasedB, bindingsB, *met, samples,
                                     sensitivity);
    };
    if (refusal != nullptr) {
        const auto jvp = forward(0);
        REQUIRE(jvp.has_value());
        REQUIRE(jvp->GetStatus() == *refusal->Status);
        REQUIRE_FALSE(jvp->GetValues().has_value());
        return;
    }
    const auto lin = Stereon::Linearize(erasedA, erasedB, *met, sample);
    INFO(IntersectTest::ErrorText(lin));
    REQUIRE(lin.has_value());
    REQUIRE(lin->Status == DerivativeStatus::Valid);
    REQUIRE(lin->Conditioning >= 0.125);
    const std::array<double, 4> start{lin->OnA.X, lin->OnA.Y, lin->OnB.X, lin->OnB.Y};
    const auto rateOf = [&](const std::size_t k) {
        const auto difference = [&](const double h) {
            const auto [ap, bp] = Moved(a, b, countA, k, h);
            const auto [am, bm] = Moved(a, b, countA, k, -h);
            const std::array<double, 7> plus = Tracked(ap, bp, lin->Position, lin->Tangent, start);
            const std::array<double, 7> minus = Tracked(am, bm, lin->Position, lin->Tangent, start);
            std::array<double, 7> rate{};
            for (std::size_t i = 0; i < 7; ++i) {
                rate[i] = (plus[i] - minus[i]) / (2.0 * h);
            }
            return rate;
        };
        const double h = 0x1p-7;
        const std::array<double, 7> coarse = difference(h);
        const std::array<double, 7> fine = difference(0.5 * h);
        std::array<double, 7> rate{};
        for (std::size_t i = 0; i < 7; ++i) {
            rate[i] = (4.0 * fine[i] - coarse[i]) / 3.0;
        }
        return rate;
    };
    std::vector<std::vector<double>> jacobian;
    for (std::size_t k = 0; k < n; ++k) {
        CAPTURE(k, k < countA, slots[k].Name);
        const auto jvp = forward(k);
        INFO(IntersectTest::ErrorText(jvp));
        REQUIRE(jvp.has_value());
        REQUIRE(jvp->GetStatus() == DerivativeStatus::Valid);
        const auto values = jvp->GetValues();
        REQUIRE(values.has_value());
        REQUIRE(values->size() == BranchValues);
        jacobian.emplace_back(values->begin(), values->end());
        const std::array<double, 7> rate = rateOf(k);
        for (std::size_t i = 0; i < BranchValues; ++i) {
            CAPTURE(i, jacobian[k][i], rate[i]);
            REQUIRE(std::abs(jacobian[k][i] - rate[i]) <= 1e-6 * (1.0 + std::abs(rate[i])));
        }
    }
    for (std::size_t i = 0; i < BranchValues; ++i) {
        CAPTURE(i);
        std::vector<double> adjoint(BranchValues, 0.0);
        adjoint[i] = 1.0;
        REQUIRE(sensitivity.SetAdjoint(adjoint).has_value());
        const auto vjp = Stereon::IntersectVjp(erasedA, bindingsA, erasedB, bindingsB, *met,
                                               samples, sensitivity);
        INFO(IntersectTest::ErrorText(vjp));
        REQUIRE(vjp.has_value());
        REQUIRE(vjp->GetStatus() == DerivativeStatus::Valid);
        const auto row = vjp->GetValues();
        REQUIRE(row.has_value());
        REQUIRE(row->size() == n);
        for (std::size_t k = 0; k < n; ++k) {
            CAPTURE(k, slots[k].Name);
            REQUIRE(std::abs((*row)[k] - jacobian[k][i]) <=
                    1e-12 * (1.0 + std::abs(jacobian[k][i])));
        }
    }
}

/// One first surface type against all seven second ones.
template <typename A>
void CheckBranches(const std::string_view name, const A& a, const Point2& at)
{
    DYNAMIC_SECTION(name << " x plane")
    {
        CheckBranchPair(name, "plane", a, at, PlaneCase{}.Geometry, PlaneSecond);
    }
    DYNAMIC_SECTION(name << " x sphere")
    {
        CheckBranchPair(name, "sphere", a, at, SphereCase{}.Geometry, SphereSecond);
    }
    DYNAMIC_SECTION(name << " x cylinder")
    {
        CheckBranchPair(name, "cylinder", a, at, CylinderCase{}.Geometry, CylinderSecond);
    }
    DYNAMIC_SECTION(name << " x cone")
    {
        CheckBranchPair(name, "cone", a, at, ConeCase{}.Geometry, ConeSecond);
    }
    DYNAMIC_SECTION(name << " x torus")
    {
        CheckBranchPair(name, "torus", a, at, TorusCase{}.Geometry, TorusSecond);
    }
    DYNAMIC_SECTION(name << " x ellipsoid")
    {
        CheckBranchPair(name, "ellipsoid", a, at, EllipsoidCase{}.Geometry, EllipsoidSecond);
    }
    DYNAMIC_SECTION(name << " x bspline")
    {
        CheckBranchPair(name, "bspline", a, at, Patch(), PatchSecond);
    }
}

} // namespace

/// ADR-0063 family matrix, the line's row.
TEST_CASE("sensitivity matrix: a line against every surface type",
          "[intersect][linearization][matrix]")
{
    CheckCurve<Line>("line");
}

/// ADR-0063 family matrix, the circle's row.
TEST_CASE("sensitivity matrix: a circle against every surface type",
          "[intersect][linearization][matrix]")
{
    CheckCurve<Circle>("circle");
}

/// ADR-0063 family matrix, the ellipse's row.
TEST_CASE("sensitivity matrix: an ellipse against every surface type",
          "[intersect][linearization][matrix]")
{
    CheckCurve<Ellipse>("ellipse");
}

/// ADR-0063 family matrix, the hyperbola's row.
TEST_CASE("sensitivity matrix: a hyperbola against every surface type",
          "[intersect][linearization][matrix]")
{
    CheckCurve<Hyperbola>("hyperbola");
}

/// ADR-0063 family matrix, the parabola's row.
TEST_CASE("sensitivity matrix: a parabola against every surface type",
          "[intersect][linearization][matrix]")
{
    CheckCurve<Parabola>("parabola");
}

/// ADR-0063 family matrix, the B-spline curve's row.
TEST_CASE("sensitivity matrix: a B-spline curve against every surface type",
          "[intersect][linearization][matrix]")
{
    CheckCurve<BSplineCurve>("bspline");
}

/// ADR-0063 family matrix, branch points: a plane first.
TEST_CASE("sensitivity matrix: a plane's branches with every surface type",
          "[intersect][linearization][matrix][branch]")
{
    CheckBranches("plane", PlaneCase{}.Geometry, PlaneCase{}.At);
}

/// ADR-0063 family matrix, branch points: a sphere first.
TEST_CASE("sensitivity matrix: a sphere's branches with every surface type",
          "[intersect][linearization][matrix][branch]")
{
    CheckBranches("sphere", SphereCase{}.Geometry, SphereCase{}.At);
}

/// ADR-0063 family matrix, branch points: a cylinder first.
TEST_CASE("sensitivity matrix: a cylinder's branches with every surface type",
          "[intersect][linearization][matrix][branch]")
{
    CheckBranches("cylinder", CylinderCase{}.Geometry, CylinderCase{}.At);
}

/// ADR-0063 family matrix, branch points: a cone first.
TEST_CASE("sensitivity matrix: a cone's branches with every surface type",
          "[intersect][linearization][matrix][branch]")
{
    CheckBranches("cone", ConeCase{}.Geometry, ConeCase{}.At);
}

/// ADR-0063 family matrix, branch points: a torus first.
TEST_CASE("sensitivity matrix: a torus's branches with every surface type",
          "[intersect][linearization][matrix][branch]")
{
    CheckBranches("torus", TorusCase{}.Geometry, TorusCase{}.At);
}

/// ADR-0063 family matrix, branch points: an ellipsoid first.
TEST_CASE("sensitivity matrix: an ellipsoid's branches with every surface type",
          "[intersect][linearization][matrix][branch]")
{
    CheckBranches("ellipsoid", EllipsoidCase{}.Geometry, EllipsoidCase{}.At);
}

/// ADR-0063 family matrix, branch points: a B-spline surface first.
TEST_CASE("sensitivity matrix: a B-spline surface's branches with every surface type",
          "[intersect][linearization][matrix][branch]")
{
    CheckBranches("bspline", Patch(), Point2{0.375, 0.625});
}

/// Declared scope: two whole planes meet in an unbounded line, which
/// Intersect answers without a bound. An uncertified branch's point is not
/// established, so its products report Indeterminate and carry no values;
/// the same planes cut over boxes have both products (the matrix above).
TEST_CASE("sensitivity matrix: the unbounded line of two whole planes has no derivative",
          "[intersect][linearization][matrix][branch]")
{
    const Plane a = PlaneCase{}.Geometry;
    const Through f = ThroughOf(a, PlaneCase{}.At);
    const Plane b =
        PlacedThrough(PlaneCase{}.Geometry, PlaneSecond, f.Point, Normalized(f.X + 0.3125 * f.Y));
    const Surface erasedA{a};
    const Surface erasedB{b};
    const auto met = Intersect(erasedA, Box2::Everything(), erasedB, Box2::Everything(), ctx);
    INFO(IntersectTest::ErrorText(met));
    REQUIRE(met.has_value());
    REQUIRE(met->Branches.size() == 1);
    REQUIRE_FALSE(met->Branches[0].IsCertified());
    const std::array<BranchSample, 1> samples{BranchSample{0, 0.25}};
    const auto lin = Stereon::Linearize(erasedA, erasedB, *met, samples[0]);
    REQUIRE(lin.has_value());
    REQUIRE(lin->Status == DerivativeStatus::Indeterminate);
    ParameterSet set;
    const ParameterId id = *set.Add("height", ParameterQuantity::Length, 1.0);
    SensitivityContext sensitivity(std::move(set));
    const std::array<SurfaceBinding, 1> bindings{SurfaceBinding{id, SurfaceComponent::OriginZ, 0}};
    const std::array<double, 1> seed{1.0};
    REQUIRE(sensitivity.SetSeed(seed).has_value());
    const auto jvp =
        Stereon::IntersectJvp(erasedA, bindings, erasedB, {}, *met, samples, sensitivity);
    REQUIRE(jvp.has_value());
    REQUIRE(jvp->GetStatus() == DerivativeStatus::Indeterminate);
    REQUIRE_FALSE(jvp->GetValues().has_value());
    const std::array<double, BranchValues> adjoint{1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
    REQUIRE(sensitivity.SetAdjoint(adjoint).has_value());
    const auto vjp =
        Stereon::IntersectVjp(erasedA, bindings, erasedB, {}, *met, samples, sensitivity);
    REQUIRE(vjp.has_value());
    REQUIRE(vjp->GetStatus() == DerivativeStatus::Indeterminate);
    REQUIRE_FALSE(vjp->GetValues().has_value());
}
