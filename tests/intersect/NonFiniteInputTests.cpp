// SPDX-FileCopyrightText: 2026 Onur Tuncer and Stereon contributors
// SPDX-License-Identifier: MPL-2.0
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

// Geometry with a value that is not finite is data from outside, so every
// public operation answers InvalidInput (ADR-0006). Each stored double of
// every built-in curve and surface is replaced in turn by a NaN and by both
// infinities, and every operation is asked with every partner. Before the
// check, surfaces came out "not intersecting", a rational curve of NaN
// poles was certified on a plane with the bound 0, a closest approach
// crashed and two conics did not return.

#include <catch2/catch_test_macros.hpp>

#include <cstddef>
#include <limits>
#include <vector>

import Stereon.Intersect;

using namespace Stereon;

namespace {

constexpr double infinity = std::numeric_limits<double>::infinity();
const std::vector<double> badValues{std::numeric_limits<double>::quiet_NaN(), infinity, -infinity};

const Context ctx;
const Vec3 x3{1.0, 0.0, 0.0};
const Vec3 y3{0.0, 1.0, 0.0};
const Vec3 z3{0.0, 0.0, 1.0};
const Vec2 x2{1.0, 0.0};
const Vec2 y2{0.0, 1.0};
const std::vector<double> bezier{0.0, 0.0, 0.0, 1.0, 1.0, 1.0};
const std::vector<double> linear{0.0, 0.0, 1.0, 1.0};

/// Appends the addresses of a point's or a vector's coordinates.
template <typename V>
void AddParts(std::vector<double*>& fields, V& v)
{
    fields.push_back(&v.X);
    fields.push_back(&v.Y);
    if constexpr (requires { v.Z; }) {
        fields.push_back(&v.Z);
    }
}

/// Appends a B-spline's poles, weights and knots; the weights are refused
/// by their own check, with the same code.
template <typename G>
void AddSpline(std::vector<double*>& fields, G& g)
{
    for (auto& pole : g.Poles) {
        AddParts(fields, pole);
    }
    const auto add = [&](std::vector<double>& list) {
        for (double& value : list) {
            fields.push_back(&value);
        }
    };
    add(g.Weights);
    if constexpr (requires { g.Knots; }) {
        add(g.Knots);
    } else {
        add(g.KnotsU);
        add(g.KnotsV);
    }
}

/// Appends the radii, lengths and angle a geometry has.
template <typename G>
void AddSizes(std::vector<double*>& fields, G& g)
{
    if constexpr (requires { g.Radius; }) {
        fields.push_back(&g.Radius);
    }
    if constexpr (requires { g.MajorRadius; }) {
        fields.insert(fields.end(), {&g.MajorRadius, &g.MinorRadius});
    }
    if constexpr (requires { g.FocalLength; }) {
        fields.push_back(&g.FocalLength);
    }
    if constexpr (requires { g.SemiAngle; }) {
        fields.push_back(&g.SemiAngle);
    }
    if constexpr (requires { g.A; }) {
        fields.insert(fields.end(), {&g.A, &g.B, &g.C});
    }
}

/// Appends the point a geometry stands on and its direction or its axes.
template <typename G>
void AddFrame(std::vector<double*>& fields, G& g)
{
    if constexpr (requires { g.Origin; }) {
        AddParts(fields, g.Origin);
    } else if constexpr (requires { g.Center; }) {
        AddParts(fields, g.Center);
    } else {
        AddParts(fields, g.Vertex);
    }
    if constexpr (requires { g.Direction; }) {
        AddParts(fields, g.Direction);
    } else {
        AddParts(fields, g.XAxis);
        AddParts(fields, g.YAxis);
    }
}

/// The addresses of every double a geometry stores.
template <typename G>
std::vector<double*> FieldsOf(G& g)
{
    std::vector<double*> fields;
    if constexpr (requires { g.Poles; }) {
        AddSpline(fields, g);
    } else {
        AddFrame(fields, g);
        AddSizes(fields, g);
    }
    return fields;
}

/// An operand: its geometry, a bounded domain, and its copies with one
/// value that is not finite.
template <typename E, typename D>
struct Operand {
    E Geometry;
    D Domain;
    std::vector<E> Broken;
};

/// The operand of a geometry, each stored double broken in turn.
template <typename E, typename D, typename G>
Operand<E, D> Make(const G& g, const D& domain)
{
    Operand<E, D> operand{E{g}, domain, {}};
    G copy = g;
    for (double* field : FieldsOf(copy)) {
        const double kept = *field;
        for (const double bad : badValues) {
            *field = bad;
            operand.Broken.push_back(E{copy});
        }
        *field = kept;
    }
    return operand;
}

const Interval window{-1.0, 1.0};
const Interval unit{0.0, 1.0};

/// One curve in space of every built-in type, and a rational B-spline.
std::vector<Operand<Curve, Interval>> Curves()
{
    const std::vector<Point3> poles{{-3.0, 0.0, 0.0}, {0.0, 4.0, 0.0}, {3.0, 0.0, 0.0}};
    const auto make = [](const auto& g, const Interval& d) { return Make<Curve>(g, d); };
    return {make(Line{{0.0, -1.0, 0.0}, y3}, window),
            make(Circle{{}, 2.0, x3, y3}, window),
            make(Ellipse{{}, 3.0, 2.0, x3, y3}, window),
            make(Hyperbola{{}, 1.0, 1.0, x3, y3}, window),
            make(Parabola{{}, 1.0, x3, y3}, window),
            make(BSplineCurve{2, bezier, poles, {}}, unit),
            make(BSplineCurve{2, bezier, poles, {1.0, 2.0, 1.0}}, unit)};
}

/// The same in the plane.
std::vector<Operand<Curve2d, Interval>> PlaneCurves()
{
    const std::vector<Point2> poles{{-3.0, 0.0}, {0.0, 4.0}, {3.0, 0.0}};
    const auto make = [](const auto& g, const Interval& d) { return Make<Curve2d>(g, d); };
    return {make(Line2d{{0.0, -1.0}, y2}, window),
            make(Circle2d{{}, 2.0, x2, y2}, window),
            make(Ellipse2d{{}, 3.0, 2.0, x2, y2}, window),
            make(Hyperbola2d{{}, 1.0, 1.0, x2, y2}, window),
            make(Parabola2d{{}, 1.0, x2, y2}, window),
            make(BSplineCurve2d{2, bezier, poles, {}}, unit),
            make(BSplineCurve2d{2, bezier, poles, {1.0, 2.0, 1.0}}, unit)};
}

/// The bilinear patch y = 1/2 over the unit square, rational when asked.
BSplineSurface Patch(const bool rational)
{
    return {1,
            1,
            linear,
            linear,
            {{-9.0, 0.5, -9.0}, {-9.0, 0.5, 9.0}, {9.0, 0.5, -9.0}, {9.0, 0.5, 9.0}},
            rational ? std::vector<double>(4, 1.0) : std::vector<double>{}};
}

/// One surface of every built-in type, and a rational patch.
std::vector<Operand<Surface, Box2>> Surfaces()
{
    const Box2 box{window, window};
    const auto make = [](const auto& g, const Box2& d) { return Make<Surface>(g, d); };
    return {
        make(Plane{{0.0, 0.5, 0.0}, x3, z3}, box), make(Cylinder{{}, 1.0, x3, y3}, box),
        make(Cone{{}, 1.0, 0.3, x3, y3}, box),     make(Sphere{{}, 1.0, x3, y3}, box),
        make(Torus{{}, 3.0, 1.0, x3, y3}, box),    make(Ellipsoid{{}, 1.0, 1.5, 2.0, x3, y3}, box),
        make(Patch(false), {unit, unit}),          make(Patch(true), {unit, unit})};
}

/// Whether a result is the error InvalidInput.
template <typename R>
bool Refused(const R& result)
{
    return !result.has_value() && result.error().GetCode() == ErrorCode::InvalidInput;
}

/// Asks `operation(a, domainA, b, domainB)` and the same over the whole
/// domains with every broken copy of each operand against each sound one.
template <typename A, typename B, typename F, typename W>
void CheckAll(const A& first, const B& second, F&& operation, W&& whole)
{
    std::size_t asked = 0;
    std::size_t wrong = 0;
    const auto count = [&](const bool refused) {
        ++asked;
        wrong += refused ? 0 : 1;
    };
    for (const auto& a : first) {
        for (const auto& b : second) {
            for (const auto& broken : a.Broken) {
                count(Refused(operation(broken, a.Domain, b.Geometry, b.Domain)));
                count(Refused(whole(broken, b.Geometry)));
            }
            for (const auto& broken : b.Broken) {
                count(Refused(operation(a.Geometry, a.Domain, broken, b.Domain)));
                count(Refused(whole(a.Geometry, broken)));
            }
        }
    }
    INFO("asked " << asked);
    CHECK(asked > 1000);
    CHECK(wrong == 0);
}

/// Intersect over the requested domains, and over the whole ones.
const auto intersect = [](const auto& a, const auto& domainA, const auto& b, const auto& domainB) {
    return Intersect(a, domainA, b, domainB, ctx);
};
const auto intersectWhole = [](const auto& a, const auto& b) { return Intersect(a, b, ctx); };

} // namespace

/// Curves in space and in the plane, every pair of types both ways.
TEST_CASE("curves with a value that is not finite are refused", "[intersect][nonfinite][adr-0006]")
{
    CheckAll(Curves(), Curves(), intersect, intersectWhole);
    CheckAll(PlaneCurves(), PlaneCurves(), intersect, intersectWhole);
}

/// A curve against a surface, either of them broken.
TEST_CASE("a curve or a surface with a value that is not finite is refused",
          "[intersect][nonfinite][adr-0006]")
{
    CheckAll(Curves(), Surfaces(), intersect, intersectWhole);
}

/// Surfaces, where a NaN came out as "no intersection".
TEST_CASE("surfaces with a value that is not finite are refused",
          "[intersect][nonfinite][adr-0006]")
{
    CheckAll(Surfaces(), Surfaces(), intersect, intersectWhole);
}

/// The closest approach supports lines, circles, ellipses and polynomial
/// B-splines; a NaN in a conic's axes crashed its search.
TEST_CASE("a closest approach of curves that are not finite is refused",
          "[intersect][nonfinite][adr-0006]")
{
    std::vector<Operand<Curve, Interval>> curves = Curves();
    curves.pop_back();                                    // the rational B-spline
    curves.erase(curves.begin() + 3, curves.begin() + 5); // the hyperbola and the parabola
    CheckAll(
        curves, curves,
        [](const Curve& a, const Interval& domainA, const Curve& b, const Interval& domainB) {
            return ClosestApproach(a, domainA, b, domainB, ctx);
        },
        [](const Curve& a, const Curve& b) { return ClosestApproach(a, b, ctx); });
}

/// The check refuses nothing finite, however large, and no empty handle.
TEST_CASE("finite geometry passes the check", "[intersect][nonfinite]")
{
    const double largest = std::numeric_limits<double>::max();
    for (const auto& c : Curves()) {
        CHECK(Stereon::Detail::HasFiniteData(c.Geometry));
    }
    for (const auto& c : PlaneCurves()) {
        CHECK(Stereon::Detail::HasFiniteData(c.Geometry));
    }
    for (const auto& s : Surfaces()) {
        CHECK(Stereon::Detail::HasFiniteData(s.Geometry));
    }
    CHECK(Stereon::Detail::HasFiniteData(Curve{Line{{largest, -largest, 0.0}, y3}}));
    CHECK(Stereon::Detail::HasFiniteData(Curve{}));
    CHECK(Stereon::Detail::HasFiniteData(Surface{}));
    CHECK(Intersect(Curves()[0].Geometry, window, Surfaces()[0].Geometry, {window, window}, ctx)
              .has_value());
}
