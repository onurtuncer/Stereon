// SPDX-FileCopyrightText: 2026 Onur Tuncer and Stereon contributors
// SPDX-License-Identifier: MPL-2.0
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#include <memory>
#include <print>

import Stereon.Intersect;

using namespace Stereon;

namespace {

constexpr Vec3 X{1, 0, 0};
constexpr Vec3 Y{0, 1, 0};
constexpr Vec3 Z{0, 0, 1};

/// Each example deliberately passes one missing operand. Report its diagnostic
/// and check the category, so an unrelated failure cannot pass the example.
template <typename T>
bool MissingOperand(const Result<T>& result)
{
    if (result) {
        return false;
    }
    std::println("missing operand: {}", result.error().GetMessage());
    return result.error().GetCode() == ErrorCode::InvalidInput;
}

/// Two lines: a missing operand, apart, meeting at one point, and coincident
/// over a shared interval in the same direction.
bool CurveCurve(const Context& ctx)
{
    const Curve line{Line{Point3{}, X}};
    const auto separate = Intersect(line, Curve{Line{Point3{0, 1, 0}, X}}, ctx);
    const auto meeting = Intersect(line, Curve{Line{Point3{}, Y}}, ctx);
    const auto coincident = Intersect(line, line, ctx);

    // Coincident lines have a shared parameter interval and no isolated point.
    const bool missing = MissingOperand(Intersect(line, Curve{}, ctx));
    const bool disjoint = separate && separate->IsEmpty();
    const bool onePoint = meeting && meeting->Points.size() == 1 && meeting->Overlaps.empty();
    const bool sharedInterval = coincident && !coincident->IsEmpty() &&
                                coincident->Points.empty() && coincident->Overlaps.size() == 1 &&
                                coincident->Overlaps.front().SameDirection;
    return missing && disjoint && onePoint && sharedInterval;
}

/// A line against the unit sphere: a missing operand, apart, tangent at one
/// decided point, crossing at two, and a line lying in a plane as an overlap.
bool CurveSurface(const Context& ctx)
{
    const Surface sphere{Sphere{Point3{}, 1, X, Y}};
    const auto atHeight = [&](double z) {
        return Intersect(Curve{Line{Point3{0, 0, z}, X}}, sphere, ctx);
    };
    const auto separate = atHeight(2);
    const auto tangent = atHeight(1);
    const auto crossing = atHeight(0);
    const Curve line{Line{Point3{}, X}};
    const auto contained = Intersect(line, Surface{Plane{Point3{}, X, Y}}, ctx);

    const bool missing = MissingOperand(Intersect(Curve{}, sphere, ctx));
    const bool disjoint = separate && separate->IsEmpty();
    // Check Decided before relying on the point's contact classification.
    const auto decidedAs = [](const CurveSurfacePoint& point, ContactType contact) {
        return point.Decided && point.Contact == contact;
    };
    const bool touches = tangent && tangent->Points.size() == 1 &&
                         decidedAs(tangent->Points.front(), ContactType::Tangential);
    const bool crosses = crossing && crossing->Points.size() == 2 &&
                         decidedAs(crossing->Points[0], ContactType::Crossing) &&
                         decidedAs(crossing->Points[1], ContactType::Crossing);
    const bool liesInPlane = contained && !contained->IsEmpty() && contained->Points.empty() &&
                             contained->Overlaps.size() == 1;
    return missing && disjoint && touches && crosses && liesInPlane;
}

/// The xy plane: a missing operand, a parallel plane apart, a crossing plane
/// along one branch, a sphere touching at an isolated point, and itself
/// coincident over an exact shared area.
bool SurfaceSurface(const Context& ctx)
{
    const Surface xy{Plane{Point3{}, X, Y}};
    const auto separate = Intersect(xy, Surface{Plane{Point3{0, 0, 2}, X, Y}}, ctx);
    const auto crossing = Intersect(xy, Surface{Plane{Point3{}, Y, Z}}, ctx);
    const auto touching = Intersect(xy, Surface{Sphere{Point3{0, 0, 1}, 1, X, Y}}, ctx);
    const auto coincident = Intersect(xy, xy, ctx);

    // A plane can meet another surface at a point, along a branch, or over an area.
    const bool missing = MissingOperand(Intersect(xy, Surface{}, ctx));
    const bool disjoint = separate && separate->IsEmpty();
    const bool isolated = touching && touching->Points.size() == 1 && touching->Branches.empty();
    const bool crosses = crossing && crossing->Points.empty() && crossing->Branches.size() == 1 &&
                         crossing->Branches.front().Contact == ContactType::Crossing;
    const bool sharedArea = coincident && !coincident->IsEmpty() &&
                            coincident->Overlaps.size() == 1 &&
                            coincident->Overlaps.front().Evidence == CoincidenceEvidence::Exact;
    return missing && disjoint && isolated && crosses && sharedArea;
}

} // namespace

/// Runs the three workflows and fails unless each outcome is told apart as
/// expected.
int main()
{
    const auto ctx = Context::Default();
    const bool curves = CurveCurve(ctx);
    const bool mixed = CurveSurface(ctx);
    const bool surfaces = SurfaceSurface(ctx);
    std::println("curve-curve: {}, curve-surface: {}, surface-surface: {}", curves, mixed,
                 surfaces);
    return curves && mixed && surfaces ? 0 : 1;
}
