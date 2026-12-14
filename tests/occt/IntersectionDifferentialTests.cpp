// SPDX-FileCopyrightText: 2026 Onur Tuncer and Stereon contributors
// SPDX-License-Identifier: MPL-2.0
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

// Differential tests of the analytic surface intersections (the Boolean
// prototype's M3, and v0.2's remaining pairs of planes, cylinders, cones,
// spheres and tori against GeomAPI_IntSS at the end) against OpenCASCADE's
// IntAna_QuadQuadGeo, the same closed
// forms by another hand: for each plane–plane, plane–cylinder and parallel
// cylinder–cylinder configuration the two kernels must agree on the kind of
// result and, where there are curves, every point of Stereon's branches
// must lie on one of OCCT's. Cylinders with skew axes (M3b) are compared
// with IntAna_IntQuadQuad's traces of the quartic, both ways: every sample
// of Stereon's branches lies on OCCT's curves and every sample of OCCT's
// curves lies on Stereon's branches.
//
// OCCT is LGPL-2.1 and linked only into this test (ADR-0008); build it with
// tools/occt/build_occt.sh and configure with -DSTEREON_WITH_OCCT=ON.

#include "Json.hpp"
#include <ElCLib.hxx>
#include <Extrema_LocateExtCC.hxx>
#include <Extrema_POnCurv.hxx>
#include <GeomAPI_IntCS.hxx>
#include <GeomAPI_IntSS.hxx>
#include <GeomAPI_ProjectPointOnCurve.hxx>
#include <GeomAdaptor_Curve.hxx>
#include <Geom_BSplineCurve.hxx>
#include <Geom_BSplineSurface.hxx>
#include <Geom_Circle.hxx>
#include <Geom_ConicalSurface.hxx>
#include <Geom_CylindricalSurface.hxx>
#include <Geom_Ellipse.hxx>
#include <Geom_Hyperbola.hxx>
#include <Geom_Line.hxx>
#include <Geom_Parabola.hxx>
#include <Geom_Plane.hxx>
#include <Geom_SphericalSurface.hxx>
#include <Geom_ToroidalSurface.hxx>
#include <Geom_TrimmedCurve.hxx>
#include <IntAna_Curve.hxx>
#include <IntAna_IntConicQuad.hxx>
#include <IntAna_IntQuadQuad.hxx>
#include <IntAna_QuadQuadGeo.hxx>
#include <IntAna_Quadric.hxx>
#include <IntAna_ResultType.hxx>
#include <NCollection_Array1.hxx>
#include <NCollection_Array2.hxx>
#include <Precision.hxx>
#include <Standard_Failure.hxx>
#include <gp_Ax2.hxx>
#include <gp_Ax3.hxx>
#include <gp_Circ.hxx>
#include <gp_Cone.hxx>
#include <gp_Cylinder.hxx>
#include <gp_Dir.hxx>
#include <gp_Elips.hxx>
#include <gp_Lin.hxx>
#include <gp_Pln.hxx>
#include <gp_Pnt.hxx>
#include <gp_Sphere.hxx>

#include <catch2/catch_test_macros.hpp>

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <filesystem>
#include <limits>
#include <numbers>
#include <string>
#include <string_view>
#include <vector>

import Stereon.Intersect;

#include "CurveCorpus.hpp"
#include "OcctConversion.hpp"

using Stereon::Curve;
using Stereon::Cylinder;
using Stereon::Line;
using Stereon::Plane;
using Stereon::Point3;
using Stereon::Sphere;
using Stereon::Surface;
using Stereon::Vec3;

namespace {

using StereonTest::ToOcct;

const Stereon::Context ctx = Stereon::Context::Default();

gp_Dir ToDir(const Vec3& v)
{
    return gp_Dir(v.X, v.Y, v.Z);
}

gp_Pln ToOcct(const Plane& plane)
{
    return gp_Pln(
        gp_Ax3(ToOcct(plane.Origin), ToDir(Cross(plane.XAxis, plane.YAxis)), ToDir(plane.XAxis)));
}

gp_Cylinder ToOcct(const Cylinder& cylinder)
{
    return gp_Cylinder(
        gp_Ax3(ToOcct(cylinder.Origin), ToDir(Axis(cylinder)), ToDir(cylinder.XAxis)),
        cylinder.Radius);
}

/// The distance from p to the nearest of OCCT's result curves.
gp_Lin ToOcct(const Line& line)
{
    return gp_Lin(ToOcct(line.Origin), ToDir(line.Direction));
}

gp_Sphere ToOcct(const Sphere& sphere)
{
    return gp_Sphere(gp_Ax3(ToOcct(sphere.Center), ToDir(Axis(sphere)), ToDir(sphere.XAxis)),
                     sphere.Radius);
}

/// Stereon's line against the surface, and OCCT's IntAna_IntConicQuad on
/// the same line and quadric: the same count, every point within `within`
/// of one of OCCT's, and the parameter along the unit direction the same.
template <typename S>
void RequireAgreesWithConicQuad(const Line& line, const S& surface, const double within)
{
    const auto ours = Intersect(Curve{line}, Surface{surface}, ctx);
    REQUIRE(ours.has_value());
    const IntAna_Quadric quadric(ToOcct(surface));
    const IntAna_IntConicQuad occt(ToOcct(line), quadric);
    REQUIRE(occt.IsDone());
    REQUIRE_FALSE(occt.IsInQuadric());
    REQUIRE(ours->Overlaps.empty());
    REQUIRE(static_cast<int>(ours->Points.size()) == occt.NbPoints());
    const double speed = Length(line.Direction);
    for (const Stereon::CurveSurfacePoint& p : ours->Points) {
        // OCCT's points come in its own order: find the one that matches
        // first, then compare the parameters of that pair only.
        double nearest = std::numeric_limits<double>::infinity();
        int match = 0;
        for (int i = 1; i <= occt.NbPoints(); ++i) {
            const double apart = occt.Point(i).Distance(ToOcct(p.Position));
            if (apart < nearest) {
                nearest = apart;
                match = i;
            }
        }
        REQUIRE(nearest <= within);
        REQUIRE(std::abs(p.Parameter * speed - occt.ParamOnConic(match)) <= within);
    }
}

double DistanceToResult(const IntAna_QuadQuadGeo& occt, const Point3& p)
{
    double nearest = std::numeric_limits<double>::infinity();
    for (int i = 1; i <= occt.NbSolutions(); ++i) {
        switch (occt.TypeInter()) {
        case IntAna_Line:
            nearest = std::min(nearest, occt.Line(i).Distance(ToOcct(p)));
            break;
        case IntAna_Circle:
            nearest = std::min(nearest, occt.Circle(i).Distance(ToOcct(p)));
            break;
        case IntAna_Ellipse: {
            GeomAPI_ProjectPointOnCurve projection(ToOcct(p), new Geom_Ellipse(occt.Ellipse(i)));
            nearest = std::min(nearest, projection.LowerDistance());
            break;
        }
        default:
            break;
        }
    }
    return nearest;
}

/// Every sample of every branch lies on one of OCCT's curves.
void RequireOnOcct(const Stereon::SurfaceSurfaceIntersection& result,
                   const IntAna_QuadQuadGeo& occt, const double tolerance)
{
    REQUIRE(occt.IsDone());
    for (const Stereon::IntersectionBranch& branch : result.Branches) {
        const double lower = std::isinf(branch.Range.GetLower()) ? -7.0 : branch.Range.GetLower();
        const double upper = std::isinf(branch.Range.GetUpper()) ? 7.0 : branch.Range.GetUpper();
        for (int k = 0; k <= 40; ++k) {
            const double t = lower + (upper - lower) * k / 40.0;
            REQUIRE(DistanceToResult(occt, Eval(branch.Curve3d, t)) <= tolerance);
        }
    }
}

const Plane xy{Point3{}, Vec3{1.0, 0.0, 0.0}, Vec3{0.0, 1.0, 0.0}};
const Cylinder aboutZ{Point3{}, 5.0, Vec3{1.0, 0.0, 0.0}, Vec3{0.0, 1.0, 0.0}, true};
const Cylinder aboutX{Point3{}, 5.0, Vec3{0.0, 1.0, 0.0}, Vec3{0.0, 0.0, 1.0}, true};

Plane Tilted(const Point3& origin, const Vec3& normal)
{
    const Vec3 n = Normalized(normal);
    const Vec3 seed = std::abs(n.X) < 0.9 ? Vec3{1.0, 0.0, 0.0} : Vec3{0.0, 1.0, 0.0};
    const Vec3 x = Normalized(Cross(seed, n));
    return Plane{origin, x, Cross(n, x)};
}

} // namespace

TEST_CASE("lines against planes, spheres and cylinders agree with IntAna_IntConicQuad",
          "[occt][intersect]")
{
    // Generic lines, away from tangency and from parallel, where OCCT's
    // tolerances cannot change the count; the surfaces off the axes.
    const Plane plane{Point3{1.0, -2.0, 0.5}, Normalized(Vec3{1.0, 1.0, 0.0}), Vec3{0.0, 0.0, 1.0}};
    const Sphere sphere{Point3{2.0, 1.0, -1.0}, 1.5, Vec3{1.0, 0.0, 0.0}, Vec3{0.0, 1.0, 0.0}};
    const Cylinder cylinder{Point3{-1.0, 0.5, 2.0}, 2.0, Normalized(Vec3{1.0, 1.0, 0.0}),
                            Vec3{0.0, 0.0, 1.0}};
    for (int k = 0; k < 24; ++k) {
        const double a = static_cast<double>(k) / 24.0 * 2.0 * std::numbers::pi;
        // Through a point near each surface's centre, so the quadrics are
        // crossed twice and the plane once.
        const Vec3 direction{std::cos(a) + 0.3, std::sin(a) - 0.2, 0.7 - 0.05 * k};
        const Point3 through{1.5 + 0.25 * std::sin(3.0 * a), 0.5 + 0.25 * std::cos(2.0 * a),
                             0.5 + 0.1 * k / 24.0};
        const Line line{through - 4.0 * direction, direction};
        RequireAgreesWithConicQuad(line, plane, 1e-9);
        RequireAgreesWithConicQuad(line, sphere, 1e-9);
        RequireAgreesWithConicQuad(line, cylinder, 1e-9);
    }
}

TEST_CASE("plane-plane intersections agree with OCCT", "[occt][intersect]")
{
    const Plane tilted = Tilted(Point3{1.0, 2.0, 3.0}, Vec3{1.0, 1.0, 2.0});
    const auto line = Intersect(Surface(xy), Surface(tilted), ctx);
    REQUIRE(line->Branches.size() == 1);
    const IntAna_QuadQuadGeo occtLine(ToOcct(xy), ToOcct(tilted), Precision::Angular(),
                                      Precision::Confusion());
    REQUIRE(occtLine.TypeInter() == IntAna_Line);
    RequireOnOcct(*line, occtLine, 1e-9);

    const Plane lifted{Point3{0.0, 0.0, 2.0}, Vec3{1.0, 0.0, 0.0}, Vec3{0.0, 1.0, 0.0}};
    REQUIRE(Intersect(Surface(xy), Surface(lifted), ctx)->IsEmpty());
    REQUIRE(
        IntAna_QuadQuadGeo(ToOcct(xy), ToOcct(lifted), Precision::Angular(), Precision::Confusion())
            .TypeInter() == IntAna_Empty);

    const Plane same{Point3{3.0, 4.0, 0.0}, Vec3{0.0, 1.0, 0.0}, Vec3{-1.0, 0.0, 0.0}};
    REQUIRE(Intersect(Surface(xy), Surface(same), ctx)->Overlaps.size() == 1);
    REQUIRE(
        IntAna_QuadQuadGeo(ToOcct(xy), ToOcct(same), Precision::Angular(), Precision::Confusion())
            .TypeInter() == IntAna_Same);
}

TEST_CASE("plane-cylinder intersections agree with OCCT", "[occt][intersect]")
{
    struct Case {
        Plane Cut;
        Cylinder Body;
        IntAna_ResultType Type;
        std::size_t Branches;
    };
    const std::vector<Case> cases{
        {Plane{Point3{0.0, 0.0, 3.0}, Vec3{1.0, 0.0, 0.0}, Vec3{0.0, 1.0, 0.0}}, aboutZ,
         IntAna_Circle, 1},
        {Tilted(Point3{0.0, 1.0, 0.0}, Vec3{0.0, 1.0, 1.0}), aboutZ, IntAna_Ellipse, 1},
        {Tilted(Point3{2.0, 0.0, 1.0}, Vec3{1.0, 0.0, 3.0}), aboutZ, IntAna_Ellipse, 1},
        {Plane{Point3{0.0, 0.0, 2.0}, Vec3{1.0, 0.0, 0.0}, Vec3{0.0, 1.0, 0.0}}, aboutX,
         IntAna_Line, 2},
        {Plane{Point3{0.0, 0.0, 5.0}, Vec3{1.0, 0.0, 0.0}, Vec3{0.0, 1.0, 0.0}}, aboutX,
         IntAna_Line, 1},
        {Plane{Point3{0.0, 0.0, 6.0}, Vec3{1.0, 0.0, 0.0}, Vec3{0.0, 1.0, 0.0}}, aboutX,
         IntAna_Empty, 0},
    };
    for (const Case& c : cases) {
        const auto result = Intersect(Surface(c.Cut), Surface(c.Body), ctx);
        REQUIRE(result.has_value());
        REQUIRE(result->Branches.size() == c.Branches);
        const IntAna_QuadQuadGeo occt(ToOcct(c.Cut), ToOcct(c.Body), Precision::Angular(),
                                      Precision::Confusion());
        REQUIRE(occt.TypeInter() == c.Type);
        REQUIRE(static_cast<std::size_t>(std::max(occt.NbSolutions(), 0)) == c.Branches);
        RequireOnOcct(*result, occt, 1e-9);
    }
}

TEST_CASE("parallel cylinder-cylinder intersections agree with OCCT", "[occt][intersect]")
{
    struct Case {
        Cylinder Other;
        IntAna_ResultType Type;
        std::size_t Branches;
    };
    const Cylinder a{Point3{}, 3.0, Vec3{1.0, 0.0, 0.0}, Vec3{0.0, 1.0, 0.0}, true};
    const std::vector<Case> cases{
        {Cylinder{Point3{5.0, 0.0, 0.0}, 3.0, Vec3{1.0, 0.0, 0.0}, Vec3{0.0, 1.0, 0.0}, true},
         IntAna_Line, 2},
        {Cylinder{Point3{6.0, 0.0, 0.0}, 3.0, Vec3{1.0, 0.0, 0.0}, Vec3{0.0, 1.0, 0.0}, true},
         IntAna_Line, 1},
        {Cylinder{Point3{1.0, 0.0, 0.0}, 2.0, Vec3{1.0, 0.0, 0.0}, Vec3{0.0, 1.0, 0.0}, true},
         IntAna_Line, 1},
        {Cylinder{Point3{10.0, 0.0, 0.0}, 3.0, Vec3{1.0, 0.0, 0.0}, Vec3{0.0, 1.0, 0.0}, true},
         IntAna_Empty, 0},
        {Cylinder{Point3{0.0, 0.0, 9.0}, 3.0, Vec3{1.0, 0.0, 0.0}, Vec3{0.0, -1.0, 0.0}, true},
         IntAna_Same, 0},
    };
    for (const Case& c : cases) {
        const auto result = Intersect(Surface(a), Surface(c.Other), ctx);
        REQUIRE(result.has_value());
        REQUIRE(result->Branches.size() == c.Branches);
        REQUIRE(result->Overlaps.empty() == (c.Type != IntAna_Same));
        const IntAna_QuadQuadGeo occt(ToOcct(a), ToOcct(c.Other), Precision::Confusion());
        REQUIRE(occt.TypeInter() == c.Type);
        RequireOnOcct(*result, occt, 1e-9);
    }
}

namespace {

/// The nearest of the points to p.
double DistanceToNearest(const std::vector<Point3>& points, const Point3& p)
{
    double nearest = std::numeric_limits<double>::infinity();
    for (const Point3& q : points) {
        nearest = std::min(nearest, Distance(p, q));
    }
    return nearest;
}

/// Samples of every branch of Stereon's result.
std::vector<Point3> SamplesOf(const Stereon::SurfaceSurfaceIntersection& result, const int count)
{
    std::vector<Point3> points;
    for (const Stereon::IntersectionBranch& branch : result.Branches) {
        for (int k = 0; k <= count; ++k) {
            const double t = branch.Range.GetLower() +
                             (branch.Range.GetUpper() - branch.Range.GetLower()) * k / count;
            points.push_back(Eval(branch.Curve3d, t));
        }
    }
    return points;
}

/// Samples of every curve OCCT traces for the quartic of two cylinders,
/// with the largest gap between neighbours along a curve: a point within
/// that gap of the nearest sample is on the curve to that accuracy.
struct OcctTrace {
    std::vector<Point3> Points;
    double Gap = 0.0;
};

OcctTrace OcctQuarticSamples(const Cylinder& a, const Cylinder& b, const int count)
{
    const IntAna_IntQuadQuad occt(ToOcct(a), IntAna_Quadric(ToOcct(b)), Precision::Confusion());
    REQUIRE(occt.IsDone());
    REQUIRE_FALSE(occt.IdenticalElements());
    OcctTrace trace;
    for (int i = 1; i <= occt.NbCurve(); ++i) {
        IntAna_Curve curve = occt.Curve(i);
        double first = 0.0;
        double last = 0.0;
        curve.Domain(first, last);
        for (int k = 0; k <= count; ++k) {
            const gp_Pnt p = curve.Value(first + (last - first) * k / count);
            const Point3 point{p.X(), p.Y(), p.Z()};
            if (k > 0) {
                trace.Gap = std::max(trace.Gap, Distance(point, trace.Points.back()));
            }
            trace.Points.push_back(point);
        }
    }
    return trace;
}

/// Refine the reference sampling itself until its spatial gap is small
/// enough. Uniform parameter spacing need not imply uniform spatial spacing,
/// particularly next to a quartic's folds. Keep a finite work budget.
OcctTrace RefinedOcctQuarticSamples(const Cylinder& a, const Cylinder& b)
{
    constexpr int InitialCount = 4000;
    constexpr int MaxCount = 64000;
    constexpr double MaxGap = 0.1;
    for (int count = InitialCount;; count *= 2) {
        OcctTrace trace = OcctQuarticSamples(a, b, count);
        REQUIRE_FALSE(trace.Points.empty());
        if (trace.Gap < MaxGap) {
            return trace;
        }
        INFO("OCCT reference sampling count " << count << ", gap " << trace.Gap);
        REQUIRE(count < MaxCount);
    }
}

/// The distance from p to the nearest of Stereon's branches, by the global
/// projection onto their B-spline curves.
double DistanceToBranches(const Stereon::SurfaceSurfaceIntersection& result, const Point3& p)
{
    double nearest = std::numeric_limits<double>::infinity();
    for (const Stereon::IntersectionBranch& branch : result.Branches) {
        const auto* curve = branch.Curve3d.Target<Stereon::BSplineCurve>();
        REQUIRE(curve != nullptr);
        nearest = std::min(nearest, Distance(p, Eval(*curve, Project(*curve, p))));
    }
    return nearest;
}

} // namespace

TEST_CASE("skew cylinder-cylinder intersections agree with OCCT", "[occt][intersect]")
{
    const Cylinder a{Point3{}, 3.0, Vec3{1.0, 0.0, 0.0}, Vec3{0.0, 1.0, 0.0}, true};
    const auto alongX = [](const Point3& through, const double radius) {
        return Cylinder{through, radius, Vec3{0.0, 1.0, 0.0}, Vec3{0.0, 0.0, 1.0}, true};
    };
    const std::vector<Cylinder> others{
        alongX(Point3{0.0, 4.0, 0.0}, 2.0), // one loop
        alongX(Point3{0.0, 1.0, 0.0}, 1.0), // two loops, B through A
        alongX(Point3{}, 2.0),              // meeting axes, two loops
        Cylinder{Point3{1.0, 2.0, 0.5}, 2.5, Vec3{0.0, 0.6, 0.8}, Vec3{0.0, -0.8, 0.6}, true},
    };
    for (const Cylinder& other : others) {
        for (const auto& [first, second] : {std::pair{a, other}, std::pair{other, a}}) {
            const auto result = Intersect(Surface(first), Surface(second), ctx);
            INFO("first radius " << first.Radius << ", second radius " << second.Radius);
            INFO("second origin x " << second.Origin.X);
            INFO("second origin y " << second.Origin.Y);
            INFO("second origin z " << second.Origin.Z);
            if (!result) {
                INFO(result.error().GetMessage());
            }
            REQUIRE(result.has_value());
            REQUIRE_FALSE(result->Branches.empty());
            // Stereon's samples lie within a sample gap of OCCT's traces,
            // and OCCT's samples lie on Stereon's branches to the certified
            // bound (within the resolution) plus OCCT's own accuracy.
            const OcctTrace occt = RefinedOcctQuarticSamples(first, second);
            REQUIRE_FALSE(occt.Points.empty());
            REQUIRE(occt.Gap < 0.1);
            for (const Point3& p : SamplesOf(*result, 40)) {
                REQUIRE(DistanceToNearest(occt.Points, p) <= occt.Gap + 1e-6);
            }
            for (std::size_t i = 0; i < occt.Points.size(); i += 50) {
                REQUIRE(DistanceToBranches(*result, occt.Points[i]) <= 1e-4);
            }
        }
    }
}

TEST_CASE("skew cylinders with a seam at or beside a fold agree with OCCT", "[occt][intersect]")
{
    // Issue #195. B of radius 2 along x through (0, 2, 0) reaches past A in
    // one loop whose folds are A's rulings in the plane y = 0. The frames
    // turn about the axes, which moves the chart seams and nothing else:
    // A's seam tangent at the fold, a little inside it and a little
    // outside, with B's seam clear of the curve; then B's seam, the x axis
    // or a line beside it, through or beside both folds. OCCT's trace of
    // the same quartic does not depend on the seams, and each answer must
    // be that curve, all of it, in both orders.
    const auto frameOfA = [](const double e) {
        return Cylinder{Point3{}, 3.0, Vec3{std::cos(e), std::sin(e), 0.0},
                        Vec3{-std::sin(e), std::cos(e), 0.0}, true};
    };
    const auto frameOfB = [](const double cosine, const double sine) {
        return Cylinder{Point3{0.0, 2.0, 0.0}, 2.0, Vec3{0.0, cosine, sine},
                        Vec3{0.0, -sine, cosine}, true};
    };
    std::vector<std::pair<Cylinder, Cylinder>> pairs;
    for (const double e : {0.0, 0x1p-20, -0x1p-20, 0x1p-10}) {
        pairs.emplace_back(frameOfA(e), frameOfB(1.0, 0.0));
        pairs.emplace_back(frameOfA(0.3), frameOfB(-std::cos(e), -std::sin(e)));
    }
    for (const auto& [a, b] : pairs) {
        for (const auto& [first, second] : {std::pair{a, b}, std::pair{b, a}}) {
            INFO("A's seam at (" << a.XAxis.X << ", " << a.XAxis.Y << "), B's at (" << b.XAxis.Y
                                 << ", " << b.XAxis.Z << "), first radius " << first.Radius);
            const auto result = Intersect(Surface(first), Surface(second), ctx);
            if (!result) {
                INFO(result.error().GetMessage());
            }
            REQUIRE(result.has_value());
            REQUIRE_FALSE(result->Branches.empty());
            const OcctTrace occt = RefinedOcctQuarticSamples(first, second);
            REQUIRE(occt.Gap < 0.1);
            for (const Point3& p : SamplesOf(*result, 40)) {
                REQUIRE(DistanceToNearest(occt.Points, p) <= occt.Gap + 1e-6);
            }
            for (std::size_t i = 0; i < occt.Points.size(); i += 50) {
                REQUIRE(DistanceToBranches(*result, occt.Points[i]) <= 1e-4);
            }
        }
    }
}

TEST_CASE("the tangent point and the two ellipses of skew cylinders agree with OCCT",
          "[occt][intersect]")
{
    const Cylinder a{Point3{}, 3.0, Vec3{1.0, 0.0, 0.0}, Vec3{0.0, 1.0, 0.0}, true};
    // Externally tangent: axes the sum of the radii apart.
    const Cylinder touching{Point3{0.0, 5.0, 0.0}, 2.0, Vec3{0.0, 1.0, 0.0}, Vec3{0.0, 0.0, 1.0},
                            true};
    const auto point = Intersect(Surface(a), Surface(touching), ctx);
    REQUIRE(point.has_value());
    REQUIRE(point->Points.size() == 1);
    const IntAna_QuadQuadGeo occtPoint(ToOcct(a), ToOcct(touching), Precision::Confusion());
    REQUIRE(occtPoint.IsDone());
    REQUIRE(occtPoint.TypeInter() == IntAna_Point);
    REQUIRE(occtPoint.Point(1).Distance(ToOcct(point->Points.front().Position)) <= 1e-9);

    // Meeting axes and equal radii: two ellipses.
    const Cylinder crossing{Point3{}, 3.0, Vec3{0.0, 1.0, 0.0}, Vec3{0.0, 0.0, 1.0}, true};
    const auto ellipses = Intersect(Surface(a), Surface(crossing), ctx);
    REQUIRE(ellipses.has_value());
    const IntAna_QuadQuadGeo occtEllipses(ToOcct(a), ToOcct(crossing), Precision::Confusion());
    REQUIRE(occtEllipses.TypeInter() == IntAna_Ellipse);
    REQUIRE(occtEllipses.NbSolutions() == 2);
    RequireOnOcct(*ellipses, occtEllipses, 1e-4);
}

// --- Every other pair of planes, cylinders, cones, spheres and tori ----------
//
// Against OCCT's general surface intersection, GeomAPI_IntSS, both ways:
// every sample of Stereon's branches lies on one of OCCT's curves, and every
// sample of OCCT's curves on one of Stereon's branches. The coaxial closed
// forms meet OCCT's analytic circles and lines; the traced quartics meet
// its walking lines. Points of contact are compared with
// IntAna_QuadQuadGeo.

namespace {

using Stereon::Cone;
using Stereon::Torus;

gp_Ax3 FrameOf(const Point3& origin, const Vec3& axis, const Vec3& x)
{
    return gp_Ax3(ToOcct(origin), ToDir(axis), ToDir(x));
}

occ::handle<Geom_Surface> GeomOf(const Plane& p)
{
    return new Geom_Plane(ToOcct(p));
}
occ::handle<Geom_Surface> GeomOf(const Cylinder& c)
{
    return new Geom_CylindricalSurface(ToOcct(c));
}
occ::handle<Geom_Surface> GeomOf(const Cone& c)
{
    return new Geom_ConicalSurface(FrameOf(c.Origin, Axis(c), c.XAxis), c.SemiAngle, c.Radius);
}
occ::handle<Geom_Surface> GeomOf(const Sphere& s)
{
    return new Geom_SphericalSurface(ToOcct(s));
}
occ::handle<Geom_Surface> GeomOf(const Torus& t)
{
    return new Geom_ToroidalSurface(FrameOf(t.Center, Axis(t), t.XAxis), t.MajorRadius,
                                    t.MinorRadius);
}

/// A branch's curve as OCCT's, with its range in OCCT's parameter: a line's
/// is the distance along its unit direction; a circle's and a B-spline's
/// are Stereon's.
struct OcctBranch {
    occ::handle<Geom_Curve> Curve;
    double First;
    double Last;
};

/// An unbounded end of a range is sampled at -7 or 7; a bounded one is kept.
/// OCCT trims the lines of its analytic intersections at about 1.5e9, where
/// a sample's rounding alone exceeds the tolerance: anything past 1e6 counts
/// as unbounded.
constexpr double Reach = 7.0;
constexpr double Unbounded = 1e6;

double LowerEnd(const double first)
{
    return std::abs(first) >= Unbounded ? -Reach : first;
}
double UpperEnd(const double last)
{
    return std::abs(last) >= Unbounded ? Reach : last;
}

OcctBranch OcctBranchOf(const Stereon::IntersectionBranch& branch)
{
    const double lower = LowerEnd(branch.Range.GetLower());
    const double upper = UpperEnd(branch.Range.GetUpper());
    if (const auto* line = branch.Curve3d.Target<Line>()) {
        const double speed = Length(line->Direction);
        return {new Geom_Line(ToOcct(*line)), lower* speed, upper* speed};
    }
    if (const auto* circle = branch.Curve3d.Target<Stereon::Circle>()) {
        const gp_Ax2 frame(ToOcct(circle->Center), ToDir(Cross(circle->XAxis, circle->YAxis)),
                           ToDir(circle->XAxis));
        return {new Geom_Circle(frame, circle->Radius), lower, upper};
    }
    const auto* spline = branch.Curve3d.Target<Stereon::BSplineCurve>();
    REQUIRE(spline != nullptr);
    return {ToOcct(*spline), lower, upper};
}

/// The nearest foot of a perpendicular over [first, last], or the nearer end.
double ProjectedDistance(const occ::handle<Geom_Curve>& curve, const double first,
                         const double last, const gp_Pnt& q)
{
    double nearest = std::min(curve->Value(first).Distance(q), curve->Value(last).Distance(q));
    GeomAPI_ProjectPointOnCurve projection(q, curve, first, last);
    if (projection.NbPoints() > 0) {
        nearest = std::min(nearest, projection.LowerDistance());
    }
    return nearest;
}

/// The distance from p to a curve over [first, last]: the nearest foot of a
/// perpendicular, or the nearer end. A line is taken whole: the two kernels
/// place its origin differently, so equal sampled stretches need not cover
/// each other.
double DistanceToCurve(const occ::handle<Geom_Curve>& curve, const double first, const double last,
                       const Point3& p)
{
    const gp_Pnt q = ToOcct(p);
    const Geom_Curve* basis = curve.get();
    if (const auto* trimmed = dynamic_cast<const Geom_TrimmedCurve*>(basis)) {
        basis = trimmed->BasisCurve().get();
    }
    if (const auto* line = dynamic_cast<const Geom_Line*>(basis)) {
        return line->Lin().Distance(q);
    }
    try {
        return ProjectedDistance(curve, first, last, q);
    } catch (const Standard_Failure&) {
        // The projection's own failure: the nearest of dense samples.
        double nearest = std::numeric_limits<double>::infinity();
        for (int k = 0; k <= 20000; ++k) {
            nearest =
                std::min(nearest, curve->Value(first + (last - first) * k / 20000.0).Distance(q));
        }
        return nearest;
    }
}

/// OCCT's curves of the intersection, each with the range sampled.
std::vector<OcctBranch> OcctCurves(const occ::handle<Geom_Surface>& a,
                                   const occ::handle<Geom_Surface>& b)
{
    const GeomAPI_IntSS occt(a, b, 1e-7);
    REQUIRE(occt.IsDone());
    std::vector<OcctBranch> curves;
    for (int i = 1; i <= occt.NbLines(); ++i) {
        const occ::handle<Geom_Curve>& c = occt.Line(i);
        curves.push_back({c, LowerEnd(c->FirstParameter()), UpperEnd(c->LastParameter())});
    }
    return curves;
}

/// Both ways within `tolerance`: Stereon's samples on OCCT's curves, and
/// OCCT's samples on Stereon's branches.
void RequireSameCurves(const Stereon::SurfaceSurfaceIntersection& ours,
                       const std::vector<OcctBranch>& theirs, const double tolerance)
{
    REQUIRE_FALSE(ours.Branches.empty());
    REQUIRE_FALSE(theirs.empty());
    std::vector<OcctBranch> mine;
    for (const Stereon::IntersectionBranch& branch : ours.Branches) {
        mine.push_back(OcctBranchOf(branch));
    }
    const auto nearestOf = [](const std::vector<OcctBranch>& curves, const Point3& p) {
        double nearest = std::numeric_limits<double>::infinity();
        for (const OcctBranch& c : curves) {
            nearest = std::min(nearest, DistanceToCurve(c.Curve, c.First, c.Last, p));
        }
        return nearest;
    };
    const auto check = [&](const std::vector<OcctBranch>& from,
                           const std::vector<OcctBranch>& onto) {
        for (const OcctBranch& c : from) {
            for (int k = 0; k <= 60; ++k) {
                const gp_Pnt p = c.Curve->Value(c.First + (c.Last - c.First) * k / 60.0);
                const Point3 point{p.X(), p.Y(), p.Z()};
                INFO("at " << point.X << ", " << point.Y << ", " << point.Z);
                REQUIRE(nearestOf(onto, point) <= tolerance);
            }
        }
    };
    check(mine, theirs);
    check(theirs, mine);
}

template <typename A, typename B>
void RequireAgreesWithIntSS(const A& a, const B& b, const double tolerance)
{
    for (const bool swap : {false, true}) {
        const auto ours =
            swap ? Intersect(Surface(b), Surface(a), ctx) : Intersect(Surface(a), Surface(b), ctx);
        INFO((ours ? std::string() : std::string(ours.error().GetMessage())));
        REQUIRE(ours.has_value());
        RequireSameCurves(*ours, OcctCurves(GeomOf(a), GeomOf(b)), tolerance);
    }
}

const Vec3 ex{1.0, 0.0, 0.0};
const Vec3 ey{0.0, 1.0, 0.0};
const Vec3 ez{0.0, 0.0, 1.0};
const Torus ring{Point3{}, 3.0, 1.0, ex, ey, true};

} // namespace

TEST_CASE("traced quadric and torus pairs agree with GeomAPI_IntSS", "[occt][intersect]")
{
    // The quartics with no closed form: off-axis spheres, cones and
    // cylinders, spiric sections, tori at an angle.
    RequireAgreesWithIntSS(Cylinder{Point3{}, 2.0, ex, ey, true},
                           Sphere{Point3{1.0, 0.0, 0.0}, 2.0, ex, ey, true}, 1e-4);
    RequireAgreesWithIntSS(Cylinder{Point3{0.2, 0.0, 0.0}, 1.0, ex, ey, true},
                           Sphere{Point3{}, 2.0, ex, ey, true}, 1e-4);
    for (const double d : {3.5, 2.5, 1.5}) {
        INFO("plane at " << d);
        RequireAgreesWithIntSS(Plane{Point3{d, 0.0, 0.0}, ey, ez}, ring, 1e-4);
    }
    RequireAgreesWithIntSS(Tilted(Point3{0.3, -0.2, 0.1}, Vec3{0.3, 0.2, 1.0}), ring, 1e-4);
    RequireAgreesWithIntSS(Sphere{Point3{3.0, 0.5, 0.5}, 1.2, ex, ey, true}, ring, 1e-4);
    RequireAgreesWithIntSS(ring, Torus{Point3{2.5, 0.0, 0.0}, 2.0, 0.7, ex, ez, true}, 1e-4);
    RequireAgreesWithIntSS(Cone{Point3{}, 1.0, std::numbers::pi / 6.0, ex, ey, true},
                           Sphere{Point3{1.0, 0.3, 2.0}, 1.5, ex, ey, true}, 1e-4);
    RequireAgreesWithIntSS(Sphere{Point3{}, 2.0, ex, ey, true},
                           Sphere{Point3{3.0, 0.0, 0.0}, 2.0, ex, ey, true}, 1e-4);
}

TEST_CASE("coaxial closed forms agree with GeomAPI_IntSS", "[occt][intersect]")
{
    const double a = std::numbers::pi / 6.0;
    // Circles of coaxial surfaces of revolution.
    RequireAgreesWithIntSS(Cylinder{Point3{}, 3.5, ex, ey, true}, ring, 1e-7);
    RequireAgreesWithIntSS(Plane{Point3{0.0, 0.0, 0.5}, ex, ey}, ring, 1e-7);
    RequireAgreesWithIntSS(Cone{Point3{}, 0.0, a, ex, ey, true},
                           Cone{Point3{0.0, 0.0, 1.0}, 0.0, std::numbers::pi / 4.0, ex, ey, true},
                           1e-7);
    RequireAgreesWithIntSS(Sphere{Point3{}, 2.0, ex, ey, true},
                           Sphere{Point3{0.0, 0.0, 3.0}, 2.0, ex, ey, true}, 1e-7);
    RequireAgreesWithIntSS(Cone{Point3{}, 1.0, a, ex, ey, true},
                           Sphere{Point3{0.0, 0.0, 3.0}, 2.5, ex, ey, true}, 1e-7);
    // Meridian circles of a plane through the torus's axis, generators of a
    // plane through the cone's axis.
    RequireAgreesWithIntSS(Plane{Point3{}, ex, ez}, ring, 1e-7);
    RequireAgreesWithIntSS(Plane{Point3{}, ex, ez}, Cone{Point3{}, 0.0, a, ex, ey, true}, 1e-7);
}

TEST_CASE("spheres touching at a point agree with IntAna_QuadQuadGeo", "[occt][intersect]")
{
    const Sphere a{Point3{}, 2.0, ex, ey, true};
    const Sphere b{Point3{1.0, 2.0, 2.0}, 1.0, ex, ey, true}; // Centres 3 apart, radii 2 and 1.
    const auto ours = Intersect(Surface(a), Surface(b), ctx);
    REQUIRE(ours.has_value());
    REQUIRE(ours->Branches.empty());
    REQUIRE(ours->Points.size() == 1);
    const IntAna_QuadQuadGeo occt(ToOcct(a), ToOcct(b), Precision::Confusion());
    REQUIRE(occt.IsDone());
    REQUIRE(occt.TypeInter() == IntAna_Point);
    REQUIRE(occt.Point(1).Distance(ToOcct(ours->Points.front().Position)) <= 1e-9);
}

// --- Circles and ellipses against the quadrics -------------------------------
//
// Against IntAna_IntConicQuad on generic conics, tilted and off the
// surfaces' axes, where OCCT's tolerances cannot change the count: the same
// count, every point within 1e-9 of one of OCCT's, and the angle the same
// modulo a turn. A cone's implicit form covers both nappes in both kernels.

namespace {

gp_Cone ToOcct(const Cone& cone)
{
    return gp_Cone(FrameOf(cone.Origin, Axis(cone), cone.XAxis), cone.SemiAngle, cone.Radius);
}

gp_Ax2 ConicFrame(const Point3& center, const Vec3& x, const Vec3& y)
{
    return gp_Ax2(ToOcct(center), ToDir(Cross(x, y)), ToDir(x));
}

template <typename C, typename Conic, typename S>
void RequireConicAgreesWithConicQuad(const C& conic, const Conic& occtConic, const S& surface)
{
    const auto ours = Intersect(Curve{conic}, Surface{surface}, ctx);
    REQUIRE(ours.has_value());
    const IntAna_IntConicQuad occt(occtConic, IntAna_Quadric(ToOcct(surface)));
    REQUIRE(occt.IsDone());
    REQUIRE_FALSE(occt.IsInQuadric());
    REQUIRE(ours->Overlaps.empty());
    REQUIRE(static_cast<int>(ours->Points.size()) == occt.NbPoints());
    for (const Stereon::CurveSurfacePoint& p : ours->Points) {
        double nearest = std::numeric_limits<double>::infinity();
        int match = 0;
        for (int i = 1; i <= occt.NbPoints(); ++i) {
            const double apart = occt.Point(i).Distance(ToOcct(p.Position));
            if (apart < nearest) {
                nearest = apart;
                match = i;
            }
        }
        REQUIRE(nearest <= 1e-9);
        const double turn = 2.0 * std::numbers::pi;
        const double offset = std::remainder(p.Parameter - occt.ParamOnConic(match), turn);
        REQUIRE(std::abs(offset) <= 1e-9);
    }
}

} // namespace

TEST_CASE("circles and ellipses against the quadrics agree with IntAna_IntConicQuad",
          "[occt][intersect]")
{
    const Plane plane{Point3{1.0, -0.5, 0.5}, Normalized(Vec3{1.0, 1.0, 0.0}), ez};
    const Sphere sphere{Point3{1.0, 0.5, -0.5}, 1.5, ex, ey, true};
    const Cylinder cylinder{Point3{-0.5, 0.5, 1.0}, 1.25, Normalized(Vec3{1.0, 1.0, 0.0}), ez};
    const Cone cone{Point3{0.5, 0.0, -0.5}, 0.75, 0.4, ex, ey, true};
    for (int k = 0; k < 16; ++k) {
        const double a = static_cast<double>(k) / 16.0 * 2.0 * std::numbers::pi;
        // A frame turned about a tilted axis, centred near every surface.
        const Vec3 x = Normalized(Vec3{std::cos(a), std::sin(a), 0.3});
        const Vec3 y = Normalized(Cross(Normalized(Vec3{0.2, -0.3 + 0.05 * k, 1.0}), x));
        const Point3 center{0.75 + 0.2 * std::sin(2.0 * a), 0.25 * std::cos(a), 0.1 * k / 16.0};
        const Stereon::Circle circle{center, 1.75, x, y};
        const Stereon::Ellipse ellipse{center, 2.25, 1.0, x, y};
        const gp_Circ occtCircle(ConicFrame(center, x, y), 1.75);
        const gp_Elips occtEllipse(ConicFrame(center, x, y), 2.25, 1.0);
        RequireConicAgreesWithConicQuad(circle, occtCircle, plane);
        RequireConicAgreesWithConicQuad(circle, occtCircle, sphere);
        RequireConicAgreesWithConicQuad(circle, occtCircle, cylinder);
        RequireConicAgreesWithConicQuad(circle, occtCircle, cone);
        RequireConicAgreesWithConicQuad(ellipse, occtEllipse, plane);
        RequireConicAgreesWithConicQuad(ellipse, occtEllipse, sphere);
        RequireConicAgreesWithConicQuad(ellipse, occtEllipse, cylinder);
        RequireConicAgreesWithConicQuad(ellipse, occtEllipse, cone);
    }
}

// The 3D curve pairs against OCCT's local solver, Extrema_LocateExtCC, on
// every case of corpus/curve-curve/, whose claim is local too: started at
// the case's parameters, OCCT finds the extremum there at the case's gap, and
// Stereon finds a meeting there exactly when that distance is within the
// resolution. The global GeomAPI_ExtremaCurveCurve is not used: over these
// cases it had not finished after 85 minutes in CI, where the job takes 4.
namespace {

occ::handle<Geom_Curve> GeomCurveOf(const StereonTest::JsonValue& c)
{
    const std::string type = c["type"].AsString();
    if (type == "bspline") {
        return ToOcct(StereonTest::SplineFrom(c));
    }
    if (type == "line") {
        return new Geom_Line(gp_Lin(ToOcct(StereonTest::PointFrom(c["origin"])),
                                    ToDir(StereonTest::VectorFrom(c["direction"]))));
    }
    const Vec3 x = StereonTest::VectorFrom(c["x_axis"]);
    const Vec3 y = StereonTest::VectorFrom(c["y_axis"]);
    const Point3 at = StereonTest::PointFrom(c[type == "parabola" ? "vertex" : "center"]);
    const gp_Ax2 frame = ConicFrame(at, x, y);
    if (type == "circle") {
        return new Geom_Circle(frame, c["radius"].AsNumber());
    }
    if (type == "ellipse") {
        return new Geom_Ellipse(frame, c["major"].AsNumber(), c["minor"].AsNumber());
    }
    if (type == "parabola") {
        return new Geom_Parabola(frame, c["focal"].AsNumber());
    }
    return new Geom_Hyperbola(frame, c["major"].AsNumber(), c["minor"].AsNumber());
}

} // namespace

TEST_CASE("3D curve pairs agree with Extrema_LocateExtCC on the corpus",
          "[occt][intersect][curve-curve]")
{
    const double resolution = ctx.GetResolution();
    const auto files = StereonTest::CurveCorpusFiles();
    REQUIRE(files.size() >= 168);
    for (const auto& file : files) {
        const StereonTest::JsonValue c = StereonTest::ReadJsonFile(file);
        const auto& curves = c["inputs"]["curves"];
        const Stereon::Interval da = StereonTest::DomainFrom(curves[0]);
        const Stereon::Interval db = StereonTest::DomainFrom(curves[1]);
        const double ta = c["expected"]["parameters"][0].AsNumber();
        const double tb = c["expected"]["parameters"][1].AsNumber();
        INFO(c["id"].AsString());
        const GeomAdaptor_Curve onA(GeomCurveOf(curves[0]), da.GetLower(), da.GetUpper());
        const GeomAdaptor_Curve onB(GeomCurveOf(curves[1]), db.GetLower(), db.GetUpper());
        const Extrema_LocateExtCC occt(onA, onB, ta, tb);
        REQUIRE(occt.IsDone());
        const double distance = std::sqrt(occt.SquareDistance());
        Extrema_POnCurv pointA;
        Extrema_POnCurv pointB;
        occt.Point(pointA, pointB);
        INFO("OCCT's distance " << distance);
        CHECK(std::abs(distance - c["expected"]["gap"].AsNumber()) <= 1e-9);
        CHECK(std::abs(pointA.Parameter() - ta) <= 1e-6);
        CHECK(std::abs(pointB.Parameter() - tb) <= 1e-6);
        const auto ours = Intersect(StereonTest::CurveFrom(curves[0]), da,
                                    StereonTest::CurveFrom(curves[1]), db, ctx);
        INFO((ours.has_value() ? std::string_view{} : ours.error().GetMessage()));
        REQUIRE(ours.has_value());
        const bool found = std::ranges::any_of(ours->Points, [&](const auto& p) {
            return std::abs(p.ParameterA - ta) <= 1e-4 && std::abs(p.ParameterB - tb) <= 1e-4;
        });
        CHECK(found == (distance <= resolution));
    }
}

// Curves against B-spline surfaces against GeomAPI_IntCS: lines through
// known points of a bicubic patch and of a rational cylinder, transverse by
// construction. The two kernels must find the same number of points, each
// of Stereon's within 1e-7 of one of OCCT's. OCCT reports a crossing on a
// closed surface's seam at both ends of the period, Stereon once (#249), so
// OCCT's points are counted once each in space.
namespace {

Stereon::BSplineSurface WavyPatch()
{
    const std::vector<double> knots{0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0};
    std::vector<Point3> poles;
    for (int i = 0; i < 4; ++i) {
        for (int j = 0; j < 4; ++j) {
            const double z = 0.4 * std::sin(1.3 * i + 0.7 * j) - 0.1 * i * j;
            poles.push_back({i / 3.0 * 4.0, j / 3.0 * 3.0, z});
        }
    }
    return *Stereon::MakeBSplineSurface(3, 3, knots, knots, poles, {});
}

void RequireAgreesWithIntCS(const Line& line, const Stereon::BSplineSurface& surface)
{
    const Surface ours{surface};
    const auto result = Intersect(Curve{line}, ours, ctx);
    INFO((result.has_value() ? std::string_view{} : result.error().GetMessage()));
    REQUIRE(result.has_value());
    GeomAPI_IntCS occt(new Geom_Line(ToOcct(line)), ToOcct(surface));
    REQUIRE(occt.IsDone());
    std::vector<gp_Pnt> distinct;
    for (int i = 1; i <= occt.NbPoints(); ++i) {
        if (std::ranges::none_of(
                distinct, [&](const gp_Pnt& q) { return q.Distance(occt.Point(i)) <= 1e-7; })) {
            distinct.push_back(occt.Point(i));
        }
    }
    REQUIRE(result->Points.size() == distinct.size());
    for (const Stereon::CurveSurfacePoint& p : result->Points) {
        double nearest = std::numeric_limits<double>::infinity();
        for (int i = 1; i <= occt.NbPoints(); ++i) {
            nearest = std::min(nearest, occt.Point(i).Distance(ToOcct(p.Position)));
        }
        CHECK(nearest <= 1e-7);
    }
}

} // namespace

TEST_CASE("lines against B-spline surfaces agree with GeomAPI_IntCS",
          "[occt][intersect][spline-surface]")
{
    const Stereon::BSplineSurface patch = WavyPatch();
    const Cylinder cylinder{Point3{1.0, -2.0, 0.5}, 2.0, Vec3{1.0, 0.0, 0.0}, Vec3{0.0, 1.0, 0.0}};
    const auto rational =
        Stereon::ToBSpline(cylinder, Stereon::Box2{Stereon::Interval{0.0, 2.0 * std::numbers::pi},
                                                   Stereon::Interval{-20.0, 20.0}});
    REQUIRE(rational.has_value());
    for (int k = 0; k < 24; ++k) {
        INFO("case " << k);
        const double u = 0.05 + 0.9 * std::fmod(0.37 * (k + 1), 1.0);
        const double v = 0.05 + 0.9 * std::fmod(0.61 * (k + 1), 1.0);
        const Vec3 d{0.15 * std::cos(k), 0.15 * std::sin(k), 1.0};
        const Point3 onPatch = Eval(Surface{patch}, Stereon::Point2{u, v});
        RequireAgreesWithIntCS(Line{onPatch - 2.0 * d, d}, patch);
        const Vec3 across{std::cos(0.7 * k), std::sin(0.7 * k), 0.3 * std::cos(1.1 * k)};
        RequireAgreesWithIntCS(Line{Point3{1.0, -2.0, 0.5 + 0.2 * k - 2.0}, across}, *rational);
    }
}

/// Compare directly with OCCT's independent 3D plane/sphere intersection,
/// at the OCCT circle's own parameter; also verify the clipped intervals
/// against its points. This is differential evidence, not a certificate.
TEST_CASE("analytic oval chart prototype agrees with OCCT 3D sections", "[occt][oval-proof]")
{
    using namespace Stereon;
    using namespace Stereon::Detail;
    const Vec3 x{1.0, 0.0, 0.0};
    const Vec3 y{0.0, 1.0, 0.0};
    const Sphere sphere{Point3{}, 2.0, x, y, true};
    const Plane plane{Point3{}, x, Vec3{0.0, 0.8, 0.6}};
    const IntAna_QuadQuadGeo occt(ToOcct(plane), ToOcct(sphere));
    REQUIRE(occt.IsDone());
    REQUIRE(occt.TypeInter() == IntAna_Circle);
    REQUIRE(occt.NbSolutions() == 1);
    const gp_Circ section = occt.Circle(1);
    const gp_Pnt center = section.Location();
    const gp_Dir cx = section.Position().XDirection();
    const gp_Dir cy = section.Position().YDirection();
    const Circle geometry{Point3{center.X(), center.Y(), center.Z()}, section.Radius(),
                          Vec3{cx.X(), cx.Y(), cx.Z()}, Vec3{cy.X(), cy.Y(), cy.Z()}};
    const auto proof = ProveAnalyticOval(Curve{geometry}, Surface{sphere}, 1e-9);
    REQUIRE(proof.has_value());
    std::size_t checked = 0;
    for (int i = 1; i < 128; ++i) {
        const double t = CirclePeriod * static_cast<double>(i) / 128.0;
        const auto jet = EncloseAnalyticOval(proof->Map, Interval{t});
        if (!jet) {
            continue; // Explicit seam fallback, never an unqualified result.
        }
        const Point2 uv{Midpoint(jet->Value.X), Midpoint(jet->Value.Y)};
        const gp_Pnt expected = ElCLib::Value(t, section);
        const Point3 actual = Eval(sphere, uv);
        CHECK(expected.Distance(ToOcct(actual)) <= 1e-9);
        ++checked;
    }
    CHECK(checked >= 125);

    // Independently construct the intersection in Stereon and use the
    // native chart proof on its actual 3D curves, not OCCT's coefficients.
    const auto ours = Intersect(Surface{plane}, Surface{sphere}, ctx);
    REQUIRE(ours.has_value());
    REQUIRE_FALSE(ours->Branches.empty());
    RequireOnOcct(*ours, occt, 1e-9);
    std::size_t nativeSamples = 0;
    for (const auto& b : ours->Branches) {
        const auto native = ProveAnalyticOval(b.Curve3d, Surface{sphere}, 1e-9);
        REQUIRE(native.has_value());
        for (int j = 1; j < 32; ++j) {
            const double t = b.Range.GetLower() + Width(b.Range) * static_cast<double>(j) / 32.0;
            const auto jet = EncloseAnalyticOval(native->Map, Interval{t});
            if (!jet) {
                continue;
            }
            const Point2 uv{Midpoint(jet->Value.X), Midpoint(jet->Value.Y)};
            CHECK(DistanceToResult(occt, Eval(sphere, uv)) <= 1e-9);
            ++nativeSamples;
        }
    }
    CHECK(nativeSamples > 0);
    const Box2 box{Interval{0.4, 0.6}, Interval{-0.7, 0.7}};
    const auto clip = ClipAnalyticOval(proof->Map, Interval{0.0, CirclePeriod}, box, 1e-5, 4096);
    REQUIRE_FALSE(clip.Spans.empty());
    std::size_t classified = 0;
    for (const auto& span : clip.Spans) {
        if (span.Kind == OvalClipKind::Unresolved) {
            continue;
        }
        const gp_Pnt p = ElCLib::Value(Midpoint(span.Range), section);
        const double u = WrappedAngle(p.Y(), p.X());
        const double v = std::atan2(p.Z(), std::hypot(p.X(), p.Y()));
        const bool inside = Contains(box.X, u) && Contains(box.Y, v);
        CHECK(inside == (span.Kind == OvalClipKind::Inside));
        ++classified;
    }
    CHECK(classified > 0);
}
