// SPDX-FileCopyrightText: 2026 Onur Tuncer and Stereon contributors
// SPDX-License-Identifier: MPL-2.0
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

module;

// The contract anchor (docs/toolchain/gcc16-feature-probe.md): every module
// implementation unit of a geometry library includes it, because one that
// calls core's inline functions with contracts and parses none itself
// leaves __tu_has_violation undefined, which the macOS linker rejects.
#include <Stereon/Core/Contracts.hpp>
#include <Stereon/Core/Try.hpp>

#include <algorithm>
#include <cstddef>
#include <string_view>
#include <type_traits>

module Stereon.Curve;

/// The checked factories of the built-in curves (ADR-0006, ADR-0016), out of
/// line for the reason given in src/surface/Factories.cpp. Each dimension
/// has its own overload, so that callers need not name it; the checks are
/// written once, for both.

namespace Stereon {

namespace {

template <std::size_t D>
Result<BasicLine<double, D>> MakeLineN(const BasicPointN<double, D>& origin,
                                       const BasicVecN<double, D>& direction)
{
    constexpr std::string_view where = "MakeLine";
    STEREON_TRY_VOID(Detail::CheckFinite(origin, "Origin", where));
    STEREON_TRY_VOID(Detail::CheckFinite(direction, "Direction", where));
    if (!(LengthSquared(direction) > 0.0)) {
        return Fail(ErrorCode::InvalidInput, "MakeLine: Direction must not be zero");
    }
    return BasicLine<double, D>{origin, direction};
}

template <std::size_t D>
Result<BasicCircle<double, D>> MakeCircleN(const BasicPointN<double, D>& center,
                                           const double radius, const BasicVecN<double, D>& xAxis,
                                           const BasicVecN<double, D>& yAxis)
{
    constexpr std::string_view where = "MakeCircle";
    STEREON_TRY_VOID(Detail::CheckFinite(center, "Center", where));
    STEREON_TRY_VOID(Detail::CheckPositive(radius, "Radius", where));
    STEREON_TRY_VOID(Detail::CheckOrthonormal(xAxis, yAxis, where));
    return BasicCircle<double, D>{center, radius, xAxis, yAxis};
}

template <std::size_t D>
Result<BasicEllipse<double, D>> MakeEllipseN(const BasicPointN<double, D>& center,
                                             const double majorRadius, const double minorRadius,
                                             const BasicVecN<double, D>& xAxis,
                                             const BasicVecN<double, D>& yAxis)
{
    constexpr std::string_view where = "MakeEllipse";
    STEREON_TRY_VOID(Detail::CheckFinite(center, "Center", where));
    STEREON_TRY_VOID(Detail::CheckPositive(minorRadius, "MinorRadius", where));
    if (!Detail::IsFiniteValue(majorRadius) || !(majorRadius >= minorRadius)) {
        return Fail(ErrorCode::InvalidInput,
                    "MakeEllipse: MajorRadius must be finite and at least MinorRadius");
    }
    STEREON_TRY_VOID(Detail::CheckOrthonormal(xAxis, yAxis, where));
    return BasicEllipse<double, D>{center, majorRadius, minorRadius, xAxis, yAxis};
}

} // namespace

Result<Line> MakeLine(const Point3& origin, const Vec3& direction)
{
    return MakeLineN<3>(origin, direction);
}

Result<Line2d> MakeLine(const Point2& origin, const Vec2& direction)
{
    return MakeLineN<2>(origin, direction);
}

Result<Circle> MakeCircle(const Point3& center, const double radius, const Vec3& xAxis,
                          const Vec3& yAxis)
{
    return MakeCircleN<3>(center, radius, xAxis, yAxis);
}

Result<Circle2d> MakeCircle(const Point2& center, const double radius, const Vec2& xAxis,
                            const Vec2& yAxis)
{
    return MakeCircleN<2>(center, radius, xAxis, yAxis);
}

Result<Ellipse> MakeEllipse(const Point3& center, const double majorRadius,
                            const double minorRadius, const Vec3& xAxis, const Vec3& yAxis)
{
    return MakeEllipseN<3>(center, majorRadius, minorRadius, xAxis, yAxis);
}

Result<Ellipse2d> MakeEllipse(const Point2& center, const double majorRadius,
                              const double minorRadius, const Vec2& xAxis, const Vec2& yAxis)
{
    return MakeEllipseN<2>(center, majorRadius, minorRadius, xAxis, yAxis);
}

} // namespace Stereon

namespace Stereon::Detail {

namespace {

/// Whether each of a point's or a vector's D coordinates is finite.
template <std::size_t D, typename V>
[[nodiscard]] bool FiniteCoordinates(const V& v)
{
    for (std::size_t k = 0; k < D; ++k) {
        if (!IsFiniteValue(v[k])) {
            return false;
        }
    }
    return true;
}

/// Finite values of a line: its origin and direction.
template <std::size_t D>
[[nodiscard]] bool FiniteFields(const BasicLine<double, D>& g)
{
    return FiniteCoordinates<D>(g.Origin) && FiniteCoordinates<D>(g.Direction);
}

/// Finite values of a circle: its centre, radius and axes.
template <std::size_t D>
[[nodiscard]] bool FiniteFields(const BasicCircle<double, D>& g)
{
    return FiniteCoordinates<D>(g.Center) && IsFiniteValue(g.Radius) &&
           FiniteCoordinates<D>(g.XAxis) && FiniteCoordinates<D>(g.YAxis);
}

/// Finite values of an ellipse: its centre, radii and axes.
template <std::size_t D>
[[nodiscard]] bool FiniteFields(const BasicEllipse<double, D>& g)
{
    return FiniteCoordinates<D>(g.Center) && IsFiniteValue(g.MajorRadius) &&
           IsFiniteValue(g.MinorRadius) && FiniteCoordinates<D>(g.XAxis) &&
           FiniteCoordinates<D>(g.YAxis);
}

/// Finite values of a hyperbola: its centre, radii and axes.
template <std::size_t D>
[[nodiscard]] bool FiniteFields(const BasicHyperbola<double, D>& g)
{
    return FiniteCoordinates<D>(g.Center) && IsFiniteValue(g.MajorRadius) &&
           IsFiniteValue(g.MinorRadius) && FiniteCoordinates<D>(g.XAxis) &&
           FiniteCoordinates<D>(g.YAxis);
}

/// Finite values of a parabola: its vertex, focal length and axes.
template <std::size_t D>
[[nodiscard]] bool FiniteFields(const BasicParabola<double, D>& g)
{
    return FiniteCoordinates<D>(g.Vertex) && IsFiniteValue(g.FocalLength) &&
           FiniteCoordinates<D>(g.XAxis) && FiniteCoordinates<D>(g.YAxis);
}

/// Finite values of a B-spline: its knots and poles.
template <std::size_t D>
[[nodiscard]] bool FiniteFields(const BasicBSplineCurve<double, D>& g)
{
    return std::ranges::all_of(g.Knots, IsFiniteValue) &&
           std::ranges::all_of(g.Poles,
                               [](const auto& pole) { return FiniteCoordinates<D>(pole); });
}

/// HasFiniteData for either dimension.
template <std::size_t D>
[[nodiscard]] bool FiniteCurve(const BasicErasedCurve<D>& curve)
{
    return curve.IsEmpty() || VisitBuiltin(curve, [](const auto& g) {
               if constexpr (std::is_same_v<std::remove_cvref_t<decltype(g)>,
                                            BasicErasedCurve<D>>) {
                   return true;
               } else {
                   return FiniteFields(g);
               }
           });
}

} // namespace

/// Visits the built-in type once.
bool HasFiniteData(const Curve& curve)
{
    return FiniteCurve(curve);
}

/// As for a curve in space.
bool HasFiniteData(const Curve2d& curve)
{
    return FiniteCurve(curve);
}

} // namespace Stereon::Detail
