// SPDX-FileCopyrightText: 2026 Onur Tuncer and Stereon contributors
// SPDX-License-Identifier: MPL-2.0
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

module;

// The contract anchor (docs/toolchain/gcc16-feature-probe.md).
#include "Profiling.hpp"
#include <Stereon/Core/Contracts.hpp>

#include <cmath>
#include <cstddef>
#include <expected>
#include <string>
#include <string_view>

module Stereon.Intersect;

import :Dispatch;

namespace Stereon {

Point2 Mapped(const ParameterMap& map, const Point2& uv) noexcept
{
    return Point2{map.Offset.X + uv.X * map.U.X + uv.Y * map.V.X,
                  map.Offset.Y + uv.X * map.U.Y + uv.Y * map.V.Y};
}

namespace {

/// A requested domain: not empty and with no NaN bound. Unbounded is
/// allowed: an unbounded surface asked over its whole domain.
[[nodiscard]] bool IsDomain(const Interval& domain) noexcept
{
    return !std::isnan(domain.GetLower()) && !std::isnan(domain.GetUpper()) && !domain.IsEmpty();
}

[[nodiscard]] Result<void> CheckDomains(const bool valid, const std::string_view what)
{
    if (!valid) {
        return Fail(ErrorCode::InvalidInput,
                    std::string("Intersect: the requested ") + std::string(what) +
                        " domains must be non-empty and have no NaN bound");
    }
    return {};
}

/// Both operands' stored values finite (ADR-0006). The handlers decide by
/// comparisons, which a NaN fails, so that one reached "no intersection"
/// instead of an error.
template <typename A, typename B>
[[nodiscard]] Result<void> CheckGeometry(const A& a, const B& b)
{
    if (!Detail::HasFiniteData(a) || !Detail::HasFiniteData(b)) {
        return Fail(ErrorCode::InvalidInput, "Intersect: the geometry must be finite");
    }
    return {};
}

/// The pair tolerance: finite and not negative.
[[nodiscard]] Result<void> CheckTolerance(const double tolerance)
{
    if (!(std::isfinite(tolerance) && tolerance >= 0.0)) {
        return Fail(ErrorCode::InvalidInput,
                    "Intersect: the pair tolerance must be finite and not negative");
    }
    return {};
}

/// What a pair of surfaces is asked with: the domains, the geometry and the
/// pair tolerance.
[[nodiscard]] Result<void> CheckSurfaces(const Surface& a, const Box2& domainA, const Surface& b,
                                         const Box2& domainB, const double tolerance)
{
    const bool valid =
        IsDomain(domainA.X) && IsDomain(domainA.Y) && IsDomain(domainB.X) && IsDomain(domainB.Y);
    return CheckDomains(valid, "surface")
        .and_then([&] { return CheckGeometry(a, b); })
        .and_then([&] { return CheckTolerance(tolerance); });
}

} // namespace

Result<CurveCurveIntersection> Intersect(const Curve& a, const Interval& domainA, const Curve& b,
                                         const Interval& domainB, const Context& ctx)
{
    if (a.IsEmpty() || b.IsEmpty()) {
        return Fail(ErrorCode::InvalidInput, "cannot intersect an empty curve");
    }
    if (const Result<void> ok = CheckDomains(IsDomain(domainA) && IsDomain(domainB), "curve");
        !ok) {
        return std::unexpected(ok.error());
    }
    if (const Result<void> ok = CheckGeometry(a, b); !ok) {
        return std::unexpected(ok.error());
    }
    const std::size_t i = BuiltinIndexOf(a);
    const std::size_t j = BuiltinIndexOf(b);
    if (i == BuiltinCurveTypes::Size || j == BuiltinCurveTypes::Size) {
        return Fail(ErrorCode::NotSupported,
                    "curve intersection needs built-in curve types until user types can declare "
                    "the capabilities of tiers 2 and 3 (ADR-0003)");
    }
    return Detail::CurvePairTable[i][j](a, domainA, b, domainB, ctx);
}

Result<CurveCurveIntersection> Intersect(const Curve& a, const Curve& b, const Context& ctx)
{
    if (a.IsEmpty() || b.IsEmpty()) {
        return Fail(ErrorCode::InvalidInput, "cannot intersect an empty curve");
    }
    if (const Result<void> ok = CheckGeometry(a, b); !ok) {
        return std::unexpected(ok.error()); // Before Domain reads the knots.
    }
    return Intersect(a, Domain(a), b, Domain(b), ctx);
}

Result<PlanarIntersection> Intersect(const Curve2d& a, const Interval& domainA, const Curve2d& b,
                                     const Interval& domainB, const Context& ctx)
{
    if (a.IsEmpty() || b.IsEmpty()) {
        return Fail(ErrorCode::InvalidInput, "cannot intersect an empty plane curve");
    }
    if (const Result<void> ok = CheckDomains(IsDomain(domainA) && IsDomain(domainB), "plane curve");
        !ok) {
        return std::unexpected(ok.error());
    }
    if (const Result<void> ok = CheckGeometry(a, b); !ok) {
        return std::unexpected(ok.error());
    }
    const std::size_t i = BuiltinIndexOf(a);
    const std::size_t j = BuiltinIndexOf(b);
    if (i == BuiltinCurve2dTypes::Size || j == BuiltinCurve2dTypes::Size) {
        return Fail(ErrorCode::NotSupported,
                    "plane curve intersection needs built-in curve types until user types can "
                    "declare the capabilities of tiers 2 and 3 (ADR-0003)");
    }
    return Detail::PlanarPairTable[i][j](a, domainA, b, domainB, ctx);
}

Result<PlanarIntersection> Intersect(const Curve2d& a, const Curve2d& b, const Context& ctx)
{
    if (a.IsEmpty() || b.IsEmpty()) {
        return Fail(ErrorCode::InvalidInput, "cannot intersect an empty plane curve");
    }
    if (const Result<void> ok = CheckGeometry(a, b); !ok) {
        return std::unexpected(ok.error()); // Before Domain reads the knots.
    }
    return Intersect(a, Domain(a), b, Domain(b), ctx);
}

Result<CurveSurfaceIntersection> Intersect(const Curve& curve, const Interval& domain,
                                           const Surface& surface, const Box2& box,
                                           const Context& ctx)
{
    if (curve.IsEmpty() || surface.IsEmpty()) {
        return Fail(ErrorCode::InvalidInput, "cannot intersect an empty curve or surface");
    }
    const bool valid = IsDomain(domain) && IsDomain(box.X) && IsDomain(box.Y);
    if (const Result<void> ok = CheckDomains(valid, "curve and surface"); !ok) {
        return std::unexpected(ok.error());
    }
    if (const Result<void> ok = CheckGeometry(curve, surface); !ok) {
        return std::unexpected(ok.error());
    }
    const std::size_t i = BuiltinIndexOf(curve);
    const std::size_t j = BuiltinIndexOf(surface);
    if (i == BuiltinCurveTypes::Size || j == BuiltinSurfaceTypes::Size) {
        return Fail(ErrorCode::NotSupported,
                    "curve-surface intersection needs built-in types until user types can "
                    "declare the capabilities of tiers 2 and 3 (ADR-0003)");
    }
    return Detail::CurveSurfaceTable[i][j](curve, domain, surface, box, ctx);
}

Result<CurveSurfaceIntersection> Intersect(const Curve& curve, const Surface& surface,
                                           const Context& ctx)
{
    if (curve.IsEmpty() || surface.IsEmpty()) {
        return Fail(ErrorCode::InvalidInput, "cannot intersect an empty curve or surface");
    }
    if (const Result<void> ok = CheckGeometry(curve, surface); !ok) {
        return std::unexpected(ok.error()); // Before Domain reads the knots.
    }
    return Intersect(curve, Domain(curve), surface, Domain(surface), ctx);
}

Result<SurfaceSurfaceIntersection> Intersect(const Surface& a, const Box2& domainA,
                                             const Surface& b, const Box2& domainB,
                                             const double tolerance, const Context& ctx)
{
    STEREON_PROFILE_SCOPE("SSI: dispatch and solve");
    if (a.IsEmpty() || b.IsEmpty()) {
        return Fail(ErrorCode::InvalidInput, "cannot intersect an empty surface");
    }
    if (const Result<void> ok = CheckSurfaces(a, domainA, b, domainB, tolerance); !ok) {
        return std::unexpected(ok.error());
    }
    const std::size_t i = BuiltinIndexOf(a);
    const std::size_t j = BuiltinIndexOf(b);
    if (i == BuiltinSurfaceTypes::Size || j == BuiltinSurfaceTypes::Size) {
        return Fail(ErrorCode::NotSupported,
                    "surface intersection needs built-in surface types until user types can "
                    "declare the capabilities of tiers 2 and 3 (ADR-0003)");
    }
    return Detail::SurfacePairTable[i][j](a, domainA, b, domainB, tolerance, ctx);
}

Result<SurfaceSurfaceIntersection> Intersect(const Surface& a, const Box2& domainA,
                                             const Surface& b, const Box2& domainB,
                                             const Context& ctx)
{
    return Intersect(a, domainA, b, domainB, ctx.GetResolution(), ctx);
}

Result<SurfaceSurfaceIntersection> Intersect(const Surface& a, const Surface& b, const Context& ctx)
{
    if (a.IsEmpty() || b.IsEmpty()) {
        return Fail(ErrorCode::InvalidInput, "cannot intersect an empty surface");
    }
    if (const Result<void> ok = CheckGeometry(a, b); !ok) {
        return std::unexpected(ok.error()); // Before Domain reads the knots.
    }
    return Intersect(a, Domain(a), b, Domain(b), ctx);
}

} // namespace Stereon
