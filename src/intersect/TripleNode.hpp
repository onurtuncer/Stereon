// SPDX-FileCopyrightText: 2026 Onur Tuncer and Stereon contributors
// SPDX-License-Identifier: MPL-2.0
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

// Included after QuarticTouch.hpp. A restricted ordinary triple node:
// the exact polynomial vector chart is P+Ux+Vy+Wxy(x+s*y), x,y in [-1,1],
// s=+/-1. P,U,V lie in the affine cover plane, U,V independent, W has
// nonzero normal component. The three distinct lines are therefore the
// COMPLETE zero set. Their six half-segments have one shared node and
// six distinct ends. On each half-segment both surface evaluations and
// the published degree-one space curve are affine in the common
// parameter, so interval endpoint residuals bound the entire branch.

using TripleScalarPoly = std::array<std::array<ReducedScalar, 3>, 3>;
using TripleVectorPoly = std::array<std::array<SeamExact3, 3>, 3>;

/// One exact coordinate net, relative to the plane's origin.
[[nodiscard]] ReducedNet TripleCoordinateNet(const BSplineSurface& s, const Point3& origin,
                                             const std::size_t coordinate)
{
    ReducedNet net{PoleCountU(s), PoleCountV(s), {}};
    net.Values.reserve(s.Poles.size());
    for (const auto& p : s.Poles) {
        net.Values.push_back(SeamExactOffset(p, origin)[coordinate]);
    }
    ReducedRaise(net, s.KnotsU, 2, true);
    ReducedRaise(net, s.KnotsV, 2, false);
    return net;
}

/// Add one scaled tensor Bernstein basis to a biquadratic power polynomial.
void TripleAccumulate(TripleScalarPoly& h, const ReducedScalar& pole, const ReducedBasis& u,
                      const ReducedBasis& v)
{
    for (std::size_t i = 0; i < h.size(); ++i) {
        for (std::size_t j = 0; j < h[i].size(); ++j) {
            h[i][j] = Sum(h[i][j], Scaled(pole, u[i] * v[j]));
        }
    }
}

/// Exact global centered polynomial of one piece, scaled by 2^4.
[[nodiscard]] TripleScalarPoly TriplePatch(const ReducedNet& net, const std::size_t u,
                                           const std::size_t v)
{
    TripleScalarPoly h{};
    for (std::size_t i = 0; i < 3; ++i) {
        const auto bu = ReducedPowerBasis(2, i, u, net.Nu > 3);
        for (std::size_t j = 0; j < 3; ++j) {
            const auto bv = ReducedPowerBasis(2, j, v, net.Nv > 3);
            TripleAccumulate(h, net.Values[(2 * u + i) * net.Nv + 2 * v + j], bu, bv);
        }
    }
    return h;
}

/// Exact polynomial equality for all pieces, including midpoint cuts.
[[nodiscard]] bool TripleEqual(const TripleScalarPoly& a, const TripleScalarPoly& b)
{
    for (std::size_t i = 0; i < a.size(); ++i) {
        for (std::size_t j = 0; j < a[i].size(); ++j) {
            if (!Difference(a[i][j], b[i][j]).IsZero()) {
                return false;
            }
        }
    }
    return true;
}

/// Reconstruct a coordinate polynomial from all exact midpoint-refined patches.
[[nodiscard]] std::optional<TripleScalarPoly>
TripleGlobalCoordinate(const BSplineSurface& s, const Point3& origin, const std::size_t k)
{
    const auto net = TripleCoordinateNet(s, origin, k);
    const auto h = TriplePatch(net, 0, 0);
    for (std::size_t i = 0; i < (net.Nu - 1) / 2; ++i) {
        for (std::size_t j = 0; j < (net.Nv - 1) / 2; ++j) {
            if (!TripleEqual(h, TriplePatch(net, i, j))) {
                return std::nullopt;
            }
        }
    }
    return h;
}

/// Exact vector polynomial of the ORIGINAL stored spline, not a fit.
[[nodiscard]] std::optional<TripleVectorPoly> TripleGlobal(const BSplineSurface& s,
                                                           const Point3& origin)
{
    TripleVectorPoly h{};
    for (std::size_t k = 0; k < 3; ++k) {
        const auto c = TripleGlobalCoordinate(s, origin, k);
        if (!c) {
            return std::nullopt;
        }
        for (std::size_t i = 0; i < h.size(); ++i) {
            for (std::size_t j = 0; j < h[i].size(); ++j) {
                h[i][j][k] = (*c)[i][j];
            }
        }
    }
    return h;
}

/// Test whether every exact spatial component vanishes.
[[nodiscard]] bool TripleZero(const SeamExact3& a)
{
    return std::ranges::all_of(a, [](const auto& x) { return x.IsZero(); });
}

/// Compute an expansion-arithmetic dot product without rounding the sign.
[[nodiscard]] ReducedScalar TripleDot(const SeamExact3& a, const SeamExact3& b)
{
    return Sum(Sum(Product(a[0], b[0]), Product(a[1], b[1])), Product(a[2], b[2]));
}

/// Test the exact sign of the two cubic vector coefficients.
[[nodiscard]] bool TripleSame(const SeamExact3& a, const SeamExact3& b, const double side)
{
    for (std::size_t i = 0; i < a.size(); ++i) {
        if (!Difference(a[i], Scaled(b[i], side)).IsZero()) {
            return false;
        }
    }
    return true;
}

/// The affine part is planar, and its two directions are independent.
[[nodiscard]] bool TripleAffine(const TripleVectorPoly& h, const SeamExact3& normal)
{
    for (const auto* p : {&h[0][0], &h[1][0], &h[0][1]}) {
        if (!TripleDot(*p, normal).IsZero()) {
            return false;
        }
    }
    const auto& u = h[1][0];
    const auto& v = h[0][1];
    const SeamExact3 cross{SeamExactCrossAt(u, v, 1, 2), SeamExactCrossAt(u, v, 2, 0),
                           SeamExactCrossAt(u, v, 0, 1)};
    return !TripleZero(cross);
}

/// Reject all non-affine terms except the two distinct cubic factors;
/// show the affine part is planar and injective, and W transverse.
[[nodiscard]] std::optional<double> TripleDiagonal(const TripleVectorPoly& h,
                                                   const SeamExact3& normal)
{
    if (!TripleZero(h[2][0]) || !TripleZero(h[1][1]) || !TripleZero(h[0][2]) ||
        !TripleZero(h[2][2])) {
        return std::nullopt;
    }
    if (!TripleAffine(h, normal) || TripleDot(h[2][1], normal).IsZero()) {
        return std::nullopt;
    }
    if (TripleSame(h[2][1], h[1][2], 1.0)) {
        return -1.0;
    }
    if (TripleSame(h[2][1], h[1][2], -1.0)) {
        return 1.0;
    }
    return std::nullopt;
}

/// Affine spatial image on any of the exact three factors. Divide the
/// exact power coefficients by their common 2^4 scale in interval arithmetic.
[[nodiscard]] Bounds TriplePosition(const TripleVectorPoly& h, const Point3& origin,
                                    const Point2& xy)
{
    Bounds box = Exactly(ToVec(origin));
    for (std::size_t k = 0; k < box.size(); ++k) {
        const auto linear = Sum(h[0][0][k], Scaled(h[1][0][k], xy.X));
        const auto offset = Sum(linear, Scaled(h[0][1][k], xy.Y));
        box[k] = box[k] + Interval{0.0625} * ReducedEnclose(offset);
    }
    return box;
}

struct TripleEnd {
    Sample At;
    double GraphBound;
    double CoverBound;
};

/// Certify the exact endpoint lies inside the cover; its stored pcurve
/// endpoint and space pole are independently enclosed.
[[nodiscard]] std::optional<TripleEnd> TripleEndpoint(const TripleVectorPoly& h,
                                                      const BSplineSurface& plane,
                                                      const Vec3& normal, const Point2& xy,
                                                      const Context& ctx)
{
    const Bounds box = TriplePosition(h, plane.Poles[0], xy);
    if (!SeamFootInside(plane, box)) {
        return std::nullopt;
    }
    const Point3 point = Middle(box);
    const Point2 foot = SeamFoot(point, plane, normal);
    const auto gap = ProvedPoleGap(plane, point, foot, ctx.GetResolution());
    const double radius = DistanceBetween(MinusOf(box, Exactly(ToVec(point)))).GetUpper();
    if (!gap || !(radius <= ctx.GetResolution())) {
        return std::nullopt;
    }
    const Point2 uv{0.5 * (xy.X + 1.0), 0.5 * (xy.Y + 1.0)};
    return TripleEnd{{point, uv, foot, 0.0}, radius, *gap};
}

/// Affine endpoint certificates extend over the full line by convexity.
/// Both pcurves and the 3D curve share the same degree-one knot vector.
[[nodiscard]] std::optional<IntersectionBranch>
TripleBranch(const TripleEnd& node, const TripleEnd& end, const Context& ctx)
{
    auto branch = BranchOf({node.At, end.At});
    if (!branch) {
        return std::nullopt;
    }
    const DeviationCertificate a{std::max(node.GraphBound, end.GraphBound), 1};
    const DeviationCertificate b{std::max(node.CoverBound, end.CoverBound), 1};
    SetCertifiedBound(*branch, a, b, ctx, 0.0);
    return *branch;
}

/// Keep a distinct resolved six-end graph. Exact distinctness follows
/// from affine injectivity; numerical separation is also required.
[[nodiscard]] bool TripleSeparated(const TripleEnd& next, const std::vector<TripleEnd>& previous,
                                   const Context& ctx)
{
    for (const auto& p : previous) {
        const double distance =
            DistanceBetween(SeamOffset(next.At.Position, p.At.Position)).GetLower();
        const auto reach = Interval{next.GraphBound} + Interval{p.GraphBound} +
                           Interval{2.0} * Interval{ctx.GetResolution()};
        if (!(distance > reach.GetUpper())) {
            return false;
        }
    }
    return true;
}

/// Certify all six segments, or publish nothing.
[[nodiscard]] std::optional<SurfaceSurfaceIntersection>
TripleSegments(const TripleVectorPoly& h, const BSplineSurface& plane, const Vec3& normal,
               const double diagonal, const Context& ctx)
{
    const auto node = TripleEndpoint(h, plane, normal, Point2{0.0, 0.0}, ctx);
    if (!node) {
        return std::nullopt;
    }
    std::vector<TripleEnd> ends{*node};
    const std::array<Point2, 6> xy{{
        {-1.0, 0.0},
        {1.0, 0.0},
        {0.0, -1.0},
        {0.0, 1.0},
        {-1.0, -diagonal},
        {1.0, diagonal},
    }};
    SurfaceSurfaceIntersection result;
    for (const auto& p : xy) {
        const auto end = TripleEndpoint(h, plane, normal, p, ctx);
        if (!end || !TripleSeparated(*end, ends, ctx)) {
            return std::nullopt;
        }
        auto branch = TripleBranch(*node, *end, ctx);
        if (!branch) {
            return std::nullopt;
        }
        result.Branches.push_back(std::move(*branch));
        ends.push_back(*end);
    }
    return result;
}

/// Full biquadratic chart, with optional exact midpoint knots.
[[nodiscard]] bool TripleLayout(const BSplineSurface& s, const Box2& requested)
{
    return s.DegreeU == 2 && s.DegreeV == 2 && s.Weights.empty() &&
           SearchedDomain(s, requested) == Domain(s) && ReducedKnots(s.KnotsU, 2) &&
           ReducedKnots(s.KnotsV, 2);
}

/// Restricted ordinary triple node against an exact affine cover.
[[nodiscard]] std::optional<SurfaceSurfaceIntersection>
TripleNode(const BSplineSurface& s, const Box2& requested, const BSplineSurface& plane,
           const Box2& planeRequested, const Context& ctx)
{
    if (!TripleLayout(s, requested)) {
        return std::nullopt;
    }
    const auto cover = ReducedCover(plane, planeRequested);
    if (!cover || !ReducedExactDomain(s, plane) || !ReducedCoverPoles(plane, *cover)) {
        return std::nullopt;
    }
    const auto normal = PoleCoverNormal(*cover, ctx);
    const auto h = normal ? TripleGlobal(s, cover->Poles[0]) : std::nullopt;
    const auto diagonal = h ? TripleDiagonal(*h, SeamExactNormal(*cover)) : std::nullopt;
    return diagonal ? TripleSegments(*h, *cover, *normal, *diagonal, ctx) : std::nullopt;
}

/// Preserve operand-specific pcurves when the spline is on B.
[[nodiscard]] std::optional<SurfaceSurfaceIntersection>
TripleInEitherOrder(const BSplineSurface& a, const Box2& da, const BSplineSurface& b,
                    const Box2& db, const Context& ctx)
{
    if (auto result = TripleNode(a, da, b, db, ctx)) {
        return result;
    }
    if (auto result = TripleNode(b, db, a, da, ctx)) {
        return Swapped(std::move(*result));
    }
    return std::nullopt;
}
