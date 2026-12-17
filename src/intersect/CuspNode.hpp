// SPDX-FileCopyrightText: 2026 Onur Tuncer and Stereon contributors
// SPDX-License-Identifier: MPL-2.0
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

// Included after TripleNode.hpp. For a full degree-(3,2) polynomial chart,
// prove S=P+Ux+Vy+W(y^2-d*x^3), d=+/-1, in centered coordinates.
// The normal determinant then vanishes precisely at x=d*t^2, y=+/-t^3,
// 0<=t<=1. These two cubic Bezier curves are complete and meet at the cusp.
// Exact coefficient reconstruction proves the topology; outward interval
// control-pole errors and a global derivative bound certify the stored
// cubic curves and both pcurves, including at the singular endpoint.

using CuspVectorPoly = std::array<std::array<SeamExact3, 5>, 5>;

/// Put the cubic coordinate first, independently of operand chart order.
[[nodiscard]] ReducedNet CuspCoordinateNet(const BSplineSurface& s, const Point3& origin,
                                            const std::size_t coordinate)
{
    const bool alongU = s.DegreeU == 3;
    const std::size_t nu = PoleCountU(s);
    const std::size_t nv = PoleCountV(s);
    ReducedNet net{alongU ? nu : nv, alongU ? nv : nu, {}};
    for (std::size_t i = 0; i < net.Nu; ++i) {
        for (std::size_t j = 0; j < net.Nv; ++j) {
            const std::size_t k = alongU ? i * nv + j : j * nv + i;
            net.Values.push_back(SeamExactOffset(s.Poles[k], origin)[coordinate]);
        }
    }
    ReducedRaise(net, alongU ? s.KnotsU : s.KnotsV, 3, true);
    ReducedRaise(net, alongU ? s.KnotsV : s.KnotsU, 2, false);
    return net;
}

/// Global centered polynomial of a single piece, scaled by 2^5.
[[nodiscard]] QuarticHeight CuspPatch(const ReducedNet& net, const std::size_t u,
                                      const std::size_t v)
{
    QuarticHeight h{};
    for (std::size_t i = 0; i < 4; ++i) {
        const auto bu = ReducedPowerBasis(3, i, u, net.Nu > 4);
        for (std::size_t j = 0; j < 3; ++j) {
            const auto bv = ReducedPowerBasis(2, j, v, net.Nv > 3);
            QuarticAccumulate(h, net.Values[(3 * u + i) * net.Nv + 2 * v + j], bu, bv);
        }
    }
    return h;
}

/// Recover one exact coordinate polynomial consistently across all refined pieces.
[[nodiscard]] std::optional<QuarticHeight> CuspGlobalCoordinate(const ReducedNet& net)
{
    const auto h = CuspPatch(net, 0, 0);
    for (std::size_t i = 0; i < (net.Nu - 1) / 3; ++i) {
        for (std::size_t j = 0; j < (net.Nv - 1) / 2; ++j) {
            if (!QuarticEqual(h, CuspPatch(net, i, j))) {
                return std::nullopt;
            }
        }
    }
    return h;
}

/// All stored pieces must reconstruct the same vector polynomial.
[[nodiscard]] std::optional<CuspVectorPoly> CuspGlobal(const BSplineSurface& s,
                                                       const Point3& origin)
{
    CuspVectorPoly h{};
    for (std::size_t k = 0; k < 3; ++k) {
        const auto c = CuspGlobalCoordinate(CuspCoordinateNet(s, origin, k));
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

/// Only the affine part and the two cusp monomials may be nonzero.
[[nodiscard]] bool CuspAllowed(const std::size_t i, const std::size_t j)
{
    return i + j <= 1 || (i == 0 && j == 2) || (i == 3 && j == 0);
}

/// Reject coefficients outside the supported semicubical cusp monomials.
[[nodiscard]] bool CuspSparse(const CuspVectorPoly& h)
{
    for (std::size_t i = 0; i < h.size(); ++i) {
        for (std::size_t j = 0; j < h[i].size(); ++j) {
            if (!CuspAllowed(i, j) && !TripleZero(h[i][j])) {
                return false;
            }
        }
    }
    return true;
}

/// The affine part is an injective planar chart.
[[nodiscard]] bool CuspAffine(const CuspVectorPoly& h, const SeamExact3& normal)
{
    TripleVectorPoly affine{};
    affine[0][0] = h[0][0];
    affine[1][0] = h[1][0];
    affine[0][1] = h[0][1];
    return TripleAffine(affine, normal);
}

/// Certify the complete scalar support equation, not just its Taylor jet.
[[nodiscard]] std::optional<double> CuspDirection(const CuspVectorPoly& h,
                                                  const SeamExact3& normal)
{
    if (!CuspSparse(h) || !CuspAffine(h, normal) || TripleDot(h[0][2], normal).IsZero()) {
        return std::nullopt;
    }
    if (TripleSame(h[3][0], h[0][2], -1.0)) {
        return 1.0;
    }
    if (TripleSame(h[3][0], h[0][2], 1.0)) {
        return -1.0;
    }
    return std::nullopt;
}

/// Enclosed vector coefficients after removing the common positive scale.
[[nodiscard]] Bounds CuspVector(const SeamExact3& v)
{
    constexpr double Scale = 0.03125;
    return {Interval{Scale} * ReducedEnclose(v[0]), Interval{Scale} * ReducedEnclose(v[1]),
            Interval{Scale} * ReducedEnclose(v[2])};
}

struct CuspFrame {
    Bounds Origin;
    Bounds U;
    Bounds V;
    Interval Lu;
    Interval Lv;
};

/// Global Lipschitz bounds in centered coordinates, using |x|,|y|<=1.
/// The cubic coefficient has the same vector norm as the quadratic one.
[[nodiscard]] CuspFrame CuspFrameOf(const CuspVectorPoly& h, const Point3& origin)
{
    const auto u = CuspVector(h[1][0]);
    const auto v = CuspVector(h[0][1]);
    const auto w = DistanceBetween(CuspVector(h[0][2]));
    const auto p = CuspVector(h[0][0]);
    const auto base = Exactly(ToVec(origin));
    return {{base[0] + p[0], base[1] + p[1], base[2] + p[2]}, u, v,
            DistanceBetween(u) + Interval{3.0} * w, DistanceBetween(v) + Interval{2.0} * w};
}

/// The ideal cubic Bezier controls of d*t^2 and +/-t^3.
[[nodiscard]] std::array<Interval, 2> CuspIdeal(const std::size_t k, const double direction,
                                                const double side)
{
    const std::array<Interval, 4> square{Interval{0.0}, Interval{0.0},
                                         Interval{1.0} / Interval{3.0}, Interval{1.0}};
    return {Interval{direction} * square[k], Interval{k == 3 ? side : 0.0}};
}

/// Enclose the spatial position obtained from the certified affine cusp chart.
[[nodiscard]] Bounds CuspSpatial(const CuspFrame& f, const std::array<Interval, 2>& xy)
{
    Bounds p{};
    for (std::size_t k = 0; k < p.size(); ++k) {
        p[k] = f.Origin[k] + f.U[k] * xy[0] + f.V[k] * xy[1];
    }
    return p;
}

/// Select a stored control in the original unit chart and enclose its
/// error in centered coordinates. Clamping is applied only to roundoff
/// of the proposed representative, not to the exact certificate.
struct CuspParameter {
    double At;
    Interval Error;
};

/// Convert a centered interval to unit parameters with an explicit rounding bound.
[[nodiscard]] CuspParameter CuspParam(const Interval& x)
{
    const Interval unit = (x + Interval{1.0}) * Interval{0.5};
    const double p = std::clamp(Midpoint(unit), 0.0, 1.0);
    const Interval actual = Interval{2.0} * Interval{p} - Interval{1.0};
    const Interval d = actual - x;
    return {p, Interval{0.0, std::max(std::abs(d.GetLower()), std::abs(d.GetUpper()))}};
}

struct CuspPoles {
    std::vector<Point3> Space;
    std::vector<Point2> Graph;
    std::vector<Point2> Cover;
    double GraphBound = 0.0;
    double CoverBound = 0.0;
};

/// A control-pole enclosure of the ideal curve, plus the Lipschitz
/// propagation of graph pcurve rounding. Convexity bounds the errors
/// of the entire cubic; no singular derivative inversion is required.
[[nodiscard]] bool CuspAddPole(CuspPoles& poles, const CuspFrame& f,
                                const BSplineSurface& plane, const Vec3& normal,
                                const std::array<Interval, 2>& xy, const bool alongU,
                                const Context& ctx)
{
    const Bounds box = CuspSpatial(f, xy);
    if (!SeamFootInside(plane, box)) {
        return false;
    }
    const Point3 p = Middle(box);
    const Point2 foot = SeamFoot(p, plane, normal);
    const auto cover = ProvedPoleGap(plane, p, foot, ctx.GetResolution());
    const auto u = CuspParam(xy[0]);
    const auto v = CuspParam(xy[1]);
    const auto radius = DistanceBetween(MinusOf(box, Exactly(ToVec(p))));
    const double bound = (radius + f.Lu * u.Error + f.Lv * v.Error).GetUpper();
    if (!cover || !(bound <= ctx.GetResolution())) {
        return false;
    }
    poles.Space.push_back(p);
    poles.Graph.push_back(alongU ? Point2{u.At, v.At} : Point2{v.At, u.At});
    poles.Cover.push_back(foot);
    poles.GraphBound = std::max(poles.GraphBound, bound);
    poles.CoverBound = std::max(poles.CoverBound, *cover);
    return true;
}

/// The four cubic controls, all certified in the original charts.
[[nodiscard]] std::optional<CuspPoles> CuspControls(const CuspFrame& f,
                                                    const BSplineSurface& plane,
                                                    const Vec3& normal, const bool alongU,
                                                    const double direction, const double side,
                                                    const Context& ctx)
{
    CuspPoles poles;
    for (std::size_t k = 0; k < 4; ++k) {
        if (!CuspAddPole(poles, f, plane, normal, CuspIdeal(k, direction, side), alongU, ctx)) {
            return std::nullopt;
        }
    }
    return poles;
}

/// The common first three stored controls and opposite strict sides of
/// the common tangent prove the two output cubics meet only at the node:
/// the signed tangent-plane determinant along each is t^3 times its
/// endpoint determinant. The endpoints and tangent must be resolved.
[[nodiscard]] bool CuspConnected(const CuspPoles& a, const CuspPoles& b, const Vec3& normal,
                                  const Context& ctx)
{
    if (!std::ranges::equal(a.Space.begin(), a.Space.begin() + 3, b.Space.begin(),
                            b.Space.begin() + 3) ||
        a.Space[0] != a.Space[1]) {
        return false;
    }
    const auto tangent = SeamOffset(a.Space[2], a.Space[0]);
    const auto left = SeamOffset(a.Space[3], a.Space[0]);
    const auto right = SeamOffset(b.Space[3], b.Space[0]);
    const auto axis = Exactly(normal);
    const Interval l = DotOf(CrossOf(tangent, left), axis);
    const Interval r = DotOf(CrossOf(tangent, right), axis);
    const double reach = (Interval{2.0} * Interval{ctx.GetResolution()}).GetUpper();
    if (!(DistanceBetween(tangent).GetLower() > reach) ||
        !(DistanceBetween(SeamOffset(a.Space[3], b.Space[3])).GetLower() > reach)) {
        return false;
    }
    return (l.GetLower() > 0.0 && r.GetUpper() < 0.0) ||
           (r.GetLower() > 0.0 && l.GetUpper() < 0.0);
}

/// Cubic space and pcurves share an exact unit knot vector. The bounds
/// proved above apply to these stored controls without any fitting.
[[nodiscard]] Result<IntersectionBranch> CuspBranch(CuspPoles poles, const Context& ctx)
{
    const std::vector<double> knots{0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0};
    STEREON_TRY(BSplineCurve c, MakeBSplineCurve(3, knots, std::move(poles.Space)));
    STEREON_TRY(BSplineCurve2d a, MakeBSplineCurve(3, knots, std::move(poles.Graph)));
    STEREON_TRY(BSplineCurve2d b, MakeBSplineCurve(3, knots, std::move(poles.Cover)));
    auto branch = Crossing(Curve(std::move(c)), Curve2d(std::move(a)), Curve2d(std::move(b)),
                           Interval{0.0, 1.0});
    SetCertifiedBound(branch, DeviationCertificate{poles.GraphBound, 1},
                      DeviationCertificate{poles.CoverBound, 1}, ctx, 0.0);
    return branch;
}

/// Atomic publication: both incident pieces, or neither.
[[nodiscard]] std::optional<SurfaceSurfaceIntersection>
CuspPieces(const CuspVectorPoly& h, const BSplineSurface& plane, const Vec3& normal,
           const bool alongU, const double direction, const Context& ctx)
{
    const auto f = CuspFrameOf(h, plane.Poles[0]);
    auto a = CuspControls(f, plane, normal, alongU, direction, -1.0, ctx);
    auto b = CuspControls(f, plane, normal, alongU, direction, 1.0, ctx);
    if (!a || !b || !CuspConnected(*a, *b, normal, ctx)) {
        return std::nullopt;
    }
    auto left = CuspBranch(std::move(*a), ctx);
    auto right = CuspBranch(std::move(*b), ctx);
    if (!left || !right) {
        return std::nullopt;
    }
    SurfaceSurfaceIntersection result;
    result.Branches.push_back(std::move(*left));
    result.Branches.push_back(std::move(*right));
    return result;
}

/// Require the exact supported polynomial degrees and full requested domain.
[[nodiscard]] bool CuspLayout(const BSplineSurface& s, const Box2& requested)
{
    const bool degrees = (s.DegreeU == 3 && s.DegreeV == 2) ||
                         (s.DegreeU == 2 && s.DegreeV == 3);
    return degrees && s.Weights.empty() && SearchedDomain(s, requested) == Domain(s) &&
           ReducedKnots(s.KnotsU, s.DegreeU) && ReducedKnots(s.KnotsV, s.DegreeV);
}

/// Exact polynomial cusp against an affine cover, including midpoint knots.
[[nodiscard]] std::optional<SurfaceSurfaceIntersection>
CuspNode(const BSplineSurface& s, const Box2& requested, const BSplineSurface& plane,
         const Box2& planeRequested, const Context& ctx)
{
    if (!CuspLayout(s, requested)) {
        return std::nullopt;
    }
    const auto cover = ReducedCover(plane, planeRequested);
    if (!cover || !ReducedExactDomain(s, plane) || !ReducedCoverPoles(plane, *cover)) {
        return std::nullopt;
    }
    const auto n = PoleCoverNormal(*cover, ctx);
    const auto h = n ? CuspGlobal(s, cover->Poles[0]) : std::nullopt;
    const auto direction = h ? CuspDirection(*h, SeamExactNormal(*cover)) : std::nullopt;
    if (!direction) {
        return std::nullopt;
    }
    return CuspPieces(*h, *cover, *n, s.DegreeU == 3, *direction, ctx);
}

/// Preserve operand-specific pcurves, keeping the triple node path first.
[[nodiscard]] std::optional<SurfaceSurfaceIntersection>
HigherOrderNodes(const BSplineSurface& a, const Box2& da, const BSplineSurface& b,
                 const Box2& db, const Context& ctx)
{
    if (auto result = TripleInEitherOrder(a, da, b, db, ctx)) {
        return result;
    }
    if (auto result = CuspNode(a, da, b, db, ctx)) {
        return result;
    }
    if (auto result = CuspNode(b, db, a, da, ctx)) {
        return Swapped(std::move(*result));
    }
    return std::nullopt;
}
