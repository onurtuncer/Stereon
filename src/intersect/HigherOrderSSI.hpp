// SPDX-FileCopyrightText: 2026 Onur Tuncer and Stereon contributors
// SPDX-License-Identifier: MPL-2.0
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, you can obtain one at https://mozilla.org/MPL/2.0/.

// Included after ReducedTouch.hpp. Exact homogeneous quartic point
// certificate and bounded factorized branch-graph certificates. Every
// accepted height is reconstructed from the original stored poles.

using HigherPower = std::array<ReducedPoly, 5>;

/// Accept the supported even polynomial degrees for the higher-order chart.
[[nodiscard]] bool HigherDegree(const int degree)
{
    return degree == 2 || degree == 4;
}

/// Full polynomial chart, with optional exact midpoint refinement.
[[nodiscard]] bool HigherLayout(const BSplineSurface& s, const Box2& requested)
{
    return HigherDegree(s.DegreeU) && HigherDegree(s.DegreeV) && s.Weights.empty() &&
           SearchedDomain(s, requested) == Domain(s) && ReducedKnots(s.KnotsU, s.DegreeU) &&
           ReducedKnots(s.KnotsV, s.DegreeV);
}

/// Scalar net in original parameter order, unlike the transverse P0 net.
[[nodiscard]] ReducedNet HigherNet(const BSplineSurface& s, const BSplineSurface& plane)
{
    ReducedNet net{PoleCountU(s), PoleCountV(s), {}};
    const auto n = SeamExactNormal(plane);
    for (const Point3& p : s.Poles) {
        net.Values.push_back(DegenerateHeight(p, plane.Poles[0], n));
    }
    return net;
}

/// Accumulate a tensor-product power-basis contribution using expansion arithmetic.
void HigherAdd(HigherPower& h, const ReducedScalar& value, const ReducedBasis& u,
               const ReducedBasis& v)
{
    for (std::size_t i = 0; i < h.size(); ++i) {
        for (std::size_t j = 0; j < h[i].size(); ++j) {
            h[i][j] = Sum(h[i][j], Scaled(value, u[i] * v[j]));
        }
    }
}

/// Recover a piece's global centered power coefficients, with common
/// positive scaling 2^(p+q). All conversion coefficients are integers.
[[nodiscard]] HigherPower HigherPatch(const ReducedNet& net, const std::size_t p,
                                      const std::size_t q, const std::size_t a,
                                      const std::size_t b)
{
    HigherPower h{};
    for (std::size_t i = 0; i <= p; ++i) {
        const auto u = ReducedPowerBasis(p, i, a, net.Nu > p + 1);
        for (std::size_t j = 0; j <= q; ++j) {
            const auto v = ReducedPowerBasis(q, j, b, net.Nv > q + 1);
            HigherAdd(h, net.Values[(p * a + i) * net.Nv + q * b + j], u, v);
        }
    }
    return h;
}

/// Compare every power coefficient exactly, without a floating-point tolerance.
[[nodiscard]] bool HigherEqual(const HigherPower& a, const HigherPower& b)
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

/// Recover the exact signed height polynomial relative to the affine cover.
[[nodiscard]] std::optional<HigherPower> HigherHeight(const BSplineSurface& s,
                                                      const BSplineSurface& plane)
{
    const auto p = static_cast<std::size_t>(s.DegreeU);
    const auto q = static_cast<std::size_t>(s.DegreeV);
    ReducedNet net = HigherNet(s, plane);
    ReducedRaise(net, s.KnotsU, p, true);
    ReducedRaise(net, s.KnotsV, q, false);
    auto h = HigherPatch(net, p, q, 0, 0);
    for (std::size_t i = 0; i < (net.Nu - 1) / p; ++i) {
        for (std::size_t j = 0; j < (net.Nv - 1) / q; ++j) {
            if (!HigherEqual(h, HigherPatch(net, p, q, i, j))) {
                return std::nullopt;
            }
        }
    }
    return h;
}

/// A homogeneous binary quartic is definite iff its sign is fixed on
/// the projective charts (1,t) and (t,1), -1 <= t <= 1. Their union
/// covers every nonzero direction. A strict Bernstein proof on both
/// charts establishes an isolated zero without a nonsingular Hessian.
[[nodiscard]] bool HigherDefinite(const HigherPower& h)
{
    for (std::size_t i = 0; i < h.size(); ++i) {
        for (std::size_t j = 0; j < h[i].size(); ++j) {
            if (i + j != 4 && !h[i][j].IsZero()) {
                return false;
            }
        }
    }
    ReducedPoly first{};
    ReducedPoly second{};
    const double sign = h[4][0].GetSign() == Sign::Negative ? -1.0 : 1.0;
    for (std::size_t k = 0; k < first.size(); ++k) {
        first[k] = Scaled(h[4 - k][k], sign);
        second[k] = Scaled(h[k][4 - k], sign);
    }
    return ReducedPositive(first) && ReducedPositive(second);
}

/// Exact affine cover (including refined degree-one charts), scalar
/// power polynomial and normal. Reject all unsupported representations.
struct HigherSupport {
    BSplineSurface Cover;
    HigherPower Height;
    Vec3 Normal;
};

/// Establish the polynomial layout and exact domain/cover hypotheses before certification.
[[nodiscard]] std::optional<HigherSupport>
HigherSupportOf(const BSplineSurface& s, const Box2& requested, const BSplineSurface& plane,
                const Box2& planeRequested, const Context& ctx)
{
    if (!HigherLayout(s, requested) || !ReducedExactDomain(s, plane)) {
        return std::nullopt;
    }
    auto cover = ReducedCover(plane, planeRequested);
    if (!cover || !ReducedCoverPoles(plane, *cover)) {
        return std::nullopt;
    }
    const auto n = PoleCoverNormal(*cover, ctx);
    if (!n) {
        return std::nullopt;
    }
    auto h = HigherHeight(s, *cover);
    if (!h) {
        return std::nullopt;
    }
    return HigherSupport{std::move(*cover), std::move(*h), *n};
}

/// Rank-zero positive or negative definite homogeneous quartic.
[[nodiscard]] std::optional<IntersectionPoint>
HigherIsolated(const BSplineSurface& s, const Box2& requested, const BSplineSurface& plane,
               const Box2& planeRequested, const double tolerance, const Context& ctx)
{
    if (s.DegreeU != 4 || s.DegreeV != 4 || !(tolerance > 0.0)) {
        return std::nullopt;
    }
    const auto h = HigherSupportOf(s, requested, plane, planeRequested, ctx);
    if (!h || !HigherDefinite(h->Height)) {
        return std::nullopt;
    }
    return ReducedWitness(s, h->Cover, h->Normal, Interval{0.5}, tolerance, ctx);
}

/// Recognize complete factorizations, never just a leading jet. These
/// are the first bounded P2/P3/P4 branch topologies.
enum class HigherFactor { Triple, Cusp, Mixed };

struct HigherChart {
    bool Swap;
    bool FlipU;
    bool FlipV;
};

/// Read a coefficient after the chart permutation and parity-dependent sign changes.
[[nodiscard]] ReducedScalar HigherTerm(const HigherPower& h, const HigherChart& chart,
                                       const std::size_t i, const std::size_t j)
{
    const std::size_t a = chart.Swap ? j : i;
    const std::size_t b = chart.Swap ? i : j;
    const bool negative = (chart.FlipU && a % 2 != 0) != (chart.FlipV && b % 2 != 0);
    return Scaled(h[a][b], negative ? -1.0 : 1.0);
}

/// Positive and negative monomials of the three exact reference forms.
[[nodiscard]] int HigherReference(const HigherFactor kind, const std::size_t i,
                                  const std::size_t j)
{
    const std::array<std::size_t, 2> term{i, j};
    if (kind == HigherFactor::Cusp) {
        if (term == std::array<std::size_t, 2>{0, 2}) {
            return 1;
        }
        return term == std::array<std::size_t, 2>{3, 0} ? -1 : 0;
    }
    if (term == std::array<std::size_t, 2>{2, 1}) {
        return 1;
    }
    return kind == HigherFactor::Triple && term == std::array<std::size_t, 2>{1, 2} ? -1 : 0;
}

/// Check the complete coefficient identity for the selected canonical singularity.
[[nodiscard]] bool HigherMatches(const HigherPower& h, const HigherFactor kind,
                                 const HigherChart& chart)
{
    const auto scale =
        kind == HigherFactor::Cusp ? HigherTerm(h, chart, 0, 2) : HigherTerm(h, chart, 2, 1);
    if (scale.IsZero()) {
        return false;
    }
    for (std::size_t i = 0; i < h.size(); ++i) {
        for (std::size_t j = 0; j < h[i].size(); ++j) {
            const auto expected = Scaled(scale, static_cast<double>(HigherReference(kind, i, j)));
            if (!Difference(HigherTerm(h, chart, i, j), expected).IsZero()) {
                return false;
            }
        }
    }
    return true;
}

struct HigherMatch {
    HigherFactor Kind;
    HigherChart Chart;
};

/// Enumerate canonical factors and chart symmetries to find an exact match.
[[nodiscard]] std::optional<HigherMatch> HigherMatchOf(const HigherPower& h)
{
    for (const auto kind : {HigherFactor::Triple, HigherFactor::Cusp, HigherFactor::Mixed}) {
        for (const bool swap : {false, true}) {
            for (const bool u : {false, true}) {
                for (const bool v : {false, true}) {
                    const HigherChart chart{swap, u, v};
                    if (HigherMatches(h, kind, chart)) {
                        return HigherMatch{kind, chart};
                    }
                }
            }
        }
    }
    return std::nullopt;
}

/// Exact projection test: a difference parallel to the cover normal
/// vanishes under orthogonal projection. This proves that the projected
/// B-spline chart is affine, without relying on rounded inverse samples.
[[nodiscard]] bool HigherParallel(const SeamExact3& d, const SeamExact3& n)
{
    return SeamExactCrossAt(d, n, 1, 2).IsZero() && SeamExactCrossAt(d, n, 2, 0).IsZero() &&
           SeamExactCrossAt(d, n, 0, 1).IsZero();
}

/// Compute the Greville abscissa from the knot sequence for affine reconstruction.
[[nodiscard]] double HigherGreville(const std::vector<double>& knots, const std::size_t p,
                                    const std::size_t i)
{
    double sum = 0.0;
    for (std::size_t k = 1; k <= p; ++k) {
        sum += knots[i + k];
    }
    return sum / static_cast<double>(p);
}

/// Subtract the proposed affine combination using exact expansion coordinates.
[[nodiscard]] SeamExact3 HigherResidual(const SeamExact3& actual, const SeamExact3& u,
                                        const SeamExact3& v, const double a, const double b)
{
    SeamExact3 result{};
    for (std::size_t k = 0; k < result.size(); ++k) {
        result[k] = Difference(actual[k], Sum(Scaled(u[k], a), Scaled(v[k], b)));
    }
    return result;
}

/// Greville values are exact binary fractions for degrees two/four and
/// the admitted knots. Verify every pole, including refined charts.
[[nodiscard]] bool HigherAffineProjection(const BSplineSurface& s, const BSplineSurface& cover)
{
    const auto n = SeamExactNormal(cover);
    const std::size_t nv = PoleCountV(s);
    const auto& base = s.Poles.front();
    const auto u = SeamExactOffset(s.Poles[(PoleCountU(s) - 1) * nv], base);
    const auto v = SeamExactOffset(s.Poles[nv - 1], base);
    for (std::size_t i = 0; i < PoleCountU(s); ++i) {
        const double a = HigherGreville(s.KnotsU, static_cast<std::size_t>(s.DegreeU), i);
        for (std::size_t j = 0; j < nv; ++j) {
            const double b = HigherGreville(s.KnotsV, static_cast<std::size_t>(s.DegreeV), j);
            const auto d = SeamExactOffset(s.Poles[i * nv + j], base);
            if (!HigherParallel(HigherResidual(d, u, v, a, b), n)) {
                return false;
            }
        }
    }
    return true;
}

using HigherUV = std::array<Interval, 2>;

/// Enclosed orthogonal projection onto the cover parameter chart.
[[nodiscard]] HigherUV HigherFoot(const BSplineSurface& cover, const Bounds& p)
{
    const auto& base = cover.Poles[0];
    const Bounds d = MinusOf(p, Exactly(ToVec(base)));
    const auto u = SeamOffset(cover.Poles[2], base);
    const auto v = SeamOffset(cover.Poles[1], base);
    const auto n = CrossOf(u, v);
    const auto nn = DotOf(n, n);
    return {DotOf(CrossOf(d, v), n) / nn, DotOf(CrossOf(u, d), n) / nn};
}

/// A certified injective affine map from source parameters into the
/// cover, whose entire rectangle is strictly inside the cover.
struct HigherProjection {
    HigherUV Base;
    HigherUV Du;
    HigherUV Dv;
};

/// Require both enclosed parameters to be strictly inside the unit chart.
[[nodiscard]] bool HigherInterior(const HigherUV& p)
{
    const auto inside = [](const Interval& t) { return t.GetLower() > 0.0 && t.GetUpper() < 1.0; };
    return std::ranges::all_of(p, inside);
}

/// Prove and recover the affine projection of the graph onto the covering chart.
[[nodiscard]] std::optional<HigherProjection> HigherProject(const BSplineSurface& s,
                                                            const BSplineSurface& cover)
{
    if (!HigherAffineProjection(s, cover)) {
        return std::nullopt;
    }
    const std::size_t nv = PoleCountV(s);
    const auto p = HigherFoot(cover, Exactly(ToVec(s.Poles.front())));
    const auto q = HigherFoot(cover, Exactly(ToVec(s.Poles[(PoleCountU(s) - 1) * nv])));
    const auto r = HigherFoot(cover, Exactly(ToVec(s.Poles[nv - 1])));
    const auto t = HigherFoot(cover, Exactly(ToVec(s.Poles.back())));
    if (!HigherInterior(p) || !HigherInterior(q) || !HigherInterior(r) || !HigherInterior(t)) {
        return std::nullopt;
    }
    const HigherUV u{q[0] - p[0], q[1] - p[1]};
    const HigherUV v{r[0] - p[0], r[1] - p[1]};
    const Interval det = u[0] * v[1] - u[1] * v[0];
    if (!(det.GetLower() > 0.0 || det.GetUpper() < 0.0)) {
        return std::nullopt;
    }
    return HigherProjection{p, u, v};
}

/// Map canonical interval parameters through the matched chart symmetry.
[[nodiscard]] HigherUV HigherMap(const HigherChart& chart, HigherUV p)
{
    if (chart.Swap) {
        std::swap(p[0], p[1]);
    }
    if (chart.FlipU) {
        p[0] = Interval{1.0} - p[0];
    }
    if (chart.FlipV) {
        p[1] = Interval{1.0} - p[1];
    }
    return p;
}

/// Enclose the corresponding affine-cover parameters.
[[nodiscard]] HigherUV HigherOnCover(const HigherProjection& m, const HigherUV& p)
{
    return {m.Base[0] + m.Du[0] * p[0] + m.Dv[0] * p[1],
            m.Base[1] + m.Du[1] * p[0] + m.Dv[1] * p[1]};
}

/// Lift interval cover parameters to enclosed spatial coordinates.
[[nodiscard]] Bounds HigherLift(const BSplineSurface& cover, const HigherUV& p)
{
    const auto b = Exactly(ToVec(cover.Poles[0]));
    const auto u = SeamOffset(cover.Poles[2], cover.Poles[0]);
    const auto v = SeamOffset(cover.Poles[1], cover.Poles[0]);
    return {b[0] + p[0] * u[0] + p[1] * v[0], b[1] + p[0] * u[1] + p[1] * v[1],
            b[2] + p[0] * u[2] + p[1] * v[2]};
}

/// Exact reference control points in canonical source coordinates. A
/// cubic cusp half is (u,v)=(1/2+t^2/2,1/2 +/- t^3/2).
struct HigherPiece {
    std::vector<HigherUV> Poles;
    bool Tangent;
};

/// Construct a point interval in the canonical unit chart.
[[nodiscard]] HigherUV HigherAt(const double u, const double v)
{
    return {Interval{u}, Interval{v}};
}

/// Enumerate the canonical half-branches, preserving the repeated-factor tangency.
[[nodiscard]] std::vector<HigherPiece> HigherPieces(const HigherFactor kind)
{
    const auto node = HigherAt(0.5, 0.5);
    if (kind == HigherFactor::Cusp) {
        const HigherUV middle{Interval{2.0} / Interval{3.0}, Interval{0.5}};
        return {{{node, node, middle, HigherAt(1.0, 0.0)}, false},
                {{node, node, middle, HigherAt(1.0, 1.0)}, false}};
    }
    const bool tangent = kind == HigherFactor::Mixed;
    std::vector<HigherPiece> pieces{
        {{node, HigherAt(0.0, 0.5)}, false},
        {{node, HigherAt(1.0, 0.5)}, false},
        {{node, HigherAt(0.5, 0.0)}, tangent},
        {{node, HigherAt(0.5, 1.0)}, tangent},
    };
    if (kind == HigherFactor::Triple) {
        pieces.push_back({{node, HigherAt(0.0, 0.0)}, false});
        pieces.push_back({{node, HigherAt(1.0, 1.0)}, false});
    }
    return pieces;
}

/// Reference-space pole enclosures bound the geometric error of the
/// emitted Bezier by convexity. All three curves share the same degree.
struct HigherCurves {
    std::vector<Point3> Space;
    std::vector<Point2> Source;
    std::vector<Point2> Cover;
    double Error = 0.0;
};

/// Construct synchronized spatial and two parameter-space control enclosures.
[[nodiscard]] HigherCurves HigherControl(const HigherPiece& piece, const HigherChart& chart,
                                         const HigherProjection& m, const BSplineSurface& cover)
{
    HigherCurves curves;
    for (const auto& p : piece.Poles) {
        const auto a = HigherMap(chart, p);
        const auto b = HigherOnCover(m, a);
        const auto box = HigherLift(cover, b);
        const auto point = Middle(box);
        const auto radius = DistanceBetween(MinusOf(box, Exactly(ToVec(point)))).GetUpper();
        curves.Error = std::max(curves.Error, radius);
        curves.Space.push_back(point);
        curves.Source.push_back({Midpoint(a[0]), Midpoint(a[1])});
        curves.Cover.push_back({Midpoint(b[0]), Midpoint(b[1])});
    }
    return curves;
}

/// Publish a branch only when its accumulated error is within the context resolution.
[[nodiscard]] Result<IntersectionBranch> HigherBranch(HigherCurves curves, const bool tangent,
                                                      const Context& ctx)
{
    if (!(curves.Error <= ctx.GetResolution())) {
        return Fail(ErrorCode::CertificationFailed, "Higher-order reference pole enclosure");
    }
    const auto degree = static_cast<int>(curves.Space.size() - 1);
    const auto count = curves.Space.size();
    std::vector<double> knots(count, 0.0);
    knots.insert(knots.end(), count, 1.0);
    STEREON_TRY(BSplineCurve xyz, MakeBSplineCurve(degree, knots, std::move(curves.Space)));
    STEREON_TRY(BSplineCurve2d a, MakeBSplineCurve(degree, knots, std::move(curves.Source)));
    STEREON_TRY(BSplineCurve2d b, MakeBSplineCurve(degree, knots, std::move(curves.Cover)));
    auto branch = Crossing(Curve(std::move(xyz)), Curve2d(std::move(a)), Curve2d(std::move(b)),
                           Interval{0.0, 1.0});
    if (tangent) {
        branch.Contact = ContactType::Tangential;
        branch.Transition = SideTransition::SameSide;
    }
    return branch;
}

/// Check the stored curves share the exact published node and have
/// distinct external endpoints outside the resolution ball.
[[nodiscard]] bool HigherConnected(const SurfaceSurfaceIntersection& result, double resolution)
{
    if (result.Branches.empty()) {
        return false;
    }
    const auto node = Eval(result.Branches.front().Curve3d, 0.0);
    std::vector<Point3> ends;
    for (const auto& branch : result.Branches) {
        const auto end = Eval(branch.Curve3d, 1.0);
        if (Eval(branch.Curve3d, 0.0) != node || !(Distance(node, end) > resolution)) {
            return false;
        }
        const auto tooClose = [&](const Point3& p) { return !(Distance(p, end) > resolution); };
        if (std::ranges::any_of(ends, tooClose)) {
            return false;
        }
        ends.push_back(end);
    }
    return true;
}

/// Publish every half-branch or none. Exact polynomial factorization and
/// the injective projected chart prove completeness and incidence;
/// independent native deviation certificates check the stored curves.
[[nodiscard]] std::optional<SurfaceSurfaceIntersection>
HigherGraph(const BSplineSurface& s, const Box2& requested, const BSplineSurface& plane,
            const Box2& planeRequested, const Context& ctx)
{
    const auto support = HigherSupportOf(s, requested, plane, planeRequested, ctx);
    if (!support) {
        return std::nullopt;
    }
    const auto match = HigherMatchOf(support->Height);
    const auto projection = match ? HigherProject(s, support->Cover) : std::nullopt;
    if (!projection) {
        return std::nullopt;
    }
    SurfaceSurfaceIntersection result;
    const Surface a{s};
    const Surface b{plane};
    for (const auto& piece : HigherPieces(match->Kind)) {
        auto curves = HigherControl(piece, match->Chart, *projection, support->Cover);
        auto branch = HigherBranch(std::move(curves), piece.Tangent, ctx);
        if (!branch || !Keep(result, std::move(*branch), a, b, ctx)) {
            return std::nullopt;
        }
    }
    if (!HigherConnected(result, ctx.GetResolution())) {
        return std::nullopt;
    }
    return result;
}
