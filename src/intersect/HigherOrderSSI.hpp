// SPDX-FileCopyrightText: 2026 Onur Tuncer and Stereon contributors
// SPDX-License-Identifier: MPL-2.0
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, you can obtain one at https://mozilla.org/MPL/2.0/.

// Included after ReducedTouch.hpp. Exact homogeneous quartic point
// certificate and bounded factorized branch-graph certificates. Every
// accepted height is reconstructed from the original stored poles.

using HigherPower = ExactSquarePower<5>;

/// Accept the supported even polynomial degrees for the higher-order chart.
[[nodiscard]] bool HigherDegree(const int degree)
{
    return degree == 2 || degree == 4;
}

/// Accept only the positive power-of-two weights 1/2, 1 and 2.
[[nodiscard]] bool HigherDyadicWeight(const double w)
{
    return w == 0.5 || w == 1.0 || w == 2.0;
}

/// The supported even degrees on both axes with reduced clamped knots.
[[nodiscard]] bool HigherEvenChart(const BSplineSurface& s)
{
    return HigherDegree(s.DegreeU) && HigherDegree(s.DegreeV) &&
           ReducedKnots(s.KnotsU, s.DegreeU) && ReducedKnots(s.KnotsV, s.DegreeV);
}

/// Full polynomial chart for graphs; point certificates additionally
/// admit interior trims and positive power-of-two weights in [1/2, 2].
/// This bounded weight range preserves the existing exact exponent budget.
[[nodiscard]] bool HigherLayout(const BSplineSurface& s, const Box2& requested,
                                const bool pointOnly)
{
    if (!HigherEvenChart(s)) {
        return false;
    }
    const Box2 domain = SearchedDomain(s, requested);
    if (!pointOnly) {
        return s.Weights.empty() && domain == Domain(s);
    }
    return !domain.X.IsEmpty() && !domain.Y.IsEmpty() &&
           std::ranges::all_of(s.Weights, HigherDyadicWeight);
}

/// Exact homogeneous signed-height numerator in original parameter order.
/// For positive weights its zeros and signs are those of the rational
/// height. Polynomial charts are the special case of unit weights.
[[nodiscard]] ReducedNet HigherNet(const BSplineSurface& s, const BSplineSurface& plane)
{
    ReducedNet net{PoleCountU(s), PoleCountV(s), {}};
    const auto n = SeamExactNormal(plane);
    for (std::size_t i = 0; i < s.Poles.size(); ++i) {
        const double w = s.Weights.empty() ? 1.0 : s.Weights[i];
        net.Values.push_back(Scaled(DegenerateHeight(s.Poles[i], plane.Poles[0], n), w));
    }
    return net;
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
    return ExactGlobalPower<5>(net, p, q);
}

/// True when every coefficient that `allowed` does not admit is exactly zero.
template <class Power, class Allowed>
[[nodiscard]] bool HigherOnlyTerms(const Power& h, const Allowed& allowed)
{
    for (std::size_t i = 0; i < h.size(); ++i) {
        for (std::size_t j = 0; j < h[i].size(); ++j) {
            if (!allowed(i, j) && !h[i][j].IsZero()) {
                return false;
            }
        }
    }
    return true;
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

/// Translate one polynomial axis by an exact dyadic shift. Repeated
/// expansion scaling avoids rounding a power of the shift.
[[nodiscard]] HigherPower HigherShiftAxis(const HigherPower& h, const double shift,
                                          const bool alongU)
{
    HigherPower translated{};
    for (std::size_t i = 0; i < h.size(); ++i) {
        for (std::size_t j = 0; j < h[i].size(); ++j) {
            const auto degree = alongU ? i : j;
            auto term = h[i][j];
            for (std::size_t k = degree + 1; k-- > 0;) {
                auto& to = alongU ? translated[k][j] : translated[i][k];
                to = Sum(to, Scaled(term, static_cast<double>(ReducedChoose(degree, k))));
                if (k > 0) {
                    term = Scaled(term, shift);
                }
            }
        }
    }
    return translated;
}

/// Propose a bounded dyadic shift from an interval estimate. The grid
/// bounds the exponent cost of subsequent exact expansion products.
/// This is only a candidate: the full translated polynomial must certify.
[[nodiscard]] std::optional<double> HigherShiftCandidate(const Interval& x)
{
    if (!x.IsBounded() || x.GetLower() <= -1.0 || x.GetUpper() >= 1.0) {
        return std::nullopt;
    }
    constexpr double Grid = 4096.0;
    return std::round(Midpoint(x) * Grid) / Grid;
}

/// Recover the translation of a homogeneous quartic from its pure cubic
/// coefficients. The coupled equations account for x^3 y and x y^3.
/// A singular system or a non-dyadic candidate simply declines.
[[nodiscard]] std::optional<Point2> HigherQuarticShift(const HigherPower& h)
{
    const Interval a = Interval{4.0} * ReducedEnclose(h[4][0]);
    const Interval d = Interval{4.0} * ReducedEnclose(h[0][4]);
    if (Contains(a, 0.0) || Contains(d, 0.0)) {
        return std::nullopt;
    }
    const Interval b = ReducedEnclose(h[3][1]) / a;
    const Interval c = ReducedEnclose(h[1][3]) / d;
    const Interval f = -ReducedEnclose(h[3][0]) / a;
    const Interval g = -ReducedEnclose(h[0][3]) / d;
    const Interval determinant = Interval{1.0} - b * c;
    if (Contains(determinant, 0.0)) {
        return std::nullopt;
    }
    const auto x = HigherShiftCandidate((f - b * g) / determinant);
    const auto y = HigherShiftCandidate((g - c * f) / determinant);
    if (!x || !y) {
        return std::nullopt;
    }
    return Point2{*x, *y};
}

/// Recover the unique point of a translated homogeneous quartic. Reject
/// any degree above four before the bounded translation and then prove
/// every coefficient, including the constant term, at the candidate.
[[nodiscard]] std::optional<Point2> HigherQuarticRoot(const HigherPower& h)
{
    if (HigherDefinite(h)) {
        return Point2{0.5, 0.5};
    }
    for (std::size_t i = 0; i < h.size(); ++i) {
        for (std::size_t j = 0; j < h[i].size(); ++j) {
            if (i + j > 4 && !h[i][j].IsZero()) {
                return std::nullopt;
            }
        }
    }
    const auto shift = HigherQuarticShift(h);
    if (!shift) {
        return std::nullopt;
    }
    const auto translated = HigherShiftAxis(HigherShiftAxis(h, shift->X, true), shift->Y, false);
    if (!HigherDefinite(translated)) {
        return std::nullopt;
    }
    return Point2{0.5 * (1.0 + shift->X), 0.5 * (1.0 + shift->Y)};
}

/// An isolated contact is admissible only strictly inside the searched
/// source chart. In particular, a trim excluding the root cannot publish it.
[[nodiscard]] bool HigherRootInside(const Box2& domain, const Point2& at)
{
    const bool u = domain.X.GetLower() < at.X && at.X < domain.X.GetUpper();
    const bool v = domain.Y.GetLower() < at.Y && at.Y < domain.Y.GetUpper();
    return u && v;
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
                const Box2& planeRequested, const Context& ctx, const bool pointOnly = false)
{
    if (!HigherLayout(s, requested, pointOnly) || !ReducedExactDomain(s, plane)) {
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
    const auto h = HigherSupportOf(s, requested, plane, planeRequested, ctx, true);
    const auto root = h ? HigherQuarticRoot(h->Height) : std::nullopt;
    if (!root || !HigherRootInside(SearchedDomain(s, requested), *root)) {
        return std::nullopt;
    }
    const Interval u{root->X};
    const Interval v{root->Y};
    return ReducedWitnessAt(s, h->Cover, h->Normal, u, v, tolerance, ctx);
}

/// Recover one Cartesian component as an exact global power polynomial.
/// Remove the positive degree-dependent scaling used by ExactGlobalPower
/// so coordinates from different-degree surfaces can be compared.
[[nodiscard]] std::optional<HigherPower> HigherCoordinate(const BSplineSurface& s,
                                                          const std::size_t axis)
{
    const auto p = static_cast<std::size_t>(s.DegreeU);
    const auto q = static_cast<std::size_t>(s.DegreeV);
    ReducedNet net{PoleCountU(s), PoleCountV(s), {}};
    for (const Point3& point : s.Poles) {
        net.Values.push_back(SeamExactOffset(point, Point3{})[axis]);
    }
    ReducedRaise(net, s.KnotsU, p, true);
    ReducedRaise(net, s.KnotsV, q, false);
    auto h = ExactGlobalPower<5>(net, p, q);
    if (h) {
        const double factor = std::ldexp(1.0, -static_cast<int>(p + q));
        for (auto& row : *h) {
            for (auto& term : row) {
                term = Scaled(term, factor);
            }
        }
    }
    return h;
}

/// The exact coordinate identity must be constant plus one nonzero
/// linear term in the indicated parameter; no nonlinear projection
/// or coupling is silently discarded.
[[nodiscard]] bool HigherLinearCoordinate(const HigherPower& h, const bool alongU)
{
    const std::size_t u = alongU ? 1 : 0;
    const std::size_t v = alongU ? 0 : 1;
    if (h[u][v].IsZero()) {
        return false;
    }
    return HigherOnlyTerms(
        h, [&](std::size_t i, std::size_t j) { return (i == 0 && j == 0) || (i == u && j == v); });
}

/// Bounded dyadic proposal for a common-chart map. Its identity is
/// verified exactly below, not accepted on the basis of interval proximity.
[[nodiscard]] std::optional<double> HigherMapCandidate(const Interval& x)
{
    if (!x.IsBounded() || x.GetLower() < -8.0 || x.GetUpper() > 8.0) {
        return std::nullopt;
    }
    constexpr double Grid = 4096.0;
    return std::round(Midpoint(x) * Grid) / Grid;
}

/// One axis of the map from partner to source centered coordinates.
struct HigherAxisMap {
    double Shift;
    double Scale;
};

/// Propose shift = delta / slope and scale = partner / slope on the
/// bounded dyadic grid, then verify both products exactly.
template <class Exact>
[[nodiscard]] std::optional<HigherAxisMap>
HigherVerifiedAxis(const Exact& slope, const Exact& delta, const Exact& partner)
{
    const Interval a = ReducedEnclose(slope);
    if (a.GetLower() <= 0.0 && a.GetUpper() >= 0.0) {
        return std::nullopt;
    }
    const auto shift = HigherMapCandidate(ReducedEnclose(delta) / a);
    const auto scale = HigherMapCandidate(ReducedEnclose(partner) / a);
    if (!shift || !scale || *scale == 0.0) {
        return std::nullopt;
    }
    const bool sameShift = Difference(Scaled(slope, *shift), delta).IsZero();
    const bool sameScale = Difference(Scaled(slope, *scale), partner).IsZero();
    if (!sameShift || !sameScale) {
        return std::nullopt;
    }
    return HigherAxisMap{*shift, *scale};
}

/// Propose the affine parameter correspondence and verify both exact
/// coefficient identities. Nonzero slopes prove injectivity of this
/// projected coordinate on each original surface.
[[nodiscard]] auto HigherCommonAxis(const HigherPower& s, const HigherPower& p, const bool alongU)
    -> std::optional<HigherAxisMap>
{
    if (!HigherLinearCoordinate(s, alongU) || !HigherLinearCoordinate(p, alongU)) {
        return std::nullopt;
    }
    const std::size_t u = alongU ? 1 : 0;
    const std::size_t v = alongU ? 0 : 1;
    return HigherVerifiedAxis(s[u][v], Difference(p[0][0], s[0][0]), p[u][v]);
}

/// Compose one polynomial axis with x = shift + scale * X using only
/// exact expansion operations; no floating-point power is formed.
[[nodiscard]] HigherPower HigherComposeAxis(const HigherPower& h, const HigherAxisMap& map,
                                            const bool alongU)
{
    auto composed = HigherShiftAxis(h, map.Shift, alongU);
    for (std::size_t i = 0; i < composed.size(); ++i) {
        for (std::size_t j = 0; j < composed[i].size(); ++j) {
            const std::size_t degree = alongU ? i : j;
            for (std::size_t k = 0; k < degree; ++k) {
                composed[i][j] = Scaled(composed[i][j], map.Scale);
            }
        }
    }
    return composed;
}

/// A complete scalar residual in the partner chart, with the exact
/// parameter correspondence forced by two Cartesian coordinates.
struct HigherCommonChart {
    HigherPower Residual;
    HigherAxisMap U;
    HigherAxisMap V;
};

/// All three Cartesian components as exact global power polynomials.
[[nodiscard]] std::optional<std::array<HigherPower, 3>> HigherCoordinates(const BSplineSurface& s)
{
    std::array<HigherPower, 3> result{};
    for (std::size_t axis = 0; axis < result.size(); ++axis) {
        auto h = HigherCoordinate(s, axis);
        if (!h) {
            return std::nullopt;
        }
        result[axis] = std::move(*h);
    }
    return result;
}

/// The third source coordinate composed with the common chart, minus the
/// partner's: the complete scalar residual in partner coordinates.
[[nodiscard]] HigherPower HigherChartResidual(const HigherPower& source, const HigherPower& partner,
                                              const HigherAxisMap& u, const HigherAxisMap& v)
{
    auto residual = HigherComposeAxis(HigherComposeAxis(source, u, true), v, false);
    for (std::size_t m = 0; m < residual.size(); ++m) {
        for (std::size_t n = 0; n < residual[m].size(); ++n) {
            residual[m][n] = Difference(residual[m][n], partner[m][n]);
        }
    }
    return residual;
}

/// Find a common axis-aligned affine projection. Every component is
/// reconstructed from stored poles and every refined piece must agree.
/// Two distinct Cartesian coordinates establish an injective graph
/// representation; equality of the third is then necessary and sufficient.
[[nodiscard]] auto HigherCommonChartOf(const BSplineSurface& s, const BSplineSurface& p)
    -> std::optional<HigherCommonChart>
{
    const auto source = HigherCoordinates(s);
    const auto partner = HigherCoordinates(p);
    if (!source || !partner) {
        return std::nullopt;
    }
    for (std::size_t i = 0; i < source->size(); ++i) {
        const auto u = HigherCommonAxis((*source)[i], (*partner)[i], true);
        if (!u) {
            continue;
        }
        for (std::size_t j = 0; j < source->size(); ++j) {
            const auto v =
                i == j ? std::nullopt : HigherCommonAxis((*source)[j], (*partner)[j], false);
            if (v) {
                const std::size_t k = 3 - i - j;
                return HigherCommonChart{HigherChartResidual((*source)[k], (*partner)[k], *u, *v),
                                         *u, *v};
            }
        }
    }
    return std::nullopt;
}

/// Map a certified dyadic partner root to the source parameter chart.
/// The candidate grid and bounded map coefficients make these dyadic
/// products and sums exactly representable in binary64.
[[nodiscard]] Point2 HigherCommonSource(const HigherCommonChart& chart, const Point2& at)
{
    return {0.5 * (1.0 + chart.U.Shift + chart.U.Scale * (2.0 * at.X - 1.0)),
            0.5 * (1.0 + chart.V.Shift + chart.V.Scale * (2.0 * at.Y - 1.0))};
}

/// Independently enclose both original polynomial surface witnesses,
/// not the reconstructed height graph, at the certified parameters.
[[nodiscard]] std::optional<IntersectionPoint>
HigherCommonWitness(const BSplineSurface& s, const Point2& a, const BSplineSurface& p,
                    const Point2& b, const Context& ctx)
{
    const auto first = ReducedPointBox(s, Interval{a.X}, Interval{a.Y});
    const auto second = ReducedPointBox(p, Interval{b.X}, Interval{b.Y});
    if (!first || !second) {
        return std::nullopt;
    }
    const Point3 point = Middle(*first);
    const auto radius = [&](const Bounds& box) {
        return DistanceBetween(MinusOf(box, Exactly(ToVec(point)))).GetUpper();
    };
    const double error = std::max(radius(*first), radius(*second));
    if (!(error <= ctx.GetResolution())) {
        return std::nullopt;
    }
    return IntersectionPoint{point, a, b, error};
}

/// The bounded curved point family: nonrational degree-four source and
/// degree-two partner charts on exactly representable common domains.
[[nodiscard]] bool HigherCurvedPointPair(const BSplineSurface& s, const Box2& requested,
                                         const BSplineSurface& p, const Box2& partnerRequested)
{
    const bool degrees = s.DegreeU == 4 && s.DegreeV == 4 && p.DegreeU == 2 && p.DegreeV == 2;
    return degrees && s.Weights.empty() && p.Weights.empty() && HigherLayout(s, requested, true) &&
           HigherLayout(p, partnerRequested, true) && ReducedExactDomain(s, p);
}

/// A quartic contact between two nonrational graphs with certified
/// common Cartesian coordinates. The initial bounded family admits
/// degree-four source and degree-two partner charts only.
[[nodiscard]] std::optional<IntersectionPoint>
HigherCurvedIsolated(const BSplineSurface& s, const Box2& requested, const BSplineSurface& p,
                     const Box2& partnerRequested, const double tolerance, const Context& ctx)
{
    if (!(tolerance > 0.0) || !HigherCurvedPointPair(s, requested, p, partnerRequested)) {
        return std::nullopt;
    }
    const auto chart = HigherCommonChartOf(s, p);
    const auto b = chart ? HigherQuarticRoot(chart->Residual) : std::nullopt;
    if (!b || !HigherRootInside(SearchedDomain(p, partnerRequested), *b)) {
        return std::nullopt;
    }
    const Point2 a = HigherCommonSource(*chart, *b);
    if (!HigherRootInside(SearchedDomain(s, requested), a)) {
        return std::nullopt;
    }
    return HigherCommonWitness(s, a, p, *b, ctx);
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
[[nodiscard]] int HigherReference(const HigherFactor kind, const std::size_t i, const std::size_t j)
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

/// Sum the knots of the Greville abscissa without dividing by its degree.
[[nodiscard]] double HigherGrevilleSum(const std::vector<double>& knots, std::size_t p,
                                       std::size_t i)
{
    double sum = 0.0;
    for (std::size_t k = 1; k <= p; ++k) {
        sum += knots[i + k];
    }
    return sum;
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

/// Verify every projected pole exactly. Clear both Greville denominators
/// by integer scaling, including the supported refined odd-degree charts.
[[nodiscard]] bool HigherAffineProjection(const BSplineSurface& s, const BSplineSurface& cover)
{
    const auto n = SeamExactNormal(cover);
    const std::size_t nv = PoleCountV(s);
    const auto& base = s.Poles.front();
    const auto u = SeamExactOffset(s.Poles[(PoleCountU(s) - 1) * nv], base);
    const auto v = SeamExactOffset(s.Poles[nv - 1], base);
    const auto pu = static_cast<std::size_t>(s.DegreeU);
    const auto pv = static_cast<std::size_t>(s.DegreeV);
    for (std::size_t i = 0; i < PoleCountU(s); ++i) {
        const double x = HigherGrevilleSum(s.KnotsU, pu, i) * static_cast<double>(pv);
        for (std::size_t j = 0; j < nv; ++j) {
            const double y = HigherGrevilleSum(s.KnotsV, pv, j) * static_cast<double>(pu);
            auto d = SeamExactOffset(s.Poles[i * nv + j], base);
            for (auto& term : d) {
                term = Scaled(term, static_cast<double>(pu * pv));
            }
            if (!HigherParallel(HigherResidual(d, u, v, x, y), n)) {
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

/// The midpoint of a unit-chart parameter enclosure, clamped into the
/// chart. An exact end such as 0 = 1/2 - 1/2 can be enclosed as [-2^-54, 0];
/// its midpoint would put a stored pcurve pole outside the surface domain.
[[nodiscard]] double HigherUnitMidpoint(const Interval& x)
{
    return std::clamp(Midpoint(x), 0.0, 1.0);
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
        curves.Source.push_back({HigherUnitMidpoint(a[0]), HigherUnitMidpoint(a[1])});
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

/// Publish every canonical piece or none: each stored curve passes the
/// native deviation certificate, and all share the exact common node.
[[nodiscard]] std::optional<SurfaceSurfaceIntersection>
HigherPublish(const std::vector<HigherPiece>& pieces, const HigherChart& chart,
              const HigherProjection& m, const BSplineSurface& cover, const BSplineSurface& s,
              const BSplineSurface& plane, const Context& ctx)
{
    SurfaceSurfaceIntersection result;
    const Surface a{s};
    const Surface b{plane};
    for (const auto& piece : pieces) {
        auto branch = HigherBranch(HigherControl(piece, chart, m, cover), piece.Tangent, ctx);
        if (!branch || !Keep(result, std::move(*branch), a, b, ctx)) {
            return std::nullopt;
        }
    }
    if (!HigherConnected(result, ctx.GetResolution())) {
        return std::nullopt;
    }
    return result;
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

/// Exact triple-node topology and its location in the source unit chart.
struct HigherTriple {
    Point2 Root;
    HigherChart Chart;
};

/// Recover the translation from the pure quadratic coefficients of
/// A x^2 y + B x y^2. The proposed shift is never a proof; the entire
/// translated polynomial must match the three distinct linear factors.
[[nodiscard]] std::optional<HigherTriple> HigherTripleOf(const HigherPower& h)
{
    const Interval a = ReducedEnclose(h[2][1]);
    const Interval b = ReducedEnclose(h[1][2]);
    if (Contains(a, 0.0) || Contains(b, 0.0)) {
        return std::nullopt;
    }
    const auto x = HigherShiftCandidate(-ReducedEnclose(h[0][2]) / b);
    const auto y = HigherShiftCandidate(-ReducedEnclose(h[2][0]) / a);
    if (!x || !y) {
        return std::nullopt;
    }
    const auto translated = HigherShiftAxis(HigherShiftAxis(h, *x, true), *y, false);
    const auto match = HigherMatchOf(translated);
    if (!match || match->Kind != HigherFactor::Triple) {
        return std::nullopt;
    }
    return HigherTriple{Point2{0.5 * (1.0 + *x), 0.5 * (1.0 + *y)}, match->Chart};
}

/// Bound the clipping arithmetic to exact dyadics. The root lies on
/// the 2^-13 unit-chart grid; admitted trim bounds use the same grid.
[[nodiscard]] bool HigherTripleDyadic(const double x)
{
    constexpr double Grid = 8192.0;
    return x >= 0.0 && x <= 1.0 && x * Grid == std::round(x * Grid);
}

/// Clip one ray from an interior node to the first boundary of the
/// requested rectangle. Direction components are -1, 0 or 1, so
/// every accepted endpoint is obtained by exact dyadic addition.
[[nodiscard]] Point2 HigherTripleEnd(const Point2& root, const Box2& domain, const Point2& dir)
{
    double reach = Infinity;
    if (dir.X > 0.0) {
        reach = domain.X.GetUpper() - root.X;
    } else if (dir.X < 0.0) {
        reach = root.X - domain.X.GetLower();
    }
    if (dir.Y > 0.0) {
        reach = std::min(reach, domain.Y.GetUpper() - root.Y);
    } else if (dir.Y < 0.0) {
        reach = std::min(reach, root.Y - domain.Y.GetLower());
    }
    return {root.X + reach * dir.X, root.Y + reach * dir.Y};
}

/// Every bound of the requested rectangle lies on the dyadic clipping grid.
[[nodiscard]] bool HigherDyadicBox(const Box2& domain)
{
    return HigherTripleDyadic(domain.X.GetLower()) && HigherTripleDyadic(domain.X.GetUpper()) &&
           HigherTripleDyadic(domain.Y.GetLower()) && HigherTripleDyadic(domain.Y.GetUpper());
}

/// A canonical ray direction under the matched chart symmetry.
[[nodiscard]] Point2 HigherChartDirection(const HigherChart& chart, Point2 dir)
{
    if (chart.Swap) {
        std::swap(dir.X, dir.Y);
    }
    if (chart.FlipU) {
        dir.X = -dir.X;
    }
    if (chart.FlipV) {
        dir.Y = -dir.Y;
    }
    return dir;
}

/// Enumerate all six rays of the proved factorization, respecting the
/// matched chart symmetry and the exact requested source trim.
[[nodiscard]] std::vector<HigherPiece> HigherTriplePieces(const HigherTriple& node,
                                                          const Box2& domain)
{
    if (!HigherRootInside(domain, node.Root) || !HigherDyadicBox(domain)) {
        return {};
    }
    std::vector<HigherPiece> pieces;
    const auto root = HigherAt(node.Root.X, node.Root.Y);
    for (const Point2 direction : {Point2{1.0, 0.0}, Point2{0.0, 1.0}, Point2{1.0, 1.0}}) {
        const Point2 dir = HigherChartDirection(node.Chart, direction);
        for (const double sign : {-1.0, 1.0}) {
            const auto end = HigherTripleEnd(node.Root, domain, {sign * dir.X, sign * dir.Y});
            pieces.push_back({{root, HigherAt(end.X, end.Y)}, false});
        }
    }
    return pieces;
}

/// Extend only the exact triple-node graph to an interior dyadic trim
/// and a recovered off-centre node. The original projection, deviation
/// and connectivity certificates remain mandatory for all six pieces.
[[nodiscard]] std::optional<SurfaceSurfaceIntersection>
HigherTripleGraph(const BSplineSurface& s, const Box2& requested, const BSplineSurface& plane,
                  const Box2& planeRequested, const Context& ctx)
{
    if (s.DegreeU != 2 || s.DegreeV != 2 || !s.Weights.empty()) {
        return std::nullopt;
    }
    const auto support = HigherSupportOf(s, requested, plane, planeRequested, ctx, true);
    const auto node = support ? HigherTripleOf(support->Height) : std::nullopt;
    if (!node) {
        return std::nullopt;
    }
    const auto projection = HigherProject(s, support->Cover);
    const auto pieces = HigherTriplePieces(*node, SearchedDomain(s, requested));
    if (!projection || pieces.size() != 6) {
        return std::nullopt;
    }
    // Every triple-node piece is a transverse ray (Tangent false).
    const HigherChart identity{false, false, false};
    return HigherPublish(pieces, identity, *projection, support->Cover, s, plane, ctx);
}

/// This first lifted-branch family uses a single biquadratic Bezier patch.
[[nodiscard]] bool HigherSingleQuadratic(const BSplineSurface& s)
{
    const bool degrees = s.DegreeU == 2 && s.DegreeV == 2;
    const bool knots = ReducedKnots(s.KnotsU, 2) && ReducedKnots(s.KnotsV, 2);
    return degrees && knots && s.Poles.size() == 9;
}

/// The quadratic blossom at two independently chosen arguments.
[[nodiscard]] HPoint HigherBlossom(const std::array<HPoint, 3>& p, const Interval& a,
                                   const Interval& b)
{
    return Blend(Blend(p[0], p[1], a), Blend(p[1], p[2], a), b);
}

/// Evaluate the tensor blossom at i end arguments in u and j in v.
[[nodiscard]] HPoint HigherTensorBlossom(const std::vector<HPoint>& p, const Point2& start,
                                         const Point2& end, const std::size_t i,
                                         const std::size_t j)
{
    const Interval u0{i == 2 ? end.X : start.X};
    const Interval u1{i == 0 ? start.X : end.X};
    const Interval v0{j == 2 ? end.Y : start.Y};
    const Interval v1{j == 0 ? start.Y : end.Y};
    std::array<HPoint, 3> row{};
    for (std::size_t k = 0; k < row.size(); ++k) {
        row[k] = HigherBlossom({p[3 * k], p[3 * k + 1], p[3 * k + 2]}, v0, v1);
    }
    return HigherBlossom(row, u0, u1);
}

/// Restrict the homogeneous tensor product to a line. Polarization gives
/// each degree-four pole as a convex combination of tensor blossoms,
/// with coefficient C(2,i) C(2,j) / C(4,k), i+j=k.
[[nodiscard]] std::vector<HPoint> HigherLinePoles(const BSplineSurface& s, const Point2& start,
                                                  const Point2& end)
{
    const auto net = HomogeneousPoles(s);
    std::vector<HPoint> poles;
    for (std::size_t k = 0; k <= 4; ++k) {
        HPoint h{Interval{0.0}, Interval{0.0}, Interval{0.0}, Interval{0.0}};
        for (std::size_t i = 0; i <= 2; ++i) {
            if (i > k || k - i > 2) {
                continue;
            }
            const std::size_t j = k - i;
            const auto b = HigherTensorBlossom(net, start, end, i, j);
            const auto n = ReducedChoose(2, i) * ReducedChoose(2, j);
            const Interval f = Interval{static_cast<double>(n)} /
                               Interval{static_cast<double>(ReducedChoose(4, k))};
            h = {h.X + f * b.X, h.Y + f * b.Y, h.Z + f * b.Z, h.W + f * b.W};
        }
        poles.push_back(h);
    }
    return poles;
}

/// Enclose the derivative of the affine cover coordinates in a given
/// spatial direction. The cover origin cancels from the derivative.
[[nodiscard]] HigherUV HigherFootRate(const BSplineSurface& cover, const Bounds& d)
{
    const auto u = SeamOffset(cover.Poles[2], cover.Poles[0]);
    const auto v = SeamOffset(cover.Poles[1], cover.Poles[0]);
    const auto n = CrossOf(u, v);
    const auto nn = DotOf(n, n);
    return {DotOf(CrossOf(d, v), n) / nn, DotOf(CrossOf(u, d), n) / nn};
}

/// Prove strong monotonicity of the signed projected chart on a box.
/// Positive diagonal entries and a positive symmetric-part determinant
/// suffice; strict positivity everywhere implies global injectivity.
[[nodiscard]] bool HigherMonotoneBox(const Patch& patch, const SecondNets& nets,
                                     const BSplineSurface& cover, const Box2& box,
                                     const Point2& sign, const int depth)
{
    const auto jet = JetAt(patch, nets, box.X, box.Y);
    if (jet) {
        const auto u = HigherFootRate(cover, jet->Pu);
        const auto v = HigherFootRate(cover, jet->Pv);
        const Interval a = Interval{sign.X} * u[0];
        const Interval d = Interval{sign.Y} * v[1];
        const Interval offDiagonal = Interval{sign.X} * v[0] + Interval{sign.Y} * u[1];
        const Interval b = Interval{0.5} * offDiagonal;
        const Interval det = a * d - b * b;
        if (a.GetLower() > 0.0 && d.GetLower() > 0.0 && det.GetLower() > 0.0) {
            return true;
        }
    }
    if (depth == 0) {
        return false;
    }
    const double u = Midpoint(box.X);
    const double v = Midpoint(box.Y);
    for (const Interval x : {Interval{box.X.GetLower(), u}, Interval{u, box.X.GetUpper()}}) {
        for (const Interval y : {Interval{box.Y.GetLower(), v}, Interval{v, box.Y.GetUpper()}}) {
            if (!HigherMonotoneBox(patch, nets, cover, Box2{x, y}, sign, depth - 1)) {
                return false;
            }
        }
    }
    return true;
}

/// Check cover containment by the rational convex hull, then certify
/// injectivity with a finite dyadic subdivision of the full source chart.
[[nodiscard]] bool HigherRationalProjection(const BSplineSurface& s, const BSplineSurface& cover)
{
    for (const auto& p : s.Poles) {
        if (!HigherInterior(HigherFoot(cover, Exactly(ToVec(p))))) {
            return false;
        }
    }
    const auto patches = PatchesOf(s);
    if (!patches || patches->size() != 1) {
        return false;
    }
    const auto& patch = patches->front();
    const auto nets = SecondNetsOf(patch);
    const auto mid = JetAt(patch, nets, Interval{0.5}, Interval{0.5});
    if (!mid) {
        return false;
    }
    const auto u = HigherFootRate(cover, mid->Pu);
    const auto v = HigherFootRate(cover, mid->Pv);
    const Point2 sign{Midpoint(u[0]) < 0.0 ? -1.0 : 1.0, Midpoint(v[1]) < 0.0 ? -1.0 : 1.0};
    return HigherMonotoneBox(patch, nets, cover, Domain(s), sign, 7);
}

/// Construct the actual restricted rational spatial curve and its affine
/// cover image. The source pcurve is exactly the original parameter line.
[[nodiscard]] auto HigherLiftedPlaneBranch(const BSplineSurface& s, const BSplineSurface& cover,
                                           const Point2& start, const Point2& end)
    -> std::optional<IntersectionBranch>
{
    const auto h = HigherLinePoles(s, start, end);
    std::vector<Point3> xyz;
    std::vector<Point2> uv;
    std::vector<double> weights;
    for (const auto& p : h) {
        if (!(p.W.GetLower() > 0.0)) {
            return std::nullopt;
        }
        const auto box = CartesianOf(p);
        const auto foot = HigherFoot(cover, box);
        if (!HigherInterior(foot)) {
            return std::nullopt;
        }
        xyz.push_back(Middle(box));
        uv.push_back({Midpoint(foot[0]), Midpoint(foot[1])});
        weights.push_back(Midpoint(p.W));
    }
    const std::vector<double> knots{0.0, 0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0, 1.0};
    auto space = MakeBSplineCurve(4, knots, std::move(xyz), weights);
    auto onCover = MakeBSplineCurve(4, knots, std::move(uv), std::move(weights));
    const std::vector<double> line{0.0, 0.0, 1.0, 1.0};
    auto onSource = MakeBSplineCurve(1, line, std::vector<Point2>{start, end});
    if (!space || !onCover || !onSource) {
        return std::nullopt;
    }
    return Crossing(Curve(std::move(*space)), Curve2d(std::move(*onSource)),
                    Curve2d(std::move(*onCover)), Interval{0.0, 1.0});
}

/// Lift each straight ray piece from its node to its end and keep every
/// lifted branch or none, then require the exact common node.
template <class Lift>
[[nodiscard]] std::optional<SurfaceSurfaceIntersection>
HigherLiftAll(const std::vector<HigherPiece>& pieces, const BSplineSurface& s,
              const BSplineSurface& p, const Context& ctx, const Lift& lift)
{
    SurfaceSurfaceIntersection result;
    const Surface a{s};
    const Surface b{p};
    for (const auto& piece : pieces) {
        const auto& uv = piece.Poles;
        const Point2 start{Midpoint(uv[0][0]), Midpoint(uv[0][1])};
        const Point2 end{Midpoint(uv[1][0]), Midpoint(uv[1][1])};
        auto br = lift(start, end);
        if (!br || !Keep(result, std::move(*br), a, b, ctx)) {
            return std::nullopt;
        }
    }
    if (!HigherConnected(result, ctx.GetResolution())) {
        return std::nullopt;
    }
    return result;
}

/// A certified rational triple node against a full affine cover. The
/// positive homogeneous denominator preserves the exact six-ray zero set.
[[nodiscard]] std::optional<SurfaceSurfaceIntersection>
HigherRationalTriple(const BSplineSurface& s, const Box2& requested, const BSplineSurface& plane,
                     const Box2& planeRequested, const Context& ctx)
{
    if (!HigherSingleQuadratic(s) || s.Weights.empty()) {
        return std::nullopt;
    }
    const auto support = HigherSupportOf(s, requested, plane, planeRequested, ctx, true);
    const auto node = support ? HigherTripleOf(support->Height) : std::nullopt;
    if (!node || !HigherRationalProjection(s, support->Cover)) {
        return std::nullopt;
    }
    const auto pieces = HigherTriplePieces(*node, SearchedDomain(s, requested));
    if (pieces.size() != 6) {
        return std::nullopt;
    }
    const auto lift = [&](const Point2& start, const Point2& end) {
        return HigherLiftedPlaneBranch(s, support->Cover, start, end);
    };
    return HigherLiftAll(pieces, s, plane, ctx, lift);
}

/// Map a source parameter to an enclosed partner parameter by inversion
/// of the exact separable affine correspondence.
[[nodiscard]] HigherUV HigherPartnerAt(const HigherCommonChart& chart, const Point2& at)
{
    const auto axis = [](const HigherAxisMap& map, const double x) {
        const Interval centered = Interval{2.0} * Interval{x} - Interval{1.0};
        return Interval{0.5} *
               (Interval{1.0} + (centered - Interval{map.Shift}) / Interval{map.Scale});
    };
    return {axis(chart.U, at.X), axis(chart.V, at.Y)};
}

/// Lift a straight source-parameter ray to the original polynomial
/// surface. The partner pcurve is affine, not an independent geometric fit.
[[nodiscard]] std::optional<IntersectionBranch>
HigherLiftedCurvedBranch(const BSplineSurface& s, const HigherCommonChart& chart,
                         const Point2& start, const Point2& end)
{
    const auto h = HigherLinePoles(s, start, end);
    std::vector<Point3> xyz;
    for (const auto& p : h) {
        xyz.push_back(Middle(CartesianOf(p)));
    }
    const auto a = HigherPartnerAt(chart, start);
    const auto b = HigherPartnerAt(chart, end);
    if (!HigherInterior(a) || !HigherInterior(b)) {
        return std::nullopt;
    }
    const std::vector<double> knots{0.0, 0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0, 1.0};
    const std::vector<double> line{0.0, 0.0, 1.0, 1.0};
    auto space = MakeBSplineCurve(4, knots, std::move(xyz));
    auto onSource = MakeBSplineCurve(1, line, std::vector<Point2>{start, end});
    const std::vector<Point2> partner{{Midpoint(a[0]), Midpoint(a[1])},
                                      {Midpoint(b[0]), Midpoint(b[1])}};
    auto onPartner = MakeBSplineCurve(1, line, partner);
    if (!space || !onSource || !onPartner) {
        return std::nullopt;
    }
    return Crossing(Curve(std::move(*space)), Curve2d(std::move(*onSource)),
                    Curve2d(std::move(*onPartner)), Interval{0.0, 1.0});
}

/// Two nonrational charts on exactly representable common domains, with
/// the partner searched over its entire domain.
[[nodiscard]] bool HigherCurvedPartner(const BSplineSurface& s, const BSplineSurface& p,
                                       const Box2& partnerRequested)
{
    return s.Weights.empty() && p.Weights.empty() && ReducedExactDomain(s, p) &&
           SearchedDomain(p, partnerRequested) == Domain(p);
}

/// Every corner of the source rectangle maps strictly inside the partner.
[[nodiscard]] bool HigherCornersInside(const HigherCommonChart& chart, const Box2& domain)
{
    for (const double u : {domain.X.GetLower(), domain.X.GetUpper()}) {
        for (const double v : {domain.Y.GetLower(), domain.Y.GetUpper()}) {
            if (!HigherInterior(HigherPartnerAt(chart, Point2{u, v}))) {
                return false;
            }
        }
    }
    return true;
}

/// The residual's triple node mapped to a dyadic source node, with the
/// chart symmetry flipped by negative slopes. Equal-magnitude slopes keep
/// the canonical diagonal direction.
[[nodiscard]] std::optional<HigherTriple> HigherCurvedTripleNode(const HigherCommonChart& chart)
{
    if (std::abs(chart.U.Scale) != std::abs(chart.V.Scale)) {
        return std::nullopt;
    }
    const auto node = HigherTripleOf(chart.Residual);
    if (!node) {
        return std::nullopt;
    }
    HigherTriple source{HigherCommonSource(chart, node->Root), node->Chart};
    source.Chart.FlipU = source.Chart.FlipU != (chart.U.Scale < 0.0);
    source.Chart.FlipV = source.Chart.FlipV != (chart.V.Scale < 0.0);
    if (!HigherTripleDyadic(source.Root.X) || !HigherTripleDyadic(source.Root.Y)) {
        return std::nullopt;
    }
    return source;
}

/// A complete curved triple-node certificate for biquadratic graph
/// partners with equal-magnitude separable coordinate-map slopes.
/// This preserves the canonical diagonal directions in source coordinates.
[[nodiscard]] std::optional<SurfaceSurfaceIntersection>
HigherCurvedTriple(const BSplineSurface& s, const Box2& requested, const BSplineSurface& p,
                   const Box2& partnerRequested, const Context& ctx)
{
    if (!HigherSingleQuadratic(s) || !HigherSingleQuadratic(p) ||
        !HigherCurvedPartner(s, p, partnerRequested)) {
        return std::nullopt;
    }
    const auto chart = HigherCommonChartOf(s, p);
    const auto source = chart ? HigherCurvedTripleNode(*chart) : std::nullopt;
    const Box2 domain = SearchedDomain(s, requested);
    if (!source || !HigherCornersInside(*chart, domain)) {
        return std::nullopt;
    }
    const auto pieces = HigherTriplePieces(*source, domain);
    if (pieces.size() != 6) {
        return std::nullopt;
    }
    const auto lift = [&](const Point2& start, const Point2& end) {
        return HigherLiftedCurvedBranch(s, *chart, start, end);
    };
    return HigherLiftAll(pieces, s, p, ctx, lift);
}

/// A bounded single bicubic-quadratic chart with the cubic coordinate
/// along u. Positive dyadic weights preserve the exact exponent budget.
[[nodiscard]] bool HigherCuspLayout(const BSplineSurface& s)
{
    const bool degrees = s.DegreeU == 3 && s.DegreeV == 2;
    const bool knots = ReducedKnots(s.KnotsU, 3) && ReducedKnots(s.KnotsV, 2);
    return degrees && knots && s.Poles.size() == 12 &&
           std::ranges::all_of(s.Weights, HigherDyadicWeight);
}

/// Exactly the two nonzero terms y^2 and x^3 of a centered cusp.
[[nodiscard]] bool HigherCuspTerms(const HigherPower& h)
{
    const auto twoTerms = [](std::size_t i, std::size_t j) {
        return (i == 0 && j == 2) || (i == 3 && j == 0);
    };
    return !h[0][2].IsZero() && !h[3][0].IsZero() && HigherOnlyTerms(h, twoTerms);
}

/// A centered scalar semicubical cusp has exactly two nonzero terms.
/// For a common-chart residual, x = su X and y = sv Y; cross-multiply
/// the proposed identity by sv^2 so no non-dyadic coefficient is rounded.
[[nodiscard]] std::optional<double> HigherCuspSign(const HigherPower& h, const double su,
                                                   const double sv)
{
    if (su == 0.0 || sv == 0.0 || !HigherCuspTerms(h)) {
        return std::nullopt;
    }
    const auto cubic = Scaled(Scaled(h[3][0], sv), sv);
    const auto square = Scaled(Scaled(Scaled(h[0][2], su), su), su);
    for (const double sign : {-1.0, 1.0}) {
        if (Difference(cubic, Scaled(square, -sign)).IsZero()) {
            return sign;
        }
    }
    return std::nullopt;
}

/// Bernstein product with outward coefficient enclosures; the degrees
/// used below are at most twelve, within the exact integer choose range.
using HigherBernstein = std::vector<Interval>;

/// Multiply two univariate Bernstein polynomials without conversion to
/// an ill-conditioned monomial basis.
[[nodiscard]] HigherBernstein HigherBernProduct(const HigherBernstein& a, const HigherBernstein& b)
{
    const std::size_t p = a.size() - 1;
    const std::size_t q = b.size() - 1;
    HigherBernstein result(p + q + 1, Interval{0.0});
    for (std::size_t i = 0; i <= p; ++i) {
        for (std::size_t j = 0; j <= q; ++j) {
            const double n = ReducedChoose(p, i) * ReducedChoose(q, j);
            const double d = ReducedChoose(p + q, i + j);
            result[i + j] = result[i + j] + a[i] * b[j] * Interval{n} / Interval{d};
        }
    }
    return result;
}

/// Compose a Bernstein basis function with an enclosed parameter curve.
[[nodiscard]] HigherBernstein HigherBernBasis(const HigherBernstein& uv, const std::size_t degree,
                                              const std::size_t index)
{
    HigherBernstein complement;
    for (const auto& x : uv) {
        complement.push_back(Interval{1.0} - x);
    }
    HigherBernstein result{Interval{static_cast<double>(ReducedChoose(degree, index))}};
    for (std::size_t i = 0; i < degree; ++i) {
        result = HigherBernProduct(result, i < index ? uv : complement);
    }
    return result;
}

/// Square root enclosure by monotone interval bisection on [0,1].
/// On a rounding-ambiguous midpoint, enclose it with its two neighbours.
[[nodiscard]] Interval HigherUnitSqrt(const double x)
{
    if (x == 0.0 || x == 1.0) {
        return Interval{x};
    }
    double lo = 0.0;
    double hi = 1.0;
    for (int i = 0; i < 52; ++i) {
        const double m = lo + 0.5 * (hi - lo);
        const Interval square = Interval{m} * Interval{m};
        if (square.GetUpper() < x) {
            lo = m;
        } else if (square.GetLower() > x) {
            hi = m;
        } else {
            break;
        }
    }
    return Interval{lo, hi};
}

/// A half-cusp is u=(1+d*r*t^2)/2, v=(1+s*r^(3/2)*t^3)/2.
/// Admit a trim when the first exit is the cubic-coordinate boundary;
/// the other coordinate's entire monotone range must remain in the box.
struct HigherCuspArc {
    HigherBernstein U;
    HigherBernstein V;
};

/// The transverse end y stays in the box before the cubic coordinate
/// exits; a full-reach arc (r = 1) needs the full transverse range.
[[nodiscard]] bool HigherCuspEndFits(const Box2& domain, const double r, const Interval& y)
{
    if (r == 1.0) {
        return domain.Y.GetLower() == 0.0 && domain.Y.GetUpper() == 1.0;
    }
    return y.GetLower() >= domain.Y.GetLower() && y.GetUpper() <= domain.Y.GetUpper();
}

/// Construct the complete clipped arc with an interval enclosure of the
/// irrational endpoint. Decline trims that cut the transverse side first.
[[nodiscard]] std::optional<HigherCuspArc>
HigherCuspArcOf(const Box2& domain, const double direction, const double side)
{
    if (!HigherRootInside(domain, Point2{0.5, 0.5})) {
        return std::nullopt;
    }
    const double endU = direction > 0.0 ? domain.X.GetUpper() : domain.X.GetLower();
    if (!HigherTripleDyadic(endU)) {
        return std::nullopt;
    }
    const double r = std::abs(2.0 * endU - 1.0);
    const Interval y = Interval{0.5} + Interval{0.5 * side * r} * HigherUnitSqrt(r);
    if (!HigherCuspEndFits(domain, r, y)) {
        return std::nullopt;
    }
    if (Width(y) > 0x1p-35) {
        return std::nullopt;
    }
    return HigherCuspArc{{Interval{0.5}, Interval{0.5}, Interval{endU}},
                         {Interval{0.5}, Interval{0.5}, Interval{0.5}, y}};
}

/// Restrict the original homogeneous (3,2) tensor patch to the
/// quadratic/cubic parameter curve. The result has degree twelve.
[[nodiscard]] std::vector<HPoint> HigherCuspLift(const BSplineSurface& s, const HigherCuspArc& arc)
{
    const auto net = HomogeneousPoles(s);
    const HPoint zero{Interval{0.0}, Interval{0.0}, Interval{0.0}, Interval{0.0}};
    std::vector<HPoint> result(13, zero);
    for (std::size_t i = 0; i <= 3; ++i) {
        const auto u = HigherBernBasis(arc.U, 3, i);
        for (std::size_t j = 0; j <= 2; ++j) {
            const auto v = HigherBernBasis(arc.V, 2, j);
            const auto basis = HigherBernProduct(u, v);
            const auto& p = net[3 * i + j];
            for (std::size_t k = 0; k < result.size(); ++k) {
                auto& h = result[k];
                const auto& f = basis[k];
                h = {h.X + f * p.X, h.Y + f * p.Y, h.Z + f * p.Z, h.W + f * p.W};
            }
        }
    }
    return result;
}

/// The cubic source pcurve has exactly degree-elevated quadratic u
/// controls, and the unchanged cubic transverse controls, clamped into
/// the unit chart.
[[nodiscard]] std::vector<Point2> HigherCuspSource(const HigherCuspArc& arc)
{
    const auto u = HigherBernProduct(arc.U, {Interval{1.0}, Interval{1.0}});
    std::vector<Point2> poles;
    for (std::size_t i = 0; i < u.size(); ++i) {
        poles.push_back({HigherUnitMidpoint(u[i]), HigherUnitMidpoint(arc.V[i])});
    }
    return poles;
}

/// Clamped Bezier knots for a given degree.
[[nodiscard]] std::vector<double> HigherBezierKnots(const std::size_t degree)
{
    std::vector<double> knots(degree + 1, 0.0);
    knots.insert(knots.end(), degree + 1, 1.0);
    return knots;
}

/// Construct the original restricted spatial curve and the matching
/// cover pcurve. Rational plane images preserve the same positive weights;
/// curved partners use the exact common-chart affine parameter map.
/// Rounded poles of the restricted homogeneous curve: its spatial poles,
/// their positive weights and, against an affine cover, each pole's foot.
struct HigherCuspPoles {
    std::vector<Point3> Space;
    std::vector<double> Weights;
    std::vector<Point2> Partner;
};

/// Require positive weights and, when `feet` is set, cover feet strictly
/// inside the cover for every pole of the restricted curve.
[[nodiscard]] std::optional<HigherCuspPoles>
HigherCuspSpace(const std::vector<HPoint>& h, const BSplineSurface& cover, const bool feet)
{
    HigherCuspPoles poles;
    for (const auto& p : h) {
        if (!(p.W.GetLower() > 0.0)) {
            return std::nullopt;
        }
        const auto box = CartesianOf(p);
        poles.Space.push_back(Middle(box));
        poles.Weights.push_back(Midpoint(p.W));
        if (feet) {
            const auto foot = HigherFoot(cover, box);
            if (!HigherInterior(foot)) {
                return std::nullopt;
            }
            poles.Partner.push_back({Midpoint(foot[0]), Midpoint(foot[1])});
        }
    }
    return poles;
}

/// The partner pcurve poles as the exact common-chart image of the
/// source poles, each strictly inside the partner domain.
[[nodiscard]] std::optional<std::vector<Point2>>
HigherCuspChartPoles(const HigherCommonChart& chart, const std::vector<Point2>& source)
{
    std::vector<Point2> partner;
    for (const auto& p : source) {
        const auto uv = HigherPartnerAt(chart, p);
        if (!HigherInterior(uv)) {
            return std::nullopt;
        }
        partner.push_back({Midpoint(uv[0]), Midpoint(uv[1])});
    }
    return partner;
}

/// Construct the original restricted spatial curve and the matching
/// cover pcurve. Rational plane images preserve the same positive weights;
/// curved partners use the exact common-chart affine parameter map. A
/// polynomial source gives polynomial curves: the native deviation
/// certificate (CertifyDeviation) admits only non-rational B-splines.
[[nodiscard]] std::optional<IntersectionBranch>
HigherCuspLiftedBranch(const BSplineSurface& s, const BSplineSurface& cover,
                       const HigherCuspArc& arc, const HigherCommonChart* chart)
{
    const auto source = HigherCuspSource(arc);
    auto poles = HigherCuspSpace(HigherCuspLift(s, arc), cover, chart == nullptr);
    if (!poles) {
        return std::nullopt;
    }
    if (chart) {
        auto mapped = HigherCuspChartPoles(*chart, source);
        if (!mapped) {
            return std::nullopt;
        }
        poles->Partner = std::move(*mapped);
    }
    if (s.Weights.empty()) {
        poles->Weights.clear();
    }
    const auto knots = HigherBezierKnots(12);
    const auto cubic = HigherBezierKnots(3);
    auto space = MakeBSplineCurve(12, knots, std::move(poles->Space), poles->Weights);
    auto onSource = MakeBSplineCurve(3, cubic, source);
    auto onPartner =
        chart ? MakeBSplineCurve(3, cubic, std::move(poles->Partner))
              : MakeBSplineCurve(12, knots, std::move(poles->Partner), std::move(poles->Weights));
    if (!space || !onSource || !onPartner) {
        return std::nullopt;
    }
    return Crossing(Curve(std::move(*space)), Curve2d(std::move(*onSource)),
                    Curve2d(std::move(*onPartner)), Interval{0.0, 1.0});
}

/// Publish both complete cusp halves or neither; the exact scalar
/// topology and injective chart prove incidence, native deviation
/// certification checks the rounded curves on both original surfaces.
[[nodiscard]] std::optional<SurfaceSurfaceIntersection>
HigherCuspArcs(const BSplineSurface& s, const Box2& domain, const BSplineSurface& p,
               const BSplineSurface& cover, const HigherCommonChart* chart, const double direction,
               const Context& ctx)
{
    SurfaceSurfaceIntersection result;
    const Surface a{s};
    const Surface b{p};
    for (const double side : {-1.0, 1.0}) {
        const auto arc = HigherCuspArcOf(domain, direction, side);
        if (!arc) {
            return std::nullopt;
        }
        auto br = HigherCuspLiftedBranch(s, cover, *arc, chart);
        if (!br || !Keep(result, std::move(*br), a, b, ctx)) {
            return std::nullopt;
        }
    }
    if (!HigherConnected(result, ctx.GetResolution())) {
        return std::nullopt;
    }
    return result;
}

/// Rational and trimmed polynomial cusp against a full affine cover.
[[nodiscard]] std::optional<SurfaceSurfaceIntersection>
HigherPlaneCusp(const BSplineSurface& s, const Box2& requested, const BSplineSurface& plane,
                const Box2& planeRequested, const Context& ctx)
{
    if (!HigherCuspLayout(s) || !ReducedExactDomain(s, plane)) {
        return std::nullopt;
    }
    const auto cover = ReducedCover(plane, planeRequested);
    if (!cover || !ReducedCoverPoles(plane, *cover)) {
        return std::nullopt;
    }
    const auto h = HigherHeight(s, *cover);
    const auto direction = h ? HigherCuspSign(*h, 1.0, 1.0) : std::nullopt;
    if (!direction || !HigherRationalProjection(s, *cover)) {
        return std::nullopt;
    }
    return HigherCuspArcs(s, SearchedDomain(s, requested), plane, *cover, nullptr, *direction, ctx);
}

/// Centered curved cusp on two polynomial common-chart graphs. The
/// exact residual is expressed in partner coordinates and checked after
/// cross-multiplying the separable coordinate map's scale factors.
[[nodiscard]] std::optional<SurfaceSurfaceIntersection>
HigherCurvedCusp(const BSplineSurface& s, const Box2& requested, const BSplineSurface& p,
                 const Box2& partnerRequested, const Context& ctx)
{
    if (!HigherCuspLayout(s) || !HigherSingleQuadratic(p) ||
        !HigherCurvedPartner(s, p, partnerRequested)) {
        return std::nullopt;
    }
    const auto chart = HigherCommonChartOf(s, p);
    if (!chart || chart->U.Shift != 0.0 || chart->V.Shift != 0.0) {
        return std::nullopt;
    }
    const auto direction = HigherCuspSign(chart->Residual, chart->U.Scale, chart->V.Scale);
    const Box2 domain = SearchedDomain(s, requested);
    if (!direction || !HigherCornersInside(*chart, domain)) {
        return std::nullopt;
    }
    return HigherCuspArcs(s, domain, p, p, &*chart, *direction, ctx);
}

/// The full single-span polynomial height, including degree five.
/// Integer power-basis coefficients avoid rounding non-dyadic
/// Bernstein-to-power conversion factors.
using ConePower = ExactSquarePower<6>;
using ConeBasis = std::array<double, 6>;

/// 2^p times the ith Bernstein basis in the centered unit coordinate.
[[nodiscard]] ConeBasis ConePowerBasis(const std::size_t p, const std::size_t i)
{
    ConeBasis basis{};
    for (std::size_t j = 0; j <= i; ++j) {
        for (std::size_t k = 0; k <= p - i; ++k) {
            const int sign = k % 2 == 0 ? 1 : -1;
            const int factor = sign * ReducedChoose(p, i);
            const int term = factor * ReducedChoose(i, j) * ReducedChoose(p - i, k);
            basis[j + k] += static_cast<double>(term);
        }
    }
    return basis;
}

/// Reconstruct the exact signed plane height from every original pole.
[[nodiscard]] ConePower ConeHeight(const BSplineSurface& s, const BSplineSurface& cover)
{
    const auto p = static_cast<std::size_t>(s.DegreeU);
    const auto q = static_cast<std::size_t>(s.DegreeV);
    const auto normal = SeamExactNormal(cover);
    ConePower h{};
    for (std::size_t i = 0; i <= p; ++i) {
        const auto u = ConePowerBasis(p, i);
        for (std::size_t j = 0; j <= q; ++j) {
            const auto v = ConePowerBasis(q, j);
            const auto z = DegenerateHeight(s.Poles[i * (q + 1) + j], cover.Poles[0], normal);
            for (std::size_t k = 0; k < h.size(); ++k) {
                for (std::size_t l = 0; l < h[k].size(); ++l) {
                    h[k][l] = Sum(h[k][l], Scaled(z, u[k] * v[l]));
                }
            }
        }
    }
    return h;
}

/// A cubic tangent cone is sufficient only when it is the entire
/// polynomial; reject all higher and lower terms exactly.
[[nodiscard]] bool ConeHomogeneous(const ConePower& h)
{
    bool nonzero = false;
    for (std::size_t i = 0; i < h.size(); ++i) {
        for (std::size_t j = 0; j < h[i].size(); ++j) {
            if (!h[i][j].IsZero()) {
                if (i + j != 3) {
                    return false;
                }
                nonzero = true;
            }
        }
    }
    return nonzero;
}

using ConeCubic = std::array<ReducedScalar, 4>;

/// Exact sign at a dyadic projective coordinate by expansion Horner.
[[nodiscard]] Sign ConeSignAt(const ConeCubic& c, const double x)
{
    auto value = c.back();
    for (std::size_t k = c.size() - 1; k > 0; --k) {
        value = Sum(Scaled(value, x), c[k - 1]);
    }
    return value.GetSign();
}

/// Isolate a sign-changing root to a narrow dyadic interval.
[[nodiscard]] Interval ConeBisect(const ConeCubic& c, double lo, double hi, const Sign left)
{
    for (int i = 0; i < 40; ++i) {
        const double m = lo + 0.5 * (hi - lo);
        const auto sign = ConeSignAt(c, m);
        if (sign == Sign::Zero) {
            return Interval{m};
        }
        if (sign == left) {
            lo = m;
        } else {
            hi = m;
        }
    }
    return Interval{lo, hi};
}

/// Isolate sign-changing roots on one projective chart. Exact grid
/// roots are counted once, and the second chart omits shared endpoints.
/// Finding three distinct directions is the completeness certificate,
/// so a missed or repeated root causes the caller to decline.
[[nodiscard]] std::vector<Interval> ConeRoots(const ConeCubic& c, const bool boundary)
{
    constexpr int Cells = 64;
    std::vector<Interval> roots;
    double lo = -1.0;
    auto left = ConeSignAt(c, lo);
    if (boundary && left == Sign::Zero) {
        roots.push_back(Interval{lo});
    }
    for (int i = 1; i <= Cells; ++i) {
        const double hi = -1.0 + 2.0 * i / Cells;
        const auto right = ConeSignAt(c, hi);
        if (right == Sign::Zero) {
            if (boundary || i < Cells) {
                roots.push_back(Interval{hi});
            }
        } else if (left != Sign::Zero && left != right) {
            roots.push_back(ConeBisect(c, lo, hi, left));
        }
        lo = hi;
        left = right;
    }
    return roots;
}

/// The cubic form on the projective chart (1,t), or (t,1) when swapped.
[[nodiscard]] ConeCubic ConeChartCubic(const ConePower& h, const bool swap)
{
    ConeCubic c{};
    for (std::size_t k = 0; k < c.size(); ++k) {
        c[k] = swap ? h[k][3 - k] : h[3 - k][k];
    }
    return c;
}

/// The two opposite half-lines of one root direction, from the centre
/// to the unit square's boundary.
void ConeAddLine(std::vector<HigherPiece>& pieces, const Interval& root, const bool swap)
{
    const auto node = HigherAt(0.5, 0.5);
    for (const double side : {-1.0, 1.0}) {
        const Interval fixed{0.5 + 0.5 * side};
        const Interval variable = Interval{0.5} + Interval{0.5 * side} * root;
        const HigherUV end = swap ? HigherUV{variable, fixed} : HigherUV{fixed, variable};
        pieces.push_back({{node, end}, false});
    }
}

/// Two projective charts cover every line direction: (1,t), |t|<=1,
/// and (t,1), |t|<1. Three disjoint root enclosures exhaust a nonzero cubic.
/// Each direction gives two opposite half-lines ending on the unit square.
[[nodiscard]] std::vector<HigherPiece> ConeLinePieces(const ConePower& h)
{
    if (!ConeHomogeneous(h)) {
        return {};
    }
    std::vector<HigherPiece> pieces;
    for (const bool swap : {false, true}) {
        const auto roots = ConeRoots(ConeChartCubic(h, swap), !swap);
        for (const auto& root : roots) {
            if (swap && (root.GetLower() <= -1.0 || root.GetUpper() >= 1.0)) {
                return {};
            }
            ConeAddLine(pieces, root, swap);
        }
    }
    return pieces.size() == 6 ? pieces : std::vector<HigherPiece>{};
}

/// Test the complete centered tacnode-plus-line identity
/// y(4 x^2 - y^4), up to a nonzero scalar.
[[nodiscard]] bool ConeTacnode(const ConePower& h)
{
    const auto& scale = h[0][5];
    if (scale.IsZero()) {
        return false;
    }
    for (std::size_t i = 0; i < h.size(); ++i) {
        for (std::size_t j = 0; j < h[i].size(); ++j) {
            const double factor = i == 0 && j == 5 ? 1.0 : (i == 2 && j == 1 ? -4.0 : 0.0);
            if (!Difference(h[i][j], Scaled(scale, factor)).IsZero()) {
                return false;
            }
        }
    }
    return true;
}

/// The simple line and the two parabolas, split at their common node.
/// Each parabola has the exact quadratic Bezier parameterization
/// u=1/2 +/- t^2/4, v=1/2 +/- t/2.
[[nodiscard]] std::vector<HigherPiece> ConeTacnodePieces()
{
    const auto node = HigherAt(0.5, 0.5);
    std::vector<HigherPiece> pieces;
    for (const double side : {-1.0, 1.0}) {
        pieces.push_back({{node, HigherAt(0.5 + 0.5 * side, 0.5)}, false});
        for (const double bend : {-1.0, 1.0}) {
            const auto mid = HigherAt(0.5, 0.5 + 0.25 * side);
            const auto end = HigherAt(0.5 + 0.25 * bend, 0.5 + 0.5 * side);
            pieces.push_back({{node, mid, end}, false});
        }
    }
    return pieces;
}

/// True when every coefficient is exactly scale times factor(i, j).
template <class Scalar, class Factor>
[[nodiscard]] bool ConeMatches(const ConePower& h, const Scalar& scale, const Factor& factor)
{
    for (std::size_t i = 0; i < h.size(); ++i) {
        for (std::size_t j = 0; j < h[i].size(); ++j) {
            if (!Difference(h[i][j], Scaled(scale, factor(i, j))).IsZero()) {
                return false;
            }
        }
    }
    return true;
}

/// The coefficient of x^i y^j in (y-x)^2-x^3 = y^2 - 2xy + x^2 - x^3.
[[nodiscard]] double ConeObliqueFactor(const std::size_t i, const std::size_t j)
{
    if ((i == 0 && j == 2) || (i == 2 && j == 0)) {
        return 1.0;
    }
    if (i == 1 && j == 1) {
        return -2.0;
    }
    if (i == 3 && j == 0) {
        return -1.0;
    }
    return 0.0;
}

/// Exact complete oblique cusp identity (y-x)^2-x^3.
[[nodiscard]] bool ConeOblique(const ConePower& h)
{
    const auto& scale = h[0][2];
    return !scale.IsZero() && ConeMatches(h, scale, ConeObliqueFactor);
}

/// Isolate the unique positive exit t^2+t^3=1 by monotonicity.
/// Bisection decisions use outward interval evaluation.
[[nodiscard]] Interval ConeObliqueExit()
{
    double lo = 0.0;
    double hi = 1.0;
    for (int i = 0; i < 48; ++i) {
        const double m = lo + 0.5 * (hi - lo);
        const Interval x{m};
        const Interval value = x * x * (Interval{1.0} + x);
        if (value.GetUpper() < 1.0) {
            lo = m;
        } else if (value.GetLower() > 1.0) {
            hi = m;
        } else {
            break;
        }
    }
    return Interval{lo, hi};
}

/// Both oblique cusp halves have x=t^2, y=t^2 +/- t^3.
/// The plus side exits at y=1, the minus side exits at x=1.
/// On the latter, 0<=t^2(1-t)<=1 so it cannot exit earlier.
[[nodiscard]] std::vector<HigherPiece> ConeObliquePieces()
{
    std::vector<HigherPiece> pieces;
    const auto node = HigherAt(0.5, 0.5);
    for (const double side : {-1.0, 1.0}) {
        const Interval t = side > 0.0 ? ConeObliqueExit() : Interval{1.0};
        const Interval r = t * t;
        const Interval middle = Interval{0.5} + r / Interval{6.0};
        const Interval u = Interval{0.5} + Interval{0.5} * r;
        const Interval v{side > 0.0 ? 1.0 : 0.5};
        pieces.push_back({{node, node, HigherUV{middle, middle}, HigherUV{u, v}}, false});
    }
    return pieces;
}

/// The degree pairs (2,3), (2,5) and (3,2) of the Group B and D charts.
[[nodiscard]] bool ConeDegrees(const BSplineSurface& s)
{
    return (s.DegreeU == 2 && (s.DegreeV == 3 || s.DegreeV == 5)) ||
           (s.DegreeU == 3 && s.DegreeV == 2);
}

/// Admit only the bounded single-span polynomial chart family, with
/// a full source rectangle and a certified affine covering projection.
[[nodiscard]] bool ConeLayout(const BSplineSurface& s, const Box2& requested)
{
    if (!ConeDegrees(s) || !s.Weights.empty() || SearchedDomain(s, requested) != Domain(s)) {
        return false;
    }
    const auto pu = static_cast<std::size_t>(s.DegreeU + 1);
    const auto pv = static_cast<std::size_t>(s.DegreeV + 1);
    const bool single = PoleCountU(s) == pu && PoleCountV(s) == pv;
    const bool knots = ReducedKnots(s.KnotsU, s.DegreeU) && ReducedKnots(s.KnotsV, s.DegreeV);
    return single && knots;
}

/// The complete repeated-line and oblique simple-line identity, including
/// either orientation under reversal of the original u chart.
[[nodiscard]] std::optional<double> ConeMixedSign(const ConePower& h)
{
    const auto& scale = h[1][2];
    if (scale.IsZero()) {
        return std::nullopt;
    }
    for (const double direction : {-1.0, 1.0}) {
        // y^2 (x - direction y): the repeated line y = 0 and the line x = direction y.
        const auto factor = [direction](std::size_t i, std::size_t j) {
            if (i == 1 && j == 2) {
                return 1.0;
            }
            return i == 0 && j == 3 ? -direction : 0.0;
        };
        if (ConeMatches(h, scale, factor)) {
            return direction;
        }
    }
    return std::nullopt;
}

/// A repeated horizontal line and a simple oblique line. Both are
/// split at the unique incident node, but only the former is tangential.
[[nodiscard]] std::vector<HigherPiece> ConeMixedPieces(const double direction)
{
    const auto node = HigherAt(0.5, 0.5);
    std::vector<HigherPiece> pieces;
    for (const double side : {-1.0, 1.0}) {
        const double u = 0.5 + 0.5 * side;
        const double v = 0.5 + 0.5 * side * direction;
        pieces.push_back({{node, HigherAt(u, 0.5)}, true});
        pieces.push_back({{node, HigherAt(u, v)}, false});
    }
    return pieces;
}

/// Full Group B and D topology proof before constructing any stored branch.
[[nodiscard]] std::vector<HigherPiece> ConePieces(const ConePower& h)
{
    if (const auto direction = ConeMixedSign(h)) {
        return ConeMixedPieces(*direction);
    }
    if (ConeTacnode(h)) {
        return ConeTacnodePieces();
    }
    if (ConeOblique(h)) {
        return ConeObliquePieces();
    }
    return ConeLinePieces(h);
}

/// Exact complete scalar zero-set classification with native deviation
/// and common-node checks. No partial line, cusp or tacnode is published.
[[nodiscard]] std::optional<SurfaceSurfaceIntersection>
HigherConeGraph(const BSplineSurface& s, const Box2& requested, const BSplineSurface& plane,
                const Box2& planeRequested, const Context& ctx)
{
    if (!ConeLayout(s, requested) || !ReducedExactDomain(s, plane)) {
        return std::nullopt;
    }
    const auto cover = ReducedCover(plane, planeRequested);
    if (!cover || !ReducedCoverPoles(plane, *cover)) {
        return std::nullopt;
    }
    const auto projection = HigherProject(s, *cover);
    if (!projection) {
        return std::nullopt;
    }
    const auto pieces = ConePieces(ConeHeight(s, *cover));
    if (pieces.empty()) {
        return std::nullopt;
    }
    const HigherChart identity{false, false, false};
    return HigherPublish(pieces, identity, *projection, *cover, s, plane, ctx);
}

/// A point on the quarter grid of the unit interval.
[[nodiscard]] bool ValleyQuarter(const double x)
{
    return x == 0.0 || x == 0.25 || x == 0.5 || x == 0.75 || x == 1.0;
}

/// Clamped quartic u knots with at most three simple quarter-grid
/// interior knots.
[[nodiscard]] bool ValleyKnots(const std::vector<double>& k)
{
    if (k.size() < 11 || k.size() > 13 || std::ranges::count(k, 0.0) != 5 ||
        std::ranges::count(k, 1.0) != 5) {
        return false;
    }
    for (const double x : {0.25, 0.5, 0.75}) {
        if (std::ranges::count(k, x) > 1) {
            return false;
        }
    }
    return std::ranges::all_of(k, ValleyQuarter);
}

/// The bounded valley layout is a polynomial (4,2) graph over the
/// clamped unit rectangle, with simple quarter-grid interior u knots.
[[nodiscard]] bool ValleyLayout(const BSplineSurface& s, const Box2& requested)
{
    const bool chart = s.DegreeU == 4 && s.DegreeV == 2 && s.Weights.empty() &&
                       SearchedDomain(s, requested) == Domain(s);
    return chart && PoleCountV(s) == 3 && ReducedKnots(s.KnotsV, 2) && ValleyKnots(s.KnotsU);
}

/// Integer power coefficients of a local quartic basis. At every Cox
/// recursion level the denominator is cleared by multiplying by 12,
/// the least common multiple of nonzero quarter-grid knot distances.
using ValleyBasis = std::array<double, 5>;

/// Add a scaled linear-times-polynomial term in the exact integer basis.
void ValleyAccumulate(ValleyBasis& out, const ValleyBasis& in, const int c, const int d,
                      const int denominator)
{
    if (denominator == 0) {
        return;
    }
    const int scale = 12 / denominator;
    for (std::size_t i = 0; i < out.size(); ++i) {
        out[i] += static_cast<double>(scale * c) * in[i];
        if (i + 1 < out.size()) {
            out[i + 1] += static_cast<double>(scale * d) * in[i];
        }
    }
}

/// Restrict every original basis function to one knot interval.
/// Return 12^4 times its local power coefficients in t in [0,1].
/// Quarter-grid knots and degree four keep all integers exact in binary64.
[[nodiscard]] std::vector<ValleyBasis> ValleySpanBasis(const std::vector<double>& knots,
                                                       const std::size_t span)
{
    std::vector<int> k;
    for (const double x : knots) {
        k.push_back(static_cast<int>(4.0 * x));
    }
    const int lo = k[span];
    const int width = k[span + 1] - lo;
    std::vector<ValleyBasis> basis(k.size() - 1);
    basis[span][0] = 1.0;
    for (std::size_t p = 1; p <= 4; ++p) {
        std::vector<ValleyBasis> next(basis.size() - 1);
        for (std::size_t i = 0; i < next.size(); ++i) {
            ValleyAccumulate(next[i], basis[i], lo - k[i], width, k[i + p] - k[i]);
            const int upper = k[i + p + 1];
            ValleyAccumulate(next[i], basis[i + 1], upper - lo, -width, upper - k[i + 1]);
        }
        basis = std::move(next);
    }
    return basis;
}

/// Four times the signed height in centered transverse coordinate y:
/// A_i y^2 + B_i y + C_i for each original longitudinal B-spline row.
/// Require B_i=0 and every A_i to have one strict sign. Nonnegative
/// partition-of-unity basis functions then prove transverse definiteness.
using ValleyScalarList = std::vector<ReducedScalar>;

/// Reconstruct the transverse quadratic and collect its constant coefficients.
[[nodiscard]] std::optional<ValleyScalarList> ValleyConstants(const BSplineSurface& s,
                                                              const BSplineSurface& cover)
{
    const auto n = SeamExactNormal(cover);
    std::vector<ReducedScalar> constants;
    Sign orientation = Sign::Zero;
    for (std::size_t i = 0; i < PoleCountU(s); ++i) {
        const auto height = [&](std::size_t j) {
            return DegenerateHeight(s.Poles[3 * i + j], cover.Poles[0], n);
        };
        const auto a = height(0);
        const auto b = height(1);
        const auto c = height(2);
        if (!Difference(a, c).IsZero()) {
            return std::nullopt;
        }
        const auto ends = Sum(a, c);
        const auto quadratic = Difference(ends, Scaled(b, 2.0));
        const auto sign = quadratic.GetSign();
        if (sign == Sign::Zero || (orientation != Sign::Zero && orientation != sign)) {
            return std::nullopt;
        }
        orientation = sign;
        constants.push_back(Sum(ends, Scaled(b, 2.0)));
    }
    if (orientation == Sign::Negative) {
        for (auto& c : constants) {
            c = Scaled(c, -1.0);
        }
    }
    return constants;
}

/// Exact Bernstein signs of the longitudinal constant on one span.
/// Multiplying by 12 clears every degree-four binomial denominator.
/// Nonnegative coefficients with at least one positive coefficient
/// prove strict positivity in the open span by Bernstein positivity.
[[nodiscard]] std::optional<std::array<Sign, 5>>
ValleySpanSigns(const std::vector<double>& knots, const std::size_t span,
                const std::vector<ReducedScalar>& constants)
{
    const auto basis = ValleySpanBasis(knots, span);
    if (basis.size() != constants.size()) {
        return std::nullopt;
    }
    std::array<ReducedScalar, 5> power{};
    for (std::size_t i = 0; i < basis.size(); ++i) {
        for (std::size_t j = 0; j < power.size(); ++j) {
            power[j] = Sum(power[j], Scaled(constants[i], basis[i][j]));
        }
    }
    std::array<Sign, 5> signs{};
    for (std::size_t k = 0; k < signs.size(); ++k) {
        ReducedScalar bern{};
        for (std::size_t j = 0; j <= k; ++j) {
            const int scale = ReducedChoose(k, j) * (12 / ReducedChoose(4, j));
            bern = Sum(bern, Scaled(power[j], static_cast<double>(scale)));
        }
        signs[k] = bern.GetSign();
        if (signs[k] == Sign::Negative) {
            return std::nullopt;
        }
    }
    return signs;
}

/// One span's complete classification, including both closed endpoints.
struct ValleySpan {
    double Lo;
    double Hi;
    bool Zero;
    bool LeftZero;
    bool RightZero;
};

/// Classify every nonempty knot span of the longitudinal constant.
[[nodiscard]] std::optional<std::vector<ValleySpan>>
ValleySpans(const std::vector<double>& k, const std::vector<ReducedScalar>& constants)
{
    std::vector<ValleySpan> spans;
    for (std::size_t i = 4; i + 1 < k.size() - 4; ++i) {
        if (!(k[i] < k[i + 1])) {
            continue;
        }
        const auto signs = ValleySpanSigns(k, i, constants);
        if (!signs) {
            return std::nullopt;
        }
        const bool zero = std::ranges::all_of(*signs, [](Sign sign) { return sign == Sign::Zero; });
        const bool left = signs->front() == Sign::Zero;
        const bool right = signs->back() == Sign::Zero;
        spans.push_back({k[i], k[i + 1], zero, left, right});
    }
    return spans;
}

/// A nonzero span may vanish at an end only where a zero span adjoins it.
[[nodiscard]] bool ValleyEndsExplained(const std::vector<ValleySpan>& spans, const std::size_t i)
{
    const bool previous = i > 0 && spans[i - 1].Zero;
    const bool next = i + 1 < spans.size() && spans[i + 1].Zero;
    return spans[i].LeftZero == previous && spans[i].RightZero == next;
}

/// Join the zero spans into one connected interval, or decline.
[[nodiscard]] std::optional<Interval> ValleyJoin(const std::vector<ValleySpan>& spans)
{
    std::optional<Interval> valley;
    for (std::size_t i = 0; i < spans.size(); ++i) {
        const auto& span = spans[i];
        if (!span.Zero) {
            if (!ValleyEndsExplained(spans, i)) {
                return std::nullopt;
            }
            continue;
        }
        if (valley && valley->GetUpper() != span.Lo) {
            return std::nullopt;
        }
        valley = Interval{valley ? valley->GetLower() : span.Lo, span.Hi};
    }
    return valley;
}

/// Assemble all span certificates and reject unexplained isolated zeros
/// at knots. The initial topology admits one connected nonzero-length
/// zero interval, with one or both endpoints at interior knots.
[[nodiscard]] std::optional<Interval>
ValleyZeroInterval(const BSplineSurface& s, const std::vector<ReducedScalar>& constants)
{
    const auto spans = ValleySpans(s.KnotsU, constants);
    const auto valley = spans ? ValleyJoin(*spans) : std::nullopt;
    if (!valley || (valley->GetLower() == 0.0 && valley->GetUpper() == 1.0)) {
        return std::nullopt;
    }
    return valley;
}

/// Publish one maximal tangential branch on the proved zero interval.
/// The strictly positive transverse quadratic and exterior span signs
/// certify same-side contact and exact termination at the original knots.
[[nodiscard]] std::optional<SurfaceSurfaceIntersection>
HigherValleyGraph(const BSplineSurface& s, const Box2& requested, const BSplineSurface& plane,
                  const Box2& planeRequested, const Context& ctx)
{
    if (!ValleyLayout(s, requested) || !ReducedExactDomain(s, plane)) {
        return std::nullopt;
    }
    const auto cover = ReducedCover(plane, planeRequested);
    if (!cover || !ReducedCoverPoles(plane, *cover)) {
        return std::nullopt;
    }
    const auto projection = HigherProject(s, *cover);
    const auto constants = ValleyConstants(s, *cover);
    if (!projection || !constants) {
        return std::nullopt;
    }
    const auto interval = ValleyZeroInterval(s, *constants);
    if (!interval) {
        return std::nullopt;
    }
    const auto from = HigherAt(interval->GetLower(), 0.5);
    const auto to = HigherAt(interval->GetUpper(), 0.5);
    // The single tangential piece yields exactly one branch when published.
    const std::vector<HigherPiece> pieces{HigherPiece{{from, to}, true}};
    const HigherChart identity{false, false, false};
    return HigherPublish(pieces, identity, *projection, *cover, s, plane, ctx);
}

/// Bounded piecewise quintic/quadratic chart, with one simple midpoint
/// knot and the entire clamped unit domain searched.
[[nodiscard]] bool MixedKnotLayout(const BSplineSurface& s, const Box2& requested)
{
    if (s.DegreeU != 5 || s.DegreeV != 2 || !s.Weights.empty() ||
        SearchedDomain(s, requested) != Domain(s)) {
        return false;
    }
    const bool knots = ReducedKnots(s.KnotsU, 5) && ReducedKnots(s.KnotsV, 2);
    return knots && std::ranges::count(s.KnotsU, 0.5) == 1 && PoleCountV(s) == 3;
}

/// Transverse coefficients of four times the height, in y=2v-1,
/// on each longitudinal Bezier row. Symmetry removes the linear term.
struct MixedRow {
    ReducedScalar Quadratic;
    ReducedScalar Constant;
};

/// Exact midpoint refinement preserves all stored height coefficients.
/// The two quintic Bezier spans share precisely one row at the knot.
using MixedRowList = std::vector<MixedRow>;

/// Refine the original signed-height net and extract its symmetric transverse rows.
[[nodiscard]] std::optional<MixedRowList> MixedRows(const BSplineSurface& s,
                                                    const BSplineSurface& cover)
{
    auto net = HigherNet(s, cover);
    ReducedRaise(net, s.KnotsU, 5, true);
    if (net.Nu != 11 || net.Nv != 3) {
        return std::nullopt;
    }
    std::vector<MixedRow> rows;
    for (std::size_t i = 0; i < net.Nu; ++i) {
        const auto& a = net.Values[3 * i];
        const auto& b = net.Values[3 * i + 1];
        const auto& c = net.Values[3 * i + 2];
        if (!Difference(a, c).IsZero()) {
            return std::nullopt;
        }
        const auto ends = Sum(a, c);
        rows.push_back({Difference(ends, Scaled(b, 2.0)), Sum(ends, Scaled(b, 2.0))});
    }
    return rows;
}

/// Prove the full piecewise identity A*x*y^2 + B*x_+^5, with A and B
/// nonzero and of the same sign, for x=2u-1. The mirrored chart is
/// checked by reversing the exact Bezier rows, not by resampling.
/// On the left the degree-five Bernstein coefficients of x are (i-5)/5;
/// on the right they are i/5, and x^5 has only its last coefficient nonzero.
[[nodiscard]] bool MixedKnotMatches(const std::vector<MixedRow>& rows, const bool reverse)
{
    const auto row = [&](std::size_t i) -> const MixedRow& { return rows[reverse ? 10 - i : i]; };
    const auto& a = row(10).Quadratic;
    const auto& b = row(10).Constant;
    if (a.IsZero() || b.IsZero() || a.GetSign() != b.GetSign()) {
        return false;
    }
    for (std::size_t i = 0; i <= 10; ++i) {
        const auto& r = row(i);
        const double coefficient = static_cast<double>(i) - 5.0;
        const auto expected = Scaled(a, coefficient);
        if (!Difference(Scaled(r.Quadratic, 5.0), expected).IsZero()) {
            return false;
        }
        if (i != 10 && !r.Constant.IsZero()) {
            return false;
        }
    }
    return true;
}

/// The exact zero set consists of one terminating tangency on the
/// inactive side and the two halves of the transverse line at the knot.
[[nodiscard]] std::vector<HigherPiece> MixedKnotPieces(const bool reverse)
{
    const auto node = HigherAt(0.5, 0.5);
    return {{{node, HigherAt(reverse ? 1.0 : 0.0, 0.5)}, true},
            {{node, HigherAt(0.5, 0.0)}, false},
            {{node, HigherAt(0.5, 1.0)}, false}};
}

/// Publish the complete three-branch knot graph. A nonzero transverse
/// coordinate makes the derivative across x=0 nonzero, whereas the
/// repeated transverse root on the inactive side has same-side contact.
[[nodiscard]] std::optional<SurfaceSurfaceIntersection>
HigherMixedKnotGraph(const BSplineSurface& s, const Box2& requested, const BSplineSurface& plane,
                     const Box2& planeRequested, const Context& ctx)
{
    if (!MixedKnotLayout(s, requested) || !ReducedExactDomain(s, plane)) {
        return std::nullopt;
    }
    const auto cover = ReducedCover(plane, planeRequested);
    if (!cover || !ReducedCoverPoles(plane, *cover)) {
        return std::nullopt;
    }
    const auto rows = MixedRows(s, *cover);
    if (!rows) {
        return std::nullopt;
    }
    const bool forward = MixedKnotMatches(*rows, false);
    if (!forward && !MixedKnotMatches(*rows, true)) {
        return std::nullopt;
    }
    const auto projection = HigherProject(s, *cover);
    if (!projection) {
        return std::nullopt;
    }
    const HigherChart identity{false, false, false};
    return HigherPublish(MixedKnotPieces(!forward), identity, *projection, *cover, s, plane, ctx);
}
