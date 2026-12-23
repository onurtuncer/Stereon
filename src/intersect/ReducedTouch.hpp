// SPDX-FileCopyrightText: 2026 Onur Tuncer and Stereon contributors
// SPDX-License-Identifier: MPL-2.0
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

// Included after DegenerateTouch.hpp. A bounded Lyapunov-Schmidt solver
// for a full polynomial degree-(2,4) chart, or its transpose, against an
// affine cover. Recover the exact global height from its Bezier pieces,
// eliminate the quadratic coordinate, then prove the sign of the reduced
// discriminant. Exact cancellation is essential at the quartic zero.

using ReducedScalar = DynamicExpansion;
using ReducedPoly = std::array<ReducedScalar, 5>;
using ReducedHeight = std::array<ReducedPoly, 3>;

/// A clamped unit chart with at most the midpoint as an interior knot.
[[nodiscard]] bool ReducedKnots(const std::vector<double>& knots, const int degree)
{
    const auto p = static_cast<std::size_t>(degree);
    if (knots.size() < 2 * (p + 1) || knots.size() > 3 * p + 2) {
        return false;
    }
    return std::ranges::count(knots, 0.0) == degree + 1 &&
           std::ranges::count(knots, 1.0) == degree + 1 &&
           std::ranges::all_of(knots, [](double t) { return t == 0.0 || t == 0.5 || t == 1.0; });
}

/// Extra exponent headroom for products of two support determinants,
/// exact midpoint refinement and the integer power-basis transforms.
[[nodiscard]] bool ReducedExactDomain(const BSplineSurface& s, const BSplineSurface& plane)
{
    ExponentRange range;
    for (const BSplineSurface* patch : {&s, &plane}) {
        for (const Point3& p : patch->Poles) {
            if (!std::isfinite(p.X) || !std::isfinite(p.Y) || !std::isfinite(p.Z)) {
                return false;
            }
            range.Include(p.X);
            range.Include(p.Y);
            range.Include(p.Z);
        }
    }
    constexpr int Low = -150;
    constexpr int High = 140;
    return range.IsEmpty() || (range.Lowest >= Low && range.Highest <= High);
}

/// Input heights in the order (quadratic coordinate, quartic coordinate).
struct ReducedNet {
    std::size_t Nu;
    std::size_t Nv;
    std::vector<ReducedScalar> Values;
};

/// Exact support determinant coefficients, transposed if needed.
[[nodiscard]] ReducedNet ReducedCoefficients(const BSplineSurface& s, const BSplineSurface& plane)
{
    const bool acrossU = s.DegreeU == 2;
    const auto n = SeamExactNormal(plane);
    const std::size_t nu = PoleCountU(s);
    const std::size_t nv = PoleCountV(s);
    ReducedNet net{acrossU ? nu : nv, acrossU ? nv : nu, {}};
    for (std::size_t i = 0; i < net.Nu; ++i) {
        for (std::size_t j = 0; j < net.Nv; ++j) {
            const std::size_t k = acrossU ? i * nv + j : j * nv + i;
            net.Values.push_back(DegenerateHeight(s.Poles[k], plane.Poles[0], n));
        }
    }
    return net;
}

/// Boehm insertion at 1/2. Every affected fraction is exactly 0, 1/2
/// or 1 for the admitted knot alphabet; perform the blend as expansions.
[[nodiscard]] std::vector<ReducedScalar> ReducedInsert(const std::vector<ReducedScalar>& line,
                                                       const std::vector<double>& knots,
                                                       const std::size_t p)
{
    const auto upper = std::ranges::upper_bound(knots, 0.5);
    const auto above = static_cast<std::size_t>(upper - knots.begin());
    const std::size_t k = above - 1;
    std::vector<ReducedScalar> result;
    for (std::size_t i = 0; i <= line.size(); ++i) {
        if (i <= k - p) {
            result.push_back(line[i]);
        } else if (i > k) {
            result.push_back(line[i - 1]);
        } else {
            const double alpha = (0.5 - knots[i]) / (knots[i + p] - knots[i]);
            result.push_back(Sum(Scaled(line[i - 1], 1.0 - alpha), Scaled(line[i], alpha)));
        }
    }
    return result;
}

/// Refine all lines in one tensor direction once.
[[nodiscard]] ReducedNet ReducedInsertNet(const ReducedNet& net, const std::vector<double>& knots,
                                          const std::size_t p, const bool u)
{
    ReducedNet result{net.Nu + (u ? 1 : 0), net.Nv + (u ? 0 : 1), {}};
    result.Values.resize(result.Nu * result.Nv);
    for (std::size_t j = 0; j < (u ? net.Nv : net.Nu); ++j) {
        std::vector<ReducedScalar> line;
        for (std::size_t i = 0; i < (u ? net.Nu : net.Nv); ++i) {
            line.push_back(net.Values[u ? i * net.Nv + j : j * net.Nv + i]);
        }
        const auto inserted = ReducedInsert(line, knots, p);
        for (std::size_t i = 0; i < inserted.size(); ++i) {
            result.Values[u ? i * result.Nv + j : j * result.Nv + i] = inserted[i];
        }
    }
    return result;
}

/// Raise an existing midpoint to full Bezier multiplicity.
void ReducedRaise(ReducedNet& net, std::vector<double> knots, const std::size_t p, const bool u)
{
    auto count = static_cast<std::size_t>(std::ranges::count(knots, 0.5));
    if (count == 0) {
        return;
    }
    while (count < p) {
        net = ReducedInsertNet(net, knots, p, u);
        knots.insert(std::ranges::upper_bound(knots, 0.5), 0.5);
        ++count;
    }
}

/// Small exact integer binomial coefficients (degrees at most four).
[[nodiscard]] constexpr int ReducedChoose(const std::size_t n, const std::size_t k)
{
    int value = 1;
    for (std::size_t i = 0; i < k; ++i) {
        value = value * static_cast<int>(n - i) / static_cast<int>(i + 1);
    }
    return value;
}

using ReducedBasis = std::array<double, 5>;

/// Multiply a small power polynomial by a linear factor, exactly in integers.
[[nodiscard]] ReducedBasis ReducedMultiplyLinear(const ReducedBasis& p, const double a,
                                                 const double b)
{
    ReducedBasis result{};
    for (std::size_t k = 0; k < p.size(); ++k) {
        result[k] += a * p[k];
        if (k + 1 < p.size()) {
            result[k + 1] += b * p[k];
        }
    }
    return result;
}

/// The i-th degree-p Bernstein basis, in the global centered coordinate
/// x=2u-1, multiplied by 2^p. Each span uses the same positive scale.
[[nodiscard]] ReducedBasis ReducedPowerBasis(const std::size_t p, const std::size_t i,
                                             const std::size_t span, const bool split)
{
    const double a = split ? (span == 0 ? 2.0 : 0.0) : 1.0;
    const double b = split ? 2.0 : 1.0;
    ReducedBasis result{static_cast<double>(ReducedChoose(p, i))};
    for (std::size_t j = 0; j < p; ++j) {
        result = j < i ? ReducedMultiplyLinear(result, a, b)
                       : ReducedMultiplyLinear(result, 2.0 - a, -b);
    }
    return result;
}

/// Add a tensor Bernstein term to the common global power polynomial.
void ReducedAccumulate(ReducedHeight& h, const ReducedScalar& value, const ReducedBasis& u,
                       const ReducedBasis& v)
{
    for (std::size_t i = 0; i < h.size(); ++i) {
        for (std::size_t j = 0; j < h[i].size(); ++j) {
            h[i][j] = Sum(h[i][j], Scaled(value, u[i] * v[j]));
        }
    }
}

/// Extract one Bezier patch in global centered power coordinates.
[[nodiscard]] ReducedHeight ReducedPatch(const ReducedNet& net, const std::size_t u,
                                         const std::size_t v)
{
    ReducedHeight h{};
    for (std::size_t i = 0; i < 3; ++i) {
        const auto bu = ReducedPowerBasis(2, i, u, net.Nu > 3);
        for (std::size_t j = 0; j < 5; ++j) {
            const auto bv = ReducedPowerBasis(4, j, v, net.Nv > 5);
            ReducedAccumulate(h, net.Values[(2 * u + i) * net.Nv + 4 * v + j], bu, bv);
        }
    }
    return h;
}

/// Exact equality of the polynomials, not a derivative-continuity heuristic.
[[nodiscard]] bool ReducedEqual(const ReducedHeight& a, const ReducedHeight& b)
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

/// All refined pieces must represent one global polynomial. This proves
/// invariance under exact midpoint insertion, including a cut through the zero.
[[nodiscard]] std::optional<ReducedHeight> ReducedGlobalHeight(const BSplineSurface& s,
                                                               const BSplineSurface& plane)
{
    ReducedNet net = ReducedCoefficients(s, plane);
    const bool u = s.DegreeU == 2;
    ReducedRaise(net, u ? s.KnotsU : s.KnotsV, 2, true);
    ReducedRaise(net, u ? s.KnotsV : s.KnotsU, 4, false);
    auto h = ReducedPatch(net, 0, 0);
    for (std::size_t i = 0; i < (net.Nu - 1) / 2; ++i) {
        for (std::size_t j = 0; j < (net.Nv - 1) / 4; ++j) {
            if (!ReducedEqual(h, ReducedPatch(net, i, j))) {
                return std::nullopt;
            }
        }
    }
    return h;
}

/// Outward interval enclosure of an exact expansion.
[[nodiscard]] Interval ReducedEnclose(const ReducedScalar& a)
{
    Interval result{0.0};
    for (double component : a.GetComponents()) {
        result = result + Interval{component};
    }
    return result;
}

/// Convert power coefficients in y=2v-1 to quartic Bernstein coefficients,
/// scaled by 12 to clear every binomial denominator.
[[nodiscard]] ReducedPoly ReducedBernstein(const ReducedPoly& p)
{
    ReducedPoly bern{};
    for (std::size_t i = 0; i < bern.size(); ++i) {
        for (std::size_t j = 0; j < p.size(); ++j) {
            int factor = 0;
            for (std::size_t k = 0; k <= std::min(i, j); ++k) {
                const int sign = (j - k) % 2 == 0 ? 1 : -1;
                factor += sign * (1 << k) * ReducedChoose(j, k) * ReducedChoose(i, k) *
                          (12 / ReducedChoose(4, k));
            }
            bern[i] = Sum(bern[i], Scaled(p[j], static_cast<double>(factor)));
        }
    }
    return bern;
}

/// Subdivide exact quartic Bernstein coefficients at a dyadic midpoint.
[[nodiscard]] std::array<ReducedPoly, 2> ReducedSplit(ReducedPoly p)
{
    std::array<ReducedPoly, 2> halves{};
    halves[0][0] = p[0];
    halves[1][4] = p[4];
    for (std::size_t k = 1; k < p.size(); ++k) {
        for (std::size_t i = 0; i + k < p.size(); ++i) {
            p[i] = Scaled(Sum(p[i], p[i + 1]), 0.5);
        }
        halves[0][k] = p[0];
        halves[1][4 - k] = p[4 - k];
    }
    return halves;
}

/// Strict positive lower bound of a Bernstein hull, if interval rounding
/// can establish it. Subdivision is bounded; uncertainty is refusal.
[[nodiscard]] bool ReducedPositiveBernstein(const ReducedPoly& p, const int depth)
{
    const auto strictlyPositive = [](const ReducedScalar& a) {
        return ReducedEnclose(a).GetLower() > 0.0;
    };
    const bool positive = std::ranges::all_of(p, strictlyPositive);
    if (positive) {
        return true;
    }
    if (depth == 0 || p.front().GetSign() != Sign::Positive ||
        p.back().GetSign() != Sign::Positive) {
        return false;
    }
    const auto halves = ReducedSplit(p);
    return ReducedPositiveBernstein(halves[0], depth - 1) &&
           ReducedPositiveBernstein(halves[1], depth - 1);
}

/// Strict sign certificate over the whole longitudinal chart.
[[nodiscard]] bool ReducedPositive(const ReducedPoly& p)
{
    constexpr int Depth = 8;
    return ReducedPositiveBernstein(ReducedBernstein(p), Depth);
}

/// Form 2A +/- B, the stationary derivative at the transverse boundaries
/// with signs chosen to prove the stationary graph stays strictly inside.
[[nodiscard]] ReducedPoly ReducedBoundary(const ReducedHeight& h, const double side)
{
    ReducedPoly p{};
    for (std::size_t i = 0; i < p.size(); ++i) {
        p[i] = Sum(Scaled(h[2][i], 2.0), Scaled(h[1][i], side));
    }
    return p;
}

/// Exact convolution of 4AC-B^2. Its first four Taylor coefficients must
/// vanish identically; the remaining quartic is the reduced sign factor.
[[nodiscard]] std::optional<ReducedPoly> ReducedDiscriminant(const ReducedHeight& h)
{
    std::array<ReducedScalar, 9> d{};
    for (std::size_t i = 0; i < 5; ++i) {
        for (std::size_t j = 0; j < 5; ++j) {
            const auto ac = Scaled(Product(h[2][i], h[0][j]), 4.0);
            const auto bb = Product(h[1][i], h[1][j]);
            d[i + j] = Sum(d[i + j], Difference(ac, bb));
        }
    }
    for (std::size_t i = 0; i < 4; ++i) {
        if (!d[i].IsZero()) {
            return std::nullopt;
        }
    }
    return ReducedPoly{d[4], d[5], d[6], d[7], d[8]};
}

/// Normalize the support orientation without altering its zero set.
void ReducedOrient(ReducedHeight& h)
{
    if (h[2][0].GetSign() == Sign::Negative) {
        for (auto& p : h) {
            for (auto& c : p) {
                c = Scaled(c, -1.0);
            }
        }
    }
}

/// The interval-certified implicit transverse solve. A>0 and 2A +/- B>0
/// prove a unique stationary graph x=-B/(2A) in the chart for every y.
/// The exact Taylor factor of its reduced height must have positive sign.
[[nodiscard]] std::optional<Interval> ReducedRoot(ReducedHeight h)
{
    ReducedOrient(h);
    if (!ReducedPositive(h[2]) || !ReducedPositive(ReducedBoundary(h, 1.0)) ||
        !ReducedPositive(ReducedBoundary(h, -1.0))) {
        return std::nullopt;
    }
    const auto d = ReducedDiscriminant(h);
    if (!d || !ReducedPositive(*d)) {
        return std::nullopt;
    }
    const Interval a = ReducedEnclose(h[2][0]);
    if (!(a.GetLower() > 0.0)) {
        return std::nullopt;
    }
    const Interval x = -ReducedEnclose(h[1][0]) / (Interval{2.0} * a);
    const Interval u = (x + Interval{1.0}) * Interval{0.5};
    if (!(u.GetLower() > 0.0 && u.GetUpper() < 1.0)) {
        return std::nullopt;
    }
    return u;
}

/// Extend the interval hull by one independently enclosed patch value.
void ReducedExtend(Bounds& hull, const Bounds& point)
{
    for (std::size_t i = 0; i < point.size(); ++i) {
        hull[i] = Interval{std::min(hull[i].GetLower(), point[i].GetLower()),
                           std::max(hull[i].GetUpper(), point[i].GetUpper())};
    }
}

/// Enclose every incident chart piece at the certified parameter box.
/// The hull contains the exact root and the rounded published parameter.
[[nodiscard]] std::optional<Bounds> ReducedPointBox(const BSplineSurface& s, const Interval& u,
                                                    const Interval& v)
{
    const auto patches = PatchesOf(s);
    if (!patches) {
        return std::nullopt;
    }
    std::optional<Bounds> result;
    for (const Patch& patch : *patches) {
        const Interval x = Intersection(u, patch.Parameters.X);
        const Interval y = Intersection(v, patch.Parameters.Y);
        if (x.IsEmpty() || y.IsEmpty()) {
            continue;
        }
        const auto p = CartesianOf(ValueOf(patch.Poles, patch.Parameters, x, y));
        if (!std::ranges::all_of(p, [](const Interval& c) { return c.IsBounded(); })) {
            return std::nullopt;
        }
        if (!result) {
            result = p;
        } else {
            ReducedExtend(*result, p);
        }
    }
    return result;
}

/// Certify an affine cover's actual stored control net against its corner
/// parallelogram, including exact degree-one midpoint knot refinements.
[[nodiscard]] std::optional<BSplineSurface> ReducedCover(const BSplineSurface& p,
                                                         const Box2& requested)
{
    if (p.DegreeU != 1 || p.DegreeV != 1 || !p.Weights.empty() ||
        SearchedDomain(p, requested) != Domain(p) || !ReducedKnots(p.KnotsU, 1) ||
        !ReducedKnots(p.KnotsV, 1)) {
        return std::nullopt;
    }
    const std::size_t nu = PoleCountU(p);
    const std::size_t nv = PoleCountV(p);
    BSplineSurface cover = p;
    cover.KnotsU = {0.0, 0.0, 1.0, 1.0};
    cover.KnotsV = cover.KnotsU;
    cover.Poles = {p.Poles.front(), p.Poles[nv - 1], p.Poles[(nu - 1) * nv], p.Poles.back()};
    return cover;
}

/// Verify each degree-one control point is its exact affine image.
[[nodiscard]] bool ReducedCoverPoles(const BSplineSurface& p, const BSplineSurface& cover)
{
    const auto& base = cover.Poles[0];
    const auto du = SeamExactOffset(cover.Poles[2], base);
    const auto dv = SeamExactOffset(cover.Poles[1], base);
    const std::size_t nv = PoleCountV(p);
    for (std::size_t i = 0; i < PoleCountU(p); ++i) {
        for (std::size_t j = 0; j < nv; ++j) {
            const auto actual = SeamExactOffset(p.Poles[i * nv + j], base);
            for (std::size_t k = 0; k < actual.size(); ++k) {
                const auto alongU = Scaled(du[k], p.KnotsU[i + 1]);
                const auto alongV = Scaled(dv[k], p.KnotsV[j + 1]);
                const auto expected = Sum(alongU, alongV);
                if (!Difference(actual[k], expected).IsZero()) {
                    return false;
                }
            }
        }
    }
    return true;
}

/// Publish only after independently enclosing the original patch point
/// and the actual affine cover witness within the unchanged resolution.
[[nodiscard]] std::optional<IntersectionPoint>
ReducedWitnessAt(const BSplineSurface& s, const BSplineSurface& plane, const Vec3& normal,
                 const Interval& u, const Interval& v, const double tolerance, const Context& ctx)
{
    const auto box = ReducedPointBox(s, u, v);
    if (!box || !SeamFootInside(plane, *box)) {
        return std::nullopt;
    }
    const Point3 point = Middle(*box);
    const Point2 foot = SeamFoot(point, plane, normal);
    const auto gap = ProvedPoleGap(plane, point, foot, tolerance);
    const double radius = DistanceBetween(MinusOf(*box, Exactly(ToVec(point)))).GetUpper();
    const double error = gap ? std::max(*gap, radius) : Infinity;
    if (!(error <= ctx.GetResolution())) {
        return std::nullopt;
    }
    const Point2 at{Midpoint(u), Midpoint(v)};
    return IntersectionPoint{point, at, foot, error};
}

/// Preserve the established rank-one and centered-quartic witness interface.
[[nodiscard]] std::optional<IntersectionPoint>
ReducedWitness(const BSplineSurface& s, const BSplineSurface& plane, const Vec3& normal,
               const Interval& root, const double tolerance, const Context& ctx)
{
    const bool acrossU = s.DegreeU == 2;
    const Interval u = acrossU ? root : Interval{0.5};
    const Interval v = acrossU ? Interval{0.5} : root;
    return ReducedWitnessAt(s, plane, normal, u, v, tolerance, ctx);
}

/// The full supported polynomial quadratic-quartic chart layout.
[[nodiscard]] bool ReducedSurfaceLayout(const BSplineSurface& s, const Box2& requested)
{
    const bool degrees = (s.DegreeU == 2 && s.DegreeV == 4) || (s.DegreeU == 4 && s.DegreeV == 2);
    return degrees && s.Weights.empty() && SearchedDomain(s, requested) == Domain(s) &&
           ReducedKnots(s.KnotsU, s.DegreeU) && ReducedKnots(s.KnotsV, s.DegreeV);
}

/// A complete rank-one scalar height reduction for the bounded polynomial
/// chart family, including exact midpoint refinement of either surface.
[[nodiscard]] std::optional<IntersectionPoint>
ReducedRankOne(const BSplineSurface& s, const Box2& requested, const BSplineSurface& plane,
               const Box2& planeRequested, const double tolerance, const Context& ctx)
{
    if (!(tolerance > 0.0) || !ReducedSurfaceLayout(s, requested)) {
        return std::nullopt;
    }
    const auto cover = ReducedCover(plane, planeRequested);
    if (!cover || !ReducedExactDomain(s, plane) || !ReducedCoverPoles(plane, *cover)) {
        return std::nullopt;
    }
    const auto n = PoleCoverNormal(*cover, ctx);
    const auto h = n ? ReducedGlobalHeight(s, *cover) : std::nullopt;
    const auto root = h ? ReducedRoot(*h) : std::nullopt;
    return root ? ReducedWitness(s, *cover, *n, *root, tolerance, ctx) : std::nullopt;
}

/// Preserve the constant-cost separable certificate before the general
/// bounded quadratic transverse solve.
[[nodiscard]] std::optional<IntersectionPoint>
RankOneContact(const BSplineSurface& s, const Box2& requested, const BSplineSurface& plane,
               const Box2& planeRequested, const double tolerance, const Context& ctx)
{
    if (auto point = RankOneDegenerateTouch(s, requested, plane, planeRequested, tolerance, ctx)) {
        return point;
    }
    return ReducedRankOne(s, requested, plane, planeRequested, tolerance, ctx);
}
