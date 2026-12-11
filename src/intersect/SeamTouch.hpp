// SPDX-FileCopyrightText: 2026 Onur Tuncer and Stereon contributors
// SPDX-License-Identifier: MPL-2.0
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

// Included by GenericSSI.cpp beside the planar-support certificates. For a
// closed Bezier chain with one quadratic transverse span, bisect that span
// exactly. A planar cover can touch only at zeros of the signed homogeneous
// numerator. A common weak sign of all coefficients and a strict sign at
// every corner but one per cell makes the numerator strictly signed in the
// interior of every edge and face. The two allowed corners are the same
// seam point (ClosesAlong). No derivative continuity across the seam is
// needed, and no nearby loop or second contact can pass this certificate.

using SeamExact3 = std::array<DynamicExpansion, 3>;

/// Exact Cartesian differences as expansions, without a rounded subtraction.
[[nodiscard]] SeamExact3 SeamExactOffset(const Point3& a, const Point3& b)
{
    return {DynamicExpansion{TwoDiff(a.X, b.X)}, DynamicExpansion{TwoDiff(a.Y, b.Y)},
            DynamicExpansion{TwoDiff(a.Z, b.Z)}};
}

/// One component of the exact cross product of two expansion vectors.
[[nodiscard]] DynamicExpansion SeamExactCrossAt(const SeamExact3& a, const SeamExact3& b,
                                                const std::size_t j, const std::size_t k)
{
    return Difference(Product(a[j], b[k]), Product(a[k], b[j]));
}

/// The support uses exact determinant coefficients, not a rounded normal.
[[nodiscard]] SeamExact3 SeamExactNormal(const BSplineSurface& plane)
{
    const auto u = SeamExactOffset(plane.Poles[2], plane.Poles[0]);
    const auto v = SeamExactOffset(plane.Poles[1], plane.Poles[0]);
    return {SeamExactCrossAt(u, v, 1, 2), SeamExactCrossAt(u, v, 2, 0),
            SeamExactCrossAt(u, v, 0, 1)};
}

/// Check the exponent range for all factors of the exact support determinant.
[[nodiscard]] bool ExactSupportDomain(const BSplineSurface& s, const BSplineSurface& plane)
{
    ExponentRange range;
    for (const BSplineSurface* surface : {&s, &plane}) {
        for (const Point3& p : surface->Poles) {
            range.Include(p.X);
            range.Include(p.Y);
            range.Include(p.Z);
        }
        for (const double w : surface->Weights) {
            range.Include(w);
        }
    }
    // Three spatial factors and one weight. The headroom also covers the
    // dyadic split's factors of two (no fractions are needed for its signs).
    return CheckDomain(range, 4).Status == DomainStatus::Inside;
}

/// Prove the fourth pole is the affine parallelogram corner by exact differences.
[[nodiscard]] bool ExactAffineCover(const BSplineSurface& p)
{
    const auto a = SeamExactOffset(p.Poles[3], p.Poles[2]);
    const auto b = SeamExactOffset(p.Poles[1], p.Poles[0]);
    return std::ranges::equal(
        a, b, [](const auto& x, const auto& y) { return Difference(x, y).IsZero(); });
}

/// The exact weighted signed support determinant at a Cartesian control pole.
[[nodiscard]] DynamicExpansion SeamHeight(const Along& d, const Point3& base, const SeamExact3& n,
                                          const std::size_t i, const std::size_t j)
{
    const std::size_t k = PoleAlong(d, i, j);
    const auto delta = SeamExactOffset(d.S.Poles[k], base);
    return Scaled(
        Sum(Sum(Product(n[0], delta[0]), Product(n[1], delta[1])), Product(n[2], delta[2])),
        d.S.Weights[k]);
}

/// Midpoint de Casteljau coefficients after positive rescalings; signs
/// only. Each row contains the start, two new interior controls, the
/// midpoint and the end (the midpoint belongs to both halves).
[[nodiscard]] std::array<Sign, 5> SeamHalfSigns(const Along& d, const Point3& base,
                                                const SeamExact3& n, const std::size_t i)
{
    const auto a = SeamHeight(d, base, n, i, 0);
    const auto b = SeamHeight(d, base, n, i, 1);
    const auto c = SeamHeight(d, base, n, i, 2);
    const auto ab = Sum(a, b);
    const auto bc = Sum(b, c);
    return {a.GetSign(), ab.GetSign(), Sum(ab, bc).GetSign(), bc.GetSign(), c.GetSign()};
}

/// The first span determines orientation. A zero is permitted at a control
/// away from a corner, but never at another corner of either half-cell.
[[nodiscard]] bool CheckSeamRow(const std::array<Sign, 5>& signs, const Sign side,
                                const bool atBreak, const bool seam)
{
    if (seam && signs[2] != Sign::Zero) {
        return false;
    }
    for (std::size_t j = 0; j < signs.size(); ++j) {
        const bool strict = atBreak && j % 2 == 0 && !(seam && j == 2);
        if (signs[j] != side && (strict || signs[j] != Sign::Zero)) {
            return false;
        }
    }
    return true;
}

/// Prove a common weak sign and strict non-seam corners over every half-cell.
[[nodiscard]] bool SeamSupports(const Along& d, const Point3& base, const SeamExact3& n,
                                const std::size_t degree)
{
    const Sign side = SeamHalfSigns(d, base, n, 0)[0];
    if (side == Sign::Zero) {
        return false;
    }
    for (std::size_t i = 0; i < d.Count; ++i) {
        const bool seam = i == 0 || i + 1 == d.Count;
        if (!CheckSeamRow(SeamHalfSigns(d, base, n, i), side, i % degree == 0, seam)) {
            return false;
        }
    }
    return true;
}

/// Every interior knot has full Bezier multiplicity and the two ends are
/// clamped. The caller has already checked that the first and last rows agree.
[[nodiscard]] bool ClosedBezierChain(const Along& d, const std::vector<double>& knots,
                                     const std::size_t degree)
{
    if (d.Count <= degree + 1 || (d.Count - 1) % degree != 0 || !Clamped(knots, degree)) {
        return false;
    }
    for (std::size_t r = degree + 1; r < d.Count; r += degree) {
        if (RunEnd(knots, r) != r + degree) {
            return false;
        }
    }
    return true;
}

/// Enclose the Cartesian rational midpoint of the common seam control row.
[[nodiscard]] Bounds SeamMidpoint(const Along& d)
{
    Bounds sum{Interval{0.0}, Interval{0.0}, Interval{0.0}};
    Interval weight{0.0};
    for (std::size_t j = 0; j < 3; ++j) {
        const auto i = PoleAlong(d, 0, j);
        const Point3& p = d.S.Poles[i];
        const Interval w = Interval{d.S.Weights[i]} * Interval{j == 1 ? 2.0 : 1.0};
        const auto pole = Exactly(Vec3{p.X, p.Y, p.Z});
        for (std::size_t k = 0; k < sum.size(); ++k) {
            sum[k] = sum[k] + w * pole[k];
        }
        weight = weight + w;
    }
    if (!(weight.GetLower() > 0.0)) {
        return {Interval::Everything(), Interval::Everything(), Interval::Everything()};
    }
    return {sum[0] / weight, sum[1] / weight, sum[2] / weight};
}

/// Check the true affine inverse encloses an interior point. The rounded
/// foot is just a representative; its gap is checked independently.
[[nodiscard]] bool SeamFootInside(const BSplineSurface& plane, const Bounds& point)
{
    const Point3& base = plane.Poles[0];
    const Bounds d{point[0] - Interval{base.X}, point[1] - Interval{base.Y},
                   point[2] - Interval{base.Z}};
    const auto u = SeamOffset(plane.Poles[2], base);
    const auto v = SeamOffset(plane.Poles[1], base);
    const auto n = CrossOf(u, v);
    const Interval nn = DotOf(n, n);
    if (!(nn.GetLower() > 0.0)) {
        return false;
    }
    const Interval onU = DotOf(CrossOf(d, v), n) / nn;
    const Interval onV = DotOf(CrossOf(u, d), n) / nn;
    return onU.GetLower() > 0.0 && onU.GetUpper() < 1.0 && onV.GetLower() > 0.0 &&
           onV.GetUpper() < 1.0;
}

/// Certify the representative and the affine foot against tolerance and resolution.
[[nodiscard]] std::optional<IntersectionPoint>
SeamTouchAt(const Along& d, const BSplineSurface& plane, const double mid, const Vec3& normal,
            const double tolerance, const Context& ctx)
{
    const Bounds bound = SeamMidpoint(d);
    if (!SeamFootInside(plane, bound)) {
        return std::nullopt;
    }
    const Point3 point = Middle(bound);
    const Point2 foot = SeamFoot(point, plane, normal);
    const auto gap = ProvedPoleGap(plane, point, foot, tolerance);
    const auto radius =
        DistanceBetween(Bounds{bound[0] - Interval{point.X}, bound[1] - Interval{point.Y},
                               bound[2] - Interval{point.Z}})
            .GetUpper();
    const double error = gap ? std::max(*gap, radius) : std::numeric_limits<double>::infinity();
    if (!(error <= ctx.GetResolution())) {
        return std::nullopt;
    }
    const Box2 domain = Domain(d.S);
    const Point2 at =
        d.AlongU ? Point2{domain.X.GetLower(), mid} : Point2{mid, domain.Y.GetLower()};
    return IntersectionPoint{point, at, foot, error};
}

/// The transverse midpoint, expressed exactly in the input parameter.
[[nodiscard]] std::optional<double> SeamMidParameter(const std::vector<double>& knots)
{
    const double lo = knots.front();
    const double hi = knots.back();
    const double mid = 0.5 * lo + 0.5 * hi;
    if (!(lo < mid && mid < hi) || !Difference(TwoDiff(mid, lo), TwoDiff(hi, mid)).IsZero()) {
        return std::nullopt;
    }
    return mid;
}

/// Require equal closed boundary rows, Bezier-chain knots and one quadratic cross span.
[[nodiscard]] bool MatchesSeamLayout(const Along& d, const std::size_t degree)
{
    const auto& s = d.S;
    const bool alongU = d.AlongU;
    return d.Other == 3 && (alongU ? s.DegreeV : s.DegreeU) == 2 && ClosesAlong(s, alongU) &&
           ClosedBezierChain(d, alongU ? s.KnotsU : s.KnotsV, degree);
}

/// Try the support certificate in the given closed parameter direction.
[[nodiscard]] std::optional<IntersectionPoint>
SeamTouchAlong(const BSplineSurface& s, const BSplineSurface& plane, const Vec3& normal,
               const bool alongU, const double tolerance, const Context& ctx)
{
    const auto degree = static_cast<std::size_t>(alongU ? s.DegreeU : s.DegreeV);
    const Along d{s, alongU, alongU ? PoleCountU(s) : PoleCountV(s),
                  alongU ? PoleCountV(s) : PoleCountU(s)};
    if (!MatchesSeamLayout(d, degree)) {
        return std::nullopt;
    }
    const auto mid = SeamMidParameter(alongU ? s.KnotsV : s.KnotsU);
    if (!mid || !SeamSupports(d, plane.Poles[0], SeamExactNormal(plane), degree)) {
        return std::nullopt;
    }
    return SeamTouchAt(d, plane, *mid, normal, tolerance, ctx);
}

/// Accept a globally isolated seam contact only on full supported charts and an affine cover.
[[nodiscard]] std::optional<IntersectionPoint>
ClosedSeamTouch(const BSplineSurface& s, const Box2& requested, const BSplineSurface& plane,
                const Box2& planeRequested, const double tolerance, const Context& ctx)
{
    if (!(tolerance > 0.0) || !PoleLayouts(s, requested, plane, planeRequested) ||
        !(ClosesAlong(s, true) || ClosesAlong(s, false)) || !ExactSupportDomain(s, plane) ||
        !ExactAffineCover(plane)) {
        return std::nullopt;
    }
    const auto n = PoleCoverNormal(plane, ctx);
    if (!n) {
        return std::nullopt;
    }
    if (auto point = SeamTouchAlong(s, plane, *n, true, tolerance, ctx)) {
        return point;
    }
    return SeamTouchAlong(s, plane, *n, false, tolerance, ctx);
}
