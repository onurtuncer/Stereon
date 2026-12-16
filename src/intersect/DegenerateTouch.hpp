// SPDX-FileCopyrightText: 2026 Onur Tuncer and Stereon contributors
// SPDX-License-Identifier: MPL-2.0
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, you can obtain one at https://mozilla.org/MPL/2.0/.

// Included by GenericSSI.cpp after SeamTouch.hpp. First bounded
// Lyapunov-Schmidt reduction: a polynomial Bezier patch against an exact
// affine cover. The scalar support determinant has the exact separable
// form a(1-2u)^2 + b(1-2v)^4, or the transposed form. Solving the
// transverse stationarity equation gives u=1/2; the reduced equation
// has one quartic zero. The Bernstein coefficient identities prove
// this over the whole chart, not merely at a sampled candidate.
// The witness and affine inverse are independently interval-enclosed.

/// A single clamped Bezier span on the unit interval.
[[nodiscard]] bool DegenerateUnitSpan(const std::vector<double>& knots, const int degree)
{
    const auto count = static_cast<std::size_t>(degree + 1);
    return knots.size() == 2 * count &&
           std::ranges::all_of(knots.begin(), knots.begin() + static_cast<std::ptrdiff_t>(count),
                               [](double k) { return k == 0.0; }) &&
           std::ranges::all_of(knots.begin() + static_cast<std::ptrdiff_t>(count), knots.end(),
                               [](double k) { return k == 1.0; });
}

/// Only the exact polynomial quadratic-quartic chart or its transpose.
[[nodiscard]] bool DegenerateLayout(const BSplineSurface& s, const Box2& requested)
{
    const bool degrees =
        (s.DegreeU == 2 && s.DegreeV == 4) || (s.DegreeU == 4 && s.DegreeV == 2);
    return degrees && s.Weights.empty() && SearchedDomain(s, requested) == Domain(s) &&
           DegenerateUnitSpan(s.KnotsU, s.DegreeU) && DegenerateUnitSpan(s.KnotsV, s.DegreeV);
}

/// Exact signed height, up to the nonzero length of the cover normal.
[[nodiscard]] DynamicExpansion DegenerateHeight(const Point3& p, const Point3& base,
                                                const SeamExact3& n)
{
    const auto d = SeamExactOffset(p, base);
    return Sum(Sum(Product(n[0], d[0]), Product(n[1], d[1])), Product(n[2], d[2]));
}

/// The Bernstein coefficients of (1-2t)^k are alternating +/-1.
/// Verify the full tensor identity 2h_ij = (-1)^i A + (-1)^j B,
/// where A=2a and B=2b; no near-zero or approximate equality is accepted.
[[nodiscard]] bool DegenerateSigns(const BSplineSurface& s, const BSplineSurface& plane)
{
    const auto n = SeamExactNormal(plane);
    const auto& base = plane.Poles[0];
    const std::size_t nv = PoleCountV(s);
    const auto h00 = DegenerateHeight(s.Poles[0], base, n);
    const auto a = Difference(h00, DegenerateHeight(s.Poles[nv], base, n));
    const auto b = Difference(h00, DegenerateHeight(s.Poles[1], base, n));
    if (a.IsZero() || a.GetSign() != b.GetSign()) {
        return false;
    }
    for (std::size_t i = 0; i < PoleCountU(s); ++i) {
        for (std::size_t j = 0; j < nv; ++j) {
            const auto ai = Scaled(a, i % 2 == 0 ? 1.0 : -1.0);
            const auto bj = Scaled(b, j % 2 == 0 ? 1.0 : -1.0);
            const auto expected = Sum(ai, bj);
            const auto actual = Scaled(DegenerateHeight(s.Poles[i * nv + j], base, n), 2.0);
            if (!Difference(actual, expected).IsZero()) {
                return false;
            }
        }
    }
    return true;
}

/// Bernstein basis at the midpoint, exact binary fractions.
[[nodiscard]] double DegenerateMidWeight(const int degree, const std::size_t i)
{
    constexpr std::array<double, 3> quadratic{0.25, 0.5, 0.25};
    constexpr std::array<double, 5> quartic{0.0625, 0.25, 0.375, 0.25, 0.0625};
    return degree == 2 ? quadratic[i] : quartic[i];
}

/// Enclose the actual tensor Bezier midpoint relative to the first pole.
/// This avoids amplification of rounding by far translations.
[[nodiscard]] Bounds DegenerateMidpoint(const BSplineSurface& s)
{
    const Point3& origin = s.Poles.front();
    Bounds delta{Interval{0.0}, Interval{0.0}, Interval{0.0}};
    const std::size_t nv = PoleCountV(s);
    for (std::size_t i = 0; i < PoleCountU(s); ++i) {
        for (std::size_t j = 0; j < nv; ++j) {
            const double wu = DegenerateMidWeight(s.DegreeU, i);
            const double wv = DegenerateMidWeight(s.DegreeV, j);
            const Interval w{wu * wv};
            const auto d = SeamOffset(s.Poles[i * nv + j], origin);
            for (std::size_t k = 0; k < delta.size(); ++k) {
                delta[k] = delta[k] + w * d[k];
            }
        }
    }
    const auto base = Exactly(ToVec(origin));
    return {base[0] + delta[0], base[1] + delta[1], base[2] + delta[2]};
}

/// Publish the unique support point only with certified interior cover
/// parameters and bounds on both original surface witnesses.
[[nodiscard]] std::optional<IntersectionPoint>
DegenerateWitness(const BSplineSurface& s, const BSplineSurface& plane, const Vec3& normal,
                  const double tolerance, const Context& ctx)
{
    const Bounds box = DegenerateMidpoint(s);
    if (!SeamFootInside(plane, box)) {
        return std::nullopt;
    }
    const Point3 point = Middle(box);
    const Point2 foot = SeamFoot(point, plane, normal);
    const auto gap = ProvedPoleGap(plane, point, foot, tolerance);
    const double radius = DistanceBetween(MinusOf(box, Exactly(ToVec(point)))).GetUpper();
    const double error = gap ? std::max(*gap, radius) : Infinity;
    if (!(error <= ctx.GetResolution())) {
        return std::nullopt;
    }
    return IntersectionPoint{point, Point2{0.5, 0.5}, foot, error};
}

/// Full-domain affine-cover certificate for an isolated rank-one
/// degenerate contact. Other orders, mixed terms, offsets and trims
/// remain with the existing search and its fail-closed semantics.
[[nodiscard]] std::optional<IntersectionPoint>
RankOneDegenerateTouch(const BSplineSurface& s, const Box2& requested, const BSplineSurface& plane,
                       const Box2& planeRequested, const double tolerance, const Context& ctx)
{
    if (!(tolerance > 0.0) || !DegenerateLayout(s, requested) ||
        !SeamPlaneLayout(plane, planeRequested) || !ExactSupportDomain(s, plane) ||
        !ExactAffineCover(plane)) {
        return std::nullopt;
    }
    const auto n = PoleCoverNormal(plane, ctx);
    if (!n || !DegenerateSigns(s, plane)) {
        return std::nullopt;
    }
    return DegenerateWitness(s, plane, *n, tolerance, ctx);
}
