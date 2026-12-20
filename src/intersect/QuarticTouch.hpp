// SPDX-FileCopyrightText: 2026 Onur Tuncer and Stereon contributors
// SPDX-License-Identifier: MPL-2.0
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

// Included after ReducedTouch.hpp. At a rank-zero quartic minimum there
// is no invertible transverse Hessian block. Instead use two real blow-up
// charts (x,y)=(r,rt),(rt,r), |r|,|t|<=1, covering the unit square.
// With every term below total degree four exactly zero, divide by r^4
// symbolically. Strict positivity of both quotients proves that the
// original height vanishes only at the centre, including its full
// higher-order polynomial remainder. No division by an interval
// containing zero and no positive-definite Hessian test is needed.

// Shared exact reconstruction for the bounded higher-order certificates.
// N is the stored coefficient dimension; p and q are the original degrees.
// Callers retain their own layout and exponent-domain checks.
template <std::size_t N>
using ExactSquarePower = std::array<std::array<ReducedScalar, N>, N>;

using QuarticHeight = ExactSquarePower<5>;

/// One Bezier piece in global centered coordinates, scaled by 2^(p+q).
template <std::size_t N>
[[nodiscard]] ExactSquarePower<N> ExactPowerPatch(const ReducedNet& net, const std::size_t p,
                                                  const std::size_t q, const std::size_t a,
                                                  const std::size_t b)
{
    ExactSquarePower<N> h{};
    for (std::size_t i = 0; i <= p; ++i) {
        const auto u = ReducedPowerBasis(p, i, a, net.Nu > p + 1);
        for (std::size_t j = 0; j <= q; ++j) {
            const auto v = ReducedPowerBasis(q, j, b, net.Nv > q + 1);
            const auto& pole = net.Values[(p * a + i) * net.Nv + q * b + j];
            for (std::size_t k = 0; k < h.size(); ++k) {
                for (std::size_t l = 0; l < h[k].size(); ++l) {
                    h[k][l] = Sum(h[k][l], Scaled(pole, u[k] * v[l]));
                }
            }
        }
    }
    return h;
}

/// Exact coefficient equality across every piece of the original spline.
template <std::size_t N>
[[nodiscard]] bool ExactPowerEqual(const ExactSquarePower<N>& a, const ExactSquarePower<N>& b)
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

/// All refined pieces must reconstruct the same global polynomial.
template <std::size_t N>
[[nodiscard]] std::optional<ExactSquarePower<N>>
ExactGlobalPower(const ReducedNet& net, const std::size_t p, const std::size_t q)
{
    auto h = ExactPowerPatch<N>(net, p, q, 0, 0);
    for (std::size_t i = 0; i < (net.Nu - 1) / p; ++i) {
        for (std::size_t j = 0; j < (net.Nv - 1) / q; ++j) {
            if (!ExactPowerEqual(h, ExactPowerPatch<N>(net, p, q, i, j))) {
                return std::nullopt;
            }
        }
    }
    return h;
}

/// ReducedCoefficients places v first for degree-(4,4). Use that order
/// consistently for refinement; the two blow-up charts are symmetric.
[[nodiscard]] std::optional<QuarticHeight> QuarticGlobalHeight(const BSplineSurface& s,
                                                               const BSplineSurface& plane)
{
    ReducedNet net = ReducedCoefficients(s, plane);
    ReducedRaise(net, s.KnotsV, 4, true);
    ReducedRaise(net, s.KnotsU, 4, false);
    return ExactGlobalPower<5>(net, 4, 4);
}

/// Exact absence of terms of orders zero through three. In particular
/// the full first and second derivatives at the centre vanish.
[[nodiscard]] bool QuarticVanishing(const QuarticHeight& h)
{
    for (std::size_t i = 0; i < h.size(); ++i) {
        for (std::size_t j = 0; i + j < 4; ++j) {
            if (!h[i][j].IsZero()) {
                return false;
            }
        }
    }
    return true;
}

/// Quotient h(r,rt)/r^4 or h(rt,r)/r^4, formed without division.
/// A term x^i y^j becomes r^(i+j-4) t^j or t^i respectively.
/// Both exponents lie in [0,4] and each pair is unique in each chart.
[[nodiscard]] QuarticHeight QuarticBlowUp(const QuarticHeight& h, const bool swap,
                                          const double orientation)
{
    QuarticHeight q{};
    for (std::size_t i = 0; i < h.size(); ++i) {
        for (std::size_t j = 4 - i; j < h[i].size(); ++j) {
            q[i + j - 4][swap ? i : j] = Scaled(h[i][j], orientation);
        }
    }
    return q;
}

/// Exact tensor power-to-Bernstein transformation; the common factor
/// 12^2 is positive and has no influence on the signs.
[[nodiscard]] QuarticHeight QuarticBernstein(const QuarticHeight& q)
{
    QuarticHeight rows{};
    QuarticHeight bern{};
    for (std::size_t i = 0; i < q.size(); ++i) {
        rows[i] = ReducedBernstein(q[i]);
    }
    for (std::size_t j = 0; j < q.size(); ++j) {
        ReducedPoly column{};
        for (std::size_t i = 0; i < q.size(); ++i) {
            column[i] = rows[i][j];
        }
        const auto transformed = ReducedBernstein(column);
        for (std::size_t i = 0; i < q.size(); ++i) {
            bern[i][j] = transformed[i];
        }
    }
    return bern;
}

/// Tensor Bernstein subdivision with exact midpoint arithmetic.
[[nodiscard]] std::array<QuarticHeight, 2> QuarticSplit(const QuarticHeight& p, const bool alongU)
{
    std::array<QuarticHeight, 2> result{};
    for (std::size_t j = 0; j < p.size(); ++j) {
        ReducedPoly line{};
        for (std::size_t i = 0; i < p.size(); ++i) {
            line[i] = alongU ? p[i][j] : p[j][i];
        }
        const auto halves = ReducedSplit(line);
        for (std::size_t k = 0; k < result.size(); ++k) {
            for (std::size_t i = 0; i < p.size(); ++i) {
                (alongU ? result[k][i][j] : result[k][j][i]) = halves[k][i];
            }
        }
    }
    return result;
}

/// An interval lower bound over the entire tensor Bernstein hull.
[[nodiscard]] bool QuarticPositiveHull(const QuarticHeight& p)
{
    for (const auto& row : p) {
        for (const auto& c : row) {
            if (!(ReducedEnclose(c).GetLower() > 0.0)) {
                return false;
            }
        }
    }
    return true;
}

/// Every corner is an actual value. Zero or negative corners cannot
/// belong to a strictly positive quotient.
[[nodiscard]] bool QuarticPositiveCorners(const QuarticHeight& p)
{
    return p[0][0].GetSign() == Sign::Positive && p[0][4].GetSign() == Sign::Positive &&
           p[4][0].GetSign() == Sign::Positive && p[4][4].GetSign() == Sign::Positive;
}

/// Bounded complete cover by strictly positive interval Bernstein hulls.
/// A failed cell declines the certificate; no partial topology is returned.
[[nodiscard]] bool QuarticPositive(const QuarticHeight& p, const int depth)
{
    if (QuarticPositiveHull(p)) {
        return true;
    }
    if (depth == 0 || !QuarticPositiveCorners(p)) {
        return false;
    }
    const auto halves = QuarticSplit(p, depth % 2 == 0);
    return QuarticPositive(halves[0], depth - 1) && QuarticPositive(halves[1], depth - 1);
}

/// Prove the entire polynomial has a strict isolated quartic extremum.
[[nodiscard]] bool QuarticIsolated(const QuarticHeight& h)
{
    if (!QuarticVanishing(h) || h[4][0].IsZero()) {
        return false;
    }
    const double orientation = h[4][0].GetSign() == Sign::Positive ? 1.0 : -1.0;
    constexpr int Depth = 10;
    for (const bool swap : {false, true}) {
        if (!QuarticPositive(QuarticBernstein(QuarticBlowUp(h, swap, orientation)), Depth)) {
            return false;
        }
    }
    return true;
}

/// Full polynomial unit charts, allowing exact midpoint refinement.
[[nodiscard]] bool QuarticLayout(const BSplineSurface& s, const Box2& requested)
{
    return s.DegreeU == 4 && s.DegreeV == 4 && s.Weights.empty() &&
           SearchedDomain(s, requested) == Domain(s) && ReducedKnots(s.KnotsU, 4) &&
           ReducedKnots(s.KnotsV, 4);
}

/// Publish the isolated point only after the full polynomial and both
/// original geometric witnesses are certified. All other cases decline.
[[nodiscard]] std::optional<IntersectionPoint>
RankZeroContact(const BSplineSurface& s, const Box2& requested, const BSplineSurface& plane,
                const Box2& planeRequested, const double tolerance, const Context& ctx)
{
    if (!(tolerance > 0.0) || !QuarticLayout(s, requested)) {
        return std::nullopt;
    }
    const auto cover = ReducedCover(plane, planeRequested);
    if (!cover || !ReducedExactDomain(s, plane) || !ReducedCoverPoles(plane, *cover)) {
        return std::nullopt;
    }
    const auto n = PoleCoverNormal(*cover, ctx);
    const auto h = n ? QuarticGlobalHeight(s, *cover) : std::nullopt;
    if (!h || !QuarticIsolated(*h)) {
        return std::nullopt;
    }
    return ReducedWitness(s, *cover, *n, Interval{0.5}, tolerance, ctx);
}

/// Keep the established rank-one solver before the rank-zero certificate.
[[nodiscard]] std::optional<IntersectionPoint>
HigherOrderContact(const BSplineSurface& s, const Box2& requested, const BSplineSurface& plane,
                   const Box2& planeRequested, const double tolerance, const Context& ctx)
{
    if (auto p = RankOneContact(s, requested, plane, planeRequested, tolerance, ctx)) {
        return p;
    }
    return RankZeroContact(s, requested, plane, planeRequested, tolerance, ctx);
}
