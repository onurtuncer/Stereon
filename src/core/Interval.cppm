// SPDX-FileCopyrightText: 2026 Onur Tuncer and Stereon contributors
// SPDX-License-Identifier: MPL-2.0
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

module;

#include <Stereon/Core/Contracts.hpp>

#include <algorithm>
#include <bit>
#include <cmath>
#include <cstdint>
#include <format>
#include <limits>

export module Stereon.Core:Interval;

import :Scalar;

/// Closed intervals of doubles with outward rounding: the enclosure
/// arithmetic behind the predicate filters of ADR-0002. Every operation
/// returns an interval containing every real result of the operation on real
/// numbers taken from its operands.
///
/// Rounding steps each bound one representable value outward, on the bit
/// representation, instead of changing the processor rounding mode. The
/// arithmetic is therefore constexpr, has no global state and gives the same
/// bits on every platform (ADR-0007). The price is that an exact result is
/// also widened by one step, except the results known to be exact because
/// an operand or the result is zero (Detail::AddDown).
///
/// Interval is double only. It bounds and decides, which stays discrete
/// (ADR-0021).

namespace Stereon::Detail {

inline constexpr double Infinity = std::numeric_limits<double>::infinity();

/// The next representable double above x. +inf and NaN come back unchanged;
/// both zeros step to the smallest positive subnormal.
[[nodiscard]] constexpr double NextUp(const double x) noexcept
{
    if (x != x || x == Infinity) {
        return x;
    }
    if (x == 0.0) {
        return std::numeric_limits<double>::denorm_min();
    }
    const auto bits = std::bit_cast<std::uint64_t>(x);
    // One up for a positive x, one down for a negative one, without a branch
    // on the sign, which in interval arithmetic is hard to predict.
    return std::bit_cast<double>(bits + 1 - 2 * (bits >> 63U));
}

[[nodiscard]] constexpr double NextDown(const double x) noexcept
{
    return -NextUp(-x);
}

/// Rounded sums, differences and products for the bounds of an interval:
/// the floating-point result moved one unit in the last place outward,
/// except where the result is known to be exact: x + 0, x - 0, 0 - x and
/// 0 * x round nothing, and a sum or difference that comes out as zero is
/// zero (two doubles that do not cancel exactly differ by at least the
/// least subnormal, so their sum cannot round to zero). Those results are
/// returned as they are. That keeps an exact zero exact: widening it would
/// give a bound of the least subnormal magnitude, and arithmetic on
/// subnormal operands is many times slower than on normal ones on common
/// hardware, which every later operation on that component would then pay
/// (issue #155: the zero components of a frame aligned with the axes).
[[nodiscard]] constexpr double AddDown(const double x, const double y) noexcept
{
    if (x == 0.0 || y == 0.0) {
        return x == 0.0 ? y : x;
    }
    const double sum = x + y;
    return sum == 0.0 ? 0.0 : NextDown(sum);
}

/// x + y for an upper bound: as AddDown, stepped up.
[[nodiscard]] constexpr double AddUp(const double x, const double y) noexcept
{
    if (x == 0.0 || y == 0.0) {
        return x == 0.0 ? y : x;
    }
    const double sum = x + y;
    return sum == 0.0 ? 0.0 : NextUp(sum);
}

/// x - y for a lower bound: exact with a zero operand or a zero result,
/// otherwise stepped down.
[[nodiscard]] constexpr double SubtractDown(const double x, const double y) noexcept
{
    if (x == 0.0 || y == 0.0) {
        return y == 0.0 ? x : -y;
    }
    const double difference = x - y;
    return difference == 0.0 ? 0.0 : NextDown(difference);
}

/// x - y for an upper bound: as SubtractDown, stepped up.
[[nodiscard]] constexpr double SubtractUp(const double x, const double y) noexcept
{
    if (x == 0.0 || y == 0.0) {
        return y == 0.0 ? x : -y;
    }
    const double difference = x - y;
    return difference == 0.0 ? 0.0 : NextUp(difference);
}

/// 0 * inf = 0, the interval-arithmetic convention: a zero factor is an
/// exact zero however large the other factor.
[[nodiscard]] constexpr double MultiplyDown(const double x, const double y) noexcept
{
    return (x == 0.0 || y == 0.0) ? 0.0 : NextDown(x * y);
}

/// The lesser of two numbers. By value and in this form it is one machine
/// instruction and no branch, unlike std::min over a list.
[[nodiscard]] constexpr double Lesser(const double x, const double y) noexcept
{
    return x < y ? x : y;
}

/// The greater of two numbers; see Lesser.
[[nodiscard]] constexpr double Greater(const double x, const double y) noexcept
{
    return x > y ? x : y;
}

/// x * y for an upper bound: as MultiplyDown, stepped up.
[[nodiscard]] constexpr double MultiplyUp(const double x, const double y) noexcept
{
    return (x == 0.0 || y == 0.0) ? 0.0 : NextUp(x * y);
}

} // namespace Stereon::Detail

export namespace Stereon {

class Interval {
public:
    /// The empty interval, the identity of Hull.
    constexpr Interval() = default;

    /// The closed interval [lower, upper]. Bounds may be infinite; NaN is not
    /// a bound.
    constexpr Interval(const double lower, const double upper) STEREON_HOT_PRE(lower <= upper)
        : m_Lower(lower)
        , m_Upper(upper)
    {}

    /// The degenerate interval [x, x].
    explicit constexpr Interval(const double x)
        : m_Lower(x)
        , m_Upper(x)
    {}

    [[nodiscard]] static constexpr Interval Empty() { return {}; }
    [[nodiscard]] static constexpr Interval Everything()
    {
        return {-Detail::Infinity, Detail::Infinity};
    }

    [[nodiscard]] constexpr double GetLower() const noexcept { return m_Lower; }
    [[nodiscard]] constexpr double GetUpper() const noexcept { return m_Upper; }
    [[nodiscard]] constexpr bool IsEmpty() const noexcept { return m_Lower > m_Upper; }
    /// True when neither bound is infinite; the empty interval is bounded.
    [[nodiscard]] constexpr bool IsBounded() const noexcept
    {
        return -Detail::Infinity < m_Lower && m_Upper < Detail::Infinity;
    }

    constexpr bool operator==(const Interval&) const = default;

    friend constexpr Interval operator+(const Interval& a, const Interval& b)
    {
        if (a.IsEmpty() || b.IsEmpty()) {
            return {};
        }
        return {Detail::AddDown(a.m_Lower, b.m_Lower), Detail::AddUp(a.m_Upper, b.m_Upper)};
    }

    friend constexpr Interval operator-(const Interval& a, const Interval& b)
    {
        if (a.IsEmpty() || b.IsEmpty()) {
            return {};
        }
        return {Detail::SubtractDown(a.m_Lower, b.m_Upper),
                Detail::SubtractUp(a.m_Upper, b.m_Lower)};
    }

    /// Exact: negation never rounds.
    friend constexpr Interval operator-(const Interval& a)
    {
        if (a.IsEmpty()) {
            return {};
        }
        return {-a.m_Upper, -a.m_Lower};
    }

    friend constexpr Interval operator*(const Interval& a, const Interval& b)
    {
        if (a.IsEmpty() || b.IsEmpty()) {
            return {};
        }
        // With no zero bound no end product is exact, and the extremes of
        // the four are stepped outward: the usual case, kept short.
        if (a.m_Lower != 0.0 && a.m_Upper != 0.0 && b.m_Lower != 0.0 && b.m_Upper != 0.0) {
            const double ll = a.m_Lower * b.m_Lower;
            const double lu = a.m_Lower * b.m_Upper;
            const double ul = a.m_Upper * b.m_Lower;
            const double uu = a.m_Upper * b.m_Upper;
            return {
                Detail::NextDown(Detail::Lesser(Detail::Lesser(ll, lu), Detail::Lesser(ul, uu))),
                Detail::NextUp(Detail::Greater(Detail::Greater(ll, lu), Detail::Greater(ul, uu)))};
        }
        // Otherwise each end product is rounded outward by itself, so that
        // one with a zero factor, which is exact, is not widened.
        return {std::min({Detail::MultiplyDown(a.m_Lower, b.m_Lower),
                          Detail::MultiplyDown(a.m_Lower, b.m_Upper),
                          Detail::MultiplyDown(a.m_Upper, b.m_Lower),
                          Detail::MultiplyDown(a.m_Upper, b.m_Upper)}),
                std::max({Detail::MultiplyUp(a.m_Lower, b.m_Lower),
                          Detail::MultiplyUp(a.m_Lower, b.m_Upper),
                          Detail::MultiplyUp(a.m_Upper, b.m_Lower),
                          Detail::MultiplyUp(a.m_Upper, b.m_Upper)})};
    }

    /// x * w for a factor w proved non-negative, as a convex combination's
    /// weights are. The signs of x's bounds then tell which of w's bounds
    /// each end product takes, so two products give the bounds that x * w
    /// takes from four.
    [[nodiscard]] friend constexpr Interval Weighted(const Interval& x, const Interval& w)
        STEREON_HOT_PRE(w.IsEmpty() || w.m_Lower >= 0.0)
    {
        if (x.IsEmpty() || w.IsEmpty()) {
            return {};
        }
        return {Detail::MultiplyDown(x.m_Lower, x.m_Lower < 0.0 ? w.m_Upper : w.m_Lower),
                Detail::MultiplyUp(x.m_Upper, x.m_Upper < 0.0 ? w.m_Lower : w.m_Upper)};
    }

    /// Division by an interval containing zero has no finite enclosure, so it
    /// is a precondition, not a result.
    friend constexpr Interval operator/(const Interval& a, const Interval& b)
        STEREON_HOT_PRE(b.m_Lower > 0.0 || b.m_Upper < 0.0)
    {
        if (a.IsEmpty() || b.IsEmpty()) {
            return {};
        }
        // 1 / [l, u] = [1 / u, 1 / l] when 0 is outside; 1 / inf is 0.
        const Interval reciprocal{Detail::NextDown(1.0 / b.m_Upper),
                                  Detail::NextUp(1.0 / b.m_Lower)};
        return a * reciprocal;
    }

private:
    double m_Lower = Detail::Infinity;
    double m_Upper = -Detail::Infinity;
};

[[nodiscard]] constexpr bool Contains(const Interval& i, const double x) noexcept
{
    return i.GetLower() <= x && x <= i.GetUpper();
}

/// Every interval contains the empty one.
[[nodiscard]] constexpr bool Contains(const Interval& outer, const Interval& inner) noexcept
{
    return outer.GetLower() <= inner.GetLower() && inner.GetUpper() <= outer.GetUpper();
}

/// x brought into `range` by whole periods and clamped: of x's images a
/// period apart, the one nearest the range, so that a value a rounding error
/// past one end stays at that end instead of wrapping round to the other. A
/// period of zero means not periodic, and x is clamped as it is.
[[nodiscard]] inline double NearestInRange(const double x, const Interval& range,
                                           const double period) noexcept
{
    double nearest = x;
    if (period > 0.0) {
        const auto gap = [&](const double image) {
            return std::max({range.GetLower() - image, image - range.GetUpper(), 0.0});
        };
        // The image in [lower, lower + period) and the one before it; when
        // x is one of them it is used as it is, without a rounding round trip.
        const double k = std::floor((x - range.GetLower()) / period);
        const double above = x - k * period;
        const double below = x - (k + 1.0) * period;
        nearest = gap(below) < gap(above) ? below : above;
    }
    return std::clamp(nearest, range.GetLower(), range.GetUpper());
}

/// Closed intervals that share only an endpoint intersect; the empty interval
/// intersects nothing. (The emptiness checks are needed: the empty interval's
/// bounds, +inf and -inf, pass the comparisons against unbounded intervals.)
[[nodiscard]] constexpr bool Intersects(const Interval& a, const Interval& b) noexcept
{
    return !a.IsEmpty() && !b.IsEmpty() && a.GetLower() <= b.GetUpper() &&
           b.GetLower() <= a.GetUpper();
}

/// The smallest interval containing both.
[[nodiscard]] constexpr Interval Hull(const Interval& a, const Interval& b)
{
    if (a.IsEmpty()) {
        return b;
    }
    if (b.IsEmpty()) {
        return a;
    }
    return {std::min(a.GetLower(), b.GetLower()), std::max(a.GetUpper(), b.GetUpper())};
}

[[nodiscard]] constexpr Interval Hull(const Interval& i, const double x)
{
    return Hull(i, Interval{x});
}

/// Empty when the intervals do not intersect.
[[nodiscard]] constexpr Interval Intersection(const Interval& a, const Interval& b)
{
    const double lower = std::max(a.GetLower(), b.GetLower());
    const double upper = std::min(a.GetUpper(), b.GetUpper());
    if (lower > upper) {
        return {};
    }
    return {lower, upper};
}

[[nodiscard]] constexpr double Width(const Interval& i) STEREON_HOT_PRE(!i.IsEmpty())
{
    return i.GetUpper() - i.GetLower();
}

[[nodiscard]] constexpr double Midpoint(const Interval& i)
    STEREON_HOT_PRE(!i.IsEmpty() && i.IsBounded())
{
    // Never overflows, unlike (lower + upper) / 2.
    return 0.5 * i.GetLower() + 0.5 * i.GetUpper();
}

/// Each bound moved outward by margin; a negative margin shrinks the interval
/// and may empty it. The empty interval stays empty.
[[nodiscard]] constexpr Interval Inflated(const Interval& i, const double margin)
{
    if (i.IsEmpty()) {
        return {};
    }
    const double lower = i.GetLower() - margin;
    const double upper = i.GetUpper() + margin;
    if (lower > upper) {
        return {};
    }
    return {lower, upper};
}

/// The square of the interval as a set, which is tighter than i * i when the
/// interval contains zero: [-1, 2] squared is [0, 4], not [-2, 4].
[[nodiscard]] constexpr Interval Squared(const Interval& i)
{
    if (i.IsEmpty()) {
        return {};
    }
    const double upper = std::max(Detail::MultiplyUp(i.GetLower(), i.GetLower()),
                                  Detail::MultiplyUp(i.GetUpper(), i.GetUpper()));
    if (Contains(i, 0.0)) {
        return {0.0, upper};
    }
    return {std::min(Detail::MultiplyDown(i.GetLower(), i.GetLower()),
                     Detail::MultiplyDown(i.GetUpper(), i.GetUpper())),
            upper};
}

[[nodiscard]] constexpr Interval Sqrt(const Interval& i)
    STEREON_HOT_PRE(i.IsEmpty() || i.GetLower() >= 0.0)
{
    if (i.IsEmpty()) {
        return {};
    }
    // The root of zero is exact, and is kept so (Detail::AddDown).
    return {std::max(0.0, Detail::NextDown(std::sqrt(i.GetLower()))),
            i.GetUpper() == 0.0 ? 0.0 : Detail::NextUp(std::sqrt(i.GetUpper()))};
}

} // namespace Stereon

// std::format support: "[lower, upper]", or "[]" when empty.

template <>
struct std::formatter<Stereon::Interval> {
    template <typename ParseContext>
    constexpr auto parse(ParseContext& ctx)
    {
        return Stereon::Detail::EmptySpecParser::Parse(ctx);
    }
    template <typename FormatContext>
    auto format(const Stereon::Interval& i, FormatContext& ctx) const
    {
        if (i.IsEmpty()) {
            return std::format_to(ctx.out(), "[]");
        }
        return std::format_to(ctx.out(), "[{}, {}]", i.GetLower(), i.GetUpper());
    }
};
