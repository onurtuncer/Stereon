// SPDX-FileCopyrightText: 2026 Onur Tuncer and Stereon contributors
// SPDX-License-Identifier: MPL-2.0
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

// Boxes of parameters across Bezier patches, for the trace of a tangency
// along a curve (TangentBranch.hpp). Included once, in GenericSSI.cpp, after
// SeamNode.hpp, whose helpers it uses, and before TangentBranch.hpp; it is a
// part of that unit kept in its own file.
//
// A step of a trace is proved on a box of S's parameters and one of C's
// (TangentBranch.hpp, facts 1 to 5). Here either box may reach across knot
// lines of its surface: it is tiled by pieces, the Bezier patches of the
// searched atlas clipped to it, and what the proof encloses over a box is
// the hull of what it encloses over each piece (over each pair of pieces,
// one of S and one of C, for the height's Hessian). That is sound where the
// surface is C^1 across every knot line inside the box:
//
// - Each piece is a polynomial or positive-weight rational patch, smooth on
//   its closed box, and the surface is continuous on the whole box (an
//   inner knot is repeated at most the degree's times, ValidNet).
// - Where the surface is C^1 in its parameters across a knot line, a
//   function of its point and first partials is continuous across it and
//   C^1 on each side. Along any segment of the box, which crosses the
//   axis-parallel knot lines finitely often, it is then absolutely
//   continuous, and its change is the integral of its derivative, which
//   lies in the hull of the pieces' enclosures. The mean value inclusion
//   f(y) - f(x) in J (y - x), Taylor's formula with the integral remainder
//   and Krawczyk's operator, which rest on it, hold with J that hull.
// - The height h(s) = n . S(s) - g(e . S(s)) of S over C's graph g is then
//   C^1 with a Lipschitz gradient: S is C^1 on its box, and g is C^1 because
//   C is (the inverse function theorem on C's projection). Its Hessian,
//   defined off the knot lines and their images, lies in the hull, over the
//   pairs of pieces, of the enclosure of the proof inside a cell
//   (HeightHessianOf), each pair's from its own jets.
//
// The surface is C^1 across a knot line inside its domain when the knot is
// repeated fewer times than the degree (it is then C^(p - m)), or, repeated
// exactly the degree's times, when the derivative's two one-sided poles
// there are proved equal on the doubles, in homogeneous coordinates
// (CreasesOf). Where it is C^1 only within a rounding, as at a rational
// circle's double knot or the seam of a closed chart, the line is a joint,
// and the proof is of C^1 surrogates with an explicit budget ("Allowances
// at joints"); a box may reach across a closed chart's seam ("Across
// seams"). Anywhere else, a real crease, a box across the line is refused.

namespace Stereon::Detail {
namespace {

// --- Where a surface is proved C^1 -------------------------------------------

/// The product a * b, when it is a double exactly (fma's error term zero).
[[nodiscard]] std::optional<double> ExactProduct(const double a, const double b)
{
    const double p = a * b;
    if (!std::isfinite(p) || std::fma(a, b, -p) != 0.0) {
        return std::nullopt;
    }
    return p;
}

/// The difference a - b, when it is a double exactly (TwoSum's error zero).
[[nodiscard]] std::optional<double> ExactMinus(const double a, const double b)
{
    const double s = a - b;
    const double bb = s - a;
    if (!std::isfinite(s) || (a - (s - bb)) + (-b - bb) != 0.0) {
        return std::nullopt;
    }
    return s;
}

/// A pole's homogeneous coordinates (w x, w y, w z, w), each exact, or
/// nothing.
[[nodiscard]] std::optional<std::array<double, 4>> ExactHomogeneous(const BSplineSurface& s,
                                                                    const std::size_t i)
{
    const double w = s.Weights.empty() ? 1.0 : s.Weights[i];
    const Point3& p = s.Poles[i];
    const std::optional<double> x = ExactProduct(w, p.X);
    const std::optional<double> y = ExactProduct(w, p.Y);
    const std::optional<double> z = ExactProduct(w, p.Z);
    if (!x || !y || !z) {
        return std::nullopt;
    }
    return std::array{*x, *y, *z, w};
}

/// Where poles and knots sit along one direction of a surface.
struct Along {
    const BSplineSurface& S;
    bool AlongU;
    std::size_t Count;
    std::size_t Other;
};

/// The index of the pole i along the direction in row k across it.
[[nodiscard]] std::size_t PoleAlong(const Along& d, const std::size_t i, const std::size_t k)
{
    return d.AlongU ? i * d.Other + k : k * d.Count + i;
}

/// One row's side of the C^1 test: (P_j - P_(j-1)) times a width, each
/// step exact.
[[nodiscard]] std::optional<std::array<double, 4>>
ScaledStep(const Along& d, const std::size_t j, const std::size_t k, const double width)
{
    const std::optional<std::array<double, 4>> hi = ExactHomogeneous(d.S, PoleAlong(d, j, k));
    const std::optional<std::array<double, 4>> lo = ExactHomogeneous(d.S, PoleAlong(d, j - 1, k));
    if (!hi || !lo) {
        return std::nullopt;
    }
    std::array<double, 4> out{};
    for (std::size_t c = 0; c < 4; ++c) {
        const std::optional<double> step = ExactMinus((*hi)[c], (*lo)[c]);
        const std::optional<double> scaled = step ? ExactProduct(*step, width) : std::nullopt;
        if (!scaled) {
            return std::nullopt;
        }
        out[c] = *scaled;
    }
    return out;
}

/// A knot span's width, exact and positive, or nothing.
[[nodiscard]] std::optional<double> SpanWidth(const double upper, const double lower)
{
    const std::optional<double> w = ExactMinus(upper, lower);
    return w && *w > 0.0 ? w : std::nullopt;
}

/// Whether the surface is C^1 across the knot run knots[r] = ... =
/// knots[r + p - 1] of a direction of degree p, proved on the doubles. The
/// derivative along the direction is a B-spline of degree p - 1 whose
/// poles are Q_i = p (P_(i+1) - P_i) / (knots[i+p+1] - knots[i+1]); the run
/// is repeated beyond that degree in its knots, so its one-sided values at
/// the run are Q_(r-2) and Q_(r-1), and it is continuous there exactly when
/// these are equal: (P_(r-1) - P_(r-2)) dR = (P_r - P_(r-1)) dL, with dL =
/// knots[r+p-1] - knots[r-1] and dR = knots[r+p] - knots[r]. In homogeneous
/// coordinates, which suffices for the rational surface.
[[nodiscard]] bool SmoothAcrossRun(const Along& d, const std::vector<double>& knots,
                                   const std::size_t r, const std::size_t p)
{
    if (r < 2 || r + p >= knots.size() || r >= d.Count) {
        return false;
    }
    const std::optional<double> dl = SpanWidth(knots[r + p - 1], knots[r - 1]);
    const std::optional<double> dr = SpanWidth(knots[r + p], knots[r]);
    if (!dl || !dr) {
        return false;
    }
    for (std::size_t k = 0; k < d.Other; ++k) {
        const std::optional<std::array<double, 4>> left = ScaledStep(d, r - 1, k, *dr);
        const std::optional<std::array<double, 4>> right = ScaledStep(d, r, k, *dl);
        if (!left || !right || *left != *right) {
            return false;
        }
    }
    return true;
}

/// One past the last index of the run of knots equal to knots[r].
[[nodiscard]] std::size_t RunEnd(const std::vector<double>& knots, const std::size_t r)
{
    std::size_t end = r;
    while (end < knots.size() && knots[end] == knots[r]) {
        ++end;
    }
    return end;
}

/// Whether the surface is C^1 across a run of m knots from index r: by the
/// knots alone below the degree, by the poles at it.
[[nodiscard]] bool SmoothAt(const Along& d, const std::vector<double>& knots, const std::size_t r,
                            const std::size_t m, const std::size_t p)
{
    return m < p || (m == p && SmoothAcrossRun(d, knots, r, p));
}

/// Whether a value lies strictly inside an interval.
[[nodiscard]] bool StrictlyIn(const double x, const Interval& i)
{
    return i.GetLower() < x && x < i.GetUpper();
}

/// The knot values inside a direction's domain across which the surface is
/// not proved C^1: a knot repeated fewer times than the degree is C^1 by
/// the knots alone; one repeated the degree's times is when its one-sided
/// derivatives are proved equal (SmoothAcrossRun).
[[nodiscard]] std::vector<double> CreasesOf(const BSplineSurface& s, const bool alongU)
{
    const std::vector<double>& knots = alongU ? s.KnotsU : s.KnotsV;
    const auto p = static_cast<std::size_t>(alongU ? s.DegreeU : s.DegreeV);
    const Along d{s, alongU, alongU ? PoleCountU(s) : PoleCountV(s),
                  alongU ? PoleCountV(s) : PoleCountU(s)};
    std::vector<double> creases;
    if (knots.size() < d.Count + p + 1) {
        return creases;
    }
    const Interval domain{knots[p], knots[d.Count]};
    std::size_t r = p + 1;
    while (r < d.Count) {
        const std::size_t end = RunEnd(knots, r);
        if (StrictlyIn(knots[r], domain) && !SmoothAt(d, knots, r, end - r, p)) {
            creases.push_back(knots[r]);
        }
        r = end;
    }
    return creases;
}

// --- Allowances at joints ----------------------------------------------------
//
// A knot repeated the degree's times is C^1 when its one-sided derivatives
// are equal, and CreasesOf asks that of the homogeneous poles, on the
// doubles. A rational circle's double knot meets neither test: its
// homogeneous derivative jumps by a multiple of the homogeneous point, which
// the projection removes, and with its middle weights rounded the jump of
// the Cartesian partial is a few roundings, not zero. The same holds of the
// seam of a closed chart. Such a joint is allowed for:
//
// - The jump D(b) = S_a(k+, b) - S_a(k-, b) of the partial across the line
//   a = k is bounded, with its first two derivatives along it, from the two
//   Bezier patches that meet there. With the homogeneous S = A / w,
//       D = (dA w - A dw) / w^2 = N / w^2,
//   dA and dw the jump of A_a and w_a, polynomials in b whose Bernstein
//   coefficients are differences of the patches' poles; N's coefficients
//   follow by the product rule of Bernstein polynomials, and the bounds of
//   N, N', N'', w', w'' by the convex hull property and the derivative's
//   coefficients. Every step is enclosed, so the bounds hold for the exact
//   surface.
// - Over a box of parameters reaching across the line, the surrogate
//       S~ = S - D(b) (a - k)_+
//   is C^1: its partial across jumps by D - D = 0, and along it by
//   D'(b) (a - k)_+, continuous. Its second partials are S's, less
//   D'(b) [a > k] and D''(b) (a - k)_+. So the proof of a step holds of S~ and
//   C~ (TangentBranch.hpp, facts 1 to 5) with every jet widened by the
//   bounds (Allowed), and S and C differ from them by at most E = Jump
//   times the reach past the line.
// - The height h of S over C differs from h~'s by at most
//       eps = 2 (E_S + E_C) (1 + L),
//   L bounding |grad g| of C's graph (TangentBranch.hpp, AllowanceOf). The
//   step is proved of h~ with the pair tolerance less eps, and eps at most a
//   quarter of the tolerance: then every zero of h on a line b = const lies
//   where |h~| <= eps, h~ is convex there with its one extremum on S~'s
//   valley, and between the zero and the valley |h| <= max(eps, tau - eps)
//   + eps <= tau. Containment (fact 1) is proved with S's projection widened
//   by the two allowances, which holds of S and C and of S~ and C~.
//
// A joint is allowed only where its proved jump is at most 2^-40 of the
// size of the partial's two terms: a rounding. A real crease, larger, stays
// a crease, and no box reaches across it. Two allowed joints crossing inside
// one box are refused too: the surrogate above is built across one family of
// parallel lines.

/// A rounding's share of a partial, past which a jump is a crease.
constexpr double JointRounding = 0x1p-40;

/// |x|'s upper bound.
[[nodiscard]] double MagnitudeOf(const Interval& x)
{
    return std::max(std::abs(x.GetLower()), std::abs(x.GetUpper()));
}

/// The largest coordinate's magnitude.
[[nodiscard]] double MagnitudeOf(const Bounds& b)
{
    return std::max({MagnitudeOf(b[0]), MagnitudeOf(b[1]), MagnitudeOf(b[2])});
}

/// The difference of two homogeneous points, enclosed.
[[nodiscard]] HPoint MinusH(const HPoint& a, const HPoint& b)
{
    return {a.X - b.X, a.Y - b.Y, a.Z - b.Z, a.W - b.W};
}

/// A homogeneous point times an enclosed number.
[[nodiscard]] HPoint TimesH(const HPoint& a, const Interval& k)
{
    return {a.X * k, a.Y * k, a.Z * k, a.W * k};
}

/// The binomial coefficient C(n, k), exact for the degrees a net has.
[[nodiscard]] double Choose(const std::size_t n, const std::size_t k)
{
    double c = 1.0;
    for (std::size_t i = 1; i <= k; ++i) {
        c = c * static_cast<double>(n + 1 - i) / static_cast<double>(i);
    }
    return c;
}

/// The bounds of a jump and its first two derivatives along the line, and
/// the size of the partial's terms it is measured against.
struct JumpBounds {
    double Jump;
    double Slope;
    double Bend;
    double Size;
};

/// The one-sided partials across the line, as homogeneous Bernstein
/// coefficients along it, and the line's own poles.
struct OneSided {
    std::vector<HPoint> Jump;
    std::vector<HPoint> Line;
    double Size = 0.0;
};

/// The jump of the homogeneous partial across the line where `lower` ends
/// and `upper` begins along `acrossU`, coefficient by coefficient along it.
[[nodiscard]] std::optional<OneSided> JumpsBetween(const Patch& lower, const Patch& upper,
                                                   const bool acrossU)
{
    const Net& l = lower.Poles;
    const Net& r = upper.Poles;
    const std::size_t length = LineLength(l, acrossU);
    const std::size_t count = LineCount(l, acrossU);
    const Interval hl = WidthOf(StretchOf(lower, acrossU));
    const Interval hr = WidthOf(StretchOf(upper, acrossU));
    if (length < 2 || LineLength(r, acrossU) != length || LineCount(r, acrossU) != count ||
        !(hl.GetLower() > 0.0) || !(hr.GetLower() > 0.0)) {
        return std::nullopt;
    }
    const Interval degree{static_cast<double>(length - 1)};
    OneSided out;
    for (std::size_t j = 0; j < count; ++j) {
        const std::vector<HPoint> below = LineOf(l, acrossU, j);
        const std::vector<HPoint> above = LineOf(r, acrossU, j);
        const HPoint left = TimesH(MinusH(below[length - 1], below[length - 2]), degree / hl);
        const HPoint right = TimesH(MinusH(above[1], above[0]), degree / hr);
        out.Jump.push_back(MinusH(right, left));
        out.Line.push_back(below[length - 1]);
        const HPoint& a = below[length - 1];
        out.Size =
            std::max(out.Size, MagnitudeOf(Bounds{left.X, left.Y, left.Z}) * MagnitudeOf(a.W) +
                                   MagnitudeOf(Bounds{a.X, a.Y, a.Z}) * MagnitudeOf(left.W));
    }
    return out;
}

/// The largest magnitude, over coefficients, of the k-th forward difference
/// of a list of enclosed vectors.
[[nodiscard]] double DifferenceBound(const std::vector<Bounds>& c, const std::size_t k)
{
    double largest = 0.0;
    for (std::size_t i = 0; i + k < c.size(); ++i) {
        Bounds d = c[i + k];
        if (k == 1) {
            d = MinusOf(c[i + 1], c[i]);
        } else if (k == 2) {
            d = MinusOf(MinusOf(c[i + 2], c[i + 1]), MinusOf(c[i + 1], c[i]));
        }
        largest = std::max(largest, MagnitudeOf(d));
    }
    return largest;
}

/// An upper bound of a product or quotient of nonnegative doubles.
[[nodiscard]] double Up(const Interval& x)
{
    return x.GetUpper();
}

/// Bounds of D = N / w^2 and its first two derivatives along the line, from
/// the Bernstein coefficients of N (degree 2q) and w (degree q) over a
/// stretch of width h.
[[nodiscard]] std::optional<JumpBounds> BoundsOf(const OneSided& s, const Interval& h)
{
    const std::size_t q = s.Line.size() - 1;
    std::vector<Bounds> n(2 * q + 1, Bounds{Interval{0.0}, Interval{0.0}, Interval{0.0}});
    double wmin = Infinity;
    for (std::size_t j = 0; j <= q; ++j) {
        wmin = std::min(wmin, s.Line[j].W.GetLower());
        for (std::size_t k = 0; k <= q; ++k) {
            const HPoint& d = s.Jump[j];
            const HPoint& a = s.Line[k];
            const Interval f =
                Interval{Choose(q, j)} * Interval{Choose(q, k)} / Interval{Choose(2 * q, j + k)};
            n[j + k] = PlusOf(n[j + k], Times(MinusOf(Times(Bounds{d.X, d.Y, d.Z}, a.W),
                                                      Times(Bounds{a.X, a.Y, a.Z}, d.W)),
                                              f));
        }
    }
    if (!(wmin > 0.0) || !(h.GetLower() > 0.0)) {
        return std::nullopt;
    }
    std::vector<Bounds> w;
    for (const HPoint& a : s.Line) {
        w.push_back(Bounds{a.W, Interval{0.0}, Interval{0.0}});
    }
    const Interval m{wmin};
    const Interval nq{static_cast<double>(2 * q)};
    const Interval wq{static_cast<double>(q)};
    const Interval n0{DifferenceBound(n, 0)};
    const Interval n1 = nq / h * Interval{DifferenceBound(n, 1)};
    const Interval n2 = nq * (nq - Interval{1.0}) / (h * h) * Interval{DifferenceBound(n, 2)};
    const Interval w1 = wq / h * Interval{DifferenceBound(w, 1)};
    const Interval w2 = wq * (wq - Interval{1.0}) / (h * h) * Interval{DifferenceBound(w, 2)};
    const Interval m2 = m * m;
    const Interval m3 = m2 * m;
    const Interval m4 = m3 * m;
    const JumpBounds out{Up(n0 / m2), Up(n1 / m2 + Interval{2.0} * n0 * w1 / m3),
                         Up(n2 / m2 + Interval{4.0} * n1 * w1 / m3 +
                            n0 * (Interval{6.0} * w1 * w1 / m4 + Interval{2.0} * w2 / m3)),
                         s.Size / (wmin * wmin)};
    if (!std::isfinite(out.Jump) || !std::isfinite(out.Slope) || !std::isfinite(out.Bend)) {
        return std::nullopt;
    }
    return out;
}

/// The joint between two patches meeting along `acrossU` at `at`, when its
/// jump is proved within a rounding.
[[nodiscard]] std::optional<Joint> JointBetween(const Patch& lower, const Patch& upper,
                                                const bool acrossU, const double at)
{
    const std::optional<OneSided> s = JumpsBetween(lower, upper, acrossU);
    const std::optional<JumpBounds> b =
        s ? BoundsOf(*s, WidthOf(StretchOf(lower, !acrossU))) : std::nullopt;
    if (!b || !(b->Jump <= JointRounding * b->Size)) {
        return std::nullopt;
    }
    return Joint{acrossU, at, StretchOf(lower, !acrossU), b->Jump, b->Slope, b->Bend};
}

/// The joints between the atlas's patches ending at `end` and those
/// beginning at `begin` along `acrossU`, side by side; nothing unless every
/// such pair is within a rounding, or when there is no pair.
[[nodiscard]] std::optional<std::vector<Joint>> JointsAlong(const Atlas& atlas, const bool acrossU,
                                                            const double end, const double begin,
                                                            const double at)
{
    std::vector<Joint> joints;
    for (const Patch& lower : atlas.Patches) {
        if (StretchOf(lower, acrossU).GetUpper() != end) {
            continue;
        }
        const auto upper = std::ranges::find_if(atlas.Patches, [&](const Patch& p) {
            return StretchOf(p, acrossU).GetLower() == begin &&
                   StretchOf(p, !acrossU) == StretchOf(lower, !acrossU);
        });
        if (upper == atlas.Patches.end()) {
            return std::nullopt;
        }
        const std::optional<Joint> j = JointBetween(lower, *upper, acrossU, at);
        if (!j) {
            return std::nullopt;
        }
        joints.push_back(*j);
    }
    if (joints.empty()) {
        return std::nullopt;
    }
    return joints;
}

/// A direction's whole domain.
[[nodiscard]] const Interval& DomainAlong(const Atlas& atlas, const bool alongU)
{
    return alongU ? atlas.Domain.X : atlas.Domain.Y;
}

/// The creases along a direction within a rounding made joints.
void CreasesToJoints(Atlas& atlas, const bool acrossU)
{
    std::vector<double>& creases = acrossU ? atlas.CreasesU : atlas.CreasesV;
    std::vector<double> kept;
    for (const double k : creases) {
        std::optional<std::vector<Joint>> j = JointsAlong(atlas, acrossU, k, k, k);
        if (!j) {
            kept.push_back(k);
            continue;
        }
        atlas.Joints.insert(atlas.Joints.end(), j->begin(), j->end());
    }
    creases = std::move(kept);
}

/// The seam along a direction made joints, and the chart made to wrap,
/// where it closes, is searched whole, has an exact period and is C^1
/// across the seam within a rounding.
void SeamToJoints(Atlas& atlas, const bool acrossU)
{
    const Interval& whole = DomainAlong(atlas, acrossU);
    const Interval& searched = acrossU ? atlas.Searched.X : atlas.Searched.Y;
    const bool closed = acrossU ? atlas.ClosedU : atlas.ClosedV;
    if (!closed || searched != whole || !ExactMinus(whole.GetUpper(), whole.GetLower())) {
        return;
    }
    std::optional<std::vector<Joint>> seam =
        JointsAlong(atlas, acrossU, whole.GetUpper(), whole.GetLower(), whole.GetUpper());
    if (seam) {
        atlas.Joints.insert(atlas.Joints.end(), seam->begin(), seam->end());
        (acrossU ? atlas.WrapU : atlas.WrapV) = true;
    }
}

/// The atlas with its creases within a rounding made joints, and its seams
/// made joints where the chart closes, is searched whole and is C^1 across
/// the seam within a rounding; the period must be a double exactly.
void WithJoints(Atlas& atlas)
{
    for (const bool acrossU : {true, false}) {
        CreasesToJoints(atlas, acrossU);
        SeamToJoints(atlas, acrossU);
    }
}

// --- Across seams --------------------------------------------------------------
//
// Where the chart closes, is searched whole and is C^1 across its seam within
// an allowance (WithJoints), a box of the trace may reach past the domain's
// end by up to one period: its parameters are labels, and the pieces past
// the end are the patches at the other end, clipped and relabelled by a
// whole period, exactly (an affine change of parameter with slope 1, so the
// labelled surface is the same parametrisation shifted, and its seam a joint
// like any other). Points are wrapped into the domain to be evaluated; what
// a trace records is cut back into the domain (TangentBranch.hpp).

/// A direction's period where its chart wraps, else zero.
[[nodiscard]] double PeriodAlong(const Atlas& atlas, const bool alongU)
{
    const Interval& d = DomainAlong(atlas, alongU);
    return (alongU ? atlas.WrapU : atlas.WrapV) ? d.GetUpper() - d.GetLower() : 0.0;
}

/// The stretch a trace's box may take along a direction: the searched one,
/// or one period past either end where the chart wraps.
[[nodiscard]] Interval ReachAlong(const Atlas& atlas, const bool alongU)
{
    const double period = PeriodAlong(atlas, alongU);
    const Interval& searched = alongU ? atlas.Searched.X : atlas.Searched.Y;
    return period > 0.0 ? Interval{searched.GetLower() - period, searched.GetUpper() + period}
                        : searched;
}

/// The whole periods a label may lie from the domain: none unless the chart
/// wraps.
[[nodiscard]] std::vector<int> ShiftsAlong(const Atlas& atlas, const bool alongU)
{
    return PeriodAlong(atlas, alongU) > 0.0 ? std::vector<int>{-1, 0, 1} : std::vector<int>{0};
}

/// x moved by n periods, when that is a double exactly.
[[nodiscard]] std::optional<double> ShiftedBy(const double x, const int n, const double period)
{
    return n == 0 ? std::optional<double>{x} : ExactMinus(x, -static_cast<double>(n) * period);
}

/// An interval moved by n periods, exactly, or nothing.
[[nodiscard]] std::optional<Interval> ShiftedBy(const Interval& x, const int n, const double period)
{
    const std::optional<double> lo = ShiftedBy(x.GetLower(), n, period);
    const std::optional<double> hi = ShiftedBy(x.GetUpper(), n, period);
    if (!lo || !hi) {
        return std::nullopt;
    }
    return Interval{*lo, *hi};
}

/// A parameter wrapped into the domain where the chart wraps.
[[nodiscard]] double WrappedAlong(const Atlas& atlas, const bool alongU, const double x)
{
    const double period = PeriodAlong(atlas, alongU);
    if (!(period > 0.0) || !std::isfinite(x)) {
        return x;
    }
    const Interval& d = DomainAlong(atlas, alongU);
    const double n = std::floor((x - d.GetLower()) / period);
    return std::clamp(x - n * period, d.GetLower(), d.GetUpper());
}

/// A point of labels wrapped into the domain.
[[nodiscard]] Point2 Wrapped(const Atlas& atlas, const Point2& at)
{
    return {WrappedAlong(atlas, true, at.X), WrappedAlong(atlas, false, at.Y)};
}

/// How far from the seam a label still counts as on it, as a share of the
/// period.
constexpr double SeamSlack = 0x1p-36;

/// The periods to take a stretch of the valley around label x by into the
/// domain: the whole periods that put x in it, and on the seam, within
/// SeamSlack, those that put it at the domain's upper end, so that a valley
/// along the seam is cut back to one side of it all along.
[[nodiscard]] int HomeShift(const Atlas& atlas, const bool alongU, const double x)
{
    const double period = PeriodAlong(atlas, alongU);
    if (!(period > 0.0) || !std::isfinite(x)) {
        return 0;
    }
    const double lower = DomainAlong(atlas, alongU).GetLower();
    int n = static_cast<int>(std::floor((x - lower) / period));
    if (x - static_cast<double>(n) * period - lower <= SeamSlack * period) {
        --n;
    }
    return n;
}

/// The label x taken by n periods into the domain, clamped to it.
[[nodiscard]] double HomeOf(const Atlas& atlas, const bool alongU, const double x, const int n)
{
    const Interval& d = DomainAlong(atlas, alongU);
    return std::clamp(x - static_cast<double>(n) * PeriodAlong(atlas, alongU), d.GetLower(),
                      d.GetUpper());
}

/// A box of labels taken by (nu, nv) periods and cut to the searched domain;
/// nothing when nothing of it is left.
[[nodiscard]] std::optional<Box2> HomeBox(const Atlas& atlas, const Box2& box, const int nu,
                                          const int nv)
{
    const double pu = PeriodAlong(atlas, true);
    const double pv = PeriodAlong(atlas, false);
    const Interval u = Intersection(
        Interval{box.X.GetLower() - nu * pu, box.X.GetUpper() - nu * pu}, atlas.Searched.X);
    const Interval v = Intersection(
        Interval{box.Y.GetLower() - nv * pv, box.Y.GetUpper() - nv * pv}, atlas.Searched.Y);
    if (!HasAreaOverlap(Box2{u, v}, atlas.Searched)) {
        return std::nullopt;
    }
    return Box2{u, v};
}

/// The boxes of the searched domain a box of labels covers: one, or two or
/// four where it reaches across seams. Each is widened outward by a rounding
/// of the shift, so that together they cover the box.
[[nodiscard]] std::vector<Box2> DomainBoxes(const Atlas& atlas, const Box2& box)
{
    std::vector<Box2> out;
    for (const int nu : ShiftsAlong(atlas, true)) {
        for (const int nv : ShiftsAlong(atlas, false)) {
            const std::optional<Box2> b = HomeBox(atlas, box, nu, nv);
            if (b) {
                out.push_back(*b);
            }
        }
    }
    return out;
}

// --- Boxes tiled by pieces ---------------------------------------------------

/// A patch clipped to a box of its parameters; nothing when a cut cannot be
/// enclosed or nothing is left.
[[nodiscard]] std::optional<Patch> ClippedTo(const Patch& p, const Box2& box)
{
    Result<std::optional<Patch>> u = Clipped(p, true, box.X);
    if (!u || !*u) {
        return std::nullopt;
    }
    Result<std::optional<Patch>> uv = Clipped(std::move(**u), false, box.Y);
    return uv && *uv ? std::move(*uv) : std::nullopt;
}

/// An atlas with its patches' derivative nets, made when first asked for.
struct AtlasNets {
    const Atlas& Of;
    std::vector<std::optional<SecondNets>> Nets;
};

/// An atlas with no nets made yet.
[[nodiscard]] AtlasNets NetsFor(const Atlas& atlas)
{
    return {atlas, std::vector<std::optional<SecondNets>>(atlas.Patches.size())};
}

/// The atlas patch whose box holds a point, and its nets; nothing outside
/// the atlas.
struct PatchAtPoint {
    const Patch* P;
    const SecondNets* Nets;
};

/// The first atlas patch whose box holds the point, its nets made now.
[[nodiscard]] std::optional<PatchAtPoint> PatchAt(AtlasNets& a, const Point2& at)
{
    for (std::size_t i = 0; i < a.Of.Patches.size(); ++i) {
        const Patch& p = a.Of.Patches[i];
        if (Contains(p.Parameters, at)) {
            if (!a.Nets[i]) {
                a.Nets[i] = SecondNetsOf(p);
            }
            return PatchAtPoint{&p, &*a.Nets[i]};
        }
    }
    return std::nullopt;
}

/// A surface's jet at a point of its atlas, in doubles' enclosures.
[[nodiscard]] std::optional<Jet> JetAtPoint(AtlasNets& a, const Point2& at)
{
    const Point2 home = Wrapped(a.Of, at);
    const std::optional<PatchAtPoint> p = PatchAt(a, home);
    return p ? JetAt(*p->P, *p->Nets, Interval{home.X}, Interval{home.Y}) : std::nullopt;
}

/// One piece of a box: an atlas patch clipped to it and labelled in the
/// box's parameters, its nets and its jet over the piece, allowances
/// included.
struct BoxPiece {
    Patch P;
    SecondNets Nets;
    Jet Over;
};

/// A joint inside a box, at its label, with the largest bounds of the spans
/// along it the box meets.
struct BoxJoint {
    bool AcrossU;
    double At;
    double Jump;
    double Slope;
    double Bend;
};

/// A box of a surface's parameters tiled by pieces, the hull of their jets,
/// the joints inside it, and the most the surrogate moves a point over it
/// (E of "Allowances at joints").
struct TiledBox {
    Box2 Box;
    std::vector<BoxPiece> Each;
    Jet Over;
    std::vector<BoxJoint> Joints;
    double Allowance = 0.0;
};

/// [-x, x].
[[nodiscard]] Interval Spread(const double x)
{
    return Interval{-x, x};
}

/// The bounds b widened by [-x, x] in each coordinate.
[[nodiscard]] Bounds Widened(const Bounds& b, const double x)
{
    return {b[0] + Spread(x), b[1] + Spread(x), b[2] + Spread(x)};
}

/// The jet of the surrogate S~ = S - sum D_k (a - k)_+ over enclosed
/// parameters, from S's: each joint the parameters reach past widens the
/// point, the partial across, the one along, the mixed and the second along
/// by its bounds (TangentPieces.hpp, "Allowances at joints").
[[nodiscard]] Jet Allowed(Jet j, const std::vector<BoxJoint>& joints, const Interval& u,
                          const Interval& v)
{
    for (const BoxJoint& k : joints) {
        const Interval& across = k.AcrossU ? u : v;
        const double reach = (Interval{across.GetUpper()} - Interval{k.At}).GetUpper();
        if (!(reach > 0.0)) {
            continue;
        }
        const Interval r{reach};
        j.P = Widened(j.P, Up(Interval{k.Jump} * r));
        (k.AcrossU ? j.Pu : j.Pv) = Widened(k.AcrossU ? j.Pu : j.Pv, k.Jump);
        (k.AcrossU ? j.Pv : j.Pu) = Widened(k.AcrossU ? j.Pv : j.Pu, Up(Interval{k.Slope} * r));
        j.Puv = Widened(j.Puv, k.Slope);
        (k.AcrossU ? j.Pvv : j.Puu) = Widened(k.AcrossU ? j.Pvv : j.Puu, Up(Interval{k.Bend} * r));
    }
    return j;
}

/// Whether a box of labels may be tiled along a direction: inside the
/// searched stretch, or, where the chart wraps, inside the reach and no
/// wider than a period.
[[nodiscard]] bool TileableAlong(const Atlas& atlas, const Box2& box, const bool alongU)
{
    const Interval& x = alongU ? box.X : box.Y;
    const double period = PeriodAlong(atlas, alongU);
    if (period > 0.0) {
        return Contains(ReachAlong(atlas, alongU), x) && Width(x) <= period;
    }
    return Contains(alongU ? atlas.Searched.X : atlas.Searched.Y, x);
}

/// Whether a crease, at any of its labels, lies strictly inside the box.
[[nodiscard]] bool CreaseInside(const Atlas& atlas, const Box2& box)
{
    for (const bool alongU : {true, false}) {
        const std::vector<double>& creases = alongU ? atlas.CreasesU : atlas.CreasesV;
        const double period = PeriodAlong(atlas, alongU);
        for (const int n : ShiftsAlong(atlas, alongU)) {
            for (const double k : creases) {
                if (StrictlyIn(k + n * period, alongU ? box.X : box.Y)) {
                    return true;
                }
            }
        }
    }
    return false;
}

/// Whether a joint's stretch along its line, at any of its labels, meets
/// the box's.
[[nodiscard]] bool JointMeets(const Atlas& atlas, const Joint& j, const Box2& box)
{
    const double other = PeriodAlong(atlas, !j.AcrossU);
    const Interval& along = j.AcrossU ? box.Y : box.X;
    return std::ranges::any_of(ShiftsAlong(atlas, !j.AcrossU), [&](const int m) {
        const Interval shifted{j.Along.GetLower() + m * other, j.Along.GetUpper() + m * other};
        return !Intersection(shifted, along).IsEmpty();
    });
}

/// A joint at label `at` merged into a box's list: one entry per line, the
/// largest bounds of its spans.
void Merge(std::vector<BoxJoint>& out, const Joint& j, const double at)
{
    const auto same = std::ranges::find_if(
        out, [&](const BoxJoint& b) { return b.AcrossU == j.AcrossU && b.At == at; });
    if (same == out.end()) {
        out.push_back({j.AcrossU, at, j.Jump, j.Slope, j.Bend});
        return;
    }
    same->Jump = std::max(same->Jump, j.Jump);
    same->Slope = std::max(same->Slope, j.Slope);
    same->Bend = std::max(same->Bend, j.Bend);
}

/// The joints strictly inside a box, at their labels, merged per line; and
/// whether some lie along u and some along v, which is refused.
[[nodiscard]] std::optional<std::vector<BoxJoint>> JointsInside(const Atlas& atlas, const Box2& box)
{
    std::vector<BoxJoint> out;
    for (const Joint& j : atlas.Joints) {
        const double period = PeriodAlong(atlas, j.AcrossU);
        for (const int n : ShiftsAlong(atlas, j.AcrossU)) {
            const double at = j.At + n * period;
            if (StrictlyIn(at, j.AcrossU ? box.X : box.Y) && JointMeets(atlas, j, box)) {
                Merge(out, j, at);
            }
        }
    }
    const bool u = std::ranges::any_of(out, [](const BoxJoint& b) { return b.AcrossU; });
    const bool v = std::ranges::any_of(out, [](const BoxJoint& b) { return !b.AcrossU; });
    if (u && v) {
        return std::nullopt;
    }
    return out;
}

/// E: the most the surrogate moves a point of the box, the sum over its
/// joints of the jump's bound times the reach past the line.
[[nodiscard]] double AllowanceOver(const Box2& box, const std::vector<BoxJoint>& joints)
{
    Interval sum{0.0};
    for (const BoxJoint& k : joints) {
        const Interval& across = k.AcrossU ? box.X : box.Y;
        sum = sum + Interval{k.Jump} * (Interval{across.GetUpper()} - Interval{k.At});
    }
    return sum.GetUpper();
}

/// The piece of a patch, moved by (nu, nv) periods, over the box of labels:
/// clipped in its own parameters and relabelled, every shift exact; an empty
/// piece when they miss, nothing when a shift or a clip is not exact.
[[nodiscard]] std::optional<std::optional<BoxPiece>>
PieceOf(const Atlas& atlas, const Patch& p, const Box2& box, const int nu, const int nv,
        const std::vector<BoxJoint>& joints, const Point3& about)
{
    const double pu = PeriodAlong(atlas, true);
    const double pv = PeriodAlong(atlas, false);
    const std::optional<Interval> lu = ShiftedBy(p.Parameters.X, nu, pu);
    const std::optional<Interval> lv = ShiftedBy(p.Parameters.Y, nv, pv);
    if (!lu || !lv) {
        return std::nullopt;
    }
    const Box2 labels{*lu, *lv};
    if (!HasAreaOverlap(labels, box)) {
        return std::optional<BoxPiece>{};
    }
    const Box2 clip{Intersection(labels.X, box.X), Intersection(labels.Y, box.Y)};
    const std::optional<Interval> tu = ShiftedBy(clip.X, -nu, pu);
    const std::optional<Interval> tv = ShiftedBy(clip.Y, -nv, pv);
    std::optional<Patch> piece = tu && tv ? ClippedTo(p, Box2{*tu, *tv}) : std::nullopt;
    if (!piece) {
        return std::nullopt;
    }
    Patch moved = MakePatch(clip, MovedNet(piece->Poles, about));
    moved.NextAlongU = piece->NextAlongU;
    piece = std::move(moved);
    SecondNets nets = SecondNetsOf(*piece);
    const std::optional<Jet> over = JetOver(*piece, nets);
    if (!over) {
        return std::nullopt;
    }
    const Jet allowed = Allowed(*over, joints, clip.X, clip.Y);
    return std::optional<BoxPiece>{BoxPiece{std::move(*piece), std::move(nets), allowed}};
}

/// The atlas's patches moved by (nu, nv) periods added to a tiled box as
/// pieces, where they meet it; false when one cannot be enclosed.
[[nodiscard]] bool AddPieces(TiledBox& out, const Atlas& atlas, const int nu, const int nv,
                             const Point3& about)
{
    for (const Patch& p : atlas.Patches) {
        std::optional<std::optional<BoxPiece>> piece =
            PieceOf(atlas, p, out.Box, nu, nv, out.Joints, about);
        if (!piece) {
            return false;
        }
        if (!*piece) {
            continue;
        }
        out.Over = out.Each.empty() ? (*piece)->Over : HullOf(out.Over, (*piece)->Over);
        out.Each.push_back(std::move(**piece));
    }
    return true;
}

/// The box of labels tiled by the atlas's patches clipped to it, moved by
/// whole periods where the chart wraps, and in space by -about, enclosed
/// (MovedNet): the quotient rule's enclosures of a rational piece's partials
/// widen with the size of its points' coordinates, so a step is proved of
/// both surfaces moved about a point of its valley, which meet as the given
/// ones do (as SeamNode.hpp's charts are). Nothing unless the box is
/// tileable, no crease lies inside it, its joints are of one direction, and
/// every clip, shift and jet is enclosed or exact.
[[nodiscard]] std::optional<TiledBox> PiecesOver(const Atlas& atlas, const Box2& box,
                                                 const Point3& about)
{
    if (!TileableAlong(atlas, box, true) || !TileableAlong(atlas, box, false) ||
        CreaseInside(atlas, box)) {
        return std::nullopt;
    }
    std::optional<std::vector<BoxJoint>> joints = JointsInside(atlas, box);
    if (!joints) {
        return std::nullopt;
    }
    TiledBox out{box, {}, {}, std::move(*joints), 0.0};
    out.Allowance = AllowanceOver(box, out.Joints);
    for (const int nu : ShiftsAlong(atlas, true)) {
        for (const int nv : ShiftsAlong(atlas, false)) {
            if (!AddPieces(out, atlas, nu, nv, about)) {
                return std::nullopt;
            }
        }
    }
    if (out.Each.empty()) {
        return std::nullopt;
    }
    return out;
}

/// The piece whose box holds a point.
[[nodiscard]] const BoxPiece* PieceAt(const TiledBox& pieces, const Point2& at)
{
    for (const BoxPiece& p : pieces.Each) {
        if (Contains(p.P.Parameters, at)) {
            return &p;
        }
    }
    return nullptr;
}

/// The jet over enclosed parameters of the box: the hull of each piece's
/// over its part of them; nothing when a part cannot be enclosed.
[[nodiscard]] std::optional<Jet> JetOverBox(const TiledBox& pieces, const Interval& u,
                                            const Interval& v)
{
    std::optional<Jet> hull;
    for (const BoxPiece& p : pieces.Each) {
        const Interval pu = Intersection(p.P.Parameters.X, u);
        const Interval pv = Intersection(p.P.Parameters.Y, v);
        if (pu.IsEmpty() || pv.IsEmpty()) {
            continue;
        }
        const std::optional<Jet> at = JetAt(p.P, p.Nets, pu, pv);
        if (!at) {
            return std::nullopt;
        }
        const Jet j = Allowed(*at, pieces.Joints, pu, pv);
        hull = hull ? HullOf(*hull, j) : j;
    }
    return hull;
}

/// S's and C's boxes, each tiled by pieces, both moved by -About in space.
struct PiecePair {
    TiledBox S;
    TiledBox C;
    Point3 About;
};

/// Whether the projections of a piece's edges on its box's outer sides miss
/// the box `onPlane` of the frame's plane.
[[nodiscard]] bool OuterEdgesClear(const Box2& box, const BoxPiece& p, const NodeFrame& f,
                                   const std::array<Interval, 2>& onPlane)
{
    constexpr int depth = 6;
    const Net& net = p.P.Poles;
    for (const bool alongU : {true, false}) {
        const Interval across = StretchOf(p.P, !alongU);
        const Interval& whole = alongU ? box.Y : box.X;
        for (const bool upper : {false, true}) {
            const bool outer = upper ? across.GetUpper() == whole.GetUpper()
                                     : across.GetLower() == whole.GetLower();
            const std::size_t line = upper ? LineCount(net, alongU) - 1 : 0;
            if (outer &&
                !ProjectedApart(LineOf(net, alongU, line), f, onPlane[0], onPlane[1], depth)) {
                return false;
            }
        }
    }
    return true;
}

/// Facts 1 and 2 on pieces: C projects one to one, the hull of its pieces'
/// projected Jacobians regular (the mean value theorem along a segment,
/// piece by piece); and S's projection, the box of its pieces' poles',
/// keeps clear of the projection of the outer edges of C's box.
[[nodiscard]] bool PiecesCovered(const PiecePair& pp, const NodeFrame& f)
{
    const Matrix2 dq = ProjectedJacobian(f, pp.C.Over.Pu, pp.C.Over.Pv);
    if (!ExcludesZero(dq[0][0] * dq[1][1] - dq[0][1] * dq[1][0])) {
        return false;
    }
    Interval x;
    Interval y;
    for (const BoxPiece& p : pp.S.Each) {
        x = Hull(x, Across(p.P.Poles.Poles, f.E1));
        y = Hull(y, Across(p.P.Poles.Poles, f.E2));
    }
    // S's projection and S~'s, widened so that the edges of C and of C~
    // keep clear of both ("Allowances at joints").
    const double moved = Up(Interval{2.0} * (Interval{pp.S.Allowance} + Interval{pp.C.Allowance}));
    if (moved > 0.0) {
        x = Inflated(x, moved);
        y = Inflated(y, moved);
    }
    return std::ranges::all_of(
        pp.C.Each, [&](const BoxPiece& p) { return OuterEdgesClear(pp.C.Box, p, f, {x, y}); });
}

/// The Hessian of S's height over C on S's box: the hull, over each pair of
/// a piece of S and one of C, of the enclosure from that pair's jets, Dq^-1
/// over C's piece. Nothing where a piece's Dq is not proved regular.
[[nodiscard]] std::optional<Matrix2> PiecesHessian(const PiecePair& pp, const NodeFrame& f)
{
    std::optional<Matrix2> hull;
    for (const BoxPiece& c : pp.C.Each) {
        const std::optional<Matrix2> inverse =
            InverseOf(ProjectedJacobian(f, c.Over.Pu, c.Over.Pv));
        if (!inverse) {
            return std::nullopt;
        }
        for (const BoxPiece& s : pp.S.Each) {
            const Matrix2 h = HeightHessianOf(f, s.Over, c.Over, *inverse);
            hull = hull ? HullOf(*hull, h) : h;
        }
    }
    return hull;
}

} // namespace
} // namespace Stereon::Detail
