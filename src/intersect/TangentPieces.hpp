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
// (CreasesOf), or by the restricted exact Cartesian test below. Anywhere
// else, including a genuine rounded derivative jump or a seam, a box
// across the line is refused:
// the surface is only continuous there as far as the doubles show, and the
// proof would need a crease's allowance (SeamNode.hpp), which a tangency
// along the line, within the tolerance all along, leaves no room for.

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

/// Exact Cartesian step equality for adjacent control points. No rounded
/// products or divisions enter this sufficient test.
[[nodiscard]] bool EqualSteps(const Point3& left, const Point3& middle, const Point3& right)
{
    const auto equal = [](const double a, const double b, const double c) {
        const auto dl = ExactMinus(b, a);
        const auto dr = ExactMinus(c, b);
        return dl && dr && *dl == *dr;
    };
    return equal(left.X, middle.X, right.X) && equal(left.Y, middle.Y, right.Y) &&
           equal(left.Z, middle.Z, right.Z);
}

/// The product of two finite positive weights as a normalized high part,
/// its exact residual in the same scale and a binary exponent. Multiplying
/// mantissas in [1/2,1) keeps even the low bit of the FMA residual normal.
struct WeightProduct {
    double High;
    double Low;
    int Exponent;

    bool operator==(const WeightProduct&) const = default;
};

/// Normalize using the rounded high part so equal products have the same
/// representation even when the two pairs straddle a power of two.
[[nodiscard]] WeightProduct WeightTimes(const double a, const double b)
{
    int ea = 0;
    int eb = 0;
    const double x = std::frexp(a, &ea);
    const double y = std::frexp(b, &eb);
    const double high = x * y;
    int shift = 0;
    const double fraction = std::frexp(high, &shift);
    return {fraction, std::ldexp(std::fma(x, y, -high), -shift), ea + eb + shift};
}

/// The outer weights must match each other and be proportional to the
/// middle weights across the whole join. Check by exact cross products.
[[nodiscard]] bool MatchingWeights(const Along& d, const std::size_t left, const std::size_t middle,
                                   const std::size_t right)
{
    const auto w = [&](const std::size_t i, const std::size_t k) {
        return d.S.Weights[PoleAlong(d, i, k)];
    };
    for (std::size_t k = 0; k < d.Other; ++k) {
        if (!(w(left, k) > 0.0 && w(middle, k) > 0.0) || w(left, k) != w(right, k) ||
            WeightTimes(w(left, k), w(middle, 0)) != WeightTimes(w(middle, k), w(left, 0))) {
            return false;
        }
    }
    return true;
}

/// With equal span widths and proportional incident weight rows, each row
/// uses the same normalized transverse basis. The quotient rule gives the
/// same factor p*w_outer/(width*w_middle) on both sides, times the weighted
/// sum of the Cartesian steps. The seam caller also proves row closure.
[[nodiscard]] bool CartesianRows(const Along& d, const std::size_t left,
                                 const std::size_t middleRow, const std::size_t right)
{
    if (d.S.Weights.empty() || d.Other == 0 || !MatchingWeights(d, left, middleRow, right)) {
        return false;
    }
    for (std::size_t k = 0; k < d.Other; ++k) {
        if (!EqualSteps(d.S.Poles[PoleAlong(d, left, k)], d.S.Poles[PoleAlong(d, middleRow, k)],
                        d.S.Poles[PoleAlong(d, right, k)])) {
            return false;
        }
    }
    return true;
}

/// The three incident rows of an interior knot.
[[nodiscard]] bool CartesianJoin(const Along& d, const std::size_t r)
{
    return CartesianRows(d, r - 2, r - 1, r);
}

/// Exact homogeneous derivative equality at every transverse pole.
[[nodiscard]] bool HomogeneousJoin(const Along& d, const std::size_t r, const double dl,
                                   const double dr)
{
    for (std::size_t k = 0; k < d.Other; ++k) {
        const std::optional<std::array<double, 4>> left = ScaledStep(d, r - 1, k, dr);
        const std::optional<std::array<double, 4>> right = ScaledStep(d, r, k, dl);
        if (!left || !right || *left != *right) {
            return false;
        }
    }
    return true;
}

/// Whether the surface is C^1 across the knot run knots[r] = ... =
/// knots[r + p - 1] of a direction of degree p, proved on the doubles. The
/// derivative along the direction is a B-spline of degree p - 1 whose
/// poles are Q_i = p (P_(i+1) - P_i) / (knots[i+p+1] - knots[i+1]); the run
/// is repeated beyond that degree in its knots, so its one-sided values at
/// the run are Q_(r-2) and Q_(r-1), and it is continuous there exactly when
/// these are equal: (P_(r-1) - P_(r-2)) dR = (P_r - P_(r-1)) dL, with dL =
/// knots[r+p-1] - knots[r-1] and dR = knots[r+p] - knots[r]. In homogeneous
/// coordinates, which suffices for the rational surface. Otherwise try the
/// restricted Cartesian proof (homogeneous equality is not necessary).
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
    return HomogeneousJoin(d, r, *dl, *dr) || (*dl == *dr && CartesianJoin(d, r));
}

/// Compare the one-sided homogeneous derivatives at the duplicated
/// clamped boundary, using cross-multiplied exact span widths.
[[nodiscard]] bool HomogeneousSeam(const Along& d, const double dl, const double dr)
{
    for (std::size_t k = 0; k < d.Other; ++k) {
        const auto left = ScaledStep(d, d.Count - 1, k, dr);
        const auto right = ScaledStep(d, 1, k, dl);
        if (!left || !right || *left != *right) {
            return false;
        }
    }
    return true;
}

/// Prove matching one-sided derivatives for a closed clamped chart.
[[nodiscard]] bool SmoothSeamRows(const Along& d, const std::vector<double>& knots,
                                  const std::size_t p)
{
    if (p == 0 || d.Count < 3 || knots.size() != d.Count + p + 1) {
        return false;
    }
    const auto dl = SpanWidth(knots[d.Count], knots[d.Count - 1]);
    const auto dr = SpanWidth(knots[p + 1], knots[p]);
    return dl && dr &&
           (HomogeneousSeam(d, *dl, *dr) || (*dl == *dr && CartesianRows(d, d.Count - 2, 0, 1)));
}

/// Prove a closed clamped chart is Cartesian C^1 at its seam. Exact
/// duplicated boundary rows are required independently of the derivative
/// proof. A rounded or genuine crease remains unproved.
[[nodiscard]] bool SmoothSeam(const BSplineSurface& s, const bool alongU)
{
    if (!ClosesAlong(s, alongU)) {
        return false;
    }
    const auto p = static_cast<std::size_t>(alongU ? s.DegreeU : s.DegreeV);
    const auto& knots = alongU ? s.KnotsU : s.KnotsV;
    const Along d{s, alongU, alongU ? PoleCountU(s) : PoleCountV(s),
                  alongU ? PoleCountV(s) : PoleCountU(s)};
    return SmoothSeamRows(d, knots, p);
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
    const std::optional<PatchAtPoint> p = PatchAt(a, at);
    return p ? JetAt(*p->P, *p->Nets, Interval{at.X}, Interval{at.Y}) : std::nullopt;
}

/// A surface's jet at a point of its atlas, in doubles: a guess's.
[[nodiscard]] std::optional<PointJet> PointJetAt(const Atlas& a, const Point2& at)
{
    const auto p = std::ranges::find_if(
        a.Patches, [&](const Patch& patch) { return Contains(patch.Parameters, at); });
    return p != a.Patches.end() ? PointJetAt(*p, at.X, at.Y) : std::nullopt;
}

/// One piece of a box: an atlas patch clipped to it, its nets and its jet
/// over the piece.
struct BoxPiece {
    Patch P;
    SecondNets Nets;
    Jet Over;
};

/// A box of a surface's parameters tiled by pieces, and the hull of their
/// jets.
struct TiledBox {
    Box2 Box;
    std::vector<BoxPiece> Each;
    Jet Over;
};

/// Whether the surface is proved C^1 across every knot line inside the box.
[[nodiscard]] bool SmoothOver(const Atlas& atlas, const Box2& box)
{
    const auto inside = [](const std::vector<double>& at, const Interval& i) {
        return std::ranges::any_of(at, [&](const double x) { return StrictlyIn(x, i); });
    };
    return !inside(atlas.CreasesU, box.X) && !inside(atlas.CreasesV, box.Y);
}

/// The box tiled by the atlas's patches clipped to it; nothing unless the
/// box lies in the searched domain, the surface is C^1 across every knot
/// line inside it, and every clip and jet is enclosed.
[[nodiscard]] std::optional<TiledBox> PiecesOver(const Atlas& atlas, const Box2& box)
{
    if (!Contains(atlas.Searched, box) || !SmoothOver(atlas, box)) {
        return std::nullopt;
    }
    TiledBox out{box, {}, {}};
    for (const Patch& p : atlas.Patches) {
        if (!HasAreaOverlap(p.Parameters, box)) {
            continue;
        }
        const Box2 clip{Intersection(p.Parameters.X, box.X), Intersection(p.Parameters.Y, box.Y)};
        std::optional<Patch> piece = ClippedTo(p, clip);
        if (!piece) {
            return std::nullopt;
        }
        SecondNets nets = SecondNetsOf(*piece);
        const std::optional<Jet> over = JetOver(*piece, nets);
        if (!over) {
            return std::nullopt;
        }
        out.Over = out.Each.empty() ? *over : HullOf(out.Over, *over);
        out.Each.push_back({std::move(*piece), std::move(nets), *over});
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
        const std::optional<Jet> j = JetAt(p.P, p.Nets, pu, pv);
        if (!j) {
            return std::nullopt;
        }
        hull = hull ? HullOf(*hull, *j) : *j;
    }
    return hull;
}

/// S's and C's boxes, each tiled by pieces.
struct PiecePair {
    TiledBox S;
    TiledBox C;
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
