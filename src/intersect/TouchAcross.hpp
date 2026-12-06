// SPDX-FileCopyrightText: 2026 Onur Tuncer and Stereon contributors
// SPDX-License-Identifier: MPL-2.0
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

// An isolated touch that no single Bezier patch holds, for the generic
// surface-surface intersection: on a knot line or a crossing of two, on the
// seam where a closed chart meets itself, or at a pole, a side of the
// domain that the chart collapses to one point (a rational sphere's). Included
// once, in GenericSSI.cpp, after TouchPoint.hpp, whose helpers and those of
// the parts before it it uses; it is a part of that unit kept in its own
// file.
//
// TouchPoint.hpp proves a touch on the height of S over C as a function of
// S's parameters, inside one Bezier patch of each surface. At a pole that
// function is not a proof's: its critical points fill the collapsed side, and
// its Hessian is singular there, while the geometry is regular (near its pole
// a sphere is a smooth graph over its tangent plane). Across a knot line or a
// seam the function is only piecewise smooth, a rational circle creased by its
// rounded weights. So the proof here is stated on the geometry, piece by
// piece, and asks nothing of how the pieces join.
//
// The setting. A frame (e1, e2, n) about the common normal, its rows proved
// orthonormal within 2^-40, and the origin X0, a point of A at the touch.
// For a point X, (x, y, z) are its coordinates e1 . (X - X0), e2 . (X - X0),
// n . (X - X0), and r^2 = x^2 + y^2. S is the surface that bends more
// towards n: S above, C below. Each surface's region about the touch is cut
// into pieces, each a Bezier patch clipped to a box of its parameters: the
// boxes that tile a box about the touch's parameters, across knot lines and,
// where the chart closes and is searched whole, across the seam; or, at a
// pole, a strip along the collapsed side, the whole way along it.
//
// The facts, in interval arithmetic on each piece, for two curvatures
// k1 > k2:
//
// 1. Below S's paraboloid: on every piece of S, f = z - k1 r^2 / 2 >= m_S.
// 2. Above C's: on every piece of C, f = -(z - k2 r^2 / 2) >= m_C.
//
// Each is a lower bound of a smooth f on a convex box, from Taylor's theorem
// with the integral remainder. On a piece whose closure holds the touch's
// parameters, or the point of the box nearest them, b: the Hessian of f,
// enclosed over the piece and scaled by L = diag(l_u, l_v), is proved
// positive definite with its smaller eigenvalue at least lambda (det / trace),
// so f(b + d) >= f(b) + grad f(b) . d + c_u d_u^2 / 2 + c_v d_v^2 / 2 with
// c = lambda / l^2, minimised exactly over the piece's box, coordinate by
// coordinate. On a piece along a pole's side, at t = t0 of its parameter
// across the side: f_tt over the piece is proved positive, at least mu, so
// f(s, t) >= f(s, t0) + f_t(s, t0) (t - t0) + mu (t - t0)^2 / 2, with f and
// f_t enclosed over the whole side. At the pole every point of the side is
// the touch: those enclosures are tight there, which no box about one
// parameter point is. A piece whose bound does not hold is halved, along the
// side at a pole, and tried again.
//
// Hence. A common point X of the two regions has
//     k1 r^2 / 2 + m_S <= z <= k2 r^2 / 2 - m_C,
// so (k1 - k2) r^2 / 2 <= Delta = -(m_S + m_C). If Delta < 0 is proved, the
// regions share no point. Otherwise every common point has
// r^2 <= 2 Delta / (k1 - k2) and z between those bounds, so it lies within
// reach = sqrt(r^2 + z^2) of X0, the frame's rounding covered. Nothing is
// assumed about the parameterization: a pole, a crease within rounding, a
// seam's two ends are all just pieces.
//
// The touch is reported as the point X0 with its bound the larger of the
// gap, how far apart the two surfaces' points at the touch can be, and the
// reach, only where the reach is within the resolution and the gap within the
// tolerance: a loop of the zero set any wider is a curve, left to the search,
// never a point; a gap within the tolerance with the surfaces apart is a
// declared touch (ADR-0050); the point is a candidate for an event
// (ADR-0054).
//
// The search. A pair with no advance direction, not settled before, is tried
// for candidates (guesses in doubles, trusted with nothing): a pole of
// either surface on its cell's side, the other surface's point nearest it
// within the tolerance, or a pole of both; else Newton's method on the
// critical point's system across each surface's patches. The curvatures
// along n of both surfaces about the touch are guessed from points of each
// about it; S is the one whose least exceeds the other's greatest. The
// regions reach about the touch as far as the surfaces part by
// TouchTolerances tolerances, by the difference, and k1 and k2 are set a
// margin inside the guessed curvatures, wider margins tried while a piece's
// bound fails. The regions are recorded where nothing was found yet, as a
// settled region of every pair of a box of A's with one of B's, and carved
// from the search as a node's are.
//
// Not settled, and failing closed: a touch on a cut of the requested domain
// or on an edge of a surface (on an open side of the searched domain), a
// pole whose side is not searched whole or whose chart does not close along
// it; a zero pair tolerance; a degenerate relative form (no k1 > k2 holds
// both bounds); a loop wider than the resolution.

namespace Stereon::Detail {
namespace {

/// How often a piece whose bound fails is halved, at most.
constexpr int PieceHalvings = 8;
/// The margins inside the guessed curvatures that k1 and k2 are set at, as
/// fractions of their difference, tried in order while a bound fails.
constexpr std::array<double, 3> CurvatureMargins{0.125, 0.25, 0.375};
/// How close to one point a side's poles must be to be taken for a pole: a
/// guess; the proof does not rely on it.
constexpr double PoleSpread = 0x1p-36;

// --- Bounds of a paraboloid's height on one piece ---------------------------

/// The height f = Sign (z - Kappa r^2 / 2) in the frame's coordinates.
struct Paraboloid {
    double Sign;
    double Kappa;
};

/// f, its gradient and its Hessian, enclosed from a jet in the frame's
/// coordinates.
struct HeightJet {
    Interval F;
    Interval Fu;
    Interval Fv;
    Matrix2 H;
};

/// f and its derivatives from a jet in the frame's coordinates.
[[nodiscard]] HeightJet HeightOf(const Jet& j, const Paraboloid& q)
{
    const Interval s{q.Sign};
    const Interval k{q.Kappa};
    const Bounds& p = j.P;
    const auto across = [&](const Bounds& d) { return p[0] * d[0] + p[1] * d[1]; };
    const auto flat = [](const Bounds& a, const Bounds& b) { return a[0] * b[0] + a[1] * b[1]; };
    const auto square = [](const Bounds& a) { return Squared(a[0]) + Squared(a[1]); };
    const Interval f = s * (p[2] - k * Interval{0.5} * (Squared(p[0]) + Squared(p[1])));
    const Interval huu = s * (j.Puu[2] - k * (square(j.Pu) + across(j.Puu)));
    const Interval huv = s * (j.Puv[2] - k * (flat(j.Pu, j.Pv) + across(j.Puv)));
    const Interval hvv = s * (j.Pvv[2] - k * (square(j.Pv) + across(j.Pvv)));
    return {f, s * (j.Pu[2] - k * across(j.Pu)), s * (j.Pv[2] - k * across(j.Pv)),
            Matrix2{{{huu, huv}, {huv, hvv}}}};
}

/// A lower bound of g d + c d^2 / 2 over d in [a, b], c > 0: at the end its
/// minimum is proved beyond, else the minimum itself.
[[nodiscard]] double LeastOfQuadratic(const double g, const double c, const double a,
                                      const double b)
{
    const Interval gg{g};
    const Interval cc{c};
    const Interval stationary = -gg / cc;
    const auto at = [&](const double d) {
        const Interval x{d};
        return (gg * x + Interval{0.5} * cc * x * x).GetLower();
    };
    if (stationary.GetUpper() <= a) {
        return at(a);
    }
    if (stationary.GetLower() >= b) {
        return at(b);
    }
    return (-(gg * gg) / (Interval{2.0} * cc)).GetLower();
}

/// A lower bound of g d + c d^2 / 2 over d in an interval, for every g in
/// an enclosure: g's least where d >= 0, its greatest where d <= 0.
[[nodiscard]] double LeastAlong(const Interval& g, const double c, const Interval& d)
{
    if (!g.IsBounded() || !(c > 0.0)) {
        return -Infinity;
    }
    double least = Infinity;
    if (d.GetUpper() >= 0.0) {
        least = std::min(
            least, LeastOfQuadratic(g.GetLower(), c, std::max(d.GetLower(), 0.0), d.GetUpper()));
    }
    if (d.GetLower() <= 0.0) {
        least = std::min(
            least, LeastOfQuadratic(g.GetUpper(), c, d.GetLower(), std::min(d.GetUpper(), 0.0)));
    }
    return least;
}

/// The offsets from x of a stretch, enclosed outward.
[[nodiscard]] Interval OffsetsFrom(const Interval& stretch, const double x)
{
    return {(Interval{stretch.GetLower()} - Interval{x}).GetLower(),
            (Interval{stretch.GetUpper()} - Interval{x}).GetUpper()};
}

/// x, where it is finite.
[[nodiscard]] std::optional<double> Finite(const double x)
{
    return std::isfinite(x) ? std::optional<double>{x} : std::nullopt;
}

/// The Bezier patch of the atlas a piece was clipped from, in the frame's
/// coordinates, and its nets: f and its gradient at a point are enclosed on
/// it, clipping having widened the piece's poles.
struct PieceSource {
    const Patch& Cell;
    const SecondNets& Nets;
};

/// f >= the bound on a piece, from a point b of its closure: the scaled
/// Hessian proved positive definite over the piece (Taylor's theorem).
[[nodiscard]] std::optional<double> BoundFromPoint(const Patch& local, const SecondNets& nets,
                                                   const PieceSource& source, const Paraboloid& q,
                                                   const Point2& b)
{
    const std::optional<Jet> over = JetOver(local, nets);
    const std::optional<Jet> at = JetAt(source.Cell, source.Nets, Interval{b.X}, Interval{b.Y});
    if (!over || !at) {
        return std::nullopt;
    }
    const HeightJet whole = HeightOf(*over, q);
    const HeightJet base = HeightOf(*at, q);
    const double hu = Midpoint(whole.H[0][0]);
    const double hv = Midpoint(whole.H[1][1]);
    if (!(hu > 0.0) || !(hv > 0.0) || !std::isfinite(hu) || !std::isfinite(hv)) {
        return std::nullopt;
    }
    const Interval lu{1.0 / std::sqrt(hu)};
    const Interval lv{1.0 / std::sqrt(hv)};
    const Matrix2 scaled{{{whole.H[0][0] * lu * lu, whole.H[0][1] * lu * lv},
                          {whole.H[1][0] * lu * lv, whole.H[1][1] * lv * lv}}};
    if (!(scaled[0][0].GetLower() > 0.0) || !Definite(scaled)) {
        return std::nullopt;
    }
    const Interval lambda{SmallerEigenvalue(scaled)};
    if (!(lambda.GetLower() > 0.0)) {
        return std::nullopt;
    }
    const Box2& box = local.Parameters;
    const double cu = (lambda / (lu * lu)).GetLower();
    const double cv = (lambda / (lv * lv)).GetLower();
    const Interval sum = Interval{base.F.GetLower()} +
                         Interval{LeastAlong(base.Fu, cu, OffsetsFrom(box.X, b.X))} +
                         Interval{LeastAlong(base.Fv, cv, OffsetsFrom(box.Y, b.Y))};
    return Finite(sum.GetLower());
}

/// A side of a piece that a bound starts from: the side t = At of the
/// parameter across it (u when AcrossU).
struct BaseSide {
    bool AcrossU;
    double At;
};

/// The line of a net along a side of its patch, as a net of one line.
[[nodiscard]] Net SideLineOf(const Net& net, const BaseSide& side, const bool upper)
{
    const std::size_t count = LineCount(net, !side.AcrossU);
    std::vector<HPoint> line = LineOf(net, !side.AcrossU, upper ? count - 1 : 0);
    const std::size_t length = line.size();
    return {side.AcrossU ? 1 : length, side.AcrossU ? length : 1, std::move(line)};
}

/// The jet over a side of a piece, from the hulls of its nets' lines along
/// that side: each partial along the side is a Bernstein combination of
/// them (de Casteljau with a wide parameter loses the weights' sign).
[[nodiscard]] std::optional<Jet> JetOnSide(const SecondNets& nets, const Patch& local,
                                           const BaseSide& side)
{
    const Interval& across = side.AcrossU ? local.Parameters.X : local.Parameters.Y;
    const bool upper = side.At == across.GetUpper();
    const Net poles = SideLineOf(local.Poles, side, upper);
    return JetOf(
        {HullOf(poles), HullOf(SideLineOf(nets.Du, side, upper)),
         HullOf(SideLineOf(nets.Dv, side, upper)), HullOf(SideLineOf(nets.Duu, side, upper)),
         HullOf(SideLineOf(nets.Duv, side, upper)), HullOf(SideLineOf(nets.Dvv, side, upper))},
        ExtentOf(poles));
}

/// f >= the bound on a piece, from a side of it: f_tt proved positive over
/// the piece, f and f_t enclosed over the side (Taylor's theorem along t).
[[nodiscard]] std::optional<double> BoundFromSide(const Patch& local, const SecondNets& nets,
                                                  const Paraboloid& q, const BaseSide& side)
{
    const Box2& box = local.Parameters;
    const std::optional<Jet> over = JetOver(local, nets);
    const std::optional<Jet> edge = JetOnSide(nets, local, side);
    if (!over || !edge) {
        return std::nullopt;
    }
    const HeightJet whole = HeightOf(*over, q);
    const HeightJet base = HeightOf(*edge, q);
    const double mu = (side.AcrossU ? whole.H[0][0] : whole.H[1][1]).GetLower();
    if (!(mu > 0.0)) {
        return std::nullopt;
    }
    const Interval& slope = side.AcrossU ? base.Fu : base.Fv;
    const Interval d = OffsetsFrom(side.AcrossU ? box.X : box.Y, side.At);
    return Finite((Interval{base.F.GetLower()} + Interval{LeastAlong(slope, mu, d)}).GetLower());
}

/// What a piece's bound starts from: the point of its closure nearest the
/// touch's parameters, or a side.
struct PieceBase {
    Point2 Point;
    std::optional<BaseSide> Side;
};

/// Whether halving a piece along u parts it more in space than along v.
[[nodiscard]] bool WiderAlongU(const Patch& p, const SecondNets& nets)
{
    const std::optional<Jet> j = JetOver(p, nets);
    if (!j) {
        return p.NextAlongU;
    }
    return Width(p.Parameters.X) * Length(MiddleVec(j->Pu)) >=
           Width(p.Parameters.Y) * Length(MiddleVec(j->Pv));
}

/// What a half of a piece cut at `middle` along u (alongU) or v starts
/// from: a point, as the piece; a side, as the piece where the cut runs
/// across the side or the half holds it, else the cut, its side nearer the
/// piece's.
[[nodiscard]] PieceBase HalfBase(const PieceBase& base, const bool alongU, const double middle,
                                 const bool lower)
{
    if (!base.Side || alongU != base.Side->AcrossU) {
        return base;
    }
    const bool holds = lower ? base.Side->At < middle : base.Side->At > middle;
    return holds ? base : PieceBase{base.Point, BaseSide{base.Side->AcrossU, middle}};
}

/// The least of f over a piece, halved where the bound fails.
[[nodiscard]] std::optional<double> PieceBound(const Patch& local, const PieceSource& source,
                                               const Paraboloid& q, const PieceBase& base,
                                               const int halvings)
{
    const SecondNets nets = SecondNetsOf(local);
    const std::optional<double> bound =
        base.Side
            ? BoundFromSide(local, nets, q, *base.Side)
            : BoundFromPoint(local, nets, source, q, ClampedInto(base.Point, local.Parameters));
    if (bound || halvings == 0) {
        return bound;
    }
    // A piece along a side is cut along it and across it in turn: along to
    // narrow the side's enclosures, across to narrow the second partials'.
    const bool alongU =
        base.Side ? (halvings % 2 == 0) != base.Side->AcrossU : WiderAlongU(local, nets);
    const double middle = Midpoint(StretchOf(local, alongU));
    const auto halves = Split(local, alongU, middle);
    if (!halves) {
        return std::nullopt;
    }
    const std::optional<double> first =
        PieceBound(halves->first, source, q, HalfBase(base, alongU, middle, true), halvings - 1);
    const std::optional<double> second =
        first ? PieceBound(halves->second, source, q, HalfBase(base, alongU, middle, false),
                           halvings - 1)
              : std::nullopt;
    return first && second ? std::optional<double>{std::min(*first, *second)} : std::nullopt;
}

// --- A surface's region about the touch -------------------------------------

/// The pieces of one surface about the touch, in the search's coordinates,
/// each with what its bound starts from, and their boxes.
struct TouchSide {
    std::vector<Patch> Pieces;
    std::vector<const Patch*> Sources;
    std::vector<PieceBase> Bases;
    std::vector<Box2> Boxes;
};

/// The searched domain's width along a direction, where the chart closes
/// that way and the whole of it is searched; zero otherwise.
[[nodiscard]] double PeriodAlong(const Atlas& atlas, const bool alongU)
{
    const bool closed = alongU ? atlas.ClosedU : atlas.ClosedV;
    const Interval& domain = alongU ? atlas.Domain.X : atlas.Domain.Y;
    const Interval& searched = alongU ? atlas.Searched.X : atlas.Searched.Y;
    return closed && domain == searched ? Width(domain) : 0.0;
}

/// The atlas's distinct stretches along a direction.
[[nodiscard]] std::vector<Interval> StretchesOf(const Atlas& atlas, const bool alongU)
{
    std::vector<Interval> stretches;
    for (const Patch& p : atlas.Patches) {
        const Interval s = StretchOf(p, alongU);
        if (std::ranges::find(stretches, s) == stretches.end()) {
            stretches.push_back(s);
        }
    }
    return stretches;
}

/// A stretch of a piece in the surface's parameters, and the coordinate its
/// bound starts from.
struct PieceStretch {
    Interval True;
    double Base;
};

/// The parts of the spans that [at - reach, at + reach], widened to a dyadic
/// grid, covers, each with the point of it nearest at.
void AddStretches(std::vector<PieceStretch>& out, const std::vector<Interval>& spans,
                  const double at, const double reach, const Interval& grid)
{
    const Interval wanted = Snapped(Interval{at - reach, at + reach}, grid);
    for (const Interval& span : spans) {
        const Interval kept = Intersection(span, wanted);
        if (!kept.IsEmpty() && kept.GetLower() < kept.GetUpper()) {
            out.push_back({kept, std::clamp(at, kept.GetLower(), kept.GetUpper())});
        }
    }
}

/// The stretches, inside the atlas's spans, that [c - r, c + r] covers along
/// a direction, widened to a dyadic grid; across a seam the parts at the
/// domain's other end, each with the representative of c nearest it.
/// Nothing for c on an open side of the searched domain: a cut or an edge.
[[nodiscard]] std::optional<std::vector<PieceStretch>>
StretchesAbout(const Atlas& atlas, const bool alongU, const double c, const double r)
{
    const Interval& searched = alongU ? atlas.Searched.X : atlas.Searched.Y;
    const double period = PeriodAlong(atlas, alongU);
    if (period == 0.0 && OnSide(c, searched)) {
        return std::nullopt;
    }
    const double reach = period > 0.0 ? std::min(r, 0.25 * period) : r;
    const Interval grid = Inflated(searched, period);
    const std::vector<Interval> spans = StretchesOf(atlas, alongU);
    std::vector<PieceStretch> out;
    AddStretches(out, spans, c, reach, grid);
    if (period > 0.0) {
        AddStretches(out, spans, c - period, reach, grid);
        AddStretches(out, spans, c + period, reach, grid);
    }
    if (out.empty()) {
        return std::nullopt;
    }
    return out;
}

/// A piece into a side, with its base and box.
void AddPiece(TouchSide& side, const Patch& source, Patch piece, const PieceBase& base)
{
    side.Sources.push_back(&source);
    side.Boxes.push_back(piece.Parameters);
    side.Pieces.push_back(std::move(piece));
    side.Bases.push_back(base);
}

/// The region about a touch at regular parameters c, half-widths ru and rv.
[[nodiscard]] std::optional<TouchSide> RegionAbout(const Atlas& atlas, const Point2& c,
                                                   const double ru, const double rv)
{
    const auto us = StretchesAbout(atlas, true, c.X, ru);
    const auto vs = us ? StretchesAbout(atlas, false, c.Y, rv) : std::nullopt;
    if (!vs) {
        return std::nullopt;
    }
    TouchSide side;
    for (const PieceStretch& u : *us) {
        for (const PieceStretch& v : *vs) {
            const Box2 box{u.True, v.True};
            const Patch* holding = Holding(atlas, box);
            std::optional<Patch> piece = holding ? ClippedTo(*holding, box) : std::nullopt;
            if (!piece) {
                return std::nullopt;
            }
            AddPiece(side, *holding, std::move(*piece), {Point2{u.Base, v.Base}, std::nullopt});
        }
    }
    return side;
}

/// A side of the searched domain that the chart collapses to one point: the
/// side t = At across AcrossU, and the point, in the search's coordinates.
struct Pole {
    BaseSide Side;
    Vec3 Point;
};

/// The point a line of poles collapses to, within PoleSpread of its size.
[[nodiscard]] std::optional<Vec3> CollapsedTo(const std::vector<HPoint>& line)
{
    Bounds hull{Interval{}, Interval{}, Interval{}};
    bool first = true;
    for (const HPoint& h : line) {
        const Bounds p = CartesianOf(h);
        if (!AllBounded(p)) {
            return std::nullopt;
        }
        hull = first ? p : Bounds{Hull(hull[0], p[0]), Hull(hull[1], p[1]), Hull(hull[2], p[2])};
        first = false;
    }
    const Vec3 middle = MiddleVec(hull);
    const double size = std::max(1.0, Length(middle));
    return !first && LargestWidth(hull) <= PoleSpread * size ? std::optional<Vec3>{middle}
                                                             : std::nullopt;
}

/// The point every patch of the atlas along a side collapses to there, or
/// nothing.
[[nodiscard]] std::optional<Vec3> CollapsedSide(const Atlas& atlas, const bool acrossU,
                                                const bool upper, const double at)
{
    std::optional<Vec3> point;
    for (const Patch& p : atlas.Patches) {
        const Interval s = StretchOf(p, acrossU);
        if ((upper ? s.GetUpper() : s.GetLower()) != at) {
            continue;
        }
        // The line of poles along the side: it runs along the other direction.
        const std::size_t count = LineCount(p.Poles, !acrossU);
        const std::optional<Vec3> here =
            CollapsedTo(LineOf(p.Poles, !acrossU, upper ? count - 1 : 0));
        if (!here ||
            (point && Length(*here - *point) > PoleSpread * std::max(1.0, Length(*here)))) {
            return std::nullopt;
        }
        point = point ? point : here;
    }
    return point;
}

/// The pole on one side of the atlas: every patch along it collapses there
/// to the same point, the side is searched, and the direction along it
/// closes and is searched whole.
[[nodiscard]] std::optional<Pole> PoleOn(const Atlas& atlas, const bool acrossU, const bool upper)
{
    const Interval& domain = acrossU ? atlas.Domain.X : atlas.Domain.Y;
    const Interval& searched = acrossU ? atlas.Searched.X : atlas.Searched.Y;
    const double at = upper ? domain.GetUpper() : domain.GetLower();
    if ((upper ? searched.GetUpper() : searched.GetLower()) != at ||
        PeriodAlong(atlas, !acrossU) == 0.0) {
        return std::nullopt;
    }
    const std::optional<Vec3> point = CollapsedSide(atlas, acrossU, upper, at);
    return point ? std::optional<Pole>{Pole{{acrossU, at}, *point}} : std::nullopt;
}

/// The strip of depth `depth` along a pole's side, the whole way along it,
/// cut by the atlas's spans; each piece's bound starts from its side
/// nearest the pole.
[[nodiscard]] std::optional<TouchSide> RegionAtPole(const Atlas& atlas, const Pole& pole,
                                                    const double depth)
{
    const bool acrossU = pole.Side.AcrossU;
    const Interval& searched = acrossU ? atlas.Searched.X : atlas.Searched.Y;
    const double at = pole.Side.At;
    const bool upper = at == searched.GetUpper();
    const Interval strip =
        Snapped(upper ? Interval{at - depth, at} : Interval{at, at + depth}, searched);
    TouchSide side;
    for (const Patch& p : atlas.Patches) {
        const Interval kept = Intersection(StretchOf(p, acrossU), strip);
        if (kept.IsEmpty() || !(kept.GetLower() < kept.GetUpper())) {
            continue;
        }
        const Box2 box = acrossU ? Box2{kept, p.Parameters.Y} : Box2{p.Parameters.X, kept};
        std::optional<Patch> piece = ClippedTo(p, box);
        if (!piece) {
            return std::nullopt;
        }
        const double from = upper ? kept.GetUpper() : kept.GetLower();
        AddPiece(side, p, std::move(*piece), {Point2{}, BaseSide{acrossU, from}});
    }
    if (side.Pieces.empty()) {
        return std::nullopt;
    }
    return side;
}

// --- Guesses in doubles across an atlas -------------------------------------

/// The atlas's jet at a parameter point, or nothing outside it.
[[nodiscard]] std::optional<Jet> JetOn(const Atlas& atlas, const Point2& p)
{
    const Patch* holding = Holding(atlas, Box2{Interval{p.X}, Interval{p.Y}});
    if (holding == nullptr) {
        return std::nullopt;
    }
    return JetAt(*holding, SecondNetsOf(*holding), Interval{p.X}, Interval{p.Y});
}

/// A parameter brought into the searched domain: across a seam by its
/// period; past an open side clamped, or nothing.
[[nodiscard]] std::optional<double> Into(const Atlas& atlas, const bool alongU, double x,
                                         const bool clamp)
{
    const Interval& searched = alongU ? atlas.Searched.X : atlas.Searched.Y;
    const double period = PeriodAlong(atlas, alongU);
    if (!std::isfinite(x)) {
        return std::nullopt;
    }
    if (period > 0.0) {
        for (int k = 0; k < 3 && x < searched.GetLower(); ++k) {
            x += period;
        }
        for (int k = 0; k < 3 && x > searched.GetUpper(); ++k) {
            x -= period;
        }
    }
    if (Contains(searched, x)) {
        return x;
    }
    return clamp ? std::optional<double>{std::clamp(x, searched.GetLower(), searched.GetUpper())}
                 : std::nullopt;
}

/// A parameter point brought into the searched domain, as each of its
/// coordinates is.
[[nodiscard]] std::optional<Point2> Into(const Atlas& atlas, const Point2& p, const bool clamp)
{
    const std::optional<double> u = Into(atlas, true, p.X, clamp);
    const std::optional<double> v = u ? Into(atlas, false, p.Y, clamp) : std::nullopt;
    return v ? std::optional<Point2>{Point2{*u, *v}} : std::nullopt;
}

/// Newton's iterations of a guess.
constexpr int TouchGuessLimit = 32;

/// The point of a surface nearest a target, by Newton's method on the
/// gradient of half the squared distance, from p; nothing unless it
/// converges.
[[nodiscard]] std::optional<Point2> NearestOn(const Atlas& atlas, Point2 p, const Vec3& target)
{
    const double su = Width(atlas.Searched.X);
    const double sv = Width(atlas.Searched.Y);
    for (int k = 0; k < TouchGuessLimit; ++k) {
        const std::optional<Jet> j = JetOn(atlas, p);
        if (!j) {
            return std::nullopt;
        }
        const Vec3 r = MiddleVec(j->P) - target;
        const Vec3 pu = MiddleVec(j->Pu);
        const Vec3 pv = MiddleVec(j->Pv);
        const double a = Dot(pu, pu) + Dot(r, MiddleVec(j->Puu));
        const double b = Dot(pu, pv) + Dot(r, MiddleVec(j->Puv));
        const double c = Dot(pv, pv) + Dot(r, MiddleVec(j->Pvv));
        const double det = a * c - b * b;
        if (!(det > 0.0) || !(a > 0.0)) {
            return std::nullopt;
        }
        const double gu = Dot(r, pu);
        const double gv = Dot(r, pv);
        double du = -(c * gu - b * gv) / det;
        double dv = -(a * gv - b * gu) / det;
        const double scale = std::max({1.0, 4.0 * std::abs(du) / su, 4.0 * std::abs(dv) / sv});
        du /= scale;
        dv /= scale;
        const std::optional<Point2> next = Into(atlas, Point2{p.X + du, p.Y + dv}, true);
        if (!next) {
            return std::nullopt;
        }
        const bool done =
            std::abs(next->X - p.X) <= 0x1p-40 * su && std::abs(next->Y - p.Y) <= 0x1p-40 * sv;
        p = *next;
        if (done) {
            return p;
        }
    }
    return std::nullopt;
}

/// Newton's step on the critical point's system (GuessSystemOf) at (a, b),
/// in a frame about B's normal there; nothing where it cannot be formed.
[[nodiscard]] std::optional<std::array<double, 4>> TangencyStep(const Atlas& onA, const Point2& a,
                                                                const Atlas& onB, const Point2& b)
{
    const std::optional<Jet> ja = JetOn(onA, a);
    const std::optional<Jet> jb = JetOn(onB, b);
    const std::optional<NodeFrame> f =
        jb ? FrameAbout(MiddleVec(CrossOf(jb->Pu, jb->Pv))) : std::nullopt;
    if (!ja || !f) {
        return std::nullopt;
    }
    const GuessSystem g = GuessSystemOf(*ja, *jb, MiddleVec(f->E1), MiddleVec(f->E2));
    const std::optional<DoubleMatrix<4>> inverse = Inverted<4>(g.J);
    if (!inverse) {
        return std::nullopt;
    }
    std::array<double, 4> step{};
    for (std::size_t r = 0; r < 4; ++r) {
        for (std::size_t c = 0; c < 4; ++c) {
            step[r] -= (*inverse)[r][c] * g.F[c];
        }
    }
    return step;
}

/// A common tangency of the two surfaces near the pair, by Newton's method
/// on the critical point's system (GuessSystemOf) across both atlases, from
/// the cells' middles; nothing unless it converges.
[[nodiscard]] std::optional<std::array<Point2, 2>> TangencyNear(const PatchPair& pair,
                                                                const Atlas& onA, const Atlas& onB)
{
    Point2 a{Midpoint(pair.A.Parameters.X), Midpoint(pair.A.Parameters.Y)};
    Point2 b{Midpoint(pair.B.Parameters.X), Midpoint(pair.B.Parameters.Y)};
    const std::array<double, 4> widths{Width(pair.A.Parameters.X), Width(pair.A.Parameters.Y),
                                       Width(pair.B.Parameters.X), Width(pair.B.Parameters.Y)};
    const std::array<double, 4> domains{Width(onA.Searched.X), Width(onA.Searched.Y),
                                        Width(onB.Searched.X), Width(onB.Searched.Y)};
    for (int k = 0; k < TouchGuessLimit; ++k) {
        const std::optional<std::array<double, 4>> step = TangencyStep(onA, a, onB, b);
        if (!step) {
            return std::nullopt;
        }
        double scale = 1.0;
        for (std::size_t r = 0; r < 4; ++r) {
            scale = std::max(scale, std::abs((*step)[r]) / widths[r]);
        }
        const std::optional<Point2> na =
            Into(onA, Point2{a.X + (*step)[0] / scale, a.Y + (*step)[1] / scale}, true);
        const std::optional<Point2> nb =
            Into(onB, Point2{b.X + (*step)[2] / scale, b.Y + (*step)[3] / scale}, true);
        if (!na || !nb) {
            return std::nullopt;
        }
        const bool done = scale == 1.0 && std::ranges::all_of(std::array{0, 1, 2, 3}, [&](int r) {
                              const auto i = static_cast<std::size_t>(r);
                              return std::abs((*step)[i]) <= 0x1p-40 * domains[i];
                          });
        a = *na;
        b = *nb;
        if (done) {
            return std::array{a, b};
        }
    }
    return std::nullopt;
}

// --- The touch ---------------------------------------------------------------

/// One surface's end of a guessed touch: its parameters, and its pole when
/// the touch is at one.
struct TouchEnd {
    Point2 At;
    std::optional<Pole> OnPole;
};

/// A surface's point at its end of the touch, in doubles.
[[nodiscard]] std::optional<Vec3> PointOf(const Atlas& atlas, const TouchEnd& end)
{
    if (end.OnPole) {
        return end.OnPole->Point;
    }
    const std::optional<Jet> j = JetOn(atlas, end.At);
    return j ? std::optional<Vec3>{MiddleVec(j->P)} : std::nullopt;
}

/// A direction in a pole's side, a fraction along it.
[[nodiscard]] Point2 AlongPole(const Atlas& atlas, const Pole& pole, const double fraction)
{
    const Interval& along = pole.Side.AcrossU ? atlas.Searched.Y : atlas.Searched.X;
    const double s = along.GetLower() + fraction * Width(along);
    return pole.Side.AcrossU ? Point2{pole.Side.At, s} : Point2{s, pole.Side.At};
}

/// The partial across a pole's side at a point of it: a tangent of the
/// surface at the pole.
[[nodiscard]] std::optional<Vec3> TangentAtPole(const Atlas& atlas, const Pole& pole,
                                                const double fraction)
{
    const std::optional<Jet> j = JetOn(atlas, AlongPole(atlas, pole, fraction));
    return j ? std::optional<Vec3>{MiddleVec(pole.Side.AcrossU ? j->Pu : j->Pv)} : std::nullopt;
}

/// A surface's normal at its end of the touch, in doubles: at a pole, the
/// cross product of two of its tangents a quarter of the side apart.
[[nodiscard]] std::optional<Vec3> NormalAtEnd(const Atlas& atlas, const TouchEnd& end)
{
    if (end.OnPole) {
        const std::optional<Vec3> a = TangentAtPole(atlas, *end.OnPole, 0.125);
        const std::optional<Vec3> b = TangentAtPole(atlas, *end.OnPole, 0.375);
        return a && b ? std::optional<Vec3>{Cross(*a, *b)} : std::nullopt;
    }
    const std::optional<Jet> j = JetOn(atlas, end.At);
    return j ? std::optional<Vec3>{MiddleVec(CrossOf(j->Pu, j->Pv))} : std::nullopt;
}

/// The frame's three unit vectors, in doubles.
struct FrameVectors {
    Vec3 E1;
    Vec3 E2;
    Vec3 N;
};

/// Parameters about `radius` in space from a pole, a fraction along its
/// side, or nothing.
[[nodiscard]] std::optional<Point2> NearPole(const Atlas& atlas, const Pole& pole,
                                             const double fraction, const double radius)
{
    const std::optional<Vec3> t = TangentAtPole(atlas, pole, fraction);
    const double speed = t ? Length(*t) : 0.0;
    if (!(speed > 0.0)) {
        return std::nullopt;
    }
    const Interval& across = pole.Side.AcrossU ? atlas.Searched.X : atlas.Searched.Y;
    const double inward = pole.Side.At == across.GetUpper() ? -1.0 : 1.0;
    Point2 q = AlongPole(atlas, pole, fraction);
    (pole.Side.AcrossU ? q.X : q.Y) += inward * radius / speed;
    return Into(atlas, q, false);
}

/// Parameters about `radius` in space from regular ones, along a direction
/// of the parameters scaled by the partials' lengths, or nothing.
[[nodiscard]] std::optional<Point2> NearPoint(const Atlas& atlas, const Point2& at,
                                              const double angle, const double radius)
{
    const std::optional<Jet> j = JetOn(atlas, at);
    const double su = j ? Length(MiddleVec(j->Pu)) : 0.0;
    const double sv = j ? Length(MiddleVec(j->Pv)) : 0.0;
    if (!(su > 0.0) || !(sv > 0.0)) {
        return std::nullopt;
    }
    return Into(atlas,
                Point2{at.X + radius * std::cos(angle) / su, at.Y + radius * std::sin(angle) / sv},
                false);
}

/// Points of a surface about its end of the touch, about `radius` from it
/// in space: eight directions of its parameters, or eight places along a
/// pole's side.
[[nodiscard]] std::vector<Vec3> PointsAbout(const Atlas& atlas, const TouchEnd& end,
                                            const double radius)
{
    std::vector<Vec3> points;
    for (int k = 0; k < 8; ++k) {
        const std::optional<Point2> p =
            end.OnPole ? NearPole(atlas, *end.OnPole, (k + 0.5) / 8.0, radius)
                       : NearPoint(atlas, end.At, k * std::numbers::pi / 4.0, radius);
        const std::optional<Jet> j = p ? JetOn(atlas, *p) : std::nullopt;
        if (j) {
            points.push_back(MiddleVec(j->P));
        }
    }
    return points;
}

/// The least and greatest of 2 z / r^2 over points about a surface's end,
/// in the frame about its own point there: its normal curvatures along n,
/// guessed.
[[nodiscard]] std::optional<std::array<double, 2>>
CurvaturesAbout(const Atlas& atlas, const TouchEnd& end, const Vec3& own, const FrameVectors& f,
                const double radius)
{
    std::array<double, 2> range{Infinity, -Infinity};
    int count = 0;
    for (const Vec3& x : PointsAbout(atlas, end, radius)) {
        const Vec3 d = x - own;
        const double a = Dot(f.E1, d);
        const double b = Dot(f.E2, d);
        const double r2 = a * a + b * b;
        if (!(r2 > 0.0)) {
            continue;
        }
        const double k = 2.0 * Dot(f.N, d) / r2;
        range = {std::min(range[0], k), std::max(range[1], k)};
        ++count;
    }
    return count >= 4 && std::isfinite(range[0]) && std::isfinite(range[1])
               ? std::optional<std::array<double, 2>>{range}
               : std::nullopt;
}

/// Which surface is S, and the curvatures guessed of both along n: S's
/// least and C's greatest.
struct Bending {
    bool SIsA;
    double LeastOfS;
    double MostOfC;
};

/// The bending guessed from points of both surfaces about `radius` from
/// their ends; nothing unless one bends more than the other everywhere.
[[nodiscard]] std::optional<Bending> BendingAbout(const Atlas& onA, const TouchEnd& a,
                                                  const Vec3& pa, const Atlas& onB,
                                                  const TouchEnd& b, const Vec3& pb,
                                                  const FrameVectors& f, const double radius)
{
    const auto ka = CurvaturesAbout(onA, a, pa, f, radius);
    const auto kb = ka ? CurvaturesAbout(onB, b, pb, f, radius) : std::nullopt;
    if (!kb) {
        return std::nullopt;
    }
    const double size =
        std::max({std::abs((*ka)[0]), std::abs((*ka)[1]), std::abs((*kb)[0]), std::abs((*kb)[1])});
    const double margin = 0x1p-16 * size;
    if ((*ka)[0] - (*kb)[1] > margin) {
        return Bending{true, (*ka)[0], (*kb)[1]};
    }
    if ((*kb)[0] - (*ka)[1] > margin) {
        return Bending{false, (*kb)[0], (*ka)[1]};
    }
    return std::nullopt;
}

/// The frame's rows orthonormal within 2^-40, so that a point's distance
/// from X0 is at most (1 + 2^-38) times the length of its coordinates.
[[nodiscard]] bool NearlyOrthonormal(const NodeFrame& f)
{
    const std::array<const Bounds*, 3> rows{&f.E1, &f.E2, &f.N};
    for (std::size_t i = 0; i < 3; ++i) {
        for (std::size_t k = 0; k < 3; ++k) {
            const Interval g = DotOf(*rows.at(i), *rows.at(k)) - Interval{i == k ? 1.0 : 0.0};
            if (!(std::max(std::abs(g.GetLower()), std::abs(g.GetUpper())) <= 0x1p-40)) {
                return false;
            }
        }
    }
    return true;
}

/// A frame about a normal, its rows proved orthonormal within 2^-40.
[[nodiscard]] std::optional<NodeFrame> OrthonormalFrame(const Vec3& normal)
{
    const std::optional<NodeFrame> frame = FrameAbout(normal);
    return frame && NearlyOrthonormal(*frame) ? frame : std::nullopt;
}

/// A net in the frame's coordinates about c: each homogeneous pole moved by
/// -c and taken to (e1 . X, e2 . X, n . X), enclosed.
[[nodiscard]] Net FramedNet(const Net& net, const NodeFrame& f, const Point3& c)
{
    Net framed = MovedNet(net, c);
    for (HPoint& h : framed.Poles) {
        const Bounds xyz{h.X, h.Y, h.Z};
        h = {DotOf(f.E1, xyz), DotOf(f.E2, xyz), DotOf(f.N, xyz), h.W};
    }
    return framed;
}

/// The least of f over every piece of a side, or nothing where a bound
/// fails.
[[nodiscard]] std::optional<double> SideBound(const TouchSide& side, const NodeFrame& f,
                                              const Point3& origin, const Paraboloid& q)
{
    double least = Infinity;
    for (std::size_t i = 0; i < side.Pieces.size(); ++i) {
        const Patch& piece = side.Pieces[i];
        const Patch& from = *side.Sources[i];
        const Patch local = MakePatch(piece.Parameters, FramedNet(piece.Poles, f, origin));
        const Patch framed = MakePatch(from.Parameters, FramedNet(from.Poles, f, origin));
        const SecondNets nets = SecondNetsOf(framed);
        const std::optional<double> bound =
            PieceBound(local, {framed, nets}, q, side.Bases[i], PieceHalvings);
        if (!bound) {
            return std::nullopt;
        }
        least = std::min(least, *bound);
    }
    return least;
}

/// How far from X0 a common point of the regions can lie, by facts 1 and 2
/// with the bounds m_S and m_C: zero where they share none.
[[nodiscard]] double CommonReach(const double ms, const double mc, const double k1, const double k2)
{
    const Interval delta = -(Interval{ms} + Interval{mc});
    if (delta.GetUpper() < 0.0) {
        return 0.0;
    }
    const Interval apart = Interval{k1} - Interval{k2};
    if (!(apart.GetLower() > 0.0)) {
        return Infinity;
    }
    const Interval r2{
        0.0, (Interval{2.0} * Interval{delta.GetUpper()} / Interval{apart.GetLower()}).GetUpper()};
    const Interval half = Interval{0.5} * r2;
    const Interval low = Interval{ms} + Interval{std::min(0.0, k1)} * half;
    const Interval high = -Interval{mc} + Interval{std::max(0.0, k2)} * half;
    const double z = std::max(std::abs(low.GetLower()), std::abs(high.GetUpper()));
    const Interval length = Sqrt(r2 + Squared(Interval{z}));
    return (length * Interval{1.0 + 0x1p-30}).GetUpper();
}

/// The regions of both surfaces, A's first.
struct TouchRegions {
    TouchSide OnA;
    TouchSide OnB;
};

/// A surface's region about its end, reaching `radius` in space.
[[nodiscard]] std::optional<TouchSide> RegionOf(const Atlas& atlas, const TouchEnd& end,
                                                const double radius)
{
    if (end.OnPole) {
        const std::optional<Vec3> t = TangentAtPole(atlas, *end.OnPole, 0.5);
        const double speed = t ? Length(*t) : 0.0;
        return speed > 0.0 ? RegionAtPole(atlas, *end.OnPole, radius / speed) : std::nullopt;
    }
    const std::optional<Jet> j = JetOn(atlas, end.At);
    const double su = j ? Length(MiddleVec(j->Pu)) : 0.0;
    const double sv = j ? Length(MiddleVec(j->Pv)) : 0.0;
    if (!(su > 0.0) || !(sv > 0.0)) {
        return std::nullopt;
    }
    return RegionAbout(atlas, end.At, radius / su, radius / sv);
}

/// Whether some box of one list shares area with some of another.
[[nodiscard]] bool SharesAreaWith(const std::vector<Box2>& a, const std::vector<Box2>& b)
{
    return std::ranges::any_of(a, [&](const Box2& x) {
        return std::ranges::any_of(b, [&](const Box2& y) { return HasAreaOverlap(x, y); });
    });
}

/// Whether nothing found so far lies in the regions: no arc of a pair of
/// patches and no settled region shares area with them on both surfaces.
[[nodiscard]] bool NothingFoundAcross(const TouchRegions& r, const Findings& found)
{
    const bool arc = std::ranges::any_of(found.Arcs, [&](const Arc& a) {
        return SharesAreaWith(r.OnA.Boxes, {a.BoxA}) && SharesAreaWith(r.OnB.Boxes, {a.BoxB});
    });
    const bool region = std::ranges::any_of(found.Regions, [&](const NodeRegion& n) {
        return SharesAreaWith(r.OnA.Boxes, n.OnA) && SharesAreaWith(r.OnB.Boxes, n.OnB);
    });
    return !arc && !region;
}

/// A guessed touch, its ends on A and B.
struct TouchGuessAcross {
    TouchEnd OnA;
    TouchEnd OnB;
};

/// Everything about a guessed touch that the proof is laid on.
struct TouchLayout {
    NodeFrame Frame;
    Point3 Origin;
    Bending Bend;
    TouchRegions Regions;
    double Gap;
};

/// How far apart the surfaces' points at the touch can be, enclosed, plus
/// how far the origin, A's point in doubles, can be from A's.
[[nodiscard]] std::optional<double> GapOf(const SearchSettings& s, const TouchGuessAcross& g,
                                          const Point3& origin)
{
    const auto at = [](const Atlas& atlas, const Point2& p) -> std::optional<Bounds> {
        const Patch* holding = Holding(atlas, Box2{Interval{p.X}, Interval{p.Y}});
        if (holding == nullptr) {
            return std::nullopt;
        }
        const Bounds b = XyzOver(*holding, Interval{p.X}, Interval{p.Y});
        return AllBounded(b) ? std::optional<Bounds>{b} : std::nullopt;
    };
    const std::optional<Bounds> a = at(*s.OnA, g.OnA.At);
    const std::optional<Bounds> b = a ? at(*s.OnB, g.OnB.At) : std::nullopt;
    if (!b) {
        return std::nullopt;
    }
    const double apart = DistanceBetween(MinusOf(*a, *b)).GetUpper();
    const double off = DistanceBetween(MovedBounds(*a, origin)).GetUpper();
    return Finite((Interval{apart} + Interval{off}).GetUpper());
}

/// The bending, guessed at a quarter of the pair's cells, then again
/// within the region it gives; and how far the regions reach in space:
/// one and a half times as far as the surfaces need to part by
/// TouchTolerances tolerances.
[[nodiscard]] std::optional<std::pair<Bending, double>>
GuessedBending(const PatchPair& pair, const SearchSettings& s, const TouchGuessAcross& g,
               const Vec3& pa, const Vec3& pb, const FrameVectors& f)
{
    double radius = 0.25 * std::min(LargestWidth(pair.A.Extent), LargestWidth(pair.B.Extent));
    std::optional<Bending> bend;
    for (int pass = 0; pass < 2; ++pass) {
        bend = BendingAbout(*s.OnA, g.OnA, pa, *s.OnB, g.OnB, pb, f, radius);
        if (!bend) {
            return std::nullopt;
        }
        radius =
            0.5 * std::sqrt(2.0 * TouchTolerances * s.Tolerance / (bend->LeastOfS - bend->MostOfC));
    }
    return std::pair{*bend, 3.0 * radius};
}

/// Both surfaces' regions about their ends, reaching `reach` in space.
[[nodiscard]] std::optional<TouchRegions> RegionsOf(const SearchSettings& s,
                                                    const TouchGuessAcross& g, const double reach)
{
    std::optional<TouchSide> onA = RegionOf(*s.OnA, g.OnA, reach);
    std::optional<TouchSide> onB = onA ? RegionOf(*s.OnB, g.OnB, reach) : std::nullopt;
    if (!onB) {
        return std::nullopt;
    }
    return TouchRegions{std::move(*onA), std::move(*onB)};
}

/// The normal the frame is taken about: B's at its end, unless that is a
/// pole, else A's.
[[nodiscard]] std::optional<Vec3> TouchNormal(const SearchSettings& s, const TouchGuessAcross& g)
{
    std::optional<Vec3> normal = g.OnB.OnPole ? std::nullopt : NormalAtEnd(*s.OnB, g.OnB);
    if (!normal || !(Length(*normal) > 0.0)) {
        normal = NormalAtEnd(*s.OnA, g.OnA);
    }
    return normal && Length(*normal) > 0.0 ? normal : std::nullopt;
}

/// The frame, the bending and the regions about a guessed touch, the
/// regions reaching where the surfaces part by TouchTolerances tolerances.
[[nodiscard]] std::optional<TouchLayout> LayoutOf(const PatchPair& pair, const SearchSettings& s,
                                                  const TouchGuessAcross& g)
{
    const std::optional<Vec3> pa = PointOf(*s.OnA, g.OnA);
    const std::optional<Vec3> pb = pa ? PointOf(*s.OnB, g.OnB) : std::nullopt;
    const std::optional<Vec3> normal = pb ? TouchNormal(s, g) : std::nullopt;
    if (!normal || !(Length(*pa - *pb) <= s.Tolerance)) {
        return std::nullopt;
    }
    const std::optional<NodeFrame> frame = OrthonormalFrame(*normal);
    const Point3 origin{pa->X, pa->Y, pa->Z};
    const std::optional<double> gap = frame ? GapOf(s, g, origin) : std::nullopt;
    if (!gap || !(*gap <= s.Tolerance)) {
        return std::nullopt;
    }
    const FrameVectors f{MiddleVec(frame->E1), MiddleVec(frame->E2), MiddleVec(frame->N)};
    const std::optional<std::pair<Bending, double>> bend = GuessedBending(pair, s, g, *pa, *pb, f);
    std::optional<TouchRegions> regions = bend ? RegionsOf(s, g, bend->second) : std::nullopt;
    if (!regions) {
        return std::nullopt;
    }
    return TouchLayout{*frame, origin, bend->first, std::move(*regions), *gap};
}

/// Facts 1 and 2 on the regions, k1 and k2 a margin inside the guessed
/// curvatures, wider margins while a bound fails; the reach, or nothing.
[[nodiscard]] std::optional<double> ProvedReach(const TouchLayout& t)
{
    const TouchSide& onS = t.Bend.SIsA ? t.Regions.OnA : t.Regions.OnB;
    const TouchSide& onC = t.Bend.SIsA ? t.Regions.OnB : t.Regions.OnA;
    const double spread = t.Bend.LeastOfS - t.Bend.MostOfC;
    for (const double margin : CurvatureMargins) {
        const double k1 = t.Bend.LeastOfS - margin * spread;
        const double k2 = t.Bend.MostOfC + margin * spread;
        const std::optional<double> ms = SideBound(onS, t.Frame, t.Origin, {1.0, k1});
        const std::optional<double> mc =
            ms ? SideBound(onC, t.Frame, t.Origin, {-1.0, k2}) : std::nullopt;
        if (mc) {
            return CommonReach(*ms, *mc, k1, k2);
        }
    }
    return std::nullopt;
}

/// Whether a settled region holds the guess's parameters on both surfaces
/// already: nothing would be recorded there.
[[nodiscard]] bool SettledAt(const TouchGuessAcross& g, const Findings& found)
{
    const auto holds = [](const std::vector<Box2>& boxes, const Point2& p) {
        return std::ranges::any_of(
            boxes, [&](const Box2& b) { return Contains(b.X, p.X) && Contains(b.Y, p.Y); });
    };
    return std::ranges::any_of(found.Regions, [&](const NodeRegion& r) {
        return holds(r.OnA, g.OnA.At) && holds(r.OnB, g.OnB.At);
    });
}

/// The guessed touch proved and recorded, the pair back on the stack; false
/// where it does not hold or something was found there already.
[[nodiscard]] bool SettleGuess(const PatchPair& pair, const SearchSettings& s,
                               const TouchGuessAcross& g, Findings& found,
                               std::vector<PatchPair>& stack)
{
    if (SettledAt(g, found)) {
        return false;
    }
    const std::optional<TouchLayout> t = LayoutOf(pair, s, g);
    if (!t || !SharesAreaWith(t->Regions.OnA.Boxes, {pair.A.Parameters}) ||
        !SharesAreaWith(t->Regions.OnB.Boxes, {pair.B.Parameters}) ||
        !NothingFoundAcross(t->Regions, found)) {
        return false;
    }
    const std::optional<double> reach = ProvedReach(*t);
    // The resolution: the join is 2^-7 of it, exactly.
    if (!reach || !(*reach <= 0x1p7 * s.Join)) {
        return false;
    }
    found.Touches.push_back({t->Origin, g.OnA.At, g.OnB.At, std::max(t->Gap, *reach)});
    found.Regions.push_back({t->Regions.OnA.Boxes, t->Regions.OnB.Boxes});
    stack.push_back(pair);
    return true;
}

/// The poles of an atlas on a side of a cell, whose point lies within the
/// tolerance of a box of space.
[[nodiscard]] std::vector<Pole> PolesBy(const Atlas& atlas, const Patch& cell, const Bounds& near,
                                        const double tolerance)
{
    std::vector<Pole> poles;
    for (const bool acrossU : {true, false}) {
        for (const bool upper : {false, true}) {
            const std::optional<Pole> pole = PoleOn(atlas, acrossU, upper);
            if (!pole) {
                continue;
            }
            const Interval s = StretchOf(cell, acrossU);
            const Bounds point = Exactly(pole->Point);
            const bool onCell = (upper ? s.GetUpper() : s.GetLower()) == pole->Side.At;
            const bool close = Contains(Inflated(near[0], tolerance), point[0].GetLower()) &&
                               Contains(Inflated(near[1], tolerance), point[1].GetLower()) &&
                               Contains(Inflated(near[2], tolerance), point[2].GetLower());
            if (onCell && close) {
                poles.push_back(*pole);
            }
        }
    }
    return poles;
}

/// A pole's end of a touch, at the middle of the cell along its side.
[[nodiscard]] TouchEnd PoleEnd(const Pole& pole, const Patch& cell)
{
    const double along = Midpoint(StretchOf(cell, !pole.Side.AcrossU));
    return {pole.Side.AcrossU ? Point2{pole.Side.At, along} : Point2{along, pole.Side.At}, pole};
}

/// The guesses for a pair: at a pole of either surface on its cell, the
/// other surface's nearest point, or a pole of it; else a common tangency.
[[nodiscard]] std::vector<TouchGuessAcross> GuessesFor(const PatchPair& pair,
                                                       const SearchSettings& s)
{
    std::vector<TouchGuessAcross> guesses;
    const std::vector<Pole> onA = PolesBy(*s.OnA, pair.A, pair.B.Extent, s.Tolerance);
    const std::vector<Pole> onB = PolesBy(*s.OnB, pair.B, pair.A.Extent, s.Tolerance);
    for (const Pole& a : onA) {
        for (const Pole& b : onB) {
            if (Length(a.Point - b.Point) <= s.Tolerance) {
                guesses.push_back({PoleEnd(a, pair.A), PoleEnd(b, pair.B)});
            }
        }
    }
    const Point2 middleA{Midpoint(pair.A.Parameters.X), Midpoint(pair.A.Parameters.Y)};
    const Point2 middleB{Midpoint(pair.B.Parameters.X), Midpoint(pair.B.Parameters.Y)};
    for (const Pole& a : onA) {
        if (const std::optional<Point2> b = NearestOn(*s.OnB, middleB, a.Point)) {
            guesses.push_back({PoleEnd(a, pair.A), {*b, std::nullopt}});
        }
    }
    for (const Pole& b : onB) {
        if (const std::optional<Point2> a = NearestOn(*s.OnA, middleA, b.Point)) {
            guesses.push_back({{*a, std::nullopt}, PoleEnd(b, pair.B)});
        }
    }
    if (const auto t = TangencyNear(pair, *s.OnA, *s.OnB)) {
        guesses.push_back({{(*t)[0], std::nullopt}, {(*t)[1], std::nullopt}});
    }
    return guesses;
}

/// A pair with no advance direction that may hold an isolated touch no
/// single Bezier patch holds: on a knot line, a seam or a pole of either
/// surface. Its regions are recorded where nothing was found yet, and the
/// pair goes back on the stack to be carved by them. A zero pair tolerance
/// is never admitted.
[[nodiscard]] bool SettleTouchAcross(const PatchPair& pair, const SearchSettings& s,
                                     Findings& found, std::vector<PatchPair>& stack)
{
    if (s.OnA == nullptr || s.OnB == nullptr || !(s.Tolerance > 0.0)) {
        return false;
    }
    return std::ranges::any_of(GuessesFor(pair, s), [&](const TouchGuessAcross& g) {
        return SettleGuess(pair, s, g, found, stack);
    });
}

} // namespace
} // namespace Stereon::Detail
