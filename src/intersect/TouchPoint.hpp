// SPDX-FileCopyrightText: 2026 Onur Tuncer and Stereon contributors
// SPDX-License-Identifier: MPL-2.0
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

// An isolated touch, for the generic surface-surface intersection. Included
// once, in GenericSSI.cpp, after TangentBranch.hpp, whose helpers and those
// of "Branch points" it uses; it is a part of that unit kept in its own file.
//
// The surfaces share a tangent plane at a point and their relative second
// form there is definite: near it they part on every side. Such a point is
// settled on a pair (S, C), S's box R about it, in a frame (e1, e2, n) about
// C's normal there, by facts proved in interval arithmetic:
//
// 1. Coordinates and containment, as for a node (GenericSSI.cpp, "Branch
//    points", facts 1 and 2): the height h of S over C's graph is defined
//    on R, its zeros are the points the surfaces share there, and |h|
//    bounds how far a point of S is from C.
// 2. The critical point s* of h, isolated by Krawczyk's operator strictly
//    inside both boxes, the surfaces within the tolerance there (fact 3 of
//    a node).
// 3. Convexity. The Hessian of h, enclosed over R, is definite: h_uu
//    excludes zero and det H > 0 for every H in the enclosure. h is then
//    strictly convex (or, h_uu < 0, concave) on the convex box R, s* is its
//    only critical point there, and with lambda > 0 a lower bound on the
//    smaller eigenvalue's magnitude, sigma = sign h_uu,
//        sigma (h(s) - h(s*)) >= lambda |s - s*|^2 / 2.
//
// What follows, with h* = h(s*). If sigma h* > 0 (proved), h has no zero on
// R: the surfaces do not meet there, and are within the tolerance of each
// other at s*. If sigma h* may be zero or below, the zeros of h on R lie
// in the disc |s - s*| <= rho, rho = sqrt(2 max(0, -sigma h*) / lambda):
// every common point of the region is that close to s* in S's parameters,
// and so within |S_s| rho of S(s*) in space. The touch is reported as the
// point S(s*), its bound the larger of the gap at s* and that reach, only
// where that reach is within the resolution: a loop of the zero set any
// wider is the search's to find as a curve, never a point (a candidate for
// an event, ADR-0054; a gap within the tolerance is declared, ADR-0050).
//
// Across knot lines. Either box may reach across knot lines of its surface
// where the surface is C^1 across them: it is tiled by the pieces of the
// searched atlas (TangentPieces.hpp, PiecesOver), and every enclosure is
// the hull of the pieces', the Hessian's over every pair of a piece of S
// and one of C. TangentPieces.hpp gives the argument that facts 1 and 2
// hold with the hulls: the system of fact 2 is continuous on the boxes and
// C^1 on each product of pieces, so the mean value inclusion, and with it
// Krawczyk's operator, holds with the hull of the Jacobians; C's projection
// is one to one by the same inclusion; and h is C^1 with a Lipschitz
// gradient. Fact 3 then holds as well: along the segment from s* to any s
// of R, phi(t) = h(s* + t (s - s*)) is C^1 with phi' absolutely continuous,
// phi'(0) = 0, and phi'' lies a.e. in (s - s*)^T H (s - s*) for H in the
// hull, so sigma phi(1) - sigma phi(0) >= lambda |s - s*|^2 / 2 by
// integrating twice. The convexity inequality is all the disc argument
// uses.
//
// The search. A pair with no advance direction whose cells hold a candidate
// (Krawczyk's isolation of the critical point within the tolerance, the
// relative form definite in doubles) is centred on it. The candidate is
// looked for on the cells themselves and then, so that a critical point on
// a cell's edge, as on a knot line, lies inside the box, on the cells
// widened by their own width each way within the searched domains. S's box
// then reaches about s* as far as the surfaces need to part by
// TouchTolerances tolerances by the relative form's smaller eigenvalue,
// inside S's searched domain, and C's covers its projection inside C's;
// both are widened to a dyadic grid, and halved until the proof holds. The
// product of the two boxes is recorded as a settled region where nothing
// was found yet, and carved from the search as a node's is.
//
// Not settled, and failing closed: a touch on the boundary of a requested
// domain (no box of S strictly about it lies in the searched domain; a
// contact on a cut is a declared exclusion), or on a seam or a knot line
// across which the surface is not proved C^1 (CreasesOf); a touch at a
// singular point of a parameterization other than the collapsed edge
// GenericSSI.cpp settles (a sphere's pole against a plane); a degenerate
// relative form; a loop of the zero set wider than the resolution that the
// search cannot resolve as a curve.

namespace Stereon::Detail {
namespace {

/// How many tolerances the surfaces part by at the sides of a touch's box.
constexpr double TouchTolerances = 8.0;
/// How often a touch's boxes are halved before the candidate is left to the
/// cutting.
constexpr int TouchNarrowings = 4;

/// The Hessian's enclosure definite: h_uu of one sign and det H > 0.
[[nodiscard]] bool Definite(const Matrix2& h)
{
    const Interval det = h[0][0] * h[1][1] - h[0][1] * h[1][0];
    return ExcludesZero(h[0][0]) && det.GetLower() > 0.0;
}

/// A lower bound on the smaller eigenvalue's magnitude of every symmetric
/// matrix in a definite enclosure: det / |trace|, the product of the
/// eigenvalues over their sum.
[[nodiscard]] double SmallerEigenvalue(const Matrix2& h)
{
    const Interval det = h[0][0] * h[1][1] - h[0][1] * h[1][0];
    const Interval trace = h[0][0] + h[1][1];
    const double largest = std::max(std::abs(trace.GetLower()), std::abs(trace.GetUpper()));
    return largest > 0.0 ? (Interval{det.GetLower()} / Interval{largest}).GetLower() : 0.0;
}

/// A proved touch in the pair's own order (S, C): the point, and the bound
/// on its distance from every common point of the region and from C.
struct TouchAt {
    Seed Point;
    double Bound;
};

/// How far from S(s*) in space a common point of R can lie: |S_s| rho, rho
/// the disc's radius in parameters, |S_s| bounded by the Frobenius norm of
/// S's partials over R. Zero where sigma h* is proved positive.
[[nodiscard]] double ReachOfLoop(const Interval& height, const Matrix2& h, const Jet& overS)
{
    const double sigma = h[0][0].GetLower() > 0.0 ? 1.0 : -1.0;
    const double below = -(sigma > 0.0 ? height.GetLower() : -height.GetUpper());
    if (!(below > 0.0)) {
        return 0.0;
    }
    const double lambda = SmallerEigenvalue(h);
    if (!(lambda > 0.0)) {
        return Infinity;
    }
    const Interval rho = Sqrt(Interval{2.0} * Interval{below} / Interval{lambda});
    const Interval speed = Sqrt(DotOf(overS.Pu, overS.Pu) + DotOf(overS.Pv, overS.Pv));
    return (rho * speed).GetUpper();
}

/// The critical point of S's height over C on the tiled boxes, solved for
/// (u_S, v_S, u_C, v_C) as CriticalPoint does inside a cell: the Jacobian
/// the hull of the pieces' jets, each residual evaluated on the piece
/// holding the point.
[[nodiscard]] Isolated<4> CriticalOnPieces(const PiecePair& pp, const NodeFrame& f)
{
    const NormalJet n = NormalOf(pp.C.Over);
    const Jet& js = pp.S.Over;
    const Jet& jc = pp.C.Over;
    IntervalMatrix<4> j{};
    j[0] = {DotOf(f.E1, js.Pu), DotOf(f.E1, js.Pv), -DotOf(f.E1, jc.Pu), -DotOf(f.E1, jc.Pv)};
    j[1] = {DotOf(f.E2, js.Pu), DotOf(f.E2, js.Pv), -DotOf(f.E2, jc.Pu), -DotOf(f.E2, jc.Pv)};
    j[2] = {DotOf(js.Puu, n.N), DotOf(js.Puv, n.N), DotOf(js.Pu, n.Nu), DotOf(js.Pu, n.Nv)};
    j[3] = {DotOf(js.Puv, n.N), DotOf(js.Pvv, n.N), DotOf(js.Pv, n.Nu), DotOf(js.Pv, n.Nv)};
    const IntervalsN<4> box{pp.S.Box.X, pp.S.Box.Y, pp.C.Box.X, pp.C.Box.Y};
    return Krawczyk<4>(box, j, [&](const std::array<double, 4>& m) {
        const BoxPiece* small = PieceAt(pp.S, Point2{m[0], m[1]});
        const BoxPiece* cover = PieceAt(pp.C, Point2{m[2], m[3]});
        const std::optional<Jet> at =
            small != nullptr ? JetAt(small->P, small->Nets, Interval{m[0]}, Interval{m[1]})
                             : std::nullopt;
        const std::optional<Jet> on =
            cover != nullptr ? JetAt(cover->P, cover->Nets, Interval{m[2]}, Interval{m[3]})
                             : std::nullopt;
        if (!at || !on) {
            return Unknown4();
        }
        const Bounds r = MinusOf(at->P, on->P);
        const Bounds normal = CrossOf(on->Pu, on->Pv);
        return IntervalsN<4>{DotOf(f.E1, r), DotOf(f.E2, r), DotOf(at->Pu, normal),
                             DotOf(at->Pv, normal)};
    });
}

/// The two surfaces' points over the critical point's box, S's and C's,
/// each the hull over the pieces the box meets; nothing when one cannot be
/// enclosed.
[[nodiscard]] std::optional<std::array<Bounds, 2>> PointsOver(const PiecePair& pp,
                                                              const IntervalsN<4>& x)
{
    const std::optional<Jet> at = JetOverBox(pp.S, x[0], x[1]);
    const std::optional<Jet> on = JetOverBox(pp.C, x[2], x[3]);
    if (!at || !on) {
        return std::nullopt;
    }
    return std::array{at->P, on->P};
}

/// How far apart the surfaces can be over the critical point's box.
[[nodiscard]] Interval GapOver(const std::array<Bounds, 2>& points)
{
    return DistanceBetween(MinusOf(points[0], points[1]));
}

/// Fact 2 on the tiled boxes: the critical point isolated, strictly inside
/// both boxes, the surfaces within the tolerance there.
[[nodiscard]] std::optional<IntervalsN<4>> CriticalInside(const PiecePair& pp, const NodeFrame& f,
                                                          const double tolerance)
{
    const Isolated<4> critical = CriticalOnPieces(pp, f);
    const IntervalsN<4>& x = critical.Box;
    if (critical.Outcome != Isolation::Unique || !Inside(x[0], pp.S.Box.X) ||
        !Inside(x[1], pp.S.Box.Y) || !Inside(x[2], pp.C.Box.X) || !Inside(x[3], pp.C.Box.Y)) {
        return std::nullopt;
    }
    const std::optional<std::array<Bounds, 2>> points = PointsOver(pp, x);
    if (!points || GapOver(*points).GetUpper() > tolerance) {
        return std::nullopt;
    }
    return x;
}

/// Facts 1 to 3 on the tiled boxes (S's, C's) in a frame about `normal`,
/// and the touch's bound: nothing unless the reach of the zero set about
/// s* is within the resolution.
[[nodiscard]] std::optional<TouchAt> ProvedTouch(const PiecePair& pp, const Vec3& normal,
                                                 const SearchSettings& s)
{
    const std::optional<NodeFrame> frame = FrameAbout(normal);
    if (!frame) {
        return std::nullopt;
    }
    const std::optional<IntervalsN<4>> x = CriticalInside(pp, *frame, s.Tolerance);
    const std::optional<Matrix2> hessian =
        x && PiecesCovered(pp, *frame) ? PiecesHessian(pp, *frame) : std::nullopt;
    if (!hessian || !Definite(*hessian)) {
        return std::nullopt;
    }
    const std::optional<std::array<Bounds, 2>> points = PointsOver(pp, *x);
    if (!points) {
        return std::nullopt;
    }
    const Interval height = DotOf(frame->N, MinusOf((*points)[0], (*points)[1]));
    const double reach = ReachOfLoop(height, *hessian, pp.S.Over);
    // The resolution: the join is 2^-7 of it, exactly.
    if (!(reach <= 0x1p7 * s.Join)) {
        return std::nullopt;
    }
    const std::array<double, 4> m = MidpointsOf<4>(*x);
    const double gap = GapOver(*points).GetUpper();
    return TouchAt{{Middle((*points)[0]), Point2{m[0], m[1]}, Point2{m[2], m[3]}},
                   std::max(gap, reach)};
}

/// Where a pair (small, cover) may hold a touch: a critical point isolated
/// within the tolerance, its relative form definite in doubles. The point's
/// parameters and the form, or nothing. A guess.
struct TouchGuess {
    Point2 OnS;
    Point2 OnC;
    Form2 Relative;
};

/// S's and C's boxes tiled by their atlases' pieces, or nothing (a box
/// outside the searched domain or across a crease, TangentPieces.hpp).
[[nodiscard]] std::optional<PiecePair> TouchPieces(const Atlas& onS, const Atlas& onC,
                                                   const ValleyBoxes& boxes)
{
    std::optional<TiledBox> small = PiecesOver(onS, boxes.OnS);
    std::optional<TiledBox> cover = small ? PiecesOver(onC, boxes.OnC) : std::nullopt;
    if (!cover) {
        return std::nullopt;
    }
    return PiecePair{std::move(*small), std::move(*cover)};
}

/// The critical point isolated on the tiled boxes within the tolerance, its
/// middle in (u_S, v_S, u_C, v_C), or nothing. A guess.
[[nodiscard]] std::optional<std::array<double, 4>> CriticalMiddle(const PiecePair& pp,
                                                                  const double tolerance)
{
    const std::optional<NodeFrame> frame =
        FrameAbout(MiddleVec(CrossOf(pp.C.Over.Pu, pp.C.Over.Pv)));
    if (!frame) {
        return std::nullopt;
    }
    const Isolated<4> critical = CriticalOnPieces(pp, *frame);
    const std::optional<std::array<Bounds, 2>> points =
        critical.Outcome == Isolation::Unique ? PointsOver(pp, critical.Box) : std::nullopt;
    if (!points || GapOver(*points).GetUpper() > tolerance) {
        return std::nullopt;
    }
    return MidpointsOf<4>(critical.Box);
}

/// The relative form at a point of the tiled boxes, on the pieces holding
/// it, where it is definite in doubles: the guess, or nothing.
[[nodiscard]] std::optional<TouchGuess> DefiniteAt(const PiecePair& pp,
                                                   const std::array<double, 4>& m)
{
    const BoxPiece* small = PieceAt(pp.S, Point2{m[0], m[1]});
    const BoxPiece* cover = PieceAt(pp.C, Point2{m[2], m[3]});
    if (small == nullptr || cover == nullptr) {
        return std::nullopt;
    }
    const Vec3 normal = NormalAt(cover->P, cover->Nets, m[2], m[3]);
    if (!(Length(normal) > 0.0)) {
        return std::nullopt;
    }
    const Vec3 n = Normalized(normal);
    const std::optional<LocalForm> onS = FormAt(small->P, small->Nets, m[0], m[1], n);
    const std::optional<LocalForm> onC = FormAt(cover->P, cover->Nets, m[2], m[3], n);
    if (!onS || !onC || FormSign(*onS, *onC) <= 0) {
        return std::nullopt;
    }
    const std::optional<Form2> relative = RelativeForm(*onS, *onC);
    if (!relative) {
        return std::nullopt;
    }
    return TouchGuess{Point2{m[0], m[1]}, Point2{m[2], m[3]}, *relative};
}

/// The candidate on the tiled boxes, or nothing. A guess: the critical
/// point isolated within the tolerance, the relative form at its middle
/// definite in doubles.
[[nodiscard]] std::optional<TouchGuess> GuessOn(const PiecePair& pp, const double tolerance)
{
    const std::optional<std::array<double, 4>> m = CriticalMiddle(pp, tolerance);
    return m ? DefiniteAt(pp, *m) : std::nullopt;
}

/// A stretch met with the searched one and snapped to its dyadic grid, or
/// nothing where they do not meet: a cell the search should not hold is
/// left to fail closed, never a contract violation.
[[nodiscard]] std::optional<Interval> SnappedInto(const Interval& x, const Interval& in)
{
    const Interval met = Intersection(x, in);
    if (met.IsEmpty()) {
        return std::nullopt;
    }
    return Snapped(met, in);
}

/// A box of S's parameters about a point, `r` either way, inside the
/// searched domain, or nothing where the point is outside it.
[[nodiscard]] std::optional<Box2> BoxAbout(const Point2& at, const double r, const Box2& within)
{
    const std::optional<Interval> x = SnappedInto(Interval{at.X - r, at.X + r}, within.X);
    const std::optional<Interval> y = SnappedInto(Interval{at.Y - r, at.Y + r}, within.Y);
    if (!x || !y) {
        return std::nullopt;
    }
    return Box2{*x, *y};
}

/// A cell widened by its own width each way, within the searched domain,
/// on a dyadic grid: a critical point on the cell's edge, as on a knot
/// line, then lies inside the box. Nothing where the cell is outside the
/// searched domain.
[[nodiscard]] std::optional<Box2> Widened(const Box2& cell, const Box2& within)
{
    const std::optional<Interval> x = SnappedInto(Inflated(cell.X, Width(cell.X)), within.X);
    const std::optional<Interval> y = SnappedInto(Inflated(cell.Y, Width(cell.Y)), within.Y);
    if (!x || !y) {
        return std::nullopt;
    }
    return Box2{*x, *y};
}

/// The candidate in the pair's cells (S's, C's), or in the cells widened,
/// or nothing.
[[nodiscard]] std::optional<TouchGuess> TouchCandidate(const PatchPair& oriented, const Atlas& onS,
                                                       const Atlas& onC, const SearchSettings& s)
{
    const Box2& cellS = oriented.A.Parameters;
    const Box2& cellC = oriented.B.Parameters;
    const std::optional<Box2> wideS = Widened(cellS, onS.Searched);
    const std::optional<Box2> wideC = Widened(cellC, onC.Searched);
    for (const bool widened : {false, true}) {
        if (widened && (!wideS || !wideC)) {
            break;
        }
        const ValleyBoxes boxes = widened ? ValleyBoxes{*wideS, *wideC} : ValleyBoxes{cellS, cellC};
        const std::optional<PiecePair> pp = TouchPieces(onS, onC, boxes);
        if (const std::optional<TouchGuess> g = pp ? GuessOn(*pp, s.Tolerance) : std::nullopt) {
            return g;
        }
    }
    return std::nullopt;
}

/// The half-width of S's box about a touch, in its parameters: where the
/// surfaces part by TouchTolerances tolerances, by the relative form's
/// smaller eigenvalue.
[[nodiscard]] std::optional<double> TouchRadius(const Form2& m, const double tolerance)
{
    const double mean = 0.5 * (m[0] + m[2]);
    const double spread = std::hypot(0.5 * (m[0] - m[2]), m[1]);
    const double smaller = std::min(std::abs(mean - spread), std::abs(mean + spread));
    if (!(smaller > 0.0) || !std::isfinite(smaller)) {
        return std::nullopt;
    }
    return std::sqrt(2.0 * TouchTolerances * tolerance / smaller);
}

/// The boxes of a touch: S's about s*, `r` either way, and C's covering its
/// projection, by the projections' Jacobians at the point, each inside its
/// searched domain and widened to a dyadic grid; nothing when s* is not
/// strictly inside S's.
[[nodiscard]] std::optional<ValleyBoxes> TouchBoxes(AtlasNets& nS, AtlasNets& nC,
                                                    const TouchGuess& g, const double r)
{
    const std::optional<Box2> about = BoxAbout(g.OnS, r, nS.Of.Searched);
    const std::optional<Jet> s = about ? JetAtPoint(nS, g.OnS) : std::nullopt;
    const std::optional<Jet> c = s ? JetAtPoint(nC, g.OnC) : std::nullopt;
    if (!c) {
        return std::nullopt;
    }
    const Box2& onS = *about;
    const std::array<double, 2> margins = Margins(g.OnS, onS);
    if (!(std::min(margins[0], margins[1]) > 0.0)) {
        return std::nullopt;
    }
    // C's parameters per unit of S's: the least-squares map C_s = J^+ S_s,
    // in C's metric, at the point.
    const Vec3 cu = MiddleVec(c->Pu);
    const Vec3 cv = MiddleVec(c->Pv);
    const double e = Dot(cu, cu);
    const double f = Dot(cu, cv);
    const double gg = Dot(cv, cv);
    const double det = e * gg - f * f;
    if (!(det > 0.0)) {
        return std::nullopt;
    }
    const auto toC = [&](const Vec3& t, const double by) {
        const double x = Dot(t, cu);
        const double y = Dot(t, cv);
        return std::array{std::abs((gg * x - f * y) / det) * by,
                          std::abs((e * y - f * x) / det) * by};
    };
    const std::array<double, 2> du = toC(MiddleVec(s->Pu), Width(onS.X));
    const std::array<double, 2> dv = toC(MiddleVec(s->Pv), Width(onS.Y));
    const Box2& cover = nC.Of.Searched;
    const std::optional<Interval> cx =
        SnappedInto(Inflated(Interval{g.OnC.X}, du[0] + dv[0]), cover.X);
    const std::optional<Interval> cy =
        SnappedInto(Inflated(Interval{g.OnC.Y}, du[1] + dv[1]), cover.Y);
    if (!cx || !cy) {
        return std::nullopt;
    }
    return ValleyBoxes{onS, Box2{*cx, *cy}};
}

/// A touch proved on the boxes about a candidate, halved until it holds;
/// the boxes and the touch, or nothing.
struct SettledTouch {
    ValleyBoxes Boxes;
    TouchAt Touch;
};

/// The touch about a candidate on the searched atlases, or nothing.
[[nodiscard]] std::optional<SettledTouch> TouchAround(AtlasNets& nS, AtlasNets& nC,
                                                      const TouchGuess& g, const SearchSettings& s)
{
    const std::optional<double> radius = TouchRadius(g.Relative, s.Tolerance);
    const std::optional<PatchAtPoint> foot = radius ? PatchAt(nC, g.OnC) : std::nullopt;
    if (!foot) {
        return std::nullopt;
    }
    const Vec3 normal = NormalAt(*foot->P, *foot->Nets, g.OnC.X, g.OnC.Y);
    for (int k = 0; k < TouchNarrowings; ++k) {
        const std::optional<ValleyBoxes> boxes = TouchBoxes(nS, nC, g, std::ldexp(*radius, -k));
        const std::optional<PiecePair> pp =
            boxes ? TouchPieces(nS.Of, nC.Of, *boxes) : std::nullopt;
        if (!pp) {
            continue;
        }
        if (const std::optional<TouchAt> touch = ProvedTouch(*pp, normal, s)) {
            return SettledTouch{*boxes, *touch};
        }
    }
    return std::nullopt;
}

/// The touch and its region into the findings, in the order (A, B).
void RecordTouch(const SettledTouch& t, const bool smallIsA, Findings& found)
{
    const Seed point = smallIsA ? t.Touch.Point : Swapped(t.Touch.Point);
    found.Touches.push_back({point.Position, point.OnA, point.OnB, t.Touch.Bound});
    const Box2& onA = smallIsA ? t.Boxes.OnS : t.Boxes.OnC;
    const Box2& onB = smallIsA ? t.Boxes.OnC : t.Boxes.OnS;
    found.Regions.push_back({{onA}, {onB}});
}

/// A touch of the pair, S the surface of A when smallIsA, or nothing.
[[nodiscard]] std::optional<SettledTouch> TouchOf(const PatchPair& pair, const SearchSettings& s,
                                                  const bool smallIsA)
{
    const PatchPair oriented = smallIsA ? pair : PatchPair{pair.B, pair.A};
    AtlasNets nS = NetsFor(smallIsA ? *s.OnA : *s.OnB);
    AtlasNets nC = NetsFor(smallIsA ? *s.OnB : *s.OnA);
    const std::optional<TouchGuess> guess = TouchCandidate(oriented, nS.Of, nC.Of, s);
    return guess ? TouchAround(nS, nC, *guess, s) : std::nullopt;
}

/// A pair with no advance direction that may hold an isolated touch, either
/// surface taken as S: the touch proved on boxes about it in the searched
/// atlases, across knot lines where the surfaces are C^1, and recorded where
/// nothing was found yet. The pair goes back on the stack, to be carved by the region.
[[nodiscard]] bool SettleTouchPoint(const PatchPair& pair, const SearchSettings& s, Findings& found,
                                    std::vector<PatchPair>& stack)
{
    if (s.OnA == nullptr || s.OnB == nullptr) {
        return false;
    }
    for (const bool smallIsA : {true, false}) {
        const std::optional<SettledTouch> touch = TouchOf(pair, s, smallIsA);
        if (touch && NothingFoundIn(smallIsA ? touch->Boxes.OnS : touch->Boxes.OnC,
                                    smallIsA ? touch->Boxes.OnC : touch->Boxes.OnS, found)) {
            RecordTouch(*touch, smallIsA, found);
            stack.push_back(pair);
            return true;
        }
    }
    return false;
}

} // namespace
} // namespace Stereon::Detail
