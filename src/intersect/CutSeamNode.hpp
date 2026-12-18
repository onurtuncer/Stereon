// SPDX-FileCopyrightText: 2026 Onur Tuncer and Stereon contributors
// SPDX-License-Identifier: MPL-2.0
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

// A transverse node on a cut of the requested domain that is also on a knot
// line or seam of either surface, for the generic surface-surface
// intersection. Included once, in GenericSSI.cpp, after NodeOnCut.hpp; it
// joins the proof on charts across knot lines and seams (SeamNode.hpp) to
// the continuation past a cut (NodeOnCut.hpp), and is a part of that unit
// kept in its own file.
//
// Neither proof settles such a node alone. Inside one cell (NodeOnCut.hpp)
// no cell of the other surface holds it, or S's cell ends on a knot line
// through it; on charts (SeamNode.hpp) there is nothing to chart across a
// cut. Here S's chart is laid as SeamNode.hpp lays it, but across a side of
// S's patch that is a cut of the searched domain, the span beyond is S's own
// patch continued past the cut (ContinuedTo): the same polynomial, or
// homogeneous net, as NodeOnCut.hpp continues a cell, a surface the proof
// may use though the result may not. Only a cut the request makes is
// charted across: an end of a chart that is not proved closed, such as a
// seam open in the doubles, is left to NodeOnCut.hpp and fails closed where
// a knot line or seam meets it. C's chart is laid as before, across knot
// lines and seams only; a node on cuts of both surfaces still fails closed.
//
// Facts 1 to 6 of SeamNode.hpp then hold on the two charts as written:
// they ask only that each chart's pieces tile its box about a corner they
// share, continuous across the sides they share. The continued piece meets
// the piece it continues along the cut exactly, as the same net. So the
// zero set of h over R less D is four arcs, one per sector, each from D's
// boundary to one of four ends on R's boundary, Q strictly monotone along
// it, and S within the tolerance of C over D.
//
// 7. The cut keeps clear. The cut runs through S's corner along the chart,
//    a line of R. By fact 3, integrated along the segment from the corner
//    as fact 5 integrates along a ray, h on it lies in the model
//        h(c_S) + G . x + x^T H x / 2,
//    which is proved to exclude zero on every piece of the line outside D.
//
// What follows, as for NodeOnCut.hpp. No arc crosses the cut outside D, so
// each arc lies, outside D, on the side of its end: the arcs whose ends lie
// in the searched domain are the intersection there outside D, and those
// whose ends lie past the cut never enter it outside D. The corner lies on
// the cut, so the node needs no clamping. The arcs ending in the searched
// domain are reported from the node, each on the real pieces its end lies
// on; the region settled is the real pieces of S's chart and C's whole
// chart, carved from the search as a seam node's is.

#pragma once

namespace Stereon::Detail {
namespace {

/// S's chart about a corner on a cut: the chart, and for each direction
/// whether its span beyond the corner is S continued past a cut.
struct CutChart {
    Chart Of;
    std::array<bool, 2> Continued{};
};

/// The two spans meeting on a cut side of S's patch: its own, a fraction of
/// it, and beyond the cut a span as wide as SpansAcross lays beyond a knot
/// line, labelled as itself.
[[nodiscard]] std::optional<Spans> SpansPastCut(const Interval& stretch, const bool upper,
                                                const double factor)
{
    const double c = upper ? stretch.GetUpper() : stretch.GetLower();
    const double w = factor * Width(stretch);
    const double wn = Shorter * w;
    const std::optional<Interval> own = upper ? Ordered(c - w, c) : Ordered(c, c + w);
    const std::optional<Interval> past = upper ? Ordered(c, c + wn) : Ordered(c - wn, c);
    if (!own || !past) {
        return std::nullopt;
    }
    const Span mine{*own, *own};
    const Span theirs{*past, *past};
    return Spans{upper ? std::vector<Span>{mine, theirs} : std::vector<Span>{theirs, mine}, c};
}

/// The spans along one direction for a candidate in the patch that found
/// it, as SpansAlong lays them, and on a cut side of the searched domain
/// the spans past the cut; whether they are those.
struct CutSpans {
    Spans Of;
    bool Continued;
};

/// Whether a side of the searched domain is a cut the request makes, inside
/// the surface's own domain. An end of a chart not proved closed, such as a
/// seam open in the doubles, is not one: it stays refused
/// (GenericSSINodeTests.cpp).
[[nodiscard]] bool RequestedCut(const Atlas& atlas, const bool alongU, const bool upper)
{
    const Interval searched = alongU ? atlas.Searched.X : atlas.Searched.Y;
    const Interval domain = alongU ? atlas.Domain.X : atlas.Domain.Y;
    return upper ? searched.GetUpper() < domain.GetUpper()
                 : searched.GetLower() > domain.GetLower();
}

/// Whether a candidate lies on a side of `own` along a direction that is a
/// cut of the searched domain, with no patch beyond it: the side, upper or
/// not, or nothing.
[[nodiscard]] std::optional<bool> CutSideAt(const Atlas& atlas, const Patch& found,
                                            const Patch& own, const bool alongU, const double at,
                                            const Reach& reach)
{
    const Interval stretch = StretchOf(found, alongU);
    const Interval whole = StretchOf(own, alongU);
    const bool low = at - stretch.GetLower() <= reach.Snap;
    const bool high = stretch.GetUpper() - at <= reach.Snap;
    if (low == high) {
        return std::nullopt;
    }
    const bool onOwnSide =
        high ? stretch.GetUpper() == whole.GetUpper() : stretch.GetLower() == whole.GetLower();
    if (!onOwnSide || BeyondSide(atlas, own, alongU, high)) {
        return std::nullopt;
    }
    const CutSides sides = CutSidesOf(atlas, own.Parameters);
    const std::size_t side = (alongU ? std::size_t{0} : std::size_t{2}) + (high ? 1U : 0U);
    return RequestedCut(atlas, alongU, high) && sides.at(side) ? std::optional<bool>{high}
                                                               : std::nullopt;
}

[[nodiscard]] std::optional<CutSpans> CutSpansAlong(const Atlas& atlas, const Patch& found,
                                                    const Patch& own, const bool alongU,
                                                    const double at, const Reach& reach)
{
    if (const std::optional<bool> high = CutSideAt(atlas, found, own, alongU, at, reach)) {
        std::optional<Spans> past = SpansPastCut(StretchOf(own, alongU), *high, reach.Factor);
        return past ? std::optional<CutSpans>{CutSpans{std::move(*past), true}} : std::nullopt;
    }
    // A side with no patch beyond that is not a cut is refused here too.
    std::optional<Spans> spans = SpansAlong(atlas, found, own, alongU, at, reach);
    return spans ? std::optional<CutSpans>{CutSpans{std::move(*spans), false}} : std::nullopt;
}

/// Whether a span lies past the cut: outside the searched stretch.
[[nodiscard]] bool PastCut(const Span& span, const Interval& searched)
{
    return span.True.GetLower() >= searched.GetUpper() ||
           span.True.GetUpper() <= searched.GetLower();
}

/// The span on this side of the cut next to one past it, along a direction
/// with spans past the cut.
[[nodiscard]] const Span& SpanBefore(const Spans& spans, const Interval& searched)
{
    return PastCut(spans.Sides.front(), searched) ? spans.Sides.back() : spans.Sides.front();
}

/// The patch continued along a direction past the cut to the far end of the
/// stretch `to`, when it lies past it; the patch as it is otherwise.
[[nodiscard]] std::optional<Patch> ContinuedOver(Patch p, const bool alongU, const bool past,
                                                 const Interval& to)
{
    if (!past) {
        return p;
    }
    const Interval stretch = StretchOf(p, alongU);
    return ContinuedTo(p, alongU,
                       to.GetLower() >= stretch.GetUpper() ? to.GetUpper() : to.GetLower());
}

/// A patch clipped to two spans and labelled as a chart's piece over them.
[[nodiscard]] std::optional<ChartPiece> LabelledPiece(Patch p, const Span& u, const Span& v)
{
    Result<std::optional<Patch>> alongU = Clipped(std::move(p), true, u.True);
    if (!alongU || !*alongU) {
        return std::nullopt;
    }
    Result<std::optional<Patch>> both = Clipped(std::move(**alongU), false, v.True);
    if (!both || !*both) {
        return std::nullopt;
    }
    Patch labelled = std::move(**both);
    labelled.Parameters = Box2{u.Label, v.Label};
    return ChartPiece{std::move(labelled), Box2{u.True, v.True}};
}

/// A piece over two spans, either of them past the cut: the atlas's patch
/// over the spans before the cut, continued past it along each direction
/// that lies past it, clipped to the spans and labelled as a chart's piece.
[[nodiscard]] std::optional<ChartPiece>
ContinuedPiece(const Atlas& atlas, const Span& u, const Span& v, const Spans& su, const Spans& sv)
{
    const bool pastU = PastCut(u, atlas.Searched.X);
    const bool pastV = PastCut(v, atlas.Searched.Y);
    const Span& realU = pastU ? SpanBefore(su, atlas.Searched.X) : u;
    const Span& realV = pastV ? SpanBefore(sv, atlas.Searched.Y) : v;
    const Patch* source = Holding(atlas, Box2{realU.True, realV.True});
    if (source == nullptr) {
        return std::nullopt;
    }
    std::optional<Patch> p = ContinuedOver(*source, true, pastU, u.True);
    p = p ? ContinuedOver(std::move(*p), false, pastV, v.True) : std::nullopt;
    return p ? LabelledPiece(std::move(*p), u, v) : std::nullopt;
}

/// The chart's pieces over every pair of spans, past the cut or not; false
/// where one cannot be laid.
[[nodiscard]] bool AddPieces(CutChart& chart, const Atlas& atlas, const CutSpans& su,
                             const CutSpans& sv)
{
    for (const Span& a : su.Of.Sides) {
        for (const Span& b : sv.Of.Sides) {
            const bool past = (su.Continued && PastCut(a, atlas.Searched.X)) ||
                              (sv.Continued && PastCut(b, atlas.Searched.Y));
            std::optional<ChartPiece> piece =
                past ? ContinuedPiece(atlas, a, b, su.Of, sv.Of) : PieceOver(atlas, a, b);
            if (!piece) {
                return false;
            }
            chart.Of.Pieces.push_back(std::move(*piece));
        }
    }
    return true;
}

/// S's chart about a candidate on a cut, or nothing where none can be laid
/// or no span lies past a cut.
[[nodiscard]] std::optional<CutChart> CutChartAbout(const Atlas& atlas, const Patch& found,
                                                    const Point2& at, const Reach& u,
                                                    const Reach& v)
{
    const Patch* own = Holding(atlas, found.Parameters);
    if (own == nullptr) {
        return std::nullopt;
    }
    const std::optional<CutSpans> su = CutSpansAlong(atlas, found, *own, true, at.X, u);
    const std::optional<CutSpans> sv = CutSpansAlong(atlas, found, *own, false, at.Y, v);
    if (!su || !sv || !(su->Continued || sv->Continued)) {
        return std::nullopt;
    }
    CutChart chart{Chart{{},
                         Point2{su->Of.Corner, sv->Of.Corner},
                         Box2{Hull(su->Of.Sides.front().Label, su->Of.Sides.back().Label),
                              Hull(sv->Of.Sides.front().Label, sv->Of.Sides.back().Label)}},
                   {su->Continued, sv->Continued}};
    return AddPieces(chart, atlas, *su, *sv) ? std::optional<CutChart>{std::move(chart)}
                                             : std::nullopt;
}

/// How deep a stretch of the cut is halved while h on it is tested.
constexpr int CutLineDepth = 12;

/// Fact 7 on one stretch of the cut, offsets along it from the corner, u
/// fixed at the corner when fixedU, else v: h by the model excludes zero on
/// every piece of it.
[[nodiscard]] bool StretchKeepsClear(const SeamModel& m, const bool fixedU, const Interval& stretch)
{
    std::vector<std::pair<Interval, int>> pieces{{stretch, 0}};
    while (!pieces.empty()) {
        const auto [piece, depth] = pieces.back();
        pieces.pop_back();
        const Interval zero{0.0};
        const Interval h = fixedU ? ModelHeight(m, zero, piece) : ModelHeight(m, piece, zero);
        if (ExcludesZero(h)) {
            continue;
        }
        if (depth >= CutLineDepth) {
            return false;
        }
        const double middle = Midpoint(piece);
        pieces.push_back({Interval{piece.GetLower(), middle}, depth + 1});
        pieces.push_back({Interval{middle, piece.GetUpper()}, depth + 1});
    }
    return true;
}

/// Fact 7 on every cut through the corner: the line u = c_u where u's spans
/// run past a cut, running along v, and likewise v = c_v; both sides of D
/// along it, to R's sides.
[[nodiscard]] bool CutLineKeepsClear(const CutChart& s, const SeamModel& m, const Inner& d,
                                     const bool acrossU)
{
    const Interval along = acrossU ? s.Of.Box.Y : s.Of.Box.X;
    const double corner = acrossU ? s.Of.Corner.Y : s.Of.Corner.X;
    const Interval inner = acrossU ? d.Dv : d.Du;
    const std::optional<Interval> below = Ordered(along.GetLower() - corner, inner.GetLower());
    const std::optional<Interval> above = Ordered(inner.GetUpper(), along.GetUpper() - corner);
    return below && above && StretchKeepsClear(m, acrossU, *below) &&
           StretchKeepsClear(m, acrossU, *above);
}

[[nodiscard]] bool CutLinesKeepClear(const CutChart& s, const SeamModel& m, const Inner& d)
{
    return (!s.Continued[0] || CutLineKeepsClear(s, m, d, true)) &&
           (!s.Continued[1] || CutLineKeepsClear(s, m, d, false));
}

/// A node settled on a cut: its point and the ends of its arcs in the
/// searched domain.
struct CutSeamNode {
    Point3 Position;
    std::vector<SeamEnd> Ends;
};

/// The ends whose parameters on S lie in its searched domain.
[[nodiscard]] std::vector<SeamEnd> EndsIn(const std::vector<SeamEnd>& ends, const Chart& s,
                                          const Box2& searched)
{
    std::vector<SeamEnd> kept;
    for (const SeamEnd& e : ends) {
        if (Contains(searched, TrueOf(s.Pieces[e.OnS], e.At.OnA))) {
            kept.push_back(e);
        }
    }
    return kept;
}

/// Facts 1 to 7 on S's chart about a cut and C's chart, and the ends in
/// S's searched domain: at least one, and not all four.
[[nodiscard]] std::optional<CutSeamNode> ProvedCutSeamNode(const CutChart& s, const Chart& c,
                                                           const Box2& searched,
                                                           const SearchSettings& settings)
{
    const std::optional<ChartJets> onS = JetsOf(s.Of);
    const std::optional<ChartJets> onC = JetsOf(c);
    if (!onS || !onC) {
        return std::nullopt;
    }
    const std::optional<SeamModel> model = ProvedModel(s.Of, *onS, c, *onC);
    const std::optional<Inner> d = model ? InnerOf(s.Of, *model, settings.Tolerance) : std::nullopt;
    if (!d || !CutLinesKeepClear(s, *model, *d)) {
        return std::nullopt;
    }
    const std::optional<std::vector<SeamEnd>> ends = FourEnds({s.Of, c, *model, settings.Join});
    if (!ends) {
        return std::nullopt;
    }
    std::vector<SeamEnd> kept = EndsIn(*ends, s.Of, searched);
    if (kept.empty() || kept.size() == ends->size()) {
        return std::nullopt;
    }
    return CutSeamNode{Middle(model->OnS), std::move(kept)};
}

/// The node's arcs in the searched domain, the node, and the region it
/// settles: S's pieces before the cut and all of C's. The charts were taken
/// about `centre`, which the points are moved back by.
void RecordCutSeamNode(const CutSeamNode& node, const Chart& s, const Box2& searched,
                       const Chart& c, const bool smallIsA, const Point3& centre, Findings& found)
{
    const auto ordered = [&](const Seed& seed) { return smallIsA ? seed : Swapped(seed); };
    const Vec3 back = ToVec(centre);
    const Point3 at = node.Position + back;
    for (const SeamEnd& e : node.Ends) {
        const ChartPiece& onS = s.Pieces[e.OnS];
        const ChartPiece& onC = c.Pieces[e.OnC];
        const Seed from = ordered({at, TrueOf(onS, s.Corner), TrueOf(onC, c.Corner)});
        const Seed to =
            ordered({e.At.Position + back, TrueOf(onS, e.At.OnA), TrueOf(onC, e.At.OnB)});
        const Vec3 d = ToVec(to.Position) - ToVec(from.Position);
        found.Arcs.push_back({from, to, d / Length(d), smallIsA ? onS.True : onC.True,
                              smallIsA ? onC.True : onS.True});
    }
    found.Nodes.push_back(at);
    NodeRegion region;
    for (const ChartPiece& piece : s.Pieces) {
        if (HasAreaOverlap(piece.True, searched)) {
            (smallIsA ? region.OnA : region.OnB).push_back(piece.True);
        }
    }
    for (const ChartPiece& piece : c.Pieces) {
        (smallIsA ? region.OnB : region.OnA).push_back(piece.True);
    }
    found.Regions.push_back(std::move(region));
}

/// One attempt, as SettleOnCharts: C's chart taking 2^-(j+1) of its patch
/// and S's 2^-(k+1), S's laid past its cut.
[[nodiscard]] bool SettleOnCutCharts(const SeamCandidate& at, const int j, const int k,
                                     const SearchSettings& s, Findings& found)
{
    const Atlas& atlasS = at.SmallIsA ? *s.OnA : *s.OnB;
    const Atlas& atlasC = at.SmallIsA ? *s.OnB : *s.OnA;
    const Patch& small = at.Oriented.A;
    const Patch& cover = at.Oriented.B;
    const double fs = std::ldexp(0.5, -k);
    const double fc = std::ldexp(0.5, -j);
    const std::optional<CutChart> onS =
        CutChartAbout(atlasS, small, at.OnS, ReachOf(small, true, fs), ReachOf(small, false, fs));
    const std::optional<Chart> onC =
        ChartAbout(atlasC, cover, at.OnC, ReachOf(cover, true, fc), ReachOf(cover, false, fc));
    if (!onS || !onC || !NothingFoundOn(onS->Of, *onC, at.SmallIsA, found)) {
        return false;
    }
    const ChartPiece& first = onS->Of.Pieces.front();
    const Bounds corner =
        XyzOver(first.Labelled, Interval{onS->Of.Corner.X}, Interval{onS->Of.Corner.Y});
    if (!AllBounded(corner)) {
        return false;
    }
    const Point3 centre = Middle(corner);
    const CutChart aboutS{About(onS->Of, centre), onS->Continued};
    const Chart aboutC = About(*onC, centre);
    const std::optional<CutSeamNode> node = ProvedCutSeamNode(aboutS, aboutC, atlasS.Searched, s);
    if (!node) {
        return false;
    }
    RecordCutSeamNode(*node, aboutS.Of, atlasS.Searched, aboutC, at.SmallIsA, centre, found);
    return true;
}

/// The charts around a candidate narrowed until the node is proved on them.
[[nodiscard]] bool SettleAroundCut(const SeamCandidate& at, const SearchSettings& s,
                                   Findings& found)
{
    for (int j = 0; j < ChartNarrowings; ++j) {
        for (int k = j; k < j + SmallChartNarrowings; ++k) {
            if (SettleOnCutCharts(at, j, k, s, found)) {
                return true;
            }
        }
    }
    return false;
}

/// Whether a patch lies on a cut side of its surface's searched domain.
[[nodiscard]] bool OnCut(const Atlas& atlas, const Patch& p)
{
    const CutSides sides = CutSidesOf(atlas, p.Parameters);
    return std::ranges::any_of(sides, [](const bool b) { return b; });
}

/// A pair that may hold a node on a cut that is also a knot line or seam:
/// one patch on a cut, one on a knot line or seam. A candidate, then the
/// charts around it narrowed until the node is proved, either surface the
/// one laid past its cut. The node's region is then recorded, and the pair
/// goes back on the stack to be cut along it.
[[nodiscard]] bool SettleCutSeamNode(const PatchPair& pair, const SearchSettings& s,
                                     Findings& found, std::vector<PatchPair>& stack)
{
    if (s.OnA == nullptr || s.OnB == nullptr || !(OnCut(*s.OnA, pair.A) || OnCut(*s.OnB, pair.B)) ||
        !MayHoldSeamNode(pair, s)) {
        return false;
    }
    const std::optional<std::array<double, 4>> m = NodeGuess(pair, s.Tolerance);
    if (!m) {
        return false;
    }
    const Point2 onA{(*m)[0], (*m)[1]};
    const Point2 onB{(*m)[2], (*m)[3]};
    const PatchPair swapped{pair.B, pair.A};
    if (SettleAroundCut({pair, onA, onB, true}, s, found) ||
        SettleAroundCut({swapped, onB, onA, false}, s, found)) {
        stack.push_back(pair);
        return true;
    }
    return false;
}

} // namespace
} // namespace Stereon::Detail
