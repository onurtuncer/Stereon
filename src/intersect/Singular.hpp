// SPDX-FileCopyrightText: 2026 Onur Tuncer and Stereon contributors
// SPDX-License-Identifier: MPL-2.0
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

// A higher-order singularity, for the generic surface-surface intersection:
// a point where the surfaces share a tangent plane and the height's Hessian
// is degenerate, so that the transverse node's Lyapunov proof does not hold
// (three branches through a point, a cusp, two branches tangent there).
// Included once, in GenericSSI.cpp, after NodeOnCut.hpp, whose helpers and
// those of "Branch points" it uses; it is a part of that unit kept in its own
// file.
//
// The setting. S's box R = c + [-1, 1] (r_u, r_v) about a candidate c, a box
// of C covering it, in a frame (e1, e2, n) about C's normal at c's foot c'.
// With a(s) = (s_u - c_u) / r_u, b(s) = (s_v - c_v) / r_v and V(s) =
// max(|a|, |b|), R is V <= 1 and the box D = {V <= d} about c is given up.
// In interval arithmetic:
//
// 1. Coordinates and containment, as for a node (GenericSSI.cpp, "Branch
//    points", facts 1 and 2): the height h of S over C's graph is defined on
//    R, its zeros are the points the surfaces share there, and the foot of
//    every s in a box B of R lies in c' + Dq^-1 (e . (S(B) - S(c))), Dq^-1
//    enclosed over C's box and c' isolated by Krawczyk's operator.
// 2. The box given up. On D, n . S - n . C(feet) is within the tolerance:
//    the surfaces are within it of each other all over D.
// 3. Monotone outside it. R less D is covered by boxes B, halved until on
//    each either h excludes zero, or along the zero set's direction
//    t = (-h_v, h_u) V strictly increases or strictly decreases: on a box
//    where |a| > |b| throughout, sign(a) h_v excludes zero; where |b| > |a|,
//    sign(b) h_u does; elsewhere both do, with -sign(a) h_v and sign(b) h_u
//    of one sign, a and b each of one sign on B. The gradient is enclosed
//    over B from S's jet over B and C's over its feet (nu . S_s, nu C's
//    co-normal).
// 4. The ends. The roots of h on R's edges, each isolated by Krawczyk's
//    operator as an edge's root on C's box; none on C's edges (fact 1).
//
// What follows. Outside D the gradient of h is nonzero wherever h is zero,
// so the zero set there is a smooth curve, along which V is strictly
// monotone: no closed loop, and no arc from a level of V back to it. Each
// component of the zero set in R less D therefore runs from D's boundary,
// V = d, to R's, V = 1, and holds exactly one of the roots of fact 4. The
// intersection over R is those arcs and what lies over D, where the
// surfaces are within the tolerance of each other: it is reported as the
// arcs from the point c, one to each root, c a candidate for an event
// (ADR-0054), however many branches meet there. A transverse node is the
// case of four; a cusp, two; three lines through a point, six.
//
// The search: a pair with no advance direction not settled otherwise, a
// candidate by Newton's method on the critical point's system in doubles
// (NodeGuess), R the largest box about it of the aspect of the cell's
// margins inside the Bezier patch holding the cell, D the largest of a
// ladder of boxes on which fact 2 holds; the product of R and C's box
// recorded as a settled region where nothing was found yet. An attempt that
// fails over a pair of Bezier patches is not repeated from their other
// cells.
//
// Not settled, and failing closed: a candidate on a knot line, a seam or a
// cut of the domain; a singularity whose zero set is not monotone in V
// outside a box within the tolerance (an isolated singular touch of higher
// order, a curve of singular points, an overlap); and a quadtree past its
// budget.

namespace Stereon::Detail {
namespace {

/// The ladder of boxes given up: D = c + [-d, d] (r_u, r_v), d = 2^-k.
constexpr int GivenUpFrom = 2;
constexpr int GivenUpTo = 24;
/// How deep R less D is halved, and how many boxes one proof may test.
constexpr int SingularDepth = 26;
constexpr std::size_t SingularBoxes = std::size_t{1} << 16;

/// The proof's setting: R's patch and C's, their nets and jets over the
/// whole, the frame, Dq^-1 over C's box, the centre c and its foot c'.
struct SingularSetting {
    const Patch& S;
    const Patch& C;
    SecondNets OnS;
    SecondNets OnC;
    NodeFrame Frame;
    Matrix2 Inverse;
    Point2 Centre;
    IntervalsN<2> Foot;
    Bounds AtCentre;
    /// R's middle and half-widths, exactly enclosed: V's levels are R's
    /// boundary, V = 1, and D's.
    std::array<Interval, 2> Mid;
    std::array<Interval, 2> Half;
};

/// c's foot on C: e . (C(c') - S(c)) = 0 in C's box, by Krawczyk's operator.
[[nodiscard]] std::optional<IntervalsN<2>> FootOf(const Patch& c, const SecondNets& onC,
                                                  const NodeFrame& f, const Bounds& point)
{
    const std::optional<Jet> over = JetOver(c, onC);
    if (!over) {
        return std::nullopt;
    }
    IntervalMatrix<2> j{};
    j[0] = {DotOf(f.E1, over->Pu), DotOf(f.E1, over->Pv)};
    j[1] = {DotOf(f.E2, over->Pu), DotOf(f.E2, over->Pv)};
    const IntervalsN<2> box{c.Parameters.X, c.Parameters.Y};
    const Isolated<2> foot = Krawczyk<2>(box, j, [&](const std::array<double, 2>& m) {
        const Bounds r = MinusOf(XyzOver(c, Interval{m[0]}, Interval{m[1]}), point);
        return IntervalsN<2>{DotOf(f.E1, r), DotOf(f.E2, r)};
    });
    if (foot.Outcome != Isolation::Unique || !Inside(foot.Box[0], c.Parameters.X) ||
        !Inside(foot.Box[1], c.Parameters.Y)) {
        return std::nullopt;
    }
    return foot.Box;
}

/// The feet of S over a box B of R: c' + Dq^-1 (e . (S(B) - S(c))), met
/// with C's box; nothing when it leaves C's box (fact 1 forbids it).
[[nodiscard]] std::optional<Box2> FeetOver(const SingularSetting& g, const Bounds& overB)
{
    const Bounds d = MinusOf(overB, g.AtCentre);
    const Interval p1 = DotOf(g.Frame.E1, d);
    const Interval p2 = DotOf(g.Frame.E2, d);
    const Interval u = g.Foot[0] + g.Inverse[0][0] * p1 + g.Inverse[0][1] * p2;
    const Interval v = g.Foot[1] + g.Inverse[1][0] * p1 + g.Inverse[1][1] * p2;
    const Box2 met{Intersection(u, g.C.Parameters.X), Intersection(v, g.C.Parameters.Y)};
    if (met.X.IsEmpty() || met.Y.IsEmpty()) {
        return std::nullopt;
    }
    return met;
}

/// The height and its gradient over a box B of R, enclosed: h by n . S(B)
/// less n . C over B's feet, grad h by nu . S_s with S's jet over B and
/// nu the co-normal over the feet.
struct HeightOver {
    Interval Height;
    std::array<Interval, 2> Gradient;
};

/// The height over B in the centred form: h(m) at B's middle m, from S's
/// point there and C's over its feet, plus the gradient over B times B - m
/// (the mean value theorem on the convex box). Near a singular point the
/// gradient is small, so this is far tighter than n . S(B) less n . C over
/// the feet, which widens with the box to first order. Everything when h(m)
/// cannot be enclosed.
[[nodiscard]] Interval CentredOn(const SingularSetting& g, const Box2& b,
                                 const std::array<Interval, 2>& gradient)
{
    const Interval mu{Midpoint(b.X)};
    const Interval mv{Midpoint(b.Y)};
    const Bounds sm = XyzOver(g.S, mu, mv);
    const std::optional<Box2> feet = AllBounded(sm) ? FeetOver(g, sm) : std::nullopt;
    const Bounds cm = feet ? XyzOver(g.C, feet->X, feet->Y) : Unbounded();
    if (!AllBounded(cm)) {
        return Interval::Everything();
    }
    return DotOf(g.Frame.N, sm) - DotOf(g.Frame.N, cm) + gradient[0] * (b.X - mu) +
           gradient[1] * (b.Y - mv);
}

/// The height and its gradient over B, or nothing.
[[nodiscard]] std::optional<HeightOver> HeightOn(const SingularSetting& g, const Box2& b)
{
    const std::optional<Jet> s = JetAt(g.S, g.OnS, b.X, b.Y);
    const std::optional<Box2> feet = s ? FeetOver(g, s->P) : std::nullopt;
    const std::optional<Jet> c = feet ? JetAt(g.C, g.OnC, feet->X, feet->Y) : std::nullopt;
    if (!c) {
        return std::nullopt;
    }
    const Bounds nu = CoNormal(g.Frame, g.Inverse, *c);
    const std::array<Interval, 2> gradient{DotOf(nu, s->Pu), DotOf(nu, s->Pv)};
    const Interval direct = DotOf(g.Frame.N, s->P) - DotOf(g.Frame.N, c->P);
    const Interval met = Intersection(direct, CentredOn(g, b, gradient));
    return HeightOver{met.IsEmpty() ? direct : met, gradient};
}

/// The box's coordinates a and b about R's middle, scaled by its
/// half-widths.
[[nodiscard]] std::array<Interval, 2> ScaledAbout(const SingularSetting& g, const Box2& b)
{
    return {(b.X - g.Mid[0]) / g.Half[0], (b.Y - g.Mid[1]) / g.Half[1]};
}

/// The sign of an interval that excludes zero, 0 otherwise.
[[nodiscard]] int SignApart(const Interval& x)
{
    if (x.GetLower() > 0.0) {
        return 1;
    }
    return x.GetUpper() < 0.0 ? -1 : 0;
}

/// |x| enclosed.
[[nodiscard]] Interval AbsoluteOf(const Interval& x)
{
    if (x.GetLower() >= 0.0) {
        return x;
    }
    if (x.GetUpper() <= 0.0) {
        return -x;
    }
    return Interval{0.0, std::max(-x.GetLower(), x.GetUpper())};
}

/// Fact 3 on one box: h off zero, or V strictly monotone along the zero
/// set's direction (-h_v, h_u).
[[nodiscard]] bool MonotoneOn(const SingularSetting& g, const Box2& b)
{
    const std::optional<HeightOver> h = HeightOn(g, b);
    if (!h) {
        return false;
    }
    if (ExcludesZero(h->Height)) {
        return true;
    }
    const auto [a, c] = ScaledAbout(g, b);
    const Interval absA = AbsoluteOf(a);
    const Interval absB = AbsoluteOf(c);
    const int sa = SignApart(a);
    const int sb = SignApart(c);
    const int du = sa * SignApart(-h->Gradient[1]);
    const int dv = sb * SignApart(h->Gradient[0]);
    if (absA.GetLower() > absB.GetUpper()) {
        return du != 0;
    }
    if (absB.GetLower() > absA.GetUpper()) {
        return dv != 0;
    }
    return du != 0 && du == dv;
}

/// Whether a box lies in D, V <= d throughout.
[[nodiscard]] bool InsideGivenUp(const SingularSetting& g, const Box2& b, const double d)
{
    const auto [a, c] = ScaledAbout(g, b);
    return AbsoluteOf(a).GetUpper() <= d && AbsoluteOf(c).GetUpper() <= d;
}

/// Fact 3 over R less D, by halving: every box tested, or inside D.
[[nodiscard]] bool MonotoneOutside(const SingularSetting& g, const double d)
{
    std::vector<std::pair<Box2, int>> boxes{{g.S.Parameters, 0}};
    std::size_t tested = 0;
    while (!boxes.empty()) {
        const auto [b, depth] = boxes.back();
        boxes.pop_back();
        if (InsideGivenUp(g, b, d) || MonotoneOn(g, b)) {
            continue;
        }
        if (depth >= SingularDepth || ++tested > SingularBoxes) {
            return false;
        }
        const double mu = Midpoint(b.X);
        const double mv = Midpoint(b.Y);
        for (const Interval& u : {Interval{b.X.GetLower(), mu}, Interval{mu, b.X.GetUpper()}}) {
            for (const Interval& v : {Interval{b.Y.GetLower(), mv}, Interval{mv, b.Y.GetUpper()}}) {
                boxes.push_back({Box2{u, v}, depth + 1});
            }
        }
    }
    return true;
}

/// Fact 2: the surfaces within the tolerance of each other over D.
[[nodiscard]] bool WithinOver(const SingularSetting& g, const double d, const double tolerance)
{
    // D's box, enclosing V <= d outwards.
    const Interval u = g.Mid[0] + Interval{-d, d} * g.Half[0];
    const Interval v = g.Mid[1] + Interval{-d, d} * g.Half[1];
    const Box2 given{Intersection(u, g.S.Parameters.X), Intersection(v, g.S.Parameters.Y)};
    const std::optional<HeightOver> h = HeightOn(g, given);
    return h && h->Height.GetLower() >= -tolerance && h->Height.GetUpper() <= tolerance;
}

/// The setting on a pair (R's patch, C's box): facts 1 and the foot of c,
/// or nothing.
[[nodiscard]] std::optional<SingularSetting> SettingOf(const PatchPair& pair, const Point2& c,
                                                       const Point2& foot)
{
    const std::optional<PairJets> j = JetsOfPair(pair);
    const std::optional<NodeFrame> frame =
        j ? FrameAbout(NormalAt(pair.B, j->OnC, foot.X, foot.Y)) : std::nullopt;
    if (!frame) {
        return std::nullopt;
    }
    const NodeSystem sys{pair, j->OnS, j->OnC, *frame, j->OverS, j->OverC};
    const std::optional<Matrix2> inverse = Covered(sys) ? InverseProjection(sys) : std::nullopt;
    const Bounds at = XyzOver(pair.A, Interval{c.X}, Interval{c.Y});
    const std::optional<IntervalsN<2>> f =
        inverse && AllBounded(at) ? FootOf(pair.B, j->OnC, *frame, at) : std::nullopt;
    if (!f) {
        return std::nullopt;
    }
    const Box2& r = pair.A.Parameters;
    const auto mid = [](const Interval& x) {
        return (Interval{x.GetLower()} + Interval{x.GetUpper()}) * Interval{0.5};
    };
    const auto half = [](const Interval& x) {
        return (Interval{x.GetUpper()} - Interval{x.GetLower()}) * Interval{0.5};
    };
    return SingularSetting{pair.A,
                           pair.B,
                           j->OnS,
                           j->OnC,
                           *frame,
                           *inverse,
                           c,
                           *f,
                           at,
                           {mid(r.X), mid(r.Y)},
                           {half(r.X), half(r.Y)}};
}

/// A proved singular point: the point c, the roots on R's edges, and the
/// boxes of its region, in the order (S, C).
struct SingularPoint {
    Seed Node;
    std::vector<Seed> Ends;
    Box2 OnS;
    Box2 OnC;
};

/// Facts 1 to 4 on a pair (R's patch, C's box) about c: the point, or
/// nothing.
[[nodiscard]] std::optional<SingularPoint>
ProvedSingular(const PatchPair& pair, const Point2& c, const Point2& foot, const SearchSettings& s)
{
    const std::optional<SingularSetting> g = SettingOf(pair, c, foot);
    if (!g) {
        return std::nullopt;
    }
    // D the largest box of the ladder on which fact 2 holds, a single test;
    // a smaller one only makes fact 3 harder.
    int k = GivenUpFrom;
    while (k <= GivenUpTo && !WithinOver(*g, std::ldexp(1.0, -k), s.Tolerance)) {
        ++k;
    }
    if (k > GivenUpTo || !MonotoneOutside(*g, std::ldexp(1.0, -k))) {
        return std::nullopt;
    }
    std::vector<Seed> ends;
    const PairView view{pair, LocalHullsOf(pair.A), LocalHullsOf(pair.B), s.Join};
    if (!EdgesOfCarrier(view, true, ends) || ends.empty()) {
        return std::nullopt;
    }
    const std::array<double, 2> m{Midpoint(g->Foot[0]), Midpoint(g->Foot[1])};
    return SingularPoint{{Middle(g->AtCentre), c, Point2{m[0], m[1]}},
                         std::move(ends),
                         pair.A.Parameters,
                         pair.B.Parameters};
}

/// R about a candidate: c + [-1, 1] (r_u, r_v) inside the Bezier patch
/// holding the cell, r its largest room each way halved k times; C's box
/// covering its projection inside C's Bezier patch, by the Jacobians at the
/// point as for a touch (TouchBoxes). Nothing when c has no room.
[[nodiscard]] std::optional<PatchPair> SingularPair(const TracePatches& p, const Point2& c,
                                                    const Point2& foot, const int k)
{
    const std::array<double, 2> room = Margins(c, p.S->Parameters);
    if (!(std::min(room[0], room[1]) > 0.0)) {
        return std::nullopt;
    }
    const std::array<double, 2> r{std::ldexp(room[0], -k), std::ldexp(room[1], -k)};
    const Box2 onS{Interval{c.X - r[0], c.X + r[0]}, Interval{c.Y - r[1], c.Y + r[1]}};
    const TouchGuess guess{c, foot, Form2{}};
    const std::optional<ValleyBoxes> boxes = TouchBoxes(p, guess, std::max(r[0], r[1]));
    std::optional<Patch> small = ClippedTo(*p.S, onS);
    std::optional<Patch> cover = boxes ? ClippedTo(*p.C, boxes->OnC) : std::nullopt;
    if (!small || !cover) {
        return std::nullopt;
    }
    return PatchPair{std::move(*small), std::move(*cover)};
}

/// How many Newton steps refine a singular candidate: at a degenerate
/// critical point they converge only linearly, by a fixed fraction a step.
constexpr int SingularGuessSteps = 400;

/// A candidate for a singular point: NodeGuess's, then Newton's steps on
/// the same system until a step is a 2^-44th of the boxes. A guess: it
/// proves nothing and is trusted with nothing; it centres R, and D must
/// hold the point for fact 3 to hold.
[[nodiscard]] std::optional<std::array<double, 4>> SingularGuess(const PatchPair& pair,
                                                                 const double tolerance)
{
    std::optional<std::array<double, 4>> x = NodeGuess(pair, tolerance);
    if (!x) {
        return std::nullopt;
    }
    const SecondNets a = SecondNetsOf(pair.A);
    const SecondNets b = SecondNetsOf(pair.B);
    const std::array<Interval, 4> box{pair.A.Parameters.X, pair.A.Parameters.Y, pair.B.Parameters.X,
                                      pair.B.Parameters.Y};
    const std::optional<NodeFrame> frame = FrameAbout(NormalAt(pair.B, b, (*x)[2], (*x)[3]));
    if (!frame) {
        return x;
    }
    const std::array<Vec3, 2> e{MiddleVec(frame->E1), MiddleVec(frame->E2)};
    for (int k = 0; k < SingularGuessSteps; ++k) {
        const std::optional<std::array<double, 4>> step = GuessStep(pair, a, b, e, *x);
        if (!step) {
            break;
        }
        for (std::size_t r = 0; r < 4; ++r) {
            (*x)[r] = std::clamp((*x)[r] + (*step)[r], box[r].GetLower(), box[r].GetUpper());
        }
        if (StepWithin(*step, box, 0x1p-44)) {
            break;
        }
    }
    return x;
}

/// How often R is halved about a candidate.
constexpr int SingularNarrowings = 8;

/// The singular point about a candidate c, its foot on C `foot`, in the
/// patches holding the pair's cells, S the surface of A when smallIsA: R
/// halved until proved on a region where the search has found nothing yet
/// (a branch found there would otherwise be reported twice); or nothing.
[[nodiscard]] std::optional<SingularPoint> SingularAbout(const TracePatches& patches,
                                                         const Point2& c, const Point2& foot,
                                                         const SearchSettings& s,
                                                         const bool smallIsA, const Findings& found)
{
    for (int k = 0; k < SingularNarrowings; ++k) {
        const std::optional<PatchPair> pair = SingularPair(patches, c, foot, k);
        const bool free =
            pair && NothingFoundIn(smallIsA ? pair->A.Parameters : pair->B.Parameters,
                                   smallIsA ? pair->B.Parameters : pair->A.Parameters, found);
        if (!free) {
            continue;
        }
        if (std::optional<SingularPoint> point = ProvedSingular(*pair, c, foot, s)) {
            return point;
        }
    }
    return std::nullopt;
}

/// The singular point of the pair's cells, S the surface of A when
/// smallIsA; nothing, and the attempt remembered, when a candidate is not
/// proved one. A pair of Bezier patches whose attempt failed is not tried
/// again from another pair of their cells.
[[nodiscard]] std::optional<SingularPoint>
SingularOf(const PatchPair& pair, const SearchSettings& s, const bool smallIsA, Findings& found)
{
    const std::optional<TracePatches> patches = PatchesHolding(pair, s, smallIsA);
    if (!patches) {
        return std::nullopt;
    }
    const FailedTrace tried{patches->S->Parameters, patches->C->Parameters, smallIsA, false};
    if (std::ranges::any_of(found.FailedSingular, [&](const FailedTrace& f) {
            return f.OnS == tried.OnS && f.OnC == tried.OnC && f.SmallIsA == tried.SmallIsA;
        })) {
        return std::nullopt;
    }
    const PatchPair oriented = smallIsA ? pair : PatchPair{pair.B, pair.A};
    const std::optional<std::array<double, 4>> m = SingularGuess(oriented, s.Tolerance);
    if (!m) {
        return std::nullopt;
    }
    std::optional<SingularPoint> point = SingularAbout(
        *patches, Point2{(*m)[0], (*m)[1]}, Point2{(*m)[2], (*m)[3]}, s, smallIsA, found);
    if (!point) {
        found.FailedSingular.push_back(tried);
    }
    return point;
}

/// The point, its branches and its region into the findings, in the order
/// (A, B).
void RecordSingular(const SingularPoint& p, const bool smallIsA, Findings& found)
{
    const auto ordered = [&](const Seed& seed) { return smallIsA ? seed : Swapped(seed); };
    const Seed node = ordered(p.Node);
    const Box2& boxA = smallIsA ? p.OnS : p.OnC;
    const Box2& boxB = smallIsA ? p.OnC : p.OnS;
    for (const Seed& e : p.Ends) {
        const Seed end = ordered(e);
        const Vec3 d = ToVec(end.Position) - ToVec(node.Position);
        found.Arcs.push_back({node, end, d / Length(d), boxA, boxB});
    }
    found.Nodes.push_back(node.Position);
    found.NodeDegrees.push_back(p.Ends.size());
    found.Regions.push_back({{boxA}, {boxB}});
}

/// A pair with no advance direction that may hold a higher-order
/// singularity, either surface taken as S; the pair goes back on the stack
/// to be carved by its region.
[[nodiscard]] bool SettleSingular(const PatchPair& pair, const SearchSettings& s, Findings& found,
                                  std::vector<PatchPair>& stack)
{
    if (s.OnA == nullptr || s.OnB == nullptr) {
        return false;
    }
    for (const bool smallIsA : {true, false}) {
        const std::optional<SingularPoint> point = SingularOf(pair, s, smallIsA, found);
        if (point) {
            RecordSingular(*point, smallIsA, found);
            stack.push_back(pair);
            return true;
        }
    }
    return false;
}

} // namespace
} // namespace Stereon::Detail
