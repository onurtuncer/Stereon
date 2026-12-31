// SPDX-FileCopyrightText: 2026 Onur Tuncer and Stereon contributors
// SPDX-License-Identifier: MPL-2.0
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

// Tangency along a curve, for the generic surface-surface intersection.
// Included once, in GenericSSI.cpp, after SeamNode.hpp, whose helpers and
// those of "Branch points" it uses; it is a part of that unit kept in its
// own file.
//
// Two surfaces tangent along a curve have no transverse pair of patches
// around it at any size, and no isolated point of common tangency. The
// branch is settled as a valley of one surface's height over the other.
//
// The setting. S is one surface and C the other, a the parameter of S
// across the curve and b the one along it. Each step
// along b is proved on two pairs of boxes in one frame (e1, e2, n): a wide
// one, R = [a0, a1] x [b0, b1] of S across the band the step settles with a
// box of C covering it, and a narrow one, R' = [a0', a1'] x [b0, b1] inside
// R with a box of C inside the wide one's, close about the valley, where a
// Hessian's enclosure is tight enough for facts 4 and 5. Either box may
// reach across knot lines of its surface where the surface is C^1 across
// them: it is tiled by pieces, the Bezier patches clipped to it, and every
// enclosure below is the hull of the pieces' (TangentPieces.hpp, where the
// argument that this keeps facts 1 to 5 is given).
//
// 1. Coordinates and containment, on both pairs, as for a node
//    (GenericSSI.cpp, "Branch points", facts 1 and 2): C's box projects one
//    to one onto the frame's plane, and the projection of S over the box
//    keeps clear of that of C's edges and meets it at the root below. The
//    height h(s) = n . S(s) - g(e . S(s)) of S over C's graph g is then
//    defined on R, the same on R' under the narrow box of C, its zeros are
//    exactly the points of S over R on C's box, and |h| bounds from above
//    how far the point of S is from C.
// 2. Convexity across. The Hessian of h is enclosed over R, and its entry
//    h_aa excludes zero: along every line b = const, h is strictly convex
//    or strictly concave on R, so h_a vanishes at most once on it.
// 3. A root. Krawczyk's operator isolates a point (a#, b0) of R''s edge
//    b = b0 with h_a = 0, the solution of
//        e . (S - C) = 0,  S_a . N_C = 0
//    in (a, u_C, v_C): h_a = nu . S_a for nu a normal of C at the foot.
// 4. The valley spans R'. By the mean value theorem on the convex box,
//        h_a(a, b) = h_aa (a - a#) + h_ab (b - b0)
//    for entries in the Hessian's enclosure over R'. This is proved of one
//    sign on the side a = a0' and of the other on a = a1', for every b.
//    With fact 2, each line b = const holds exactly one zero of h_a in R,
//    and it lies inside R': the valley, a curve a = phi(b) from the edge
//    b = b0 to the edge b = b1, phi' = -h_ab / h_aa.
// 5. Within the tolerance. Along the valley, by Taylor's theorem about the
//    root with grad h = (0, h_b) there and phi enclosed by fact 4, |h| is
//    proved at most the pair tolerance.
//
// What follows. On each line b = const, h has at most two zeros, one on
// either side of the valley's point, and between a zero and that point h
// lies between 0 and its value there. So every point the two surfaces
// share over R is joined to the valley, across it, by points of S within
// the tolerance of C: the valley is the tangential branch of ADR-0029
// section 6, and it accounts for every intersection in the region R x
// (C's box). Whether the surfaces touch, cross twice within the tolerance
// or stay apart within it is not told apart (ADR-0050); the branch's
// transition is left unresolved.
//
// The trace. The valley is followed across one whole row of S's Bezier
// patches, from its knot line b = b0 to the next, b = b1, wherever it runs
// across a and its foot runs on C, in boxes each proved as above;
// all of them, or none is kept. Each box reaches across at least as far as
// the band where the surfaces part by BandTolerances tolerances, so that the
// pairs left outside the region it settles can be proved apart, and wider
// (WideBandTolerances, at most BandOfRadius of the radius of the relative
// curvature) where a step is proved so: the flanks just outside the narrow
// band take many small pairs to prove apart. Each box
// becomes an arc, marched on the valley's own system (GenericSSI.cpp,
// "Marching a tangency along a curve"), and a settled region the search
// carves away. The ends lie on S's knot lines or on the boundary of the
// requested domain; the next row's trace finds the same end from its side,
// since along the shared edge S_a is the edge's own tangent. A trace that
// fails over a pair of Bezier patches is not tried again from another pair
// of their cells.
//
// What is not settled fails closed as before: a curve of tangency that
// leaves S's searched domain across a (it turns along a parameter line, or
// closes up), that reaches a knot line or seam of either surface across
// which the surface is not proved C^1 (CreasesOf), or the boundary of C's
// domain, that ends inside both surfaces, or whose surfaces part by more
// than the tolerance; and
// surfaces tangent along curves of both kinds, across u and across v, or
// with either surface as S: the first trace fixes both for the search.

namespace Stereon::Detail {
namespace {

/// Newton's iterations for a point of the valley, in doubles.
constexpr int ValleyIterations = 16;
/// The boxes of one trace, and how often a step along b is halved.
constexpr std::size_t ValleyBoxLimit = std::size_t{1} << 11;
constexpr int ValleyHalvings = 14;
/// The steps of the walk back to the patch's edge, in doubles.
constexpr int ValleyWalk = 32;

/// The small surface's parameters from those across and along the valley.
[[nodiscard]] Point2 OnSmall(const bool acrossU, const double across, const double along)
{
    return acrossU ? Point2{across, along} : Point2{along, across};
}

/// A point of the valley in doubles: S's parameters and its foot on C.
struct ValleyPoint {
    double Across;
    double Along;
    Point2 OnC;
};

/// One trace: each surface's atlas with its nets, the stretch of S's
/// parameter along the valley it crosses (a row of S's Bezier patches),
/// which surface is S, and which of its parameters runs across the valley.
struct ValleyTrace {
    AtlasNets& S;
    AtlasNets& C;
    Interval Row;
    bool SmallIsA;
    bool AcrossU;
    double Tolerance;
    double Join;
};

/// S's searched stretch across the valley: a trace reaches across S's knot
/// lines along the valley (TangentPieces.hpp).
[[nodiscard]] Interval AcrossRange(const ValleyTrace& t)
{
    return t.AcrossU ? t.S.Of.Searched.X : t.S.Of.Searched.Y;
}

/// C's searched box: a trace's foot reaches across C's knot lines.
[[nodiscard]] const Box2& CoverDomain(const ValleyTrace& t)
{
    return t.C.Of.Searched;
}

/// C's normal C_u x C_v at a foot, in doubles; zero where it is not enclosed.
[[nodiscard]] Vec3 NormalOnC(const ValleyTrace& t, const Point2& onC)
{
    const std::optional<Jet> j = JetAtPoint(t.C, onC);
    return j ? MiddleVec(CrossOf(j->Pu, j->Pv)) : Vec3{0.0, 0.0, 0.0};
}

/// The plane (e1, e2) of a frame about C's normal at a foot, in doubles.
[[nodiscard]] std::optional<std::array<Vec3, 2>> PlaneAt(const ValleyTrace& t, const Point2& onC)
{
    const std::optional<NodeFrame> f = FrameAbout(NormalOnC(t, onC));
    if (!f) {
        return std::nullopt;
    }
    return std::array{MiddleVec(f->E1), MiddleVec(f->E2)};
}

/// The two jets at a point of the valley's system, in doubles' enclosures.
struct ValleyJets {
    Jet S;
    Jet C;
};

/// S's and C's jets at a point of the valley's system.
[[nodiscard]] std::optional<ValleyJets> JetsAt(const ValleyTrace& t, const ValleyPoint& p)
{
    const Point2 uv = OnSmall(t.AcrossU, p.Across, p.Along);
    std::optional<Jet> s = JetAtPoint(t.S, uv);
    std::optional<Jet> c = JetAtPoint(t.C, p.OnC);
    if (!s || !c) {
        return std::nullopt;
    }
    return ValleyJets{std::move(*s), std::move(*c)};
}

/// Newton's step of e . (S - C) = 0, S_a . N_C = 0 in (a, u_C, v_C), b held.
[[nodiscard]] std::optional<std::array<double, 3>>
ValleyStep(const ValleyTrace& t, const std::array<Vec3, 2>& e, const ValleyPoint& p)
{
    const std::optional<PointJet> s = PointJetAt(t.S.Of, OnSmall(t.AcrossU, p.Across, p.Along));
    const std::optional<PointJet> c = s ? PointJetAt(t.C.Of, p.OnC) : std::nullopt;
    if (!c) {
        return std::nullopt;
    }
    const Vec3 sa = t.AcrossU ? s->Pu : s->Pv;
    const Vec3 saa = t.AcrossU ? s->Puu : s->Pvv;
    const Vec3 r = s->P - c->P;
    const Vec3 n = Cross(c->Pu, c->Pv);
    const Vec3 nu = Cross(c->Puu, c->Pv) + Cross(c->Pu, c->Puv);
    const Vec3 nv = Cross(c->Puv, c->Pv) + Cross(c->Pu, c->Pvv);
    const DoubleMatrix<3> j{{{Dot(e[0], sa), -Dot(e[0], c->Pu), -Dot(e[0], c->Pv)},
                             {Dot(e[1], sa), -Dot(e[1], c->Pu), -Dot(e[1], c->Pv)},
                             {Dot(saa, n), Dot(sa, nu), Dot(sa, nv)}}};
    const std::array<double, 3> f{Dot(e[0], r), Dot(e[1], r), Dot(sa, n)};
    const std::optional<DoubleMatrix<3>> inverse = Inverted<3>(j);
    if (!inverse) {
        return std::nullopt;
    }
    std::array<double, 3> step{};
    for (std::size_t row = 0; row < 3; ++row) {
        for (std::size_t k = 0; k < 3; ++k) {
            step[row] -= (*inverse)[row][k] * f[k];
        }
    }
    return step;
}

/// The valley's point at b = along, from a guess, by Newton's method kept
/// in the searched domains; nothing unless the last step is a 2^-30th of them. A
/// guess: it proves nothing and is trusted with nothing.
[[nodiscard]] std::optional<ValleyPoint>
ValleyAt(const ValleyTrace& t, const std::array<Vec3, 2>& e, ValleyPoint p, const double along)
{
    const std::array<Interval, 3> box{AcrossRange(t), CoverDomain(t).X, CoverDomain(t).Y};
    p.Along = along;
    for (int k = 0; k < ValleyIterations; ++k) {
        const std::optional<std::array<double, 3>> step = ValleyStep(t, e, p);
        if (!step) {
            return std::nullopt;
        }
        p.Across = std::clamp(p.Across + (*step)[0], box[0].GetLower(), box[0].GetUpper());
        p.OnC = {std::clamp(p.OnC.X + (*step)[1], box[1].GetLower(), box[1].GetUpper()),
                 std::clamp(p.OnC.Y + (*step)[2], box[2].GetLower(), box[2].GetUpper())};
        bool small = true;
        for (std::size_t r = 0; r < 3; ++r) {
            small = small && std::abs((*step)[r]) <= 0x1p-30 * Width(box[r]);
        }
        if (small) {
            return p;
        }
    }
    return std::nullopt;
}

/// The valley's point at b = along, in a frame about C's normal at the
/// guess's foot.
[[nodiscard]] std::optional<ValleyPoint> ValleyNear(const ValleyTrace& t, const ValleyPoint& guess,
                                                    const double along)
{
    const std::optional<std::array<Vec3, 2>> e = PlaneAt(t, guess.OnC);
    return e ? ValleyAt(t, *e, guess, along) : std::nullopt;
}

/// S's box across the valley.
[[nodiscard]] Interval AcrossOf(const Box2& box, const bool acrossU)
{
    return acrossU ? box.X : box.Y;
}

/// A transverse affine section in the source chart, s(a) = Origin + a Direction.
/// Direction is a parameter-space vector, not a spatial normal. The section
/// may be oblique, so two different continuation charts can use the same
/// stationarity system on an overlap rather than comparing unrelated roots.
struct ValleySection {
    Point2 Origin;
    Vec2 Direction;
    Interval Parameter;
};

/// Enclose an affine coordinate. Keep the original axis-aligned section
/// exact at domain boundaries, rather than inflating a fixed coordinate.
[[nodiscard]] Interval SectionCoordinate(const double origin, const double direction,
                                         const Interval& a)
{
    if (direction == 0.0) { // STEREON-LINT-ALLOW(epsilon): exact affine coefficient
        return Interval{origin};
    }
    if (origin == 0.0 && direction == 1.0) { // STEREON-LINT-ALLOW(epsilon): exact identity
        return a;
    }
    return Interval{origin} + Interval{direction} * a;
}

/// The complete image of a section interval in the source parameter chart.
[[nodiscard]] Box2 SectionImage(const ValleySection& section, const Interval& a)
{
    return {SectionCoordinate(section.Origin.X, section.Direction.X, a),
            SectionCoordinate(section.Origin.Y, section.Direction.Y, a)};
}

/// The first directional derivative S_d, keeping coordinate directions
/// on the existing exact selection path.
[[nodiscard]] Bounds SectionFirst(const Jet& s, const Vec2& d)
{
    if (d == Vec2{1.0, 0.0}) {
        return s.Pu;
    }
    if (d == Vec2{0.0, 1.0}) {
        return s.Pv;
    }
    return PlusOf(Times(s.Pu, Interval{d.X}), Times(s.Pv, Interval{d.Y}));
}

/// The second directional derivative S_dd, with all products enclosed.
[[nodiscard]] Bounds SectionSecond(const Jet& s, const Vec2& d)
{
    if (d == Vec2{1.0, 0.0}) {
        return s.Puu;
    }
    if (d == Vec2{0.0, 1.0}) {
        return s.Pvv;
    }
    const Interval u{d.X};
    const Interval v{d.Y};
    return PlusOf(PlusOf(Times(s.Puu, Squared(u)), Times(s.Puv, Interval{2.0} * u * v)),
                  Times(s.Pvv, Squared(v)));
}

/// The Jacobian of the section system in (a, u_C, v_C):
/// e_i . (S - C) = 0 and S_d . (C_u x C_v) = 0.
[[nodiscard]] IntervalMatrix<3> SectionJacobianOf(const Jet& s, const Jet& c, const NodeFrame& f,
                                                  const ValleySection& section)
{
    const NormalJet n = NormalOf(c);
    const Bounds sd = SectionFirst(s, section.Direction);
    const Bounds sdd = SectionSecond(s, section.Direction);
    return {{{DotOf(f.E1, sd), -DotOf(f.E1, c.Pu), -DotOf(f.E1, c.Pv)},
             {DotOf(f.E2, sd), -DotOf(f.E2, c.Pu), -DotOf(f.E2, c.Pv)},
             {DotOf(sdd, n.N), DotOf(sd, n.Nu), DotOf(sd, n.Nv)}}};
}

/// Enclose the section Jacobian over the entire tiled pair.
[[nodiscard]] IntervalMatrix<3> SectionJacobian(const PiecePair& pp, const NodeFrame& f,
                                                const ValleySection& section)
{
    return SectionJacobianOf(pp.S.Over, pp.C.Over, f, section);
}

/// The section system at the Krawczyk midpoint. An oblique section's
/// parameter coordinates need not be representable in binary64: enclose
/// the affine map first and evaluate on every incident Bezier piece.
[[nodiscard]] IntervalsN<3> SectionResidual(const PiecePair& pp, const NodeFrame& f,
                                            const ValleySection& section,
                                            const std::array<double, 3>& m)
{
    const Box2 uv = SectionImage(section, Interval{m[0]});
    const auto at = JetOverBox(pp.S, uv.X, uv.Y);
    const auto on = JetOverBox(pp.C, Interval{m[1]}, Interval{m[2]});
    if (!at || !on) {
        const Interval all = Interval::Everything();
        return {all, all, all};
    }
    const Bounds r = MinusOf(at->P, on->P);
    const Bounds sd = SectionFirst(*at, section.Direction);
    return {DotOf(f.E1, r), DotOf(f.E2, r), DotOf(sd, CrossOf(on->Pu, on->Pv))};
}

/// Isolate the stationary point on a shared affine section. The full
/// section must be inside the tiled source box; its Jacobian enclosure
/// is valid across all the C^1 pieces, just as for the original coordinate
/// section. This primitive proves a root of one system only: chart-switch
/// callers must separately prove coverage, convexity, the height bound,
/// and that both incident traces meet this same section.
[[nodiscard]] Isolated<3> SectionRoot(const PiecePair& pp, const NodeFrame& f,
                                      const ValleySection& section)
{
    if (section.Parameter.IsEmpty() || !section.Parameter.IsBounded() ||
        section.Direction == Vec2{} ||
        !Contains(pp.S.Box, SectionImage(section, section.Parameter))) {
        return {};
    }
    const IntervalsN<3> box{section.Parameter, pp.C.Box.X, pp.C.Box.Y};
    const IntervalMatrix<3> j = SectionJacobian(pp, f, section);
    return Krawczyk<3>(
        box, j, [&](const std::array<double, 3>& m) { return SectionResidual(pp, f, section, m); });
}

/// The coordinate section b = along, also the interface of two steps.
[[nodiscard]] ValleySection CoordinateSection(const Box2& box, const bool acrossU,
                                              const double along)
{
    return {acrossU ? Point2{0.0, along} : Point2{along, 0.0},
            acrossU ? Vec2{1.0, 0.0} : Vec2{0.0, 1.0}, AcrossOf(box, acrossU)};
}

/// The root of fact 3 on the original coordinate section b = along.
[[nodiscard]] Isolated<3> ValleyRoot(const PiecePair& pp, const NodeFrame& f, const bool acrossU,
                                     const double along)
{
    return SectionRoot(pp, f, CoordinateSection(pp.S.Box, acrossU, along));
}

/// An endpoint's stationary equation, original cover domain and root
/// enclosure. A numerical seed alone is not a chart-interface certificate.
struct ValleyEndpoint {
    ValleySection Section;
    Box2 Cover;
    IntervalsN<3> Root;
};

/// A box of (section parameter, cover u, cover v) is contained in another.
[[nodiscard]] bool SectionContains(const IntervalsN<3>& outer, const IntervalsN<3>& inner)
{
    for (std::size_t k = 0; k < outer.size(); ++k) {
        if (inner[k].IsEmpty() || !Contains(outer[k], inner[k])) {
            return false;
        }
    }
    return true;
}

/// Form a common parameter box only for identical affine section
/// equations. Different origins or directions require an explicit change
/// of variables or a separate certified bridge, not proximity of seeds.
[[nodiscard]] std::optional<IntervalsN<3>> CommonSection(const ValleyEndpoint& a,
                                                         const ValleyEndpoint& b)
{
    if (a.Section.Origin != b.Section.Origin || a.Section.Direction != b.Section.Direction) {
        return std::nullopt;
    }
    const IntervalsN<3> box{Intersection(a.Section.Parameter, b.Section.Parameter),
                            Intersection(a.Cover.X, b.Cover.X), Intersection(a.Cover.Y, b.Cover.Y)};
    if (!SectionContains(box, a.Root) || !SectionContains(box, b.Root)) {
        return std::nullopt;
    }
    return box;
}

/// Check the contraction with outward-rounded row sums. The strict
/// comparison is on the upper enclosure of the infinity matrix norm.
[[nodiscard]] bool SectionContracts(const IntervalMatrix<3>& rest)
{
    for (const auto& row : rest) {
        Interval sum{0.0};
        for (const Interval& entry : row) {
            if (!entry.IsBounded() || entry.IsEmpty()) {
                return false;
            }
            sum = sum + Interval{std::max(std::abs(entry.GetLower()), std::abs(entry.GetUpper()))};
        }
        if (!(sum.GetUpper() < 1.0)) {
            return false;
        }
    }
    return true;
}

/// The unclipped Krawczyk image m - Y F(m) + (I - Y J)(X - m).
/// Do not intersect it with X before testing strict inclusion: that
/// would discard exactly the information needed to prove existence.
[[nodiscard]] IntervalsN<3> SectionImageOf(const IntervalsN<3>& box, const std::array<double, 3>& m,
                                           const IntervalsN<3>& f, const DoubleMatrix<3>& y,
                                           const IntervalMatrix<3>& rest)
{
    IntervalsN<3> image{};
    for (std::size_t r = 0; r < image.size(); ++r) {
        image[r] = Interval{m[r]};
        for (std::size_t k = 0; k < image.size(); ++k) {
            image[r] = image[r] - Interval{y[r][k]} * f[k] + rest[r][k] * (box[k] - Interval{m[k]});
        }
    }
    return image;
}

/// Strict inclusion establishes existence, rather than just a small
/// possible-root box. Use the complete common box for the derivative
/// enclosure; both incident root enclosures must lie in this box.
[[nodiscard]] bool StrictSectionInclusion(const PiecePair& pp, const NodeFrame& frame,
                                          const ValleySection& section, const IntervalsN<3>& box)
{
    const auto j = SectionJacobian(pp, frame, section);
    if (!BoundedMatrix<3>(j)) {
        return false;
    }
    DoubleMatrix<3> middle{};
    for (std::size_t k = 0; k < middle.size(); ++k) {
        middle[k] = MidpointsOf<3>(j[k]);
    }
    const auto inverse = Inverted<3>(middle);
    if (!inverse) {
        return false;
    }
    const auto rest = ContractionOf<3>(*inverse, j).Matrix;
    if (!SectionContracts(rest)) {
        return false;
    }
    const auto m = MidpointsOf<3>(box);
    const auto f = SectionResidual(pp, frame, section, m);
    const auto image = SectionImageOf(box, m, f, *inverse, rest);
    for (std::size_t k = 0; k < box.size(); ++k) {
        if (!image[k].IsBounded() || image[k].IsEmpty() || !Inside(image[k], box[k])) {
            return false;
        }
    }
    return true;
}

/// Both endpoints have the same stationary equation in the same graph
/// frame and are enclosed in the common box. Strict Krawczyk inclusion
/// gives existence and a contraction on the entire box gives uniqueness.
/// No positional or parameter-distance tolerance is used to identify them.
[[nodiscard]] bool SharedSectionRoot(const PiecePair& pp, const NodeFrame& frame,
                                     const ValleyEndpoint& a, const ValleyEndpoint& b)
{
    const auto common = CommonSection(a, b);
    if (!common) {
        return false;
    }
    const ValleySection section{a.Section.Origin, a.Section.Direction, (*common)[0]};
    const Box2 cover{(*common)[1], (*common)[2]};
    return Contains(pp.S.Box, SectionImage(section, section.Parameter)) &&
           Contains(pp.C.Box, cover) && StrictSectionInclusion(pp, frame, section, *common);
}

/// Both endpoint roots already exist by RootsAtEnds. If their equations
/// are identical, it suffices to prove injectivity on the convex hull of
/// their root boxes, not existence again in the intersection of the
/// original step domains. Enclose the Jacobian on that entire hull.
[[nodiscard]] bool SameSectionRootOnHull(const PiecePair& pp, const NodeFrame& frame,
                                         const ValleyEndpoint& a, const ValleyEndpoint& b)
{
    if (a.Section.Origin != b.Section.Origin || a.Section.Direction != b.Section.Direction) {
        return false;
    }
    const ValleySection section{a.Section.Origin, a.Section.Direction, Hull(a.Root[0], b.Root[0])};
    const Box2 source = SectionImage(section, section.Parameter);
    const Box2 cover{Hull(a.Root[1], b.Root[1]), Hull(a.Root[2], b.Root[2])};
    if (!Contains(pp.S.Box, source) || !Contains(pp.C.Box, cover)) {
        return false;
    }
    const auto s = JetOverBox(pp.S, source.X, source.Y);
    const auto c = JetOverBox(pp.C, cover.X, cover.Y);
    if (!s || !c) {
        return false;
    }
    const auto j = SectionJacobianOf(*s, *c, frame, section);
    if (!BoundedMatrix<3>(j)) {
        return false;
    }
    DoubleMatrix<3> middle{};
    for (std::size_t k = 0; k < middle.size(); ++k) {
        middle[k] = MidpointsOf<3>(j[k]);
    }
    const auto inverse = Inverted<3>(middle);
    // If F(x) = F(y) = 0, the enclosed mean-value identity gives
    // x-y = (I-YJ_bar)(x-y). A strict contraction forces x=y.
    return inverse && SectionContracts(ContractionOf<3>(*inverse, j).Matrix);
}

/// The root's box strictly inside the pair's: a across S's box, the foot
/// in C's.
[[nodiscard]] bool RootInside(const PiecePair& pp, const bool acrossU, const IntervalsN<3>& x)
{
    return Inside(x[0], AcrossOf(pp.S.Box, acrossU)) && Inside(x[1], pp.C.Box.X) &&
           Inside(x[2], pp.C.Box.Y);
}

/// The height and its slope along b at the root of fact 3: h = n . (S - C)
/// and h_b = nu . S_b, nu the co-normal of C at the foot.
struct ValleyHeight {
    Interval Height;
    Interval Slope;
};

/// h and h_b at the root, enclosed over its box, on every piece it meets.
[[nodiscard]] std::optional<ValleyHeight> HeightAtRoot(const PiecePair& pp, const NodeFrame& f,
                                                       const bool acrossU, const IntervalsN<3>& x,
                                                       const double along)
{
    const Interval b{along};
    const std::optional<Jet> at = JetOverBox(pp.S, acrossU ? x[0] : b, acrossU ? b : x[0]);
    const std::optional<Jet> on = JetOverBox(pp.C, x[1], x[2]);
    if (!at || !on) {
        return std::nullopt;
    }
    const std::optional<Matrix2> inverse = InverseOf(ProjectedJacobian(f, on->Pu, on->Pv));
    if (!inverse) {
        return std::nullopt;
    }
    const Bounds nu = CoNormal(f, *inverse, *on);
    return ValleyHeight{DotOf(f.N, MinusOf(at->P, on->P)), DotOf(nu, acrossU ? at->Pv : at->Pu)};
}

/// Facts 4 and 5 from the Hessian's enclosure over the box, the root's a
/// and the height there: the valley crosses neither side a = a0 nor
/// a = a1, and |h| along it is at most the tolerance.
[[nodiscard]] bool ValleySpans(const Matrix2& hessian, const bool acrossU, const Interval& across,
                               const Interval& along, const Interval& root, const ValleyHeight& at,
                               const double tolerance)
{
    const std::size_t a = acrossU ? 0 : 1;
    const std::size_t b = 1 - a;
    const Interval& haa = hessian[a][a];
    const Interval& hab = hessian[a][b];
    const Interval& hbb = hessian[b][b];
    if (!ExcludesZero(haa) || !hab.IsBounded() || !hbb.IsBounded()) {
        return false;
    }
    const Interval d{0.0, (Interval{along.GetUpper()} - Interval{along.GetLower()}).GetUpper()};
    const Interval low = haa * (Interval{across.GetLower()} - root) + hab * d;
    const Interval high = haa * (Interval{across.GetUpper()} - root) + hab * d;
    if (!ExcludesZero(low) || !ExcludesZero(high) || !((low * high).GetUpper() < 0.0)) {
        return false;
    }
    const Interval da = -(hab / haa) * d;
    const Interval height =
        at.Height + at.Slope * d +
        Interval{0.5} * (haa * Squared(da) + Interval{2.0} * hab * da * d + hbb * Squared(d));
    return height.GetUpper() <= tolerance && height.GetLower() >= -tolerance;
}

/// One proved box of a trace: its ends on the edges b = b0 and b = b1, the
/// boxes of S and C it settles, the plane of its frame and where the
/// valley leaves it, in doubles, for the next box.
struct ValleyBox {
    Seed From;
    Seed To;
    Box2 OnS;
    Box2 OnC;
    std::array<Vec3, 2> Plane;
    ValleyPoint End;
    ValleyEndpoint FirstRoot;
    ValleyEndpoint LastRoot;
    Box2 NarrowSource;
    Interval AcrossSlope;
};

/// A seed at a root, in the pair's own order (S, C); nothing when its
/// point is not enclosed.
[[nodiscard]] std::optional<Seed> SeedAtRoot(const PiecePair& pp, const bool acrossU,
                                             const IntervalsN<3>& x, const double along)
{
    const std::array<double, 3> m = MidpointsOf<3>(x);
    const Point2 uv = OnSmall(acrossU, m[0], along);
    const BoxPiece* small = PieceAt(pp.S, uv);
    if (small == nullptr) {
        return std::nullopt;
    }
    return Seed{Middle(XyzOver(small->P, Interval{uv.X}, Interval{uv.Y})), uv, Point2{m[1], m[2]}};
}

/// The valley's points at the ends and the middle of a step, in doubles.
struct ValleyGuesses {
    ValleyPoint First;
    ValleyPoint Middle;
    ValleyPoint Last;
};

/// The valley's points, in doubles, at the start, middle and end of a step.
[[nodiscard]] std::optional<ValleyGuesses> GuessesOver(const ValleyTrace& t,
                                                       const std::array<Vec3, 2>& e,
                                                       const ValleyPoint& start,
                                                       const Interval& along)
{
    const std::optional<ValleyPoint> first = ValleyAt(t, e, start, along.GetLower());
    const std::optional<ValleyPoint> middle =
        first ? ValleyAt(t, e, *first, Midpoint(along)) : std::nullopt;
    const std::optional<ValleyPoint> last =
        middle ? ValleyAt(t, e, *middle, along.GetUpper()) : std::nullopt;
    if (!last) {
        return std::nullopt;
    }
    return ValleyGuesses{*first, *middle, *last};
}

/// How far short of a side of its grid, in the grid's steps, an end is still
/// moved a step on. A valley on a line of symmetry puts the ends exactly on
/// the grid. Without a margin they stayed there, the settled region as narrow
/// as its band, or moved a whole step on, as the guess's last bit fell; and
/// the narrow regions leave a strip beside the valley where the surfaces are
/// so near that the search cuts it finely.
constexpr double SnapMargin = 0.25;

/// The interval widened outward to a dyadic grid of its stretch: each end
/// moved to the nearest multiple at least SnapMargin steps on, from the stretch's lower end, of the
/// largest power of two no more than half the interval's width, and kept in
/// the stretch. The regions of consecutive steps then share most of their
/// sides, which the search cuts patches along: sides a rounding apart would
/// slice them into slivers. A larger box only asks more of the proof.
[[nodiscard]] Interval Snapped(const Interval& x, const Interval& stretch)
{
    const double width = Width(x);
    if (!(width > 0.0) || !std::isfinite(width)) {
        return x;
    }
    const double grid = std::ldexp(1.0, std::ilogb(width) - 1);
    const double origin = stretch.GetLower();
    const double lower = origin + std::floor((x.GetLower() - origin) / grid - SnapMargin) * grid;
    const double upper = origin + std::ceil((x.GetUpper() - origin) / grid + SnapMargin) * grid;
    return Intersection(Interval{std::min(lower, x.GetLower()), std::max(upper, x.GetUpper())},
                        stretch);
}

/// The hull of three numbers, inflated.
[[nodiscard]] Interval Around3(const double x, const double y, const double z, const double by)
{
    return Inflated(Interval{std::min({x, y, z}), std::max({x, y, z})}, by);
}

/// The boxes a step is proved on. S's: the step along b, and across a the
/// valley's guessed extent and, either side, as far again as the step is
/// long in space or as the band (BandAt), whichever is wider. C's: the
/// guessed feet and, either side, how far S's box reaches over C by the
/// projections' Jacobians at the middle. Guesses: the proof checks what it
/// needs of both boxes.
struct ValleyBoxes {
    Box2 OnS;
    Box2 OnC;
};

/// How many tolerances the surfaces part by at the band's sides, at least,
/// and at most where the band stays narrow against the curvature.
constexpr double BandTolerances = 8.0;
constexpr double WideBandTolerances = 32.0;

/// The widest a band past BandTolerances may be, as a part of the radius
/// 1 / h_aa of the relative curvature: over a wider one the Hessian's
/// enclosure is too loose for the convexity proof (a cone near its apex).
constexpr double BandOfRadius = 0x1p-4;

/// The half-width across, in S's parameter a, of the band about the valley
/// past which the surfaces part by some BandTolerances tolerances: with h_aa
/// the relative normal curvature (II_S - II_C)(S_a, S_a) at the point,
/// h - h(valley) is about h_aa (a - phi)^2 / 2. The region a trace settles
/// spans the band, so that the pairs of patches left outside it are proved
/// apart; nearer, the surfaces are within the tolerance of each other, and
/// no pair there could be. A guess: the proof checks the box it sizes.
[[nodiscard]] std::optional<double> BandAt(const ValleyTrace& t, const ValleyJets& at,
                                           const double tolerances)
{
    const auto m = [](const Bounds& b) { return MiddleVec(b); };
    const Vec3 cu = m(at.C.Pu);
    const Vec3 cv = m(at.C.Pv);
    const Vec3 normal = Cross(cu, cv);
    const double length = Length(normal);
    if (!(length > 0.0)) {
        return std::nullopt;
    }
    const Vec3 n = normal / length;
    const Vec3 sa = m(t.AcrossU ? at.S.Pu : at.S.Pv);
    const Vec3 saa = m(t.AcrossU ? at.S.Puu : at.S.Pvv);
    // S_a = alpha C_u + beta C_v in the tangent plane, by C's metric.
    const double e = Dot(cu, cu);
    const double f = Dot(cu, cv);
    const double g = Dot(cv, cv);
    const double det = e * g - f * f;
    if (!(det > 0.0)) {
        return std::nullopt;
    }
    const double x = Dot(sa, cu);
    const double y = Dot(sa, cv);
    const double alpha = (g * x - f * y) / det;
    const double beta = (e * y - f * x) / det;
    const double onC = alpha * alpha * Dot(m(at.C.Puu), n) +
                       2.0 * alpha * beta * Dot(m(at.C.Puv), n) + beta * beta * Dot(m(at.C.Pvv), n);
    const double curvature = std::abs(Dot(saa, n) - onC);
    if (!(curvature > 0.0) || !std::isfinite(curvature)) {
        return std::nullopt;
    }
    const auto parting = [&](const double count) {
        return std::sqrt(2.0 * count * t.Tolerance / curvature);
    };
    return std::max(parting(BandTolerances),
                    std::min(parting(tolerances), BandOfRadius / curvature));
}

/// S's box across: the guesses' extent and, either side, as far as the step
/// is long in space, or as the band where the box is wide.
[[nodiscard]] std::optional<Interval> AcrossOver(const ValleyTrace& t, const ValleyJets& at,
                                                 const ValleyGuesses& g, const Interval& along,
                                                 const bool wide, const double tolerances)
{
    const Vec3 sa = MiddleVec(t.AcrossU ? at.S.Pu : at.S.Pv);
    const Vec3 sb = MiddleVec(t.AcrossU ? at.S.Pv : at.S.Pu);
    const double speed = Length(sa);
    const std::optional<double> band = speed > 0.0 ? BandAt(t, at, tolerances) : std::nullopt;
    if (!band) {
        return std::nullopt;
    }
    const double step = Width(along) * Length(sb) / speed;
    const double reach = wide ? std::max(step, *band) : step;
    const Interval stretch = AcrossRange(t);
    const Interval hull =
        Intersection(Around3(g.First.Across, g.Middle.Across, g.Last.Across, reach), stretch);
    if (hull.IsEmpty()) {
        return std::nullopt;
    }
    return wide ? Snapped(hull, stretch) : hull;
}

/// How far, along each vector of the plane, C's second partials at the
/// middle carry its point over a parameter reach (du, dv): the quadratic
/// term of its projection, each part in absolute value. A guess, as the
/// box it sizes is: the proof checks the box.
[[nodiscard]] std::array<double, 2> CoverBend(const std::array<Vec3, 2>& e, const ValleyJets& at,
                                              const std::array<double, 2>& reach)
{
    const Vec3 uu = MiddleVec(at.C.Puu);
    const Vec3 uv = MiddleVec(at.C.Puv);
    const Vec3 vv = MiddleVec(at.C.Pvv);
    std::array<double, 2> bend{};
    for (std::size_t k = 0; k < bend.size(); ++k) {
        bend[k] = 0.5 * std::abs(Dot(e[k], uu)) * reach[0] * reach[0] +
                  std::abs(Dot(e[k], uv)) * reach[0] * reach[1] +
                  0.5 * std::abs(Dot(e[k], vv)) * reach[1] * reach[1];
    }
    return bend;
}

/// C's box: the guessed feet and, either side, how far S's box reaches over
/// C by the projections' Jacobians at the middle, and across the band by
/// the bend of C's parameter lines too (CoverBend).
[[nodiscard]] std::optional<Box2> CoverOver(const ValleyTrace& t, const std::array<Vec3, 2>& e,
                                            const ValleyJets& at, const ValleyGuesses& g,
                                            const Box2& onS, const bool wide)
{
    const auto m = [](const Bounds& b) { return MiddleVec(b); };
    // dq = [e . C_u, e . C_v]; its inverse takes S's steps to C's.
    const double q00 = Dot(e[0], m(at.C.Pu));
    const double q01 = Dot(e[0], m(at.C.Pv));
    const double q10 = Dot(e[1], m(at.C.Pu));
    const double q11 = Dot(e[1], m(at.C.Pv));
    const double det = q00 * q11 - q01 * q10;
    if (!(std::abs(det) > 0.0)) {
        return std::nullopt;
    }
    const auto onC = [&](const Vec3& step, const double by) {
        const double x = Dot(e[0], step) * by;
        const double y = Dot(e[1], step) * by;
        return std::array{std::abs((q11 * x - q01 * y) / det), std::abs((q00 * y - q10 * x) / det)};
    };
    const std::array<double, 2> ru = onC(m(at.S.Pu), Width(onS.X));
    const std::array<double, 2> rv = onC(m(at.S.Pv), Width(onS.Y));
    std::array<double, 2> reach{ru[0] + rv[0], ru[1] + rv[1]};
    if (wide) {
        // Over the band C's parameter lines bend in the plane (a cone's
        // circles away along its generator), so the image of a parameter
        // box is not the parallelogram of the Jacobian: as much farther as
        // C's second partials carry it over the first-order reach.
        const std::array<double, 2> bend = CoverBend(e, at, reach);
        reach[0] += (std::abs(q11) * bend[0] + std::abs(q01) * bend[1]) / std::abs(det);
        reach[1] += (std::abs(q00) * bend[1] + std::abs(q10) * bend[0]) / std::abs(det);
    }
    const Box2& domain = CoverDomain(t);
    const Interval cu =
        Intersection(Around3(g.First.OnC.X, g.Middle.OnC.X, g.Last.OnC.X, reach[0]), domain.X);
    const Interval cv =
        Intersection(Around3(g.First.OnC.Y, g.Middle.OnC.Y, g.Last.OnC.Y, reach[1]), domain.Y);
    if (cu.IsEmpty() || cv.IsEmpty()) {
        return std::nullopt;
    }
    return wide ? Box2{Snapped(cu, domain.X), Snapped(cv, domain.Y)} : Box2{cu, cv};
}

/// A step's boxes on S and C, narrow about the valley or wide across the band.
[[nodiscard]] std::optional<ValleyBoxes> BoxesOver(const ValleyTrace& t,
                                                   const std::array<Vec3, 2>& e,
                                                   const ValleyGuesses& g, const Interval& along,
                                                   const bool wide, const double tolerances)
{
    const std::optional<ValleyJets> at = JetsAt(t, g.Middle);
    const std::optional<Interval> across =
        at ? AcrossOver(t, *at, g, along, wide, tolerances) : std::nullopt;
    if (!across) {
        return std::nullopt;
    }
    const Box2 onS = t.AcrossU ? Box2{*across, along} : Box2{along, *across};
    const std::optional<Box2> onC = CoverOver(t, e, *at, g, onS, wide);
    if (!onC) {
        return std::nullopt;
    }
    return ValleyBoxes{onS, *onC};
}

/// Facts 1 and 2 on the wide pair, the band the step settles (S's box
/// across it, and C's covering it): C a graph, S over it, and h_aa of one
/// sign all over the band, so that each line across it holds at most one
/// zero of h_a. A Hessian's enclosure over the band is wide, so the valley
/// itself is proved on the narrow pair inside it (ProvedValley).
[[nodiscard]] bool ConvexAcross(const ValleyTrace& t, const PiecePair& pp, const NodeFrame& frame)
{
    const std::optional<Matrix2> hessian =
        PiecesCovered(pp, frame) ? PiecesHessian(pp, frame) : std::nullopt;
    const std::size_t a = t.AcrossU ? 0 : 1;
    return hessian && ExcludesZero((*hessian)[a][a]);
}

/// The preconditioner of a section's Krawczyk operator over a box and what
/// it leaves of the Jacobian there.
struct SectionOperator {
    DoubleMatrix<3> Inverse;
    IntervalMatrix<3> Rest;
};

/// The operator over a box inside the pieces, its Jacobian enclosed on the
/// box alone and its rest an outward-rounded contraction; nothing otherwise.
[[nodiscard]] std::optional<SectionOperator> SectionOperatorOver(const PiecePair& pp,
                                                                 const NodeFrame& frame,
                                                                 const ValleySection& section,
                                                                 const IntervalsN<3>& box)
{
    const Box2 source = SectionImage(section, box[0]);
    const Box2 cover{box[1], box[2]};
    if (!Contains(pp.S.Box, source) || !Contains(pp.C.Box, cover)) {
        return std::nullopt;
    }
    const auto s = JetOverBox(pp.S, source.X, source.Y);
    const auto c = JetOverBox(pp.C, cover.X, cover.Y);
    if (!s || !c) {
        return std::nullopt;
    }
    const auto j = SectionJacobianOf(*s, *c, frame, section);
    if (!BoundedMatrix<3>(j)) {
        return std::nullopt;
    }
    DoubleMatrix<3> middle{};
    for (std::size_t k = 0; k < middle.size(); ++k) {
        middle[k] = MidpointsOf<3>(j[k]);
    }
    const auto inverse = Inverted<3>(middle);
    if (!inverse) {
        return std::nullopt;
    }
    IntervalMatrix<3> rest = ContractionOf<3>(*inverse, j).Matrix;
    if (!SectionContracts(rest)) {
        return std::nullopt;
    }
    return SectionOperator{*inverse, rest};
}

/// Whether the Krawczyk image lies strictly inside the box in every
/// coordinate: existence and uniqueness of the root there.
[[nodiscard]] bool StrictlyInside(const IntervalsN<3>& image, const IntervalsN<3>& box)
{
    for (std::size_t k = 0; k < box.size(); ++k) {
        if (!image[k].IsBounded() || image[k].IsEmpty() || !Inside(image[k], box[k])) {
            return false;
        }
    }
    return true;
}

/// A root's enclosure narrowed by the operator until tight or stalled.
/// Existence and uniqueness were established on the first box; meeting it
/// with the Krawczyk image keeps the root, so strict inclusion need not be
/// proved again on a smaller one.
[[nodiscard]] std::optional<IntervalsN<3>>
NarrowedSectionRoot(const PiecePair& pp, const NodeFrame& frame, const ValleySection& section,
                    const SectionOperator& op, IntervalsN<3> root)
{
    for (int k = 0; k < 8; ++k) {
        const auto centre = MidpointsOf<3>(root);
        const auto next = Narrowed<3>(root, centre, SectionResidual(pp, frame, section, centre),
                                      op.Inverse, op.Rest);
        if (!next) {
            return std::nullopt;
        }
        const bool stalled = !(TotalWidth<3>(*next) < 0.75 * TotalWidth<3>(root));
        root = *next;
        if (stalled || Tight<3>(root)) {
            break;
        }
    }
    return Tight<3>(root) ? std::optional{root} : std::nullopt;
}

/// A box of an atlas tiled n by n and each tile by the atlas's pieces: the
/// same box as PiecesOver's in smaller pieces, each with a tighter jet.
[[nodiscard]] std::optional<TiledBox> PiecesOverGrid(const Atlas& atlas, const Box2& box,
                                                     const int n)
{
    TiledBox out{box, {}, {}};
    const auto cut = [n](const Interval& x, const int k) {
        return k == n ? x.GetUpper() : x.GetLower() + Width(x) * k / n;
    };
    for (int i = 0; i < n; ++i) {
        for (int j = 0; j < n; ++j) {
            std::optional<TiledBox> tile =
                PiecesOver(atlas, Box2{Interval{cut(box.X, i), cut(box.X, i + 1)},
                                       Interval{cut(box.Y, j), cut(box.Y, j + 1)}});
            if (!tile) {
                return std::nullopt;
            }
            out.Over = out.Each.empty() ? tile->Over : HullOf(out.Over, tile->Over);
            std::ranges::move(tile->Each, std::back_inserter(out.Each));
        }
    }
    return out;
}

/// ConvexAcross over the same boxes with C's in a grid of smaller pieces.
/// Where C's box spans a large angle of a tightly curved surface (a cone
/// near its apex), the Hessian's enclosure over the box as one piece holds
/// zero though h_aa has one sign; the hull over the pieces of a grid
/// encloses the same Hessian over the same box, more tightly.
[[nodiscard]] bool ConvexAcrossRefined(const ValleyTrace& t, const PiecePair& wide,
                                       const NodeFrame& frame)
{
    constexpr int Grid = 4;
    std::optional<TiledBox> cover = PiecesOverGrid(t.C.Of, wide.C.Box, Grid);
    return cover && ConvexAcross(t, PiecePair{wide.S, std::move(*cover)}, frame);
}

/// Enclose the Jacobian only on the candidate section box, not the
/// entire step. A root candidate is accepted only with strict Krawczyk
/// inclusion and an outward-rounded contraction on this local box.
[[nodiscard]] std::optional<IntervalsN<3>> CertifiedSectionBox(const PiecePair& pp,
                                                               const NodeFrame& frame,
                                                               const ValleySection& section,
                                                               const IntervalsN<3>& box)
{
    const std::optional<SectionOperator> op = SectionOperatorOver(pp, frame, section, box);
    if (!op) {
        return std::nullopt;
    }
    const auto m = MidpointsOf<3>(box);
    const auto image =
        SectionImageOf(box, m, SectionResidual(pp, frame, section, m), op->Inverse, op->Rest);
    if (!StrictlyInside(image, box)) {
        return std::nullopt;
    }
    return NarrowedSectionRoot(pp, frame, section, *op, image);
}

/// Try bounded local boxes around a numerical seed. The seed itself
/// proves nothing; the complete section still belongs to a step whose
/// covered graph and transverse convexity are independently checked.
[[nodiscard]] std::optional<IntervalsN<3>> EndpointNear(const PiecePair& pp, const NodeFrame& frame,
                                                        const ValleySection& section,
                                                        const std::array<double, 3>& seed)
{
    const IntervalsN<3> domain{section.Parameter, pp.C.Box.X, pp.C.Box.Y};
    for (const int exponent : {-10, -7, -4, -1}) {
        IntervalsN<3> local{};
        bool interior = true;
        for (std::size_t k = 0; k < local.size(); ++k) {
            const double radius = std::ldexp(Width(domain[k]), exponent);
            local[k] = Intersection(domain[k], Inflated(Interval{seed[k]}, radius));
            interior = interior && !local[k].IsEmpty() && Width(local[k]) > 0.0;
        }
        if (!interior) {
            continue;
        }
        const auto root = CertifiedSectionBox(pp, frame, section, local);
        if (root) {
            return root;
        }
    }
    return std::nullopt;
}

/// Certify one endpoint, using the Newton guess or the old whole-step
/// isolation as a second seed. Neither a small residual nor the legacy
/// isolation's narrowed box alone establishes existence.
[[nodiscard]] std::optional<IntervalsN<3>> ProvedEndpoint(const PiecePair& pp,
                                                          const NodeFrame& frame,
                                                          const bool acrossU, const double along,
                                                          const ValleyPoint& guess)
{
    const auto section = CoordinateSection(pp.S.Box, acrossU, along);
    auto root = EndpointNear(pp, frame, section, {guess.Across, guess.OnC.X, guess.OnC.Y});
    if (!root) {
        const auto candidate = ValleyRoot(pp, frame, acrossU, along);
        if (candidate.Outcome == Isolation::Unique) {
            root = EndpointNear(pp, frame, section, MidpointsOf<3>(candidate.Box));
        }
    }
    return root && RootInside(pp, acrossU, *root) ? root : std::nullopt;
}

/// Fact 3 at both ends of the step: each root isolated, strictly inside the
/// pair's boxes.
[[nodiscard]] std::optional<std::array<IntervalsN<3>, 2>>
RootsAtEnds(const PiecePair& pp, const NodeFrame& frame, const bool acrossU, const Interval& along,
            const ValleyGuesses& guesses)
{
    const auto first = ProvedEndpoint(pp, frame, acrossU, along.GetLower(), guesses.First);
    const auto last = ProvedEndpoint(pp, frame, acrossU, along.GetUpper(), guesses.Last);
    if (!first || !last) {
        return std::nullopt;
    }
    return std::array{*first, *last};
}

/// The two endpoint roots and the enclosed implicit derivative da/db.
struct ValleyProof {
    std::array<IntervalsN<3>, 2> Roots;
    Interval Slope;
};

/// Facts 1 to 5 on the narrow pair (S's box, C's box) in a frame, from b =
/// along's lower end to its upper: the two roots and slope, or nothing.
/// The pair lies inside the band ConvexAcross proved.
[[nodiscard]] std::optional<ValleyProof> ProvedValley(const ValleyTrace& t, const PiecePair& pp,
                                                      const NodeFrame& frame, const Interval& along,
                                                      const ValleyGuesses& guesses)
{
    const std::optional<Matrix2> hessian =
        PiecesCovered(pp, frame) ? PiecesHessian(pp, frame) : std::nullopt;
    const std::optional<std::array<IntervalsN<3>, 2>> roots =
        hessian ? RootsAtEnds(pp, frame, t.AcrossU, along, guesses) : std::nullopt;
    if (!roots) {
        return std::nullopt;
    }
    const std::optional<ValleyHeight> at =
        HeightAtRoot(pp, frame, t.AcrossU, (*roots)[0], along.GetLower());
    if (!at || !ValleySpans(*hessian, t.AcrossU, AcrossOf(pp.S.Box, t.AcrossU), along,
                            (*roots)[0][0], *at, t.Tolerance)) {
        return std::nullopt;
    }
    const std::size_t a = t.AcrossU ? 0 : 1;
    return ValleyProof{*roots, -(*hessian)[a][1 - a] / (*hessian)[a][a]};
}

/// The narrow and the wide boxes of a step, the narrow inside the wide.
struct StepBoxes {
    ValleyBoxes Narrow;
    ValleyBoxes Wide;
};

/// Both pairs of boxes of a step, or nothing unless the narrow lie in the wide.
[[nodiscard]] std::optional<StepBoxes> StepBoxesOver(const ValleyTrace& t,
                                                     const std::array<Vec3, 2>& e,
                                                     const ValleyGuesses& g, const Interval& along,
                                                     const double tolerances)
{
    const std::optional<ValleyBoxes> narrow = BoxesOver(t, e, g, along, false, tolerances);
    const std::optional<ValleyBoxes> wide = BoxesOver(t, e, g, along, true, tolerances);
    if (!narrow || !wide || !Contains(wide->OnS, narrow->OnS) ||
        !Contains(wide->OnC, narrow->OnC)) {
        return std::nullopt;
    }
    return StepBoxes{*narrow, *wide};
}

/// ConvexAcross over the wide pair, as one piece each or, failing that,
/// with C's box in a grid.
[[nodiscard]] bool ConvexOverBand(const ValleyTrace& t, const PiecePair& wide,
                                  const NodeFrame& frame)
{
    return ConvexAcross(t, wide, frame) || ConvexAcrossRefined(t, wide, frame);
}

/// A step's boxes tiled by the atlases' pieces.
[[nodiscard]] std::optional<PiecePair> PiecesOfBoxes(const ValleyTrace& t, const ValleyBoxes& boxes)
{
    std::optional<TiledBox> small = PiecesOver(t.S.Of, boxes.OnS);
    std::optional<TiledBox> cover = small ? PiecesOver(t.C.Of, boxes.OnC) : std::nullopt;
    if (!cover) {
        return std::nullopt;
    }
    return PiecePair{std::move(*small), std::move(*cover)};
}

/// How far apart two points of a surface over a parameter box can be: the
/// smaller of the diameter of the points' enclosure and, by the mean value
/// theorem along the segment joining their parameters, sup |P_u| times the
/// box's width in u plus sup |P_v| times its width in v. The enclosure of
/// the points over a small box of a large piece is as wide as the rounding
/// of the piece's coordinates, which grows with the surface's distance from
/// the origin; the derivative bound does not. The surface is continuous and
/// smooth on each piece, so the bound holds across the pieces' joins.
[[nodiscard]] double DiameterOver(const Jet& jet, const Box2& box)
{
    const Interval along = Interval{DistanceBetween(jet.Pu).GetUpper()} * Interval{Width(box.X)} +
                           Interval{DistanceBetween(jet.Pv).GetUpper()} * Interval{Width(box.Y)};
    return std::min(DistanceBetween(MinusOf(jet.P, jet.P)).GetUpper(), along.GetUpper());
}

/// The jet over a box of a tiled piece with its points and first
/// derivatives bounded; nothing otherwise.
[[nodiscard]] std::optional<Jet> BoundedJetOver(const TiledBox& pieces, const Box2& box)
{
    std::optional<Jet> jet = JetOverBox(pieces, box.X, box.Y);
    if (!jet || !AllBounded(jet->P) || !AllBounded(jet->Pu) || !AllBounded(jet->Pv)) {
        return std::nullopt;
    }
    return jet;
}

/// Whether S over `source` and C over `cover` are everywhere within the
/// tolerance of each other, and each no wider than the join.
[[nodiscard]] bool WithinCorridor(const PiecePair& pp, const Box2& source, const Box2& cover,
                                  const double tolerance, const double join)
{
    const std::optional<Jet> at = BoundedJetOver(pp.S, source);
    const std::optional<Jet> on = BoundedJetOver(pp.C, cover);
    if (!at || !on) {
        return false;
    }
    return DistanceBetween(MinusOf(at->P, on->P)).GetUpper() <= tolerance &&
           DiameterOver(*at, source) <= join && DiameterOver(*on, cover) <= join;
}

/// A changing-frame interface can have two distinct stationary roots.
/// Enclose the entire convex parameter corridor between them on their
/// common section and cover. Every pair in this corridor must be within
/// the declared tolerance; no root equality is inferred. Both spatial
/// images must also fit within the existing join resolution, because the
/// arc assembler replaces the preceding endpoint by the following one.
[[nodiscard]] bool SectionCorridor(const PiecePair& pp, const ValleyEndpoint& a,
                                   const ValleyEndpoint& b, const double tolerance,
                                   const double join)
{
    if (a.Section.Origin != b.Section.Origin || a.Section.Direction != b.Section.Direction) {
        return false;
    }
    const Interval parameter = Hull(a.Root[0], b.Root[0]);
    const Box2 source = SectionImage(a.Section, parameter);
    const Box2 cover{Hull(a.Root[1], b.Root[1]), Hull(a.Root[2], b.Root[2])};
    if (!Contains(pp.S.Box, source) || !Contains(pp.C.Box, cover)) {
        return false;
    }
    return WithinCorridor(pp, source, cover, tolerance, join);
}

/// Require either a shared root of the same stationary equation or a
/// resolution-sized corridor inside the pair tolerance. The latter is a
/// connection of tolerant representatives, never exact root identity.
[[nodiscard]] bool StepInterface(const ValleyTrace& t, const ValleyBox* previous,
                                 const PiecePair& pp, const PiecePair& wide, const NodeFrame& frame,
                                 const std::array<Vec3, 2>& plane, const ValleyEndpoint& first)
{
    if (previous == nullptr) {
        return true;
    }
    if (previous->Plane == plane) {
        return SharedSectionRoot(pp, frame, previous->LastRoot, first) ||
               SameSectionRootOnHull(wide, frame, previous->LastRoot, first);
    }
    // A change of frame need not have identical stationary roots. Require
    // the entire root hull to lie in both wide settled boxes, not both
    // narrow isolation boxes: the latter are only local proof domains.
    // The replaced endpoint must remain inside either arc's march domain.
    const auto& last = previous->LastRoot;
    const Box2 source = SectionImage(first.Section, Hull(last.Root[0], first.Root[0]));
    const Box2 cover{Hull(last.Root[1], first.Root[1]), Hull(last.Root[2], first.Root[2])};
    return Contains(previous->OnS, source) && Contains(previous->OnC, cover) &&
           SectionCorridor(wide, last, first, t.Tolerance, t.Join);
}

/// A step's pieces over its wide boxes, S convex across the valley there,
/// and over its narrow ones.
struct StepPieces {
    PiecePair Wide;
    PiecePair Narrow;
};

/// Both pairs of pieces of a step; nothing when either cannot be tiled or
/// S is not proved convex across the valley over the wide one.
[[nodiscard]] std::optional<StepPieces> StepPiecesOver(const ValleyTrace& t, const NodeFrame& frame,
                                                       const StepBoxes& boxes)
{
    std::optional<PiecePair> wide = PiecesOfBoxes(t, boxes.Wide);
    if (!wide || !ConvexOverBand(t, *wide, frame)) {
        return std::nullopt;
    }
    std::optional<PiecePair> narrow = PiecesOfBoxes(t, boxes.Narrow);
    if (!narrow) {
        return std::nullopt;
    }
    return StepPieces{std::move(*wide), std::move(*narrow)};
}

/// One step of a trace, with the chosen band width and the certified
/// interface to its previous step: the box proved, or nothing.
[[nodiscard]] std::optional<ValleyBox>
ProvedStepWith(const ValleyTrace& t, const ValleyPoint& start, const Interval& along,
               const ValleyBox* previous, const double tolerances)
{
    const std::optional<NodeFrame> frame = FrameAbout(NormalOnC(t, start.OnC));
    if (!frame) {
        return std::nullopt;
    }
    const std::array<Vec3, 2> e{MiddleVec(frame->E1), MiddleVec(frame->E2)};
    const std::optional<ValleyGuesses> guesses = GuessesOver(t, e, start, along);
    const std::optional<StepBoxes> boxes =
        guesses ? StepBoxesOver(t, e, *guesses, along, tolerances) : std::nullopt;
    std::optional<StepPieces> pieces = boxes ? StepPiecesOver(t, *frame, *boxes) : std::nullopt;
    if (!pieces) {
        return std::nullopt;
    }
    const std::optional<PiecePair> wide{std::move(pieces->Wide)};
    const std::optional<PiecePair> pp{std::move(pieces->Narrow)};
    const auto proof = ProvedValley(t, *pp, *frame, along, *guesses);
    if (!proof) {
        return std::nullopt;
    }
    const auto& roots = proof->Roots;
    const std::optional<Seed> from = SeedAtRoot(*pp, t.AcrossU, roots[0], along.GetLower());
    const std::optional<Seed> to = SeedAtRoot(*pp, t.AcrossU, roots[1], along.GetUpper());
    if (!from || !to) {
        return std::nullopt;
    }
    const ValleyEndpoint first{CoordinateSection(pp->S.Box, t.AcrossU, along.GetLower()), pp->C.Box,
                               roots[0]};
    if (!StepInterface(t, previous, *pp, *wide, *frame, e, first)) {
        return std::nullopt;
    }
    const ValleyEndpoint last{CoordinateSection(pp->S.Box, t.AcrossU, along.GetUpper()), pp->C.Box,
                              roots[1]};
    return ValleyBox{*from, *to,  boxes->Wide.OnS, boxes->Wide.OnC, e, guesses->Last,
                     first, last, pp->S.Box,       proof->Slope};
}

/// Try the wider band first, then the original band, without dropping
/// the endpoint or interface proof on either attempt.
[[nodiscard]] std::optional<ValleyBox> ProvedStep(const ValleyTrace& t, const ValleyPoint& start,
                                                  const Interval& along, const ValleyBox* previous)
{
    auto box = ProvedStepWith(t, start, along, previous, WideBandTolerances);
    return box ? box : ProvedStepWith(t, start, along, previous, BandTolerances);
}

/// The valley's point on S's edge b = b0, walked back from a point of it in
/// doubles; nothing when the valley is lost on the way.
[[nodiscard]] std::optional<ValleyPoint> WalkedBack(const ValleyTrace& t, ValleyPoint p)
{
    const double target = t.Row.GetLower();
    const double from = p.Along;
    for (int k = 1; k <= ValleyWalk; ++k) {
        const double along = k == ValleyWalk ? target : from + (target - from) * k / ValleyWalk;
        const std::optional<ValleyPoint> next = ValleyNear(t, p, along);
        if (!next) {
            return std::nullopt;
        }
        p = *next;
    }
    return p;
}

/// The boxes of the valley across the whole of S's patch, each proved, the
/// step along b halved where one is not and doubled where one is; nothing
/// unless they reach from edge to edge. With a box `before`, the first step
/// is proved to continue it, by the interface check every later step has
/// with the one before it.
[[nodiscard]] std::optional<std::vector<ValleyBox>>
BoxesAcross(const ValleyTrace& t, const ValleyPoint& start, const ValleyBox* const before = nullptr,
            const double stepFraction = 0.125)
{
    const Interval range = t.Row;
    const double longest = stepFraction * Width(range);
    const double shortest = std::ldexp(Width(range), -ValleyHalvings);
    std::vector<ValleyBox> boxes;
    ValleyPoint p = start;
    double at = range.GetLower();
    double step = longest;
    while (at < range.GetUpper()) {
        if (boxes.size() >= ValleyBoxLimit || !(step >= shortest)) {
            return std::nullopt;
        }
        // No sliver at the end: a last step up to a quarter longer.
        const double to = at + 1.25 * step >= range.GetUpper() ? range.GetUpper() : at + step;
        const ValleyBox* previous = boxes.empty() ? before : &boxes.back();
        std::optional<ValleyBox> box = ProvedStep(t, p, Interval{at, to}, previous);
        if (!box) {
            step *= 0.5;
            continue;
        }
        p = box->End;
        at = to;
        step = std::min(2.0 * step, longest);
        boxes.push_back(std::move(*box));
    }
    return boxes;
}

/// Whether nothing found so far lies in a box's region: no arc of a pair of
/// patches and no settled region shares area with it on both surfaces. A
/// branch already found there would otherwise be reported twice.
[[nodiscard]] bool NothingFoundIn(const Box2& onA, const Box2& onB, const Findings& found)
{
    const auto shares = [](const Box2& box, const std::vector<Box2>& boxes) {
        return std::ranges::any_of(boxes,
                                   [&](const Box2& other) { return HasAreaOverlap(box, other); });
    };
    const bool arc = std::ranges::any_of(found.Arcs, [&](const Arc& a) {
        return HasAreaOverlap(onA, a.BoxA) && HasAreaOverlap(onB, a.BoxB);
    });
    const bool region = std::ranges::any_of(found.Regions, [&](const NodeRegion& r) {
        return shares(onA, r.OnA) && shares(onB, r.OnB);
    });
    return !arc && !region;
}

/// The trace's boxes into arcs and settled regions. Each box's far end is
/// the next one's near end, found in the next one's frame, so that the arcs
/// join exactly.
void RecordValley(const ValleyTrace& t, std::vector<ValleyBox> boxes, Findings& found)
{
    for (std::size_t k = 0; k + 1 < boxes.size(); ++k) {
        boxes[k].To = boxes[k + 1].From;
    }
    const auto ordered = [&](const Seed& seed) { return t.SmallIsA ? seed : Swapped(seed); };
    for (const ValleyBox& box : boxes) {
        const Box2& onA = t.SmallIsA ? box.OnS : box.OnC;
        const Box2& onB = t.SmallIsA ? box.OnC : box.OnS;
        found.Arcs.push_back({ordered(box.From), ordered(box.To), Vec3{}, onA, onB,
                              TangentChart{t.SmallIsA, t.AcrossU, box.Plane[0], box.Plane[1]}});
        found.Regions.push_back({{onA}, {onB}});
    }
    found.Tangent = std::array{t.SmallIsA, t.AcrossU};
}

/// The boxes of a trace as settled regions alone: the valley in them is
/// proved, and its arcs are another trace's.
void RecordSettled(const ValleyTrace& t, const std::vector<ValleyBox>& boxes, Findings& found)
{
    for (const ValleyBox& box : boxes) {
        found.Regions.push_back(
            {{t.SmallIsA ? box.OnS : box.OnC}, {t.SmallIsA ? box.OnC : box.OnS}});
    }
}

/// A trace from a point of the valley: walked back to S's edge, proved box
/// by box to the other edge, and recorded when nothing was found there.
[[nodiscard]] bool TraceValley(const ValleyTrace& t, const ValleyPoint& at, Findings& found)
{
    const std::optional<ValleyPoint> start = WalkedBack(t, at);
    std::optional<std::vector<ValleyBox>> boxes = start ? BoxesAcross(t, *start) : std::nullopt;
    if (!boxes || boxes->empty()) {
        return false;
    }
    for (const ValleyBox& box : *boxes) {
        if (!NothingFoundIn(t.SmallIsA ? box.OnS : box.OnC, t.SmallIsA ? box.OnC : box.OnS,
                            found)) {
            return false;
        }
    }
    RecordValley(t, std::move(*boxes), found);
    return true;
}

/// A full-domain trace limited to one side of an interior cut. Its
/// continuation direction is chosen independently of the other leg.
struct ValleyLeg {
    ValleyTrace Trace;
    bool Lower;
    std::vector<ValleyBox> Boxes;
    /// The same trace proved on past the cut, each step continuing the one
    /// before it: settled regions without arcs (TraceTurning).
    std::vector<ValleyBox> Beyond{};
};

/// The box and endpoint of a leg at its interior, not boundary, end.
[[nodiscard]] const ValleyBox& InnerBox(const ValleyLeg& leg)
{
    return leg.Lower ? leg.Boxes.back() : leg.Boxes.front();
}

/// The root enclosure at the interior end of the leg.
[[nodiscard]] const ValleyEndpoint& InnerRoot(const ValleyLeg& leg)
{
    return leg.Lower ? InnerBox(leg).LastRoot : InnerBox(leg).FirstRoot;
}

/// The numerical representative at the interior end.
[[nodiscard]] const Seed& InnerSeed(const ValleyLeg& leg)
{
    return leg.Lower ? InnerBox(leg).To : InnerBox(leg).From;
}

/// The stretch past a leg's cut that the leg's trace is proved on as well:
/// a guess at how far the valley stays within the tolerance of the corner
/// the two legs leave between them (TraceTurning); nothing when the cut is
/// too near S's edge for it.
[[nodiscard]] std::optional<Interval> RowBeyond(const Interval& domain, const double cut,
                                                const bool lower)
{
    const double reach = 0x1p-5 * Width(domain);
    const Interval row = lower ? Interval{cut, cut + reach} : Interval{cut - reach, cut};
    if (!(domain.GetLower() < row.GetLower() && row.GetUpper() < domain.GetUpper())) {
        return std::nullopt;
    }
    return row;
}

/// The boxes of a trace over two abutting rows, the second continuing the
/// first: every step, the one across the join included, passes the
/// interface check of BoxesAcross.
[[nodiscard]] std::optional<std::array<std::vector<ValleyBox>, 2>>
BoxesAcrossBoth(const ValleyTrace& t, const Interval& first, const Interval& second,
                const ValleyPoint& at)
{
    const ValleyTrace head{t.S, t.C, first, t.SmallIsA, t.AcrossU, t.Tolerance, t.Join};
    const ValleyTrace tail{t.S, t.C, second, t.SmallIsA, t.AcrossU, t.Tolerance, t.Join};
    const auto start = WalkedBack(head, at);
    auto boxes = start ? BoxesAcross(head, *start) : std::nullopt;
    if (!boxes || boxes->empty()) {
        return std::nullopt;
    }
    auto more = BoxesAcross(tail, boxes->back().End, &boxes->back());
    if (!more || more->empty()) {
        return std::nullopt;
    }
    return std::array{std::move(*boxes), std::move(*more)};
}

/// Prove an entire leg from a real source-domain edge to an interior cut.
/// The original interval step verifier, including all interface checks,
/// is used unchanged on the shortened row.
[[nodiscard]] std::optional<ValleyLeg> ProveLeg(const ValleyTrace& t, const ValleyPoint& at,
                                                const double cut, const bool lower)
{
    const Interval domain = AcrossOf(t.S.Of.Searched, !t.AcrossU);
    if (!(domain.GetLower() < cut && cut < domain.GetUpper())) {
        return std::nullopt;
    }
    const Interval row =
        lower ? Interval{domain.GetLower(), cut} : Interval{cut, domain.GetUpper()};
    const ValleyTrace trace{t.S, t.C, row, t.SmallIsA, t.AcrossU, t.Tolerance, t.Join};
    const auto start = WalkedBack(trace, at);
    auto boxes = start ? BoxesAcross(trace, *start) : std::nullopt;
    if (!boxes || boxes->empty()) {
        return std::nullopt;
    }
    return ValleyLeg{trace, lower, std::move(*boxes)};
}

/// The leg of ProveLeg with its trace proved on past the cut over
/// RowBeyond, as one chain of steps; nothing when that stretch is not
/// proved, and the caller falls back on the leg alone.
[[nodiscard]] std::optional<ValleyLeg> ProveLegBeyond(const ValleyTrace& t, const ValleyPoint& at,
                                                      const double cut, const bool lower)
{
    const Interval domain = AcrossOf(t.S.Of.Searched, !t.AcrossU);
    const std::optional<Interval> beyond = RowBeyond(domain, cut, lower);
    if (!beyond) {
        return std::nullopt;
    }
    const Interval row =
        lower ? Interval{domain.GetLower(), cut} : Interval{cut, domain.GetUpper()};
    auto both = lower ? BoxesAcrossBoth(t, row, *beyond, at) : BoxesAcrossBoth(t, *beyond, row, at);
    if (!both) {
        return std::nullopt;
    }
    const ValleyTrace trace{t.S, t.C, row, t.SmallIsA, t.AcrossU, t.Tolerance, t.Join};
    return ValleyLeg{trace, lower, std::move((*both)[lower ? 0 : 1]),
                     std::move((*both)[lower ? 1 : 0])};
}

/// The first leg of a turning trace: proved on past its cut where that
/// can be, and to the cut alone otherwise.
[[nodiscard]] std::optional<ValleyLeg> FirstLeg(const ValleyTrace& t, const ValleyPoint& at,
                                                const double cut, const bool lower)
{
    auto beyond = ProveLegBeyond(t, at, cut, lower);
    return beyond ? std::move(beyond) : ProveLeg(t, at, cut, lower);
}

/// A source parameter box containing the stationary root.
[[nodiscard]] Box2 EndpointSource(const ValleyEndpoint& e)
{
    return SectionImage(e.Section, e.Root[0]);
}

/// The cover parameter box containing the stationary root.
[[nodiscard]] Box2 EndpointCover(const ValleyEndpoint& e)
{
    return {e.Root[1], e.Root[2]};
}

/// Rectangular hull in the original parameter chart.
[[nodiscard]] Box2 ValleyHull(const Box2& a, const Box2& b)
{
    return {Hull(a.X, b.X), Hull(a.Y, b.Y)};
}

/// The first leg occupies b <= cut (lower) or b >= cut (upper).
/// A second-leg enclosure is wholly beyond that half when this holds.
[[nodiscard]] bool BeyondCut(const Interval& across, const double cut, const bool lower)
{
    return lower ? across.GetLower() > cut : across.GetUpper() < cut;
}

/// A second-leg arc is outside the first leg's half. Either its entire
/// narrow strip proves this, or its implicit derivative is of one sign
/// and both endpoint enclosures are beyond the cut.
[[nodiscard]] bool ArcBeyondCut(const ValleyLeg& leg, const ValleyBox& box, const double cut,
                                const bool lower)
{
    if (BeyondCut(AcrossOf(box.NarrowSource, leg.Trace.AcrossU), cut, lower)) {
        return true;
    }
    return ExcludesZero(box.AcrossSlope) && BeyondCut(box.FirstRoot.Root[0], cut, lower) &&
           BeyondCut(box.LastRoot.Root[0], cut, lower);
}

/// How far along its row the second leg's innermost arc can run on the
/// first leg's side of the cut: with a moving away at speed at least m, no
/// farther than max(0, cut - a0) / m. From the interval implicit
/// derivative, not the guesses or sampled polylines; nothing when the
/// speed is not bounded away from zero.
[[nodiscard]] std::optional<double> SwitchReach(const ValleyLeg& first, const ValleyLeg& second,
                                                const double cut)
{
    const Interval root = InnerRoot(second).Root[0];
    const Interval slope = InnerBox(second).AcrossSlope * Interval{second.Lower ? -1.0 : 1.0} *
                           Interval{first.Lower ? 1.0 : -1.0};
    if (!(slope.GetLower() > 0.0) || !slope.IsBounded()) {
        return std::nullopt;
    }
    const Interval depth = first.Lower ? Interval{cut} - root : root - Interval{cut};
    const Interval reach = Interval{std::max(0.0, depth.GetUpper())} / slope;
    return reach.IsBounded() ? std::optional{reach.GetUpper()} : std::nullopt;
}

/// The part of S's box of the second leg's innermost arc that the arc may
/// occupy on the first leg's side of its cut (SwitchReach).
[[nodiscard]] std::optional<Box2> SwitchOverlap(const ValleyLeg& first, const ValleyLeg& second)
{
    const double cut = first.Lower ? first.Trace.Row.GetUpper() : first.Trace.Row.GetLower();
    const std::optional<double> reach = SwitchReach(first, second, cut);
    if (!reach) {
        return std::nullopt;
    }
    const ValleyBox& box = InnerBox(second);
    const double b = second.Lower ? second.Trace.Row.GetUpper() : second.Trace.Row.GetLower();
    const Interval along =
        second.Lower ? Interval{b} - Interval{0.0, *reach} : Interval{b} + Interval{0.0, *reach};
    const Interval a = Hull(InnerRoot(second).Root[0], Interval{cut});
    const Box2 band = second.Trace.AcrossU ? Box2{a, along} : Box2{along, a};
    return Box2{Intersection(band.X, box.NarrowSource.X), Intersection(band.Y, box.NarrowSource.Y)};
}

/// All other arcs of the second leg must be wholly outside the first
/// leg's half. The innermost arc has the separate overlap certificate.
[[nodiscard]] bool RemainingArcsBeyond(const ValleyLeg& first, const ValleyLeg& second)
{
    const double cut = first.Lower ? first.Trace.Row.GetUpper() : first.Trace.Row.GetLower();
    const ValleyBox* inner = &InnerBox(second);
    return std::ranges::all_of(second.Boxes, [&](const ValleyBox& box) {
        return &box == inner || ArcBeyondCut(second, box, cut, first.Lower);
    });
}

/// Both root enclosures must be in the other step's wide region.
/// Thus the two independently settled regions really overlap at the
/// interface, not merely at nearby world-space samples.
[[nodiscard]] bool SwitchDomainsMeet(const ValleyLeg& first, const ValleyLeg& second)
{
    const ValleyEndpoint& a = InnerRoot(first);
    const ValleyEndpoint& b = InnerRoot(second);
    return Contains(InnerBox(first).OnS, EndpointSource(b)) &&
           Contains(InnerBox(first).OnC, EndpointCover(b)) &&
           Contains(InnerBox(second).OnS, EndpointSource(a)) &&
           Contains(InnerBox(second).OnC, EndpointCover(a));
}

/// Verify a direction-changing interface in the original charts. The
/// endpoint parameter corridor stays within tolerance and all possible
/// overlap of the two representative arcs is contained within the
/// existing spatial join threshold. Do not equate their distinct
/// stationary equations or enlarge their settled regions.
[[nodiscard]] bool SwitchCorridor(const ValleyLeg& first, const ValleyLeg& second,
                                  const Box2& overlap)
{
    const auto& t = first.Trace;
    const ValleyEndpoint& a = InnerRoot(first);
    const ValleyEndpoint& b = InnerRoot(second);
    const ValleyBoxes wide{ValleyHull(InnerBox(first).OnS, InnerBox(second).OnS),
                           ValleyHull(InnerBox(first).OnC, InnerBox(second).OnC)};
    const auto pp = PiecesOfBoxes(t, wide);
    if (!pp) {
        return false;
    }
    const Box2 s = ValleyHull(EndpointSource(a), EndpointSource(b));
    const Box2 c = ValleyHull(EndpointCover(a), EndpointCover(b));
    const Box2 all = ValleyHull(s, overlap);
    // S over the roots and all the overlap: the roots' box lies in it, so
    // its gap to C and its width bound theirs.
    return WithinCorridor(*pp, all, c, t.Tolerance, t.Join) &&
           Distance(InnerSeed(first).Position, InnerSeed(second).Position) <= t.Join;
}

/// Certify the switch before recording either leg.
[[nodiscard]] bool ProvedSwitch(const ValleyLeg& first, const ValleyLeg& second)
{
    if (!SwitchDomainsMeet(first, second) || !RemainingArcsBeyond(first, second)) {
        return false;
    }
    const auto overlap = SwitchOverlap(first, second);
    return overlap && SwitchCorridor(first, second, *overlap);
}

/// Try the other coordinate, with its cut a small dyadic step into the
/// first leg's side. This is a guess to create a genuine overlap; all
/// acceptance is by ProvedSwitch using the unchanged tolerance and join.
[[nodiscard]] std::optional<ValleyLeg> SwitchedLeg(const ValleyLeg& first, const bool lower)
{
    const auto& t = first.Trace;
    const Seed& seed = InnerSeed(first);
    const Point2& uv = seed.OnA; // ValleyBox seeds are in source/cover order.
    const ValleyPoint guess{t.AcrossU ? uv.Y : uv.X, t.AcrossU ? uv.X : uv.Y, seed.OnB};
    const Interval domain = AcrossRange(t);
    const ValleyTrace next{t.S, t.C, domain, t.SmallIsA, !t.AcrossU, t.Tolerance, t.Join};
    // A single fixed offset can be too small to enclose both roots or
    // too large for the join corridor. These are guesses only: every
    // candidate still has to pass the identical interval switch proof.
    // Start from the correct extremum of the certified first root, not
    // its numerical representative. The second leg's row then contains
    // the entire first endpoint enclosure, even for a tight overlap.
    const Interval root = AcrossOf(EndpointSource(InnerRoot(first)), t.AcrossU);
    for (const int exponent : {-28, -32, -24}) {
        const double offset = std::ldexp(Width(domain), exponent);
        const double cut = lower ? root.GetUpper() + offset : root.GetLower() - offset;
        auto leg = ProveLeg(next, guess, cut, lower);
        if (leg && ProvedSwitch(first, *leg)) {
            return leg;
        }
    }
    return std::nullopt;
}

/// A full source period is available only across a proved smooth seam.
/// The cover must stay in one ordinary chart for this first closed trace.
[[nodiscard]] bool PeriodicRow(const ValleyTrace& t)
{
    const Atlas& s = t.S.Of;
    const Atlas& c = t.C.Of;
    const bool smooth = t.AcrossU ? s.SmoothClosedV : s.SmoothClosedU;
    const Interval along = AcrossOf(s.Searched, !t.AcrossU);
    const Interval full = AcrossOf(s.Domain, !t.AcrossU);
    return smooth && along == full && !c.ClosedU && !c.ClosedV;
}

/// Identify the two source sections only using the exact duplicated
/// seam rows and the smooth-seam certificate. Compare the entire root
/// corridor in the first chart, not just the numerical endpoints.
/// The two representatives retain their true parameters for marching.
[[nodiscard]] bool PeriodicInterface(const ValleyTrace& t, const ValleyBox& first,
                                     const ValleyBox& last)
{
    const ValleyEndpoint wrapped{first.FirstRoot.Section, last.LastRoot.Cover, last.LastRoot.Root};
    const auto pp = PiecesOfBoxes(t, {first.OnS, first.OnC});
    return pp && SectionCorridor(*pp, wrapped, first.FirstRoot, t.Tolerance, t.Join) &&
           Distance(first.From.Position, last.To.Position) <= t.Join;
}

/// Trace a closed regular valley over one full source period. Every
/// interior interface uses the original proof; closure uses the periodic
/// corridor. No arcs or regions are committed unless the complete cycle
/// and its closing interface have been certified. The ordinary search
/// must still account for every pair outside the settled band.
[[nodiscard]] bool TracePeriodic(const ValleyTrace& t, const ValleyPoint& at, Findings& found)
{
    if (!PeriodicRow(t) || !found.Arcs.empty() || !found.Regions.empty()) {
        return false;
    }
    const Interval period = AcrossOf(t.S.Of.Searched, !t.AcrossU);
    const ValleyTrace loop{t.S, t.C, period, t.SmallIsA, t.AcrossU, t.Tolerance, t.Join};
    const auto start = WalkedBack(loop, at);
    auto boxes = start ? BoxesAcross(loop, *start) : std::nullopt;
    if (!boxes || boxes->empty() || !PeriodicInterface(loop, boxes->front(), boxes->back())) {
        return false;
    }
    RecordValley(loop, std::move(*boxes), found);
    return true;
}

/// A bounded fallback for an open valley with one direction change.
/// No publication occurs until both legs and their interface are proved.
/// The ordinary global search still carves their settled regions and
/// must account for every other pair. Closed loops, trimmed source
/// charts, multiple switches and operand switches remain unqualified.
[[nodiscard]] bool TraceTurning(const ValleyTrace& t, const ValleyPoint& at, Findings& found)
{
    if (!found.Arcs.empty() || !found.Regions.empty() || t.S.Of.Searched != t.S.Of.Domain ||
        t.C.Of.Searched != t.C.Of.Domain) {
        return false;
    }
    const Interval domain = AcrossOf(t.S.Of.Searched, !t.AcrossU);
    // A chart's midpoint need not lie in a regular overlap with the
    // other chart. Try bounded dyadic alternatives without changing any
    // acceptance test, settlement region, or numerical tolerance.
    for (const double fraction : {0.5, 0.375, 0.625}) {
        const double cut = std::lerp(domain.GetLower(), domain.GetUpper(), fraction);
        for (const bool firstLower : {true, false}) {
            auto first = FirstLeg(t, at, cut, firstLower);
            if (!first) {
                continue;
            }
            for (const bool secondLower : {true, false}) {
                auto second = SwitchedLeg(*first, secondLower);
                if (second) {
                    RecordValley(first->Trace, std::move(first->Boxes), found);
                    RecordValley(second->Trace, std::move(second->Boxes), found);
                    RecordSettled(first->Trace, first->Beyond, found);
                    found.Tangent = std::array{t.SmallIsA, t.AcrossU};
                    return true;
                }
            }
        }
    }
    return false;
}

/// Two adjacent labels of one smooth periodic cover. The translated
/// copy has parameter q - Shift; the original copy keeps q. Only exact
/// binary64 translations of patch bounds and crease knots are admitted.
struct CoverWrap {
    Atlas Chart;
    bool AlongU;
    double Shift;
    double Seam;
};

/// [lo - shift, hi - shift] when both ends are exact in binary64, else
/// nothing: a rounded end would move a patch bound off its own pole net.
[[nodiscard]] std::optional<Interval> ExactTranslated(const Interval& x, const double shift)
{
    const auto lo = ExactMinus(x.GetLower(), shift);
    const auto hi = ExactMinus(x.GetUpper(), shift);
    if (!lo || !hi || !(*lo < *hi)) {
        return std::nullopt;
    }
    return Interval{*lo, *hi};
}

/// Append the copy of the original chart translated by one period: its
/// crease knots, then its patches under translated labels. The pole nets are
/// unchanged. False when any bound or knot does not translate exactly.
[[nodiscard]] bool AppendCoverCopy(CoverWrap& wrap, const Atlas& original)
{
    const auto& creases = wrap.AlongU ? original.CreasesU : original.CreasesV;
    auto& copied = wrap.AlongU ? wrap.Chart.CreasesU : wrap.Chart.CreasesV;
    for (const double k : creases) {
        const auto translated = ExactMinus(k, wrap.Shift);
        if (!translated) {
            return false;
        }
        copied.push_back(*translated);
    }
    for (const Patch& p : original.Patches) {
        const auto axis = ExactTranslated(AcrossOf(p.Parameters, wrap.AlongU), wrap.Shift);
        if (!axis) {
            return false;
        }
        const Box2 label = wrap.AlongU ? Box2{*axis, p.Parameters.Y} : Box2{p.Parameters.X, *axis};
        wrap.Chart.Patches.push_back(MakePatch(label, p.Poles));
    }
    return true;
}

/// Only a complete cover with exactly one proved smooth closing
/// direction may be relabelled.
[[nodiscard]] bool WrapLayout(const Atlas& atlas)
{
    return atlas.Searched == atlas.Domain && atlas.ClosedU != atlas.ClosedV &&
           (atlas.ClosedU ? atlas.SmoothClosedU : atlas.SmoothClosedV);
}

/// Extend the domain only after the translated patches and crease knots
/// have been proved exact. The outer boundaries remain ordinary cuts.
void ExtendCoverChart(CoverWrap& wrap, const Interval& axis)
{
    auto& a = wrap.Chart;
    a.Domain = wrap.AlongU ? Box2{axis, a.Domain.Y} : Box2{a.Domain.X, axis};
    a.Searched = a.Domain;
    a.ClosedU = false;
    a.ClosedV = false;
    a.SmoothClosedU = false;
    a.SmoothClosedV = false;
}

/// The period of the closed axis, exact in binary64 and positive.
[[nodiscard]] std::optional<double> ExactPeriod(const Interval& axis)
{
    const auto period = ExactMinus(axis.GetUpper(), axis.GetLower());
    return period && *period > 0.0 ? std::optional{*period} : std::nullopt;
}

/// The virtual chart is used for proofs and guesses, never for output
/// pcurves. Choose the adjacent period nearest the initial foot.
[[nodiscard]] std::optional<CoverWrap> WrappedCover(const Atlas& original, const Point2& seed)
{
    if (!WrapLayout(original)) {
        return std::nullopt;
    }
    const bool u = original.ClosedU;
    const Interval axis = AcrossOf(original.Domain, u);
    const auto period = ExactPeriod(axis);
    if (!period) {
        return std::nullopt;
    }
    const bool lower = (u ? seed.X : seed.Y) <= Midpoint(axis);
    const double shift = lower ? *period : -*period;
    const double seam = lower ? axis.GetLower() : axis.GetUpper();
    const auto copy = ExactTranslated(axis, shift);
    if (!copy || (lower ? copy->GetUpper() : copy->GetLower()) != seam) {
        return std::nullopt;
    }
    CoverWrap wrap{original, u, shift, seam};
    if (!AppendCoverCopy(wrap, original)) {
        return std::nullopt;
    }
    ExtendCoverChart(wrap, Hull(axis, *copy));
    return wrap;
}

/// A strict side of the seam, as proved by the endpoint root enclosure.
[[nodiscard]] std::optional<bool> WrapSide(const CoverWrap& w, const ValleyEndpoint& end)
{
    const Interval& q = end.Root[w.AlongU ? 1 : 2];
    if (q.GetUpper() < w.Seam) {
        return true;
    }
    if (q.GetLower() > w.Seam) {
        return false;
    }
    return std::nullopt;
}

/// What to add to a wrapped cover coordinate on the given side of the seam
/// to return to the original chart: the shift on the translated copy's side,
/// zero on the original's.
[[nodiscard]] double OriginalShift(const CoverWrap& w, const bool lower)
{
    return lower == (w.Shift > 0.0) ? w.Shift : 0.0;
}

/// The part of a wrapped cover box on one side of the seam, along the
/// wrapped direction; empty when the box lies wholly on the other side.
[[nodiscard]] Interval CoverSideOf(const CoverWrap& w, const Box2& box, const bool lower)
{
    const Interval whole = AcrossOf(w.Chart.Domain, w.AlongU);
    const Interval side =
        lower ? Interval{whole.GetLower(), w.Seam} : Interval{w.Seam, whole.GetUpper()};
    return Intersection(AcrossOf(box, w.AlongU), side);
}

/// Map a settled subregion exactly, not by rounding its bounds outward.
[[nodiscard]] std::optional<Box2> OriginalCoverBox(const CoverWrap& w, const Box2& box,
                                                   const bool lower)
{
    const auto axis = ExactTranslated(CoverSideOf(w, box, lower), -OriginalShift(w, lower));
    if (!axis) {
        return std::nullopt;
    }
    return w.AlongU ? Box2{*axis, box.Y} : Box2{box.X, *axis};
}

/// A wrapped cover box as one or two boxes of the original chart, split at
/// the seam. A side of zero width adds no region. Nothing when a bound does
/// not map back exactly.
[[nodiscard]] std::optional<std::vector<Box2>> OriginalCoverRegions(const CoverWrap& w,
                                                                    const Box2& box)
{
    std::vector<Box2> regions;
    for (const bool lower : {true, false}) {
        const Interval side = CoverSideOf(w, box, lower);
        if (side.IsEmpty() || !(Width(side) > 0.0)) {
            continue;
        }
        const auto mapped = OriginalCoverBox(w, box, lower);
        if (!mapped) {
            return std::nullopt;
        }
        regions.push_back(*mapped);
    }
    return regions.empty() ? std::nullopt : std::optional{std::move(regions)};
}

/// The frame a valley step was proved in: its stored tangent plane's two
/// axes and their cross product, each enclosed.
[[nodiscard]] NodeFrame FrameOfValleyBox(const ValleyBox& box)
{
    return {Exactly(box.Plane[0]), Exactly(box.Plane[1]),
            Exactly(Cross(box.Plane[0], box.Plane[1]))};
}

/// q'(b) = (Dq)^-1 Dp (phi'(b), 1), in the continuation frame.
/// Monotonicity of the wrapped coordinate plus opposite endpoint signs
/// proves a unique seam crossing. Same-side endpoints cannot hide one.
[[nodiscard]] std::optional<Interval> CoverSeamSlope(const PiecePair& pp, const NodeFrame& f,
                                                     const ValleyBox& box, const bool acrossU,
                                                     const bool coverU)
{
    const Matrix2 dp = ProjectedJacobian(f, pp.S.Over.Pu, pp.S.Over.Pv);
    const auto inverse = InverseOf(ProjectedJacobian(f, pp.C.Over.Pu, pp.C.Over.Pv));
    if (!inverse) {
        return std::nullopt;
    }
    const std::size_t a = acrossU ? 0 : 1;
    const std::size_t q = coverU ? 0 : 1;
    const Interval p0 = dp[0][a] * box.AcrossSlope + dp[0][1 - a];
    const Interval p1 = dp[1][a] * box.AcrossSlope + dp[1][1 - a];
    return (*inverse)[q][0] * p0 + (*inverse)[q][1] * p1;
}

/// The stationary system on the seam: unknowns (source across, source
/// along, other cover coordinate), the wrapping coordinate held fixed.
struct CoverSeamSystem {
    const PiecePair& Pieces;
    const NodeFrame& Frame;
    bool AcrossU;
    bool CoverU;
    double Seam;
};

/// The source chart's box of an unknown box (across, along, cover).
[[nodiscard]] Box2 SeamSourceBox(const CoverSeamSystem& s, const IntervalsN<3>& x)
{
    return s.AcrossU ? Box2{x[0], x[1]} : Box2{x[1], x[0]};
}

/// The cover chart's box of an unknown box, degenerate at the seam along the
/// wrapping direction.
[[nodiscard]] Box2 SeamCoverBox(const CoverSeamSystem& s, const IntervalsN<3>& x)
{
    return s.CoverU ? Box2{Interval{s.Seam}, x[2]} : Box2{x[2], Interval{s.Seam}};
}

/// Jets of both surfaces over an unknown box of the seam system, the
/// wrapping coordinate held at the seam.
[[nodiscard]] std::optional<ValleyJets> CoverSeamJets(const CoverSeamSystem& s,
                                                      const IntervalsN<3>& x)
{
    const Box2 onS = SeamSourceBox(s, x);
    const Box2 onC = SeamCoverBox(s, x);
    const auto small = JetOverBox(s.Pieces.S, onS.X, onS.Y);
    const auto cover = JetOverBox(s.Pieces.C, onC.X, onC.Y);
    if (!small || !cover) {
        return std::nullopt;
    }
    return ValleyJets{*small, *cover};
}

/// The seam system's derivative over the given jets. Rows: the two
/// projected coordinates of S - C, then S's across partial against C's
/// normal; columns: source across, source along, other cover coordinate.
[[nodiscard]] IntervalMatrix<3> CoverSeamJacobian(const CoverSeamSystem& sys,
                                                  const ValleyJets& jets)
{
    const Jet& s = jets.S;
    const Jet& c = jets.C;
    const Bounds& sa = sys.AcrossU ? s.Pu : s.Pv;
    const Bounds& sb = sys.AcrossU ? s.Pv : s.Pu;
    const Bounds& saa = sys.AcrossU ? s.Puu : s.Pvv;
    const Bounds& ct = sys.CoverU ? c.Pv : c.Pu;
    const NormalJet n = NormalOf(c);
    const Bounds& nt = sys.CoverU ? n.Nv : n.Nu;
    const NodeFrame& f = sys.Frame;
    return {{{DotOf(f.E1, sa), DotOf(f.E1, sb), -DotOf(f.E1, ct)},
             {DotOf(f.E2, sa), DotOf(f.E2, sb), -DotOf(f.E2, ct)},
             {DotOf(saa, n.N), DotOf(s.Puv, n.N), DotOf(sa, nt)}}};
}

/// The seam system at a point: the projected gap of S and C, and S's across
/// partial against C's normal, which vanishes on the valley. Unbounded when
/// the jets cannot be enclosed, so that no root is proved there.
[[nodiscard]] IntervalsN<3> CoverSeamResidual(const CoverSeamSystem& s,
                                              const std::array<double, 3>& m)
{
    const auto at = CoverSeamJets(s, {Interval{m[0]}, Interval{m[1]}, Interval{m[2]}});
    if (!at) {
        const Interval all = Interval::Everything();
        return {all, all, all};
    }
    const Bounds r = MinusOf(at->S.P, at->C.P);
    const Bounds& sa = s.AcrossU ? at->S.Pu : at->S.Pv;
    return {DotOf(s.Frame.E1, r), DotOf(s.Frame.E2, r), DotOf(sa, CrossOf(at->C.Pu, at->C.Pv))};
}

/// Existence follows independently from the proved continuous foot and
/// its strict endpoint bracket; the interval solver narrows that unique
/// crossing. The entire resulting corridor must meet the original bounds.
[[nodiscard]] std::optional<Seed> CoverSeamRoot(const CoverSeamSystem& s, const double tolerance,
                                                const double join)
{
    const IntervalsN<3> domain{AcrossOf(s.Pieces.S.Box, s.AcrossU),
                               AcrossOf(s.Pieces.S.Box, !s.AcrossU),
                               AcrossOf(s.Pieces.C.Box, !s.CoverU)};
    // Use the hulls of the clipped jets rather than interval evaluation
    // over a whole parameter box, which loses Bernstein cancellation.
    const ValleyJets over{s.Pieces.S.Over, s.Pieces.C.Over};
    const auto root = Krawczyk<3>(domain, CoverSeamJacobian(s, over),
                                  [&](const auto& m) { return CoverSeamResidual(s, m); });
    if (root.Outcome != Isolation::Unique) {
        return std::nullopt;
    }
    const Box2 source = SeamSourceBox(s, root.Box);
    const Box2 coverBox = SeamCoverBox(s, root.Box);
    if (!WithinCorridor(s.Pieces, source, coverBox, tolerance, join)) {
        return std::nullopt;
    }
    const auto m = MidpointsOf<3>(root.Box);
    const auto at = CoverSeamJets(s, {Interval{m[0]}, Interval{m[1]}, Interval{m[2]}});
    if (!at) {
        return std::nullopt;
    }
    const Point2 cover = s.CoverU ? Point2{s.Seam, m[2]} : Point2{m[2], s.Seam};
    return Seed{Middle(at->S.P), OnSmall(s.AcrossU, m[0], m[1]), cover};
}

/// The spatial seam seed is the same for both arcs; only its covering
/// parameter changes. Normal marching and fitting still certify each arc.
[[nodiscard]] Seed OriginalCoverSeed(const CoverWrap& w, Seed seed, const bool lower)
{
    double& q = w.AlongU ? seed.OnB.X : seed.OnB.Y;
    q += OriginalShift(w, lower);
    return seed;
}

/// Queue one arc in the original chart's parameters, on one side of the
/// seam. False unless both ends lie in the step's source box and in its
/// cover box mapped back to that side.
[[nodiscard]] bool AppendWrappedArc(const ValleyTrace& t, const CoverWrap& w, const ValleyBox& box,
                                    const bool lower, Seed from, Seed to, Findings& pending)
{
    const auto cover = OriginalCoverBox(w, box.OnC, lower);
    from = OriginalCoverSeed(w, from, lower);
    to = OriginalCoverSeed(w, to, lower);
    if (!cover || !Contains(*cover, from.OnB) || !Contains(*cover, to.OnB) ||
        !Contains(box.OnS, from.OnA) || !Contains(box.OnS, to.OnA)) {
        return false;
    }
    const auto ordered = [&](const Seed& seed) { return t.SmallIsA ? seed : Swapped(seed); };
    const Box2& onA = t.SmallIsA ? box.OnS : *cover;
    const Box2& onB = t.SmallIsA ? *cover : box.OnS;
    pending.Arcs.push_back({ordered(from), ordered(to), Vec3{}, onA, onB,
                            TangentChart{t.SmallIsA, t.AcrossU, box.Plane[0], box.Plane[1]}});
    return true;
}

/// Queue the region a step settles, its cover box mapped back to the
/// original chart on each side of the seam it reaches.
[[nodiscard]] bool AppendWrappedRegion(const ValleyTrace& t, const CoverWrap& w,
                                       const ValleyBox& box, Findings& pending)
{
    auto cover = OriginalCoverRegions(w, box.OnC);
    if (!cover) {
        return false;
    }
    if (t.SmallIsA) {
        pending.Regions.push_back({{box.OnS}, std::move(*cover)});
    } else {
        pending.Regions.push_back({std::move(*cover), {box.OnS}});
    }
    return true;
}

/// Publish both chart representatives only after isolating the unique
/// crossing in the wrapped proof and proving its tolerance corridor.
[[nodiscard]] bool AppendSeamCrossing(const ValleyTrace& t, const CoverWrap& w,
                                      const ValleyBox& box, const CoverSeamSystem& system,
                                      const bool firstLower, Findings& pending)
{
    const auto seam = CoverSeamRoot(system, t.Tolerance, t.Join);
    return seam && AppendWrappedArc(t, w, box, firstLower, box.From, *seam, pending) &&
           AppendWrappedArc(t, w, box, !firstLower, *seam, box.To, pending);
}

/// A proved step is either on one true chart, or split once at a certified
/// seam root. Its complete settled region is mapped back on both sides.
[[nodiscard]] std::optional<bool> AppendWrappedStep(const ValleyTrace& t, const CoverWrap& w,
                                                    const ValleyBox& box, Findings& pending)
{
    const auto first = WrapSide(w, box.FirstRoot);
    const auto last = WrapSide(w, box.LastRoot);
    const auto pp = PiecesOfBoxes(t, {box.NarrowSource, box.FirstRoot.Cover});
    if (!first || !last || !pp) {
        return std::nullopt;
    }
    const NodeFrame frame = FrameOfValleyBox(box);
    const auto slope = CoverSeamSlope(*pp, frame, box, t.AcrossU, w.AlongU);
    if (!slope || !ExcludesZero(*slope) || !AppendWrappedRegion(t, w, box, pending)) {
        return std::nullopt;
    }
    if (*first == *last) {
        const bool added = AppendWrappedArc(t, w, box, *first, box.From, box.To, pending);
        return added ? std::optional{false} : std::nullopt;
    }
    const CoverSeamSystem system{*pp, frame, t.AcrossU, w.AlongU, w.Seam};
    const bool added = AppendSeamCrossing(t, w, box, system, *first, pending);
    return added ? std::optional{true} : std::nullopt;
}

/// Keep the original interface proof. In the virtual chart shared
/// endpoints can be replaced as usual, but never across an ambiguous seam.
[[nodiscard]] bool WrapInterfaces(const CoverWrap& w, std::vector<ValleyBox>& boxes)
{
    for (std::size_t k = 0; k + 1 < boxes.size(); ++k) {
        const auto last = WrapSide(w, boxes[k].LastRoot);
        if (!last || last != WrapSide(w, boxes[k + 1].FirstRoot)) {
            return false;
        }
        boxes[k].To = boxes[k + 1].From;
    }
    return true;
}

/// Map every proved step back to the original chart and record the arcs and
/// regions together, only when the whole trace crosses the seam exactly once.
/// On false, nothing has been recorded.
[[nodiscard]] bool RecordWrapped(const ValleyTrace& t, const CoverWrap& w,
                                 std::vector<ValleyBox> boxes, Findings& found)
{
    if (boxes.empty() || !WrapInterfaces(w, boxes)) {
        return false;
    }
    Findings pending;
    std::size_t crossings = 0;
    for (const ValleyBox& box : boxes) {
        const auto crossed = AppendWrappedStep(t, w, box, pending);
        if (!crossed) {
            return false;
        }
        crossings += static_cast<std::size_t>(*crossed);
    }
    if (crossings != 1) {
        return false;
    }
    found.Arcs = std::move(pending.Arcs);
    found.Regions = std::move(pending.Regions);
    found.Tangent = std::array{t.SmallIsA, t.AcrossU};
    return true;
}

/// First bounded wrapped-cover slice: an open source row, one exact
/// periodic cover direction, one isolated seam crossing. No settlement
/// until all steps, chart interfaces and both seam representatives hold.
[[nodiscard]] bool TraceWrappedCover(const ValleyTrace& t, const ValleyPoint& at, Findings& found)
{
    if (!found.Arcs.empty() || !found.Regions.empty() || t.S.Of.ClosedU || t.S.Of.ClosedV ||
        t.Row != AcrossOf(t.S.Of.Searched, !t.AcrossU)) {
        return false;
    }
    const auto wrap = WrappedCover(t.C.Of, at.OnC);
    if (!wrap) {
        return false;
    }
    AtlasNets cover = NetsFor(wrap->Chart);
    const ValleyTrace trace{t.S, cover, t.Row, t.SmallIsA, t.AcrossU, t.Tolerance, t.Join};
    const auto start = WalkedBack(trace, at);
    // A non-midpoint dyadic partition avoids placing the common symmetric
    // seam exactly on a step endpoint. It changes no proof or budget.
    auto boxes = start ? BoxesAcross(trace, *start, nullptr, 3.0 / 32.0) : std::nullopt;
    return boxes && RecordWrapped(trace, *wrap, std::move(*boxes), found);
}

/// The valley traces in turn: a closed source row, an open row, a cover
/// crossed at its seam, then a turning valley. The first to prove its whole
/// trace records it.
[[nodiscard]] bool TryValleyTrace(const ValleyTrace& t, const ValleyPoint& at, Findings& found)
{
    return TracePeriodic(t, at, found) || TraceValley(t, at, found) ||
           TraceWrappedCover(t, at, found) || TraceTurning(t, at, found);
}

/// Where a pair's cells (S's, C's) may hold a valley within the tolerance:
/// its point on the middle line of S's cell, in the cells, the surfaces
/// there within the tolerance of each other and h's slope along b no more
/// than would part them by the tolerance over the patch. A guess, to spare
/// a trace where there is no tangency: a transverse pair has a valley too,
/// along which the surfaces part.
/// Whether the surfaces at a point of the valley are within the tolerance
/// of each other and h's slope along b would not part them by it over S's
/// patch.
[[nodiscard]] bool NearTangent(const ValleyTrace& t, const ValleyPoint& p)
{
    const std::optional<ValleyJets> at = JetsAt(t, p);
    if (!at) {
        return false;
    }
    const Vec3 normal = Cross(MiddleVec(at->C.Pu), MiddleVec(at->C.Pv));
    const double length = Length(normal);
    const double gap = Distance(Middle(at->S.P), Middle(at->C.P));
    if (!(length > 0.0) || !(gap <= t.Tolerance)) {
        return false;
    }
    const double slope = std::abs(Dot(MiddleVec(t.AcrossU ? at->S.Pv : at->S.Pu), normal)) / length;
    return slope * Width(t.Row) <= t.Tolerance;
}

/// A candidate for the valley in a pair's cells (see NearTangent), or
/// nothing: its point on the middle line of S's cell, in that cell, its
/// foot anywhere in C's searched domain. A pair whose cells meet the valley
/// only at a side, where S's row or C's knot lines end, has no point of it
/// inside both, and is settled only by the region of the trace of the row
/// it lies in; that trace is started from it.
[[nodiscard]] std::optional<ValleyPoint> ValleyCandidate(const ValleyTrace& t, const Box2& cellS,
                                                         const Box2& cellC)
{
    const Interval across = t.AcrossU ? cellS.X : cellS.Y;
    const Interval along = t.AcrossU ? cellS.Y : cellS.X;
    const ValleyPoint guess{Midpoint(across), Midpoint(along),
                            Point2{Midpoint(cellC.X), Midpoint(cellC.Y)}};
    const std::optional<ValleyPoint> p = ValleyNear(t, guess, guess.Along);
    // A valley on a side of the cell, such as a knot line, converges to
    // either side of it by roundings: a guess a sliver outside still counts.
    const bool inside = p && Contains(Inflated(across, 0x1p-24 * Width(across)), p->Across);
    return inside && NearTangent(t, *p) ? p : std::nullopt;
}

/// Whether a trace was tried over the same patches and failed.
[[nodiscard]] bool FailedBefore(const Findings& found, const FailedTrace& tried)
{
    return std::ranges::any_of(found.FailedTraces, [&](const FailedTrace& f) {
        return f.OnS == tried.OnS && f.OnC == tried.OnC && f.SmallIsA == tried.SmallIsA &&
               f.AcrossU == tried.AcrossU;
    });
}

/// The Bezier patches of S and C the pair's cells lie in, S the one of A
/// when smallIsA.
struct TracePatches {
    const Patch* S;
    const Patch* C;
};

/// The Bezier patches of the searched atlases that hold the pair's cells.
[[nodiscard]] std::optional<TracePatches>
PatchesHolding(const PatchPair& pair, const SearchSettings& s, const bool smallIsA)
{
    const Patch* small =
        Holding(smallIsA ? *s.OnA : *s.OnB, (smallIsA ? pair.A : pair.B).Parameters);
    const Patch* cover =
        Holding(smallIsA ? *s.OnB : *s.OnA, (smallIsA ? pair.B : pair.A).Parameters);
    if (small == nullptr || cover == nullptr) {
        return std::nullopt;
    }
    return TracePatches{small, cover};
}

/// One trace, S's parameter `acrossU` across, from a candidate in the
/// pair's cells; a failure is remembered against the Bezier patches
/// holding them.
[[nodiscard]] bool TriedTrace(const PatchPair& pair, const ValleyTrace& t,
                              const TracePatches& patches, Findings& found)
{
    const FailedTrace tried{patches.S->Parameters, patches.C->Parameters, t.SmallIsA, t.AcrossU};
    if ((found.Tangent && *found.Tangent != std::array{t.SmallIsA, t.AcrossU}) ||
        FailedBefore(found, tried)) {
        return false;
    }
    const Box2& cellS = (t.SmallIsA ? pair.A : pair.B).Parameters;
    const Box2& cellC = (t.SmallIsA ? pair.B : pair.A).Parameters;
    const std::optional<ValleyPoint> at = ValleyCandidate(t, cellS, cellC);
    if (!at) {
        return false;
    }
    if (TryValleyTrace(t, *at, found)) {
        return true;
    }
    found.FailedTraces.push_back(tried);
    return false;
}

/// A pair with no advance direction that may lie on a curve of tangency:
/// the valley traced across the row of S's Bezier patches the pair's cell
/// lies in, along the valley from one of its knot lines to the next, and
/// across S's and C's knot lines wherever it runs; with either surface as
/// S and either parameter across, as the search's first trace fixed them.
/// The pair goes back on the stack, to be carved by the regions the trace
/// settled.
[[nodiscard]] bool SettleTangent(const PatchPair& pair, const SearchSettings& s, Findings& found,
                                 std::vector<PatchPair>& stack)
{
    if (s.OnA == nullptr || s.OnB == nullptr) {
        return false;
    }
    AtlasNets onA = NetsFor(*s.OnA);
    AtlasNets onB = NetsFor(*s.OnB);
    for (const bool smallIsA : {true, false}) {
        const std::optional<TracePatches> patches = PatchesHolding(pair, s, smallIsA);
        if (!patches) {
            continue;
        }
        for (const bool acrossU : {true, false}) {
            const ValleyTrace t{smallIsA ? onA : onB,
                                smallIsA ? onB : onA,
                                StretchOf(*patches->S, !acrossU),
                                smallIsA,
                                acrossU,
                                s.Tolerance,
                                s.Join};
            if (TriedTrace(pair, t, *patches, found)) {
                stack.push_back(pair);
                return true;
            }
        }
    }
    return false;
}

} // namespace
} // namespace Stereon::Detail
