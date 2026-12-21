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
// pairs left outside the region it settles can be proved apart. Each box
// becomes an arc, marched on the valley's own system (GenericSSI.cpp,
// "Marching a tangency along a curve"), and a settled region the search
// carves away. The ends lie on S's knot lines or on the boundary of the
// requested domain; the next row's trace finds the same end from its side,
// since along the shared edge S_a is the edge's own tangent. A trace that
// fails over a pair of Bezier patches is not tried again from another pair
// of their cells.
//
// A valley that turns to run along a parameter line of S is handed over
// to a trace with S's other parameter across ("Turning" below).
//
// What is not settled fails closed as before: a curve of tangency that
// leaves S's searched domain across a without turning, or closes up, that
// reaches a knot line or seam of either surface across which the surface is
// not C^1 within a rounding (TangentPieces.hpp), or the boundary of C's
// domain, that ends inside both surfaces, or whose surfaces part by more
// than the tolerance; a turn whose legs' arcs do not meet; and surfaces
// tangent along curves with either surface as S: the first trace fixes it
// for the search.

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

/// S's searched stretch across the valley, a period past either end where
/// the chart wraps: a trace reaches across S's knot lines and seam along the
/// valley (TangentPieces.hpp).
[[nodiscard]] Interval AcrossRange(const ValleyTrace& t)
{
    return ReachAlong(t.S.Of, t.AcrossU);
}

/// C's searched box, likewise reaching across C's seams: a trace's foot
/// reaches across C's knot lines and seams.
[[nodiscard]] Box2 CoverDomain(const ValleyTrace& t)
{
    return Box2{ReachAlong(t.C.Of, true), ReachAlong(t.C.Of, false)};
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
    const std::optional<ValleyJets> at = JetsAt(t, p);
    if (!at) {
        return std::nullopt;
    }
    const auto m = [](const Bounds& b) { return MiddleVec(b); };
    const Jet& s = at->S;
    const Jet& c = at->C;
    const Vec3 sa = m(t.AcrossU ? s.Pu : s.Pv);
    const Vec3 saa = m(t.AcrossU ? s.Puu : s.Pvv);
    const Vec3 r = m(s.P) - m(c.P);
    const Vec3 n = Cross(m(c.Pu), m(c.Pv));
    const Vec3 nu = Cross(m(c.Puu), m(c.Pv)) + Cross(m(c.Pu), m(c.Puv));
    const Vec3 nv = Cross(m(c.Puv), m(c.Pv)) + Cross(m(c.Pu), m(c.Pvv));
    const DoubleMatrix<3> j{{{Dot(e[0], sa), -Dot(e[0], m(c.Pu)), -Dot(e[0], m(c.Pv))},
                             {Dot(e[1], sa), -Dot(e[1], m(c.Pu)), -Dot(e[1], m(c.Pv))},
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

/// S's box along the valley.
[[nodiscard]] Interval AlongOf(const Box2& box, const bool acrossU)
{
    return acrossU ? box.Y : box.X;
}

/// The root of fact 3 on the line b = along of S's box: Krawczyk's operator
/// on e . (S - C) = 0, S_a . N_C = 0 in (a, u_C, v_C), the Jacobian
/// enclosed over the hull of the pieces' jets and the system evaluated on
/// the pieces holding each point. Across a knot line the system is
/// continuous and C^1 on either side (TangentPieces.hpp), so the mean value
/// inclusion the operator rests on holds with that hull.
[[nodiscard]] Isolated<3> ValleyRoot(const PiecePair& pp, const NodeFrame& f, const bool acrossU,
                                     const double along)
{
    const NormalJet n = NormalOf(pp.C.Over);
    const Jet& jc = pp.C.Over;
    const Bounds& sa = acrossU ? pp.S.Over.Pu : pp.S.Over.Pv;
    const Bounds& saa = acrossU ? pp.S.Over.Puu : pp.S.Over.Pvv;
    IntervalMatrix<3> j{};
    j[0] = {DotOf(f.E1, sa), -DotOf(f.E1, jc.Pu), -DotOf(f.E1, jc.Pv)};
    j[1] = {DotOf(f.E2, sa), -DotOf(f.E2, jc.Pu), -DotOf(f.E2, jc.Pv)};
    j[2] = {DotOf(saa, n.N), DotOf(sa, n.Nu), DotOf(sa, n.Nv)};
    const IntervalsN<3> box{AcrossOf(pp.S.Box, acrossU), pp.C.Box.X, pp.C.Box.Y};
    return Krawczyk<3>(box, j, [&](const std::array<double, 3>& m) {
        const Point2 uv = OnSmall(acrossU, m[0], along);
        const BoxPiece* small = PieceAt(pp.S, uv);
        const BoxPiece* cover = PieceAt(pp.C, Point2{m[1], m[2]});
        const std::optional<Jet> s =
            small != nullptr ? JetAt(small->P, small->Nets, Interval{uv.X}, Interval{uv.Y})
                             : std::nullopt;
        const std::optional<Jet> c =
            cover != nullptr ? JetAt(cover->P, cover->Nets, Interval{m[1]}, Interval{m[2]})
                             : std::nullopt;
        if (!s || !c) {
            const Interval all = Interval::Everything();
            return IntervalsN<3>{all, all, all};
        }
        // The surrogates' values ("Allowances at joints"), whose system is
        // continuous across the joints.
        const std::optional<Jet> at = Allowed(*s, pp.S.Joints, Interval{uv.X}, Interval{uv.Y});
        const std::optional<Jet> on = Allowed(*c, pp.C.Joints, Interval{m[1]}, Interval{m[2]});
        const Bounds r = MinusOf(at->P, on->P);
        return IntervalsN<3>{DotOf(f.E1, r), DotOf(f.E2, r),
                             DotOf(acrossU ? at->Pu : at->Pv, CrossOf(on->Pu, on->Pv))};
    });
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
    ValleyPoint Middle;
    ValleyPoint Begin;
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
    const Point3 moved = Middle(XyzOver(small->P, Interval{uv.X}, Interval{uv.Y}));
    const Point3& c = pp.About;
    return Seed{Point3{moved.X + c.X, moved.Y + c.Y, moved.Z + c.Z}, uv, Point2{m[1], m[2]}};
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

/// The interval widened outward to a dyadic grid of its stretch: each end
/// moved to the nearest multiple, from the stretch's lower end, of the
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
    const double lower = origin + std::floor((x.GetLower() - origin) / grid) * grid;
    const double upper = origin + std::ceil((x.GetUpper() - origin) / grid) * grid;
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

/// How many tolerances the surfaces part by at the band's sides.
constexpr double BandTolerances = 8.0;

/// The half-width across, in S's parameter a, of the band about the valley
/// past which the surfaces part by some BandTolerances tolerances: with h_aa
/// the relative normal curvature (II_S - II_C)(S_a, S_a) at the point,
/// h - h(valley) is about h_aa (a - phi)^2 / 2. The region a trace settles
/// spans the band, so that the pairs of patches left outside it are proved
/// apart; nearer, the surfaces are within the tolerance of each other, and
/// no pair there could be. A guess: the proof checks the box it sizes.
[[nodiscard]] std::optional<double> BandAt(const ValleyTrace& t, const ValleyJets& at)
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
    return std::sqrt(2.0 * BandTolerances * t.Tolerance / curvature);
}

/// S's box across: the guesses' extent and, either side, as far as the step
/// is long in space, or as the band where the box is wide.
[[nodiscard]] std::optional<Interval> AcrossOver(const ValleyTrace& t, const ValleyJets& at,
                                                 const ValleyGuesses& g, const Interval& along,
                                                 const bool wide)
{
    const Vec3 sa = MiddleVec(t.AcrossU ? at.S.Pu : at.S.Pv);
    const Vec3 sb = MiddleVec(t.AcrossU ? at.S.Pv : at.S.Pu);
    const double speed = Length(sa);
    const std::optional<double> band = speed > 0.0 ? BandAt(t, at) : std::nullopt;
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

/// C's box: the guessed feet and, either side, how far S's box reaches over
/// C by the projections' Jacobians at the middle.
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
    const Box2& domain = CoverDomain(t);
    const Interval cu =
        Intersection(Around3(g.First.OnC.X, g.Middle.OnC.X, g.Last.OnC.X, ru[0] + rv[0]), domain.X);
    const Interval cv =
        Intersection(Around3(g.First.OnC.Y, g.Middle.OnC.Y, g.Last.OnC.Y, ru[1] + rv[1]), domain.Y);
    if (cu.IsEmpty() || cv.IsEmpty()) {
        return std::nullopt;
    }
    return wide ? Box2{Snapped(cu, domain.X), Snapped(cv, domain.Y)} : Box2{cu, cv};
}

/// A box's side widened outward to a dyadic grid, 2^-32 of the period, where
/// the chart wraps: its labels then move by a period exactly
/// (TangentPieces.hpp, "Across seams").
[[nodiscard]] Interval Gridded(const Atlas& atlas, const bool alongU, const Interval& x)
{
    const double period = PeriodAlong(atlas, alongU);
    if (!(period > 0.0)) {
        return x;
    }
    const double grid = std::ldexp(1.0, std::ilogb(period) - 32);
    const double origin = DomainAlong(atlas, alongU).GetLower();
    return Interval{origin + std::floor((x.GetLower() - origin) / grid) * grid,
                    origin + std::ceil((x.GetUpper() - origin) / grid) * grid};
}

/// A box gridded where either chart direction wraps.
[[nodiscard]] Box2 Gridded(const Atlas& atlas, const Box2& box)
{
    return {Gridded(atlas, true, box.X), Gridded(atlas, false, box.Y)};
}

/// A step's boxes on S and C, narrow about the valley or wide across the band.
[[nodiscard]] std::optional<ValleyBoxes> BoxesOver(const ValleyTrace& t,
                                                   const std::array<Vec3, 2>& e,
                                                   const ValleyGuesses& g, const Interval& along,
                                                   const bool wide)
{
    const std::optional<ValleyJets> at = JetsAt(t, g.Middle);
    const std::optional<Interval> across = at ? AcrossOver(t, *at, g, along, wide) : std::nullopt;
    if (!across) {
        return std::nullopt;
    }
    // Across only: the step along b is the stretch the proof is of.
    const Interval acrossGrid = Gridded(t.S.Of, t.AcrossU, *across);
    const Box2 onS = t.AcrossU ? Box2{acrossGrid, along} : Box2{along, acrossGrid};
    const std::optional<Box2> onC = CoverOver(t, e, *at, g, onS, wide);
    if (!onC) {
        return std::nullopt;
    }
    return ValleyBoxes{onS, Gridded(t.C.Of, *onC)};
}

/// A pair's derivative nets and its jets over the whole of each patch.
struct PairJets {
    SecondNets OnS;
    SecondNets OnC;
    Jet OverS;
    Jet OverC;
};

/// The pair's nets and jets; nothing when a jet cannot be enclosed.
[[nodiscard]] std::optional<PairJets> JetsOfPair(const PatchPair& pair)
{
    SecondNets small = SecondNetsOf(pair.A);
    SecondNets cover = SecondNetsOf(pair.B);
    std::optional<Jet> overS = JetOver(pair.A, small);
    std::optional<Jet> overC = JetOver(pair.B, cover);
    if (!overS || !overC) {
        return std::nullopt;
    }
    return PairJets{std::move(small), std::move(cover), std::move(*overS), std::move(*overC)};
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

/// Fact 3 at both ends of the step: each root isolated, strictly inside the
/// pair's boxes.
[[nodiscard]] std::optional<std::array<IntervalsN<3>, 2>>
RootsAtEnds(const PiecePair& pp, const NodeFrame& frame, const bool acrossU, const Interval& along)
{
    const Isolated<3> first = ValleyRoot(pp, frame, acrossU, along.GetLower());
    const Isolated<3> last = ValleyRoot(pp, frame, acrossU, along.GetUpper());
    const auto good = [&](const Isolated<3>& r) {
        return r.Outcome == Isolation::Unique && RootInside(pp, acrossU, r.Box);
    };
    if (!good(first) || !good(last)) {
        return std::nullopt;
    }
    return std::array{first.Box, last.Box};
}

/// eps of "Allowances at joints" (TangentPieces.hpp): how far the height of
/// S over C may lie from the surrogates', 2 (E_S + E_C) (1 + L), L bounding
/// the gradient (g1, g2) of C's graph over every piece of C's box; zero
/// where neither box reaches across a joint, infinite where L is not
/// enclosed.
[[nodiscard]] double AllowanceOf(const PiecePair& pp, const NodeFrame& f)
{
    const double moved = pp.S.Allowance + pp.C.Allowance;
    if (!(moved > 0.0)) {
        return 0.0;
    }
    Interval slope{0.0};
    for (const BoxPiece& c : pp.C.Each) {
        const std::optional<Matrix2> inverse =
            InverseOf(ProjectedJacobian(f, c.Over.Pu, c.Over.Pv));
        if (!inverse) {
            return Infinity;
        }
        const Interval w1 = DotOf(f.N, c.Over.Pu);
        const Interval w2 = DotOf(f.N, c.Over.Pv);
        const Interval g1 = (*inverse)[0][0] * w1 + (*inverse)[1][0] * w2;
        const Interval g2 = (*inverse)[0][1] * w1 + (*inverse)[1][1] * w2;
        slope = Hull(slope, Interval{MagnitudeOf(g1)} + Interval{MagnitudeOf(g2)});
    }
    return (Interval{2.0} * Interval{moved} * (Interval{1.0} + slope)).GetUpper();
}

/// Facts 1 to 5 on the narrow pair (S's box, C's box) in a frame, from b =
/// along's lower end to its upper: the two roots, or nothing. The pair lies
/// inside the band ConvexAcross proved. Across joints the facts are proved
/// of the surrogates with the tolerance less eps, at most a quarter of it.
[[nodiscard]] std::optional<std::array<IntervalsN<3>, 2>> ProvedValley(const ValleyTrace& t,
                                                                       const PiecePair& pp,
                                                                       const NodeFrame& frame,
                                                                       const Interval& along)
{
    const double eps = AllowanceOf(pp, frame);
    if (!(eps <= 0.25 * t.Tolerance)) {
        return std::nullopt;
    }
    const std::optional<Matrix2> hessian =
        PiecesCovered(pp, frame) ? PiecesHessian(pp, frame) : std::nullopt;
    const std::optional<std::array<IntervalsN<3>, 2>> roots =
        hessian ? RootsAtEnds(pp, frame, t.AcrossU, along) : std::nullopt;
    if (!roots) {
        return std::nullopt;
    }
    const std::optional<ValleyHeight> at =
        HeightAtRoot(pp, frame, t.AcrossU, (*roots)[0], along.GetLower());
    if (!at ||
        !ValleySpans(*hessian, t.AcrossU, AcrossOf(pp.S.Box, t.AcrossU), along, (*roots)[0][0], *at,
                     (Interval{t.Tolerance} - Interval{eps}).GetLower())) {
        return std::nullopt;
    }
    return roots;
}

/// The narrow and the wide boxes of a step, the narrow inside the wide.
struct StepBoxes {
    ValleyBoxes Narrow;
    ValleyBoxes Wide;
};

/// Both pairs of boxes of a step, or nothing unless the narrow lie in the wide.
[[nodiscard]] std::optional<StepBoxes> StepBoxesOver(const ValleyTrace& t,
                                                     const std::array<Vec3, 2>& e,
                                                     const ValleyGuesses& g, const Interval& along)
{
    const std::optional<ValleyBoxes> narrow = BoxesOver(t, e, g, along, false);
    const std::optional<ValleyBoxes> wide = BoxesOver(t, e, g, along, true);
    if (!narrow || !wide || !Contains(wide->OnS, narrow->OnS) ||
        !Contains(wide->OnC, narrow->OnC)) {
        return std::nullopt;
    }
    return StepBoxes{*narrow, *wide};
}

/// A step's boxes tiled by the atlases' pieces, moved about a point.
[[nodiscard]] std::optional<PiecePair> PiecesOfBoxes(const ValleyTrace& t, const ValleyBoxes& boxes,
                                                     const Point3& about)
{
    std::optional<TiledBox> small = PiecesOver(t.S.Of, boxes.OnS, about);
    std::optional<TiledBox> cover = small ? PiecesOver(t.C.Of, boxes.OnC, about) : std::nullopt;
    if (!cover) {
        return std::nullopt;
    }
    return PiecePair{std::move(*small), std::move(*cover), about};
}

/// The point of S at a guess of the valley, in doubles: where a step's
/// pieces are moved about.
[[nodiscard]] std::optional<Point3> PointAt(const ValleyTrace& t, const ValleyPoint& p)
{
    const std::optional<Jet> j = JetAtPoint(t.S, OnSmall(t.AcrossU, p.Across, p.Along));
    return j ? std::optional<Point3>{Middle(j->P)} : std::nullopt;
}

/// The narrow pair of a step tiled by pieces, moved about S's point at the
/// middle guess, once the wide pair is proved convex across (facts 1 and 2).
[[nodiscard]] std::optional<PiecePair> NarrowPieces(const ValleyTrace& t, const StepBoxes& boxes,
                                                    const NodeFrame& frame,
                                                    const ValleyPoint& middle)
{
    const std::optional<Point3> about = PointAt(t, middle);
    const std::optional<PiecePair> wide =
        about ? PiecesOfBoxes(t, boxes.Wide, *about) : std::nullopt;
    return wide && ConvexAcross(t, *wide, frame) ? PiecesOfBoxes(t, boxes.Narrow, *about)
                                                 : std::nullopt;
}

/// One step of a trace, from the valley's point `start` on b = along's
/// lower end to its upper end: the box proved, or nothing.
[[nodiscard]] std::optional<ValleyBox> ProvedStep(const ValleyTrace& t, const ValleyPoint& start,
                                                  const Interval& along)
{
    const std::optional<NodeFrame> frame = FrameAbout(NormalOnC(t, start.OnC));
    if (!frame) {
        return std::nullopt;
    }
    const std::array<Vec3, 2> e{MiddleVec(frame->E1), MiddleVec(frame->E2)};
    const std::optional<ValleyGuesses> guesses = GuessesOver(t, e, start, along);
    const std::optional<StepBoxes> boxes =
        guesses ? StepBoxesOver(t, e, *guesses, along) : std::nullopt;
    const std::optional<PiecePair> pp =
        boxes ? NarrowPieces(t, *boxes, *frame, guesses->Middle) : std::nullopt;
    const std::optional<std::array<IntervalsN<3>, 2>> roots =
        pp ? ProvedValley(t, *pp, *frame, along) : std::nullopt;
    if (!roots) {
        return std::nullopt;
    }
    const std::optional<Seed> from = SeedAtRoot(*pp, t.AcrossU, (*roots)[0], along.GetLower());
    const std::optional<Seed> to = SeedAtRoot(*pp, t.AcrossU, (*roots)[1], along.GetUpper());
    if (!from || !to) {
        return std::nullopt;
    }
    return ValleyBox{*from, *to,           boxes->Wide.OnS, boxes->Wide.OnC,
                     e,     guesses->Last, guesses->Middle, guesses->First};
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

/// Which side of the seams a label lies on, where the chart wraps: the whole
/// periods from the domain's lower end, or nothing within SeamSlack of a
/// seam, where the valley counts as on it.
[[nodiscard]] std::optional<double> SideOf(const Atlas& atlas, const bool alongU, const double x)
{
    const double period = PeriodAlong(atlas, alongU);
    if (!(period > 0.0)) {
        return 0.0;
    }
    const double t = (x - DomainAlong(atlas, alongU).GetLower()) / period;
    const double n = std::round(t);
    if (std::abs(t - n) <= SeamSlack) {
        return std::nullopt;
    }
    return std::floor(t);
}

/// The labels of a valley point where the charts wrap: S's across and C's
/// two parameters.
struct Wrapping {
    const Atlas& Of;
    bool AlongU;
    bool OnS;
};

/// A wrapping label of a valley point.
[[nodiscard]] double LabelOf(const Wrapping& w, const ValleyPoint& p)
{
    return w.OnS ? p.Across : (w.AlongU ? p.OnC.X : p.OnC.Y);
}

/// Whether the valley crosses a seam between two of its points: the label
/// on either side of it, off it at both.
[[nodiscard]] bool CrossesSeamBetween(const Wrapping& w, const ValleyPoint& a, const ValleyPoint& b)
{
    const std::optional<double> sa = SideOf(w.Of, w.AlongU, LabelOf(w, a));
    const std::optional<double> sb = SideOf(w.Of, w.AlongU, LabelOf(w, b));
    return sa && sb && *sa != *sb;
}

/// Halvings of a step to find where the valley's guess crosses a seam.
constexpr int SeamHalvings = 48;

/// Where between two of its points the valley's guess crosses a seam of a
/// wrapping label, by halving, in doubles: the first point found past it.
[[nodiscard]] std::optional<ValleyPoint> SeamCrossing(const ValleyTrace& t, const Wrapping& w,
                                                      ValleyPoint near, ValleyPoint far)
{
    for (int k = 0; k < SeamHalvings; ++k) {
        const double middle = 0.5 * (near.Along + far.Along);
        if (middle == near.Along || middle == far.Along) {
            break;
        }
        const std::optional<ValleyPoint> m = ValleyNear(t, near, middle);
        if (!m) {
            return std::nullopt;
        }
        if (!SideOf(w.Of, w.AlongU, LabelOf(w, *m))) {
            return m;
        }
        (CrossesSeamBetween(w, near, *m) ? far : near) = *m;
    }
    return far;
}

/// The end of a step [from, to] brought back to where the valley's guess
/// first crosses a seam of either surface inside it, so that each box's arc
/// lies on one side of every seam (RecordOf): a pcurve is continuous in its
/// chart. A guess: the proof checks whatever step it is given.
[[nodiscard]] double SeamCut(const ValleyTrace& t, const ValleyPoint& from, const double to)
{
    const std::array<Wrapping, 3> labels{Wrapping{t.S.Of, t.AcrossU, true},
                                         Wrapping{t.C.Of, true, false},
                                         Wrapping{t.C.Of, false, false}};
    const bool any = std::ranges::any_of(
        labels, [](const Wrapping& w) { return PeriodAlong(w.Of, w.AlongU) > 0.0; });
    const std::optional<ValleyPoint> end = any ? ValleyNear(t, from, to) : std::nullopt;
    if (!end) {
        return to;
    }
    double cut = to;
    for (const Wrapping& w : labels) {
        if (!(PeriodAlong(w.Of, w.AlongU) > 0.0) || !CrossesSeamBetween(w, from, *end)) {
            continue;
        }
        const std::optional<ValleyPoint> at = SeamCrossing(t, w, from, *end);
        if (at && at->Along != from.Along &&
            std::abs(at->Along - from.Along) < std::abs(cut - from.Along)) {
            cut = at->Along;
        }
    }
    return cut;
}

/// How much steeper than along b the valley may run across, in space,
/// before a trace hands over to the other parameter (Turning).
constexpr double TurnRatio = 1.25;

/// How steep the valley runs over a proved step: its run across over its
/// run along, in space, from the guesses at the step's ends and S's speeds
/// at its middle.
[[nodiscard]] double SteepnessOf(const ValleyTrace& t, const ValleyBox& box)
{
    const std::optional<ValleyJets> at = JetsAt(t, box.Middle);
    if (!at) {
        return 0.0;
    }
    const double across = Length(MiddleVec(t.AcrossU ? at->S.Pu : at->S.Pv));
    const double along = Length(MiddleVec(t.AcrossU ? at->S.Pv : at->S.Pu));
    const double run = std::abs(box.End.Along - box.Begin.Along) * along;
    return run > 0.0 ? std::abs(box.End.Across - box.Begin.Across) * across / run : 0.0;
}

/// Where a step from `at` toward `to` of the given length ends: no sliver
/// at the end, a last step up to a quarter longer.
[[nodiscard]] double StepEnd(const double at, const double to, const double step)
{
    const double sense = to > at ? 1.0 : -1.0;
    return sense * (to - at) <= 1.25 * step ? to : at + sense * step;
}

/// Whether a leg hands over after a proved step short of its end: the
/// valley ran steeper than TurnRatio over it.
[[nodiscard]] bool TurnsAfter(const ValleyTrace& t, const ValleyBox& box, const bool shortOfEnd)
{
    return shortOfEnd && SteepnessOf(t, box) > TurnRatio;
}

/// The boxes of one leg of a trace, in the order they were proved, and
/// whether it stopped where the valley turned.
struct LegRun {
    std::vector<ValleyBox> Boxes;
    bool Turned = false;
};

/// The boxes of the valley from b = from, where `start` lies, to b = to,
/// either way along, each proved, the step halved where one is not and
/// doubled where one is; nothing unless they reach the end. Where `mayTurn`,
/// it stops after a step short of the end over which the valley runs
/// steeper than TurnRatio.
[[nodiscard]] std::optional<LegRun> RunLeg(const ValleyTrace& t, const ValleyPoint& start,
                                           const double from, const double to, const bool mayTurn)
{
    const double longest = 0.125 * Width(t.Row);
    const double shortest = std::ldexp(Width(t.Row), -ValleyHalvings);
    const double sense = to > from ? 1.0 : -1.0;
    LegRun run;
    ValleyPoint p = start;
    double at = from;
    double step = longest;
    while (sense * (to - at) > 0.0) {
        if (run.Boxes.size() >= ValleyBoxLimit || !(step >= shortest)) {
            return std::nullopt;
        }
        const double next = SeamCut(t, p, StepEnd(at, to, step));
        std::optional<ValleyBox> box =
            ProvedStep(t, p, Interval{std::min(at, next), std::max(at, next)});
        if (!box) {
            step *= 0.5;
            continue;
        }
        p = sense > 0.0 ? box->End : box->Begin;
        at = next;
        step = std::min(2.0 * step, longest);
        const bool steep = mayTurn && TurnsAfter(t, *box, at != to);
        run.Boxes.push_back(std::move(*box));
        if (steep) {
            run.Turned = true;
            return run;
        }
    }
    return run;
}

// --- Turning ------------------------------------------------------------------
//
// A valley that turns to run along a parameter line of S is a graph over
// neither parameter of S over the whole of it. A trace hands over where the
// valley runs steeper than TurnRatio across b, in space, at a point J at the
// end of a proved step: the leg so far settles b up to J's b, and a new leg,
// S's other parameter across, starts at J's a and runs, the way the valley
// goes, to the end of S's Bezier patch along it (or hands over again). Each
// leg is proved exactly as a trace is (facts 1 to 5), so each of its regions
// is accounted for by its own stretch of the valley. About J the two legs'
// regions leave a corner uncovered, past J along both; each leg is proved one
// step further past J, as wide as the other leg's band, and that step's
// region settled without its arc, which the other leg reports: on every line
// of that step the zeros are joined across to the valley, and along the
// valley, within the tolerance, to J. What is left of the corner lies a band
// away from the valley, where the surfaces part by several tolerances.
//
// The two legs' arcs meet at J, each end a root of its own system (h_a = 0
// on b = b_J, h_b = 0 on a = a_J); they coincide where the gradient of h
// vanishes along the valley, as it does where the surfaces touch exactly or
// part by a constant; elsewhere the arcs do not join, and the search fails
// closed (CheckGraph). Charts that wrap do not turn, legs are at most
// LegLimit, and the regions of legs not next to each other may not meet, so
// that a valley that closes up is not reported twice.

/// The legs one trace may have.
constexpr std::size_t LegLimit = 3;

/// One leg: its orientation and row, the boxes whose arcs it reports, and
/// those it settles only (past a turn).
struct Leg {
    ValleyTrace Trace;
    std::vector<ValleyBox> Boxes;
    std::vector<ValleyBox> Extra;
};

/// A guess of the valley seen from the other parameter across.
[[nodiscard]] ValleyPoint Turned(const ValleyPoint& p)
{
    return {p.Along, p.Across, p.OnC};
}

/// The leg after a turn: S's other parameter across, over the stretch of
/// S's Bezier patch along it holding J; nothing where a chart wraps or J
/// lies in no patch.
[[nodiscard]] std::optional<ValleyTrace> TurnedTrace(const ValleyTrace& t, const ValleyPoint& j)
{
    if (t.S.Of.WrapU || t.S.Of.WrapV || t.C.Of.WrapU || t.C.Of.WrapV) {
        return std::nullopt;
    }
    const std::optional<PatchAtPoint> holding = PatchAt(t.S, OnSmall(t.AcrossU, j.Across, j.Along));
    if (!holding) {
        return std::nullopt;
    }
    return ValleyTrace{
        t.S, t.C, StretchOf(*holding->P, t.AcrossU), t.SmallIsA, !t.AcrossU, t.Tolerance, t.Join};
}

/// A step past J the other leg's band wide, proved and settled without its
/// arc; nothing at the end of the row, empty when the leg cannot go on.
[[nodiscard]] std::optional<std::vector<ValleyBox>>
PastTurn(const ValleyTrace& t, const ValleyPoint& j, const double sense, const double width)
{
    const double end = sense > 0.0 ? t.Row.GetUpper() : t.Row.GetLower();
    const double to = sense > 0.0 ? std::min(end, j.Along + width) : std::max(end, j.Along - width);
    if (to == j.Along) {
        return std::vector<ValleyBox>{};
    }
    const std::optional<LegRun> run = RunLeg(t, j, j.Along, to, false);
    if (!run) {
        return std::nullopt;
    }
    return run->Boxes;
}

/// How many of the other leg's bands each leg is proved past a turn.
constexpr double PastTurnBands = 2.0;

/// The band's half-width across at a guess of the valley (BandAt).
[[nodiscard]] std::optional<double> BandNear(const ValleyTrace& t, const ValleyPoint& p)
{
    const std::optional<ValleyJets> at = JetsAt(t, p);
    return at ? BandAt(t, *at) : std::nullopt;
}

/// The point where a leg's last step ends, the way it ran.
[[nodiscard]] const ValleyPoint& EndOf(const ValleyBox& box, const double sense)
{
    return sense > 0.0 ? box.End : box.Begin;
}

/// Both legs' steps past J, each by twice the other leg's band (BandAt);
/// nothing unless both are proved.
[[nodiscard]] std::optional<std::array<std::vector<ValleyBox>, 2>>
PastBoth(const ValleyTrace& old, const ValleyTrace& next, const ValleyPoint& j, const double sense,
         const double turn)
{
    const std::optional<double> bandNew = BandNear(next, Turned(j));
    const std::optional<double> bandOld = BandNear(old, j);
    if (!bandNew || !bandOld) {
        return std::nullopt;
    }
    std::optional<std::vector<ValleyBox>> pastOld =
        PastTurn(old, j, sense, PastTurnBands * *bandNew);
    std::optional<std::vector<ValleyBox>> pastNew =
        PastTurn(next, Turned(j), -turn, PastTurnBands * *bandOld);
    if (!pastOld || !pastNew) {
        return std::nullopt;
    }
    return std::array{std::move(*pastOld), std::move(*pastNew)};
}

/// One turn: the last leg, which ran the way `sense` says and ended at J,
/// handed over to a new leg run from J, both proved past J. The new leg's
/// run and the way it ran, or nothing.
[[nodiscard]] std::optional<std::pair<LegRun, double>> HandOver(std::vector<Leg>& legs,
                                                                const double sense)
{
    const Leg& old = legs.back();
    const ValleyBox& last = old.Boxes.back();
    const ValleyPoint j = EndOf(last, sense);
    const std::optional<ValleyTrace> next = TurnedTrace(old.Trace, j);
    if (!next) {
        return std::nullopt;
    }
    const double turn = j.Across > EndOf(last, -sense).Across ? 1.0 : -1.0;
    std::optional<LegRun> run = RunLeg(
        *next, Turned(j), j.Across, turn > 0.0 ? next->Row.GetUpper() : next->Row.GetLower(), true);
    std::optional<std::array<std::vector<ValleyBox>, 2>> past =
        run && !run->Boxes.empty() ? PastBoth(old.Trace, *next, j, sense, turn) : std::nullopt;
    if (!past) {
        return std::nullopt;
    }
    legs.back().Extra = std::move((*past)[0]);
    legs.push_back({*next, run->Boxes, std::move((*past)[1])});
    return std::pair{std::move(*run), turn};
}

/// The legs of a trace from `start` at S's edge b = b0: the first across
/// the row, each turn handing over to a new leg; nothing unless every leg
/// reaches the end of its row and each past-turn step is proved.
[[nodiscard]] std::optional<std::vector<Leg>> LegsFrom(const ValleyTrace& t,
                                                       const ValleyPoint& start)
{
    std::optional<LegRun> run = RunLeg(t, start, t.Row.GetLower(), t.Row.GetUpper(), true);
    if (!run) {
        return std::nullopt;
    }
    std::vector<Leg> legs{{t, run->Boxes, {}}};
    double sense = 1.0;
    bool turned = run->Turned;
    while (turned) {
        std::optional<std::pair<LegRun, double>> next =
            legs.size() < LegLimit ? HandOver(legs, sense) : std::nullopt;
        if (!next) {
            return std::nullopt;
        }
        turned = next->first.Turned;
        sense = next->second;
    }
    return legs;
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

/// What a trace's box records, cut back into the domains: its arc, in the
/// pair's own order (A, B), and the boxes of its region.
struct ValleyRecord {
    Arc Stretch;
    std::vector<Box2> OnA;
    std::vector<Box2> OnB;
};

/// The periods a box's arc is taken by into each domain (HomeShift): S's
/// across and C's two parameters, by where the valley's middle guess lies.
struct HomeShifts {
    int S;
    int Cu;
    int Cv;
};

/// A seed of labels taken home: S's parameter across and C's moved by the
/// box's shifts and clamped into the domains.
[[nodiscard]] Seed HomeSeed(const ValleyTrace& t, Seed seed, const HomeShifts& n)
{
    double& across = t.AcrossU ? seed.OnA.X : seed.OnA.Y;
    across = HomeOf(t.S.Of, t.AcrossU, across, n.S);
    seed.OnB = {HomeOf(t.C.Of, true, seed.OnB.X, n.Cu), HomeOf(t.C.Of, false, seed.OnB.Y, n.Cv)};
    return seed;
}

/// One box's record, or nothing when its arc's boxes leave the domains.
[[nodiscard]] std::optional<ValleyRecord> RecordOf(const ValleyTrace& t, const ValleyBox& box)
{
    const HomeShifts n{HomeShift(t.S.Of, t.AcrossU, box.Middle.Across),
                       HomeShift(t.C.Of, true, box.Middle.OnC.X),
                       HomeShift(t.C.Of, false, box.Middle.OnC.Y)};
    const std::optional<Box2> onS =
        HomeBox(t.S.Of, box.OnS, t.AcrossU ? n.S : 0, t.AcrossU ? 0 : n.S);
    const std::optional<Box2> onC = HomeBox(t.C.Of, box.OnC, n.Cu, n.Cv);
    if (!onS || !onC) {
        return std::nullopt;
    }
    const auto ordered = [&](const Seed& seed) {
        const Seed home = HomeSeed(t, seed, n);
        return t.SmallIsA ? home : Swapped(home);
    };
    ValleyRecord r{Arc{ordered(box.From), ordered(box.To), Vec3{}, t.SmallIsA ? *onS : *onC,
                       t.SmallIsA ? *onC : *onS,
                       TangentChart{t.SmallIsA, t.AcrossU, box.Plane[0], box.Plane[1]}},
                   DomainBoxes(t.S.Of, box.OnS), DomainBoxes(t.C.Of, box.OnC)};
    if (!t.SmallIsA) {
        std::swap(r.OnA, r.OnB);
    }
    return r;
}

/// A leg's boxes into records, in order along b. Each box's far end is the
/// next one's near end, found in the next one's frame, so that the arcs
/// join exactly; each is taken home by its own box's shifts. The boxes past
/// a turn settle their regions only.
[[nodiscard]] std::optional<std::vector<ValleyRecord>> RecordsOf(const Leg& leg)
{
    std::vector<ValleyBox> boxes = leg.Boxes;
    std::ranges::sort(boxes, [&](const ValleyBox& x, const ValleyBox& y) {
        return AlongOf(x.OnS, leg.Trace.AcrossU).GetLower() <
               AlongOf(y.OnS, leg.Trace.AcrossU).GetLower();
    });
    for (std::size_t k = 0; k + 1 < boxes.size(); ++k) {
        boxes[k].To = boxes[k + 1].From;
    }
    std::vector<ValleyRecord> out;
    for (const ValleyBox& box : boxes) {
        std::optional<ValleyRecord> r = RecordOf(leg.Trace, box);
        if (!r) {
            return std::nullopt;
        }
        out.push_back(std::move(*r));
    }
    for (const ValleyBox& box : leg.Extra) {
        std::optional<ValleyRecord> r = RecordOf(leg.Trace, box);
        if (!r) {
            return std::nullopt;
        }
        r->Stretch.Tangent.reset();
        out.push_back(std::move(*r));
    }
    return out;
}

/// Whether two legs' regions share area on S.
[[nodiscard]] bool LegsMeet(const std::vector<ValleyRecord>& a, const std::vector<ValleyRecord>& b,
                            const bool smallIsA)
{
    return std::ranges::any_of(a, [&](const ValleyRecord& x) {
        return std::ranges::any_of(b, [&](const ValleyRecord& y) {
            return std::ranges::any_of(smallIsA ? x.OnA : x.OnB, [&](const Box2& p) {
                return std::ranges::any_of(smallIsA ? y.OnA : y.OnB,
                                           [&](const Box2& q) { return HasAreaOverlap(p, q); });
            });
        });
    });
}

/// The legs' records, or nothing when a record leaves the domains or the
/// regions of two legs not next to each other meet.
[[nodiscard]] std::optional<std::vector<ValleyRecord>> RecordsOf(const std::vector<Leg>& legs)
{
    std::vector<std::vector<ValleyRecord>> each;
    for (const Leg& leg : legs) {
        std::optional<std::vector<ValleyRecord>> r = RecordsOf(leg);
        if (!r) {
            return std::nullopt;
        }
        each.push_back(std::move(*r));
    }
    const bool smallIsA = legs.front().Trace.SmallIsA;
    for (std::size_t i = 0; i < each.size(); ++i) {
        for (std::size_t k = i + 2; k < each.size(); ++k) {
            if (LegsMeet(each[i], each[k], smallIsA)) {
                return std::nullopt;
            }
        }
    }
    std::vector<ValleyRecord> out;
    for (std::vector<ValleyRecord>& r : each) {
        std::ranges::move(r, std::back_inserter(out));
    }
    return out;
}

/// Whether nothing found so far lies in a record's region: no arc and no
/// settled region shares area with it on both surfaces.
[[nodiscard]] bool NothingFoundIn(const ValleyRecord& r, const Findings& found)
{
    return std::ranges::all_of(r.OnA, [&](const Box2& a) {
        return std::ranges::all_of(r.OnB,
                                   [&](const Box2& b) { return NothingFoundIn(a, b, found); });
    });
}

/// The records into arcs and settled regions; a record past a turn settles
/// its region only.
void RecordValley(const ValleyTrace& t, std::vector<ValleyRecord> records, Findings& found)
{
    for (ValleyRecord& r : records) {
        if (r.Stretch.Tangent) {
            found.Arcs.push_back(std::move(r.Stretch));
        }
        found.Regions.push_back({std::move(r.OnA), std::move(r.OnB)});
    }
    found.Tangent = std::array{t.SmallIsA, t.AcrossU};
}

/// A trace from a point of the valley: walked back to S's edge, proved box
/// by box to the other edge, turning where the valley does, and recorded
/// when nothing was found there.
[[nodiscard]] bool TraceValley(const ValleyTrace& t, const ValleyPoint& at, Findings& found)
{
    const std::optional<ValleyPoint> start = WalkedBack(t, at);
    const std::optional<std::vector<Leg>> legs = start ? LegsFrom(t, *start) : std::nullopt;
    std::optional<std::vector<ValleyRecord>> records =
        legs && !legs->front().Boxes.empty() ? RecordsOf(*legs) : std::nullopt;
    if (!records || !std::ranges::all_of(*records, [&](const ValleyRecord& r) {
            return NothingFoundIn(r, found);
        })) {
        return false;
    }
    RecordValley(t, std::move(*records), found);
    return true;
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
    const Interval near = Inflated(across, 0x1p-24 * Width(across));
    const double period = PeriodAlong(t.S.Of, t.AcrossU);
    const bool inside = p && (Contains(near, p->Across) || Contains(near, p->Across - period) ||
                              Contains(near, p->Across + period));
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
    // The first trace fixes which surface is S; a trace may turn, so either
    // parameter may run across (Turning).
    if ((found.Tangent && (*found.Tangent)[0] != t.SmallIsA) || FailedBefore(found, tried)) {
        return false;
    }
    const Box2& cellS = (t.SmallIsA ? pair.A : pair.B).Parameters;
    const Box2& cellC = (t.SmallIsA ? pair.B : pair.A).Parameters;
    const std::optional<ValleyPoint> at = ValleyCandidate(t, cellS, cellC);
    if (!at) {
        return false;
    }
    if (TraceValley(t, *at, found)) {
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
