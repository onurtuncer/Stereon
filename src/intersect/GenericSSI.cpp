// SPDX-FileCopyrightText: 2026 Onur Tuncer and Stereon contributors
// SPDX-License-Identifier: MPL-2.0
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

module;

#include "Profiling.hpp"
#include <Stereon/Core/Contracts.hpp>
#include <Stereon/Core/Parallel.hpp>
#include <Stereon/Core/Try.hpp>

#include <algorithm>
#include <array>
#include <charconv>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <functional>
#include <iterator>
#include <limits>
#include <memory>
#include <numbers>
#include <optional>
#include <span>
#include <string>
#include <string_view>
#include <utility>
#include <variant>
#include <vector>

module Stereon.Intersect;

import :Dispatch;
import Stereon.Robust;

#include "Analytic.hpp"
#include "Bernstein.hpp"
#include "BezierPatch.hpp"

/// The generic path of ADR-0010: two B-spline surfaces, rational or not.
///
/// A positive-weight B-spline lies in the convex hull of its control net, so
/// separated nets prove two surfaces disjoint over any domains. The nets
/// first, then the Bezier patches of the requested domains, enclosed by
/// Boehm's knot insertion and de Casteljau's algorithm in interval
/// arithmetic, so that every proof holds for the surfaces as given. Pairs of
/// patches are cut, off-centre, until each is settled:
///
/// - proved apart, the nets' boxes further than the tolerance;
/// - transverse: a direction L with L . (n_A x n_B) > 0 over the pair. Every
///   branch advances along L, so none closes up inside and each leaves through
///   the boundary. The roots of the pair's eight boundary curves against the
///   other patch, isolated by Krawczyk's operator, are therefore all its
///   branch ends: none is no branch, two are one arc, more need a smaller pair;
/// - an isolated touch, polynomial or rational: a critical point of one
///   surface's height over the other within the tolerance, the height's
///   Hessian proved definite over a box about it, so that every common point
///   there lies within the resolution of it (TouchPoint.hpp);
/// - a transverse node, polynomial or rational: a critical point of one
///   surface's height over the other, isolated by Krawczyk's operator within
///   the tolerance, around which a Lyapunov function proved on the Hessian's
///   enclosure rules out every other piece of the intersection, so that the
///   four roots on the pair's boundary are the ends of the four
///   half-branches leaving it (see "Branch points" below). One on a knot
///   line or seam, in no single patch, is settled on the patches around it
///   together, once (SeamNode.hpp);
/// - a tangency along a curve, polynomial or rational: a valley of one
///   surface's height over the other, proved box by box across a row of
///   Bezier patches, the boxes reaching across knot lines where both
///   surfaces are C^1 (TangentPieces.hpp), along which the surfaces are
///   within the tolerance and outside of which, on each line across it, the
///   height has at most the two zeros of a convex function
///   (TangentBranch.hpp). Reported as a tangential branch, certified within
///   the tolerance.
///
/// Arcs join at shared seeds into branches, every free end on a boundary of
/// the domains or at a node, where four branches end. Each arc is marched by Newton's method on S_A
/// = S_B and L . S_A = advance, halving chords until they hold. The samples are interpolated by
/// cubic B-splines in space and on both surfaces on one chord-length parameter, C^2 and periodic
/// when the branch closes, the pcurves' poles clamped into the domains so that the pcurves stay in
/// them; the three are certified by CertifyDeviation, the samples tightened until they pass.
///
/// What cannot be settled fails, never a partial or an unproved empty result:
/// an isolated touch not proved one, a tangency along a curve the trace does not settle, a
/// branch point that is not a proved transverse node (a higher-order
/// singularity, a node on a knot line or seam with a crease or a gap beyond
/// the tolerance), an overlap, at the smallest pair, IntersectionFailed; a
/// search past its budget, the same.
namespace Stereon::Detail {
namespace {

/// Reject direct aggregate construction that violates a factory invariant.
/// Without those invariants the convex-hull proof does not apply.
[[nodiscard]] bool ValidKnotVector(const std::vector<double>& knots, const int degree)
{
    if (degree < 1 || knots.size() <= static_cast<std::size_t>(degree) + 1 ||
        !std::ranges::is_sorted(knots)) {
        return false;
    }
    for (const double knot : knots) {
        if (!std::isfinite(knot)) {
            return false;
        }
    }
    return true;
}

[[nodiscard]] bool ValidPoleLayout(const BSplineSurface& s)
{
    const std::size_t nu = PoleCountU(s);
    const std::size_t nv = PoleCountV(s);
    return nv > 0 && nu > 0 && s.Poles.size() % nv == 0 && s.Poles.size() / nv == nu;
}

[[nodiscard]] bool ValidWeights(const BSplineSurface& s)
{
    if (!s.Weights.empty() && s.Weights.size() != s.Poles.size()) {
        return false;
    }
    for (const double weight : s.Weights) {
        if (!(std::isfinite(weight) && weight > 0.0)) {
            return false;
        }
    }
    return true;
}

[[nodiscard]] bool ValidPoles(const BSplineSurface& s)
{
    for (const Point3& pole : s.Poles) {
        if (!std::isfinite(pole.X) || !std::isfinite(pole.Y) || !std::isfinite(pole.Z)) {
            return false;
        }
    }
    return true;
}

[[nodiscard]] bool ValidNet(const BSplineSurface& s)
{
    const bool u = ValidKnotVector(s.KnotsU, s.DegreeU);
    const bool v = ValidKnotVector(s.KnotsV, s.DegreeV);
    if (!u || !v) {
        return false; // Do not compute pole counts from invalid knot vectors.
    }
    if (!ValidPoleLayout(s) || !ValidWeights(s) || !ValidPoles(s)) {
        return false;
    }
    // Apply the same degree, multiplicity, span and weight constraints
    // as the public B-spline factory before using the convex-hull theorem.
    const std::size_t nu = PoleCountU(s);
    const std::size_t nv = PoleCountV(s);
    constexpr std::string_view where = "NurbsHull";
    return CheckKnotVector(s.DegreeU, s.KnotsU, nu, where).has_value() &&
           CheckKnotVector(s.DegreeV, s.KnotsV, nv, where).has_value() &&
           CheckWeights(s.Weights, s.Poles.size(), where).has_value();
}

/// Bound each coordinate by the control points. Widen once by a floating
/// point successor on either end. The spline's nonnegative partition-of-
/// unity basis (and strictly positive rational weights) gives containment;
/// no sampled geometry, subtraction of close points or guessed tolerance
/// is involved in this proof.
[[nodiscard]] Bounds NetBounds(const BSplineSurface& s)
{
    const Point3& first = s.Poles.front();
    std::array<double, 3> low{first.X, first.Y, first.Z};
    std::array<double, 3> high = low;
    for (const Point3& pole : s.Poles) {
        const std::array<double, 3> xyz{pole.X, pole.Y, pole.Z};
        for (std::size_t i = 0; i < xyz.size(); ++i) {
            low[i] = std::min(low[i], xyz[i]);
            high[i] = std::max(high[i], xyz[i]);
        }
    }
    constexpr double inf = std::numeric_limits<double>::infinity();
    return {Interval{std::nextafter(low[0], -inf), std::nextafter(high[0], inf)},
            Interval{std::nextafter(low[1], -inf), std::nextafter(high[1], inf)},
            Interval{std::nextafter(low[2], -inf), std::nextafter(high[2], inf)}};
}

/// Use interval subtraction to round the gap outward; if its *lower* bound
/// exceeds the pair tolerance, neither nominal nor tolerantly coincident
/// surface points can meet. Touching or uncertain hulls go to the pending
/// generic solver, not to an empty successful result.
[[nodiscard]] bool ProvedApart(const Bounds& a, const Bounds& b, const double tolerance)
{
    for (std::size_t i = 0; i < a.size(); ++i) {
        if ((b[i] - a[i]).GetLower() > tolerance || (a[i] - b[i]).GetLower() > tolerance) {
            return true;
        }
    }
    return false;
}

/// The pairs of patches one search may visit. Separating surfaces a gap g
/// apart costs about (extent / g)^2 pairs, so close ones fail rather than
/// run on.
constexpr std::size_t PairBudget = std::size_t{1} << 14;

/// Newton's iterations for a point, and the depth of a chord's refinement.
constexpr int NewtonLimit = 16;
constexpr int RefineDepth = 26;
/// How far past the marcher's bound a chord between samples may lie. The
/// samples carry a cubic, which strays far less than their chords do. It
/// only places samples: the certificate decides whether the branch holds
/// (ADR-0066).
constexpr double ChordSlack = 16.0;
/// How often a branch's chords are tightened, by 4 each time, before
/// certification fails. The first two undo ChordSlack.
constexpr int CertifyRetries = 7;

struct PatchPair {
    Patch A;
    Patch B;
};

// --- Normal cones ----------------------------------------------------------

/// The cone of the pair's intersection tangents, n_A x n_B enclosed, n the
/// cross of each patch's partials.
[[nodiscard]] Bounds TangentCone(const Hulls& a, const Hulls& b)
{
    return CrossOf(CrossOf(a.Du, a.Dv), CrossOf(b.Du, b.Dv));
}

/// A direction along which every intersection curve of the pair advances:
/// L . (n_A x n_B) > 0 over the whole pair, n the cross of each patch's
/// partials. The curves are then transverse, and each is monotone along L,
/// so none closes up inside the pair (Sederberg and Meyers' loop test, on
/// the cones of normals). Nothing when no such direction is proved.
[[nodiscard]] std::optional<Vec3> AdvanceDirection(const Hulls& a, const Hulls& b)
{
    const Bounds tangent = TangentCone(a, b);
    if (!AllBounded(tangent)) {
        return std::nullopt;
    }
    const Vec3 middle{Midpoint(tangent[0]), Midpoint(tangent[1]), Midpoint(tangent[2])};
    const double length = Length(middle);
    if (!(length > 0.0)) {
        return std::nullopt;
    }
    const Vec3 l = middle / length;
    const Bounds direction{Interval{l.X}, Interval{l.Y}, Interval{l.Z}};
    if (!(DotOf(direction, tangent).GetLower() > 0.0)) {
        return std::nullopt;
    }
    return l;
}

// --- Seeds on the patches' boundaries --------------------------------------

/// A point of both surfaces, with its parameters on each.
struct Seed {
    Point3 Position;
    Point2 OnA;
    Point2 OnB;
};

/// One edge of a patch, its parameter running along a direction, the other
/// held at `Fixed`; its partial's hull is the enclosure along it.
struct Edge {
    const Patch& Carrier;
    bool AlongU;
    double Fixed;
};

[[nodiscard]] Bounds PointOnEdge(const Edge& e, const double t)
{
    const Interval along{t};
    const Interval fixed{e.Fixed};
    return CartesianOf(ValueOf(e.Carrier.Poles, e.Carrier.Parameters, e.AlongU ? along : fixed,
                               e.AlongU ? fixed : along));
}

[[nodiscard]] Point2 ParametersOnEdge(const Edge& e, const double t)
{
    return e.AlongU ? Point2{t, e.Fixed} : Point2{e.Fixed, t};
}

/// Where the edge meets the other patch: C(t) - S(u, v) = 0 in (t, u, v).
[[nodiscard]] Isolated<3> EdgeRoot(const Edge& e, const Bounds& along, const Patch& other,
                                   const Hulls& hulls)
{
    IntervalMatrix<3> j{};
    for (std::size_t r = 0; r < 3; ++r) {
        j[r] = {Slackened(along[r]), Slackened(-hulls.Du[r]), Slackened(-hulls.Dv[r])};
    }
    const IntervalsN<3> box{Reaching(StretchOf(e.Carrier, e.AlongU)), Reaching(other.Parameters.X),
                            Reaching(other.Parameters.Y)};
    return Krawczyk<3>(box, j, [&](const std::array<double, 3>& m) {
        return MinusOf(PointOnEdge(e, m[0]), CartesianOf(ValueOf(other.Poles, other.Parameters,
                                                                 Interval{m[1]}, Interval{m[2]})));
    });
}

/// The seeds of the pair, without repeats within `join`; nothing when a root
/// could not be settled.
struct PairView {
    const PatchPair& Pair;
    const Hulls& OnA;
    const Hulls& OnB;
    double Join;
    int Halvings; ///< How often a piece of an edge may be halved.
};

void AddSeed(std::vector<Seed>& seeds, const Seed& seed, const double join)
{
    const bool known = std::ranges::any_of(
        seeds, [&](const Seed& s) { return Distance(s.Position, seed.Position) <= join; });
    if (!known) {
        seeds.push_back(seed);
    }
}

[[nodiscard]] Point2 ClampedInto(const Point2& p, const Box2& box)
{
    return {std::clamp(p.X, box.X.GetLower(), box.X.GetUpper()),
            std::clamp(p.Y, box.Y.GetLower(), box.Y.GetUpper())};
}

/// The seed an isolated root stands for, its parameters kept in the cells.
[[nodiscard]] Seed SeedOfRoot(const Edge& edge, const Isolated<3>& root, const Patch& other,
                              const bool carrierIsA)
{
    const Interval stretch = StretchOf(edge.Carrier, edge.AlongU);
    const double along = std::clamp(Midpoint(root.Box[0]), stretch.GetLower(), stretch.GetUpper());
    const Point2 onCarrier = ParametersOnEdge(edge, along);
    const Point2 onOther =
        ClampedInto(Point2{Midpoint(root.Box[1]), Midpoint(root.Box[2])}, other.Parameters);
    return {Middle(PointOnEdge(edge, along)), carrierIsA ? onCarrier : onOther,
            carrierIsA ? onOther : onCarrier};
}

// --- Partials enclosed about the patch -------------------------------------

/// The net with every homogeneous pole moved by -c, x - c w in each
/// coordinate: the same patch in coordinates about c, enclosed.
[[nodiscard]] Net MovedNet(const Net& net, const Point3& c)
{
    Net moved = net;
    for (HPoint& h : moved.Poles) {
        h = {h.X - Interval{c.X} * h.W, h.Y - Interval{c.Y} * h.W, h.Z - Interval{c.Z} * h.W, h.W};
    }
    return moved;
}

[[nodiscard]] Bounds MovedBounds(const Bounds& b, const Point3& c)
{
    return {b[0] - Interval{c.X}, b[1] - Interval{c.Y}, b[2] - Interval{c.Z}};
}

/// Same interval derivative poles as DerivativeNet, reduced directly to
/// their hull. The min/max hull is order independent; no derivative grid,
/// temporary lines or heap allocations are needed for this proof.
[[nodiscard]] HPoint DerivativeHull(const Net& net, const bool alongU, const Interval& width)
{
    const std::size_t length = LineLength(net, alongU);
    if (length < 2) {
        return {Interval{0.0}, Interval{0.0}, Interval{0.0}, Interval{0.0}};
    }
    const Interval factor = Interval{static_cast<double>(length - 1)} / width;
    HPoint hull;
    for (std::size_t line = 0; line < LineCount(net, alongU); ++line) {
        for (std::size_t at = 1; at < length; ++at) {
            const HPoint& hi = net.Poles[PoleIndex(net, alongU, line, at)];
            const HPoint& lo = net.Poles[PoleIndex(net, alongU, line, at - 1)];
            hull.X = Hull(hull.X, (hi.X - lo.X) * factor);
            hull.Y = Hull(hull.Y, (hi.Y - lo.Y) * factor);
            hull.Z = Hull(hull.Z, (hi.Z - lo.Z) * factor);
            hull.W = Hull(hull.W, (hi.W - lo.W) * factor);
        }
    }
    return hull;
}

/// A partial's enclosure by the quotient rule, (D - P dW) / W from hulls of
/// a net's derivative D and weight W and the box P of its points, taken
/// about the middle of P. The hulls of D and dW are enclosed independently,
/// so P dW widens the result by |P| times dW's width: about the origin a
/// patch a thousandth below a unit sphere's pole would have its z partial
/// widened by the whole of that width (S_u . z = 0 enclosed as +-0.04 on a
/// cell 0.002 wide), about its own middle only by the patch's size times it.
/// Moving the poles changes no partial.
[[nodiscard]] Bounds PartialAbout(const Net& net, const bool alongU, const Interval& width,
                                  const Bounds& extent, const Interval& weight)
{
    if (!AllBounded(extent)) {
        return QuotientOf(DerivativeHull(net, alongU, width), extent, weight);
    }
    const Point3 c = Middle(extent);
    const HPoint derivative = DerivativeHull(MovedNet(net, c), alongU, width);
    return QuotientOf(derivative, MovedBounds(extent, c), weight);
}

/// HullsOf, its partials enclosed about the patch's middle (PartialAbout).
[[nodiscard]] Hulls LocalHullsOf(const Patch& patch)
{
    const HPoint h = HullOf(patch.Poles);
    const Interval widthU = WidthOf(patch.Parameters.X);
    const Interval widthV = WidthOf(patch.Parameters.Y);
    if (!(h.W.GetLower() > 0.0 && widthU.GetLower() > 0.0 && widthV.GetLower() > 0.0)) {
        return {Unbounded(), Unbounded(), Unbounded()};
    }
    return {patch.Extent, PartialAbout(patch.Poles, true, widthU, patch.Extent, h.W),
            PartialAbout(patch.Poles, false, widthV, patch.Extent, h.W)};
}

/// The box of a line of poles, as ExtentOf boxes a net: the convex hull of
/// the edge it controls.
[[nodiscard]] Bounds ExtentOfLine(const std::vector<HPoint>& line)
{
    return ExtentOf(Net{line.size(), 1, line});
}

/// An edge's derivative along itself, enclosed from its own pole line as
/// LocalHullsOf encloses a patch's, met with the patch's: the patch's alone can
/// hold zero, across a tangency inside it, where the edge's does not.
[[nodiscard]] Bounds EdgeDerivative(const std::vector<HPoint>& line, const Interval& width,
                                    const Bounds& patchWide)
{
    const Net net{line.size(), 1, line};
    const HPoint h = HullOf(net);
    if (!(h.W.GetLower() > 0.0 && width.GetLower() > 0.0)) {
        return patchWide;
    }
    const Bounds own = PartialAbout(net, true, width, ExtentOf(net), h.W);
    Bounds met;
    for (std::size_t i = 0; i < met.size(); ++i) {
        met[i] = Intersection(own[i], patchWide[i]);
        if (met[i].IsEmpty()) {
            return patchWide; // Both hold the derivative; only rounding parts them.
        }
    }
    return met;
}

/// The pole line controlling one edge of a patch, the lower or the upper.
[[nodiscard]] std::vector<HPoint> EdgeLine(const Patch& carrier, const bool alongU,
                                           const bool upper)
{
    return LineOf(carrier.Poles, alongU, upper ? LineCount(carrier.Poles, alongU) - 1 : 0);
}

/// The edge's root against the other patch: none at once when the edge's
/// hull misses the other patch's.
[[nodiscard]] Isolated<3> RootOnEdge(const Edge& edge, const std::vector<HPoint>& line,
                                     const Hulls& own, const Patch& other, const Hulls& theirs)
{
    if (ProvedApart(ExtentOfLine(line), other.Extent, 0.0)) {
        return {Isolation::None, {}};
    }
    const Bounds along = EdgeDerivative(line, WidthOf(StretchOf(edge.Carrier, edge.AlongU)),
                                        edge.AlongU ? own.Du : own.Dv);
    return EdgeRoot(edge, along, other, theirs);
}

/// How often a piece of an edge is halved while its root is not settled, on
/// a small cell (HalvingsFor).
constexpr int EdgeHalvings = 8;

/// One edge of a pair's carrier patch: the patch, or a piece of it along
/// the edge, which of its two edges across, and the edge's fixed parameter.
struct EdgePiece {
    const Patch& Carrier;
    bool AlongU;
    bool Upper;
    double Fixed;
    int Depth;
};

/// The roots on a piece of an edge against the other patch, the piece
/// halved along the edge while Krawczyk's operator settles nothing. A root
/// just outside the other patch's cell, nearer than the cell is wide but
/// beyond the rounding it reaches over, leaves the operator on the whole
/// edge undecided, its image meeting the box without lying in it; on a
/// narrower piece the image narrows about the root and leaves the box, and
/// a root inside is isolated. False when a piece is still undecided at the
/// deepest halving (SSI-translated-boundary: two cuts of the two surfaces
/// within the tolerance of each other in space where a branch crosses
/// them).
[[nodiscard]] bool RootsOnPiece(const PairView& v, const bool carrierIsA, const EdgePiece& e,
                                std::vector<Seed>& seeds)
{
    const Patch& other = carrierIsA ? v.Pair.B : v.Pair.A;
    const Hulls& theirs = carrierIsA ? v.OnB : v.OnA;
    const Edge edge{e.Carrier, e.AlongU, e.Fixed};
    const Isolated<3> root = RootOnEdge(edge, EdgeLine(e.Carrier, e.AlongU, e.Upper),
                                        LocalHullsOf(e.Carrier), other, theirs);
    if (root.Outcome == Isolation::Unique) {
        AddSeed(seeds, SeedOfRoot(edge, root, other, carrierIsA), v.Join);
    }
    if (root.Outcome != Isolation::Unsettled) {
        return true;
    }
    const auto halves = e.Depth < v.Halvings
                            ? Split(e.Carrier, e.AlongU, Midpoint(StretchOf(e.Carrier, e.AlongU)))
                            : std::nullopt;
    if (!halves) {
        return false;
    }
    const auto piece = [&](const Patch& half) {
        return EdgePiece{half, e.AlongU, e.Upper, e.Fixed, e.Depth + 1};
    };
    return RootsOnPiece(v, carrierIsA, piece(halves->first), seeds) &&
           RootsOnPiece(v, carrierIsA, piece(halves->second), seeds);
}

[[nodiscard]] bool EdgesOfCarrier(const PairView& v, const bool carrierIsA,
                                  std::vector<Seed>& seeds)
{
    const Patch& carrier = carrierIsA ? v.Pair.A : v.Pair.B;
    for (const bool alongU : {true, false}) {
        const Interval across = StretchOf(carrier, !alongU);
        for (const bool upper : {false, true}) {
            const double fixed = upper ? across.GetUpper() : across.GetLower();
            if (!RootsOnPiece(v, carrierIsA, {carrier, alongU, upper, fixed, 0}, seeds)) {
                return false;
            }
        }
    }
    return true;
}

[[nodiscard]] std::optional<std::vector<Seed>> SeedsOf(const PairView& v)
{
    std::vector<Seed> seeds;
    if (!EdgesOfCarrier(v, true, seeds) || !EdgesOfCarrier(v, false, seeds)) {
        return std::nullopt;
    }
    return seeds;
}

// --- Contact that is not transverse ----------------------------------------

/// A patch's derivative nets, for the distance's gradient and Hessian.
struct SecondNets {
    Net Du;
    Net Dv;
    Net Duu;
    Net Duv;
    Net Dvv;
};

[[nodiscard]] SecondNets SecondNetsOf(const Patch& p)
{
    const Interval wu = WidthOf(p.Parameters.X);
    const Interval wv = WidthOf(p.Parameters.Y);
    Net du = DerivativeNet(p.Poles, true, wu);
    Net dv = DerivativeNet(p.Poles, false, wv);
    Net duu = DerivativeNet(du, true, wu);
    Net duv = DerivativeNet(du, false, wv);
    Net dvv = DerivativeNet(dv, false, wv);
    return {std::move(du), std::move(dv), std::move(duu), std::move(duv), std::move(dvv)};
}

/// S x T for enclosed vectors, as a sum of the two product terms the
/// derivative of a normal has.
[[nodiscard]] Bounds PlusOf(const Bounds& a, const Bounds& b)
{
    return {a[0] + b[0], a[1] + b[1], a[2] + b[2]};
}

/// B's normal S_u x S_v and its partials, enclosed.
struct NormalJet {
    Bounds N;
    Bounds Nu;
    Bounds Nv;
};

/// A symmetric 2 x 2 form: its entries (uu, uv, vv).
using Form2 = std::array<double, 3>;

[[nodiscard]] Vec3 MiddleVec(const Bounds& b)
{
    return {Midpoint(b[0]), Midpoint(b[1]), Midpoint(b[2])};
}

/// A surface's first derivatives and its second fundamental form at a point.
struct LocalForm {
    Vec3 Du;
    Vec3 Dv;
    Form2 Second;
};

/// Whether the surfaces separate on every side of the point of common
/// tangency: the relative second form, A's less B's pulled back through the
/// common tangent plane, is definite. Evaluated at the solution: Krawczyk's
/// regularity proves the form nonsingular there, so rounding cannot flip it
/// unless it is almost singular, which the margin refuses.
[[nodiscard]] std::optional<Form2> RelativeForm(const LocalForm& a, const LocalForm& b)
{
    const double e = Dot(b.Du, b.Du);
    const double f = Dot(b.Du, b.Dv);
    const double g = Dot(b.Dv, b.Dv);
    const double det = e * g - f * f;
    if (!(det > 0.0)) {
        return std::nullopt;
    }
    const auto toB = [&](const Vec3& t) {
        const double x = Dot(t, b.Du);
        const double y = Dot(t, b.Dv);
        return std::array{(g * x - f * y) / det, (e * y - f * x) / det};
    };
    const std::array<double, 2> p = toB(a.Du);
    const std::array<double, 2> q = toB(a.Dv);
    const auto pulled = [&](const std::array<double, 2>& s, const std::array<double, 2>& t) {
        return b.Second[0] * s[0] * t[0] + b.Second[1] * (s[0] * t[1] + s[1] * t[0]) +
               b.Second[2] * s[1] * t[1];
    };
    return Form2{a.Second[0] - pulled(p, p), a.Second[1] - pulled(p, q),
                 a.Second[2] - pulled(q, q)};
}

/// The relative form's determinant, against the margin rounding could
/// move it by: positive for a touch, negative for a crossing of two
/// branches.
[[nodiscard]] int FormSign(const LocalForm& a, const LocalForm& b)
{
    const std::optional<Form2> m = RelativeForm(a, b);
    if (!m) {
        return 0;
    }
    const auto [m11, m12, m22] = *m;
    const double scale = m11 * m11 + 2.0 * m12 * m12 + m22 * m22;
    const double det = m11 * m22 - m12 * m12;
    if (det > 0x1p-20 * scale) {
        return 1;
    }
    return det < -0x1p-20 * scale ? -1 : 0;
}

// --- The search ------------------------------------------------------------

/// How an arc of a tangency along a curve is marched (TangentBranch.hpp):
/// which surface is S, the one whose height over the other has the valley,
/// which of S's parameters runs across the valley, and the plane (E1, E2)
/// of the frame its box was proved in, the height measured along E1 x E2.
struct TangentChart {
    bool SmallIsA;
    bool AcrossU;
    Vec3 E1;
    Vec3 E2;
};

/// A trace of a tangency along a curve that failed: the Bezier patches of S
/// and C it ran over, which is S and which parameter ran across. It is not
/// tried again from another pair of their cells.
struct FailedTrace {
    Box2 OnS;
    Box2 OnC;
    bool SmallIsA;
    bool AcrossU;
};

/// A stretch of one branch inside a pair: from one seed to the other,
/// advancing along Direction, within the patches' parameter boxes. An arc of
/// a tangency along a curve advances along S's parameter across from
/// Tangent's, and Direction is unused.
struct Arc {
    Seed From;
    Seed To;
    Vec3 Direction;
    Box2 BoxA;
    Box2 BoxB;
    std::optional<TangentChart> Tangent = std::nullopt;
};

/// The part of the search a node on a knot line or seam has settled: every
/// pair of a box of A's parameters with one of B's (see "Branch points on
/// knot lines and seams").
struct NodeRegion {
    std::vector<Box2> OnA;
    std::vector<Box2> OnB;
};

/// The one seed of a transverse pair, and a bound on how far from it the
/// pair's intersection reaches: the surfaces meet in that point of the pair, or
/// in an arc whose two ends are within the join.
struct LoneSeed {
    Seed At;
    double Reach;
};

struct Findings {
    std::vector<Arc> Arcs;
    std::vector<IntersectionPoint> Touches;
    /// Settled when the whole graph of arcs is known (AddLoneSeeds): most are
    /// where a branch passes through a corner of the pair's cells.
    std::vector<LoneSeed> Lone;
    /// Proved transverse nodes, where four arcs end.
    std::vector<Point3> Nodes;
    /// What the nodes on knot lines and seams, and the traces of tangencies
    /// along curves, have settled.
    std::vector<NodeRegion> Regions;
    /// The first trace of a tangency along a curve: whether A is S, and
    /// whether S's u runs across the valley. Every later trace keeps them.
    std::optional<std::array<bool, 2>> Tangent;
    std::vector<FailedTrace> FailedTraces;
};

/// A surface's Bezier patches over the searched domain, its own domain, and
/// whether its chart is proved closed along each direction (ClosesAlong).
struct Atlas {
    std::vector<Patch> Patches;
    Box2 Domain;
    bool ClosedU = false;
    bool ClosedV = false;
    /// The domain searched: the request met with Domain.
    Box2 Searched = Domain;
    /// The knot values inside the domain across which the surface is not
    /// proved C^1, along u and along v (TangentPieces.hpp, CreasesOf).
    std::vector<double> CreasesU{};
    std::vector<double> CreasesV{};
    // Geometric closure alone does not imply a smooth periodic chart.
    bool SmoothClosedU = false;
    bool SmoothClosedV = false;
};

struct SearchSettings {
    double Tolerance;
    double Join;
    /// The patches a node on a knot line or seam is settled across; without
    /// them such a node fails closed.
    const Atlas* OnA = nullptr;
    const Atlas* OnB = nullptr;
    /// Enabled only by a global proof of a regular closed zero set. Both
    /// atlases then hold one patch, from which each cell is cut afresh
    /// (RecutFromAtlas).
    bool TransverseOnly = false;
};

/// The widest a cell may be, as a fraction of its surface's domain, for its
/// edges to be halved.
constexpr double SmallCell = 0x1p-10;
/// And how large it may be in space whatever its fraction, in tolerances: a
/// pair is refused, not cut, once it is within the tolerance.
constexpr double NearTolerance = 0x1p10;

/// How often the pair's edges may be halved. An edge left undecided on a
/// large cell seldom settles by halving, which narrows only the unknown
/// along the edge; cutting the pair narrows all of them, and costs less
/// than the halvings that fail. Two cuts of the two surfaces within the
/// tolerance of each other, which no cut of the pair parts, are left to the
/// halvings once every side of the cells is small, or one of them is within
/// NearTolerance in space. It decides where work goes, never what is proved. A search without its
/// atlases halves always.
[[nodiscard]] int HalvingsFor(const PatchPair& pair, const SearchSettings& s)
{
    if (s.OnA == nullptr || s.OnB == nullptr) {
        return EdgeHalvings;
    }
    const auto near = [&](const Patch& patch) {
        return std::ranges::all_of(patch.Extent, [&](const Interval& side) {
            return Width(side) <= NearTolerance * s.Tolerance;
        });
    };
    if (near(pair.A) || near(pair.B)) {
        return EdgeHalvings;
    }
    const auto small = [](const Interval& side, const Interval& domain) {
        return Width(side) <= SmallCell * Width(domain);
    };
    const Box2& a = pair.A.Parameters;
    const Box2& b = pair.B.Parameters;
    const Box2& domainA = s.OnA->Domain;
    const Box2& domainB = s.OnB->Domain;
    const bool all = small(a.X, domainA.X) && small(a.Y, domainA.Y) && small(b.X, domainB.X) &&
                     small(b.Y, domainB.Y);
    return all ? EdgeHalvings : 0;
}

[[nodiscard]] std::string Describe(const Box2& b)
{
    return "[" + Number(b.X.GetLower()) + ", " + Number(b.X.GetUpper()) + "] x [" +
           Number(b.Y.GetLower()) + ", " + Number(b.Y.GetUpper()) + "]";
}

[[nodiscard]] std::string Describe(const PatchPair& pair)
{
    return Describe(pair.A.Parameters) + " against " + Describe(pair.B.Parameters);
}

/// The larger patch's halves, each against the other patch, pushed; false
/// when neither patch can be cut.
[[nodiscard]] bool PushSplit(std::vector<PatchPair>& stack, const PatchPair& pair)
{
    const bool cutA = LargestWidth(pair.A.Extent) >= LargestWidth(pair.B.Extent);
    for (const bool first : {cutA, !cutA}) {
        if (auto halves = Halves(first ? pair.A : pair.B)) {
            const Patch& other = first ? pair.B : pair.A;
            stack.push_back(first ? PatchPair{std::move(halves->first), other}
                                  : PatchPair{other, std::move(halves->first)});
            stack.push_back(first ? PatchPair{std::move(halves->second), other}
                                  : PatchPair{other, std::move(halves->second)});
            return true;
        }
    }
    return false;
}

/// What became of a pair: nothing more to do, or it must be cut; or, in an
/// isolated walk (SearchPairs), left to the serial search because settling
/// it would read or write what other pairs have found.
enum class Settled : std::uint8_t { Done, Cut, Deferred };

/// The largest distance a pair of enclosed points can be apart, and the
/// smallest.
[[nodiscard]] Interval DistanceBetween(const Bounds& r)
{
    const Interval squares = DotOf(r, r);
    const double upper = std::sqrt(squares.GetUpper());
    const double lower = std::sqrt(std::max(0.0, squares.GetLower()));
    return {std::nextafter(lower, 0.0), std::nextafter(upper, Infinity)};
}

/// How far from its single seed the intersection of a transverse pair
/// reaches. Its arc, if any, has both ends within `join` of the seed and
/// advances along L at a rate of at least the least L . T / |T| over the pair,
/// T = n_A x n_B, so it is no longer than twice the join over that rate. Where
/// no rate is proved in these axes, the smaller patch's size.
[[nodiscard]] double LoneReach(const PatchPair& pair, const Hulls& a, const Hulls& b,
                               const Vec3& direction, const double join)
{
    const auto diagonal = [](const Bounds& box) {
        return (Sqrt(Squared(WidthOf(box[0])) + Squared(WidthOf(box[1])) +
                     Squared(WidthOf(box[2]))))
            .GetUpper();
    };
    const double size = std::min(diagonal(pair.A.Extent), diagonal(pair.B.Extent));
    const Bounds tangent = TangentCone(a, b);
    const Bounds l{Interval{direction.X}, Interval{direction.Y}, Interval{direction.Z}};
    const double advance = DotOf(l, tangent).GetLower();
    const double speed = DistanceBetween(tangent).GetUpper();
    if (!(advance > 0.0 && std::isfinite(speed))) {
        return size;
    }
    return std::min(size, (Interval{2.0 * join} * Interval{speed} / Interval{advance}).GetUpper());
}

/// A pair with a proved advance direction: its branches enter and leave
/// through the boundary, so no seed means none; one, the cells meeting only in
/// that point or in an arc no longer than `reach`; two are one arc; more need
/// a smaller pair.
[[nodiscard]] Settled SettleTransverse(const PatchPair& pair,
                                       const std::optional<std::vector<Seed>>& seeds,
                                       const Vec3& direction, const double reach, Findings& found)
{
    if (!seeds || seeds->size() > 2) {
        return Settled::Cut;
    }
    if (seeds->size() == 1) {
        found.Lone.push_back({seeds->front(), reach});
    }
    if (seeds->size() == 2) {
        found.Arcs.push_back(
            {(*seeds)[0], (*seeds)[1], direction, pair.A.Parameters, pair.B.Parameters});
    }
    return Settled::Done;
}

[[nodiscard]] double SideSlack(const Interval& domain)
{
    return 0x1p-30 * std::max(1.0, Width(domain));
}

/// Whether the parameter lies on a side of its domain, within the join.
[[nodiscard]] bool OnSide(const double x, const Interval& domain)
{
    const double slack = SideSlack(domain);
    return x <= domain.GetLower() + slack || x >= domain.GetUpper() - slack;
}

// --- Branch points -----------------------------------------------------------
//
// A transverse node: the surfaces share a tangent plane at a point P and the
// relative second form there is indefinite and nondegenerate, so two smooth
// branches cross at P. It is settled on a pair of patches, a small one S and
// a covering one C, by four facts proved in interval arithmetic:
//
// 1. Coordinates. A frame (e1, e2, n), n near C's normal at P, projects C's
//    patch one to one onto the plane: the projection's Jacobian is regular
//    over the whole (convex) parameter box, so by the mean value theorem no
//    two parameters share a projection. C is then the graph z = g(p) over a
//    closed disc D, bounded by the projection of C's edges.
// 2. Containment. The projection of S's hull misses the projection of every
//    edge of C, and meets D at the critical point below, so it lies inside D.
//    The height h(s) = n . S(s) - g(e . S(s)) is then defined on S's whole
//    box, and its zeros are exactly the points of S on C (C's parameter
//    being determined).
// 3. The critical point. Krawczyk's operator isolates the unique solution in
//    the pair of  e . (S - C) = 0, S_u . N_C = S_v . N_C = 0,  a critical
//    point s* of h; the surfaces there are within the tolerance of each other.
// 4. No other structure. The Hessian of h is enclosed over S's box: with nu =
//    n - G1 e1 - G2 e2 for G the gradient of g,
//        Hess h = [nu . S_jk] - Dp^T Hess g Dp,  Hess g = Dq^-T [nu . C_jk] Dq^-1,
//    Dp and Dq the projections' Jacobians. Along the zero set, h's level
//    curve runs along J grad h, J a quarter turn, and grad h(s) = H (s - s*)
//    for H in that enclosure (mean value on the convex box, grad h(s*) = 0).
//    With M = sym(J H0), H0 the enclosure's middle, the symmetric part of
//    M J H is proved positive definite for every H in it, so
//    Q(s) = (s - s*)^T M (s - s*) strictly increases along every level curve
//    away from s*. (M J H0 has a positive definite symmetric part for any
//    indefinite nonsingular H0: J H0 is traceless with (J H0)^2 = -det(H0) I,
//    so sym(J H0) J H0 + (J H0)^T sym(J H0) = (J H0)^T (J H0) - det(H0) I.)
//    Hence h has no other critical point, the zero set has no closed loop,
//    and no arc leaves s* and returns to it; H is indefinite, so four
//    half-branches leave s* (Morse), each ending on S's boundary.
//
// Every arc of the zero set therefore ends on S's edges or at s*, and the
// edges' roots, each isolated by Krawczyk's operator, count them: four are
// the four half-branches and nothing else, s* joining them. Fewer or more,
// or anything unproved, and the node is not settled here.
//
// The proof places P within the tolerance of both surfaces, not on them: a
// gap within it is not told apart from a crossing (ADR-0050), and the node is
// reported as the shared end of the four branches, a candidate for an
// arrangement event, never as one by itself (ADR-0054).

/// A 2 x 2 matrix of intervals, by rows.
using Matrix2 = std::array<std::array<Interval, 2>, 2>;

[[nodiscard]] Matrix2 Times(const Matrix2& a, const Matrix2& b)
{
    Matrix2 c{};
    for (std::size_t r = 0; r < 2; ++r) {
        for (std::size_t k = 0; k < 2; ++k) {
            c[r][k] = a[r][0] * b[0][k] + a[r][1] * b[1][k];
        }
    }
    return c;
}

[[nodiscard]] Matrix2 Transposed(const Matrix2& a)
{
    return {{{a[0][0], a[1][0]}, {a[0][1], a[1][1]}}};
}

[[nodiscard]] bool ExcludesZero(const Interval& x)
{
    return x.GetLower() > 0.0 || x.GetUpper() < 0.0;
}

/// Linear coordinates for a node: across the plane (e1, e2), up it n. They
/// need not be orthonormal, only a basis, which rounding cannot spoil.
struct NodeFrame {
    Bounds E1;
    Bounds E2;
    Bounds N;
};

[[nodiscard]] Bounds Exactly(const Vec3& v)
{
    return {Interval{v.X}, Interval{v.Y}, Interval{v.Z}};
}

[[nodiscard]] std::optional<NodeFrame> FrameAbout(const Vec3& normal)
{
    const double length = Length(normal);
    if (!(length > 0.0) || !std::isfinite(length)) {
        return std::nullopt;
    }
    const Vec3 n = normal / length;
    const double ax = std::abs(n.X);
    const double ay = std::abs(n.Y);
    const double az = std::abs(n.Z);
    const Vec3 axis = ax <= ay && ax <= az ? Vec3{1.0, 0.0, 0.0}
                      : ay <= az           ? Vec3{0.0, 1.0, 0.0}
                                           : Vec3{0.0, 0.0, 1.0};
    const Vec3 e1 = Normalized(Cross(n, axis));
    const Vec3 e2 = Cross(n, e1);
    return NodeFrame{Exactly(e1), Exactly(e2), Exactly(n)};
}

/// The Jacobian of a patch's projection onto the frame's plane: rows e1
/// and e2, columns the partials along u and v.
[[nodiscard]] Matrix2 ProjectedJacobian(const NodeFrame& f, const Bounds& du, const Bounds& dv)
{
    return {{{DotOf(f.E1, du), DotOf(f.E1, dv)}, {DotOf(f.E2, du), DotOf(f.E2, dv)}}};
}

/// A patch's Cartesian point and partials to second order, enclosed, from
/// its homogeneous nets by the quotient rule on P = H / W:
///     P_u = (H_u - P W_u) / W,   P_uu = (H_uu - 2 P_u W_u - P W_uu) / W,
///     P_uv = (H_uv - P_u W_v - P_v W_u - P W_uv) / W,
/// each holding wherever its inputs do. A polynomial patch has W = 1 and
/// its partials zero, so its jet is its nets' Cartesian parts.
struct Jet {
    Bounds P;
    Bounds Pu;
    Bounds Pv;
    Bounds Puu;
    Bounds Puv;
    Bounds Pvv;
};

/// The homogeneous values the jet is formed from.
struct HomogeneousJet {
    HPoint H;
    HPoint Hu;
    HPoint Hv;
    HPoint Huu;
    HPoint Huv;
    HPoint Hvv;
};

[[nodiscard]] Bounds XyzOf(const HPoint& h)
{
    return {h.X, h.Y, h.Z};
}

[[nodiscard]] Bounds Times(const Bounds& b, const Interval& k)
{
    return {b[0] * k, b[1] * k, b[2] * k};
}

[[nodiscard]] Bounds Over(const Bounds& b, const Interval& w)
{
    return {b[0] / w, b[1] / w, b[2] / w};
}

/// The jet, P enclosed separately (a patch's hull is tighter than H / W);
/// nothing when the weight is not proved positive.
[[nodiscard]] std::optional<Jet> JetOf(const HomogeneousJet& h, const Bounds& point)
{
    const Interval& w = h.H.W;
    if (!(w.GetLower() > 0.0) || !w.IsBounded()) {
        return std::nullopt;
    }
    const Bounds pu = Over(MinusOf(XyzOf(h.Hu), Times(point, h.Hu.W)), w);
    const Bounds pv = Over(MinusOf(XyzOf(h.Hv), Times(point, h.Hv.W)), w);
    const auto second = [&](const HPoint& hjk, const Bounds& pj, const Interval& wk,
                            const Bounds& pk, const Interval& wj) {
        return Over(MinusOf(MinusOf(MinusOf(XyzOf(hjk), Times(pj, wk)), Times(pk, wj)),
                            Times(point, hjk.W)),
                    w);
    };
    return Jet{point,
               pu,
               pv,
               second(h.Huu, pu, h.Hu.W, pu, h.Hu.W),
               second(h.Huv, pu, h.Hv.W, pv, h.Hu.W),
               second(h.Hvv, pv, h.Hv.W, pv, h.Hv.W)};
}

/// The jet over the whole patch.
[[nodiscard]] std::optional<Jet> JetOver(const Patch& p, const SecondNets& n)
{
    return JetOf(
        {HullOf(p.Poles), HullOf(n.Du), HullOf(n.Dv), HullOf(n.Duu), HullOf(n.Duv), HullOf(n.Dvv)},
        p.Extent);
}

/// A net's homogeneous value at enclosed parameters of the patch's stretch;
/// a net of one pole has it everywhere.
[[nodiscard]] HPoint HAt(const Net& net, const Box2& stretch, const Interval& u, const Interval& v)
{
    return net.Poles.size() == 1 ? net.Poles[0] : ValueOf(net, stretch, u, v);
}

/// The jet at enclosed parameters.
[[nodiscard]] std::optional<Jet> JetAt(const Patch& p, const SecondNets& n, const Interval& u,
                                       const Interval& v)
{
    const HPoint h = ValueOf(p.Poles, p.Parameters, u, v);
    if (!(h.W.GetLower() > 0.0)) {
        return std::nullopt;
    }
    const Box2& b = p.Parameters;
    return JetOf({h, HAt(n.Du, b, u, v), HAt(n.Dv, b, u, v), HAt(n.Duu, b, u, v),
                  HAt(n.Duv, b, u, v), HAt(n.Dvv, b, u, v)},
                 CartesianOf(h));
}

/// A patch's point and partials to second order in doubles, for Newton's
/// iterations towards a guess: nothing is proved with it.
struct PointJet {
    Vec3 P;
    Vec3 Pu;
    Vec3 Pv;
    Vec3 Puu;
    Vec3 Puv;
    Vec3 Pvv;
};

/// The Bernstein polynomials of a degree at a fraction of a stretch, and
/// their first and second derivatives by the stretch's parameter.
struct BernsteinJet {
    std::array<std::array<double, BSplineMaxDegree + 1>, 3> Order{};
};

/// The Bernstein jet for `count` poles at x of the stretch. The polynomials
/// of each degree come from those of the degree below, and a derivative is a
/// degree times differences of the degree below.
[[nodiscard]] BernsteinJet BernsteinAt(const std::size_t count, const Interval& stretch,
                                       const double x)
{
    const double width = Width(stretch);
    const double t = (x - stretch.GetLower()) / width;
    BernsteinJet jet;
    jet.Order[0][0] = 1.0;
    for (std::size_t n = 1; n < count; ++n) {
        const double rate = static_cast<double>(n) / width;
        for (std::size_t order = 2; order > 0; --order) {
            const auto& below = jet.Order[order - 1];
            for (std::size_t i = n + 1; i-- > 0;) {
                const double before = i > 0 ? below[i - 1] : 0.0;
                jet.Order[order][i] = rate * (before - (i < n ? below[i] : 0.0));
            }
        }
        for (std::size_t i = n + 1; i-- > 0;) {
            const double before = i > 0 ? jet.Order[0][i - 1] : 0.0;
            jet.Order[0][i] = t * before + (1.0 - t) * (i < n ? jet.Order[0][i] : 0.0);
        }
    }
    return jet;
}

/// A homogeneous value in doubles.
struct WeightedPoint {
    Vec3 Xyz{0.0, 0.0, 0.0};
    double W = 0.0;
};

/// The patch's jet at parameters, from the middles of its enclosed poles;
/// nothing where the weight is not positive.
[[nodiscard]] std::optional<PointJet> PointJetAt(const Patch& p, const double u, const double v)
{
    const Net& net = p.Poles;
    const BernsteinJet alongU = BernsteinAt(net.CountU, p.Parameters.X, u);
    const BernsteinJet alongV = BernsteinAt(net.CountV, p.Parameters.Y, v);
    std::array<std::array<WeightedPoint, 3>, 3> h{};
    for (std::size_t i = 0; i < net.CountU; ++i) {
        for (std::size_t j = 0; j < net.CountV; ++j) {
            const HPoint& pole = net.Poles[i * net.CountV + j];
            const Vec3 xyz = MiddleVec(XyzOf(pole));
            const double w = Midpoint(pole.W);
            for (std::size_t a = 0; a < 3; ++a) {
                for (std::size_t b = 0; a + b < 3; ++b) {
                    const double basis = alongU.Order[a][i] * alongV.Order[b][j];
                    h[a][b].Xyz = h[a][b].Xyz + basis * xyz;
                    h[a][b].W += basis * w;
                }
            }
        }
    }
    const double w = h[0][0].W;
    if (!(w > 0.0) || !std::isfinite(w)) {
        return std::nullopt;
    }
    const Vec3 point = h[0][0].Xyz / w;
    const Vec3 pu = (h[1][0].Xyz - h[1][0].W * point) / w;
    const Vec3 pv = (h[0][1].Xyz - h[0][1].W * point) / w;
    return PointJet{point,
                    pu,
                    pv,
                    (h[2][0].Xyz - 2.0 * h[1][0].W * pu - h[2][0].W * point) / w,
                    (h[1][1].Xyz - h[0][1].W * pu - h[1][0].W * pv - h[1][1].W * point) / w,
                    (h[0][2].Xyz - 2.0 * h[0][1].W * pv - h[0][2].W * point) / w};
}

/// The normal N = P_u x P_v of a jet and its partials.
[[nodiscard]] NormalJet NormalOf(const Jet& j)
{
    return {CrossOf(j.Pu, j.Pv), PlusOf(CrossOf(j.Puu, j.Pv), CrossOf(j.Pu, j.Puv)),
            PlusOf(CrossOf(j.Puv, j.Pv), CrossOf(j.Pu, j.Pvv))};
}

/// A small patch S and a patch C meant to cover it, as a pair (S, C), with
/// their nets and their jets over the whole patches.
struct NodeSystem {
    const PatchPair& Pair;
    const SecondNets& S;
    const SecondNets& C;
    const NodeFrame& Frame;
    const Jet& OverS;
    const Jet& OverC;
};

[[nodiscard]] IntervalsN<4> Unknown4()
{
    const Interval all = Interval::Everything();
    return {all, all, all, all};
}

/// The critical point of S's height over C, solved for (u_S, v_S, u_C, v_C):
///     e1 . (S - C) = 0,  e2 . (S - C) = 0,  S_u . N_C = 0,  S_v . N_C = 0,
/// N_C = C_u x C_v, rational patches by their jets.
[[nodiscard]] Isolated<4> CriticalPoint(const NodeSystem& sys)
{
    const Patch& small = sys.Pair.A;
    const Patch& cover = sys.Pair.B;
    const NormalJet n = NormalOf(sys.OverC);
    const Jet& js = sys.OverS;
    const Jet& jc = sys.OverC;
    const NodeFrame& f = sys.Frame;
    IntervalMatrix<4> j{};
    j[0] = {DotOf(f.E1, js.Pu), DotOf(f.E1, js.Pv), -DotOf(f.E1, jc.Pu), -DotOf(f.E1, jc.Pv)};
    j[1] = {DotOf(f.E2, js.Pu), DotOf(f.E2, js.Pv), -DotOf(f.E2, jc.Pu), -DotOf(f.E2, jc.Pv)};
    j[2] = {DotOf(js.Puu, n.N), DotOf(js.Puv, n.N), DotOf(js.Pu, n.Nu), DotOf(js.Pu, n.Nv)};
    j[3] = {DotOf(js.Puv, n.N), DotOf(js.Pvv, n.N), DotOf(js.Pv, n.Nu), DotOf(js.Pv, n.Nv)};
    const IntervalsN<4> box{small.Parameters.X, small.Parameters.Y, cover.Parameters.X,
                            cover.Parameters.Y};
    return Krawczyk<4>(box, j, [&](const std::array<double, 4>& m) {
        const std::optional<Jet> at = JetAt(small, sys.S, Interval{m[0]}, Interval{m[1]});
        const std::optional<Jet> on = JetAt(cover, sys.C, Interval{m[2]}, Interval{m[3]});
        if (!at || !on) {
            return Unknown4();
        }
        const Bounds r = MinusOf(at->P, on->P);
        const Bounds normal = CrossOf(on->Pu, on->Pv);
        return IntervalsN<4>{DotOf(f.E1, r), DotOf(f.E2, r), DotOf(at->Pu, normal),
                             DotOf(at->Pv, normal)};
    });
}

/// The patch's points over enclosed parameters.
[[nodiscard]] Bounds XyzOver(const Patch& p, const Interval& u, const Interval& v)
{
    const HPoint h = ValueOf(p.Poles, p.Parameters, u, v);
    if (!(h.W.GetLower() > 0.0)) {
        return Unbounded();
    }
    return CartesianOf(h);
}

/// How far apart the two surfaces can be at the critical point.
[[nodiscard]] Interval GapAt(const PatchPair& pair, const IntervalsN<4>& x)
{
    return DistanceBetween(MinusOf(XyzOver(pair.A, x[0], x[1]), XyzOver(pair.B, x[2], x[3])));
}

/// e . P over a pole line or net, by the convex hull of its Cartesian poles
/// (weights proved positive; otherwise everything).
[[nodiscard]] Interval Across(const std::vector<HPoint>& poles, const Bounds& e)
{
    Interval range;
    for (const HPoint& h : poles) {
        if (!(h.W.GetLower() > 0.0)) {
            return Interval::Everything();
        }
        range = Hull(range, DotOf(e, CartesianOf(h)));
    }
    return range;
}

/// Whether the projection of a pole line, cut in halves to a depth, misses
/// the box x by y of the plane.
[[nodiscard]] bool ProjectedApart(const std::vector<HPoint>& line, const NodeFrame& f,
                                  const Interval& x, const Interval& y, const int depth)
{
    if (Intersection(Across(line, f.E1), x).IsEmpty() ||
        Intersection(Across(line, f.E2), y).IsEmpty()) {
        return true;
    }
    if (depth == 0) {
        return false;
    }
    std::vector<HPoint> lower;
    std::vector<HPoint> upper;
    SplitLine(line, Interval{0.5}, lower, upper);
    return ProjectedApart(lower, f, x, y, depth - 1) && ProjectedApart(upper, f, x, y, depth - 1);
}

/// Facts 1 and 2: C projects one to one, and S's projection keeps clear of
/// the projection of C's edges.
[[nodiscard]] bool Covered(const NodeSystem& sys)
{
    const Patch& small = sys.Pair.A;
    const Patch& cover = sys.Pair.B;
    const Matrix2 dq = ProjectedJacobian(sys.Frame, sys.OverC.Pu, sys.OverC.Pv);
    if (!ExcludesZero(dq[0][0] * dq[1][1] - dq[0][1] * dq[1][0])) {
        return false;
    }
    const Interval x = Across(small.Poles.Poles, sys.Frame.E1);
    const Interval y = Across(small.Poles.Poles, sys.Frame.E2);
    constexpr int depth = 6;
    for (const bool alongU : {true, false}) {
        const std::size_t last = LineCount(cover.Poles, alongU) - 1;
        for (const std::size_t line : {std::size_t{0}, last}) {
            if (!ProjectedApart(LineOf(cover.Poles, alongU, line), sys.Frame, x, y, depth)) {
                return false;
            }
        }
    }
    return true;
}

/// The inverse of C's projection Jacobian Dq, enclosed over C's box: each
/// entry an adjugate entry over the determinant, which excludes zero.
[[nodiscard]] std::optional<Matrix2> InverseOf(const Matrix2& dq)
{
    const Interval det = dq[0][0] * dq[1][1] - dq[0][1] * dq[1][0];
    if (!ExcludesZero(det)) {
        return std::nullopt;
    }
    return Matrix2{{{dq[1][1] / det, -dq[0][1] / det}, {-dq[1][0] / det, dq[0][0] / det}}};
}

[[nodiscard]] std::optional<Matrix2> InverseProjection(const NodeSystem& sys)
{
    return InverseOf(ProjectedJacobian(sys.Frame, sys.OverC.Pu, sys.OverC.Pv));
}

/// nu = n - G1 e1 - G2 e2 for G = Dq^-T (n . C_u, n . C_v), the gradient of
/// C's graph: the frame's normal less its slope, across C's tangent plane.
[[nodiscard]] Bounds CoNormal(const NodeFrame& f, const Matrix2& inverse, const Jet& c)
{
    const Interval w1 = DotOf(f.N, c.Pu);
    const Interval w2 = DotOf(f.N, c.Pv);
    const Interval g1 = inverse[0][0] * w1 + inverse[1][0] * w2;
    const Interval g2 = inverse[0][1] * w1 + inverse[1][1] * w2;
    return {f.N[0] - g1 * f.E1[0] - g2 * f.E2[0], f.N[1] - g1 * f.E1[1] - g2 * f.E2[1],
            f.N[2] - g1 * f.E1[2] - g2 * f.E2[2]};
}

/// [nu . P_jk], a jet's second partials along nu.
[[nodiscard]] Matrix2 SecondAlong(const Bounds& nu, const Jet& j)
{
    return Matrix2{{{DotOf(nu, j.Puu), DotOf(nu, j.Puv)}, {DotOf(nu, j.Puv), DotOf(nu, j.Pvv)}}};
}

/// The Hessian of C's graph, Dq^-T [nu . C_jk] Dq^-1.
[[nodiscard]] Matrix2 GraphHessian(const Bounds& nu, const Jet& c, const Matrix2& inverse)
{
    return Times(Transposed(inverse), Times(SecondAlong(nu, c), inverse));
}

/// The Hessian of the height of a surface with jet s over the graph of one
/// with jet c, Dq^-1 enclosed in `inverse`.
[[nodiscard]] Matrix2 HeightHessianOf(const NodeFrame& f, const Jet& s, const Jet& c,
                                      const Matrix2& inverse)
{
    const Bounds nu = CoNormal(f, inverse, c);
    const Matrix2 graph = GraphHessian(nu, c, inverse);
    const Matrix2 dp = ProjectedJacobian(f, s.Pu, s.Pv);
    const Matrix2 pulled = Times(Transposed(dp), Times(graph, dp));
    const Matrix2 own = SecondAlong(nu, s);
    return Matrix2{{{own[0][0] - pulled[0][0], own[0][1] - pulled[0][1]},
                    {own[1][0] - pulled[1][0], own[1][1] - pulled[1][1]}}};
}

/// Fact 4's enclosure of the Hessian of S's height over C, on S's box.
[[nodiscard]] Matrix2 HeightHessian(const NodeSystem& sys, const Matrix2& inverse)
{
    return HeightHessianOf(sys.Frame, sys.OverS, sys.OverC, inverse);
}

/// Fact 4's Lyapunov function Q(x) = x^T M x and the symmetric part of
/// P = M J H over the Hessian's enclosure: its diagonal and off-diagonal.
struct Lyapunov {
    Matrix2 M;
    Interval P00;
    Interval P11;
    Interval S01;
};

[[nodiscard]] std::optional<Lyapunov> LyapunovOf(const Matrix2& h)
{
    const double h00 = Midpoint(h[0][0]);
    const double h11 = Midpoint(h[1][1]);
    const double h01 = 0.5 * (Midpoint(h[0][1]) + Midpoint(h[1][0]));
    if (!std::isfinite(h00) || !std::isfinite(h11) || !std::isfinite(h01)) {
        return std::nullopt;
    }
    // J H0 = [[-h01, -h11], [h00, h01]]; M is its symmetric part.
    const Interval off{0.5 * (h00 - h11)};
    const Matrix2 m{{{Interval{-h01}, off}, {off, Interval{h01}}}};
    const Matrix2 jh{{{-h[1][0], -h[1][1]}, {h[0][0], h[0][1]}}};
    const Matrix2 p = Times(m, jh);
    return Lyapunov{m, p[0][0], p[1][1], Interval{0.5} * (p[0][1] + p[1][0])};
}

/// Fact 4's Lyapunov test: sym(M J H) positive definite over the enclosure.
[[nodiscard]] bool LevelCurvesLeave(const Matrix2& h)
{
    const std::optional<Lyapunov> l = LyapunovOf(h);
    return l && l->P00.GetLower() > 0.0 && (l->P00 * l->P11 - l->S01 * l->S01).GetLower() > 0.0;
}

/// Whether the enclosure lies strictly inside the stretch.
[[nodiscard]] bool Inside(const Interval& x, const Interval& stretch)
{
    return stretch.GetLower() < x.GetLower() && x.GetUpper() < stretch.GetUpper();
}

/// A settled node, in the pair's own order (small, cover): the node and the
/// four ends of its half-branches on the small patch's edges.
struct NodeEnds {
    Seed Node;
    std::vector<Seed> Ends;
};

/// What the proof knows of the critical point: its box (s*, c*), the height
/// h(s*) = n . (S - C) there, h's Hessian over S's box and Dq^-1 over C's.
struct NodeAt {
    IntervalsN<4> Box;
    Interval Height;
    Matrix2 Hessian;
    Matrix2 Inverse;
};

/// The deepest an edge of the small patch is halved while its roots are
/// counted.
constexpr int EdgeDepth = 12;

/// One edge of the small patch near a node, and the node's projection.
struct NodeEdge {
    const NodeSystem& Sys;
    const NodeAt& At;
    bool AlongU;
    bool Upper;
    double Fixed;
    Interval NodeX;
    Interval NodeY;
};

/// Whether Taylor's theorem keeps the height off zero on a piece of the
/// edge: h(s) in h(s*) + (s - s*)^T H (s - s*) / 2, grad h(s*) = 0.
[[nodiscard]] bool HeightApart(const NodeEdge& e, const Interval& piece)
{
    const Interval du = (e.AlongU ? piece : Interval{e.Fixed}) - e.At.Box[0];
    const Interval dv = (e.AlongU ? Interval{e.Fixed} : piece) - e.At.Box[1];
    const Matrix2& h = e.At.Hessian;
    return ExcludesZero(e.At.Height +
                        Interval{0.5} * (h[0][0] * Squared(du) + (h[0][1] + h[1][0]) * du * dv +
                                         h[1][1] * Squared(dv)));
}

/// The part of C that can hold a root on a piece of the edge, by the mean
/// value theorem: q(c) - q(c*) = M (c - c*) with M in Dq's enclosure, so
/// c lies in c* + Dq^-1 (p(piece) - p(s*)), as p(s*) = q(c*) exactly.
[[nodiscard]] Result<std::optional<Patch>> CoverReach(const NodeEdge& e,
                                                      const std::vector<HPoint>& line)
{
    const Patch& cover = e.Sys.Pair.B;
    const Matrix2& inverse = e.At.Inverse;
    const Interval px = Across(line, e.Sys.Frame.E1) - e.NodeX;
    const Interval py = Across(line, e.Sys.Frame.E2) - e.NodeY;
    const Interval u =
        Intersection(e.At.Box[2] + inverse[0][0] * px + inverse[0][1] * py, cover.Parameters.X);
    const Interval v =
        Intersection(e.At.Box[3] + inverse[1][0] * px + inverse[1][1] * py, cover.Parameters.Y);
    if (u.IsEmpty() || v.IsEmpty()) {
        return std::optional<Patch>{};
    }
    STEREON_TRY(std::optional<Patch> part, Clipped(cover, true, u));
    if (!part) {
        return std::optional<Patch>{};
    }
    return Clipped(std::move(*part), false, v);
}

/// The root on one piece of the edge: none when the height keeps off zero
/// there or no part of C can hold one, else Krawczyk's operator's verdict.
[[nodiscard]] Isolation PieceRoot(const NodeEdge& e, const Interval& piece, const double join,
                                  std::vector<Seed>& seeds)
{
    if (HeightApart(e, piece)) {
        return Isolation::None;
    }
    const Result<std::optional<Patch>> carrier = Clipped(e.Sys.Pair.A, e.AlongU, piece);
    if (!carrier) {
        return Isolation::Unsettled; // A failed cut cannot prove an edge root absent.
    }
    if (!*carrier) {
        return Isolation::None;
    }
    const std::vector<HPoint> line = EdgeLine(**carrier, e.AlongU, e.Upper);
    const Result<std::optional<Patch>> part = CoverReach(e, line);
    if (!part) {
        return Isolation::Unsettled;
    }
    if (!*part) {
        return Isolation::None;
    }
    const Edge edge{**carrier, e.AlongU, e.Fixed};
    const Isolated<3> root =
        RootOnEdge(edge, line, LocalHullsOf(**carrier), **part, LocalHullsOf(**part));
    if (root.Outcome == Isolation::Unique) {
        AddSeed(seeds, SeedOfRoot(edge, root, **part, true), join);
    }
    return root.Outcome;
}

/// The roots of one edge of the small patch against C, each isolated by
/// Krawczyk's operator on a piece of the edge against the part of C that
/// can hold it, a piece halved while it is not settled; false when one is
/// still not settled at the deepest halving.
[[nodiscard]] bool NodeEdgeRoots(const NodeSystem& sys, const NodeAt& at, const bool alongU,
                                 const bool upper, const double join, std::vector<Seed>& seeds)
{
    const Interval across = StretchOf(sys.Pair.A, !alongU);
    const Bounds node = XyzOver(sys.Pair.A, at.Box[0], at.Box[1]);
    const NodeEdge e{sys,
                     at,
                     alongU,
                     upper,
                     upper ? across.GetUpper() : across.GetLower(),
                     DotOf(sys.Frame.E1, node),
                     DotOf(sys.Frame.E2, node)};
    std::vector<std::pair<Interval, int>> work{{StretchOf(sys.Pair.A, alongU), 0}};
    while (!work.empty()) {
        const auto [piece, depth] = work.back();
        work.pop_back();
        if (PieceRoot(e, piece, join, seeds) != Isolation::Unsettled) {
            continue;
        }
        if (depth >= EdgeDepth) {
            return false;
        }
        const double middle = Midpoint(piece);
        work.emplace_back(Interval{piece.GetLower(), middle}, depth + 1);
        work.emplace_back(Interval{middle, piece.GetUpper()}, depth + 1);
    }
    return true;
}

/// Fact 3: the critical point isolated, strictly inside both boxes, the
/// surfaces there within the tolerance.
[[nodiscard]] std::optional<IntervalsN<4>> ProvedCritical(const NodeSystem& sys,
                                                          const double tolerance)
{
    const Isolated<4> critical = CriticalPoint(sys);
    const Box2& small = sys.Pair.A.Parameters;
    const Box2& cover = sys.Pair.B.Parameters;
    const IntervalsN<4>& x = critical.Box;
    if (critical.Outcome != Isolation::Unique || !Inside(x[0], small.X) || !Inside(x[1], small.Y) ||
        !Inside(x[2], cover.X) || !Inside(x[3], cover.Y) ||
        GapAt(sys.Pair, x).GetUpper() > tolerance) {
        return std::nullopt;
    }
    return x;
}

/// The four ends on S's edges, or nothing when they are not exactly four or
/// one is not settled. By fact 2 no root lies on C's edges.
[[nodiscard]] std::optional<std::vector<Seed>> NodeEndsOf(const NodeSystem& sys, const NodeAt& at,
                                                          const double join)
{
    std::vector<Seed> ends;
    for (const bool alongU : {true, false}) {
        for (const bool upper : {false, true}) {
            if (!NodeEdgeRoots(sys, at, alongU, upper, join, ends)) {
                return std::nullopt;
            }
        }
    }
    if (ends.size() != 4) {
        return std::nullopt;
    }
    return ends;
}

/// A proved node's ends and what the proof knows of its critical point.
struct NodeProof {
    NodeEnds Ends;
    NodeAt At;
};

/// Facts 1 to 4 on a pair (small, cover), with the tolerance the surfaces
/// may be apart at the node and the join of seeds.
[[nodiscard]] std::optional<NodeProof> ProvedNodeAt(const PatchPair& pair, const Vec3& normal,
                                                    const SearchSettings& s)
{
    const std::optional<NodeFrame> frame = FrameAbout(normal);
    if (!frame) {
        return std::nullopt;
    }
    const SecondNets small = SecondNetsOf(pair.A);
    const SecondNets cover = SecondNetsOf(pair.B);
    const std::optional<Jet> overS = JetOver(pair.A, small);
    const std::optional<Jet> overC = JetOver(pair.B, cover);
    if (!overS || !overC) {
        return std::nullopt;
    }
    const NodeSystem sys{pair, small, cover, *frame, *overS, *overC};
    const std::optional<IntervalsN<4>> x = ProvedCritical(sys, s.Tolerance);
    const std::optional<Matrix2> inverse =
        x && Covered(sys) ? InverseProjection(sys) : std::nullopt;
    if (!inverse) {
        return std::nullopt;
    }
    const Matrix2 hessian = HeightHessian(sys, *inverse);
    if (!LevelCurvesLeave(hessian)) {
        return std::nullopt;
    }
    const Bounds onS = XyzOver(pair.A, (*x)[0], (*x)[1]);
    const Bounds gap = MinusOf(onS, XyzOver(pair.B, (*x)[2], (*x)[3]));
    const NodeAt at{*x, DotOf(frame->N, gap), hessian, *inverse};
    std::optional<std::vector<Seed>> ends = NodeEndsOf(sys, at, s.Join);
    if (!ends) {
        return std::nullopt;
    }
    const std::array<double, 4> m = MidpointsOf<4>(*x);
    const Seed node{Middle(onS), Point2{m[0], m[1]}, Point2{m[2], m[3]}};
    return NodeProof{NodeEnds{node, std::move(*ends)}, at};
}

/// The node's four ends, or nothing (ProvedNodeAt).
[[nodiscard]] std::optional<NodeEnds> ProvedNode(const PatchPair& pair, const Vec3& normal,
                                                 const SearchSettings& s)
{
    std::optional<NodeProof> proof = ProvedNodeAt(pair, normal, s);
    return proof ? std::optional<NodeEnds>{std::move(proof->Ends)} : std::nullopt;
}

/// A patch cut into a centre over `inner`, strictly inside it, and the four
/// pieces around it: two strips across u, and two pieces of the middle strip.
struct Centred {
    Patch Centre;
    std::vector<Patch> Rest;
};

[[nodiscard]] std::optional<Centred> CentredOn(const Patch& p, const Box2& inner)
{
    auto low = Split(p, true, inner.X.GetLower());
    if (!low) {
        return std::nullopt;
    }
    auto high = Split(low->second, true, inner.X.GetUpper());
    if (!high) {
        return std::nullopt;
    }
    auto below = Split(high->first, false, inner.Y.GetLower());
    if (!below) {
        return std::nullopt;
    }
    auto above = Split(below->second, false, inner.Y.GetUpper());
    if (!above) {
        return std::nullopt;
    }
    std::vector<Patch> rest{std::move(low->first), std::move(high->second), std::move(below->first),
                            std::move(above->second)};
    return Centred{std::move(above->first), std::move(rest)};
}

/// The box of half-widths r around a point.
/// The box reaching r beyond a point and 2 SplitFraction r, some 0.94 r,
/// short of it: off-centre for the reason the cuts are, as symmetric input
/// would otherwise end a branch exactly on a cut.
[[nodiscard]] Box2 Around(const Point2& c, const double ru, const double rv)
{
    constexpr double shorter = 2.0 * SplitFraction;
    return {Interval{c.X - shorter * ru, c.X + ru}, Interval{c.Y - shorter * rv, c.Y + rv}};
}

/// How far a point lies inside a box, along each direction.
[[nodiscard]] std::array<double, 2> Margins(const Point2& c, const Box2& box)
{
    return {std::min(c.X - box.X.GetLower(), box.X.GetUpper() - c.X),
            std::min(c.Y - box.Y.GetLower(), box.Y.GetUpper() - c.Y)};
}

[[nodiscard]] Seed Swapped(const Seed& seed)
{
    return {seed.Position, seed.OnB, seed.OnA};
}

[[nodiscard]] Vec3 NormalAt(const Patch& p, const SecondNets& s, const double u, const double v)
{
    const std::optional<Jet> j = JetAt(p, s, Interval{u}, Interval{v});
    return j ? MiddleVec(CrossOf(j->Pu, j->Pv)) : Vec3{0.0, 0.0, 0.0};
}

/// A patch's first derivatives and second form along n at a point, from its
/// jet: what FormSign compares.
[[nodiscard]] std::optional<LocalForm> FormAt(const Patch& p, const SecondNets& s, const double u,
                                              const double v, const Vec3& n)
{
    const std::optional<Jet> j = JetAt(p, s, Interval{u}, Interval{v});
    if (!j) {
        return std::nullopt;
    }
    return LocalForm{
        MiddleVec(j->Pu),
        MiddleVec(j->Pv),
        {Dot(n, MiddleVec(j->Puu)), Dot(n, MiddleVec(j->Puv)), Dot(n, MiddleVec(j->Pvv))}};
}

/// Immutable derivative data of one cell, shared by the two orientations
/// of a singular-node candidate. The same interval nets and jets are used
/// in both orientations; only the covering frame and critical system change.
struct CandidateJets {
    SecondNets Nets;
    std::optional<Jet> Over;
};

/// Build the derivative nets and their whole-cell jet once.
[[nodiscard]] CandidateJets CandidateJetsOf(const Patch& patch)
{
    SecondNets nets = SecondNetsOf(patch);
    const std::optional<Jet> over = JetOver(patch, nets);
    return {std::move(nets), over};
}

/// Where a pair (small, cover) may hold a node: a critical point isolated,
/// within the tolerance, its relative form indefinite. A touch or anything
/// unsettled is not one.
[[nodiscard]] std::optional<std::array<double, 4>> NodeCandidateWith(const PatchPair& pair,
                                                                     const SearchSettings& s,
                                                                     const CandidateJets& onSmall,
                                                                     const CandidateJets& onCover)
{
    const SecondNets& small = onSmall.Nets;
    const SecondNets& cover = onCover.Nets;
    const std::optional<Jet>& overS = onSmall.Over;
    const std::optional<Jet>& overC = onCover.Over;
    if (!overS || !overC) {
        return std::nullopt;
    }
    const std::optional<NodeFrame> frame = FrameAbout(MiddleVec(CrossOf(overC->Pu, overC->Pv)));
    if (!frame) {
        return std::nullopt;
    }
    const Isolated<4> critical = CriticalPoint({pair, small, cover, *frame, *overS, *overC});
    if (critical.Outcome != Isolation::Unique ||
        GapAt(pair, critical.Box).GetUpper() > s.Tolerance) {
        return std::nullopt;
    }
    const std::array<double, 4> m = MidpointsOf<4>(critical.Box);
    const Vec3 normal = NormalAt(pair.B, cover, m[2], m[3]);
    if (!(Length(normal) > 0.0)) {
        return std::nullopt;
    }
    const Vec3 n = Normalized(normal);
    const std::optional<LocalForm> onS = FormAt(pair.A, small, m[0], m[1], n);
    const std::optional<LocalForm> onC = FormAt(pair.B, cover, m[2], m[3], n);
    if (!onS || !onC || FormSign(*onS, *onC) >= 0) {
        return std::nullopt;
    }
    return m;
}

/// Single-orientation callers (continued cut patches) use the same proof.
[[nodiscard]] std::optional<std::array<double, 4>> NodeCandidate(const PatchPair& pair,
                                                                 const SearchSettings& s)
{
    return NodeCandidateWith(pair, s, CandidateJetsOf(pair.A), CandidateJetsOf(pair.B));
}

/// How often the covering and the small patch are narrowed around a node
/// candidate before it is left to the cutting.
constexpr int CoverNarrowings = 3;
constexpr int SmallNarrowings = 8;

/// A node settled on the centred pair: its four arcs, and the rest of the
/// pair, cut around the centred one, back on the stack.
void RecordNode(const NodeEnds& ends, const Centred& small, const Centred& cover,
                const PatchPair& oriented, const bool smallIsA, Findings& found,
                std::vector<PatchPair>& stack)
{
    const auto ordered = [&](const Seed& seed) { return smallIsA ? seed : Swapped(seed); };
    const Seed node = ordered(ends.Node);
    const Box2& boxA = smallIsA ? small.Centre.Parameters : cover.Centre.Parameters;
    const Box2& boxB = smallIsA ? cover.Centre.Parameters : small.Centre.Parameters;
    for (const Seed& e : ends.Ends) {
        const Seed end = ordered(e);
        const Vec3 d = ToVec(end.Position) - ToVec(node.Position);
        found.Arcs.push_back({node, end, d / Length(d), boxA, boxB});
    }
    found.Nodes.push_back(node.Position);
    for (const Patch& piece : small.Rest) {
        stack.push_back(smallIsA ? PatchPair{piece, oriented.B} : PatchPair{oriented.B, piece});
    }
    for (const Patch& piece : cover.Rest) {
        stack.push_back(smallIsA ? PatchPair{small.Centre, piece} : PatchPair{piece, small.Centre});
    }
}

/// A node candidate's place in an oriented pair (small, cover): its
/// parameters on each, and how far they lie inside the patches.
struct Placed {
    Point2 OnS;
    Point2 OnC;
    std::array<double, 2> MarginS;
    std::array<double, 2> MarginC;
};

/// The candidate's covering cell narrowed j times, and within it the small
/// cell narrowed until the node is proved, or nothing.
[[nodiscard]] bool SettleCentred(const PatchPair& oriented, const Placed& at, const int j,
                                 const bool smallIsA, const SearchSettings& s, Findings& found,
                                 std::vector<PatchPair>& stack)
{
    const double fc = std::ldexp(0.5, -j);
    const std::optional<Centred> cover =
        CentredOn(oriented.B, Around(at.OnC, fc * at.MarginC[0], fc * at.MarginC[1]));
    if (!cover) {
        return false;
    }
    const Vec3 normal = NormalAt(cover->Centre, SecondNetsOf(cover->Centre), at.OnC.X, at.OnC.Y);
    for (int k = 0; k < SmallNarrowings; ++k) {
        const double fs = std::ldexp(0.5, -k);
        const std::optional<Centred> small =
            CentredOn(oriented.A, Around(at.OnS, fs * at.MarginS[0], fs * at.MarginS[1]));
        if (!small) {
            continue;
        }
        if (const std::optional<NodeEnds> ends =
                ProvedNode({small->Centre, cover->Centre}, normal, s)) {
            RecordNode(*ends, *small, *cover, oriented, smallIsA, found, stack);
            return true;
        }
    }
    return false;
}

/// A pair holding a node candidate, either patch taken as the small one:
/// the small patch's cell around the node narrowed until the covering
/// cell, also centred on it, is proved to cover it and facts 1 to 4 hold.
/// The pair is then the centred pair, settled, and the pieces around it.
[[nodiscard]] bool SettleNode(const PatchPair& pair, const SearchSettings& s, Findings& found,
                              std::vector<PatchPair>& stack)
{
    const CandidateJets onA = CandidateJetsOf(pair.A);
    const CandidateJets onB = CandidateJetsOf(pair.B);
    for (const bool smallIsA : {true, false}) {
        const PatchPair oriented = smallIsA ? pair : PatchPair{pair.B, pair.A};
        const std::optional<std::array<double, 4>> m =
            NodeCandidateWith(oriented, s, smallIsA ? onA : onB, smallIsA ? onB : onA);
        if (!m) {
            continue;
        }
        const Point2 onS{(*m)[0], (*m)[1]};
        const Point2 onC{(*m)[2], (*m)[3]};
        const Placed at{onS, onC, Margins(onS, oriented.A.Parameters),
                        Margins(onC, oriented.B.Parameters)};
        if (!(std::min(at.MarginS[0], at.MarginS[1]) > 0.0 &&
              std::min(at.MarginC[0], at.MarginC[1]) > 0.0)) {
            continue;
        }
        for (int j = 0; j < CoverNarrowings; ++j) {
            if (SettleCentred(oriented, at, j, smallIsA, s, found, stack)) {
                return true;
            }
        }
    }
    return false;
}

} // namespace
} // namespace Stereon::Detail

// In this order: each part uses the helpers of those before it.
// clang-format off
#include "SeamNode.hpp"
#include "TangentPieces.hpp"
#include "TangentBranch.hpp"
#include "TouchPoint.hpp"
#include "NodeOnCut.hpp"
#include "CutSeamNode.hpp"
// clang-format on

namespace Stereon::Detail {
namespace {

/// A pair with no advance direction. Settled here: a proved transverse node
/// (SettleNode), one on a knot line or seam (SettleSeamNode), a tangency
/// along a curve, traced across a Bezier patch (SettleTangent), or an
/// isolated touch, a unique point of common tangency with the surfaces
/// parting on every side of it (SettleTouchPoint). No solution rules out
/// only tangency, not a crossing; everything else is cut further, and fails
/// at the smallest pair.
[[nodiscard]] Settled SettleTouch(const PatchPair& pair, const SearchSettings& s, Findings& found,
                                  std::vector<PatchPair>& stack)
{
    STEREON_PROFILE_SCOPE("SSI generic: singular settlement");
    if (SettleNode(pair, s, found, stack) || SettleSeamNode(pair, s, found, stack) ||
        SettleCutNode(pair, s, found, stack) || SettleCutSeamNode(pair, s, found, stack) ||
        SettleTangent(pair, s, found, stack) || SettleTouchPoint(pair, s, found, stack)) {
        return Settled::Done;
    }
    return Settled::Cut;
}

/// A patch normal supplies a separating axis even when world-axis boxes
/// overlap. The projected pole hulls and the tolerance test are enclosed.
[[nodiscard]] bool ApartAlongNormal(const PatchPair& pair, const Hulls& hulls,
                                    const double tolerance)
{
    const Bounds normals = CrossOf(hulls.Du, hulls.Dv);
    if (!AllBounded(normals)) {
        return false;
    }
    const Vec3 n = MiddleVec(normals);
    const Bounds axis{Interval{n.X}, Interval{n.Y}, Interval{n.Z}};
    const Interval a = Across(pair.A.Poles.Poles, axis);
    const Interval b = Across(pair.B.Poles.Poles, axis);
    const Interval threshold = Interval{tolerance} * DistanceBetween(axis);
    return (a - b).GetLower() > threshold.GetUpper() || (b - a).GetLower() > threshold.GetUpper();
}

/// The patch in the frame's coordinates: each homogeneous pole's (X, Y, Z)
/// taken to (e1 . X, e2 . X, n . X), enclosed.
[[nodiscard]] Patch InFrame(const Patch& p, const NodeFrame& f)
{
    Net net = p.Poles;
    for (HPoint& h : net.Poles) {
        const Bounds xyz{h.X, h.Y, h.Z};
        h = {DotOf(f.E1, xyz), DotOf(f.E2, xyz), DotOf(f.N, xyz), h.W};
    }
    return MakePatch(p.Parameters, std::move(net));
}

/// A frame about a patch's middle normal, its matrix (rows e1, e2, n) proved
/// of positive determinant, so invertible and orientation-preserving.
[[nodiscard]] std::optional<NodeFrame> FrameOfPatch(const Hulls& h)
{
    const Bounds n = CrossOf(h.Du, h.Dv);
    const std::optional<NodeFrame> f = AllBounded(n) ? FrameAbout(MiddleVec(n)) : std::nullopt;
    if (!f || !(DotOf(f->N, CrossOf(f->E1, f->E2)).GetLower() > 0.0)) {
        return std::nullopt;
    }
    return f;
}

/// A direction L' proved in the frame (AdvanceDirection on the pair in its
/// coordinates), taken back to world axes. For the frame's matrix M, rows
/// e1, e2 and n, the partials become M S_u and M S_v, their normals cof(M) n,
/// and the cross of those t' = det(M) M t for t = n_A x n_B, so
/// (M^T L') . t = (L' . t') / det(M). The double d returned is M^T L' scaled
/// by s and rounded, d = s M^T L' + r, so d . t = s (L' . t') / det(M) + r . t:
/// both terms enclosed, the frame's cone t' and the world's t, and the sum
/// proved positive, or nothing.
[[nodiscard]] std::optional<Vec3> WorldDirection(const NodeFrame& f, const Vec3& l,
                                                 const Bounds& inFrame, const Bounds& world)
{
    const Vec3 back = l.X * MiddleVec(f.E1) + l.Y * MiddleVec(f.E2) + l.Z * MiddleVec(f.N);
    const double length = Length(back);
    if (!(length > 0.0) || !std::isfinite(length) || !AllBounded(world)) {
        return std::nullopt;
    }
    const Vec3 d = back / length;
    const Interval s{1.0 / length};
    const Bounds exact = Exactly(d);
    const Interval lx{l.X};
    const Interval ly{l.Y};
    const Interval lz{l.Z};
    Bounds rounding;
    for (std::size_t i = 0; i < rounding.size(); ++i) {
        rounding[i] = exact[i] - s * (lx * f.E1[i] + ly * f.E2[i] + lz * f.N[i]);
    }
    const Interval det = DotOf(f.N, CrossOf(f.E1, f.E2));
    const Interval along = s * DotOf(Exactly(l), inFrame) / det + DotOf(rounding, world);
    if (!(det.GetLower() > 0.0 && along.GetLower() > 0.0)) {
        return std::nullopt;
    }
    return d;
}

/// An advance direction in a frame about either patch's middle normal
/// (WorldDirection), after the world-axis test and the separation proof.
/// Boxes of the partials wrap their vectors less when the axes follow the
/// surfaces, allowing transverse cells several times larger.
[[nodiscard]] std::optional<Vec3> AdvanceInFrame(const PatchPair& pair, const Hulls& a,
                                                 const Hulls& b)
{
    for (const Hulls* h : {&b, &a}) {
        const std::optional<NodeFrame> f = FrameOfPatch(*h);
        if (!f) {
            continue;
        }
        const Hulls fa = LocalHullsOf(InFrame(pair.A, *f));
        const Hulls fb = LocalHullsOf(InFrame(pair.B, *f));
        if (const std::optional<Vec3> l = AdvanceDirection(fa, fb)) {
            if (const std::optional<Vec3> d =
                    WorldDirection(*f, *l, TangentCone(fa, fb), TangentCone(a, b))) {
                return d;
            }
        }
    }
    return std::nullopt;
}

/// The pair's seeds (SeedsOf) found on the pair in a frame about either
/// patch's middle normal, when they are not settled in world axes: a
/// boundary root at a grazing angle needs a tight Jacobian, and boxes of the
/// partials in world axes wrap a tilted patch's. Roots are parameters, the
/// same in any frame; positions are evaluated back on A in world axes.
[[nodiscard]] std::optional<std::vector<Seed>> SeedsInFrame(const PatchPair& pair, const Hulls& a,
                                                            const Hulls& b, const double join,
                                                            const int halvings)
{
    for (const Hulls* h : {&b, &a}) {
        const std::optional<NodeFrame> f = FrameOfPatch(*h);
        if (!f) {
            continue;
        }
        const PatchPair turned{InFrame(pair.A, *f), InFrame(pair.B, *f)};
        std::optional<std::vector<Seed>> seeds =
            SeedsOf({turned, LocalHullsOf(turned.A), LocalHullsOf(turned.B), join, halvings});
        if (!seeds) {
            continue;
        }
        for (Seed& seed : *seeds) {
            seed.Position = Middle(CartesianOf(ValueOf(
                pair.A.Poles, pair.A.Parameters, Interval{seed.OnA.X}, Interval{seed.OnA.Y})));
        }
        return seeds;
    }
    return std::nullopt;
}

/// The pair's cells cut afresh from the single patches of a proved loop's
/// atlases. Every cut of a subdivision widens the poles' enclosures, and
/// deep in a search the widening exceeds what a grazing root is isolated to:
/// at an angle theta an error e in the poles moves the root by about
/// e / theta. A cell cut directly has a few cuts' rounding at any depth. It
/// encloses the same surface over the same parameters, so any proof on it
/// holds for the pair. Nothing when a cut cannot be enclosed.
[[nodiscard]] std::optional<PatchPair> RecutFromAtlas(const PatchPair& pair,
                                                      const SearchSettings& s)
{
    auto a = ClippedTo(s.OnA->Patches.front(), pair.A.Parameters);
    auto b = ClippedTo(s.OnB->Patches.front(), pair.B.Parameters);
    if (!a || !b) {
        return std::nullopt;
    }
    return PatchPair{std::move(*a), std::move(*b)};
}

/// With `isolated`, a pair that is neither transverse nor proved apart is
/// Deferred, not settled: SettleTouch reads the arcs and regions found so far
/// and records regions that carve later pairs, so its answer depends on the
/// order of the search.
[[nodiscard]] Settled Settle(const PatchPair& given, const SearchSettings& s, Findings& found,
                             std::vector<PatchPair>& stack, const bool isolated)
{
    STEREON_PROFILE_SCOPE("SSI generic: interval and transverse settlement");
    const auto recut = s.TransverseOnly ? RecutFromAtlas(given, s) : std::nullopt;
    const PatchPair& pair = recut ? *recut : given;
    const Hulls a = LocalHullsOf(pair.A);
    const Hulls b = LocalHullsOf(pair.B);
    std::optional<Vec3> direction = AdvanceDirection(a, b);
    if (!direction) {
        // A certified separating axis is enough, even when the normal
        // cones overlap. Avoid transforming both control nets and
        // enclosing their partials in up to two extra frames in that case.
        if (ApartAlongNormal(pair, a, s.Tolerance) || ApartAlongNormal(pair, b, s.Tolerance)) {
            return Settled::Done;
        }
        direction = AdvanceInFrame(pair, a, b);
    }
    if (direction) {
        const int halvings = HalvingsFor(pair, s);
        std::optional<std::vector<Seed>> seeds = SeedsOf({pair, a, b, s.Join, halvings});
        if (!seeds) {
            seeds = SeedsInFrame(pair, a, b, s.Join, halvings);
        }
        return SettleTransverse(pair, seeds, *direction, LoneReach(pair, a, b, *direction, s.Join),
                                found);
    }
    if (s.TransverseOnly) {
        return Settled::Cut;
    }
    if (isolated) {
        return Settled::Deferred;
    }
    return SettleTouch(pair, s, found, stack);
}

/// The pairs a search may visit more for each region a proof has settled.
/// Carving cuts every pair that overlaps a region along the region's sides,
/// and each piece is a pair to visit: a valley traced in a couple of hundred
/// boxes leaves that many regions, and the pairs beside them are cut into
/// more pieces than the fixed budget holds, though each is proved apart at
/// once. The allowance is per region, so a search that settles nothing
/// keeps the fixed budget, and the whole stays bounded by the proofs' own
/// limits on their boxes. A valley across a rational cylinder's knot line
/// takes up to about 86 000 visits for 256 regions, one across its seam in an
/// axial chart of proportional weights about 92 000 for 341
/// (GenericSSITangentSeamTests.cpp), and one along a quadric through a knot
/// line about 104 000 for 229 (GenericSSINodeTests.cpp).
constexpr std::size_t RegionAllowance = std::size_t{1} << 9;

/// The budget of a search with what it has settled so far: PairBudget and
/// RegionAllowance for each settled region.
[[nodiscard]] std::size_t BudgetWith(const Findings& found)
{
    return PairBudget + RegionAllowance * found.Regions.size();
}

/// How a walk of the search ended: its stack emptied; it stopped with the
/// stack at the frontier's size; or, isolated, it met a pair it may not
/// settle (Settled::Deferred).
enum class Walk : std::uint8_t { Finished, Frontier, Deferred };

/// One pair of the search: dropped, proved apart or settled, cut onto the
/// stack, or, isolated, Deferred (Settled::Deferred); `visited` counts it
/// against the budget (BudgetWith).
[[nodiscard]] Result<Settled> Stepped(const PatchPair& pair, std::vector<PatchPair>& stack,
                                      const SearchSettings& s, Findings& found,
                                      std::size_t& visited, const bool isolated)
{
    STEREON_PROFILE_SCOPE("SSI generic: pair subdivision");
    if (ProvedApart(pair.A.Extent, pair.B.Extent, s.Tolerance)) {
        return Settled::Done;
    }
    const Carving carving = Carved(pair, found.Regions, stack);
    if (carving == Carving::Consumed) {
        return Settled::Done;
    }
    if (carving == Carving::Failed) {
        return Fail(ErrorCode::IntersectionFailed,
                    "BSpline x BSpline: a cut along a settled node's region could not be "
                    "enclosed at patches " +
                        Describe(pair));
    }
    if (++visited > BudgetWith(found)) {
        return Fail(ErrorCode::IntersectionFailed,
                    "BSpline x BSpline: the search ran out of its budget at patches " +
                        Describe(pair));
    }
    const Settled settled = Settle(pair, s, found, stack, isolated);
    if (settled != Settled::Cut) {
        return settled;
    }
    const bool smallest =
        std::max(LargestWidth(pair.A.Extent), LargestWidth(pair.B.Extent)) <= s.Tolerance;
    if (smallest || !PushSplit(stack, pair)) {
        return Fail(ErrorCode::IntersectionFailed,
                    "BSpline x BSpline: a tangential contact, a branch point not proved a "
                    "transverse node or an overlap could not be resolved at patches " +
                        Describe(pair));
    }
    return Settled::Cut;
}

/// The search over `stack`, depth first, so that a pair that cannot be
/// settled is reached in about the depth of the subdivision, into `found`,
/// counting the pairs visited on `visited` against PairBudget. It stops
/// before a pair when the stack holds `frontier` pairs or more (0: never).
[[nodiscard]] Result<Walk> Walked(std::vector<PatchPair>& stack, const SearchSettings& s,
                                  Findings& found, std::size_t& visited, const bool isolated,
                                  const std::size_t frontier)
{
    while (!stack.empty()) {
        if (frontier != 0 && stack.size() >= frontier) {
            return Walk::Frontier;
        }
        const PatchPair pair = std::move(stack.back());
        stack.pop_back();
        STEREON_TRY(const Settled step, Stepped(pair, stack, s, found, visited, isolated));
        if (step == Settled::Deferred) {
            return Walk::Deferred;
        }
    }
    return Walk::Finished;
}

/// The stack size at which the search hands its pending pairs to the
/// parallel walks. Fixed, not the worker count; the result does not depend
/// on it either way (SearchStack).
constexpr std::size_t SearchFrontier = 16;

/// One pending pair's subtree walked alone, with nothing found before it.
struct IsolatedWalk {
    Findings Found;
    std::size_t Visited = 0;
    /// The walk finished without failing or deferring a pair.
    bool Clean = false;
};

/// Whether a settled region shares area with the pair on both surfaces, as
/// Carved tests. Every pair of its subtree lies within it, so where none
/// does, Carved leaves the whole subtree untouched.
[[nodiscard]] bool MeetsRegion(const PatchPair& pair, const std::vector<NodeRegion>& regions)
{
    const auto meets = [](const Box2& box, const std::vector<Box2>& boxes) {
        return std::ranges::any_of(boxes,
                                   [&](const Box2& other) { return HasAreaOverlap(box, other); });
    };
    return std::ranges::any_of(regions, [&](const NodeRegion& r) {
        return meets(pair.A.Parameters, r.OnA) && meets(pair.B.Parameters, r.OnB);
    });
}

/// Each pending pair's subtree walked alone, on the pool.
[[nodiscard]] std::vector<IsolatedWalk> WalkedAlone(const std::vector<PatchPair>& pending,
                                                    const SearchSettings& s, WorkerPool* pool)
{
    std::vector<IsolatedWalk> walks(pending.size());
    struct Work {
        const std::vector<PatchPair>* Pending;
        const SearchSettings* Settings;
        IsolatedWalk* Walks;
    } work{&pending, &s, walks.data()};
    ParallelFor(pending.size(), 1, pool, &work,
                [](void* state, const std::size_t begin, const std::size_t end) {
                    const Work& w = *static_cast<const Work*>(state);
                    for (std::size_t i = begin; i < end; ++i) {
                        IsolatedWalk& walk = w.Walks[i];
                        std::vector<PatchPair> own{(*w.Pending)[i]};
                        const Result<Walk> r =
                            Walked(own, *w.Settings, walk.Found, walk.Visited, true, 0);
                        walk.Clean = r.has_value() && *r == Walk::Finished;
                    }
                });
    return walks;
}

/// A clean walk's arcs appended to what has been found, as the serial
/// search would find them, when no settled region meets its pair and the
/// budget allows its visits; false, and nothing changed, otherwise.
[[nodiscard]] bool Committed(IsolatedWalk& walk, const PatchPair& pair, Findings& found,
                             std::size_t& visited)
{
    const std::size_t budget = BudgetWith(found);
    if (!walk.Clean || visited > budget || walk.Visited > budget - visited ||
        MeetsRegion(pair, found.Regions)) {
        return false;
    }
    STEREON_ASSERT(walk.Found.Touches.empty() && walk.Found.Nodes.empty() &&
                   walk.Found.Regions.empty() && !walk.Found.Tangent &&
                   walk.Found.FailedTraces.empty());
    visited += walk.Visited;
    found.Lone.insert(found.Lone.end(), walk.Found.Lone.begin(), walk.Found.Lone.end());
    found.Arcs.insert(found.Arcs.end(), std::make_move_iterator(walk.Found.Arcs.begin()),
                      std::make_move_iterator(walk.Found.Arcs.end()));
    return true;
}

/// The search of `stack` into `found`, the same bytes as the serial search
/// for every scheduler and thread count (ADR-0007, G1). The serial search
/// pops the top of its stack and walks that pair's subtree to the end before
/// the pair below it; and a walk that only proves pairs apart or transverse
/// (no Settled::Deferred) reads nothing found but the settled regions
/// (Carved) and writes only arcs. So, with a pool, the search runs serially
/// until its stack reaches SearchFrontier pairs, walks each pending pair's
/// subtree alone in parallel, and then takes the subtrees in the serial
/// order, top first: a clean walk's arcs are appended as found, when no
/// settled region meets its pair and the budget allows its visits; any other
/// subtree is searched the same way again, from its pair, on what has been
/// found. Without a pool the search is serial throughout.
[[nodiscard]] Result<void> SearchStack(std::vector<PatchPair> stack, const SearchSettings& s,
                                       WorkerPool* const pool, Findings& found,
                                       std::size_t& visited)
{
    const std::size_t frontier = pool != nullptr ? SearchFrontier : 0;
    STEREON_TRY(const Walk start, Walked(stack, s, found, visited, false, frontier));
    if (start == Walk::Finished) {
        return {};
    }
    std::vector<IsolatedWalk> walks = WalkedAlone(stack, s, pool);
    for (std::size_t k = stack.size(); k-- > 0;) {
        if (!Committed(walks[k], stack[k], found, visited)) {
            STEREON_TRY_VOID(SearchStack({std::move(stack[k])}, s, pool, found, visited));
        }
    }
    return {};
}

/// The whole search (SearchStack).
[[nodiscard]] Result<Findings> SearchPairs(std::vector<PatchPair> stack, const SearchSettings& s,
                                           WorkerPool* const pool)
{
    STEREON_PROFILE_SCOPE("SSI generic: patch-pair search");
    Findings found;
    std::size_t visited = 0;
    STEREON_TRY_VOID(SearchStack(std::move(stack), s, pool, found, visited));
    return found;
}

} // namespace
} // namespace Stereon::Detail

#include "AnalyticChart.hpp"

namespace Stereon::Detail {
namespace {

// --- Marching ---------------------------------------------------------------

/// A point of a branch: its position and its parameters on each surface,
/// with how far it has advanced along the arc's direction.
struct Sample {
    Point3 Position;
    Point2 OnA;
    Point2 OnB;
    double Advance;
};

/// The surfaces moved about the origin (Moved), which the branches are
/// marched and certified on, and the shift that moves them back.
struct Marcher {
    const Surface& A;
    const Surface& B;
    Vec3 Shift;
    double Chord;
    /// The pair tolerance: how far from C a tangency's valley may lie.
    double Tolerance;
    /// B as the chart of an analytic surface (AnalyticChart.hpp): marched on
    /// the chart's nominal B-spline, B above, and certified against the
    /// analytic surface, moved as A is, its pcurve taken to its own
    /// parameters by the map.
    const ChartMap* MapB = nullptr;
    const Surface* AnalyticB = nullptr;
};

// --- Marching a tangency along a curve -----------------------------------------
//
// An arc of a tangency is marched on the valley's own system, as it was
// proved (TangentBranch.hpp): at each value b of S's parameter along it,
//     e1 . (S - C) = 0,  e2 . (S - C) = 0,  S_a . N_C = 0
// in (a, u_C, v_C), e1 and e2 the plane of the frame the arc's box was
// proved in. The point is S's: on S, and within the height |h| of C, which
// the proof bounds by the tolerance along the valley. A sample's Advance is
// b.

/// The arc's S and C, and their parameters in a sample.
struct TangentSides {
    const Surface& S;
    const Surface& C;
};

/// The marcher's surfaces as the chart's S and C.
[[nodiscard]] TangentSides SidesOf(const Marcher& m, const TangentChart& t)
{
    return t.SmallIsA ? TangentSides{m.A, m.B} : TangentSides{m.B, m.A};
}

/// A sample's parameters on S.
[[nodiscard]] Point2& OnS(Sample& s, const TangentChart& t)
{
    return t.SmallIsA ? s.OnA : s.OnB;
}

/// A sample's parameters on C, the foot of its point of S.
[[nodiscard]] Point2& OnC(Sample& s, const TangentChart& t)
{
    return t.SmallIsA ? s.OnB : s.OnA;
}

/// Newton's step of the valley's system at a sample, b held.
[[nodiscard]] std::optional<std::array<double, 3>>
TangentNewtonStep(const Marcher& m, const TangentChart& t, const Point2& s, const Point2& c)
{
    const TangentSides sides = SidesOf(m, t);
    const int du = t.AcrossU ? 1 : 0;
    const int dv = 1 - du;
    const Vec3 sa = Deriv(sides.S, s, du, dv);
    const Vec3 saa = Deriv(sides.S, s, 2 * du, 2 * dv);
    const Vec3 cu = Deriv(sides.C, c, 1, 0);
    const Vec3 cv = Deriv(sides.C, c, 0, 1);
    const Vec3 cuu = Deriv(sides.C, c, 2, 0);
    const Vec3 cuv = Deriv(sides.C, c, 1, 1);
    const Vec3 cvv = Deriv(sides.C, c, 0, 2);
    const Vec3 r = Eval(sides.S, s) - Eval(sides.C, c);
    const Vec3 n = Cross(cu, cv);
    const Vec3 nu = Cross(cuu, cv) + Cross(cu, cuv);
    const Vec3 nv = Cross(cuv, cv) + Cross(cu, cvv);
    const DoubleMatrix<3> j{{{Dot(t.E1, sa), -Dot(t.E1, cu), -Dot(t.E1, cv)},
                             {Dot(t.E2, sa), -Dot(t.E2, cu), -Dot(t.E2, cv)},
                             {Dot(saa, n), Dot(sa, nu), Dot(sa, nv)}}};
    const std::array<double, 3> f{Dot(t.E1, r), Dot(t.E2, r), Dot(sa, n)};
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

/// Whether a Newton step moved no parameter by more than 2^-36 of its box.
[[nodiscard]] bool StepConverged(const std::array<double, 3>& step,
                                 const std::array<double, 3>& widths)
{
    for (std::size_t r = 0; r < 3; ++r) {
        if (!(std::abs(step[r]) <= 0x1p-36 * widths[r])) {
            return false;
        }
    }
    return true;
}

/// The sample at its converged parameters: S's point, kept when it is
/// within a 2^-12th of the chord bound of C's in the frame's plane.
[[nodiscard]] std::optional<Sample> ConvergedTangent(const Marcher& m, const TangentChart& t,
                                                     Sample s)
{
    const TangentSides sides = SidesOf(m, t);
    const Point3 p = Eval(sides.S, OnS(s, t));
    const Vec3 r = p - Eval(sides.C, OnC(s, t));
    if (std::hypot(Dot(t.E1, r), Dot(t.E2, r)) > m.Chord * 0x1p-12) {
        return std::nullopt;
    }
    s.Position = p;
    return s;
}

/// The valley's point at the sample's b, by Newton's method from the sample,
/// kept within the arc's boxes: converged when a step moves no parameter by
/// more than 2^-36 of its box and S's point is within a 2^-12th of the chord
/// bound of C's in the frame's plane.
[[nodiscard]] std::optional<Sample> SolvedTangent(const Marcher& m, const Arc& arc, Sample s)
{
    const TangentChart& t = *arc.Tangent;
    const Box2& boxS = t.SmallIsA ? arc.BoxA : arc.BoxB;
    const Box2& boxC = t.SmallIsA ? arc.BoxB : arc.BoxA;
    const Interval across = t.AcrossU ? boxS.X : boxS.Y;
    const std::array<double, 3> widths{Width(across), Width(boxC.X), Width(boxC.Y)};
    Point2& onS = OnS(s, t);
    Point2& onC = OnC(s, t);
    (t.AcrossU ? onS.Y : onS.X) = s.Advance;
    double& a = t.AcrossU ? onS.X : onS.Y;
    for (int k = 0; k < NewtonLimit; ++k) {
        const std::optional<std::array<double, 3>> step = TangentNewtonStep(m, t, onS, onC);
        if (!step) {
            return std::nullopt;
        }
        a = std::clamp(a + (*step)[0], across.GetLower(), across.GetUpper());
        onC = ClampedInto(Point2{onC.X + (*step)[1], onC.Y + (*step)[2]}, boxC);
        if (StepConverged(*step, widths)) {
            return ConvergedTangent(m, t, s);
        }
    }
    return std::nullopt;
}

/// Newton's system: S_A - S_B, and how far the point is from the plane
/// L . S_A = advance. The columns are A's and B's partials.
struct NewtonSystem {
    std::array<double, 4> F;
    DoubleMatrix<4> J;
};

[[nodiscard]] NewtonSystem SystemAt(const Marcher& m, const Arc& arc, const Sample& s)
{
    const Vec3 r = Eval(m.A, s.OnA) - Eval(m.B, s.OnB);
    const Vec3 au = Deriv(m.A, s.OnA, 1, 0);
    const Vec3 av = Deriv(m.A, s.OnA, 0, 1);
    const Vec3 bu = Deriv(m.B, s.OnB, 1, 0);
    const Vec3 bv = Deriv(m.B, s.OnB, 0, 1);
    const Vec3 l = arc.Direction;
    return {{r.X, r.Y, r.Z, Dot(l, ToVec(Eval(m.A, s.OnA))) - s.Advance},
            {{{au.X, av.X, -bu.X, -bv.X},
              {au.Y, av.Y, -bu.Y, -bv.Y},
              {au.Z, av.Z, -bu.Z, -bv.Z},
              {Dot(l, au), Dot(l, av), 0.0, 0.0}}}};
}

[[nodiscard]] double NormOf(const std::array<double, 4>& f)
{
    return std::sqrt(f[0] * f[0] + f[1] * f[1] + f[2] * f[2] + f[3] * f[3]);
}

/// The point of the arc at the sample's advance, by Newton's method from
/// the sample, kept within the arc's patches.
[[nodiscard]] std::optional<Sample> Solved(const Marcher& m, const Arc& arc, Sample s)
{
    if (arc.Tangent) {
        return SolvedTangent(m, arc, s);
    }
    const double converged = m.Chord * 0x1p-12;
    for (int k = 0; k < NewtonLimit; ++k) {
        const NewtonSystem system = SystemAt(m, arc, s);
        if (NormOf(system.F) <= converged) {
            s.Position = Midpoint(Eval(m.A, s.OnA), Eval(m.B, s.OnB));
            return s;
        }
        const std::optional<DoubleMatrix<4>> inverse = Inverted<4>(system.J);
        if (!inverse) {
            return std::nullopt;
        }
        std::array<double, 4> step{};
        for (std::size_t r = 0; r < 4; ++r) {
            for (std::size_t c = 0; c < 4; ++c) {
                step[r] -= (*inverse)[r][c] * system.F[c];
            }
        }
        s.OnA = ClampedInto(Point2{s.OnA.X + step[0], s.OnA.Y + step[1]}, arc.BoxA);
        s.OnB = ClampedInto(Point2{s.OnB.X + step[2], s.OnB.Y + step[3]}, arc.BoxB);
    }
    return std::nullopt;
}

/// Whether the chord between two samples stays within ChordSlack times the
/// marcher's bound of both surfaces and of the arc, at its middle. Along a tangency, of S
/// and of the arc only: C may lie as far as the tolerance from the valley,
/// which the certificate bounds.
[[nodiscard]] bool ChordHolds(const Marcher& m, const Arc& arc, const Sample& a, const Sample& b,
                              const Sample& mid)
{
    const Point3 chord = Midpoint(a.Position, b.Position);
    const Point2 onA{0.5 * (a.OnA.X + b.OnA.X), 0.5 * (a.OnA.Y + b.OnA.Y)};
    const Point2 onB{0.5 * (a.OnB.X + b.OnB.X), 0.5 * (a.OnB.Y + b.OnB.Y)};
    const bool onS = arc.Tangent && arc.Tangent->SmallIsA;
    const bool checkA = !arc.Tangent || onS;
    const bool checkB = !arc.Tangent || !onS;
    const double bound = ChordSlack * m.Chord;
    return Distance(chord, mid.Position) <= bound &&
           (!checkA || Distance(chord, Eval(m.A, onA)) <= bound) &&
           (!checkB || Distance(chord, Eval(m.B, onB)) <= bound);
}

/// The samples strictly between a and b, in order: the chord is halved in
/// advance until it holds, the adaptive step of ADR-0010's marching.
[[nodiscard]] Result<void> Refine(const Marcher& m, const Arc& arc, const Sample& a,
                                  const Sample& b, const int depth, std::vector<Sample>& out)
{
    const Sample guess{Midpoint(a.Position, b.Position),
                       Point2{0.5 * (a.OnA.X + b.OnA.X), 0.5 * (a.OnA.Y + b.OnA.Y)},
                       Point2{0.5 * (a.OnB.X + b.OnB.X), 0.5 * (a.OnB.Y + b.OnB.Y)},
                       0.5 * (a.Advance + b.Advance)};
    const std::optional<Sample> mid = Solved(m, arc, guess);
    if (!mid || depth >= RefineDepth) {
        return Fail(ErrorCode::IntersectionFailed,
                    "BSpline x BSpline: marching lost a branch inside patches " +
                        Describe(arc.BoxA) + " against " + Describe(arc.BoxB));
    }
    if (ChordHolds(m, arc, a, b, *mid)) {
        return {};
    }
    STEREON_TRY_VOID(Refine(m, arc, a, *mid, depth + 1, out));
    out.push_back(*mid);
    return Refine(m, arc, *mid, b, depth + 1, out);
}

/// A seed as a sample of the arc: its advance along the arc's direction, or
/// along a tangency its parameter on S along the valley.
[[nodiscard]] Sample SampleOf(const Seed& seed, const Arc& arc)
{
    if (arc.Tangent) {
        const Point2& onS = arc.Tangent->SmallIsA ? seed.OnA : seed.OnB;
        return {seed.Position, seed.OnA, seed.OnB, arc.Tangent->AcrossU ? onS.Y : onS.X};
    }
    return {seed.Position, seed.OnA, seed.OnB, Dot(arc.Direction, ToVec(seed.Position))};
}

/// The arc's samples, its seeds at the ends, in the arc's own order.
[[nodiscard]] Result<std::vector<Sample>> Marched(const Marcher& m, const Arc& arc)
{
    STEREON_PROFILE_SCOPE("SSI generic: march arc");
    const Sample first = SampleOf(arc.From, arc);
    const Sample last = SampleOf(arc.To, arc);
    std::vector<Sample> samples{first};
    STEREON_TRY_VOID(Refine(m, arc, first, last, 0, samples));
    samples.push_back(last);
    return samples;
}

// --- Branches from arcs -----------------------------------------------------

/// An arc's ends as nodes of the graph of arcs: arcs of neighbouring pairs
/// share a node where they share a seed.
struct ArcGraph {
    std::vector<Point3> Nodes;
    std::vector<std::array<std::size_t, 2>> Ends;
    std::vector<std::vector<std::size_t>> AtNode;
    /// Whether a node of the graph is a proved branch point: chains end there.
    std::vector<bool> Branching;
};

[[nodiscard]] std::size_t NodeOf(ArcGraph& g, const Point3& p, const double join)
{
    for (std::size_t n = 0; n < g.Nodes.size(); ++n) {
        if (Distance(g.Nodes[n], p) <= join) {
            return n;
        }
    }
    g.Nodes.push_back(p);
    g.AtNode.emplace_back();
    return g.Nodes.size() - 1;
}

[[nodiscard]] ArcGraph GraphOf(const Findings& found, const double join)
{
    ArcGraph g;
    const std::vector<Arc>& arcs = found.Arcs;
    for (std::size_t a = 0; a < arcs.size(); ++a) {
        const std::size_t from = NodeOf(g, arcs[a].From.Position, join);
        const std::size_t to = NodeOf(g, arcs[a].To.Position, join);
        g.Ends.push_back({from, to});
        g.AtNode[from].push_back(a);
        g.AtNode[to].push_back(a);
    }
    g.Branching.assign(g.Nodes.size(), false);
    for (std::size_t n = 0; n < g.Nodes.size(); ++n) {
        g.Branching[n] = std::ranges::any_of(
            found.Nodes, [&](const Point3& p) { return Distance(p, g.Nodes[n]) <= join; });
    }
    return g;
}

/// An arc used by a chain, and whether it is walked from its To end.
struct ChainStep {
    std::size_t Arc;
    bool Reversed;
};

using Chain = std::vector<ChainStep>;

/// The chain from a node along an unused arc, until it stops, closes or
/// reaches a branch point.
[[nodiscard]] Chain WalkFrom(const ArcGraph& g, std::size_t node, std::vector<bool>& used)
{
    Chain chain;
    for (;;) {
        const auto next =
            std::ranges::find_if(g.AtNode[node], [&](const std::size_t a) { return !used[a]; });
        if (next == g.AtNode[node].end()) {
            return chain;
        }
        used[*next] = true;
        const bool reversed = g.Ends[*next][0] != node;
        chain.push_back({*next, reversed});
        node = g.Ends[*next][reversed ? 0 : 1];
        if (g.Branching[node]) {
            return chain;
        }
    }
}

/// Every chain: those with free ends first, then those leaving branch
/// points, then the closed loops.
[[nodiscard]] std::vector<Chain> ChainsOf(const ArcGraph& g)
{
    std::vector<bool> used(g.Ends.size(), false);
    std::vector<Chain> chains;
    for (std::size_t n = 0; n < g.Nodes.size(); ++n) {
        if (!g.Branching[n] && g.AtNode[n].size() == 1 && !used[g.AtNode[n].front()]) {
            chains.push_back(WalkFrom(g, n, used));
        }
    }
    for (std::size_t n = 0; n < g.Nodes.size(); ++n) {
        while (g.Branching[n]) {
            Chain chain = WalkFrom(g, n, used);
            if (chain.empty()) {
                break;
            }
            chains.push_back(std::move(chain));
        }
    }
    for (std::size_t n = 0; n < g.Nodes.size(); ++n) {
        Chain chain = WalkFrom(g, n, used);
        if (!chain.empty()) {
            chains.push_back(std::move(chain));
        }
    }
    return chains;
}

[[nodiscard]] bool OnBoundary(const Seed& s, const Box2& a, const Box2& b)
{
    return OnSide(s.OnA.X, a.X) || OnSide(s.OnA.Y, a.Y) || OnSide(s.OnB.X, b.X) ||
           OnSide(s.OnB.Y, b.Y);
}

/// A node must join exactly two arcs, unless it is an end of the branch on
/// a boundary of the domains, or a proved branch point joining its four, or
/// fewer on a cut of the domains (NodeOnCut.hpp); anything else means the
/// arcs do not fit.
[[nodiscard]] Result<void> CheckGraph(const ArcGraph& g, const std::vector<Arc>& arcs,
                                      const Box2& domainA, const Box2& domainB)
{
    for (std::size_t n = 0; n < g.Nodes.size(); ++n) {
        const std::size_t degree = g.AtNode[n].size();
        const Arc& arc = arcs[g.AtNode[n].front()];
        const Seed& seed = g.Ends[g.AtNode[n].front()][0] == n ? arc.From : arc.To;
        const bool onBoundary = OnBoundary(seed, domainA, domainB);
        const bool fits = g.Branching[n] ? degree == 4 || (degree >= 1 && degree < 4 && onBoundary)
                                         : degree <= 2 && (degree == 2 || onBoundary);
        if (!fits) {
            return Fail(ErrorCode::IntersectionFailed,
                        "BSpline x BSpline: arcs do not join into branches at (" +
                            Number(seed.Position.X) + ", " + Number(seed.Position.Y) + ", " +
                            Number(seed.Position.Z) + ")");
        }
    }
    return {};
}

/// A spatial join can cross between opposite ends of a closed chart.
[[nodiscard]] bool CrossesSeam(const double a, const double b, const Interval& axis)
{
    const double slack = SideSlack(axis);
    const auto [lo, hi] = std::minmax(a, b);
    return hi - lo > slack && lo <= axis.GetLower() + slack && hi >= axis.GetUpper() - slack;
}

[[nodiscard]] bool CrossesSeam(const Point2& a, const Point2& b, const Box2& domain)
{
    return CrossesSeam(a.X, b.X, domain.X) || CrossesSeam(a.Y, b.Y, domain.Y);
}

/// The chain's samples in order, each arc's shared end used once.
[[nodiscard]] Result<std::vector<Sample>>
ChainSamples(const Marcher& m, const std::vector<Arc>& arcs, const Chain& chain)
{
    std::vector<Sample> samples;
    for (const ChainStep& step : chain) {
        STEREON_TRY(std::vector<Sample> part, Marched(m, arcs[step.Arc]));
        if (step.Reversed) {
            std::ranges::reverse(part);
        }
        samples.insert(samples.end(), part.begin() + (samples.empty() ? 0 : 1), part.end());
    }
    return samples;
}

/// The samples without repeats: knots must strictly increase.
[[nodiscard]] std::vector<Sample> Distinct(std::vector<Sample> samples)
{
    const auto [first, last] = std::ranges::unique(samples, [](const Sample& a, const Sample& b) {
        return !(Distance(a.Position, b.Position) > 0.0);
    });
    samples.erase(first, last);
    return samples;
}

// --- Fitted branches --------------------------------------------------------
//
// A marched branch is published as a cubic B-spline in space and on both
// surfaces, interpolating every sample at one chord-length parameter on one
// knot vector (ADR-0009 section 2): C^2, and C^2 across its closure when it
// closes. The fit is a construction, not a proof: AddBranch certifies it as
// it certified the polyline (ADR-0009 section 4), and tightens the samples
// when it fails.

/// A branch's samples as three point sequences, the parameters lifted into
/// z = 0 for the fitting helpers, which solve in space.
struct Columns {
    std::vector<Point3> Space;
    std::vector<Point3> OnA;
    std::vector<Point3> OnB;
};

/// The first `count` samples as columns.
[[nodiscard]] Columns ColumnsOf(const std::vector<Sample>& samples, const std::size_t count)
{
    Columns c;
    for (std::size_t k = 0; k < count; ++k) {
        c.Space.push_back(samples[k].Position);
        c.OnA.push_back(Point3{samples[k].OnA.X, samples[k].OnA.Y, 0.0});
        c.OnB.push_back(Point3{samples[k].OnB.X, samples[k].OnB.Y, 0.0});
    }
    return c;
}

/// The fitted poles, on knots over [0, 1].
struct FittedPoles {
    int Degree;
    std::vector<double> Knots;
    std::vector<Point3> Space;
    std::vector<Point3> OnA;
    std::vector<Point3> OnB;
};

/// An open branch: the clamped interpolant on averaged knots (The NURBS
/// Book, A9.1), cubic, or of the degree fewer than four samples allow. Its
/// ends are the end samples exactly, which nodes and boundaries share.
[[nodiscard]] Result<FittedPoles> OpenFit(const Columns& c)
{
    const int degree = static_cast<int>(std::min<std::size_t>(3, c.Space.size() - 1));
    const std::vector<double> t = ParametersOf(c.Space, Parametrization::ChordLength);
    if (t.empty()) {
        return Fail(ErrorCode::IntersectionFailed,
                    "BSpline x BSpline: two samples of a branch coincide");
    }
    std::vector<double> knots = AveragedKnots(t, degree);
    FittedPoles f{degree, knots, InterpolatingPoles(c.Space, t, knots, degree),
                  InterpolatingPoles(c.OnA, t, knots, degree),
                  InterpolatingPoles(c.OnB, t, knots, degree)};
    for (auto [poles, points] :
         {std::pair{&f.Space, &c.Space}, std::pair{&f.OnA, &c.OnA}, std::pair{&f.OnB, &c.OnB}}) {
        poles->front() = points->front();
        poles->back() = points->back();
    }
    return f;
}

/// A closed branch, its samples given once: the periodic interpolant
/// (InterpolatePeriodic), cubic and C^2 across the closure, the pcurves on
/// its parameters and knots.
[[nodiscard]] Result<FittedPoles> ClosedFit(const Columns& c)
{
    STEREON_TRY(CurveFit fit, InterpolatePeriodic(c.Space, 3, Parametrization::ChordLength));
    STEREON_TRY(const std::vector<Point3> onA,
                PeriodicPolesThrough(c.OnA, fit.Parameters, fit.Curve.Knots, 3));
    STEREON_TRY(const std::vector<Point3> onB,
                PeriodicPolesThrough(c.OnB, fit.Parameters, fit.Curve.Knots, 3));
    return FittedPoles{3, std::move(fit.Curve.Knots), std::move(fit.Curve.Poles),
                       WrappedPoles(onA, 3), WrappedPoles(onB, 3)};
}

/// Whether two parameters of a surface are one, up to the joining of seeds:
/// a 2^-20th of the domain's widths, far below a period.
[[nodiscard]] bool SameParameter(const Point2& a, const Point2& b, const Box2& domain)
{
    return std::abs(a.X - b.X) <= 0x1p-20 * Width(domain.X) &&
           std::abs(a.Y - b.Y) <= 0x1p-20 * Width(domain.Y);
}

/// Whether the chain returns to its first sample, on both surfaces too: a
/// loop that no seam cut. Its ends are seeds joined within `join`, the
/// graph's rule, not always one seed.
[[nodiscard]] bool ClosedSamples(const std::vector<Sample>& s, const Box2& domainA,
                                 const Box2& domainB, const double join)
{
    return s.size() > 4 && Distance(s.front().Position, s.back().Position) <= join &&
           SameParameter(s.front().OnA, s.back().OnA, domainA) &&
           SameParameter(s.front().OnB, s.back().OnB, domainB);
}

/// The sum of the chords between the points, the closing one too when the
/// branch closes: the fitted parameter's length, as the polyline's was.
[[nodiscard]] double SampledLength(const std::vector<Point3>& points, const bool closed)
{
    double length = closed ? Distance(points.back(), points.front()) : 0.0;
    for (std::size_t k = 1; k < points.size(); ++k) {
        length += Distance(points[k - 1], points[k]);
    }
    return length;
}

/// Fitted parameter poles back in the plane, each clamped into the domain:
/// a B-spline lies in the convex hull of its poles, so the pcurve stays
/// where Eval accepts it. The interpolant overshoots only where the branch
/// runs along a boundary; the certificate bounds what clamping changes.
[[nodiscard]] std::vector<Point2> InDomain(const std::vector<Point3>& poles, const Box2& domain)
{
    std::vector<Point2> flat;
    flat.reserve(poles.size());
    for (const Point3& p : poles) {
        flat.push_back(ClampedInto(Point2{p.X, p.Y}, domain));
    }
    return flat;
}

/// The branch through the samples as fitted cubics on [0, chord length].
[[nodiscard]] Result<IntersectionBranch> FittedBranchOf(const std::vector<Sample>& samples,
                                                        const Box2& domainA, const Box2& domainB,
                                                        const double join)
{
    STEREON_PROFILE_SCOPE("SSI generic: fit branch");
    if (samples.size() < 2) {
        return Fail(ErrorCode::IntersectionFailed,
                    "BSpline x BSpline: a branch has fewer than two distinct samples");
    }
    const bool closed = ClosedSamples(samples, domainA, domainB, join);
    const Columns c = ColumnsOf(samples, closed ? samples.size() - 1 : samples.size());
    STEREON_TRY(FittedPoles f, closed ? ClosedFit(c) : OpenFit(c));
    const double length = SampledLength(c.Space, closed);
    for (double& knot : f.Knots) {
        knot *= length;
    }
    STEREON_TRY(BSplineCurve curve, MakeBSplineCurve(f.Degree, f.Knots, std::move(f.Space)));
    STEREON_TRY(BSplineCurve2d curveA,
                MakeBSplineCurve(f.Degree, f.Knots, InDomain(f.OnA, domainA)));
    STEREON_TRY(BSplineCurve2d curveB,
                MakeBSplineCurve(f.Degree, f.Knots, InDomain(f.OnB, domainB)));
    if (f.Degree < 3) {
        // A single span through two or three samples, raised to a cubic:
        // the same curve, so that every branch has the one form.
        STEREON_TRY(curve, ElevatedDegree(curve, 3));
        STEREON_TRY(curveA, ElevatedDegree(curveA, 3));
        STEREON_TRY(curveB, ElevatedDegree(curveB, 3));
    }
    const Interval range = Domain(curve);
    return Crossing(Curve(std::move(curve)), Curve2d(std::move(curveA)), Curve2d(std::move(curveB)),
                    range);
}

/// |fl(a + b) - (a + b)|, exactly: TwoSum's error term (Knuth).
[[nodiscard]] double SumRounding(const double a, const double b)
{
    const double s = a + b;
    const double bb = s - a;
    return std::abs((a - (s - bb)) + (b - bb));
}

/// How far moving the poles by the shift, each sum rounded, can move the
/// curve from the exact translate: a B-spline is a convex combination of
/// its poles, so no farther than the farthest pole moves. Twice the largest
/// coordinate's rounding bounds the length of three such roundings.
[[nodiscard]] double MoveRounding(const std::vector<Point3>& poles, const Vec3& shift)
{
    double largest = 0.0;
    for (const Point3& p : poles) {
        largest = std::max({largest, SumRounding(p.X, shift.X), SumRounding(p.Y, shift.Y),
                            SumRounding(p.Z, shift.Z)});
    }
    return 2.0 * largest;
}

/// The context to certify the local branch in: the resolution less the
/// rounding of moving it back, so that the moved branch is within the
/// resolution of the input surfaces.
[[nodiscard]] Result<Context> LocalContext(const Context& ctx, const double rounding)
{
    if (rounding == 0.0) {
        return ctx;
    }
    // Below r - rounding: the difference rounded, one step down.
    const double target = std::nextafter(ctx.GetResolution() - rounding, 0.0);
    if (!(target > 0.0)) {
        return Fail(ErrorCode::CertificationFailed,
                    "BSpline x BSpline: moving a branch back from about the origin rounds by " +
                        Number(rounding) + " mm, not within the resolution");
    }
    return ctx.WithResolution(target);
}

/// The declared bound to certify the local branch within: the declaration
/// less the rounding of moving it back, as LocalContext does the resolution.
[[nodiscard]] Result<double> LocalDeclared(const double declared, const double rounding)
{
    if (declared == 0.0 || rounding == 0.0) {
        return declared;
    }
    const double target = std::nextafter(declared - rounding, 0.0);
    if (!(target > 0.0)) {
        return Fail(ErrorCode::CertificationFailed,
                    "BSpline x BSpline: moving a tangency back from about the origin rounds by " +
                        Number(rounding) + " mm, not within the tolerance");
    }
    return target;
}

/// The local branch, certified on the local surfaces, moved back to the
/// input's place. The local surfaces are the input's translated exactly
/// (Moved), so the exact translate of the local curve deviates from the
/// input surfaces as the local curve does from the local ones; the moved
/// curve lies within `rounding` of that translate.
[[nodiscard]] Result<void> MoveBack(IntersectionBranch& branch, const BSplineCurve& local,
                                    const Vec3& shift, const double rounding, const double target)
{
    if (shift == Vec3{}) {
        return {};
    }
    std::vector<Point3> poles;
    poles.reserve(local.Poles.size());
    for (const Point3& p : local.Poles) {
        poles.push_back(p + shift);
    }
    STEREON_TRY(BSplineCurve moved, MakeBSplineCurve(local.Degree, local.Knots, std::move(poles)));
    branch.Curve3d = Curve(std::move(moved));
    // The local bound is at most the target less the rounding, so both are
    // upper bounds on the moved curve's deviation.
    branch.Bound = std::min(
        target, std::nextafter(branch.Bound + rounding, std::numeric_limits<double>::infinity()));
    return {};
}

/// The branch's curve, the B-spline BranchOf fits. Checked, not assumed:
/// an unchecked Target is a null dereference the optimised builds reject.
[[nodiscard]] Result<BSplineCurve> LocalCurveOf(const IntersectionBranch& branch)
{
    const BSplineCurve* curve = branch.Curve3d.Target<BSplineCurve>();
    if (curve == nullptr) {
        return Fail(ErrorCode::IntersectionFailed,
                    "BSpline x BSpline: a marched branch is not a B-spline curve");
    }
    return *curve;
}

/// The branch's pcurve on B taken from an analytic surface's chart to its
/// own parameters, vertex by vertex: the polyline between them is the
/// certificate's to check against the surface (AnalyticChart.hpp).
[[nodiscard]] Result<void> OntoAnalytic(IntersectionBranch& branch, const ChartMap& map)
{
    const BSplineCurve2d* onB = branch.OnB.Target<BSplineCurve2d>();
    if (onB == nullptr) {
        return Fail(ErrorCode::IntersectionFailed,
                    "BSpline x analytic: a marched pcurve is not a B-spline curve");
    }
    std::vector<double> us;
    std::vector<double> vs;
    for (const Point2& p : onB->Poles) {
        us.push_back(p.X);
        vs.push_back(p.Y);
    }
    const std::optional<std::vector<double>> u = SurfaceValues(map.U, us);
    const std::optional<std::vector<double>> v = SurfaceValues(map.V, vs);
    if (!u || !v) {
        return Fail(ErrorCode::IntersectionFailed,
                    "BSpline x analytic: a branch crosses the analytic surface's seam inside "
                    "the chart it was found in");
    }
    std::vector<Point2> poles;
    poles.reserve(onB->Poles.size());
    for (std::size_t i = 0; i < u->size(); ++i) {
        poles.push_back({(*u)[i], (*v)[i]});
    }
    STEREON_TRY(BSplineCurve2d mapped, MakeBSplineCurve(onB->Degree, onB->Knots, std::move(poles)));
    branch.OnB = Curve2d(std::move(mapped));
    return {};
}

/// The surfaces a marched branch is certified on: those it was marched
/// on, or, B an analytic surface's chart, A and the analytic surface.
[[nodiscard]] Marcher Certifying(const Marcher& m)
{
    if (m.AnalyticB == nullptr) {
        return m;
    }
    return {m.A, *m.AnalyticB, m.Shift, m.Chord, m.Tolerance};
}

/// The branch's pcurve on B taken to the analytic surface's parameters
/// when B is its chart; nothing to do otherwise.
[[nodiscard]] Result<void> OntoCertifying(IntersectionBranch& branch, const Marcher& marching)
{
    return marching.MapB == nullptr ? Result<void>{} : OntoAnalytic(branch, *marching.MapB);
}

/// Whether the chain follows a tangency along a curve; nothing when it
/// mixes such arcs with transverse ones, which no proof joins.
[[nodiscard]] Result<bool> TangentChain(const std::vector<Arc>& arcs, const Chain& chain)
{
    const auto tangent = [&](const ChainStep& step) { return arcs[step.Arc].Tangent.has_value(); };
    const bool all = std::ranges::all_of(chain, tangent);
    if (!all && std::ranges::any_of(chain, tangent)) {
        return Fail(ErrorCode::IntersectionFailed,
                    "BSpline x BSpline: a tangency along a curve meets a transverse branch");
    }
    return all;
}

/// How far apart two seeds the graph of arcs joins may be (NurbsHull's
/// SearchSettings).
[[nodiscard]] double JoinOf(const Context& ctx)
{
    return 0x1p-7 * ctx.GetResolution();
}

/// The chain's branch, its chords tightened until it certifies. It is
/// marched and certified on the surfaces moved about the origin: far from
/// it, the enclosures of the input's homogeneous coordinates widen with
/// their magnitude, enough to miss the resolution at any span width. A
/// tangency along a curve is declared within the pair tolerance (ADR-0029
/// section 6, ADR-0050): its curve lies on S and up to the tolerance from C,
/// and is certified within the larger of the tolerance and the resolution.
[[nodiscard]] Result<void> AddBranch(SurfaceSurfaceIntersection& result, Marcher marching,
                                     const std::vector<Arc>& arcs, const Chain& chain,
                                     const Box2& domainA, const Box2& domainB, const Context& ctx)
{
    STEREON_PROFILE_SCOPE("SSI generic: march fit certify chain");
    const Marcher m = Certifying(marching);
    STEREON_TRY(const bool tangent, TangentChain(arcs, chain));
    const double declared = tangent ? m.Tolerance : 0.0;
    const double target = std::max(ctx.GetResolution(), declared);
    for (int attempt = 0;; ++attempt) {
        STEREON_TRY(std::vector<Sample> samples, ChainSamples(marching, arcs, chain));
        STEREON_TRY(IntersectionBranch branch,
                    FittedBranchOf(Distinct(std::move(samples)), domainA, domainB, JoinOf(ctx)));
        if (tangent) {
            branch.Contact = ContactType::Tangential;
            branch.Transition = SideTransition::Unresolved;
        }
        STEREON_TRY(const BSplineCurve local, LocalCurveOf(branch));
        const double rounding = MoveRounding(local.Poles, m.Shift);
        STEREON_TRY(const Context localCtx, LocalContext(ctx, rounding));
        STEREON_TRY(const double localDeclared, LocalDeclared(declared, rounding));
        STEREON_TRY_VOID(OntoCertifying(branch, marching));
        const Result<void> certified = Certify(branch, m.A, m.B, localCtx, localDeclared);
        if (certified) {
            STEREON_TRY_VOID(MoveBack(branch, local, m.Shift, rounding, target));
            if (tangent && branch.Bound > ctx.GetResolution()) {
                branch.BoundCause = ToleranceCause::TolerantCoincidence;
            }
            result.Branches.push_back(std::move(branch));
            return {};
        }
        if (certified.error().GetCode() != ErrorCode::CertificationFailed ||
            attempt >= CertifyRetries) {
            return certified;
        }
        marching.Chord *= 0.25;
    }
}

/// Keep each pcurve continuous in its chart. The spatial graph still
/// validates the whole chain, including the joins between the pieces.
[[nodiscard]] Result<void> AddChain(SurfaceSurfaceIntersection& result, const Marcher& marcher,
                                    const std::vector<Arc>& arcs, const Chain& chain,
                                    const Box2& domainA, const Box2& domainB, const Context& ctx)
{
    Chain piece;
    const Seed* previous = nullptr;
    for (const ChainStep& step : chain) {
        const Arc& arc = arcs[step.Arc];
        const Seed& start = step.Reversed ? arc.To : arc.From;
        if (previous && (CrossesSeam(previous->OnA, start.OnA, domainA) ||
                         CrossesSeam(previous->OnB, start.OnB, domainB))) {
            STEREON_TRY_VOID(AddBranch(result, marcher, arcs, piece, domainA, domainB, ctx));
            piece.clear();
        }
        piece.push_back(step);
        previous = step.Reversed ? &arc.From : &arc.To;
    }
    return AddBranch(result, marcher, arcs, piece, domainA, domainB, ctx);
}

/// The domains actually searched: the request met with the surface's own.
[[nodiscard]] Box2 SearchedDomain(const BSplineSurface& s, const Box2& requested)
{
    const Box2 domain = Domain(s);
    return {Intersection(domain.X, requested.X), Intersection(domain.Y, requested.Y)};
}

#include "RuledSeam.hpp"

// --- Isolated contacts at a collapsed boundary -----------------------------
//
// A support functional avoids inverting a singular surface chart. For any
// common point, n . (S - pole) <= max_C n . (C - pole). In homogeneous
// coordinates this is a scalar Bernstein inequality. A second numerator,
// with coefficients w_i |P_i - pole|, bounds the spatial reach by the
// triangle inequality. Both are refined together, with positive weights.
// Every cell must either exclude the support half-space or bound its
// entire image within the model resolution. No unresolved cells are lost.

constexpr std::size_t PoleCellBudget = 4096;
constexpr int PoleDepthLimit = 48;

struct PoleCell {
    Net Coefficients;
    int Depth;
};

/// Bounds for one cell: whether every signed coefficient is positive,
/// and the largest Cartesian distance allowed by its reach coefficients.
struct PoleBounds {
    bool Separated;
    double Radius;
};

/// Positive weights are essential for both convex-hull bounds.
[[nodiscard]] std::optional<PoleBounds> BoundsOfPoleCell(const Net& net)
{
    PoleBounds bounds{true, 0.0};
    for (const HPoint& h : net.Poles) {
        if (!(h.W.GetLower() > 0.0) || !h.Z.IsBounded() || !h.X.IsBounded()) {
            return std::nullopt;
        }
        bounds.Separated = bounds.Separated && h.Z.GetLower() > 0.0;
        bounds.Radius = std::max(bounds.Radius, (h.X / h.W).GetUpper());
    }
    return bounds;
}

/// Subdivide the two scalar Bernstein fields until each cell is separated
/// or enclosed within the resolution of the pole; fail on budget exhaustion.
[[nodiscard]] std::optional<double> PoleReach(Net net, const bool radialU, const double resolution)
{
    std::vector<PoleCell> pending;
    pending.push_back({std::move(net), 0});
    std::size_t visited = 0;
    double reach = 0.0;
    while (!pending.empty()) {
        PoleCell cell = std::move(pending.back());
        pending.pop_back();
        if (++visited > PoleCellBudget) {
            return std::nullopt;
        }
        const auto bounds = BoundsOfPoleCell(cell.Coefficients);
        if (!bounds) {
            return std::nullopt;
        }
        if (bounds->Separated) {
            continue;
        }
        if (bounds->Radius <= resolution) {
            reach = std::max(reach, bounds->Radius);
            continue;
        }
        if (cell.Depth >= PoleDepthLimit) {
            return std::nullopt;
        }
        std::vector<std::vector<HPoint>> lower(LineCount(cell.Coefficients, radialU));
        std::vector<std::vector<HPoint>> upper(lower.size());
        for (std::size_t line = 0; line < lower.size(); ++line) {
            SplitLine(LineOf(cell.Coefficients, radialU, line), Interval{0.5}, lower[line],
                      upper[line]);
        }
        pending.push_back({WithLines(cell.Coefficients, radialU, lower), cell.Depth + 1});
        pending.push_back({WithLines(cell.Coefficients, radialU, upper), cell.Depth + 1});
    }
    return reach;
}

/// Store the reach numerator in X and the signed support numerator in Z:
/// scalar fields in the same rational basis, not coordinates of a surface.
[[nodiscard]] std::optional<Net> PoleCoefficients(const BSplineSurface& s,
                                                  const BSplineSurface& plane, const Point3& pole,
                                                  const Vec3& normal)
{
    const Bounds axis = Exactly(normal);
    const double support = PlaneSupport(plane, axis, pole);
    if (!std::isfinite(support)) {
        return std::nullopt;
    }
    Net net{PoleCountU(s), PoleCountV(s), {}};
    net.Poles.reserve(s.Poles.size());
    for (std::size_t i = 0; i < s.Poles.size(); ++i) {
        const Bounds delta = SeamOffset(s.Poles[i], pole);
        const double distance = DistanceBetween(delta).GetUpper();
        const Interval w{s.Weights[i]};
        if (!std::isfinite(distance)) {
            return std::nullopt;
        }
        net.Poles.push_back({w * Interval{0.0, distance}, Interval{0.0},
                             w * (DotOf(axis, delta) - Interval{support}), w});
    }
    return net;
}

/// Refine the complete tensor-product net to Bezier form, and prove the
/// reach bound on every patch, not just one incident to the pole.
[[nodiscard]] std::optional<double> PoleSupportReach(const BSplineSurface& s,
                                                     const BSplineSurface& plane,
                                                     const Point3& pole, const Vec3& normal,
                                                     const bool radialU, const double resolution)
{
    auto net = PoleCoefficients(s, plane, pole, normal);
    if (!net) {
        return std::nullopt;
    }
    auto ku = s.KnotsU;
    auto kv = s.KnotsV;
    const auto p = static_cast<std::size_t>(s.DegreeU);
    const auto q = static_cast<std::size_t>(s.DegreeV);
    if (!RaiseKnots(*net, ku, p, true) || !RaiseKnots(*net, kv, q, false)) {
        return std::nullopt;
    }
    const Box2 domain = Domain(s);
    const auto us = SpansOf(ku, p, net->CountU, domain.X);
    const auto vs = SpansOf(kv, q, net->CountV, domain.Y);
    if (us.empty() || vs.empty()) {
        return std::nullopt;
    }
    double reach = 0.0;
    for (const std::size_t u : us) {
        for (const std::size_t v : vs) {
            const auto radius = PoleReach(SubNet(*net, p, q, u, v), radialU, resolution);
            if (!radius) {
                return std::nullopt;
            }
            reach = std::max(reach, *radius);
        }
    }
    return reach;
}

/// Certify the actual bilinear point, not the affine inverse used as a guess.
/// Work relative to the pole before multiplying, including at far placements.
[[nodiscard]] double PoleFootGap(const BSplineSurface& plane, const Point3& pole,
                                 const Point2& foot)
{
    const Interval u{foot.X};
    const Interval v{foot.Y};
    const Interval a = Interval{1.0} - u;
    const Interval b = Interval{1.0} - v;
    const std::array<Interval, 4> factors{a * b, a * v, u * b, u * v};
    Bounds delta{Interval{0.0}, Interval{0.0}, Interval{0.0}};
    for (std::size_t i = 0; i < factors.size(); ++i) {
        const Bounds d = SeamOffset(plane.Poles[i], pole);
        for (std::size_t j = 0; j < delta.size(); ++j) {
            delta[j] = delta[j] + factors[i] * d[j];
        }
    }
    return DistanceBetween(delta).GetUpper();
}

/// A clamped endpoint evaluates to the boundary row of the control net.
[[nodiscard]] bool PoleClamped(const std::vector<double>& knots, const int degree,
                               const std::size_t count)
{
    return knots.front() == knots[static_cast<std::size_t>(degree)] && knots[count] == knots.back();
}

/// Only full requested domains and a clamped rational chart are handled.
[[nodiscard]] bool PoleLayouts(const BSplineSurface& s, const Box2& requested,
                               const BSplineSurface& plane, const Box2& planeRequested)
{
    return !s.Weights.empty() && SearchedDomain(s, requested) == Domain(s) &&
           SeamPlaneLayout(plane, planeRequested) &&
           PoleClamped(s.KnotsU, s.DegreeU, PoleCountU(s)) &&
           PoleClamped(s.KnotsV, s.DegreeV, PoleCountV(s));
}

/// A regular bilinear cover supplies a normal and an affine inverse guess.
[[nodiscard]] std::optional<Vec3> PoleCoverNormal(const BSplineSurface& plane, const Context& ctx)
{
    const Vec3 n = Cross(plane.Poles[2] - plane.Poles[0], plane.Poles[1] - plane.Poles[0]);
    const double length = Length(n);
    if (!(length > 0.0) || !std::isfinite(length)) {
        return std::nullopt;
    }
    if (!RegularSeamPlane(plane, n / length, ctx.GetAngularResolution())) {
        return std::nullopt;
    }
    return n;
}

struct PoleEdge {
    Point3 Position;
    Point2 Parameter;
    bool RadialU;
};

/// One corner of the collapsed edge represents its single spatial image.
[[nodiscard]] Point2 PoleParameter(const Box2& domain, const bool radialU, const bool upper)
{
    return {radialU && upper ? domain.X.GetUpper() : domain.X.GetLower(),
            !radialU && upper ? domain.Y.GetUpper() : domain.Y.GetLower()};
}

/// All poles on a clamped edge must have exactly the same Cartesian image.
[[nodiscard]] std::optional<PoleEdge> CollapsedEdge(const BSplineSurface& s, const bool radialU,
                                                    const bool upper)
{
    const std::size_t nu = PoleCountU(s);
    const std::size_t nv = PoleCountV(s);
    const std::size_t count = radialU ? nu : nv;
    const std::size_t along = radialU ? nv : nu;
    const std::size_t edge = upper ? count - 1 : 0;
    const std::size_t first = radialU ? edge * nv : edge;
    const std::size_t stride = radialU ? 1 : nv;
    const Point3& pole = s.Poles[first];
    for (std::size_t i = 0; i < along; ++i) {
        if (s.Poles[first + i * stride] != pole) {
            return std::nullopt;
        }
    }
    return PoleEdge{pole, PoleParameter(Domain(s), radialU, upper), radialU};
}

/// A candidate point on the cover: strictly internal, and its actual
/// bilinear evaluation proved within the pair tolerance.
[[nodiscard]] std::optional<double> ProvedPoleGap(const BSplineSurface& plane, const Point3& pole,
                                                  const Point2& foot, const double tolerance)
{
    if (!(foot.X > 0.0 && foot.X < 1.0 && foot.Y > 0.0 && foot.Y < 1.0)) {
        return std::nullopt;
    }
    const double gap = PoleFootGap(plane, pole, foot);
    return gap <= tolerance ? std::optional<double>{gap} : std::nullopt;
}

/// Settle one candidate only if the whole atlas excludes other resolved
/// intersections and the representative gap is independently certified.
[[nodiscard]] std::optional<IntersectionPoint>
PoleContactAt(const BSplineSurface& s, const BSplineSurface& plane, const PoleEdge& edge,
              const Vec3& n, const double tolerance, const Context& ctx)
{
    const Point2 foot = SeamFoot(edge.Position, plane, n);
    const auto gap = ProvedPoleGap(plane, edge.Position, foot, tolerance);
    if (!gap) {
        return std::nullopt;
    }
    const Vec3 axis = n / Length(n);
    for (const Vec3 normal : {axis, -axis}) {
        const auto reach =
            PoleSupportReach(s, plane, edge.Position, normal, edge.RadialU, ctx.GetResolution());
        if (reach) {
            return IntersectionPoint{edge.Position, edge.Parameter, foot, std::max(*gap, *reach)};
        }
    }
    return std::nullopt;
}

/// Try every clamped edge and both support orientations. A singular chart
/// need not be inverted, and equivalent pole parameters yield one point.
[[nodiscard]] std::optional<IntersectionPoint>
CollapsedPoleContact(const BSplineSurface& s, const Box2& requested, const BSplineSurface& plane,
                     const Box2& planeRequested, const double tolerance, const Context& ctx)
{
    if (!(tolerance > 0.0) || !PoleLayouts(s, requested, plane, planeRequested)) {
        return std::nullopt;
    }
    const auto n = PoleCoverNormal(plane, ctx);
    if (!n) {
        return std::nullopt;
    }
    for (const bool radialU : {true, false}) {
        for (const bool upper : {true, false}) {
            if (const auto edge = CollapsedEdge(s, radialU, upper)) {
                if (auto point = PoleContactAt(s, plane, *edge, *n, tolerance, ctx)) {
                    return point;
                }
            }
        }
    }
    return std::nullopt;
}

#include "SeamTouch.hpp"

// Depends on the exact support and witness helpers above.
#include "DegenerateTouch.hpp"

// Shares the separable path and exact scalar arithmetic.
#include "ReducedTouch.hpp"

// Shares the reduced polynomial and witness helpers.
#include "QuarticTouch.hpp"

// Shares the higher-order polynomial reconstruction helpers.
#include "TripleNode.hpp"

// Shares exact reconstruction and affine-node proofs.
#include "CuspNode.hpp"

// Shares the exact reduced polynomial and affine-cover machinery.
#include "HigherOrderSSI.hpp"

/// Higher-order point certificates, tried in both operand orders.
[[nodiscard]] std::optional<IntersectionPoint>
HigherPointInEitherOrder(const BSplineSurface& a, const Box2& domainA, const BSplineSurface& b,
                         const Box2& domainB, const double tolerance, const Context& ctx)
{
    if (auto point = HigherIsolated(a, domainA, b, domainB, tolerance, ctx)) {
        return point;
    }
    if (auto point = HigherIsolated(b, domainB, a, domainA, tolerance, ctx)) {
        std::swap(point->OnA, point->OnB);
        return point;
    }
    if (auto point = HigherCurvedIsolated(a, domainA, b, domainB, tolerance, ctx)) {
        return point;
    }
    auto point = HigherCurvedIsolated(b, domainB, a, domainA, tolerance, ctx);
    if (point) {
        std::swap(point->OnA, point->OnB);
    }
    return point;
}

/// Try the point certificates in both operand orders.
[[nodiscard]] std::optional<IntersectionPoint>
SupportPointInEitherOrder(const BSplineSurface& a, const Box2& domainA, const BSplineSurface& b,
                          const Box2& domainB, const double tolerance, const Context& ctx)
{
    if (auto pole = CollapsedPoleContact(a, domainA, b, domainB, tolerance, ctx)) {
        return pole;
    }
    if (auto pole = CollapsedPoleContact(b, domainB, a, domainA, tolerance, ctx)) {
        std::swap(pole->OnA, pole->OnB);
        return pole;
    }
    if (auto touch = ClosedSeamTouch(a, domainA, b, domainB, tolerance, ctx)) {
        return touch;
    }
    auto touch = ClosedSeamTouch(b, domainB, a, domainA, tolerance, ctx);
    if (touch) {
        std::swap(touch->OnA, touch->OnB);
        return touch;
    }
    if (auto higherOrder = HigherOrderContact(a, domainA, b, domainB, tolerance, ctx)) {
        return higherOrder;
    }
    auto higherOrder = HigherOrderContact(b, domainB, a, domainA, tolerance, ctx);
    if (higherOrder) {
        std::swap(higherOrder->OnA, higherOrder->OnB);
    }
    return higherOrder ? higherOrder
                       : HigherPointInEitherOrder(a, domainA, b, domainB, tolerance, ctx);
}

/// A higher-order graph certificate with the spline first.
using HigherGraphCertificate = std::optional<SurfaceSurfaceIntersection> (*)(
    const BSplineSurface&, const Box2&, const BSplineSurface&, const Box2&, const Context&);

/// Higher-order graphs have their own complete factorization and
/// all-or-nothing native branch certification. Each certificate is tried
/// in both operand orders before the next, in this fixed order.
[[nodiscard]] std::optional<SurfaceSurfaceIntersection>
HigherGraphInEitherOrder(const BSplineSurface& a, const Box2& domainA, const BSplineSurface& b,
                         const Box2& domainB, const Context& ctx)
{
    static constexpr std::array<HigherGraphCertificate, 9> Certificates{
        &HigherGraph,        &HigherTripleGraph, &HigherRationalTriple,
        &HigherCurvedTriple, &HigherPlaneCusp,   &HigherCurvedCusp,
        &HigherConeGraph,    &HigherValleyGraph, &HigherMixedKnotGraph,
    };
    for (const HigherGraphCertificate certificate : Certificates) {
        if (auto graph = certificate(a, domainA, b, domainB, ctx)) {
            return graph;
        }
        if (auto graph = certificate(b, domainB, a, domainA, ctx)) {
            return Swapped(std::move(*graph));
        }
    }
    return std::nullopt;
}

/// The singular cases with a global certificate bypass generic tracing.
[[nodiscard]] std::optional<SurfaceSurfaceIntersection>
SpecialSSI(const Surface& a, const Box2& domainA, const Surface& b, const Box2& domainB,
           const BSplineSurface& sa, const BSplineSurface& sb, const double tolerance,
           const Context& ctx)
{
    auto seam = RuledSeam(sa, domainA, sb, domainB, tolerance, ctx.GetAngularResolution());
    if (!seam) {
        seam = RuledSeam(sb, domainB, sa, domainA, tolerance, ctx.GetAngularResolution());
        if (seam) {
            std::swap(seam->OnA, seam->OnB);
        }
    }
    if (seam) {
        SurfaceSurfaceIntersection result;
        if (Keep(result, std::move(*seam), a, b, ctx, tolerance)) {
            return result;
        }
    }
    if (const auto pole = SupportPointInEitherOrder(sa, domainA, sb, domainB, tolerance, ctx)) {
        SurfaceSurfaceIntersection result;
        result.Points.push_back(*pole);
        return result;
    }
    if (auto node = HigherOrderNodes(sa, domainA, sb, domainB, ctx)) {
        return node;
    }
    return HigherGraphInEitherOrder(sa, domainA, sb, domainB, ctx);
}

[[nodiscard]] Result<std::vector<PatchPair>> AllPairs(const std::vector<Patch>& a,
                                                      const std::vector<Patch>& b)
{
    std::vector<PatchPair> pairs;
    for (const Patch& pa : a) {
        for (const Patch& pb : b) {
            if (pairs.size() >= PairBudget) {
                return Fail(ErrorCode::IntersectionFailed, "Initial patch-pair budget exceeded");
            }
            pairs.push_back({pa, pb});
        }
    }
    return pairs;
}

/// One chain's branches, marched, fitted and certified on their own.
struct AssembledChain {
    std::vector<IntersectionBranch> Branches;
    Result<void> Outcome;
};

/// The lone seeds no arc and no touch accounts for, into the result as points
/// of contact: the surfaces meet there in a point, such as a corner of one on
/// the other, or in a piece of a branch too short to trace. Dropped, they
/// would leave an empty result claiming a separation (ADR-0029), as the
/// parametric-implicit trace's slivers would (SliverPoint). A seed within the
/// resolution of an arc's end or a touch is that one's. Any other lies on a
/// boundary of the domains, or the arcs do not fit.
[[nodiscard]] Result<void> AddLoneSeeds(SurfaceSurfaceIntersection& result, const Findings& found,
                                        const ArcGraph& graph, const Box2& domainA,
                                        const Box2& domainB, const double resolution)
{
    for (const LoneSeed& lone : found.Lone) {
        const Point3& at = lone.At.Position;
        const bool onArc = std::ranges::any_of(
            graph.Nodes, [&](const Point3& p) { return Distance(p, at) <= resolution; });
        const bool known = std::ranges::any_of(result.Points, [&](const IntersectionPoint& p) {
            return Distance(p.Position, at) <= resolution + p.Bound;
        });
        if (onArc || known) {
            continue;
        }
        if (!OnBoundary(lone.At, domainA, domainB) || !(lone.Reach <= resolution)) {
            return Fail(ErrorCode::IntersectionFailed,
                        "BSpline x BSpline: a piece of a branch too short to trace at (" +
                            Number(at.X) + ", " + Number(at.Y) + ", " + Number(at.Z) + ")");
        }
        result.Points.push_back({at, lone.At.OnA, lone.At.OnB, lone.Reach});
    }
    return {};
}

/// Arcs and touches into a result. Each chain is marched, fitted and
/// certified on its own (AddChain reads only the arcs and writes only its
/// branches), so with a pool the chains run in parallel, each on a serial
/// Context, since a body run on the pool must not wait on it; their branches
/// are then taken in the chains' order, and the first chain in that order
/// that failed gives the error, as the serial loop would (ADR-0007, G1).
[[nodiscard]] Result<SurfaceSurfaceIntersection>
Assembled(const Findings& found, const Marcher& marcher, const Box2& domainA, const Box2& domainB,
          const SearchSettings& s, const Context& ctx)
{
    STEREON_PROFILE_SCOPE("SSI generic: assemble result");
    SurfaceSurfaceIntersection result;
    result.Points = found.Touches;
    const ArcGraph graph = GraphOf(found, s.Join);
    STEREON_TRY_VOID(CheckGraph(graph, found.Arcs, domainA, domainB));
    STEREON_TRY_VOID(AddLoneSeeds(result, found, graph, domainA, domainB, ctx.GetResolution()));
    for (IntersectionPoint& touch : result.Points) {
        touch.Position = touch.Position + marcher.Shift;
    }
    const std::vector<Chain> chains = ChainsOf(graph);
    WorkerPool* const pool = chains.size() > 1 ? ctx.GetWorkerPool() : nullptr;
    if (pool == nullptr) {
        for (const Chain& chain : chains) {
            STEREON_TRY_VOID(AddChain(result, marcher, found.Arcs, chain, domainA, domainB, ctx));
        }
        return result;
    }
    const Context serial = ctx.WithScheduler(Scheduler::Serial);
    std::vector<AssembledChain> parts(chains.size());
    struct Work {
        const std::vector<Chain>* Chains;
        const Marcher* Marching;
        const std::vector<Arc>* Arcs;
        const Box2* DomainA;
        const Box2* DomainB;
        const Context* Serial;
        AssembledChain* Parts;
    } work{&chains, &marcher, &found.Arcs, &domainA, &domainB, &serial, parts.data()};
    ParallelFor(chains.size(), 1, pool, &work,
                [](void* state, const std::size_t begin, const std::size_t end) {
                    const Work& w = *static_cast<const Work*>(state);
                    for (std::size_t i = begin; i < end; ++i) {
                        SurfaceSurfaceIntersection part;
                        w.Parts[i].Outcome = AddChain(part, *w.Marching, *w.Arcs, (*w.Chains)[i],
                                                      *w.DomainA, *w.DomainB, *w.Serial);
                        w.Parts[i].Branches = std::move(part.Branches);
                    }
                });
    for (AssembledChain& part : parts) {
        STEREON_TRY_VOID(std::move(part.Outcome));
        result.Branches.insert(result.Branches.end(),
                               std::make_move_iterator(part.Branches.begin()),
                               std::make_move_iterator(part.Branches.end()));
    }
    return result;
}

// --- Searching about the origin ----------------------------------------------

/// Whether a - b is a double exactly: TwoSum's error term (Knuth) is zero.
[[nodiscard]] bool ExactDifference(const double a, const double b)
{
    const double s = a - b;
    const double bb = s - a;
    return std::isfinite(s) && (a - (s - bb)) + (-b - bb) == 0.0;
}

/// The coordinate a pole's i-th coordinate would move by.
[[nodiscard]] double Coordinate(const Point3& p, const std::size_t i)
{
    return i == 0 ? p.X : (i == 1 ? p.Y : p.Z);
}

/// Whether every pole of both surfaces moves by -by along axis i exactly.
[[nodiscard]] bool MovesExactly(const BSplineSurface& a, const BSplineSurface& b,
                                const std::size_t i, const double by)
{
    const auto exact = [&](const Point3& p) { return ExactDifference(Coordinate(p, i), by); };
    return std::ranges::all_of(a.Poles, exact) && std::ranges::all_of(b.Poles, exact);
}

/// The shift that brings both nets about the origin: along each axis the
/// middle of their boxes, where moving every pole by it is exact (Sterbenz's
/// lemma makes it so for coordinates within a factor of two of it), else
/// nothing along that axis.
[[nodiscard]] Vec3 ShiftOf(const BSplineSurface& sa, const BSplineSurface& sb)
{
    const Bounds a = NetBounds(sa);
    const Bounds b = NetBounds(sb);
    std::array<double, 3> shift{};
    for (std::size_t i = 0; i < shift.size(); ++i) {
        const double middle = 0.5 * std::min(a[i].GetLower(), b[i].GetLower()) +
                              0.5 * std::max(a[i].GetUpper(), b[i].GetUpper());
        shift[i] = std::isfinite(middle) && MovesExactly(sa, sb, i, middle) ? middle : 0.0;
    }
    return {shift[0], shift[1], shift[2]};
}

/// The surface moved by -shift, every pole exactly (ShiftOf): the same
/// surface in other coordinates, so that every proof about it holds for the
/// input. The search's enclosures widen with the coordinates' magnitude,
/// while Krawczyk's acceptance of a root is measured in parameters, so far
/// from the origin a root's box could fail to narrow enough to be accepted
/// (SSI-translated-boundary).
[[nodiscard]] BSplineSurface Moved(BSplineSurface s, const Vec3& shift)
{
    for (Point3& pole : s.Poles) {
        pole = {pole.X - shift.X, pole.Y - shift.Y, pole.Z - shift.Z};
    }
    return s;
}

/// The pairs of patches to search, of the surfaces moved about the origin
/// where that is exact, and the shift used.
struct ShiftedSearch {
    std::vector<PatchPair> Pairs;
    Vec3 Shift;
    Atlas OnA;
    Atlas OnB;
};

/// A moved surface's patches over the requested domain, and where its chart
/// closes.
[[nodiscard]] Result<Atlas> AtlasOf(const BSplineSurface& moved, const Box2& domain)
{
    STEREON_TRY(std::vector<Patch> patches, PatchesOver(moved, domain));
    return Atlas{std::move(patches),
                 Domain(moved),
                 ClosesAlong(moved, true),
                 ClosesAlong(moved, false),
                 SearchedDomain(moved, domain),
                 CreasesOf(moved, true),
                 CreasesOf(moved, false),
                 SmoothSeam(moved, true),
                 SmoothSeam(moved, false)};
}

[[nodiscard]] Result<ShiftedSearch> SearchAbout(const BSplineSurface& sa, const Box2& domainA,
                                                const BSplineSurface& sb, const Box2& domainB)
{
    const Vec3 shift = ShiftOf(sa, sb);
    STEREON_TRY(Atlas onA, AtlasOf(Moved(sa, shift), domainA));
    STEREON_TRY(Atlas onB, AtlasOf(Moved(sb, shift), domainB));
    STEREON_TRY(std::vector<PatchPair> pairs, AllPairs(onA.Patches, onB.Patches));
    return ShiftedSearch{std::move(pairs), shift, std::move(onA), std::move(onB)};
}

// --- A regular closed loop near a definite extremum -------------------------
//
// A narrow nominal loop must not be mistaken for a tolerance-sized
// isolated contact. On a single smooth patch S, prove a central rectangle
// R contains the whole intersection with C. A fixed projected axis excludes
// its complement by more than the requested tolerance. Over R, C is a
// single-valued graph, S projects injectively, and their signed height has
// a negative definite Hessian, a positive interior value and negative
// boundary values. Its superlevel set is strictly convex and compact in
// R; its boundary is exactly one regular simple closed zero curve.
// Only under these proofs may the nominal transverse search discard
// strictly separated cells without the ordinary tolerant contact solver.

/// An interval Krawczyk image for C's projection, uniformly for every
/// point of S. Strict inclusion in C's parameter rectangle proves existence
/// by the fixed-point theorem; regularity of the interval Jacobian proves
/// injectivity. No assumed exact coplanarity of the covering patch.
[[nodiscard]] std::optional<Box2> LoopProjection(const PatchPair& pair, const NodeFrame& f,
                                                 const Matrix2& j)
{
    const DoubleMatrix<2> middle{MidpointsOf<2>(j[0]), MidpointsOf<2>(j[1])};
    const auto y = Inverted<2>(middle);
    if (!y || !InverseOf(j)) {
        return std::nullopt;
    }
    const auto& a = *y;
    if (!ExcludesZero(Interval{a[0][0]} * Interval{a[1][1]} -
                      Interval{a[0][1]} * Interval{a[1][0]})) {
        return std::nullopt;
    }
    const IntervalsN<2> box{pair.B.Parameters.X, pair.B.Parameters.Y};
    const auto m = MidpointsOf<2>(box);
    const Bounds at = XyzOver(pair.B, Interval{m[0]}, Interval{m[1]});
    const IntervalsN<2> residual{DotOf(f.E1, at) - Across(pair.A.Poles.Poles, f.E1),
                                 DotOf(f.E2, at) - Across(pair.A.Poles.Poles, f.E2)};
    const auto rest = ContractionOf<2>(a, j);
    IntervalsN<2> footprint{};
    for (std::size_t r = 0; r < 2; ++r) {
        Interval image{m[r]};
        for (std::size_t k = 0; k < 2; ++k) {
            image = image - Interval{a[r][k]} * residual[k] +
                    rest.Matrix[r][k] * (box[k] - Interval{m[k]});
        }
        if (!Inside(image, box[r])) {
            return std::nullopt;
        }
        // Every matching projected point lies in this image. Keep a
        // margin for the subsequent boundary-root search.
        footprint[r] = Intersection(Inflated(image, 0.125 * Width(image)), box[r]);
    }
    return Box2{footprint[0], footprint[1]};
}

/// Candidate rectangle and its complementary Bernstein cells. The cuts
/// are guesses only; each discarded cell must pass the interval test.
[[nodiscard]] std::array<double, 5> LoopCuts(const Interval& x)
{
    const double a = x.GetLower();
    const double b = x.GetUpper();
    return {a, std::lerp(a, b, 15.0 / 32.0), Midpoint(x), std::lerp(a, b, 17.0 / 32.0), b};
}

/// Every exterior cell, including the central rectangle's boundary,
/// lies below all of C along the signed height axis by more than tolerance.
[[nodiscard]] bool LoopExterior(const Patch& full, const Bounds& axis, const Interval& cover,
                                const double tolerance)
{
    const auto u = LoopCuts(full.Parameters.X);
    const auto v = LoopCuts(full.Parameters.Y);
    const Interval gap = Interval{tolerance} * DistanceBetween(axis);
    for (std::size_t i = 0; i < 4; ++i) {
        for (std::size_t j = 0; j < 4; ++j) {
            if ((i == 1 || i == 2) && (j == 1 || j == 2)) {
                continue;
            }
            const Box2 box{Interval{u[i], u[i + 1]}, Interval{v[j], v[j + 1]}};
            const auto p = ClippedTo(full, box);
            if (!p || (cover - Across(p->Poles.Poles, axis)).GetLower() <= gap.GetUpper()) {
                return false;
            }
        }
    }
    return true;
}

/// The sign of the height Hessian and an enclosure of every projected
/// foot in the original covering chart.
struct LoopGraph {
    bool Negative;
    Box2 Footprint;
};

/// Prove both projections regular, C covering the source rectangle and
/// the signed height strictly concave (after a possible sign reversal).
[[nodiscard]] std::optional<LoopGraph> LoopConcavity(const PatchPair& pair, const NodeFrame& f)
{
    const auto s = JetOver(pair.A, SecondNetsOf(pair.A));
    const auto c = JetOver(pair.B, SecondNetsOf(pair.B));
    if (!s || !c || !InverseOf(ProjectedJacobian(f, s->Pu, s->Pv))) {
        return std::nullopt;
    }
    const Matrix2 j = ProjectedJacobian(f, c->Pu, c->Pv);
    const auto inverse = InverseOf(j);
    const auto footprint = inverse ? LoopProjection(pair, f, j) : std::nullopt;
    if (!footprint) {
        return std::nullopt;
    }
    const Matrix2 h = HeightHessianOf(f, *s, *c, *inverse);
    if (!Definite(h)) {
        return std::nullopt;
    }
    return LoopGraph{h[0][0].GetUpper() < 0.0, *footprint};
}

/// Enclose the jets of the transformed homogeneous nets, not the transform
/// of their world-axis interval hulls. The latter loses cancellation of
/// correlated partials on tilted surfaces. InFrame encloses the linear map
/// on every pole, so this is the same graph proof in tighter coordinates.
[[nodiscard]] std::optional<LoopGraph> LoopConcavityInFrame(const PatchPair& pair,
                                                            const NodeFrame& f)
{
    const NodeFrame axes{Exactly(Vec3{1.0, 0.0, 0.0}), Exactly(Vec3{0.0, 1.0, 0.0}),
                         Exactly(Vec3{0.0, 0.0, 1.0})};
    return LoopConcavity({InFrame(pair.A, f), InFrame(pair.B, f)}, axes);
}

struct LoopCertificate {
    Bounds Axis;
    Box2 Footprint;
};

/// A strictly concave signed height over the central rectangle, with
/// both projections regular and C covering the rectangle.
[[nodiscard]] std::optional<LoopCertificate> LoopAxis(const PatchPair& pair)
{
    const auto c = JetOver(pair.B, SecondNetsOf(pair.B));
    if (!c) {
        return std::nullopt;
    }
    const auto f = FrameAbout(MiddleVec(CrossOf(c->Pu, c->Pv)));
    if (!f || DotOf(f->N, CrossOf(f->E1, f->E2)).GetLower() <= 0.0) {
        return std::nullopt;
    }
    auto graph = LoopConcavity(pair, *f);
    if (!graph) {
        graph = LoopConcavityInFrame(pair, *f);
    }
    if (!graph) {
        return std::nullopt;
    }
    const Bounds axis = graph->Negative ? f->N : Bounds{-f->N[0], -f->N[1], -f->N[2]};
    return LoopCertificate{axis, graph->Footprint};
}

/// Layout gate for a single curved graph against a bilinear cover.
[[nodiscard]] bool LoopLayout(const Atlas& a, const Atlas& b)
{
    if (a.Patches.size() != 1 || b.Patches.size() != 1) {
        return false;
    }
    const Net& s = a.Patches.front().Poles;
    const Net& c = b.Patches.front().Poles;
    return s.CountU >= 3 && s.CountV >= 3 && c.CountU == 2 && c.CountV == 2;
}

/// A central rectangle proved to contain the whole regular closed loop,
/// with an enclosure of all possible feet on the covering chart.
struct LoopCandidate {
    PatchPair Pair;
    Box2 Footprint;
};

/// Other layouts stay with the generic certified solver. Report the
/// first failed proof obligation only for an eligible layout.
[[nodiscard]] std::optional<LoopCandidate> LoopPair(const Atlas& a, const Atlas& b,
                                                    const double tolerance, std::string& why)
{
    if (!LoopLayout(a, b)) {
        return std::nullopt;
    }
    const Patch& s = a.Patches.front();
    const Patch& c = b.Patches.front();
    const auto u = LoopCuts(s.Parameters.X);
    const auto v = LoopCuts(s.Parameters.Y);
    const Box2 box{Interval{u[1], u[3]}, Interval{v[1], v[3]}};
    why = "central rectangle clipping";
    const auto small = ClippedTo(s, box);
    if (!small) {
        return std::nullopt;
    }
    const PatchPair pair{*small, c};
    why = "regular projection or definite height Hessian";
    const auto proof = LoopAxis(pair);
    if (!proof) {
        return std::nullopt;
    }
    const Interval cover = Across(c.Poles.Poles, proof->Axis);
    const Bounds centre = XyzOver(s, Interval{u[2]}, Interval{v[2]});
    why = "positive interior height";
    if ((DotOf(proof->Axis, centre) - cover).GetLower() <= 0.0) {
        return std::nullopt;
    }
    why = "exterior height exclusion";
    if (!LoopExterior(s, proof->Axis, cover, tolerance)) {
        return std::nullopt;
    }
    return LoopCandidate{pair, proof->Footprint};
}

/// Try the nominal transverse search only after the global loop proof.
/// The ordinary marching, fitting, graph checks and residual certificate
/// remain mandatory; an inconclusive proof or trace falls back unchanged.
[[nodiscard]] std::optional<SurfaceSurfaceIntersection>
TraceProvedLoop(const PatchPair& pair, const ShiftedSearch& search, const Marcher& marcher,
                const Context& ctx, std::string& why)
{
    const SearchSettings settings{0.0, JoinOf(ctx), &search.OnA, &search.OnB, true};
    const auto found = SearchPairs(std::vector<PatchPair>{pair}, settings, ctx.GetWorkerPool());
    if (!found) {
        why = "nominal search: " + std::string(found.error().GetMessage());
        return std::nullopt;
    }
    auto result =
        Assembled(*found, marcher, search.OnA.Searched, search.OnB.Searched, settings, ctx);
    if (!result) {
        why = "march/fit/certify: " + std::string(result.error().GetMessage());
        return std::nullopt;
    }
    why = "nominal trace did not produce exactly one certified closed branch";
    if (result->Branches.size() != 1 || !result->Points.empty() || !result->Overlaps.empty()) {
        return std::nullopt;
    }
    const IntersectionBranch& loop = result->Branches.front();
    if (!loop.IsCertified() ||
        Distance(Eval(loop.Curve3d, loop.Range.GetLower()),
                 Eval(loop.Curve3d, loop.Range.GetUpper())) > settings.Join) {
        return std::nullopt;
    }
    return std::move(*result);
}

/// Use the uniformly enclosed projection footprint to reduce the search
/// on C, without dropping any nominal intersection. Retain the original
/// whole-cover search as a fallback if the clipped trace is inconclusive.
[[nodiscard]] std::optional<SurfaceSurfaceIntersection>
TraceLoopCandidate(const LoopCandidate& candidate, const bool swapped, const ShiftedSearch& search,
                   const Marcher& marcher, const Context& ctx, std::string& why)
{
    const auto ordered = [swapped](const PatchPair& p) {
        return swapped ? PatchPair{p.B, p.A} : p;
    };
    if (const auto cover = ClippedTo(candidate.Pair.B, candidate.Footprint)) {
        const PatchPair narrow{candidate.Pair.A, *cover};
        if (auto result = TraceProvedLoop(ordered(narrow), search, marcher, ctx, why)) {
            return result;
        }
    } else {
        why = "cover footprint clipping";
    }
    const std::string narrowWhy = why;
    auto result = TraceProvedLoop(ordered(candidate.Pair), search, marcher, ctx, why);
    if (!result) {
        why = "footprint: " + narrowWhy + "; whole cover: " + why;
    }
    return result;
}

/// The symmetric guarded path, on the original operand order and in
/// SearchAbout's exact local translation.
[[nodiscard]] std::optional<SurfaceSurfaceIntersection> ProvedLoop(const ShiftedSearch& search,
                                                                   const Marcher& marcher,
                                                                   const Context& ctx,
                                                                   std::string& why)
{
    if (const auto pair = LoopPair(search.OnA, search.OnB, marcher.Tolerance, why)) {
        return TraceLoopCandidate(*pair, false, search, marcher, ctx, why);
    }
    if (const auto pair = LoopPair(search.OnB, search.OnA, marcher.Tolerance, why)) {
        return TraceLoopCandidate(*pair, true, search, marcher, ctx, why);
    }
    return std::nullopt;
}

/// Preserve the ordinary fail-closed search. When a recognized loop
/// candidate also failed, retain its precise refusal for diagnosis.
[[nodiscard]] Result<Findings> SearchAfterLoop(ShiftedSearch& search,
                                               const SearchSettings& settings, const Context& ctx,
                                               const std::string& why)
{
    auto found = SearchPairs(std::move(search.Pairs), settings, ctx.GetWorkerPool());
    if (!found && !why.empty()) {
        return Fail(found.error().GetCode(),
                    std::string(found.error().GetMessage()) + "; closed loop: " + why);
    }
    return found;
}

/// The shift that brings the B-spline's net about the origin, along each
/// axis where it moves every pole and the analytic surface's place exactly
/// (ShiftOf), else nothing along that axis.
[[nodiscard]] Vec3 ShiftWith(const BSplineSurface& s, const Point3& place)
{
    const Bounds box = NetBounds(s);
    std::array<double, 3> shift{};
    for (std::size_t i = 0; i < shift.size(); ++i) {
        const double middle = 0.5 * box[i].GetLower() + 0.5 * box[i].GetUpper();
        const bool exact = std::isfinite(middle) && MovesExactly(s, s, i, middle) &&
                           ExactDifference(Coordinate(place, i), middle);
        shift[i] = exact ? middle : 0.0;
    }
    return {shift[0], shift[1], shift[2]};
}

} // namespace

using SSIResult = Result<SurfaceSurfaceIntersection>;

SSIResult NurbsHull(const Surface& a, const Box2& domainA, const Surface& b, const Box2& domainB,
                    const double tolerance, const Context& ctx)
{
    STEREON_PROFILE_SCOPE("SSI generic: NURBS dispatch");
    const BSplineSurface* sa = a.Target<BSplineSurface>();
    const BSplineSurface* sb = b.Target<BSplineSurface>();
    if (sa == nullptr || sb == nullptr || !ValidNet(*sa) || !ValidNet(*sb)) {
        return Fail(ErrorCode::InvalidInput, "NurbsHull: expected valid B-spline surfaces");
    }
    if (ProvedApart(NetBounds(*sa), NetBounds(*sb), tolerance)) {
        return SurfaceSurfaceIntersection{}; // Proven empty, including trims.
    }
    if (auto special = SpecialSSI(a, domainA, b, domainB, *sa, *sb, tolerance, ctx)) {
        return std::move(*special);
    }
    STEREON_TRY(ShiftedSearch search, SearchAbout(*sa, domainA, *sb, domainB));
    const Surface localA{Moved(*sa, search.Shift)};
    const Surface localB{Moved(*sb, search.Shift)};
    const Marcher marcher{localA, localB, search.Shift, 0.25 * ctx.GetResolution(), tolerance};
    std::string loopWhy;
    if (auto loop = ProvedLoop(search, marcher, ctx, loopWhy)) {
        return std::move(*loop);
    }
    const SearchSettings settings{tolerance, JoinOf(ctx), &search.OnA, &search.OnB};
    STEREON_TRY(Findings found, SearchAfterLoop(search, settings, ctx, loopWhy));
    return Assembled(found, marcher, SearchedDomain(*sa, domainA), SearchedDomain(*sb, domainB),
                     settings, ctx);
}

namespace {

/// The generic search of a B-spline against an analytic surface's chart,
/// the chart rotated or not (AnalyticChart.hpp); the B-spline is A.
[[nodiscard]] SSIResult SplineAgainstChart(const BSplineSurface& s, const Box2& splineDomain,
                                           const AnalyticSurface& analytic,
                                           const Box2& analyticDomain, const double tolerance,
                                           const Context& ctx, const int rotated)
{
    const Vec3 shift = ShiftWith(s, PlaceOf(analytic));
    const BSplineSurface local = Moved(s, shift);
    const AnalyticSurface localAnalytic = MovedBy(analytic, shift);
    STEREON_TRY(
        const std::optional<AnalyticChart> chart,
        AnalyticChartOf(localAnalytic, analyticDomain, NetBounds(local), tolerance, rotated));
    if (!chart) {
        return SurfaceSurfaceIntersection{}; // Nothing of the request near the net.
    }
    const Surface placed = SurfaceOf(localAnalytic);
    if (!Consistent(*chart, placed)) {
        return Fail(ErrorCode::IntersectionFailed,
                    "BSpline x analytic: the analytic surface's chart does not hold its points");
    }
    STEREON_TRY(Atlas onSpline, AtlasOf(local, splineDomain));
    STEREON_TRY(std::vector<PatchPair> pairs, AllPairs(onSpline.Patches, chart->Patches.Patches));
    const SearchSettings settings{tolerance, 0x1p-7 * ctx.GetResolution(), &onSpline,
                                  &chart->Patches};
    STEREON_TRY(Findings found, SearchPairs(std::move(pairs), settings, ctx.GetWorkerPool()));
    const Surface localSpline{local};
    const Surface nominal{chart->Nominal};
    const Marcher marcher{localSpline, nominal,     shift,  0.25 * ctx.GetResolution(),
                          tolerance,   &chart->Map, &placed};
    STEREON_TRY(SurfaceSurfaceIntersection result,
                Assembled(found, marcher, SearchedDomain(s, splineDomain), chart->Patches.Searched,
                          settings, ctx));
    for (IntersectionPoint& point : result.Points) {
        point.OnB = SurfaceParameters(chart->Map, point.OnB);
    }
    return result;
}

} // namespace

namespace {

/// A sphere-like surface's chart about its X axis and the surface that
/// chart follows; nothing for any other surface.
[[nodiscard]] std::optional<AboutX> AboutXOf(const AnalyticSurface& analytic, const int rotated)
{
    if (const Sphere* sphere = std::get_if<Sphere>(&analytic)) {
        return AboutXOf(*sphere, rotated);
    }
    if (const Ellipsoid* ellipsoid = std::get_if<Ellipsoid>(&analytic)) {
        return AboutXOf(*ellipsoid, rotated);
    }
    return std::nullopt;
}

/// A sphere-like surface's own parameters of a point near it.
[[nodiscard]] Point2 OwnParameters(const AnalyticSurface& analytic, const Point3& p)
{
    if (const Sphere* sphere = std::get_if<Sphere>(&analytic)) {
        return OwnParameters(*sphere, p);
    }
    return OwnParameters(std::get<Ellipsoid>(analytic), p);
}

/// A touch found on the chart about X, in the surface's own parameters:
/// those of its point's radial projection. The bound grows by the distance
/// from the point to the surface's point at those parameters, as evaluated
/// and with the evaluation's rounding, so that it still bounds how far the
/// reported point lies from the reported parameters' point.
[[nodiscard]] IntersectionPoint InOwnParameters(IntersectionPoint touch,
                                                const AnalyticSurface& analytic)
{
    touch.OnB = OwnParameters(analytic, touch.Position);
    const Point3 there = Eval(SurfaceOf(analytic), touch.OnB);
    const double largest = std::max({std::abs(there.X), std::abs(there.Y), std::abs(there.Z),
                                     std::abs(touch.Position.X), std::abs(touch.Position.Y),
                                     std::abs(touch.Position.Z)});
    const Interval off = Interval{Distance(there, touch.Position)} +
                         Interval{64.0 * std::numeric_limits<double>::epsilon() * largest};
    touch.Bound = (Interval{touch.Bound} + off).GetUpper();
    return touch;
}

/// The generic search of a B-spline against the whole of a sphere-like
/// surface charted about its X axis (AnalyticChart.hpp), for an isolated
/// contact at a pole of the surface's own parametrisation. Only touches
/// are taken from it: any arc found fails closed, since this chart's
/// parameters are not the surface's and its pcurves would not be either.
[[nodiscard]] SSIResult SplineAgainstChartAboutX(const BSplineSurface& s, const Box2& splineDomain,
                                                 const AnalyticSurface& analytic,
                                                 const double tolerance, const Context& ctx,
                                                 const int rotated)
{
    const Vec3 shift = ShiftWith(s, PlaceOf(analytic));
    const BSplineSurface local = Moved(s, shift);
    const AnalyticSurface localAnalytic = MovedBy(analytic, shift);
    const std::optional<AboutX> about = AboutXOf(localAnalytic, rotated);
    if (!about) {
        return Fail(ErrorCode::IntersectionFailed,
                    "BSpline x analytic: no chart about another axis for this surface");
    }
    STEREON_TRY(const AnalyticChart chart, ChartOf(about->Plan));
    if (!Consistent(chart, about->Follows)) {
        return Fail(ErrorCode::IntersectionFailed,
                    "BSpline x analytic: the chart about another axis does not hold its points");
    }
    STEREON_TRY(Atlas onSpline, AtlasOf(local, splineDomain));
    STEREON_TRY(std::vector<PatchPair> pairs, AllPairs(onSpline.Patches, chart.Patches.Patches));
    const SearchSettings settings{tolerance, 0x1p-7 * ctx.GetResolution(), &onSpline,
                                  &chart.Patches};
    STEREON_TRY(const Findings found, SearchPairs(std::move(pairs), settings, ctx.GetWorkerPool()));
    if (!found.Arcs.empty()) {
        return Fail(ErrorCode::IntersectionFailed,
                    "BSpline x analytic: a branch on the chart about another axis, whose "
                    "parameters are not the surface's");
    }
    SurfaceSurfaceIntersection result;
    for (const IntersectionPoint& touch : found.Touches) {
        IntersectionPoint own = InOwnParameters(touch, localAnalytic);
        own.Position = own.Position + shift;
        result.Points.push_back(own);
    }
    return result;
}

/// Whether the request is the whole of a sphere-like surface.
[[nodiscard]] bool WholeSphereLike(const AnalyticSurface& analytic, const Box2& requested)
{
    if (!std::holds_alternative<Sphere>(analytic) && !std::holds_alternative<Ellipsoid>(analytic)) {
        return false;
    }
    const Box2 whole = Domain(SurfaceOf(analytic));
    return Contains(requested.X, whole.X) && Contains(requested.Y, whole.Y);
}

/// The search against the chart, and, failing closed, again with the
/// chart's turns started an eighth of a turn further on, five eighths
/// (the seam opposite) and then one (beside): a contact on the closed
/// chart's seam or along a join of its spans is then inside a span.
[[nodiscard]] SSIResult SplineAgainstCharts(const BSplineSurface& s, const Box2& splineDomain,
                                            const AnalyticSurface& analytic,
                                            const Box2& analyticDomain, const double tolerance,
                                            const Context& ctx)
{
    std::string why;
    for (const int eighths : {0, 5, 1}) {
        SSIResult result =
            SplineAgainstChart(s, splineDomain, analytic, analyticDomain, tolerance, ctx, eighths);
        if (result || result.error().GetCode() != ErrorCode::IntersectionFailed) {
            return result;
        }
        why += std::string(why.empty() ? "" : "; ") + std::string(result.error().GetMessage());
    }
    if (WholeSphereLike(analytic, analyticDomain)) {
        // A contact at a pole of the surface's own chart: regular on the
        // chart about its X axis.
        SSIResult result = SplineAgainstChartAboutX(s, splineDomain, analytic, tolerance, ctx, 0);
        if (result || result.error().GetCode() != ErrorCode::IntersectionFailed) {
            return result;
        }
        why += "; " + std::string(result.error().GetMessage());
    }
    return Fail(ErrorCode::IntersectionFailed, why);
}

} // namespace

/// Generic search of a B-spline against an analytic surface enclosed by its
/// own rational Bezier chart; either operand order.
SSIResult SplineAnalyticTangency(const Surface& a, const Box2& domainA, const Surface& b,
                                 const Box2& domainB, const double tolerance, const Context& ctx)
{
    const bool aSpline = a.Target<BSplineSurface>() != nullptr;
    const BSplineSurface* s = (aSpline ? a : b).Target<BSplineSurface>();
    const std::optional<AnalyticSurface> analytic = AnalyticOf(aSpline ? b : a);
    if (s == nullptr || !analytic || !ValidNet(*s)) {
        return Fail(ErrorCode::InvalidInput,
                    "BSpline x analytic: expected a valid B-spline surface and an analytic one");
    }
    STEREON_TRY(SurfaceSurfaceIntersection result,
                SplineAgainstCharts(*s, aSpline ? domainA : domainB, *analytic,
                                    aSpline ? domainB : domainA, tolerance, ctx));
    return aSpline ? result : Swapped(std::move(result));
}

} // namespace Stereon::Detail
