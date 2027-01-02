// SPDX-FileCopyrightText: 2026 Onur Tuncer and Stereon contributors
// SPDX-License-Identifier: MPL-2.0
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

module;

// The contract anchor (docs/toolchain/gcc16-feature-probe.md).
#include <Stereon/Core/Contracts.hpp>
#include <Stereon/Core/Try.hpp>

#include <algorithm>
#include <array>
#include <charconv>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <expected>
#include <functional>
#include <limits>
#include <memory>
#include <numbers>
#include <optional>
#include <span>
#include <string>
#include <string_view>
#include <tuple>
#include <utility>
#include <variant>
#include <vector>

module Stereon.Intersect;

import :Dispatch;
import Stereon.Robust;

#include "Analytic.hpp"
#include "Bernstein.hpp"
#include "BezierPatch.hpp"
#include "Implicit.hpp"
#include "TraceEntry.hpp"

/// The parametric-implicit tracer (ADR-0010's analytic table, the pairs
/// without a closed form; RS-0001 Tier B): one surface, the carrier, keeps
/// its parametrisation S(u, v); the other is its implicit equation F; and
/// the intersection is the zero set of f(u, v) = F(S(u, v)) on the
/// carrier's parameter plane (Hoffmann 1989). The zero set is found by
/// interval subdivision of the carrier's parameter box with certified
/// topology, in the manner of Snyder (1992) and Plantinga and Vegter (2004):
///
/// - a box whose enclosure of f misses zero holds no point of the
///   intersection, which proves separation there;
/// - a box over which f_v (or f_u) keeps one sign holds the zero set as the
///   graph of a function of u (of v), so each of its edges across that
///   direction meets it at most once, decided by the signs at its corners;
///   an edge along it is accepted when f keeps its sign there or is
///   monotone along it, and then the crossings, in order along the graph's
///   variable, pair into the arcs inside the box;
/// - any other box is split, within a budget; a box that cannot be
///   resolved (a tangency, a singular point, a branch through a pole of
///   the parametrisation) ends the search with IntersectionFailed naming
///   it, never with an unproved result.
///
/// Since f_u or f_v is nonzero over every accepted box, the gradient of F
/// is not normal to the carrier there: every traced branch is a proved
/// transverse crossing. Arcs of adjacent boxes join where their crossings
/// on a shared edge agree, into branches that end where the search box
/// ends: at the requested domain, or at the carrier chart's seam.
///
/// A branch's 3D curve and both pcurves are then cubic B-splines on one
/// parameter: a chord-length interpolant through the traced points serves
/// as a smooth guide, each guide point is moved onto the intersection along
/// a fixed direction in the carrier's parameters, and the points so found
/// are interpolated uniformly, doubling their count until CertifyDeviation
/// proves the curve within the Context's resolution of both surfaces
/// (ADR-0009, decision D3). A branch is cut where it crosses a seam of the
/// implicit side's chart.

namespace Stereon::Detail {

namespace {

constexpr double Pi = std::numbers::pi;

/// The boxes evaluated at most, and the deepest split: a work budget, not a
/// geometric tolerance (ADR-0010).
constexpr std::size_t BoxBudget = std::size_t{1} << 18;
constexpr int TraceDepth = 56;
/// The further splits allowed once a contact owns a square (ProveContact).
constexpr int ContactDepthAllowance = 24;
/// A box is split a little off its middle, so that the corners of the
/// children avoid the symmetric points of symmetric configurations.
constexpr double SplitRatio = 0.5 + 0x1p-6;
/// Points sampled along each arc for the guide, samples per fitted piece
/// at first and at most, and the scan for the implicit side's seams.
constexpr std::size_t ArcSamples = 8;
constexpr std::size_t InitialSamples = 32;
constexpr std::size_t SampleBudget = std::size_t{1} << 14;
constexpr std::size_t SeamScan = 64;
/// Bisection steps when placing a root: to the last bit of a double.
constexpr int RootSteps = 80;

/// An interval's width and middle. Not Width and Midpoint: GCC 16.2 rejects
/// their contracts here as not constant (docs/toolchain/gcc16-feature-probe.md).
[[nodiscard]] double Extent(const Interval& i)
{
    return i.GetUpper() - i.GetLower();
}
[[nodiscard]] double Middle(const Interval& i)
{
    return 0.5 * (i.GetLower() + i.GetUpper());
}

// --- The carrier ------------------------------------------------------------

/// A B-spline carrier (ADR-0010: a B-spline surface against an analytic
/// one): its Bezier patches, enclosed by Boehm's knot insertion in interval
/// arithmetic, with their partials' nets, so that every enclosure of S, S_u
/// and S_v over a box of parameters holds for the surface as given.
struct SplinePiece {
    Patch Cell;
    Net Du;
    Net Dv;
};

struct SplineCarrier {
    const Surface* Erased;
    Box2 Domain;
    std::vector<SplinePiece> Pieces;
};

/// The carrier: an elementary surface, or a B-spline one.
struct TraceCarrier {
    std::optional<Elementary> Analytic;
    std::shared_ptr<const SplineCarrier> Spline;
};

[[nodiscard]] IPoint3 WideBounds(const Bounds& b)
{
    return {I{b[0]}, I{b[1]}, I{b[2]}};
}

[[nodiscard]] IVec3 WideBoundsVec(const Bounds& b)
{
    return {I{b[0]}, I{b[1]}, I{b[2]}};
}

[[nodiscard]] Bounds Everywhere()
{
    return {Interval::Everything(), Interval::Everything(), Interval::Everything()};
}

/// A net's homogeneous value at enclosed parameters; a net of one pole has
/// it everywhere.
[[nodiscard]] HPoint NetAt(const Net& net, const Box2& stretch, const Interval& u,
                           const Interval& v)
{
    return net.Poles.size() == 1 ? net.Poles[0] : ValueOf(net, stretch, u, v);
}

/// S, S_u and S_v of one piece over parameters within it: by the quotient
/// rule on the nets' values at enclosed parameters at a point or along an
/// edge (a box of no width, which a piece cannot be cut down to), by the
/// hulls of the piece cut down to the box otherwise.
[[nodiscard]] std::array<Bounds, 3> PieceJet(const SplinePiece& piece, const Interval& u,
                                             const Interval& v)
{
    if (u.GetLower() == u.GetUpper() || v.GetLower() == v.GetUpper()) {
        const Box2& b = piece.Cell.Parameters;
        const HPoint h = ValueOf(piece.Cell.Poles, b, u, v);
        if (!(h.W.GetLower() > 0.0)) {
            return {Everywhere(), Everywhere(), Everywhere()};
        }
        const Bounds point = CartesianOf(h);
        return {point, QuotientOf(NetAt(piece.Du, b, u, v), point, h.W),
                QuotientOf(NetAt(piece.Dv, b, u, v), point, h.W)};
    }
    const Result<std::optional<Patch>> cutU = Clipped(piece.Cell, true, u);
    if (!cutU || !*cutU) {
        // An unrepresentable cut supplies no finite proof, never an
        // enclosure from the wider, uncut patch under a narrower domain.
        return {Everywhere(), Everywhere(), Everywhere()};
    }
    const Result<std::optional<Patch>> cut = Clipped(**cutU, false, v);
    if (!cut || !*cut) {
        return {Everywhere(), Everywhere(), Everywhere()};
    }
    const Hulls hulls = HullsOf(**cut);
    return {hulls.Point, hulls.Du, hulls.Dv};
}

[[nodiscard]] Bounds HullOfBounds(const Bounds& a, const Bounds& b)
{
    return {Hull(a[0], b[0]), Hull(a[1], b[1]), Hull(a[2], b[2])};
}

/// S, S_u and S_v of the B-spline carrier over a box: the hull over every
/// piece the box meets. At a knot both one-sided partials are held, which
/// keeps the mean-value form valid for a surface only C0 there.
[[nodiscard]] Jet<I> SplineJetOver(const SplineCarrier& c, const Interval& u, const Interval& v)
{
    std::array<Bounds, 3> hull{};
    bool met = false;
    for (const SplinePiece& piece : c.Pieces) {
        const Interval pu = Intersection(u, piece.Cell.Parameters.X);
        const Interval pv = Intersection(v, piece.Cell.Parameters.Y);
        if (pu.IsEmpty() || pv.IsEmpty()) {
            continue;
        }
        const std::array<Bounds, 3> jet = PieceJet(piece, pu, pv);
        for (std::size_t k = 0; k < hull.size(); ++k) {
            hull[k] = met ? HullOfBounds(hull[k], jet[k]) : jet[k];
        }
        met = true;
    }
    if (!met) {
        hull = {Everywhere(), Everywhere(), Everywhere()};
    }
    return {WideBounds(hull[0]), WideBoundsVec(hull[1]), WideBoundsVec(hull[2])};
}

/// The parameters held to the carrier's domain: a B-spline is not
/// evaluated outside it.
[[nodiscard]] Point2 Held(const SplineCarrier& c, const Point2& uv)
{
    return {std::clamp(uv.X, c.Domain.X.GetLower(), c.Domain.X.GetUpper()),
            std::clamp(uv.Y, c.Domain.Y.GetLower(), c.Domain.Y.GetUpper())};
}

[[nodiscard]] Jet<double> JetAt(const TraceCarrier& c, const Point2& uv)
{
    if (c.Analytic) {
        return JetAt(*c.Analytic, uv);
    }
    const Surface& s = *c.Spline->Erased;
    const Point2 at = Held(*c.Spline, uv);
    return {Eval(s, at), Deriv(s, at, 1, 0), Deriv(s, at, 0, 1)};
}

[[nodiscard]] Jet<I> JetOver(const TraceCarrier& c, const IPoint2& uv)
{
    if (c.Analytic) {
        return JetOver(*c.Analytic, uv);
    }
    return SplineJetOver(*c.Spline, uv.X.Value, uv.Y.Value);
}

[[nodiscard]] Point3 PointAt(const TraceCarrier& c, const Point2& uv)
{
    if (c.Analytic) {
        return PointAt(*c.Analytic, uv);
    }
    return Eval(*c.Spline->Erased, Held(*c.Spline, uv));
}

[[nodiscard]] Point2 ProjectOnto(const TraceCarrier& c, const Point3& p)
{
    if (c.Analytic) {
        return ProjectOnto(*c.Analytic, p);
    }
    return Held(*c.Spline, Project(*c.Spline->Erased, p));
}

/// As Implicit.hpp's ValuesOver, for either carrier.
[[nodiscard]] BoxValues ValuesOver(const TraceCarrier& a, const Quadric& b, const Interval& u,
                                   const Interval& v)
{
    if (a.Analytic) {
        return ValuesOver(*a.Analytic, b, u, v);
    }
    const Composite<I> over = CompositeOf(b, JetOver(a, IPoint2{I{u}, I{v}}));
    const double mu = 0.5 * (u.GetLower() + u.GetUpper());
    const double mv = 0.5 * (v.GetLower() + v.GetUpper());
    const Composite<I> mid = CompositeOf(b, JetOver(a, IPoint2{I{mu}, I{mv}}));
    const Interval du =
        Hull(Interval{u.GetLower()} - Interval{mu}, Interval{u.GetUpper()} - Interval{mu});
    const Interval dv =
        Hull(Interval{v.GetLower()} - Interval{mv}, Interval{v.GetUpper()} - Interval{mv});
    const Interval meanValue = mid.F.Value + over.Fu.Value * du + over.Fv.Value * dv;
    const Interval met = Intersection(over.F.Value, meanValue);
    return {met.IsEmpty() ? over.F.Value : met, over.Fu.Value, over.Fv.Value};
}

[[nodiscard]] Interval ValueAt(const TraceCarrier& a, const Quadric& b, const Point2& uv)
{
    return CompositeOf(b, JetOver(a, IPoint2{I{uv.X}, I{uv.Y}})).F.Value;
}

[[nodiscard]] Composite<double> NominalAt(const TraceCarrier& a, const Quadric& b, const Point2& uv)
{
    return CompositeOf(b, JetAt(a, uv));
}

// --- Roles and the search box ---------------------------------------------

/// The pair as the tracer takes it: the carrier, parametric, and the
/// implicit side, with their requested boxes and the carrier's search box.
/// f about a node (NodeIn) to second order: its value and gradient at the
/// exact centre, enclosed, and the box near it where the expansion stands
/// in for f's values evaluated directly. Near a node f is the difference
/// of two terms that nearly cancel, its value rounded to a few units in
/// the last place of each, while the expansion's terms are themselves
/// small there: its enclosure stays a small fraction of f.
struct NodeExpansion {
    Interval U;
    Interval V;
    Interval F;
    Interval Fu;
    Interval Fv;
    Box2 Near;
};

struct Roles {
    const Surface* CarrierErased;
    const Surface* ImplicitErased;
    TraceCarrier Carrier;
    Elementary ImplicitGeometry;
    Quadric Implicit;
    Box2 ImplicitBox;
    Box2 Search;
    bool Exchanged;
    /// How far apart the surfaces may be at a contact declared isolated.
    double Tolerance = 0.0;
    /// The expansions about the nodes the trace has proved so far, shared
    /// by every copy of the roles: f's values near them (Sharpened).
    std::shared_ptr<std::vector<NodeExpansion>> Nodes =
        std::make_shared<std::vector<NodeExpansion>>();
};

/// One period of an angle, in the caller's chart where it is narrower.
[[nodiscard]] Interval OneTurn(const Interval& angle)
{
    if (angle.IsBounded() && angle.GetUpper() - angle.GetLower() < CirclePeriod) {
        return angle;
    }
    const double start = std::isfinite(angle.GetLower())   ? angle.GetLower()
                         : std::isfinite(angle.GetUpper()) ? angle.GetUpper() - CirclePeriod
                                                           : 0.0;
    return {start, start + CirclePeriod};
}

/// Angles too large to count whole periods in exactly are refused.
[[nodiscard]] Result<void> CheckChart(const Box2& box)
{
    constexpr double MaxChart = 0x1p52;
    for (const Interval& side : {box.X, box.Y}) {
        const bool bounded = side.IsBounded();
        if (bounded && std::max(std::abs(side.GetLower()), std::abs(side.GetUpper())) >= MaxChart) {
            return Fail(ErrorCode::InvalidInput,
                        "Intersect: a requested parameter box is too far out to resolve whole "
                        "periods in");
        }
    }
    return {};
}

/// r widened for the rounding of the frames and the arithmetic: a relative
/// margin and an absolute one at the scale of the configuration.
[[nodiscard]] double Generous(const double r, const double scale)
{
    return r * (1.0 + 0x1p-20) + 0x1p-20 * scale;
}

/// How far the compact implicit side reaches from its centre.
[[nodiscard]] double ReachOf(const Quadric& q)
{
    if (q.Kind == QuadricKind::Ellipsoid) {
        return std::max({q.Radius, q.SemiB, q.SemiC});
    }
    return q.Kind == QuadricKind::Torus ? q.Major + q.Radius : q.Radius;
}

/// The carrier's unbounded parameters bounded by a ball that holds the
/// implicit side: what lies outside cannot meet it.
[[nodiscard]] std::optional<Box2> BallBound(const Elementary& carrier, const Quadric& ball)
{
    const double reach = ReachOf(ball);
    if (const Plane* p = std::get_if<Plane>(&carrier)) {
        const Vec3 w = ball.Origin - p->Origin;
        const double r = Generous(reach, Length(w) + reach);
        return Box2{Around(Dot(w, p->XAxis), r), Around(Dot(w, p->YAxis), r)};
    }
    if (const Cylinder* c = std::get_if<Cylinder>(&carrier)) {
        const Vec3 w = ball.Origin - c->Origin;
        const double r = Generous(reach + 0x1p-40 * c->Radius, Length(w) + reach + c->Radius);
        return Box2{Interval::Everything(), Around(Dot(w, Axis(*c)), r)};
    }
    if (const Cone* k = std::get_if<Cone>(&carrier)) {
        // The generators are unit-speed lines from the reference circle.
        const double far = Length(ball.Origin - k->Origin) + k->Radius + reach;
        return Box2{Interval::Everything(), Around(0.0, Generous(far, far))};
    }
    return std::nullopt;
}

/// The carrier's ruling at angle u, P0(u) + v w(u), against a quadric
/// implicit side: g(v) = F(P0 + v w) is a quadratic, read off at v = 0 and
/// +-1 over a range of u, and its roots lie within Cauchy's bound
/// 1 + max(|B|, |C|) / |A| wherever its leading coefficient A keeps away
/// from zero. Nothing when A may vanish: a ruling then runs along an
/// asymptotic direction of the implicit side, and the intersection may
/// reach infinity.
[[nodiscard]] std::optional<double> RulingBound(const Elementary& carrier, const Quadric& q,
                                                const Interval& u)
{
    const auto g = [&](const double v) {
        return CompositeOf(q, JetOver(carrier, IPoint2{I{u}, I{v}})).F.Value;
    };
    const Interval g0 = g(0.0);
    const Interval gPlus = g(1.0);
    const Interval gMinus = g(-1.0);
    const Interval lead = (gPlus + gMinus) * Interval{0.5} - g0;
    const Interval middle = (gPlus - gMinus) * Interval{0.5};
    if (Contains(lead, 0.0)) {
        return std::nullopt;
    }
    const double least = std::min(std::abs(lead.GetLower()), std::abs(lead.GetUpper()));
    const auto most = [](const Interval& x) {
        return std::max(std::abs(x.GetLower()), std::abs(x.GetUpper()));
    };
    return 1.0 + std::max(most(middle), most(g0)) / least;
}

/// Cauchy's bound over the whole turn, from the bound over each of its
/// pieces; nothing unless the carrier is ruled in v and the implicit side
/// a quadric.
[[nodiscard]] std::optional<Box2> RuledBound(const Elementary& carrier, const Quadric& q)
{
    const bool ruled =
        std::holds_alternative<Cylinder>(carrier) || std::holds_alternative<Cone>(carrier);
    const bool quadric = q.Kind == QuadricKind::Cylinder || q.Kind == QuadricKind::Cone;
    if (!ruled || !quadric) {
        return std::nullopt;
    }
    constexpr int Pieces = 256;
    double bound = 0.0;
    for (int k = 0; k < Pieces; ++k) {
        const Interval piece{CirclePeriod * k / Pieces, CirclePeriod * (k + 1) / Pieces};
        const std::optional<double> b = RulingBound(carrier, q, piece);
        if (!b) {
            return std::nullopt;
        }
        bound = std::max(bound, *b);
    }
    return Box2{Interval::Everything(), Around(0.0, Generous(bound, bound))};
}

/// The carrier's natural chart: one turn of each angle, the sphere's and the
/// ellipsoid's latitudes, everything along a length.
[[nodiscard]] Box2 ChartOf(const Elementary& carrier, const Box2& box)
{
    if (std::holds_alternative<Plane>(carrier)) {
        return box;
    }
    if (std::holds_alternative<Sphere>(carrier) || std::holds_alternative<Ellipsoid>(carrier)) {
        return {OneTurn(box.X),
                Intersection(box.Y, Interval{-SpherePoleLatitude, SpherePoleLatitude})};
    }
    if (std::holds_alternative<Torus>(carrier)) {
        return {OneTurn(box.X), OneTurn(box.Y)};
    }
    return {OneTurn(box.X), box.Y};
}

/// The search box: the chart met with the bound; nothing when it stays
/// unbounded.
[[nodiscard]] std::optional<Box2> SearchBox(const Elementary& carrier, const Box2& box,
                                            const Quadric& implicit)
{
    Box2 search = ChartOf(carrier, box);
    if (IsBounded(search)) {
        return search;
    }
    std::optional<Box2> bound =
        IsCompact(implicit.Kind) ? BallBound(carrier, implicit) : RuledBound(carrier, implicit);
    if (!bound) {
        return std::nullopt;
    }
    search = {Intersection(search.X, bound->X), Intersection(search.Y, bound->Y)};
    return IsBounded(search) ? std::optional<Box2>{search} : std::nullopt;
}

/// The preference for the carrier: no pole in its chart first, then the
/// simpler implicit equation for the other side.
[[nodiscard]] int CarrierRank(const Elementary& e)
{
    // Plane, Cylinder, Cone, Sphere, Torus, Ellipsoid: the ellipsoid last,
    // its chart having poles and its implicit equation being a quadric.
    constexpr std::array<int, 6> Rank{2, 1, 3, 4, 0, 5};
    return Rank[e.index()];
}

[[nodiscard]] std::optional<Roles> RolesOf(const Surface& carrier, const Box2& carrierBox,
                                           const Surface& other, const Box2& otherBox,
                                           const bool swapped)
{
    const std::optional<Elementary> c = ElementaryOf(carrier);
    const std::optional<Elementary> o = ElementaryOf(other);
    if (!c || !o) {
        return std::nullopt;
    }
    const Quadric implicit = QuadricOf(*o);
    const std::optional<Box2> search = SearchBox(*c, carrierBox, implicit);
    if (!search) {
        return std::nullopt;
    }
    return Roles{&carrier, &other, TraceCarrier{*c, nullptr}, *o, implicit, otherBox,
                 *search,  swapped};
}

/// The roles in order of preference, the first with a bounded search box.
[[nodiscard]] Result<Roles> ChooseRoles(const Surface& a, const Box2& boxA, const Surface& b,
                                        const Box2& boxB)
{
    const std::optional<Elementary> ea = ElementaryOf(a);
    const std::optional<Elementary> eb = ElementaryOf(b);
    if (!ea || !eb) {
        return Fail(ErrorCode::InvalidInput, "ImplicitTrace: dispatched for other surface types");
    }
    const bool bFirst = CarrierRank(*eb) < CarrierRank(*ea);
    std::optional<Roles> roles =
        bFirst ? RolesOf(b, boxB, a, boxA, true) : RolesOf(a, boxA, b, boxB, false);
    if (!roles) {
        roles = bFirst ? RolesOf(a, boxA, b, boxB, false) : RolesOf(b, boxB, a, boxA, true);
    }
    if (!roles) {
        return Fail(ErrorCode::NotImplemented,
                    "Intersect: the intersection may reach infinity along an asymptotic direction "
                    "of both surfaces; it needs a bounded parameter box on one of them (ADR-0010)");
    }
    return *roles;
}

// --- The implicit side's box ----------------------------------------------

/// Whether the angles of (x, y) provably miss the sector `range`: both or
/// either oriented boundary half-plane excluded, as the sector is at most a
/// half turn or more.
[[nodiscard]] bool SectorMissed(const I& x, const I& y, const Interval& range)
{
    if (!range.IsBounded() || range.GetUpper() - range.GetLower() >= CirclePeriod) {
        return false;
    }
    const I start{range.GetLower()};
    const I end{range.GetUpper()};
    const bool leftOut = (Cos(start) * y - Sin(start) * x).Value.GetUpper() < 0.0;
    const bool rightOut = (Sin(end) * x - Cos(end) * y).Value.GetUpper() < 0.0;
    return range.GetUpper() - range.GetLower() > Pi ? leftOut && rightOut : leftOut || rightOut;
}

/// The sphere's latitude of local height h provably outside the range.
[[nodiscard]] bool LatitudeMissed(const I& h, const double radius, const Interval& range)
{
    const Interval latitudes =
        Intersection(range, Interval{-SpherePoleLatitude, SpherePoleLatitude});
    if (latitudes.IsEmpty()) {
        return true;
    }
    const Interval sines =
        Hull(Sin(I{latitudes.GetLower()}).Value, Sin(I{latitudes.GetUpper()}).Value);
    return !Intersects(h.Value, sines * Interval{radius});
}

/// The cone's parameters of local coordinates: v from the height, and the
/// angle of (p, q) or of (-p, -q) on the far nappe; undecided where the
/// nappe is.
[[nodiscard]] bool ConeMissed(const Quadric& q, const IVec3& l, const Box2& box)
{
    const I v = l.Z / Cos(I{q.SemiAngle});
    if (!Intersects(v.Value, box.Y)) {
        return true;
    }
    const Interval radius = (I{q.Radius} + v * Sin(I{q.SemiAngle})).Value;
    if (radius.GetLower() > 0.0) {
        return SectorMissed(l.X, l.Y, box.X);
    }
    return radius.GetUpper() < 0.0 && SectorMissed(-l.X, -l.Y, box.X);
}

/// The torus's angles of local coordinates: about its axis, and about the
/// tube's circle.
[[nodiscard]] bool TorusMissed(const Quadric& q, const IVec3& l, const Box2& box)
{
    using std::sqrt;
    const I rho = sqrt(l.X * l.X + l.Y * l.Y);
    return SectorMissed(l.X, l.Y, box.X) || SectorMissed(rho - I{q.Major}, l.Z, box.Y);
}

/// The ellipsoid's parameters of local coordinates: in s = (x / A, y / B,
/// z / C) the ellipsoid is the unit sphere, its longitude and latitude the
/// sphere's.
[[nodiscard]] bool EllipsoidMissed(const Quadric& q, const IVec3& l, const Box2& box)
{
    const I sx = l.X / I{q.Radius};
    const I sy = l.Y / I{q.SemiB};
    const I sz = l.Z / I{q.SemiC};
    return LatitudeMissed(sz, 1.0, box.Y) || SectorMissed(sx, sy, box.X);
}

/// Whether the points enclosed by `x` provably lie outside the implicit
/// side's requested box: the clip is conservative, keeping whatever it
/// cannot exclude (see Intersect).
[[nodiscard]] bool OutsideImplicitBox(const Roles& r, const IPoint3& x)
{
    const Box2& box = r.ImplicitBox;
    const IVec3 l = LocalPoint(r.Implicit, x);
    switch (r.Implicit.Kind) {
    case QuadricKind::Plane:
        return !Intersects(l.X.Value, box.X) || !Intersects(l.Y.Value, box.Y);
    case QuadricKind::Cylinder:
        return !Intersects(l.Z.Value, box.Y) || SectorMissed(l.X, l.Y, box.X);
    case QuadricKind::Cone:
        return ConeMissed(r.Implicit, l, box);
    case QuadricKind::Sphere:
        return LatitudeMissed(l.Z, r.Implicit.Radius, box.Y) || SectorMissed(l.X, l.Y, box.X);
    case QuadricKind::Torus:
        return TorusMissed(r.Implicit, l, box);
    case QuadricKind::Ellipsoid:
        return EllipsoidMissed(r.Implicit, l, box);
    }
    return false;
}

// --- Certified boxes and their arcs -----------------------------------------

/// Where an arc meets an edge of its box: the edge's line, u = Fixed when
/// Vertical and v = Fixed otherwise, the edge's extent along the line, the
/// crossing's place along it, the side of the line the box is on, and the
/// crossing's parameters.
struct Endpoint {
    bool Vertical;
    double Fixed;
    Interval Segment;
    double Along;
    int Side;
    Point2 UV;
};

/// An arc inside a certified box: its ends, the box, and whether it is the
/// graph of a function of u (else of v).
struct Arc {
    std::size_t From;
    std::size_t To;
    Interval U;
    Interval V;
    bool OverU;
};

/// f's gradient and Hessian over a box of an elementary carrier's
/// parameters, by the chain rule through the linear map L: f_uu =
/// L(S_u)^T H L(S_u) + grad F . L(S_uu), and so on.
struct SecondOrder {
    Interval Fu;
    Interval Fv;
    Interval Fuu;
    Interval Fuv;
    Interval Fvv;
};

/// SecondOrder over the box, the carrier elementary.
[[nodiscard]] SecondOrder SecondOrderOver(const Elementary& carrier, const Quadric& q,
                                          const Interval& u, const Interval& v)
{
    const IPoint2 uv{I{u}, I{v}};
    const Jet<I> jet = JetOver(carrier, uv);
    const std::array<IVec3, 3> second = std::visit(
        [&](const auto& g) {
            const auto w = Widened(g);
            return std::array<IVec3, 3>{Deriv(w, uv, 2, 0), Deriv(w, uv, 1, 1), Deriv(w, uv, 0, 2)};
        },
        carrier);
    const IVec3 l = LocalPoint(q, jet.Point);
    const IVec3 g = ImplicitGradient(q, l);
    const Symmetric3<I> h = ImplicitHessian(q, l);
    const IVec3 su = LocalDirection(q, jet.Su);
    const IVec3 sv = LocalDirection(q, jet.Sv);
    return {Dot(g, su).Value, Dot(g, sv).Value,
            (Quadratic(h, su, su) + Dot(g, LocalDirection(q, second[0]))).Value,
            (Quadratic(h, su, sv) + Dot(g, LocalDirection(q, second[1]))).Value,
            (Quadratic(h, sv, sv) + Dot(g, LocalDirection(q, second[2]))).Value};
}

/// f over a box by the expansion about a node: F + Fu du + Fv dv + (Huu
/// du^2 + 2 Huv du dv + Hvv dv^2) / 2, the Hessian over the box spanning
/// the centre and the box, du and dv from the centre's enclosure.
[[nodiscard]] Interval Expanded(const Roles& r, const NodeExpansion& n, const Interval& u,
                                const Interval& v)
{
    const SecondOrder h =
        SecondOrderOver(*r.Carrier.Analytic, r.Implicit, Hull(u, n.U), Hull(v, n.V));
    const Interval du = u - n.U;
    const Interval dv = v - n.V;
    const Interval quadratic =
        h.Fuu * Squared(du) + Interval{2.0} * h.Fuv * du * dv + h.Fvv * Squared(dv);
    return n.F + n.Fu * du + n.Fv * dv + Interval{0.5} * quadratic;
}

/// The node whose expansion stands in for f over the box, if any.
[[nodiscard]] const NodeExpansion* NodeNear(const Roles& r, const Interval& u, const Interval& v)
{
    for (const NodeExpansion& n : *r.Nodes) {
        if (Contains(n.Near.X, u) && Contains(n.Near.Y, v)) {
            return &n;
        }
    }
    return nullptr;
}

/// An enclosure of f over the box, sharpened near a node by its expansion.
[[nodiscard]] Interval Sharpened(const Roles& r, const Interval& u, const Interval& v,
                                 const Interval& value)
{
    const NodeExpansion* n = NodeNear(r, u, v);
    if (n == nullptr) {
        return value;
    }
    const Interval met = Intersection(value, Expanded(r, *n, u, v));
    return met.IsEmpty() ? value : met;
}

/// f's enclosure at a point, sharpened near a node.
[[nodiscard]] Interval ValueOf(const Roles& r, const Point2& uv)
{
    return Sharpened(r, Interval{uv.X}, Interval{uv.Y}, ValueAt(r.Carrier, r.Implicit, uv));
}

/// f's values over a box, its value sharpened near a node.
[[nodiscard]] BoxValues ValuesOf(const Roles& r, const Interval& u, const Interval& v)
{
    BoxValues values = ValuesOver(r.Carrier, r.Implicit, u, v);
    values.F = Sharpened(r, u, v, values.F);
    return values;
}

/// f's rounded value at a point; near a node, the middle of the
/// sharpened enclosure (Sharpened), whose sign rounding there does not
/// decide. Farther out the direct enclosure is the narrower and the
/// middle is f's value to its rounding, as it would be without the node.
[[nodiscard]] double NominalValue(const Roles& r, const Point2& uv,
                                  const Composite<double>* evaluated = nullptr)
{
    const Interval u{uv.X};
    const Interval v{uv.Y};
    if (NodeNear(r, u, v) != nullptr) {
        return Middle(ValueOf(r, uv));
    }
    return evaluated != nullptr ? evaluated->F : NominalAt(r.Carrier, r.Implicit, uv).F;
}

/// A contact proved over a box of the carrier's parameters: f is strictly
/// convex or concave over it and keeps one sign on its edges, so the box
/// holds at most one closed convex piece of the zero set around f's one
/// critical point, and nothing crosses its edges. Point, when the box
/// holds a zero, is the contact: the surfaces touch there within its
/// Bound, which covers how far the critical point and any loop round it
/// reach in space and how far the carrier's point is from the implicit
/// side, at most the pair tolerance.
struct Contact {
    Box2 Owned;
    std::optional<IntersectionPoint> Point;
    /// At a node, f about it, to sharpen its values near (NodeExpansion).
    std::optional<NodeExpansion> Expansion;
};

struct Trace {
    std::vector<Endpoint> Ends;
    std::vector<Arc> Arcs;
    std::vector<Contact> Contacts;
};

/// The certain signs of f at a box's corners, [i][j] at (u_i, v_j); a zero
/// where the enclosure holds zero.
using Corners = std::array<std::array<int, 2>, 2>;

[[nodiscard]] Corners CornerSigns(const Roles& r, const Interval& u, const Interval& v)
{
    Corners s{};
    for (int i = 0; i < 2; ++i) {
        for (int j = 0; j < 2; ++j) {
            const Point2 uv{i == 0 ? u.GetLower() : u.GetUpper(),
                            j == 0 ? v.GetLower() : v.GetUpper()};
            s[static_cast<std::size_t>(i)][static_cast<std::size_t>(j)] =
                CertainSign(ValueOf(r, uv));
        }
    }
    return s;
}

/// The parameters at a fraction s of the way along an edge from `from` to
/// `to`.
[[nodiscard]] Point2 Along(const Point2& from, const Point2& to, const double s)
{
    return {from.X + s * (to.X - from.X), from.Y + s * (to.Y - from.Y)};
}

/// The root of f on the edge from `from` to `to`, whose ends have the
/// certain signs given, which differ: bisection on f's rounded sign, to the
/// last bit.
[[nodiscard]] Point2 EdgeRoot(const Roles& r, const Point2& from, const Point2& to)
{
    const int fromSign = CertainSign(ValueOf(r, from));
    double lo = 0.0;
    double hi = 1.0;
    for (int step = 0; step < RootSteps; ++step) {
        const double m = 0.5 * (lo + hi);
        if (!(lo < m && m < hi)) {
            break;
        }
        const double value = NominalValue(r, Along(from, to, m));
        ((value < 0.0) == (fromSign < 0) ? lo : hi) = m;
    }
    return Along(from, to, 0.5 * (lo + hi));
}

/// What an edge along the graph's direction holds: no crossing, one, or
/// undecided. `fixedU` is the coordinate held fixed on the edge.
enum class EdgeHolds : std::uint8_t { None, One, Undecided };

[[nodiscard]] EdgeHolds AlongEdge(const Roles& r, const Interval& u, const Interval& v,
                                  const bool alongU, const int startSign, const int endSign)
{
    const BoxValues e = ValuesOf(r, u, v);
    if (!Contains(e.F, 0.0)) {
        return EdgeHolds::None;
    }
    if (!Contains(alongU ? e.Fu : e.Fv, 0.0)) {
        return startSign != endSign ? EdgeHolds::One : EdgeHolds::None;
    }
    return EdgeHolds::Undecided;
}

/// A crossing of a certified box's edge, before it joins the trace.
struct EdgeCrossing {
    double Key; ///< Its place along the graph's variable.
    Endpoint End;
};

[[nodiscard]] EdgeCrossing CrossingOn(const Roles& r, const Point2& from, const Point2& to,
                                      const bool vertical, const int side, const bool overU)
{
    const Point2 uv = EdgeRoot(r, from, to);
    const double fixed = vertical ? from.X : from.Y;
    const Interval segment =
        vertical ? Hull(Interval{from.Y}, Interval{to.Y}) : Hull(Interval{from.X}, Interval{to.X});
    const double along = vertical ? uv.Y : uv.X;
    return {overU ? uv.X : uv.Y, Endpoint{vertical, fixed, segment, along, side, uv}};
}

/// The box with its axes exchanged, so that one routine certifies a graph
/// over u and over v: Swap reads (u, v) as (v, u).
struct Frame2 {
    Interval Graph;  ///< The graph's variable.
    Interval Across; ///< The other.
    bool OverU;

    [[nodiscard]] Point2 At(const double g, const double a) const
    {
        return OverU ? Point2{g, a} : Point2{a, g};
    }
    [[nodiscard]] Interval U(const Interval& g, const Interval& a) const { return OverU ? g : a; }
    [[nodiscard]] Interval V(const Interval& g, const Interval& a) const { return OverU ? a : g; }
};

/// The crossings of a box over which the zero set is a graph over the
/// frame's graph variable: the two edges across it hold one crossing each
/// where their corners' signs differ, and the two along it one where f is
/// monotone and their corners' signs differ. Nothing when an edge along it
/// is undecided or a corner's sign is not certain.
[[nodiscard]] std::optional<std::vector<EdgeCrossing>>
GraphCrossings(const Roles& r, const Frame2& f, const Corners& c)
{
    // c[g][a] in the frame's own order.
    const auto sign = [&](const int g, const int a) {
        return f.OverU ? c[static_cast<std::size_t>(g)][static_cast<std::size_t>(a)]
                       : c[static_cast<std::size_t>(a)][static_cast<std::size_t>(g)];
    };
    std::vector<EdgeCrossing> crossings;
    const std::array<double, 2> g{f.Graph.GetLower(), f.Graph.GetUpper()};
    const std::array<double, 2> a{f.Across.GetLower(), f.Across.GetUpper()};
    for (int i = 0; i < 2; ++i) {
        // The edge across the graph at g[i]: monotone, by the box's partial.
        if (sign(i, 0) != sign(i, 1)) {
            crossings.push_back(CrossingOn(r, f.At(g[static_cast<std::size_t>(i)], a[0]),
                                           f.At(g[static_cast<std::size_t>(i)], a[1]), f.OverU,
                                           i == 0 ? 1 : -1, f.OverU));
        }
        // The edge along the graph at a[i].
        const Interval fixed{a[static_cast<std::size_t>(i)]};
        const EdgeHolds holds =
            AlongEdge(r, f.U(f.Graph, fixed), f.V(f.Graph, fixed), f.OverU, sign(0, i), sign(1, i));
        if (holds == EdgeHolds::Undecided) {
            return std::nullopt;
        }
        if (holds == EdgeHolds::One) {
            crossings.push_back(CrossingOn(r, f.At(g[0], a[static_cast<std::size_t>(i)]),
                                           f.At(g[1], a[static_cast<std::size_t>(i)]), !f.OverU,
                                           i == 0 ? 1 : -1, f.OverU));
        }
    }
    return crossings;
}

/// The arcs of a certified box, joined to the trace: its crossings in order
/// along the graph's variable pair up, since the graph exists exactly
/// between consecutive ones.
[[nodiscard]] bool AddArcs(Trace& trace, std::vector<EdgeCrossing> crossings, const Interval& u,
                           const Interval& v, const bool overU)
{
    if (crossings.size() % 2 != 0) {
        return false;
    }
    std::ranges::sort(crossings, {}, &EdgeCrossing::Key);
    for (std::size_t k = 0; k < crossings.size(); k += 2) {
        const std::size_t from = trace.Ends.size();
        trace.Ends.push_back(crossings[k].End);
        trace.Ends.push_back(crossings[k + 1].End);
        trace.Arcs.push_back({from, from + 1, u, v, overU});
    }
    return true;
}

/// The largest magnitude in an interval.
[[nodiscard]] double Magnitude(const Interval& i)
{
    return std::max(std::abs(i.GetLower()), std::abs(i.GetUpper()));
}

/// Whether a graph over u would run across the box within a small part of
/// its range of u, f_v being small beside f_u: a ruling along v all but
/// exactly. Its points would then not be told apart by u in doubles.
[[nodiscard]] bool SteepOverU(const BoxValues& values, const Interval& u, const Interval& v)
{
    constexpr double Steep = 0x1p10;
    return Magnitude(values.Fv) * Extent(v) * Steep < Magnitude(values.Fu) * Extent(u);
}

/// Tries to certify the box: a graph over u where f_v keeps its sign, over
/// v where f_u does. True when its arcs, if any, joined the trace.
[[nodiscard]] bool CertifyBox(const Roles& r, Trace& trace, const BoxValues& values,
                              const Interval& u, const Interval& v)
{
    const Corners corners = CornerSigns(r, u, v);
    const bool certain =
        std::ranges::all_of(corners, [](const auto& row) { return row[0] != 0 && row[1] != 0; });
    if (!certain) {
        return false;
    }
    const bool steep = SteepOverU(values, u, v);
    for (const bool overU : {!steep, steep}) {
        if (Contains(overU ? values.Fv : values.Fu, 0.0)) {
            continue;
        }
        const Frame2 frame{overU ? u : v, overU ? v : u, overU};
        std::optional<std::vector<EdgeCrossing>> crossings = GraphCrossings(r, frame, corners);
        if (crossings && AddArcs(trace, std::move(*crossings), u, v, overU)) {
            return true;
        }
    }
    return false;
}

// --- Isolated contacts --------------------------------------------------------

/// The cells deeper than this that still fail to certify are tried as an
/// isolated contact (ProveContact) before they are split again.
constexpr int ContactDepth = 20;

/// An interval's middle, for Newton's steps.
[[nodiscard]] double MidOf(const Interval& i)
{
    return 0.5 * (i.GetLower() + i.GetUpper());
}

/// A critical point of f near `from`, by Newton's method on f's gradient:
/// only a place to centre a proof (ContactIn), never a decision.
[[nodiscard]] std::optional<Point2> CriticalNear(const Elementary& carrier, const Quadric& q,
                                                 Point2 x)
{
    double last = std::numeric_limits<double>::infinity();
    for (int k = 0; k < 40; ++k) {
        const SecondOrder s = SecondOrderOver(carrier, q, Interval{x.X}, Interval{x.Y});
        const double a = MidOf(s.Fuu);
        const double b = MidOf(s.Fuv);
        const double c = MidOf(s.Fvv);
        const double det = a * c - b * b;
        if (!(std::abs(det) > 0.0) || !std::isfinite(det)) {
            return std::nullopt;
        }
        const double gu = MidOf(s.Fu);
        const double gv = MidOf(s.Fv);
        const Vec2 step{(c * gu - b * gv) / det, (a * gv - b * gu) / det};
        x = Point2{x.X - step.X, x.Y - step.Y};
        last = std::hypot(step.X, step.Y);
        if (last <= 0x1p-50 * std::max(1.0, std::hypot(x.X, x.Y))) {
            return x;
        }
    }
    // Far out, or at a large scale, the steps stall at the rounding of
    // f's gradient, a few units in the last place of its terms over the
    // Hessian; the last iterate is as good a centre as any there.
    if (last <= 0x1p-30 * std::max(1.0, std::hypot(x.X, x.Y))) {
        return x;
    }
    return std::nullopt;
}

/// Whether the parameters of a point on the implicit side lie in its box:
/// an angle up to whole turns, a length as it is.
[[nodiscard]] bool InImplicitBox(const Roles& r, const Point2& uv)
{
    const auto in = [](const double x, const Interval& range, const bool angle) {
        if (!range.IsBounded() || (angle && Extent(range) >= CirclePeriod)) {
            return true;
        }
        if (!angle) {
            return Contains(range, x);
        }
        const double k = std::floor((x - range.GetLower()) / CirclePeriod);
        return x - k * CirclePeriod <= range.GetUpper();
    };
    const bool plane = r.Implicit.Kind == QuadricKind::Plane;
    return in(uv.X, r.ImplicitBox.X, !plane) &&
           in(uv.Y, r.ImplicitBox.Y, r.Implicit.Kind == QuadricKind::Torus);
}

/// The bounds a definite Hessian gives over the box: the least eigenvalue
/// of s H, s the sign that makes it positive, from det / trace, which is
/// at most the least eigenvalue of a positive definite 2 x 2 matrix.
[[nodiscard]] std::optional<std::pair<int, double>> Convexity(const SecondOrder& s)
{
    const int sign = CertainSign(s.Fuu);
    const Interval det = s.Fuu * s.Fvv - s.Fuv * s.Fuv;
    if (sign == 0 || !(det.GetLower() > 0.0)) {
        return std::nullopt;
    }
    const double trace = Magnitude(s.Fuu + s.Fvv);
    return std::pair{sign, (det / Interval{trace}).GetLower()};
}

/// Refine an enclosure of a mathematically nonnegative expression before
/// taking its square root. Outward rounding can put its lower bound below
/// zero even when the exact expression is a sum of squares or a product
/// and quotient of nonnegative quantities (with positive denominator).
[[nodiscard]] Interval NonnegativeSqrt(const Interval& x)
{
    return Sqrt(Intersection(x, Interval{0.0, std::numeric_limits<double>::infinity()}));
}

/// The largest length of an enclosed vector, rounded outward.
[[nodiscard]] double LengthBound(const IVec3& w)
{
    const Interval squares = Squared(Interval{Magnitude(w.X.Value)}) +
                             Squared(Interval{Magnitude(w.Y.Value)}) +
                             Squared(Interval{Magnitude(w.Z.Value)});
    return NonnegativeSqrt(squares).GetUpper();
}

/// The largest distance from x to a point of the enclosure p, rounded
/// outward.
[[nodiscard]] double DistanceBound(const IPoint3& p, const Point3& x)
{
    return LengthBound(IVec3{p.X - I{x.X}, p.Y - I{x.Y}, p.Z - I{x.Z}});
}

/// How far, in each parameter, the zeros of a strictly convex s f over the
/// box lie from c: f(x) - f* is half (x - x*)^T H (x - x*) for an average
/// H of the box's Hessians, so where it is at most depth, |x_u - x*_u| is
/// at most sqrt(2 depth H_vv / det H); and x* - c is H^-1 times f's
/// gradient at c, for another such H. Both bounded over the box.
[[nodiscard]] std::pair<double, double> ZeroReach(const SecondOrder& over, const SecondOrder& at,
                                                  const double depth)
{
    // Over intervals, so that each bound is rounded outward.
    const Interval det{(over.Fuu * over.Fvv - over.Fuv * over.Fuv).GetLower()};
    const Interval gu{Magnitude(at.Fu)};
    const Interval gv{Magnitude(at.Fv)};
    const Interval huu{Magnitude(over.Fuu)};
    const Interval hvv{Magnitude(over.Fvv)};
    const Interval huv{Magnitude(over.Fuv)};
    const Interval twice = Interval{2.0} * Interval{depth};
    const Interval reachU = (hvv * gu + huv * gv) / det + NonnegativeSqrt(twice * hvv / det);
    const Interval reachV = (huu * gv + huv * gu) / det + NonnegativeSqrt(twice * huu / det);
    return {reachU.GetUpper(), reachV.GetUpper()};
}

// --- An exact centre for a contact's proof ---------------------------------

/// A real number exactly, as a sum of doubles (Stereon.Robust).
using Exact = DynamicExpansion;

/// A vector of exact numbers.
struct ExactVec {
    Exact X;
    Exact Y;
    Exact Z;
};

/// a b, exactly.
[[nodiscard]] Exact Times(const Exact& a, const Exact& b)
{
    return Product(a, b);
}

/// a b for a double b, exactly.
[[nodiscard]] Exact Times(const Exact& a, const double b)
{
    return Scaled(a, b);
}

/// a + b, exactly.
[[nodiscard]] ExactVec Plus(const ExactVec& a, const ExactVec& b)
{
    return {Sum(a.X, b.X), Sum(a.Y, b.Y), Sum(a.Z, b.Z)};
}

/// The double vector v times the exact number k.
[[nodiscard]] ExactVec Along(const Vec3& v, const Exact& k)
{
    return {Times(k, v.X), Times(k, v.Y), Times(k, v.Z)};
}

/// The double point p times the exact number k.
[[nodiscard]] ExactVec AlongPoint(const Point3& p, const Exact& k)
{
    return Along(p - Point3{}, k);
}

/// x . v for a double vector v.
[[nodiscard]] Exact DotWith(const ExactVec& x, const Vec3& v)
{
    return Sum(Sum(Times(x.X, v.X), Times(x.Y, v.Y)), Times(x.Z, v.Z));
}

/// x . x.
[[nodiscard]] Exact Squared(const ExactVec& x)
{
    return Sum(Sum(Times(x.X, x.X), Times(x.Y, x.Y)), Times(x.Z, x.Z));
}

/// The exact cross product of two double vectors, as the geometry
/// templates' FrameAxis has it (no normalisation), flipped for a
/// left-handed frame.
[[nodiscard]] ExactVec ExactAxis(const Vec3& x, const Vec3& y, const bool rightHanded)
{
    const auto component = [](const double a, const double b, const double c, const double d) {
        return Difference(Exact{TwoProduct(a, b)}, Exact{TwoProduct(c, d)});
    };
    ExactVec z{component(x.Y, y.Z, x.Z, y.Y), component(x.Z, y.X, x.X, y.Z),
               component(x.X, y.Y, x.Y, y.X)};
    if (!rightHanded) {
        z = {Negated(z.X), Negated(z.Y), Negated(z.Z)};
    }
    return z;
}

/// An exact number enclosed: its components summed over intervals.
[[nodiscard]] Interval Enclose(const Exact& e)
{
    Interval sum{0.0};
    for (const double c : e.GetComponents()) {
        sum = sum + Interval{c};
    }
    return sum;
}

/// An angle as exact cos and sin over a common positive denominator, and
/// an enclosure of the angle: (C, S, D) with cos a = C / D and sin a =
/// S / D, from the double t = tan(a / 2) (C = 1 - t^2, S = 2 t, D = 1 +
/// t^2), or from t = cot(a / 2) where the half angle is nearer a quarter
/// turn (C = t^2 - 1). The angle a is whichever one t names near the
/// double `angle`: Range holds it, proved by the monotony of tan (or
/// cot) between Range's ends.
struct ExactAngle {
    Exact Cos;
    Exact Sin;
    Exact Denominator;
    Interval Range;
};

/// Whether t = tan(a / 2) (or cot(a / 2), byTan false) for some a in
/// [low, high]: cos (sin) of the half angles keeps its sign over the range,
/// so tan (cot) is continuous and monotone there, and its enclosures at
/// the ends bracket t.
[[nodiscard]] bool Brackets(const double t, const bool byTan, const double low, const double high)
{
    const I halfRange{Interval{0.5 * low, 0.5 * high}};
    const Interval across = (byTan ? Cos(halfRange) : Sin(halfRange)).Value;
    if (Contains(across, 0.0)) {
        return false;
    }
    const auto ratio = [&](const double a) {
        const I h{0.5 * a};
        return byTan ? (Sin(h) / Cos(h)).Value : (Cos(h) / Sin(h)).Value;
    };
    const Interval atLow = ratio(low);
    const Interval atHigh = ratio(high);
    // tan increases with the angle, cot decreases.
    return byTan ? atLow.GetUpper() <= t && t <= atHigh.GetLower()
                 : atHigh.GetUpper() <= t && t <= atLow.GetLower();
}

/// The ExactAngle near `angle`; nothing when the enclosure cannot be
/// proved, a few units in the last place wide.
[[nodiscard]] std::optional<ExactAngle> ExactAngleNear(const double angle)
{
    const double half = 0.5 * angle;
    const bool byTan = std::abs(std::cos(half)) >= std::abs(std::sin(half));
    const double t = byTan ? std::tan(half) : std::cos(half) / std::sin(half);
    if (!std::isfinite(t)) {
        return std::nullopt;
    }
    const double reach = 64.0 * std::max(std::abs(angle), 1.0) * 0x1p-52;
    const double low = angle - reach;
    const double high = angle + reach;
    if (!Brackets(t, byTan, low, high)) {
        return std::nullopt;
    }
    const Exact one{1.0};
    const Exact square{TwoProduct(t, t)};
    const Exact cosine = byTan ? Difference(one, square) : Difference(square, one);
    return ExactAngle{cosine, Exact{2.0 * t}, Sum(one, square), Interval{low, high}};
}

/// The carrier's point at an exact parameter, homogeneous: S = N / W,
/// with the enclosures of the parameter. Nothing for a cone, whose semi-
/// angle enters through a rounded sine, or where an angle cannot be
/// enclosed.
struct ExactCarrierPoint {
    ExactVec N;
    Exact W;
    Interval U;
    Interval V;
};

/// k times the exact vector v.
[[nodiscard]] ExactVec Scaled3(const ExactVec& v, const Exact& k)
{
    return {Times(v.X, k), Times(v.Y, k), Times(v.Z, k)};
}

/// A cylinder's point at the exact angle u and the height v.
[[nodiscard]] ExactCarrierPoint ExactCylinderPoint(const Cylinder& g, const ExactAngle& u,
                                                   const double v)
{
    const ExactVec axis = ExactAxis(g.XAxis, g.YAxis, g.RightHanded);
    const ExactVec n = Plus(
        AlongPoint(g.Origin, u.Denominator),
        Plus(Along(g.XAxis, Times(u.Cos, g.Radius)),
             Plus(Along(g.YAxis, Times(u.Sin, g.Radius)), Scaled3(axis, Times(u.Denominator, v)))));
    return ExactCarrierPoint{n, u.Denominator, u.Range, Interval{v}};
}

/// A sphere, an ellipsoid or a torus as one form: Centre + k(v) (cos u
/// SX X + sin u SY Y) + SZ sin v axis, k(v) = cos v, or R + r cos v for a
/// torus (SX = SY = 1, SZ = r).
struct RoundShape {
    Point3 Centre;
    Vec3 X;
    Vec3 Y;
    bool RightHanded;
    double SX;
    double SY;
    double SZ;
    double Major; // The torus's R; zero otherwise.
};

/// The RoundShape of a sphere, an ellipsoid or a torus; nothing otherwise.
[[nodiscard]] std::optional<RoundShape> RoundShapeOf(const Elementary& carrier)
{
    if (const Sphere* s = std::get_if<Sphere>(&carrier)) {
        return RoundShape{s->Center, s->XAxis,  s->YAxis,  s->RightHanded,
                          s->Radius, s->Radius, s->Radius, 0.0};
    }
    if (const Ellipsoid* e = std::get_if<Ellipsoid>(&carrier)) {
        return RoundShape{e->Center, e->XAxis, e->YAxis, e->RightHanded, e->A, e->B, e->C, 0.0};
    }
    if (const Torus* t = std::get_if<Torus>(&carrier)) {
        return RoundShape{t->Center, t->XAxis, t->YAxis,       t->RightHanded,
                          1.0,       1.0,      t->MinorRadius, t->MajorRadius};
    }
    return std::nullopt;
}

/// The RoundShape's point at the exact angles u and v, over the common
/// denominator W_u W_v.
[[nodiscard]] ExactCarrierPoint ExactRoundPoint(const RoundShape& f, const ExactAngle& u,
                                                const ExactAngle& v)
{
    const Exact w = Times(u.Denominator, v.Denominator);
    // k(v) times the v denominator.
    const Exact k = f.Major == 0.0 ? v.Cos : Sum(Times(v.Denominator, f.Major), Times(v.Cos, f.SZ));
    const ExactVec radial =
        Plus(Along(f.X, Times(Times(u.Cos, f.SX), k)), Along(f.Y, Times(Times(u.Sin, f.SY), k)));
    const ExactVec axis = ExactAxis(f.X, f.Y, f.RightHanded);
    const ExactVec n = Plus(AlongPoint(f.Centre, w),
                            Plus(radial, Scaled3(axis, Times(Times(v.Sin, u.Denominator), f.SZ))));
    return ExactCarrierPoint{n, w, u.Range, v.Range};
}

/// The carrier's point at the exact parameter near c: a plane's at c
/// itself, the others' at the exact angles near c's (ExactAngleNear).
[[nodiscard]] std::optional<ExactCarrierPoint> ExactPointOf(const Elementary& carrier,
                                                            const Point2& c)
{
    if (const Plane* p = std::get_if<Plane>(&carrier)) {
        const Exact one{1.0};
        const ExactVec n = Plus(AlongPoint(p->Origin, one),
                                Plus(Along(p->XAxis, Exact{c.X}), Along(p->YAxis, Exact{c.Y})));
        return ExactCarrierPoint{n, one, Interval{c.X}, Interval{c.Y}};
    }
    const std::optional<ExactAngle> u = ExactAngleNear(c.X);
    if (!u) {
        return std::nullopt;
    }
    if (const Cylinder* g = std::get_if<Cylinder>(&carrier)) {
        return ExactCylinderPoint(*g, *u, c.Y);
    }
    const std::optional<RoundShape> round = RoundShapeOf(carrier);
    const std::optional<ExactAngle> v = ExactAngleNear(c.Y);
    if (!round || !v) {
        return std::nullopt;
    }
    return ExactRoundPoint(*round, *u, *v);
}

/// F at the carrier's exact point, enclosed: F homogeneous of its degree k
/// in (W l, W), computed exactly, then divided by W^k over intervals; the
/// implicit side's frame and lengths are the doubles F is defined by
/// (Implicit.hpp). Nothing for a cone, whose F has its semi-angle's
/// rounded cosine.
[[nodiscard]] std::optional<Interval> ExactValueOf(const Quadric& q, const ExactCarrierPoint& x)
{
    const ExactVec shifted = Plus(x.N, AlongPoint(q.Origin, Negated(x.W)));
    const ExactVec l{DotWith(shifted, q.XAxis), DotWith(shifted, q.YAxis),
                     DotWith(shifted, q.Axis)};
    const Exact rho2 = Sum(Times(l.X, l.X), Times(l.Y, l.Y));
    const Exact w2 = Times(x.W, x.W);
    const Interval w = Enclose(x.W);
    const Interval wSquared = w * w;
    const Exact r2{TwoProduct(q.Radius, q.Radius)};
    switch (q.Kind) {
    case QuadricKind::Plane:
        return Enclose(l.Z) / w;
    case QuadricKind::Cylinder:
        return Enclose(Difference(rho2, Times(w2, r2))) / wSquared;
    case QuadricKind::Sphere:
        return Enclose(Difference(Squared(l), Times(w2, r2))) / wSquared;
    case QuadricKind::Torus: {
        const Exact big2{TwoProduct(q.Major, q.Major)};
        const Exact k = Sum(Squared(l), Times(w2, Difference(big2, r2)));
        const Exact value = Difference(Times(k, k), Times(Times(Times(w2, rho2), big2), 4.0));
        return Enclose(value) / (wSquared * wSquared);
    }
    case QuadricKind::Ellipsoid: {
        const Exact bc{TwoProduct(q.SemiB, q.SemiC)};
        const Exact ac{TwoProduct(q.Radius, q.SemiC)};
        const Exact ab{TwoProduct(q.Radius, q.SemiB)};
        const Exact p = Times(bc, l.X);
        const Exact m = Times(ac, l.Y);
        const Exact h = Times(ab, l.Z);
        const Exact abcw = Times(Times(ab, q.SemiC), x.W);
        const Exact value =
            Difference(Sum(Sum(Times(p, p), Times(m, m)), Times(h, h)), Times(abcw, abcw));
        return Enclose(value) / wSquared;
    }
    case QuadricKind::Cone:
        return std::nullopt;
    }
    return std::nullopt;
}

/// The centre of a contact's proof (ContactIn): a parameter the carrier's
/// point is exact at, enclosed, f there enclosed from the exact F, and the
/// point rounded with its rounding.
struct Centre {
    Interval U;
    Interval V;
    Interval F;
    Point3 Position;
    double Rounding;
};

/// The exact Centre near c; nothing where it cannot be had (a cone, an
/// angle not enclosed), and the proof falls back on f over intervals.
[[nodiscard]] std::optional<Centre> ExactCentre(const Elementary& carrier, const Quadric& q,
                                                const Point2& c)
{
    const std::optional<ExactCarrierPoint> x = ExactPointOf(carrier, c);
    if (!x) {
        return std::nullopt;
    }
    const std::optional<Interval> f = ExactValueOf(q, *x);
    if (!f) {
        return std::nullopt;
    }
    const Interval w = Enclose(x->W);
    const Interval px = Enclose(x->N.X) / w;
    const Interval py = Enclose(x->N.Y) / w;
    const Interval pz = Enclose(x->N.Z) / w;
    const Point3 at{Middle(px), Middle(py), Middle(pz)};
    const double rounding =
        NonnegativeSqrt(Squared(Interval{Extent(px)}) + Squared(Interval{Extent(py)}) +
                        Squared(Interval{Extent(pz)}))
            .GetUpper();
    return Centre{x->U, x->V, *f, at, rounding};
}

/// The centre at c itself, where no exact one is had: f there over
/// intervals, the point S(c) rounded, its rounding bounded from an
/// enclosure of S(c).
[[nodiscard]] Centre RoundedCentre(const Roles& r, const Point2& c)
{
    const Point3 at = PointAt(*r.Carrier.Analytic, c);
    const double rounding =
        DistanceBound(JetOver(*r.Carrier.Analytic, IPoint2{I{c.X}, I{c.Y}}).Point, at);
    return Centre{Interval{c.X}, Interval{c.Y}, ValueAt(r.Carrier, r.Implicit, c), at, rounding};
}

/// A contact representative must belong to the searched carrier chart.
/// A full periodic direction admits equivalent representatives; a trimmed
/// direction does not admit a point outside its requested interval.
[[nodiscard]] bool ContactInSearch(const Roles& r, const Interval& u, const Interval& v)
{
    const Elementary& carrier = *r.Carrier.Analytic;
    const bool fullU =
        !std::holds_alternative<Plane>(carrier) && Extent(r.Search.X) >= CirclePeriod;
    const bool fullV = std::holds_alternative<Torus>(carrier) && Extent(r.Search.Y) >= CirclePeriod;
    return (fullU || Contains(r.Search.X, u)) && (fullV || Contains(r.Search.Y, v));
}

/// What a square proves once nothing crosses its edges (ContactIn): with
/// no zero (least > 0), a miss, or a declared contact where the surfaces
/// come within the tolerance at the centre, the gap there nonzero only by
/// the rounding of the input (ADR-0029, as the closed forms declare one);
/// otherwise the contact, when every zero lies within the tolerance in
/// space (ZeroReach). Nothing when the reach is too long.
[[nodiscard]] std::optional<Contact> PieceIn(const Roles& r, const Point2& c, const Box2& owned,
                                             const Centre& centre, const SecondOrder& over,
                                             const SecondOrder& at, const double least,
                                             const double tolerance)
{
    // The gap: an upper bound of the distance from the published point to
    // an enclosure of the implicit side's point, plus the point's own
    // rounding, summed outward.
    const Point2 onImplicit = ProjectOnto(r.ImplicitGeometry, centre.Position);
    const IPoint2 implicitAt{I{onImplicit.X}, I{onImplicit.Y}};
    const double gap =
        (Interval{DistanceBound(JetOver(r.ImplicitGeometry, implicitAt).Point, centre.Position)} +
         Interval{centre.Rounding})
            .GetUpper();
    const bool inBox = InImplicitBox(r, onImplicit);
    if (!ContactInSearch(r, Hull(centre.U, Interval{c.X}), Hull(centre.V, Interval{c.Y}))) {
        return std::nullopt;
    }
    if (least > 0.0) {
        if (gap <= tolerance && inBox) {
            return Contact{owned, IntersectionPoint{centre.Position, c, onImplicit, gap},
                           std::nullopt};
        }
        return Contact{owned, std::nullopt, std::nullopt};
    }
    const auto [du, dv] = ZeroReach(over, at, -least);
    const Jet<I> speeds = JetOver(*r.Carrier.Analytic, IPoint2{I{owned.X}, I{owned.Y}});
    const double bound = (Interval{du} * Interval{LengthBound(speeds.Su)} +
                          Interval{dv} * Interval{LengthBound(speeds.Sv)} + Interval{gap})
                             .GetUpper();
    if (!(bound <= tolerance) || !inBox) {
        return std::nullopt;
    }
    return Contact{owned, IntersectionPoint{centre.Position, c, onImplicit, bound}, std::nullopt};
}

/// The contact in the square of half-width eps about c, or nothing when
/// the square proves none of it (ProveContact tries a smaller one). The
/// proof is centred on `centre`: the exact one near c where there is one,
/// f there enclosed to its own rounding rather than to the rounding of the
/// terms that cancel in it; otherwise c, f there over intervals.
[[nodiscard]] std::optional<Contact> ContactIn(const Roles& r, const Point2& c, const double eps,
                                               const double tolerance, const Centre& centre)
{
    const Elementary& carrier = *r.Carrier.Analytic;
    const Interval u = Around(c.X, eps);
    const Interval v = Around(c.Y, eps);
    const SecondOrder over = SecondOrderOver(carrier, r.Implicit, u, v);
    const std::optional<std::pair<int, double>> convex = Convexity(over);
    if (!convex || !(convex->second > 0.0)) {
        return std::nullopt;
    }
    const auto [sign, lambda] = *convex;
    // At the centre: f, and its gradient's length, as s f sees them, and
    // how far the centre may be from c.
    const SecondOrder at = SecondOrderOver(carrier, r.Implicit, centre.U, centre.V);
    const Interval f = Interval{static_cast<double>(sign)} * centre.F;
    const Interval slope =
        NonnegativeSqrt(Squared(Interval{Magnitude(at.Fu)}) + Squared(Interval{Magnitude(at.Fv)}));
    const Interval off = NonnegativeSqrt(Squared(Interval{Magnitude(centre.U - Interval{c.X})}) +
                                         Squared(Interval{Magnitude(centre.V - Interval{c.Y})}));
    // The minimum of s f lies within slope / lambda of the centre, and is
    // at least f(centre) - slope^2 / (2 lambda) (strong convexity); over
    // intervals, so that each bound is rounded outward.
    const Interval lam{lambda};
    const double reach = (slope / lam + off).GetUpper();
    if (!(reach < 0.5 * eps)) {
        return std::nullopt;
    }
    const double least =
        (Interval{f.GetLower()} - Squared(slope) / (Interval{2.0} * lam)).GetLower();
    const Interval edge{(Interval{eps} - Interval{reach}).GetLower()};
    if (!((Interval{least} + Interval{0.5} * lam * Squared(edge)).GetLower() > 0.0)) {
        return std::nullopt; // The zero set may reach the edges: the trace's own.
    }
    const Box2 owned{u, v};
    if (OutsideImplicitBox(r, JetOver(r.Carrier, IPoint2{I{u}, I{v}}).Point)) {
        return Contact{owned, std::nullopt, std::nullopt};
    }
    return PieceIn(r, c, owned, centre, over, at, least, tolerance);
}

/// How far about a node's box, in its widths, f's values come from the
/// expansion about the node (NodeExpansion).
constexpr double NodeReach = 1024.0;

/// A node: f's Hessian over a box about c is indefinite, every matrix in
/// it of negative determinant, so f's gradient is one to one there and f
/// has one critical point x*, a saddle, within H^-1 times the gradient at
/// the centre, well inside the box. Near a saddle the zero set is two
/// branches crossing, where f(x*) = 0, or two arcs a gap apart. The box is
/// a node when f(x*), enclosed from the exact value at the centre as f(c')
/// + g.d + d^T H d / 2 with d = x* - c', may be zero: the exact
/// arithmetic of the centre leaves no gap the doubles could show. A saddle
/// value of certain sign is two arcs, which this does not construct: the
/// trace refuses, as before. The box is as long in each parameter as the
/// carrier's speed allows, `t` in space either way; when all of it lies
/// within half the tolerance of the centre, the centre within it of the
/// implicit side, the box is owned: the branches traced outside end on its
/// edges, within the tolerance of one another, and are joined there. A
/// candidate event (ADR-0054), not certified as one.
[[nodiscard]] std::optional<Contact> NodeIn(const Roles& r, const Point2& c, const double t,
                                            const double tolerance, const Centre& centre)
{
    const Elementary& carrier = *r.Carrier.Analytic;
    const Jet<double> jet = JetAt(carrier, c);
    const double lu = Length(jet.Su);
    const double lv = Length(jet.Sv);
    if (!(lu > 0.0 && lv > 0.0)) {
        return std::nullopt; // A pole of the carrier's chart.
    }
    const Interval u = Around(c.X, t / lu);
    const Interval v = Around(c.Y, t / lv);
    const SecondOrder over = SecondOrderOver(carrier, r.Implicit, u, v);
    const Interval det = over.Fuu * over.Fvv - over.Fuv * over.Fuv;
    if (!(det.GetUpper() < 0.0)) {
        return std::nullopt;
    }
    const SecondOrder at = SecondOrderOver(carrier, r.Implicit, centre.U, centre.V);
    // Over intervals, so that each bound is rounded outward.
    const Interval least{-det.GetUpper()};
    const Interval gu{Magnitude(at.Fu)};
    const Interval gv{Magnitude(at.Fv)};
    const Interval huu{Magnitude(over.Fuu)};
    const Interval hvv{Magnitude(over.Fvv)};
    const Interval huv{Magnitude(over.Fuv)};
    const Interval shiftU = (hvv * gu + huv * gv) / least;
    const Interval shiftV = (huu * gv + huv * gu) / least;
    const Interval offU{Magnitude(centre.U - Interval{c.X})};
    const Interval offV{Magnitude(centre.V - Interval{c.Y})};
    const Interval quarter{0.25};
    if (!((shiftU + offU).GetUpper() < (quarter * Interval{Extent(u)}).GetLower() &&
          (shiftV + offV).GetUpper() < (quarter * Interval{Extent(v)}).GetLower())) {
        return std::nullopt;
    }
    const double spread =
        (shiftU * gu + shiftV * gv +
         Interval{0.5} * (huu * Squared(shiftU) + Interval{2.0} * huv * shiftU * shiftV +
                          hvv * Squared(shiftV)))
            .GetUpper();
    if (!Contains(centre.F + Interval{-spread, spread}, 0.0)) {
        return std::nullopt;
    }
    // The gap and the box's reach in space, each bounded outward.
    const Point3& x = centre.Position;
    const Point2 onImplicit = ProjectOnto(r.ImplicitGeometry, x);
    const IPoint2 implicitAt{I{onImplicit.X}, I{onImplicit.Y}};
    const Interval gap{DistanceBound(JetOver(r.ImplicitGeometry, implicitAt).Point, x)};
    const Jet<I> speeds = JetOver(carrier, IPoint2{I{u}, I{v}});
    const Interval reach = Interval{0.5} * (Interval{Extent(u)} * Interval{LengthBound(speeds.Su)} +
                                            Interval{Extent(v)} * Interval{LengthBound(speeds.Sv)});
    if (!((reach + gap + Interval{centre.Rounding}).GetUpper() <= 0.5 * tolerance)) {
        return std::nullopt;
    }
    const Box2 near{Inflated(u, NodeReach * Extent(u)), Inflated(v, NodeReach * Extent(v))};
    return Contact{Box2{u, v}, std::nullopt,
                   NodeExpansion{centre.U, centre.V, centre.F, at.Fu, at.Fv, near}};
}

/// The largest node box about c (NodeIn): lengths in space from a quarter
/// of the tolerance down by halves.
[[nodiscard]] std::optional<Contact> ProveNode(const Roles& r, const Point2& c,
                                               const double tolerance, const Centre& centre)
{
    for (double t = 0.25 * tolerance; t >= tolerance * 0x1p-30; t *= 0.5) {
        if (std::optional<Contact> node = NodeIn(r, c, t, tolerance, centre)) {
            return node;
        }
    }
    return std::nullopt;
}

/// An isolated contact or a proved miss about the critical point nearest
/// the cell: squares about it from a sixty-fourth of the search box down to
/// 2^-40 of it, the first that proves one (ContactIn), else a node there
/// (ProveNode). Nothing for a B-spline carrier, a cell with no critical
/// point near, or one neither resolves: a saddle whose value has a sign, a
/// tangency along a curve, a contact of higher order, which the subdivision
/// then refuses (Unresolved).
[[nodiscard]] std::optional<Contact> ProveContact(const Roles& r, const Interval& u,
                                                  const Interval& v)
{
    if (!r.Carrier.Analytic) {
        return std::nullopt;
    }
    const std::optional<Point2> c =
        CriticalNear(*r.Carrier.Analytic, r.Implicit, Point2{Middle(u), Middle(v)});
    // Anywhere in the search box: a cell beside a contact's square, too
    // near the critical point to certify, finds the same point and splits
    // on until it lies inside or outside the square (AddContact).
    if (!c || !Contains(Inflated(r.Search.X, Extent(r.Search.X)), c->X) ||
        !Contains(Inflated(r.Search.Y, Extent(r.Search.Y)), c->Y)) {
        return std::nullopt;
    }
    const double span = std::max(Extent(r.Search.X), Extent(r.Search.Y));
    // The exact centre near c, or c itself with f there over intervals.
    const Centre centre =
        ExactCentre(*r.Carrier.Analytic, r.Implicit, *c).value_or(RoundedCentre(r, *c));
    for (double eps = span * 0x1p-6; eps >= span * 0x1p-40; eps *= 0.25) {
        if (std::optional<Contact> contact = ContactIn(r, *c, eps, r.Tolerance, centre)) {
            return contact;
        }
    }
    return ProveNode(r, *c, r.Tolerance, centre);
}

/// Whether the cell lies in a box a contact owns.
[[nodiscard]] bool Owned(const Trace& t, const Interval& u, const Interval& v)
{
    return std::ranges::any_of(t.Contacts, [&](const Contact& c) {
        return Contains(c.Owned.X, u) && Contains(c.Owned.Y, v);
    });
}

// --- The subdivision ----------------------------------------------------------

struct Cell {
    Interval U;
    Interval V;
    int Depth;
};

/// The longer side in space, by the carrier's speeds at the middle.
[[nodiscard]] bool SplitAlongU(const Roles& r, const Cell& cell)
{
    const Point2 mid{Middle(cell.U), Middle(cell.V)};
    const Jet<double> jet = JetAt(r.Carrier, mid);
    const double alongU = Extent(cell.U) * std::max(Length(jet.Su), 0x1p-30);
    const double alongV = Extent(cell.V) * std::max(Length(jet.Sv), 0x1p-30);
    return alongU >= alongV;
}

/// The two halves of a cell, a little off its middle.
[[nodiscard]] std::optional<std::array<Cell, 2>> Halves(const Roles& r, const Cell& cell,
                                                        const int deepest)
{
    const bool alongU = SplitAlongU(r, cell);
    const Interval& side = alongU ? cell.U : cell.V;
    const double cut = side.GetLower() + SplitRatio * (side.GetUpper() - side.GetLower());
    if (!(side.GetLower() < cut && cut < side.GetUpper()) || cell.Depth >= deepest) {
        return std::nullopt;
    }
    const Interval low{side.GetLower(), cut};
    const Interval high{cut, side.GetUpper()};
    if (alongU) {
        return std::array<Cell, 2>{Cell{low, cell.V, cell.Depth + 1},
                                   Cell{high, cell.V, cell.Depth + 1}};
    }
    return std::array<Cell, 2>{Cell{cell.U, low, cell.Depth + 1},
                               Cell{cell.U, high, cell.Depth + 1}};
}

[[nodiscard]] std::unexpected<KernelError> Unresolved(const Cell& cell, const std::string_view why)
{
    return Fail(ErrorCode::IntersectionFailed,
                "Intersect: the parametric-implicit trace could not resolve the parameter box [" +
                    Number(cell.U.GetLower()) + ", " + Number(cell.U.GetUpper()) + "] x [" +
                    Number(cell.V.GetLower()) + ", " + Number(cell.V.GetUpper()) + "] (" +
                    std::string(why) +
                    "): a tangency, a singular point or a branch through a pole of a "
                    "parametrisation (ADR-0010)");
}

/// A contact proved about the cell, owning a box no other contact owns
/// the centre of: joined to the trace.
[[nodiscard]] bool AddContact(const Roles& r, Trace& trace, const Cell& cell)
{
    const std::optional<Contact> contact = ProveContact(r, cell.U, cell.V);
    if (!contact) {
        return false;
    }
    const double cu = Middle(contact->Owned.X);
    const double cv = Middle(contact->Owned.Y);
    if (Owned(trace, Interval{cu}, Interval{cv})) {
        return false;
    }
    // The same contact in another chart period, at the search box's seam,
    // owns its square there but is reported once.
    Contact added = *contact;
    if (added.Point && std::ranges::any_of(trace.Contacts, [&](const Contact& k) {
            return k.Point && Distance(k.Point->Position, added.Point->Position) <=
                                  k.Point->Bound + added.Point->Bound + 0x1p-40;
        })) {
        added.Point.reset();
    }
    trace.Contacts.push_back(added);
    if (added.Expansion) {
        r.Nodes->push_back(*added.Expansion);
    }
    return true;
}

/// Whether the cell needs no more splitting: inside a contact's square,
/// excluded, outside the implicit side's box, or certified with its arcs.
[[nodiscard]] bool Settled(const Roles& r, Trace& trace, const Cell& cell)
{
    if (Owned(trace, cell.U, cell.V)) {
        return true;
    }
    const BoxValues values = ValuesOf(r, cell.U, cell.V);
    if (!Contains(values.F, 0.0)) {
        return true;
    }
    const IPoint3 x = JetOver(r.Carrier, IPoint2{I{cell.U}, I{cell.V}}).Point;
    return OutsideImplicitBox(r, x) || CertifyBox(r, trace, values, cell.U, cell.V);
}

/// Every cell of the search box resolved (Settled), or proved an isolated
/// contact's (AddContact); a stack, depth first.
[[nodiscard]] Result<Trace> Subdivide(const Roles& r)
{
    Trace trace;
    std::vector<Cell> work{Cell{r.Search.X, r.Search.Y, 0}};
    for (std::size_t evaluated = 0; !work.empty(); ++evaluated) {
        const Cell cell = work.back();
        work.pop_back();
        if (Settled(r, trace, cell)) {
            continue;
        }
        if (cell.Depth >= ContactDepth && AddContact(r, trace, cell)) {
            work.push_back(cell);
            continue;
        }
        if (evaluated >= BoxBudget) {
            return Unresolved(cell, "box budget");
        }
        // Beside a contact's square the cells must come down to a fraction
        // of it: a square can be a hair across.
        const int deepest = TraceDepth + (trace.Contacts.empty() ? 0 : ContactDepthAllowance);
        const std::optional<std::array<Cell, 2>> halves = Halves(r, cell, deepest);
        if (!halves) {
            return Unresolved(cell, "smallest box");
        }
        work.push_back((*halves)[1]);
        work.push_back((*halves)[0]);
    }
    return trace;
}

// --- Joining arcs into branches ---------------------------------------------

/// Whether two crossings on one line are the same: from opposite sides,
/// each within the other's edge.
[[nodiscard]] bool SameCrossing(const Endpoint& a, const Endpoint& b)
{
    const double slack = 0x1p-40 * std::max({1.0, std::abs(a.Along), Extent(a.Segment)});
    return a.Side != b.Side && Contains(Inflated(a.Segment, slack), b.Along) &&
           Contains(Inflated(b.Segment, slack), a.Along);
}

/// The crossing each crossing joins across its edge, if any: on the same
/// line, the nearest that is the same crossing.
[[nodiscard]] std::vector<std::size_t> Links(const Trace& t)
{
    constexpr std::size_t None = std::numeric_limits<std::size_t>::max();
    std::vector<std::size_t> order(t.Ends.size());
    for (std::size_t i = 0; i < order.size(); ++i) {
        order[i] = i;
    }
    const auto key = [&](const std::size_t i) {
        const Endpoint& e = t.Ends[i];
        return std::make_tuple(e.Vertical, e.Fixed, e.Along);
    };
    std::ranges::sort(order, {}, key);
    std::vector<std::size_t> link(t.Ends.size(), None);
    for (std::size_t k = 0; k + 1 < order.size(); ++k) {
        const std::size_t i = order[k];
        const Endpoint& a = t.Ends[i];
        for (std::size_t m = k + 1; m < order.size() && m <= k + 3; ++m) {
            const std::size_t j = order[m];
            const Endpoint& b = t.Ends[j];
            if (b.Vertical != a.Vertical || b.Fixed != a.Fixed) {
                break;
            }
            if (link[i] == None && link[j] == None && SameCrossing(a, b)) {
                link[i] = j;
                link[j] = i;
            }
        }
    }
    return link;
}

/// One arc of a branch, in the direction the branch runs.
struct Step {
    std::size_t Arc;
    bool Forward;
};

using Chain = std::vector<Step>;

/// The chains: from every free end first, then the closed loops that are
/// left; each arc once.
[[nodiscard]] std::vector<Chain> Chains(const Trace& t)
{
    constexpr std::size_t None = std::numeric_limits<std::size_t>::max();
    const std::vector<std::size_t> link = Links(t);
    std::vector<std::size_t> arcOf(t.Ends.size());
    for (std::size_t a = 0; a < t.Arcs.size(); ++a) {
        arcOf[t.Arcs[a].From] = a;
        arcOf[t.Arcs[a].To] = a;
    }
    std::vector<bool> used(t.Arcs.size(), false);
    const auto walk = [&](std::size_t end) {
        Chain chain;
        while (end != None && !used[arcOf[end]]) {
            const Arc& arc = t.Arcs[arcOf[end]];
            used[arcOf[end]] = true;
            const bool forward = arc.From == end;
            chain.push_back({arcOf[end], forward});
            end = link[forward ? arc.To : arc.From];
        }
        return chain;
    };
    std::vector<Chain> chains;
    for (const bool freeOnly : {true, false}) {
        for (std::size_t e = 0; e < t.Ends.size(); ++e) {
            if (!used[arcOf[e]] && (!freeOnly || link[e] == None)) {
                chains.push_back(walk(e));
            }
        }
    }
    return chains;
}

/// The point of the arc at a value of its graph's variable: the other
/// coordinate by bisection on f's rounded sign across the box.
[[nodiscard]] Point2 OnArc(const Roles& r, const Arc& arc, const double g)
{
    const Interval& across = arc.OverU ? arc.V : arc.U;
    const auto at = [&](const double a) { return arc.OverU ? Point2{g, a} : Point2{a, g}; };
    const double low = NominalValue(r, at(across.GetLower()));
    const double high = NominalValue(r, at(across.GetUpper()));
    if ((low < 0.0) == (high < 0.0)) {
        // Rounding at an end of the arc: the end nearer zero.
        return at(std::abs(low) <= std::abs(high) ? across.GetLower() : across.GetUpper());
    }
    return EdgeRoot(r, at(across.GetLower()), at(across.GetUpper()));
}

/// The guide's parameters along a chain: each arc's ends and ArcSamples - 1
/// points between, the ends shared between arcs once.
[[nodiscard]] std::vector<Point2> GuideOf(const Roles& r, const Trace& t, const Chain& chain)
{
    std::vector<Point2> guide;
    for (const Step& step : chain) {
        const Arc& arc = t.Arcs[step.Arc];
        const Point2 from = t.Ends[step.Forward ? arc.From : arc.To].UV;
        const Point2 to = t.Ends[step.Forward ? arc.To : arc.From].UV;
        const double g0 = arc.OverU ? from.X : from.Y;
        const double g1 = arc.OverU ? to.X : to.Y;
        if (guide.empty()) {
            guide.push_back(from);
        }
        for (std::size_t k = 1; k < ArcSamples; ++k) {
            const double s = static_cast<double>(k) / static_cast<double>(ArcSamples);
            guide.push_back(OnArc(r, arc, g0 + s * (g1 - g0)));
        }
        guide.push_back(to);
    }
    return guide;
}

// --- The branches -----------------------------------------------------------

/// A traced branch: the chord-length interpolant through its points, the
/// smooth guide, and the parameters of its first point on the carrier.
struct Guide {
    BSplineCurve Curve;
    Point2 Start;
    double Length;
};

[[nodiscard]] Result<std::optional<Guide>> GuideCurve(const Roles& r, const std::vector<Point2>& uv)
{
    std::vector<Point3> points;
    double length = 0.0;
    for (const Point2& p : uv) {
        const Point3 x = PointAt(r.Carrier, p);
        if (!points.empty()) {
            const double step = Distance(points.back(), x);
            if (step <= 0x1p-40 * std::max(1.0, length)) {
                continue;
            }
            length += step;
        }
        points.push_back(x);
    }
    if (points.size() < 4) {
        return std::optional<Guide>{}; // Too short to fit: reported as a point (SliverPoint).
    }
    STEREON_TRY(CurveFit fit, Interpolate(points, 3, Parametrization::ChordLength));
    return std::optional<Guide>{Guide{std::move(fit.Curve), uv.front(), length}};
}

/// The angle a, shifted by whole periods to lie nearest `near`.
[[nodiscard]] double Unwrapped(const double a, const double near)
{
    return a - CirclePeriod * std::round((a - near) / CirclePeriod);
}

/// Which of the carrier's parameters are angles: (u, v).
[[nodiscard]] std::array<bool, 2> Periodic(const Elementary& e)
{
    if (std::holds_alternative<Plane>(e)) {
        return {false, false};
    }
    return {true, std::holds_alternative<Torus>(e)};
}

/// The parameters of p on the surface, each angle nearest `near`.
[[nodiscard]] Point2 ParametersNear(const Elementary& e, const Point3& p, const Point2& near)
{
    const std::array<bool, 2> periodic = Periodic(e);
    Point2 uv = ProjectOnto(e, p);
    if (periodic[0]) {
        uv.X = Unwrapped(uv.X, near.X);
    }
    if (periodic[1]) {
        uv.Y = Unwrapped(uv.Y, near.Y);
    }
    return uv;
}

/// The parameters of p on the carrier near `near`: an elementary carrier's
/// angles unwrapped; a B-spline's by Gauss-Newton steps on |S - p|^2 from
/// `near`, held to the domain. Only a starting point for OntoCurve, which
/// places the point on the curve; never a decision.
[[nodiscard]] Point2 ParametersNear(const TraceCarrier& c, const Point3& p, const Point2& near)
{
    if (c.Analytic) {
        return ParametersNear(*c.Analytic, p, near);
    }
    const Surface& s = *c.Spline->Erased;
    Point2 uv = Held(*c.Spline, near);
    for (int k = 0; k < 8; ++k) {
        const Vec3 r = Eval(s, uv) - p;
        const Vec3 su = Deriv(s, uv, 1, 0);
        const Vec3 sv = Deriv(s, uv, 0, 1);
        const double a = Dot(su, su);
        const double b = Dot(su, sv);
        const double d = Dot(sv, sv);
        const double det = a * d - b * b;
        if (!(det > 0.0)) {
            break;
        }
        const double gu = Dot(su, r);
        const double gv = Dot(sv, r);
        uv =
            Held(*c.Spline, Point2{uv.X - (d * gu - b * gv) / det, uv.Y - (a * gv - b * gu) / det});
    }
    return uv;
}

/// The point of the intersection reached from `start` along the fixed
/// direction of f's gradient there: f(start + s g) = 0 by Newton's method
/// in s. A fixed direction makes the point a smooth function of the start.
[[nodiscard]] Result<Point2> OntoCurve(const Roles& r, const Point2& start)
{
    const Composite<double> c0 = NominalAt(r.Carrier, r.Implicit, start);
    const Vec2 g{c0.Fu, c0.Fv};
    const double g2 = Dot(g, g);
    if (!(g2 > 0.0)) {
        return Fail(ErrorCode::IntersectionFailed,
                    "Intersect: the traced curve meets a point where f's gradient vanishes");
    }
    // Reuse the jet that supplied the gradient, except where the node
    // expansion supplies the value. The same rule applies at every iterate.
    double s = -NominalValue(r, start, &c0) / g2;
    for (int k = 0; k < 8; ++k) {
        const Point2 uv = start + s * g;
        const Composite<double> c = NominalAt(r.Carrier, r.Implicit, uv);
        const double slope = c.Fu * g.X + c.Fv * g.Y;
        if (!(std::abs(slope) > 0.0)) {
            break;
        }
        const double step = NominalValue(r, uv, &c) / slope;
        s -= step;
        if (std::abs(step) <= 0x1p-52 * std::abs(s)) {
            break;
        }
    }
    return start + s * g;
}

/// A point of a branch: in space, and on each surface.
struct BranchPoint {
    Point3 X;
    Point2 OnCarrier;
    Point2 OnImplicit;
};

/// The branch at the guide's parameter g, its angles nearest `near`.
[[nodiscard]] Result<BranchPoint> PointOf(const Roles& r, const Guide& guide, const double g,
                                          const BranchPoint& near)
{
    const Point3 y = Eval(guide.Curve, std::clamp(g, 0.0, 1.0));
    STEREON_TRY(const Point2 uv, OntoCurve(r, ParametersNear(r.Carrier, y, near.OnCarrier)));
    const Point3 x = PointAt(r.Carrier, uv);
    return BranchPoint{x, uv, ParametersNear(r.ImplicitGeometry, x, near.OnImplicit)};
}

/// The first point of the branch, its angles placed by the trace.
[[nodiscard]] Result<BranchPoint> FirstPoint(const Roles& r, const Guide& guide)
{
    const Point3 x0 = PointAt(r.Carrier, guide.Start);
    const BranchPoint seed{x0, guide.Start, ProjectOnto(r.ImplicitGeometry, x0)};
    return PointOf(r, guide, 0.0, seed);
}

/// Whether the implicit side's chart has a seam in its second parameter.
[[nodiscard]] bool SecondPeriodic(const Roles& r)
{
    return r.Implicit.Kind == QuadricKind::Torus;
}

/// The implicit side's angles at the guide's parameter g, in the chart.
[[nodiscard]] Result<Point2> ChartAnglesAt(const Roles& r, const Guide& guide, const double g)
{
    const Point3 y = Eval(guide.Curve, std::clamp(g, 0.0, 1.0));
    STEREON_TRY(const Point2 uv, OntoCurve(r, ProjectOnto(r.Carrier, y)));
    return ProjectOnto(r.ImplicitGeometry, PointAt(r.Carrier, uv));
}

/// An angle of the implicit side's chart followed continuously along the
/// guide: at G, unwrapped from the guide's start.
struct Followed {
    double G;
    double Angle;
};

/// The angle in coordinate `which` (0 for u, 1 for v) at g, unwrapped to
/// lie nearest `near`.
[[nodiscard]] Result<double> AngleNear(const Roles& r, const Guide& guide, const double g,
                                       const int which, const double near)
{
    STEREON_TRY(const Point2 at, ChartAnglesAt(r, guide, g));
    return Unwrapped(which == 0 ? at.X : at.Y, near);
}

/// The angle over (g0, g1], appended so that consecutive samples turn by
/// at most an eighth of a turn: halved where it turns faster, near a pole
/// of the chart. A branch through a pole turns by a half turn in no
/// distance at all, and is refused.
[[nodiscard]] Result<void> FollowAngle(const Roles& r, const Guide& guide, const int which,
                                       const Followed& from, const double g1, const int depth,
                                       std::vector<Followed>& out)
{
    STEREON_TRY(const double a1, AngleNear(r, guide, g1, which, from.Angle));
    if (std::abs(a1 - from.Angle) <= Pi / 4.0) {
        out.push_back({g1, a1});
        return {};
    }
    const double gm = 0.5 * (from.G + g1);
    if (depth >= 48 || !(from.G < gm && gm < g1)) {
        return Fail(ErrorCode::IntersectionFailed,
                    "Intersect: a traced branch passes through a pole of a parametrisation, "
                    "where its pcurve has no chart (ADR-0009)");
    }
    STEREON_TRY(const double am, AngleNear(r, guide, gm, which, from.Angle));
    STEREON_TRY_VOID(FollowAngle(r, guide, which, from, gm, depth + 1, out));
    STEREON_TRY_VOID(FollowAngle(r, guide, which, Followed{gm, am}, g1, depth + 1, out));
    return {};
}

/// The whole period an unwrapped angle lies in.
[[nodiscard]] double PeriodOf(const double angle)
{
    return std::floor(angle / CirclePeriod);
}

/// The guide's parameter between two followed samples where the angle
/// crosses into the next period: bisection on the period of the angle,
/// unwrapped from the first sample, which is within an eighth of a turn.
[[nodiscard]] Result<double> SeamBetween(const Roles& r, const Guide& guide, const int which,
                                         const Followed& a, const Followed& b)
{
    double lo = a.G;
    double hi = b.G;
    for (int step = 0; step < RootSteps; ++step) {
        const double m = 0.5 * (lo + hi);
        if (!(lo < m && m < hi)) {
            break;
        }
        STEREON_TRY(const double angle, AngleNear(r, guide, m, which, a.Angle));
        (PeriodOf(angle) == PeriodOf(a.Angle) ? lo : hi) = m;
    }
    return 0.5 * (lo + hi);
}

/// Where the angle in coordinate `which` crosses the chart's seam, a whole
/// number of periods, along the guide.
[[nodiscard]] Result<void> SeamCuts(const Roles& r, const Guide& guide, const int which,
                                    std::vector<double>& cuts)
{
    STEREON_TRY(const Point2 first, ChartAnglesAt(r, guide, 0.0));
    std::vector<Followed> followed{{0.0, which == 0 ? first.X : first.Y}};
    for (std::size_t i = 1; i <= SeamScan; ++i) {
        const double g = static_cast<double>(i) / static_cast<double>(SeamScan);
        const Followed from = followed.back();
        STEREON_TRY_VOID(FollowAngle(r, guide, which, from, g, 0, followed));
    }
    for (std::size_t i = 1; i < followed.size(); ++i) {
        if (PeriodOf(followed[i].Angle) != PeriodOf(followed[i - 1].Angle)) {
            STEREON_TRY(const double cut,
                        SeamBetween(r, guide, which, followed[i - 1], followed[i]));
            cuts.push_back(cut);
        }
    }
    return {};
}

/// The cuts less those that would leave a piece within the resolution of
/// its start: a seam found at a branch's end to rounding, or two found a
/// hair apart. The sliver joins its neighbour; the ends 0 and 1 stay.
[[nodiscard]] std::vector<double>
WithoutSlivers(const Guide& guide, const std::vector<double>& cuts, const double resolution)
{
    // The piece's reach from its start, over its end and three points between.
    const auto apart = [&](const double g0, const double g1) {
        const Point3 start = Eval(guide.Curve, g0);
        double reach = 0.0;
        for (const double f : {0.25, 0.5, 0.75, 1.0}) {
            reach = std::max(reach, Distance(start, Eval(guide.Curve, g0 + f * (g1 - g0))));
        }
        return reach > resolution;
    };
    std::vector<double> kept{0.0};
    for (std::size_t i = 1; i + 1 < cuts.size(); ++i) {
        if (cuts[i] > kept.back() && apart(kept.back(), cuts[i]) && apart(cuts[i], 1.0)) {
            kept.push_back(cuts[i]);
        }
    }
    kept.push_back(1.0);
    return kept;
}

/// The guide's parameters where the implicit side's chart wraps, with 0
/// and 1: the pieces each pcurve stays in one chart over.
[[nodiscard]] Result<std::vector<double>> PieceCuts(const Roles& r, const Guide& guide,
                                                    const double resolution)
{
    std::vector<double> cuts{0.0, 1.0};
    if (r.Implicit.Kind != QuadricKind::Plane) {
        STEREON_TRY_VOID(SeamCuts(r, guide, 0, cuts));
    }
    if (SecondPeriodic(r)) {
        STEREON_TRY_VOID(SeamCuts(r, guide, 1, cuts));
    }
    std::ranges::sort(cuts);
    return WithoutSlivers(guide, cuts, resolution);
}

/// Points of the branch over a piece [g0, g1] of the guide, at increasing
/// fractions of it: dyadic, so that a halved interval's midpoint is exact.
struct Samples {
    std::vector<double> At;
    std::vector<Point3> Points;
    std::vector<Point2> OnCarrier;
    std::vector<Point2> OnImplicit;

    /// One more sample, past the last.
    void Add(const double at, const BranchPoint& p)
    {
        At.push_back(at);
        Points.push_back(p.X);
        OnCarrier.push_back(p.OnCarrier);
        OnImplicit.push_back(p.OnImplicit);
    }
};

/// The branch at the fraction `at` of the piece [g0, g1].
[[nodiscard]] Result<BranchPoint> PointAlong(const Roles& r, const Guide& guide, const double g0,
                                             const double g1, const double at,
                                             const BranchPoint& near)
{
    return PointOf(r, guide, g0 + (g1 - g0) * at, near);
}

/// count + 1 points of the branch at even guide parameters over [g0, g1].
[[nodiscard]] Result<Samples> SamplePiece(const Roles& r, const Guide& guide, const double g0,
                                          const double g1, const std::size_t count,
                                          const BranchPoint& start)
{
    Samples s;
    BranchPoint near = start;
    for (std::size_t i = 0; i <= count; ++i) {
        const double at = static_cast<double>(i) / static_cast<double>(count);
        STEREON_TRY(near, PointAlong(r, guide, g0, g1, at, near));
        s.Add(at, near);
    }
    return s;
}

/// The samples' angles, continuous along the piece, into the chart: the
/// piece crosses no seam inside, so the shift by whole periods that brings
/// its middle sample into [0, 2 pi] brings every sample, and the ends,
/// which may lie past the seam to rounding, are clamped onto it.
void Chart(std::vector<Point2>& uv, const std::array<bool, 2>& periodic)
{
    for (std::size_t axis = 0; axis < 2; ++axis) {
        if (!periodic[axis]) {
            continue;
        }
        const auto get = [axis](Point2& p) -> double& { return axis == 0 ? p.X : p.Y; };
        const double shift = CirclePeriod * std::floor(get(uv[uv.size() / 2]) / CirclePeriod);
        for (Point2& p : uv) {
            get(p) = std::clamp(get(p) - shift, 0.0, CirclePeriod);
        }
    }
}

/// The implicit side's periodic parameters.
[[nodiscard]] std::array<bool, 2> ImplicitPeriodic(const Roles& r)
{
    return {r.Implicit.Kind != QuadricKind::Plane, SecondPeriodic(r)};
}

/// The fitted branch over a piece, on the parameter range given.
/// The implicit side's angles are held in the base turn, control points and
/// all (HoldInBaseTurn says why): a fit that leaves it between two samples, at
/// a seam crossing they missed, is then off the branch there, so the midpoints
/// or the certificate refuse it and the closer samples find the crossing.
[[nodiscard]] Result<IntersectionBranch> FitPiece(const Roles& r, Samples s, const Interval& range)
{
    const std::array<bool, 2> periodic = ImplicitPeriodic(r);
    Chart(s.OnImplicit, periodic);
    const std::vector<double> knots = AveragedKnots(s.At, 3);
    const auto inPlane = [&](const std::vector<Point2>& points, const std::array<bool, 2>& held) {
        std::vector<Point3> lifted;
        lifted.reserve(points.size());
        for (const Point2& p : points) {
            lifted.push_back({p.X, p.Y, 0.0});
        }
        std::vector<Point2> poles;
        poles.reserve(points.size());
        for (const Point3& p : InterpolatingPoles(lifted, s.At, knots, 3)) {
            const auto kept = [](const double x, const bool hold) {
                return hold ? std::clamp(x, 0.0, CirclePeriod - TurnRounding) : x;
            };
            poles.push_back({kept(p.X, held[0]), kept(p.Y, held[1])});
        }
        return Reparametrized(BSplineCurve2d{3, knots, std::move(poles), {}}, range);
    };
    STEREON_TRY(
        BSplineCurve curve,
        Reparametrized(BSplineCurve{3, knots, InterpolatingPoles(s.Points, s.At, knots, 3), {}},
                       range));
    STEREON_TRY(BSplineCurve2d onC, inPlane(s.OnCarrier, {false, false}));
    STEREON_TRY(BSplineCurve2d onI, inPlane(s.OnImplicit, periodic));
    return Crossing(Curve(std::move(curve)), Curve2d(std::move(onC)), Curve2d(std::move(onI)),
                    range);
}

/// The branch midway between each two neighbouring samples, and how far the
/// fit is from it there: a guide to where samples are missing; the
/// certificate proves.
struct Midpoints {
    Samples Between;
    std::vector<double> Deviations;
};

/// The midpoints of the samples' intervals, on the branch and against the fit.
[[nodiscard]] Result<Midpoints> MidpointsOf(const Roles& r, const Guide& guide, const double g0,
                                            const double g1, const IntersectionBranch& branch,
                                            const std::vector<double>& at, const BranchPoint& start)
{
    Midpoints m;
    BranchPoint near = start;
    const double width = Extent(branch.Range);
    for (std::size_t i = 1; i < at.size(); ++i) {
        const double s = 0.5 * (at[i - 1] + at[i]);
        STEREON_TRY(near, PointAlong(r, guide, g0, g1, s, near));
        const double t = branch.Range.GetLower() + width * s;
        const Point3 on = Eval(branch.Curve3d, t);
        m.Between.Add(s, near);
        m.Deviations.push_back(std::max(
            {Distance(on, near.X), Distance(on, Eval(*r.CarrierErased, Eval(branch.OnA, t))),
             Distance(on, Eval(*r.ImplicitErased, Eval(branch.OnB, t)))}));
    }
    return m;
}

/// The samples' intervals to halve: those whose midpoint deviates by more
/// than `allowed`, and then any more than twice as wide as a neighbour will
/// be, so that the spacing, and with it the fit's knots, stays graded.
[[nodiscard]] std::vector<bool> IntervalsToHalve(const std::vector<double>& at,
                                                 const std::vector<double>& deviations,
                                                 const double allowed)
{
    std::vector<bool> halve(deviations.size());
    for (std::size_t i = 0; i < halve.size(); ++i) {
        halve[i] = !(deviations[i] <= allowed);
    }
    const auto width = [&](const std::size_t i) {
        return (at[i + 1] - at[i]) * (halve[i] ? 0.5 : 1.0);
    };
    // One interval's halving can only ask for a wider neighbour's, so a
    // sweep each way settles all of them.
    const auto grade = [&](const std::size_t i, const std::size_t neighbour) {
        halve[i] = halve[i] || width(i) > 2.0 * width(neighbour);
    };
    for (std::size_t i = 1; i < halve.size(); ++i) {
        grade(i, i - 1);
    }
    for (std::size_t i = halve.size() - 1; i > 0; --i) {
        grade(i - 1, i);
    }
    return halve;
}

/// Whether halving these intervals keeps every one at least the piece over
/// SampleBudget wide, which bounds their number too.
[[nodiscard]] bool WithinSampleBudget(const std::vector<double>& at, const std::vector<bool>& halve)
{
    constexpr double Narrowest = 1.0 / static_cast<double>(SampleBudget);
    for (std::size_t i = 0; i < halve.size(); ++i) {
        if (halve[i] && 0.5 * (at[i + 1] - at[i]) < Narrowest) {
            return false;
        }
    }
    return true;
}

/// The samples with the midpoints of the intervals to halve among them.
[[nodiscard]] Samples Refined(const Samples& s, const Samples& between,
                              const std::vector<bool>& halve)
{
    const auto point = [](const Samples& from, const std::size_t i) {
        return BranchPoint{from.Points[i], from.OnCarrier[i], from.OnImplicit[i]};
    };
    Samples refined;
    for (std::size_t i = 0; i < s.At.size(); ++i) {
        refined.Add(s.At[i], point(s, i));
        if (i < halve.size() && halve[i]) {
            refined.Add(between.At[i], point(between, i));
        }
    }
    return refined;
}

[[nodiscard]] Result<void> CheckSizeBox(const Samples& s)
{
    const Box3 sizeBox = Context::GetSizeBox();
    for (const Point3& point : s.Points) {
        if (!Contains(sizeBox, point)) {
            return Fail(ErrorCode::CertificationFailed,
                        "Intersect: a traced branch leaves the size box, where no deviation "
                        "certifies within the resolution (ADR-0001)");
        }
    }
    return {};
}

/// Seam crossings exposed by the current fitting samples. The initial
/// scan can miss two crossings between its samples near a seam tangency.
/// Split before Chart clamps such an excursion away. Endpoint rounding
/// slivers are ignored by the same geometric reach rule as WithoutSlivers;
/// the eventual deviation certificate remains mandatory.
[[nodiscard]] Result<std::vector<double>> SampleCuts(const Roles& r, const Guide& guide,
                                                     const double g0, const double g1,
                                                     const Samples& samples,
                                                     const double resolution)
{
    std::vector<double> cuts;
    const auto periodic = ImplicitPeriodic(r);
    for (std::size_t axis = 0; axis < periodic.size(); ++axis) {
        if (!periodic[axis]) {
            continue;
        }
        for (std::size_t i = 1; i < samples.OnImplicit.size(); ++i) {
            const auto angle = [&](const std::size_t k) {
                return axis == 0 ? samples.OnImplicit[k].X : samples.OnImplicit[k].Y;
            };
            if (PeriodOf(angle(i - 1)) == PeriodOf(angle(i))) {
                continue;
            }
            const Followed from{g0 + (g1 - g0) * samples.At[i - 1], angle(i - 1)};
            const Followed to{g0 + (g1 - g0) * samples.At[i], angle(i)};
            STEREON_TRY(const double cut, SeamBetween(r, guide, static_cast<int>(axis), from, to));
            const Point3 point = Eval(guide.Curve, cut);
            if (g0 < cut && cut < g1 && Distance(point, Eval(guide.Curve, g0)) > resolution &&
                Distance(point, Eval(guide.Curve, g1)) > resolution) {
                cuts.push_back(cut);
            }
        }
    }
    std::ranges::sort(cuts);
    cuts.erase(std::ranges::unique(cuts).begin(), cuts.end());
    return cuts;
}

struct PieceFit {
    std::optional<IntersectionBranch> Branch;
    std::vector<double> Cuts;
};

/// The certified branch over the guide's parameters [g0, g1]. The samples
/// start even and are doubled only where the midpoints show the fit off the
/// branch, since most of a branch is smooth and a few short stretches are
/// not; everywhere, where the midpoints agree and the certificate does not.
/// No interval is halved below the piece over SampleBudget, and there are at
/// most SampleBudget of them.
[[nodiscard]] Result<PieceFit> FitCertified(const Roles& r, const Guide& guide, const double g0,
                                            const double g1, const BranchPoint& start,
                                            const Context& ctx)
{
    const double target = ctx.GetResolution();
    const Interval range{guide.Length * g0, guide.Length * g1};
    STEREON_TRY(Samples samples, SamplePiece(r, guide, g0, g1, InitialSamples, start));
    while (true) {
        STEREON_TRY_VOID(CheckSizeBox(samples));
        STEREON_TRY(std::vector<double> cuts, SampleCuts(r, guide, g0, g1, samples, target));
        if (!cuts.empty()) {
            return PieceFit{std::nullopt, std::move(cuts)};
        }
        STEREON_TRY(IntersectionBranch branch, FitPiece(r, samples, range));
        STEREON_TRY(const Midpoints middle,
                    MidpointsOf(r, guide, g0, g1, branch, samples.At, start));
        std::vector<bool> halve = IntervalsToHalve(samples.At, middle.Deviations, target / 4.0);
        if (std::ranges::none_of(halve, std::identity{})) {
            const Result<void> certified =
                Certify(branch, *r.CarrierErased, *r.ImplicitErased, ctx);
            if (certified) {
                return PieceFit{std::move(branch), {}};
            }
            if (certified.error().GetCode() != ErrorCode::CertificationFailed) {
                return std::unexpected(certified.error());
            }
            halve.assign(halve.size(), true);
        }
        if (!WithinSampleBudget(samples.At, halve)) {
            return Fail(ErrorCode::CertificationFailed,
                        "Intersect: a traced branch exceeds the sample budget before it "
                        "certifies within the resolution " +
                            Number(target) + " mm");
        }
        samples = Refined(samples, middle.Between, halve);
    }
}

/// The parameters that hold an arc, narrower than its certified box: over
/// its graph's variable g, the arc runs between its ends; across it, f_a
/// keeps its sign in the box, so the arc's slope is at most |f_g / f_a|
/// there and it stays within that slope times the run from its first end.
/// The ends are crossings found by bisection on an edge, padded by 2^-40.
[[nodiscard]] std::pair<Interval, Interval> ArcBox(const Roles& r, const Trace& t, const Arc& arc)
{
    const Point2 p = t.Ends[arc.From].UV;
    const Point2 q = t.Ends[arc.To].UV;
    const auto padded = [](const Interval& i) {
        const double pad =
            0x1p-40 * std::max({1.0, std::abs(i.GetLower()), std::abs(i.GetUpper())});
        return Interval{i.GetLower() - pad, i.GetUpper() + pad};
    };
    const double g0 = arc.OverU ? p.X : p.Y;
    const double g1 = arc.OverU ? q.X : q.Y;
    const double a0 = arc.OverU ? p.Y : p.X;
    const Interval graph = padded(Hull(Interval{g0}, Interval{g1}));
    const BoxValues e = ValuesOver(r.Carrier, r.Implicit, arc.U, arc.V);
    const Interval slope = arc.OverU ? e.Fu / e.Fv : e.Fv / e.Fu;
    const double steepest = std::max(std::abs(slope.GetLower()), std::abs(slope.GetUpper()));
    const double reach =
        steepest * (Interval{graph.GetUpper()} - Interval{graph.GetLower()}).GetUpper();
    const Interval across =
        Intersection(arc.OverU ? arc.V : arc.U, padded(Interval{a0 - reach, a0 + reach}));
    const Interval onGraph = Intersection(arc.OverU ? arc.U : arc.V, graph);
    return arc.OverU ? std::pair{onGraph, across} : std::pair{across, onGraph};
}

/// A branch too short to fit a guide through, its points within 2^-40 of
/// one another: a sliver of a branch at a corner of the search box, or a
/// loop as small. Dropped, it would leave an empty result claiming a
/// separation there (ADR-0029); it is reported as a point of contact on
/// the curve at its first point, bounded by the farthest corner of the
/// enclosures in space of the boxes that hold its arcs (ArcBox). A branch
/// that may reach farther than the tolerance is no point: refused.
[[nodiscard]] Result<IntersectionPoint> SliverPoint(const Roles& r, const Trace& t,
                                                    const Chain& chain, const Point2& start,
                                                    const Context& ctx)
{
    STEREON_TRY(const Point2 uv, OntoCurve(r, start));
    const Point3 x = PointAt(r.Carrier, uv);
    double bound = 0.0;
    for (const Step& step : chain) {
        const auto [u, v] = ArcBox(r, t, t.Arcs[step.Arc]);
        const IPoint3 over = JetOver(r.Carrier, IPoint2{I{u}, I{v}}).Point;
        const auto farther = [](const double c, const Interval& range) {
            return std::max(std::abs(c - range.GetLower()), std::abs(range.GetUpper() - c));
        };
        bound = std::max(bound, std::hypot(farther(x.X, over.X.Value), farther(x.Y, over.Y.Value),
                                           farther(x.Z, over.Z.Value)));
    }
    if (!(bound <= std::max(r.Tolerance, ctx.GetResolution()))) {
        return Fail(ErrorCode::IntersectionFailed,
                    "Intersect: a traced branch whose points are not told apart in doubles");
    }
    return IntersectionPoint{x, uv, ProjectOnto(r.ImplicitGeometry, x), bound};
}

/// Every piece of a chain's branch, certified, into the result; a branch
/// too short to fit, as a point (SliverPoint).
[[nodiscard]] Result<void> AddBranch(SurfaceSurfaceIntersection& result, const Roles& r,
                                     const Trace& t, const Chain& chain, const Context& ctx)
{
    const std::vector<Point2> samples = GuideOf(r, t, chain);
    STEREON_TRY(const std::optional<Guide> guide, GuideCurve(r, samples));
    if (!guide) {
        STEREON_TRY(IntersectionPoint point, SliverPoint(r, t, chain, samples.front(), ctx));
        result.Points.push_back(point);
        return {};
    }
    STEREON_TRY(std::vector<double> cuts, PieceCuts(r, *guide, ctx.GetResolution()));
    STEREON_TRY(BranchPoint start, FirstPoint(r, *guide));
    for (std::size_t k = 1; k < cuts.size(); ++k) {
        if (k > 1) {
            STEREON_TRY(start, PointOf(r, *guide, cuts[k - 1], start));
            start.OnImplicit = ProjectOnto(r.ImplicitGeometry, start.X);
        }
        STEREON_TRY(PieceFit fit, FitCertified(r, *guide, cuts[k - 1], cuts[k], start, ctx));
        if (!fit.Cuts.empty()) {
            if (cuts.size() + fit.Cuts.size() > SampleBudget) {
                return Fail(ErrorCode::IntersectionFailed,
                            "Intersect: a traced branch exceeds the seam split budget");
            }
            cuts.insert(cuts.begin() + static_cast<std::ptrdiff_t>(k), fit.Cuts.begin(),
                        fit.Cuts.end());
            --k;
            continue;
        }
        result.Branches.push_back(std::move(*fit.Branch));
    }
    return {};
}

/// Every Bezier patch of the B-spline with its partials' nets, enclosed.
[[nodiscard]] Result<std::shared_ptr<const SplineCarrier>> SplineCarrierOf(const Surface& erased,
                                                                           const BSplineSurface& s)
{
    STEREON_TRY(const std::vector<Patch> patches, PatchesOf(s));
    auto carrier = std::make_shared<SplineCarrier>();
    carrier->Erased = &erased;
    carrier->Domain = Domain(s);
    for (const Patch& patch : patches) {
        const Interval wu = WidthOf(patch.Parameters.X);
        const Interval wv = WidthOf(patch.Parameters.Y);
        if (!(wu.GetLower() > 0.0 && wv.GetLower() > 0.0)) {
            return Fail(ErrorCode::IntersectionFailed,
                        "Intersect: a B-spline surface's span too narrow to enclose");
        }
        carrier->Pieces.push_back(
            {patch, DerivativeNet(patch.Poles, true, wu), DerivativeNet(patch.Poles, false, wv)});
    }
    return std::shared_ptr<const SplineCarrier>{std::move(carrier)};
}

/// Finite poles and positive finite weights, the factory's invariants the
/// convex-hull enclosures rest on.
[[nodiscard]] bool UsableSpline(const BSplineSurface& s)
{
    const auto finite = [](const Point3& p) {
        return std::isfinite(p.X) && std::isfinite(p.Y) && std::isfinite(p.Z);
    };
    const auto weight = [](const double w) { return std::isfinite(w) && w > 0.0; };
    return !s.Poles.empty() && std::ranges::all_of(s.Poles, finite) &&
           std::ranges::all_of(s.Weights, weight) &&
           (s.Weights.empty() || s.Weights.size() == s.Poles.size());
}

/// The roles for a B-spline surface against an analytic one: the B-spline
/// carries, the analytic surface is the implicit side, the search box the
/// requested box met with the B-spline's domain.
[[nodiscard]] Result<std::optional<Roles>> SplineRoles(const Surface& a, const Box2& boxA,
                                                       const Surface& b, const Box2& boxB)
{
    const bool aSpline = a.Target<BSplineSurface>() != nullptr;
    const Surface& spline = aSpline ? a : b;
    const Surface& other = aSpline ? b : a;
    const Box2& splineBox = aSpline ? boxA : boxB;
    const Box2& otherBox = aSpline ? boxB : boxA;
    const BSplineSurface* s = spline.Target<BSplineSurface>();
    const std::optional<Elementary> o = ElementaryOf(other);
    if (s == nullptr || !o) {
        return Fail(ErrorCode::InvalidInput, "SplineAnalytic: dispatched for other surface types");
    }
    if (!UsableSpline(*s)) {
        return Fail(ErrorCode::InvalidInput, "SplineAnalytic: expected a valid B-spline surface");
    }
    STEREON_TRY_VOID(CheckChart(otherBox));
    const Box2 domain = Domain(*s);
    const Box2 search{Intersection(domain.X, splineBox.X), Intersection(domain.Y, splineBox.Y)};
    if (search.X.IsEmpty() || search.Y.IsEmpty()) {
        return std::optional<Roles>{};
    }
    STEREON_TRY(std::shared_ptr<const SplineCarrier> carrier, SplineCarrierOf(spline, *s));
    return std::optional<Roles>{Roles{&spline, &other,
                                      TraceCarrier{std::nullopt, std::move(carrier)}, *o,
                                      QuadricOf(*o), otherBox, search, !aSpline}};
}

/// The contacts' points into the result, logged as declared (ADR-0029).
void AddContacts(SurfaceSurfaceIntersection& result, const Trace& trace, const Context& ctx)
{
    for (const Contact& contact : trace.Contacts) {
        if (contact.Point) {
            result.Points.push_back(*contact.Point);
            ctx.Log(LogLevel::Info,
                    "Intersect: an isolated contact proved by the trace's convexity "
                    "test, the surfaces within " +
                        Number(contact.Point->Bound) + " mm there (ADR-0029)");
        }
    }
}

/// The result found moved home, moved back by `home`: every curve
/// translated and certified again against the surfaces as given, every
/// point translated and its bound widened by the translation's rounding, a
/// few units in the last place of the point's and the translation's
/// lengths.
[[nodiscard]] Result<void> MoveOut(SurfaceSurfaceIntersection& result, const Vec3& home,
                                   const Surface& a, const Surface& b, const Context& ctx)
{
    if (LengthSquared(home) == 0.0) {
        return {};
    }
    const Transform back = MakeTranslation(home);
    for (IntersectionBranch& branch : result.Branches) {
        branch.Curve3d = Transformed(branch.Curve3d, back);
        STEREON_TRY_VOID(Certify(branch, a, b, ctx));
    }
    for (IntersectionPoint& point : result.Points) {
        // Each coordinate of the sum rounds by half a unit in the last
        // place of |p| + |home| at most; added outward.
        const double rounding = 0x1p-50 * (Length(point.Position - Point3{}) + Length(home) + 1.0);
        point.Position = point.Position + home;
        point.Bound = (Interval{point.Bound} + Interval{rounding}).GetUpper();
    }
    return {};
}

} // namespace

namespace {

/// The trace with the B-spline as the carrier.
[[nodiscard]] Result<SurfaceSurfaceIntersection> SplineTrace(const Roles& roles, const Context& ctx)
{
    STEREON_TRY(const Trace trace, Subdivide(roles));
    SurfaceSurfaceIntersection result;
    for (const Chain& chain : Chains(trace)) {
        STEREON_TRY_VOID(AddBranch(result, roles, trace, chain, ctx));
    }
    return roles.Exchanged ? Swapped(std::move(result)) : result;
}

} // namespace

/// Parametric-implicit trace of a B-spline against an analytic surface; where
/// the trace refuses, the generic search on the analytic chart.
Result<SurfaceSurfaceIntersection> SplineAnalytic(const Surface& a, const Box2& boxA,
                                                  const Surface& b, const Box2& boxB,
                                                  const double tolerance, const Context& ctx)
{
    STEREON_TRY(const std::optional<Roles> roles, SplineRoles(a, boxA, b, boxB));
    if (!roles) {
        return SurfaceSurfaceIntersection{}; // The requested box misses the domain.
    }
    Result<SurfaceSurfaceIntersection> traced = SplineTrace(*roles, ctx);
    if (traced || traced.error().GetCode() != ErrorCode::IntersectionFailed) {
        return traced;
    }
    // A box the trace cannot resolve, such as a tangency: the generic search,
    // which settles touches and tangencies along curves (GenericSSI.cpp).
    Result<SurfaceSurfaceIntersection> generic =
        SplineAnalyticTangency(a, boxA, b, boxB, tolerance, ctx);
    if (generic || generic.error().GetCode() != ErrorCode::IntersectionFailed) {
        return generic;
    }
    return Fail(ErrorCode::IntersectionFailed,
                std::string(traced.error().GetMessage()) +
                    "; the generic search: " + std::string(generic.error().GetMessage()));
}

/// The trace between two elementary surfaces (Dispatch.cppm), contacts
/// declared within the resolution.
Result<SurfaceSurfaceIntersection> ImplicitTrace(const Surface& a, const Box2& boxA,
                                                 const Surface& b, const Box2& boxB,
                                                 const Context& ctx)
{
    return ImplicitTraceWithin(a, boxA, b, boxB, ctx.GetResolution(), ctx);
}

namespace {

/// The trace once, as the roles fall, contacts declared within the pair
/// tolerance.
[[nodiscard]] Result<SurfaceSurfaceIntersection> TraceOnce(const Surface& a, const Box2& boxA,
                                                           const Surface& b, const Box2& boxB,
                                                           const double tolerance,
                                                           const Context& ctx)
{
    STEREON_TRY_VOID(CheckChart(boxA));
    STEREON_TRY_VOID(CheckChart(boxB));
    STEREON_TRY(const Roles given, ChooseRoles(a, boxA, b, boxB));
    // The trace runs moved home, the implicit side's origin at the origin
    // of space, then moves its result back (MoveOut): far out, the
    // doubles' rounding of a point, some 2^-53 of its distance, would make f's
    // enclosure near a contact as wide as a gap that size.
    const Vec3 home = given.Implicit.Origin - Point3{};
    const Surface movedA = Transformed(a, MakeTranslation(-home));
    const Surface movedB = Transformed(b, MakeTranslation(-home));
    STEREON_TRY(Roles roles, ChooseRoles(movedA, boxA, movedB, boxB));
    // A contact is declared within the pair tolerance, as the
    // closed forms declare a touch (ADR-0029 section 6).
    roles.Tolerance = std::max(tolerance, ctx.GetResolution());
    STEREON_TRY(const Trace trace, Subdivide(roles));
    SurfaceSurfaceIntersection result;
    for (const Chain& chain : Chains(trace)) {
        STEREON_TRY_VOID(AddBranch(result, roles, trace, chain, ctx));
    }
    AddContacts(result, trace, ctx);
    if (roles.Exchanged) {
        result = Swapped(std::move(result));
    }
    STEREON_TRY_VOID(MoveOut(result, home, a, b, ctx));
    return result;
}

/// A sphere or an ellipsoid in a chart turned a quarter turn about its X
/// axis, the same surface with its poles where its equator was; nothing
/// for any other surface, or for a box short of the whole chart, whose
/// parameters would not carry over.
[[nodiscard]] std::optional<Surface> Turned(const Surface& s, const Box2& box)
{
    const bool whole = Contains(box.X, Interval{0.0, CirclePeriod}) &&
                       Contains(box.Y, Interval{-Pi / 2.0, Pi / 2.0});
    if (!whole) {
        return std::nullopt;
    }
    if (const Sphere* g = s.Target<Sphere>()) {
        return Surface{Sphere{g->Center, g->Radius, g->XAxis, Axis(*g), true}};
    }
    if (const Ellipsoid* e = s.Target<Ellipsoid>()) {
        return Surface{Ellipsoid{e->Center, e->A, e->C, e->B, e->XAxis, Axis(*e), true}};
    }
    return std::nullopt;
}

/// The trace again in turned charts (Turned), after a refusal: a contact
/// at a pole of a sphere's or an ellipsoid's chart, where S_u vanishes and
/// no convexity can be proved in (u, v), lies on the turned chart's
/// equator. Only a result of points carries back, their parameters
/// projected onto the surfaces as given; branches, whose pcurves would be
/// in the turned charts, keep the refusal.
[[nodiscard]] Result<SurfaceSurfaceIntersection>
RetryTurned(const Surface& a, const Box2& boxA, const Surface& b, const Box2& boxB,
            const double tolerance, const Context& ctx, const KernelError& refusal)
{
    const std::optional<Surface> turnedA = Turned(a, boxA);
    const std::optional<Surface> turnedB = Turned(b, boxB);
    if (!turnedA && !turnedB) {
        return std::unexpected(refusal);
    }
    const Result<SurfaceSurfaceIntersection> again =
        TraceOnce(turnedA ? *turnedA : a, boxA, turnedB ? *turnedB : b, boxB, tolerance, ctx);
    if (!again || !again->Branches.empty() || !again->Overlaps.empty()) {
        return std::unexpected(refusal);
    }
    SurfaceSurfaceIntersection result = *again;
    for (IntersectionPoint& point : result.Points) {
        point.OnA = Project(a, point.Position);
        point.OnB = Project(b, point.Position);
    }
    return result;
}

} // namespace

/// The trace, contacts declared within the pair tolerance (TraceEntry.hpp),
/// tried in turned charts after a refusal (RetryTurned).
Result<SurfaceSurfaceIntersection> ImplicitTraceWithin(const Surface& a, const Box2& boxA,
                                                       const Surface& b, const Box2& boxB,
                                                       const double tolerance, const Context& ctx)
{
    Result<SurfaceSurfaceIntersection> result = TraceOnce(a, boxA, b, boxB, tolerance, ctx);
    if (!result && result.error().GetCode() == ErrorCode::IntersectionFailed) {
        return RetryTurned(a, boxA, b, boxB, tolerance, ctx, result.error());
    }
    return result;
}

} // namespace Stereon::Detail
