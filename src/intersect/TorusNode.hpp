// SPDX-FileCopyrightText: 2026 Onur Tuncer and Stereon contributors
// SPDX-License-Identifier: MPL-2.0
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#pragma once

// RS-0003: the exact inner-radius section of a ring torus. Included in
// ElementaryPairs.cpp after Exact.hpp, Implicit.hpp and Analytic.hpp.
// The four analytic pieces cover the two signs of the radial root for
// a complete tube turn, without dividing by the vanishing nodal root.

namespace Stereon::Detail {
namespace {

/// Restrict this first implementation to exact signed Cartesian frames.
[[nodiscard]] inline bool NodeCartesianAxis(const Vec3& v)
{
    const auto unit = [](double x, double y, double z) {
        return std::abs(x) == 1.0 && y == 0.0 && z == 0.0;
    };
    return unit(v.X, v.Y, v.Z) || unit(v.Y, v.Z, v.X) || unit(v.Z, v.X, v.Y);
}

/// The exact orthonormal frames required by the factorized node proof.
[[nodiscard]] inline bool NodeCartesianFrame(const Vec3& x, const Vec3& y)
{
    return NodeCartesianAxis(x) && NodeCartesianAxis(y) && Dot(x, y) == 0.0;
}

struct TorusNodeSection {
    const Plane& Flat;
    const Torus& Ring;
    double D;
    Point3 Node;
};

/// Match x=R-r exactly, not by a small discriminant or tolerance.
/// Only the positive stored X radial direction is supported here.
/// d>=r bounds the fourth derivative used by the Hermite certificate.
[[nodiscard]] inline std::optional<TorusNodeSection> ExactTorusNode(const Plane& plane,
                                                                    const Torus& torus)
{
    if (!NodeCartesianFrame(plane.XAxis, plane.YAxis) ||
        !NodeCartesianFrame(torus.XAxis, torus.YAxis)) {
        return std::nullopt;
    }
    const Vec3 normal = Cross(plane.XAxis, plane.YAxis);
    if (normal != torus.XAxis && normal != -torus.XAxis) {
        return std::nullopt;
    }
    const double d = torus.MajorRadius - torus.MinorRadius;
    if (!(d >= torus.MinorRadius && torus.MinorRadius > 0.0)) {
        return std::nullopt;
    }
    const auto radius = ExactDifference(torus.MajorRadius, torus.MinorRadius);
    const auto height = ExactDot(ExactOffset(plane.Origin, torus.Center), Exactly(torus.XAxis));
    if (!Difference(radius.Value(), Exactly(d).Value()).IsZero() ||
        !Difference(height.Value(), radius.Value()).IsZero()) {
        return std::nullopt;
    }
    const Point3 node = torus.Center + d * torus.XAxis;
    const auto nodeHeight = ExactDot(ExactOffset(node, torus.Center), Exactly(torus.XAxis));
    if (!Difference(nodeHeight.Value(), radius.Value()).IsZero()) {
        return std::nullopt;
    }
    return TorusNodeSection{plane, torus, d, node};
}

/// Enclose mathematical pi, independently of the rounded pcurve endpoints.
[[nodiscard]] inline I NodePi()
{
    constexpr double pi = std::numbers::pi;
    return I{Interval{std::nextafter(pi, 0.0), std::nextafter(pi, Infinity)}};
}

struct NodeJet {
    I Y;
    I Z;
    I DY;
    I DZ;
};

/// For s in [0,1], v=pi*(half+s). On each half choose c>=0 equal
/// to abs(cos(v/2)), so y=side*2 sqrt(r)c sqrt(d+r*c*c).
/// The derivative with respect to s is finite even at the node.
/// Use exact trigonometric endpoint values, not a rounded sin(pi).
[[nodiscard]] inline NodeJet TorusNodeJet(const TorusNodeSection& n, const bool second,
                                          const double side, const double s)
{
    const I pi = NodePi();
    const I half = pi * I{0.5};
    const I angle = half * I{s};
    const I sinHalf = s == 0.0 ? I{0.0} : (s == 1.0 ? I{1.0} : Sin(angle));
    const I cosHalf = s == 0.0 ? I{1.0} : (s == 1.0 ? I{0.0} : Cos(angle));
    const I c = second ? sinHalf : cosHalf;
    const I dc = half * (second ? cosHalf : -sinHalf);
    const I r{n.Ring.MinorRadius};
    const I d{n.D};
    const I root = sqrt(d + r * c * c);
    const I scale = I{2.0 * side} * sqrt(r);
    const I sign{second ? -1.0 : 1.0};
    const I sinFull = I{2.0} * sinHalf * cosHalf;
    const I cosFull = cosHalf * cosHalf - sinHalf * sinHalf;
    const I dy = scale * dc * (d + I{2.0} * r * c * c) / root;
    return {scale * c * root, sign * r * sinFull, dy, sign * r * pi * cosFull};
}

/// The space curve is constructed in its exact section frame.
[[nodiscard]] inline IPoint3 NodePosition(const TorusNodeSection& n, const NodeJet& j)
{
    return WidePoint(n.Node) + j.Y * WideVec(n.Ring.YAxis) + j.Z * WideVec(Axis(n.Ring));
}

/// Enclose the reference tangent with respect to the normalized parameter.
[[nodiscard]] inline IVec3 NodeVelocity(const TorusNodeSection& n, const NodeJet& j)
{
    return j.DY * WideVec(n.Ring.YAxis) + j.DZ * WideVec(Axis(n.Ring));
}

/// Choose a stored representative of the enclosed exact pole.
[[nodiscard]] inline Point3 NodeMidpoint(const IPoint3& p)
{
    return {Midpoint(p.X.Value), Midpoint(p.Y.Value), Midpoint(p.Z.Value)};
}

/// Outward L1 bound on the difference between the rounded pole and the
/// interval-enclosed exact Hermite pole. Convexity transfers the maximum
/// pole error to the entire cubic.
[[nodiscard]] inline double NodePoleError(const IPoint3& ideal, const Point3& stored)
{
    const auto error = [](const Interval& x, const double value) {
        const Interval delta = x - Interval{value};
        return std::max(std::abs(delta.GetLower()), std::abs(delta.GetUpper()));
    };
    const Interval x{error(ideal.X.Value, stored.X)};
    const Interval y{error(ideal.Y.Value, stored.Y)};
    const Interval z{error(ideal.Z.Value, stored.Z)};
    return (x + y + z).GetUpper();
}

/// Fourth derivative bound in the tube angle: for f(c)=c sqrt(1+q c^2),
/// q=r/d<=1, bounds on |f'|,...,|f''''| are 3,4,12,60. The chain rule
/// with c=sin(v/2) or cos(v/2) gives |y''''|<=24 sqrt(rd).
/// |z''''|<=r. Cubic Hermite error is M*(pi*h)^4/384, h the dyadic
/// width in s. All arithmetic for this bound is outward.
[[nodiscard]] inline double NodeHermiteError(const TorusNodeSection& n, const double h)
{
    constexpr double derivativeFactor = 24.0;
    constexpr double hermiteDenominator = 384.0;
    const I r{n.Ring.MinorRadius};
    const I m = I{derivativeFactor} * sqrt(r * I{n.D}) + r;
    const I step = NodePi() * I{h};
    const I square = step * step;
    return (m * square * square / I{hermiteDenominator}).Value.GetUpper();
}

/// Longitude and its derivative on the canonical lift of one lobe.
/// The tube angle itself is affine in s.
struct NodeLongitude {
    double U;
    double DU;
};

/// Compute longitude and its first derivative for a candidate pcurve.
[[nodiscard]] inline NodeLongitude NodeU(const TorusNodeSection& n, const NodeJet& j,
                                         const double side)
{
    const double y = Midpoint(j.Y.Value);
    const double dy = Midpoint(j.DY.Value);
    const double a = Atan2(y, n.D);
    return {side > 0.0 ? a : CirclePeriod + a, n.D * dy / (n.D * n.D + y * y)};
}

struct NodeSpan {
    std::array<Point3, 4> Space;
    std::array<Point2, 4> Tube;
    double PoleError;
};

/// Copy one exact Cartesian coordinate; the other two are unchanged.
inline void NodeCoordinate(Point3& p, const Vec3& axis, const Point3& anchor)
{
    if (axis.X != 0.0) {
        p.X = anchor.X;
    } else if (axis.Y != 0.0) {
        p.Y = anchor.Y;
    } else {
        p.Z = anchor.Z;
    }
}

/// Anchor the plane coordinate and shared endpoints exactly. At the outer
/// seam the transverse derivative is zero, so the adjacent Hermite pole
/// has the same transverse coordinate as the seam. Impose this identity
/// before checking rounding error, rather than comparing independently
/// rounded, mathematically equal coordinates in the monotonicity proof.
inline void AnchorNodePoles(NodeSpan& span, const TorusNodeSection& n, const bool second,
                            const double side, const double lo, const double hi)
{
    for (Point3& pole : span.Space) {
        NodeCoordinate(pole, n.Ring.XAxis, n.Node);
    }
    const double transverse = side * 2.0 * Sqrt(n.Ring.MinorRadius * n.Ring.MajorRadius);
    const Point3 seam = n.Node + transverse * n.Ring.YAxis;
    if (lo == 0.0) {
        span.Space.front() = second ? n.Node : seam;
        if (!second) {
            NodeCoordinate(span.Space[1], n.Ring.YAxis, seam);
        }
    }
    if (hi == 1.0) {
        span.Space.back() = second ? seam : n.Node;
        if (second) {
            NodeCoordinate(span.Space[2], n.Ring.YAxis, seam);
        }
    }
}

/// A cubic Hermite span on the common parameter, with exact dyadic knots.
/// Use rounded midpoint poles of the independent interval reference;
/// the two pcurves are certified later on the actual stored spline.
[[nodiscard]] inline NodeSpan MakeNodeSpan(const TorusNodeSection& n, const bool second,
                                           const double side, const double lo, const double hi)
{
    const NodeJet a = TorusNodeJet(n, second, side, lo);
    const NodeJet b = TorusNodeJet(n, second, side, hi);
    const IPoint3 p = NodePosition(n, a);
    const IPoint3 q = NodePosition(n, b);
    constexpr double degree = 3.0;
    const I step = I{hi - lo} / I{degree};
    const std::array<IPoint3, 4> ideal{p, p + step * NodeVelocity(n, a),
                                       q - step * NodeVelocity(n, b), q};
    NodeSpan span{};
    for (std::size_t k = 0; k < ideal.size(); ++k) {
        span.Space[k] = NodeMidpoint(ideal[k]);
    }
    AnchorNodePoles(span, n, second, side, lo, hi);
    for (std::size_t k = 0; k < ideal.size(); ++k) {
        span.PoleError = std::max(span.PoleError, NodePoleError(ideal[k], span.Space[k]));
    }
    NodeLongitude u0 = NodeU(n, a, side);
    NodeLongitude u1 = NodeU(n, b, side);
    const double seamU = side > 0.0 ? 0.0 : CirclePeriod;
    if (lo == 0.0 && second) {
        u0.U = seamU;
    }
    if (hi == 1.0 && !second) {
        u1.U = seamU;
    }
    const double half = second ? 1.0 : 0.0;
    const double v0 = std::numbers::pi * (half + lo);
    const double v1 = std::numbers::pi * (half + hi);
    const double h = (hi - lo) / degree;
    const double dv = (v1 - v0) / degree;
    span.Tube = {Point2{u0.U, v0}, Point2{u0.U + h * u0.DU, v0 + dv},
                 Point2{u1.U - h * u1.DU, v1 - dv}, Point2{u1.U, v1}};
    return span;
}

/// The sign of the transverse coordinate identifies the lobe. The
/// nonnegative control polygon stays on that side of the node.
[[nodiscard]] inline double NodeTransverse(const TorusNodeSection& n, const Point3& p,
                                           const double side)
{
    return side * Dot(p - n.Node, n.Ring.YAxis);
}

/// The sign of the axial coordinate identifies the half of the lobe.
[[nodiscard]] inline double NodeHeight(const TorusNodeSection& n, const Point3& p,
                                       const bool second)
{
    return (second ? -1.0 : 1.0) * Dot(p - n.Node, Axis(n.Ring));
}

/// All control points stay in the correct half-plane and chart.
[[nodiscard]] inline bool NodeSpanInside(const TorusNodeSection& n, const NodeSpan& span,
                                         const bool second, const double side)
{
    for (std::size_t k = 0; k < span.Space.size(); ++k) {
        const bool wrongSide = NodeTransverse(n, span.Space[k], side) < 0.0 ||
                               NodeHeight(n, span.Space[k], second) < 0.0;
        if (wrongSide || !Contains(Domain(n.Ring), span.Tube[k])) {
            return false;
        }
    }
    return NodeHeight(n, span.Space[1], second) > 0.0 || NodeHeight(n, span.Space[2], second) > 0.0;
}

/// Control-polygon ordering and different end coordinates imply strict
/// transverse progress throughout every open cubic span.
[[nodiscard]] inline bool NodeSpanTopology(const TorusNodeSection& n, const NodeSpan& span,
                                           const bool second, const double side)
{
    const auto y = [&](const Point3& p) { return NodeTransverse(n, p, side); };
    const auto before = [second](double a, double b) { return second ? a <= b : a >= b; };
    if (y(span.Space.front()) == y(span.Space.back()) || !NodeSpanInside(n, span, second, side)) {
        return false;
    }
    for (std::size_t k = 1; k < span.Space.size(); ++k) {
        if (!before(y(span.Space[k - 1]), y(span.Space[k])) ||
            span.Tube[k - 1].Y > span.Tube[k].Y) {
            return false;
        }
    }
    return true;
}

struct NodeSplineData {
    std::vector<double> Knots;
    std::vector<Point3> Space;
    std::vector<Point2> Flat;
    std::vector<Point2> Tube;
    double Bound = 0.0;
};

/// A cubic composite Bezier spline: four end knots, three at each
/// interior join. Shared end poles must match; never silently bridge a gap.
[[nodiscard]] inline bool AppendNodeSpan(NodeSplineData& data, const TorusNodeSection& n,
                                         const NodeSpan& span, const double lo)
{
    const bool initial = data.Space.empty();
    if (!initial &&
        (data.Space.back() != span.Space.front() || data.Tube.back() != span.Tube.front())) {
        return false;
    }
    constexpr std::size_t cubic = 3;
    data.Knots.insert(data.Knots.end(), initial ? cubic + 1 : cubic, lo);
    for (std::size_t k = initial ? 0U : 1U; k < span.Space.size(); ++k) {
        data.Space.push_back(span.Space[k]);
        data.Flat.push_back(Project(n.Flat, span.Space[k]));
        data.Tube.push_back(span.Tube[k]);
    }
    return true;
}

/// Extract the exact cubic polynomial of the final composite at this
/// interval. The composite has degree three and interior multiplicity
/// three: its four active poles are precisely these, and its local
/// basis is the Bernstein basis on the same dyadic interval. Certifying
/// each polynomial avoids treating a merely C0 stored spline as globally
/// smooth, and gives the bound for the union of the closed intervals.
[[nodiscard]] inline Result<double> CertifyNodeSpan(const TorusNodeSection& n, const NodeSpan& span,
                                                    const Surface& flat, const Surface& tube,
                                                    const Interval& range, const Context& ctx)
{
    constexpr int degree = 3;
    const double lo = range.GetLower();
    const double hi = range.GetUpper();
    const std::vector<double> knots{lo, lo, lo, lo, hi, hi, hi, hi};
    std::vector<Point2> uv;
    for (const Point3& p : span.Space) {
        uv.push_back(Project(n.Flat, p));
    }
    const std::vector<Point3> xyz(span.Space.begin(), span.Space.end());
    const std::vector<Point2> chart(span.Tube.begin(), span.Tube.end());
    STEREON_TRY(BSplineCurve space, MakeBSplineCurve(degree, knots, xyz));
    STEREON_TRY(BSplineCurve2d onFlat, MakeBSplineCurve(degree, knots, std::move(uv)));
    STEREON_TRY(BSplineCurve2d onTube, MakeBSplineCurve(degree, knots, chart));
    auto branch = Crossing(Curve(std::move(space)), Curve2d(std::move(onFlat)),
                           Curve2d(std::move(onTube)), range);
    STEREON_TRY_VOID(Certify(branch, flat, tube, ctx));
    return branch.Bound;
}

/// Construct and certify all spans of one piece. Each rejection retains
/// its actual stage and span, for a reproducible failure diagnostic.
[[nodiscard]] inline Result<NodeSplineData> NodeSpline(const TorusNodeSection& n,
                                                       const Surface& flat, const Surface& tube,
                                                       const bool second, const double side,
                                                       const std::size_t count, const Context& ctx)
{
    NodeSplineData data;
    const double h = 1.0 / static_cast<double>(count);
    const double remainder = NodeHermiteError(n, h);
    const double target = 0.5 * ctx.GetResolution();
    for (std::size_t k = 0; k < count; ++k) {
        const double lo = static_cast<double>(k) * h;
        const double hi = static_cast<double>(k + 1) * h;
        const NodeSpan span = MakeNodeSpan(n, second, side, lo, hi);
        if ((Interval{remainder} + Interval{span.PoleError}).GetUpper() > target) {
            return Fail(ErrorCode::CertificationFailed,
                        "Intersect: torus node reference error at " + Number(lo));
        }
        if (!NodeSpanTopology(n, span, second, side)) {
            return Fail(ErrorCode::CertificationFailed,
                        "Intersect: torus node control polygon at " + Number(lo));
        }
        if (!AppendNodeSpan(data, n, span, lo)) {
            return Fail(ErrorCode::CertificationFailed,
                        "Intersect: torus node span join at " + Number(lo));
        }
        STEREON_TRY(const double bound, CertifyNodeSpan(n, span, flat, tube, {lo, hi}, ctx));
        data.Bound = std::max(data.Bound, bound);
    }
    constexpr std::size_t endMultiplicity = 4;
    data.Knots.insert(data.Knots.end(), endMultiplicity, 1.0);
    return data;
}

/// Publish exactly the poles and dyadic knots of the certified spans.
[[nodiscard]] inline Result<IntersectionBranch> PublishNodePiece(NodeSplineData data)
{
    constexpr int degree = 3;
    STEREON_TRY(BSplineCurve space, MakeBSplineCurve(degree, data.Knots, std::move(data.Space)));
    STEREON_TRY(BSplineCurve2d planar, MakeBSplineCurve(degree, data.Knots, std::move(data.Flat)));
    STEREON_TRY(BSplineCurve2d torus,
                MakeBSplineCurve(degree, std::move(data.Knots), std::move(data.Tube)));
    auto branch = Crossing(Curve(std::move(space)), Curve2d(std::move(planar)),
                           Curve2d(std::move(torus)), Interval{0.0, 1.0});
    branch.Bound = data.Bound;
    return branch;
}

/// Retry on insufficient coverage/certification; any other error is fatal.
/// Preserve the final failure instead of replacing it with a generic budget error.
[[nodiscard]] inline Result<IntersectionBranch>
CertifiedNodePiece(const TorusNodeSection& n, const Surface& flat, const Surface& tube,
                   const bool second, const double side, const Context& ctx)
{
    constexpr std::size_t initial = 16;
    constexpr std::size_t budget = 512;
    for (std::size_t count = initial;; count *= 2) {
        auto data = NodeSpline(n, flat, tube, second, side, count, ctx);
        if (data) {
            return PublishNodePiece(std::move(*data));
        }
        if (count >= budget || data.error().GetCode() != ErrorCode::CertificationFailed) {
            return std::unexpected(data.error());
        }
    }
}

/// Verify the actual clamped spline endpoints form the planned graph:
/// both lobes close at their respective seam and share only the node.
[[nodiscard]] inline bool NodeConnected(const SurfaceSurfaceIntersection& result,
                                        const Point3& node, const double resolution)
{
    const auto at = [&](std::size_t branch, double s) {
        return Eval(result.Branches[branch].Curve3d, s);
    };
    const Point3 positive = at(0, 0.0);
    const Point3 negative = at(2, 0.0);
    const bool joins = at(0, 1.0) == node && at(1, 0.0) == node && at(2, 1.0) == node &&
                       at(3, 0.0) == node && at(1, 1.0) == positive && at(3, 1.0) == negative;
    return joins && Distance(positive, node) > resolution &&
           Distance(negative, node) > resolution && Distance(positive, negative) > resolution;
}

/// Four pieces or a typed failure; no partial successful graph.
[[nodiscard]] inline Result<SurfaceSurfaceIntersection> BuildTorusNode(const TorusNodeSection& n,
                                                                       const Surface& flat,
                                                                       const Surface& tube,
                                                                       const Context& ctx)
{
    SurfaceSurfaceIntersection result;
    for (const double side : {1.0, -1.0}) {
        for (const bool second : {false, true}) {
            STEREON_TRY(IntersectionBranch branch,
                        CertifiedNodePiece(n, flat, tube, second, side, ctx));
            result.Branches.push_back(std::move(branch));
        }
    }
    if (!NodeConnected(result, n.Node, ctx.GetResolution())) {
        return Fail(ErrorCode::CertificationFailed,
                    "Intersect: inner torus node endpoints do not form the certified graph");
    }
    return result;
}

} // namespace
} // namespace Stereon::Detail
