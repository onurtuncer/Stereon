// SPDX-FileCopyrightText: 2026 Onur Tuncer and Stereon contributors
// SPDX-License-Identifier: MPL-2.0

/// Full repeated knots separate the quadratic Bezier spans.
[[nodiscard]] bool SeamBezierKnots(const BSplineSurface& s)
{
    const auto rows = PoleCountU(s);
    if (rows < 5 || rows % 2 == 0 || s.KnotsU[0] != s.KnotsU[2] ||
        s.KnotsU[rows] != s.KnotsU.back()) {
        return false;
    }
    for (std::size_t i = 3; i < rows; i += 2) {
        if (s.KnotsU[i] != s.KnotsU[i + 1]) {
            return false;
        }
    }
    return true;
}

/// Quadratic Bezier strips linear in v. Equal weights along each ruling
/// make its v parameter affine.
[[nodiscard]] bool RuledSeamLayout(const BSplineSurface& s, const Box2& requested)
{
    if (s.DegreeU != 2 || s.DegreeV != 1 || PoleCountV(s) != 2 || !SeamBezierKnots(s) ||
        !std::ranges::equal(s.KnotsV, std::array<double, 4>{0, 0, 1, 1})) {
        return false;
    }
    for (std::size_t i = 0; i < s.Weights.size(); i += 2) {
        if (s.Weights[i] != s.Weights[i + 1]) {
            return false;
        }
    }
    return SearchedDomain(s, requested) == Domain(s);
}

/// Enclose the pole offset from the common origin before projecting onto the support axis.
[[nodiscard]] Bounds SeamOffset(const Point3& p, const Point3& origin)
{
    return MinusOf(Exactly(ToVec(p)), Exactly(ToVec(origin)));
}

/// Plane control hull support in the chosen direction.
[[nodiscard]] double PlaneSupport(const BSplineSurface& plane, const Bounds& axis,
                                  const Point3& origin)
{
    double ceiling = -Infinity;
    for (const auto& p : plane.Poles) {
        ceiling = std::max(ceiling, DotOf(axis, SeamOffset(p, origin)).GetUpper());
    }
    return ceiling;
}

/// Index distance to the candidate row, identifying both ends for a seam.
[[nodiscard]] std::size_t DistanceFromRuling(std::size_t index, std::size_t ruling,
                                             std::size_t last)
{
    return ruling == 0 ? std::min(index, last - index)
                       : std::max(index, ruling) - std::min(index, ruling);
}

/// On either incident span the three height numerators relative to the farthest
/// plane pole are bounded below by -E, -E, H (weights included). At any
/// common point t^2 H <= E. Positive Bernstein weights then bound the
/// distance to the seam at the same v by (2t D1 + t^2 D2) wmax/wmin.
/// Every pole on every nonincident span is strictly beyond the plane hull.
[[nodiscard]] bool SeamCollar(const BSplineSurface& s, const BSplineSurface& plane,
                              const Vec3& normal, const double tolerance, const std::size_t ruling)
{
    const auto axis = Exactly(normal);
    const Point3& origin = s.Poles[2 * ruling];
    const double ceiling = PlaneSupport(plane, axis, origin);
    double deficit = 0.0;
    double interior = Infinity;
    double nearDistance = 0.0;
    double farDistance = 0.0;
    double least = Infinity;
    double greatest = 0.0;
    const auto last = PoleCountU(s) - 1;
    for (std::size_t i = 0; i < s.Poles.size(); ++i) {
        const auto row = DistanceFromRuling(i / 2, ruling, last);
        const double w = s.Weights.empty() ? 1.0 : s.Weights[i];
        least = std::min(least, w);
        greatest = std::max(greatest, w);
        const auto h = DotOf(axis, SeamOffset(s.Poles[i], origin));
        const auto gap = (h - Interval{ceiling}) * Interval{w};
        if (!gap.IsBounded()) {
            return false;
        }
        if (row <= 1) {
            deficit = std::max(deficit, -gap.GetLower());
        } else {
            interior = std::min(interior, gap.GetLower());
        }
        const auto delta = SeamOffset(s.Poles[i], s.Poles[2 * ruling + i % 2]);
        if (row == 1) {
            nearDistance = std::max(nearDistance, DistanceBetween(delta).GetUpper());
        } else if (row == 2) {
            farDistance = std::max(farDistance, DistanceBetween(delta).GetUpper());
        }
    }
    // A strip lying wholly in the tolerance slab is not an isolated ruling.
    const auto slab = Interval{tolerance} * DistanceBetween(axis) * Interval{greatest};
    if (!(interior > slab.GetUpper())) {
        return false;
    }
    const auto square = Interval{deficit} / Interval{interior};
    if (!square.IsBounded() || square.GetUpper() >= 1.0) {
        return false;
    }
    const auto t = Sqrt(Interval{0.0, square.GetUpper()});
    const auto reach = (Interval{2.0 * nearDistance} * t + square * Interval{farDistance}) *
                       Interval{greatest} / Interval{least};
    return reach.GetUpper() <= tolerance;
}

/// Sign of a transverse direction common to the two incident half-spans.
[[nodiscard]] int SeamOrientation(const Interval& first, const Interval& last)
{
    if (first.GetLower() > 0 && last.GetUpper() < 0) {
        return 1;
    }
    return first.GetUpper() < 0 && last.GetLower() > 0 ? -1 : 0;
}

/// The projected normal fixes the sign; the transverse part bounds its
/// angle to the common axis. This is a convex cone on either fixed side.
[[nodiscard]] bool AlignedSeamNormal(const Bounds& normal, const Bounds& axis, double angle)
{
    const auto projection = DotOf(axis, normal);
    const double lower = std::max(projection.GetLower(), -projection.GetUpper());
    if (!(lower > 0.0)) {
        return false;
    }
    const auto transverse = DistanceBetween(CrossOf(normal, axis));
    return transverse.GetUpper() <= (Interval{angle} * Interval{lower}).GetLower();
}

/// On the two sides of the seam the incident tangents must point to
/// opposite sides across the ruling. Bound their normal directions
/// over both end rows; equal along-ruling weights extend this to every v.
[[nodiscard]] bool SeamTangents(const BSplineSurface& strip, const Vec3& normal, const double angle,
                                const std::size_t ruling)
{
    const auto base = 2 * ruling;
    const auto previous = ruling == 0 ? strip.Poles.size() - 4 : base - 2;
    const auto along = SeamOffset(strip.Poles[base + 1], strip.Poles[base]);
    const auto across = CrossOf(Exactly(normal), along);
    const auto axis = Exactly(normal);
    int orientation = 0;
    for (std::size_t end = 0; end < 2; ++end) {
        const auto first = SeamOffset(strip.Poles[base + 2 + end], strip.Poles[base + end]);
        const auto last = SeamOffset(strip.Poles[previous + end], strip.Poles[base + end]);
        if (!AlignedSeamNormal(CrossOf(first, along), axis, angle) ||
            !AlignedSeamNormal(CrossOf(last, along), axis, angle)) {
            return false;
        }
        const auto left = DotOf(across, first);
        const auto right = DotOf(across, last);
        const int sign = SeamOrientation(left, right);
        if (sign == 0 || (end != 0 && orientation != sign)) {
            return false;
        }
        orientation = sign;
    }
    return true;
}

/// A bilinear chart's projected Jacobian is affine. Its four corner
/// determinants suffice to exclude a fold anywhere on the rectangle.
[[nodiscard]] bool RegularSeamPlane(const BSplineSurface& plane, const Vec3& axis, double angle)
{
    for (std::size_t v = 0; v < 2; ++v) {
        for (std::size_t u = 0; u < 2; ++u) {
            const auto du = SeamOffset(plane.Poles[2 + v], plane.Poles[v]);
            const auto dv = SeamOffset(plane.Poles[2 * u + 1], plane.Poles[2 * u]);
            const auto normal = CrossOf(du, dv);
            if (!(DotOf(Exactly(axis), normal).GetLower() > 0) ||
                !AlignedSeamNormal(normal, Exactly(axis), angle)) {
                return false;
            }
        }
    }
    return true;
}

/// Invert the affine part of the bilinear chart to propose an endpoint.
/// The actual bilinear patch and the entire pcurve are checked by Certify.
[[nodiscard]] Point2 SeamFoot(const Point3& point, const BSplineSurface& plane, const Vec3& n)
{
    const auto d = point - plane.Poles[0];
    const auto u = plane.Poles[2] - plane.Poles[0];
    const auto v = plane.Poles[1] - plane.Poles[0];
    const double det = Dot(n, n);
    return {Dot(Cross(d, v), n) / det, Dot(Cross(u, d), n) / det};
}

/// This proof uses the full closed strip and the full unit chart of an
/// unweighted bilinear patch. Clipped searches keep their own semantics.
[[nodiscard]] bool SeamPlaneLayout(const BSplineSurface& p, const Box2& requested)
{
    const std::array<double, 4> unit{0, 0, 1, 1};
    return p.DegreeU == 1 && p.DegreeV == 1 && p.Weights.empty() &&
           std::ranges::equal(p.KnotsU, unit) && std::ranges::equal(p.KnotsV, unit) &&
           SearchedDomain(p, requested) == Domain(p);
}

/// The entire proposed pcurve must stay inside the plane patch. Enclose
/// its endpoint using the direction actually stored in the returned line.
[[nodiscard]] bool InsideSeamChart(const Line2d& line)
{
    const Interval unit{0, 1};
    auto inside = [&](double start, double direction) {
        return std::isfinite(direction) && Contains(unit, start) &&
               Contains(unit, Interval{start} + Interval{direction});
    };
    return inside(line.Origin.X, line.Direction.X) && inside(line.Origin.Y, line.Direction.Y);
}

/// Return the common ruling when the tangent and collar bounds confine all contact
/// to this ruling within tolerance. Otherwise, defer to the generic search.
[[nodiscard]] std::optional<IntersectionBranch>
RulingContact(const BSplineSurface& s, const BSplineSurface& p, const Vec3& n,
              const std::size_t ruling, const double tolerance, const double angle)
{
    const auto a = SeamFoot(s.Poles[2 * ruling], p, n);
    const auto b = SeamFoot(s.Poles[2 * ruling + 1], p, n);
    const Line2d onPlane{a, b - a};
    const Interval range{0, 1};
    if (!InsideSeamChart(onPlane)) {
        return std::nullopt;
    }
    const Vec3 axis = n / Length(n);
    if (!RegularSeamPlane(p, axis, angle) || !SeamTangents(s, axis, angle, ruling)) {
        return std::nullopt;
    }
    if (!SeamCollar(s, p, axis, tolerance, ruling) && !SeamCollar(s, p, -axis, tolerance, ruling)) {
        return std::nullopt;
    }
    const auto along = s.Poles[2 * ruling + 1] - s.Poles[2 * ruling];
    const Line2d onStrip{{s.KnotsU[ruling + 2], 0}, {0, 1}};
    auto branch = Tangency(Curve(Line{s.Poles[2 * ruling], along}), Curve2d(onStrip),
                           Curve2d(onPlane), range);
    branch.Transition = SideTransition::Unresolved;
    return branch;
}

/// Test the shared ruling of each adjacent pair of quadratic spans. Row zero
/// represents the wrap only when the first and last rulings coincide.
[[nodiscard]] std::optional<IntersectionBranch>
RuledSeam(const BSplineSurface& s, const Box2& box, const BSplineSurface& p, const Box2& planeBox,
          const double tolerance, const double angle)
{
    if (!RuledSeamLayout(s, box) || !SeamPlaneLayout(p, planeBox)) {
        return std::nullopt;
    }
    const auto n = Cross(p.Poles[2] - p.Poles[0], p.Poles[1] - p.Poles[0]);
    if (!(Dot(n, n) > 0 && std::isfinite(Dot(n, n)))) {
        return std::nullopt;
    }
    const bool closed =
        s.Poles.front() == s.Poles[s.Poles.size() - 2] && s.Poles[1] == s.Poles.back();
    for (std::size_t row = closed ? 0 : 2; row + 1 < PoleCountU(s); row += 2) {
        if (auto branch = RulingContact(s, p, n, row, tolerance, angle)) {
            return branch;
        }
    }
    return std::nullopt;
}
