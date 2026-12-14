// SPDX-FileCopyrightText: 2026 Onur Tuncer and Stereon contributors
// SPDX-License-Identifier: MPL-2.0

module;

// GCC 16 requires a contract anchor in importing module implementation units.
#include <Stereon/Core/Contracts.hpp>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <optional>
#include <vector>

module Stereon.Surface;

import :AnalyticOval;
import :Certify;
import :Sphere;
import :Ellipsoid;

namespace Stereon::Detail {
namespace {

using W = BasicVec3<IntervalScalar>;
using S = IntervalScalar;

/// A conservative prototype scale guard, before any interval arithmetic.
[[nodiscard]] bool Safe(const Vec3& v)
{
    constexpr double limit = 0x1p100;
    return std::abs(v.X) <= limit && std::abs(v.Y) <= limit && std::abs(v.Z) <= limit;
}

/// Convert exact stored doubles to point intervals.
[[nodiscard]] W WideVector(const Vec3& v)
{
    return {S{v.X}, S{v.Y}, S{v.Z}};
}

/// Choose a rounded representative; the proof accounts for its mismatch.
[[nodiscard]] Vec3 Representative(const W& v)
{
    return {Midpoint(v.X.Value), Midpoint(v.Y.Value), Midpoint(v.Z.Value)};
}

/// Squared Euclidean length without the dependency of x*x over intervals.
[[nodiscard]] Interval Norm2(const W& v)
{
    return Squared(v.X.Value) + Squared(v.Y.Value) + Squared(v.Z.Value);
}

/// Outward enclosure of a vector norm.
[[nodiscard]] Interval Norm(const W& v)
{
    const auto n = Norm2(v);
    return Sqrt(Interval{std::max(0.0, n.GetLower()), n.GetUpper()});
}

/// The XY part, used to certify the chart's distance from a pole.
[[nodiscard]] W Horizontal(const W& v)
{
    return {v.X, v.Y, S{}};
}

/// Fourier coefficients of ||d + a cos t + b sin t|| squared.
[[nodiscard]] std::array<Interval, 5> Harmonics(const W& d, const W& a, const W& b)
{
    const Interval aa = Norm2(a);
    const Interval bb = Norm2(b);
    const Interval half{0.5};
    const Interval two{2.0};
    return {Norm2(d) + half * (aa + bb), two * Dot(d, a).Value, two * Dot(d, b).Value,
            half * (aa - bb), Dot(a, b).Value};
}

/// Outward square root of a sum known mathematically nonnegative.
[[nodiscard]] Interval NonnegativeRoot(const Interval& v)
{
    return Sqrt(Interval{std::max(0.0, v.GetLower()), v.GetUpper()});
}

/// Sum of the two harmonic amplitudes, each rigorously enclosed.
[[nodiscard]] Interval Amplitude(const std::array<Interval, 5>& h)
{
    return NonnegativeRoot(Squared(h[1]) + Squared(h[2])) +
           NonnegativeRoot(Squared(h[3]) + Squared(h[4]));
}

/// Whole-turn radial squared lower bound for the actual stored map.
[[nodiscard]] double RadialLower(const W& d, const W& a, const W& b)
{
    const auto h = Harmonics(Horizontal(d), Horizontal(a), Horizontal(b));
    return (h[0] - Amplitude(h)).GetLower();
}

/// Matrix times vector, with columns containing exact geometry.
[[nodiscard]] W ApplyFrame(const std::array<W, 3>& f, const W& v)
{
    return v.X * f[0] + v.Y * f[1] + v.Z * f[2];
}

/// Three interval Cramer's-rule solves, then stored binary64 coefficients.
[[nodiscard]] std::optional<AnalyticOvalCoefficients> ConstructMap(const std::array<W, 3>& f,
                                                                 const std::array<W, 3>& delta)
{
    const std::array rows{Cross(f[1], f[2]), Cross(f[2], f[0]), Cross(f[0], f[1])};
    const S det = Dot(f[0], rows[0]);
    constexpr double determinantFloor = 0x1p-100;
    if (!(det.Value.GetLower() > determinantFloor || det.Value.GetUpper() < -determinantFloor)) {
        return std::nullopt;
    }
    std::array<Vec3, 3> stored{};
    for (std::size_t i = 0; i < stored.size(); ++i) {
        const W enclosed{Dot(rows[0], delta[i]) / det, Dot(rows[1], delta[i]) / det,
                         Dot(rows[2], delta[i]) / det};
        stored[i] = Representative(enclosed);
        if (!Safe(stored[i])) {
            return std::nullopt;
        }
    }
    return AnalyticOvalCoefficients{stored[0], stored[1], stored[2]};
}

/// Prove both normalization residual and mismatch of rounded coefficients.
[[nodiscard]] std::optional<AnalyticOvalProof> ProveMap(const std::array<W, 3>& f,
                                                       const std::array<W, 3>& delta,
                                                       const AnalyticOvalCoefficients& map,
                                                       const double target)
{
    if (!Safe(map.Constant) || !Safe(map.Cosine) || !Safe(map.Sine)) {
        return std::nullopt;
    }
    const W d = WideVector(map.Constant);
    const W a = WideVector(map.Cosine);
    const W b = WideVector(map.Sine);
    const double radial = RadialLower(d, a, b);
    if (!(radial > 0.0)) {
        return std::nullopt;
    }
    const auto h = Harmonics(d, a, b);
    const Interval osc = Amplitude(h);
    const double lower = std::max(radial, (h[0] - osc).GetLower());
    const Interval radius = Sqrt(Interval{lower});
    const Interval k0 = h[0] - Interval{1.0};
    const double abs0 = std::max(std::abs(k0.GetLower()), std::abs(k0.GetUpper()));
    const Interval normal = (Interval{abs0} + osc) / (Interval{1.0} + radius);
    const Interval frobenius = Sqrt(Norm2(f[0]) + Norm2(f[1]) + Norm2(f[2]));
    const Interval mismatch = Norm(delta[0] - ApplyFrame(f, d)) +
                              Norm(delta[1] - ApplyFrame(f, a)) + Norm(delta[2] - ApplyFrame(f, b));
    const double bound = (mismatch + frobenius * normal).GetUpper();
    if (!std::isfinite(bound) || bound > target) {
        return std::nullopt;
    }
    return AnalyticOvalProof{map, bound, radial};
}

/// Construct and prove a map from enclosed frame and curve coefficients.
[[nodiscard]] std::optional<AnalyticOvalProof> ProveData(const std::array<W, 3>& frame,
                                                        const std::array<W, 3>& delta,
                                                        const double target,
                                                        const AnalyticOvalCoefficients* stored)
{
    if (!(std::isfinite(target) && target > 0.0)) {
        return std::nullopt;
    }
    const auto candidate = ConstructMap(frame, delta);
    if (!candidate) {
        return std::nullopt;
    }
    return ProveMap(frame, delta, stored == nullptr ? *candidate : *stored, target);
}

/// Surface chart data with actual axis cross product and radii enclosed.
struct FrameData {
    W Center;
    std::array<W, 3> Columns;
};

/// Construct a frame only for safe positive radii and finite stored axes.
[[nodiscard]] std::optional<FrameData>
FrameOf(const Point3& center, const Vec3& x, const Vec3& y, const Vec3& radii,
        const bool rightHanded)
{
    if (!Safe(ToVec(center)) || !Safe(x) || !Safe(y) || !Safe(radii) ||
        !(radii.X > 0.0 && radii.Y > 0.0 && radii.Z > 0.0)) {
        return std::nullopt;
    }
    const W wx = WideVector(x);
    const W wy = WideVector(y);
    const W z = rightHanded ? Cross(wx, wy) : -Cross(wx, wy);
    return FrameData{WideVector(ToVec(center)), {S{radii.X} * wx, S{radii.Y} * wy,
                                                S{radii.Z} * z}};
}

/// The actual stored sphere or ellipsoid chart.
[[nodiscard]] std::optional<FrameData> FrameOf(const Surface& surface)
{
    if (const auto* s = surface.Target<Sphere>()) {
        return FrameOf(s->Center, s->XAxis, s->YAxis, Vec3{s->Radius, s->Radius, s->Radius},
                       s->RightHanded);
    }
    if (const auto* e = surface.Target<Ellipsoid>()) {
        return FrameOf(e->Center, e->XAxis, e->YAxis, Vec3{e->A, e->B, e->C}, e->RightHanded);
    }
    return std::nullopt;
}

/// Enclose the actual conic products, never their prematurely rounded values.
[[nodiscard]] std::optional<AnalyticOvalProof> ProveConic(const FrameData& f, const Point3& center,
                                                         const Vec3& x, const Vec3& y,
                                                         const double major, const double minor,
                                                         const double target)
{
    if (!Safe(ToVec(center)) || !Safe(x) || !Safe(y) || !Safe(Vec3{major, minor, 0.0}) ||
        !(major > 0.0 && minor > 0.0)) {
        return std::nullopt;
    }
    const std::array delta{WideVector(ToVec(center)) - f.Center, S{major} * WideVector(x),
                           S{minor} * WideVector(y)};
    // Reject large products before Cramer's-rule cross products.
    for (const W& v : f.Columns) {
        if (!Safe(Representative(v))) {
            return std::nullopt;
        }
    }
    for (const W& v : delta) {
        if (!Safe(Representative(v))) {
            return std::nullopt;
        }
    }
    return ProveData(f.Columns, delta, target, nullptr);
}

/// Adjacent binary64 bounds enclosing mathematical pi.
constexpr Interval Pi{0x1.921fb54442d18p+1, 0x1.921fb54442d19p+1};

/// Alternating atan series on [-1/2,1/2], 32 terms, with uniform remainder
/// < 2^-64. No assumption about the accuracy of platform atan2 is needed.
[[nodiscard]] Interval AtanSmall(const Interval& x)
{
    const Interval xx = Squared(x);
    Interval power = x;
    Interval sum{0.0};
    for (int n = 0; n < 32; ++n) {
        const Interval term = power / Interval{static_cast<double>(2 * n + 1)};
        sum = n % 2 == 0 ? sum + term : sum - term;
        power = power * xx;
    }
    return sum + Interval{-0x1p-64, 0x1p-64};
}

/// atan on a positive unit argument using a pi/4 reduction when needed.
[[nodiscard]] Interval AtanUnit(const Interval& x)
{
    if (x.GetUpper() <= 0.5) {
        return AtanSmall(x);
    }
    return Pi / Interval{4.0} + AtanSmall((x - Interval{1.0}) / (x + Interval{1.0}));
}

/// atan at one finite endpoint, using reciprocal and reflection identities.
[[nodiscard]] Interval AtanPoint(const double x)
{
    const double magnitude = std::abs(x);
    const Interval positive = magnitude <= 1.0 ? AtanUnit(Interval{magnitude})
                                               : Pi / Interval{2.0} -
                                                     AtanUnit(Interval{1.0} / Interval{magnitude});
    return x < 0.0 ? -positive : positive;
}

/// Monotonicity gives the enclosure of atan on a finite interval.
[[nodiscard]] Interval AtanRange(const Interval& x)
{
    if (!x.IsBounded()) {
        return {-Pi.GetUpper() / 2.0, Pi.GetUpper() / 2.0};
    }
    return Hull(AtanPoint(x.GetLower()), AtanPoint(x.GetUpper()));
}

/// Canonical longitude without crossing the positive-X seam.
[[nodiscard]] std::optional<Interval> Longitude(const W& w, const OvalLongitudeChart chart)
{
    const Interval x = w.X.Value;
    const Interval y = w.Y.Value;
    if (chart == OvalLongitudeChart::SeamCentered) {
        if (x.GetLower() > 0.0) {
            return AtanRange(y / x);
        }
        return std::nullopt;
    }
    if (y.GetLower() > 0.0) {
        return Pi / Interval{2.0} - AtanRange(x / y);
    }
    if (y.GetUpper() < 0.0) {
        return Interval{1.5} * Pi - AtanRange(x / y);
    }
    if (x.GetUpper() < 0.0) {
        return Pi + AtanRange(y / x);
    }
    return std::nullopt;
}

/// The inverse-chart Jacobian at w; positive radial bounds guard division.
[[nodiscard]] AnalyticOvalJet ChartJet(const W& w, const W& tangent, const Interval& u,
                                       const Interval& radial2, const Interval& norm2)
{
    const Interval rho = Sqrt(radial2);
    const Interval x = w.X.Value;
    const Interval y = w.Y.Value;
    const Interval z = w.Z.Value;
    const Interval divisor = rho * norm2;
    const std::array du{-y / radial2, x / radial2, Interval{0.0}};
    const std::array dv{-z * x / divisor, -z * y / divisor, rho / norm2};
    const auto along = [&](const std::array<Interval, 3>& j) {
        return j[0] * tangent.X.Value + j[1] * tangent.Y.Value + j[2] * tangent.Z.Value;
    };
    return AnalyticOvalJet{Box2{u, AtanRange(z / rho)}, du, dv, along(du), along(dv)};
}

/// Classify only when the entire interval image is proved inside or outside.
[[nodiscard]] OvalClipKind Classify(const AnalyticOvalCoefficients& map, const Interval& range,
                                    const Box2& box, const OvalLongitudeChart chart)
{
    const auto jet = EncloseAnalyticOval(map, range, chart);
    if (!jet) {
        return OvalClipKind::Unresolved;
    }
    if (Contains(box.X, jet->Value.X) && Contains(box.Y, jet->Value.Y)) {
        return OvalClipKind::Inside;
    }
    if (!Intersects(box.X, jet->Value.X) || !Intersects(box.Y, jet->Value.Y)) {
        return OvalClipKind::Outside;
    }
    return OvalClipKind::Unresolved;
}

} // namespace

std::optional<AnalyticOvalProof> ProveAnalyticOval(const AnalyticOvalData& data,
                                                   const double target,
                                                   const AnalyticOvalCoefficients* stored)
{
    if (!Safe(ToVec(data.Center)) || !Safe(ToVec(data.OvalCenter)) || !Safe(data.Cosine) ||
        !Safe(data.Sine) || !std::ranges::all_of(data.Frame, Safe)) {
        return std::nullopt;
    }
    const std::array frame{WideVector(data.Frame[0]), WideVector(data.Frame[1]),
                           WideVector(data.Frame[2])};
    const std::array delta{WideVector(ToVec(data.OvalCenter)) - WideVector(ToVec(data.Center)),
                           WideVector(data.Cosine), WideVector(data.Sine)};
    return ProveData(frame, delta, target, stored);
}

std::optional<AnalyticOvalProof> ProveAnalyticOval(const Curve& curve, const Surface& surface,
                                                   const double target)
{
    const auto f = FrameOf(surface);
    if (!f) {
        return std::nullopt;
    }
    if (const auto* c = curve.Target<Circle>()) {
        return ProveConic(*f, c->Center, c->XAxis, c->YAxis, c->Radius, c->Radius, target);
    }
    if (const auto* e = curve.Target<Ellipse>()) {
        return ProveConic(*f, e->Center, e->XAxis, e->YAxis, e->MajorRadius, e->MinorRadius, target);
    }
    return std::nullopt;
}

std::optional<AnalyticOvalJet> EncloseAnalyticOval(const AnalyticOvalCoefficients& map,
                                                    const Interval& range,
                                                    const OvalLongitudeChart chart)
{
    constexpr double maxAngle = 16.0;
    if (!Safe(map.Constant) || !Safe(map.Cosine) || !Safe(map.Sine) || range.IsEmpty() ||
        !Contains(Interval{-maxAngle, maxAngle}, range)) {
        return std::nullopt;
    }
    const W d = WideVector(map.Constant);
    const W a = WideVector(map.Cosine);
    const W b = WideVector(map.Sine);
    const S c = cos(S{range});
    const S s = sin(S{range});
    const W w = d + c * a + s * b;
    const W tangent = c * b - s * a;
    const Interval local = Norm2(Horizontal(w));
    const double lower = std::max(local.GetLower(), RadialLower(d, a, b));
    const auto u = Longitude(w, chart);
    if (!(lower > 0.0 && lower <= local.GetUpper()) || !u) {
        return std::nullopt;
    }
    const Interval radial2{lower, local.GetUpper()};
    const Interval total = radial2 + Squared(w.Z.Value);
    // Guard against subnormal division and excessively wide numerical scales.
    constexpr double denominatorFloor = 0x1p-100;
    if (!(total.GetLower() > denominatorFloor && radial2.GetLower() > denominatorFloor)) {
        return std::nullopt;
    }
    return ChartJet(w, tangent, *u, radial2, total);
}

std::optional<AnalyticOvalSample> EvaluateAnalyticOval(const AnalyticOvalCoefficients& map,
                                                      const double parameter,
                                                      const OvalLongitudeChart chart)
{
    if (!std::isfinite(parameter)) {
        return std::nullopt;
    }
    const auto jet = EncloseAnalyticOval(map, Interval{parameter}, chart);
    if (!jet || !jet->Value.X.IsBounded() || !jet->Value.Y.IsBounded() ||
        !jet->AlongU.IsBounded() || !jet->AlongV.IsBounded()) {
        return std::nullopt;
    }
    const Point2 value{Midpoint(jet->Value.X), Midpoint(jet->Value.Y)};
    const Vec2 tangent{Midpoint(jet->AlongU), Midpoint(jet->AlongV)};
    if (!Contains(jet->Value.X, value.X) || !Contains(jet->Value.Y, value.Y) ||
        !Contains(jet->AlongU, tangent.X) || !Contains(jet->AlongV, tangent.Y)) {
        return std::nullopt;
    }
    return AnalyticOvalSample{value, tangent, *jet};
}

OvalClipResult ClipAnalyticOval(const AnalyticOvalCoefficients& map, const Interval& range,
                               const Box2& box, const double parameterWidth,
                               const std::size_t budget, const OvalLongitudeChart chart)
{
    OvalClipResult result{{}, true};
    if (range.IsEmpty()) {
        return result;
    }
    if (!range.IsBounded() || !(parameterWidth > 0.0 && std::isfinite(parameterWidth))) {
        return {{{range, OvalClipKind::Unresolved}}, false};
    }
    std::vector<Interval> work{range};
    std::size_t visited = 0;
    while (!work.empty()) {
        const Interval span = work.back();
        work.pop_back();
        const OvalClipKind kind =
            visited < budget ? Classify(map, span, box, chart) : OvalClipKind::Unresolved;
        const double mid = Midpoint(span);
        if (kind == OvalClipKind::Unresolved && visited < budget &&
            Width(span) > parameterWidth && span.GetLower() < mid && mid < span.GetUpper()) {
            work.emplace_back(mid, span.GetUpper());
            work.emplace_back(span.GetLower(), mid);
        } else {
            result.Spans.push_back({span, kind});
            result.Complete = result.Complete && kind != OvalClipKind::Unresolved;
        }
        ++visited;
    }
    return result;
}

} // namespace Stereon::Detail
