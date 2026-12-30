// SPDX-FileCopyrightText: 2026 Onur Tuncer and Stereon contributors
// SPDX-License-Identifier: MPL-2.0
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

// The pcurve of a planar conic lying on a sphere or an ellipsoid, in the
// surface's longitude and latitude chart: not a conic in (u, v), but the
// cubic interpolant through the conic's longitudes and latitudes, sampled
// more densely until CertifyDeviation proves it within half the Context's
// resolution of the surface (ADR-0009, D3), each piece between the
// crossings of the chart's seam and at its passes through a pole of the
// chart, where the longitude jumps by a half turn: each piece ends there at
// the longitude's limit from its side, at the latitude of the pole.
//
// Included in the purview of the handlers' implementation units, after
// `import :Dispatch;` and Analytic.hpp, with <algorithm>, <cmath>, <cstddef>, <utility> and
// <vector> and the private Profiling.hpp adapter in their global module
// fragment. Everything is in an anonymous
// namespace, so each unit gets its own copy.

#pragma once

namespace Stereon::Detail {
namespace {

/// A planar conic as C + P cos t + Q sin t: a circle or an ellipse, P and Q
/// conjugate semi-diameters.
struct Oval {
    Point3 Center;
    Vec3 P;
    Vec3 Q;
};

/// A circle as an oval: its radius along each axis.
[[nodiscard]] inline Oval OvalOf(const Circle& c)
{
    return {c.Center, c.Radius * c.XAxis, c.Radius * c.YAxis};
}

/// An ellipse as an oval: its semi-axes along its axes.
[[nodiscard]] inline Oval OvalOf(const Ellipse& e)
{
    return {e.Center, e.MajorRadius * e.XAxis, e.MinorRadius * e.YAxis};
}

/// The chart's frame: the surface's X and Y axes, its axis as the evaluator
/// takes it, its centre and its semi-axes (the radius three times for a
/// sphere).
struct OvalChart {
    Point3 Center;
    Vec3 X;
    Vec3 Y;
    Vec3 Z;
    Vec3 Semi;
};

/// An ellipsoid's chart.
[[nodiscard]] inline OvalChart ChartOf(const Ellipsoid& e)
{
    return {e.Center, e.XAxis, e.YAxis, Axis(e), Vec3{e.A, e.B, e.C}};
}

/// A sphere's chart, its radius as each semi-axis.
[[nodiscard]] inline OvalChart ChartOf(const Sphere& s)
{
    return {s.Center, s.XAxis, s.YAxis, Axis(s), Vec3{s.Radius, s.Radius, s.Radius}};
}

/// A direction in the chart's frame, divided by the semi-axes.
[[nodiscard]] inline Vec3 OvalLocal(const OvalChart& f, const Vec3& w)
{
    return {Dot(w, f.X) / f.Semi.X, Dot(w, f.Y) / f.Semi.Y, Dot(w, f.Z) / f.Semi.Z};
}

/// The longitude and latitude at the conic's angle t, with their rates:
/// s = (x / A, y / B, z / C) lies on the unit sphere, u = atan2(s2, s1),
/// v = atan2(s3, |(s1, s2)|).
struct OvalUv {
    Point2 At;
    Vec2 Rate;
};

/// The longitude and latitude at t, and their rates.
[[nodiscard]] inline OvalUv OvalUvAt(const OvalChart& f, const Oval& o, const double t)
{
    const double c = std::cos(t);
    const double sn = std::sin(t);
    const Vec3 s = OvalLocal(f, (o.Center - f.Center) + c * o.P + sn * o.Q);
    const Vec3 ds = OvalLocal(f, c * o.Q - sn * o.P);
    const double radial2 = s.X * s.X + s.Y * s.Y;
    const double radial = std::sqrt(radial2);
    const double length2 = radial2 + s.Z * s.Z;
    const double du = (s.X * ds.Y - s.Y * ds.X) / radial2;
    const double dv = (ds.Z * radial2 - s.Z * (s.X * ds.X + s.Y * ds.Y)) / (length2 * radial);
    return {Point2{WrappedAngle(s.Y, s.X), std::atan2(s.Z, radial)}, Vec2{du, dv}};
}

/// How near the chart's polar axis, in space, a pass of the conic is taken
/// as one through the pole: an eighth of the resolution, well inside the
/// half of it that the pcurve is certified to (FitCertifiedOvalPcurve).
[[nodiscard]] inline double PoleReach(const Context& ctx)
{
    return 0.125 * ctx.GetResolution();
}

/// The conic's offset from the chart's centre across its polar axis, in
/// space, at the conic's angle t.
[[nodiscard]] inline Vec2 AcrossPoleAxis(const OvalChart& f, const Oval& o, const double t)
{
    const Vec3 w = (o.Center - f.Center) + std::cos(t) * o.P + std::sin(t) * o.Q;
    return {Dot(w, f.X), Dot(w, f.Y)};
}

/// The angle in [lo, hi] nearest the polar axis, by golden-section search
/// on the squared offset, a trigonometric polynomial of degree two with at
/// most two minima a turn.
[[nodiscard]] inline double NearestPoleAxis(const OvalChart& f, const Oval& o, double lo, double hi)
{
    const auto offset2 = [&](const double t) { return LengthSquared(AcrossPoleAxis(f, o, t)); };
    const double golden = 0.5 * (std::sqrt(5.0) - 1.0);
    for (int k = 0; k < 96 && lo < hi; ++k) {
        const double a = hi - golden * (hi - lo);
        const double b = lo + golden * (hi - lo);
        (offset2(a) <= offset2(b) ? hi : lo) = offset2(a) <= offset2(b) ? b : a;
    }
    return 0.5 * (lo + hi);
}

/// Where the conic passes through a pole of the chart, within `reach` of
/// its polar axis in space, in [0, 2 pi), in order: the minima of the
/// offset from the axis, bracketed on 64 samples and refined.
[[nodiscard]] inline std::vector<double> OvalPoleCrossings(const OvalChart& f, const Oval& o,
                                                           const double reach)
{
    constexpr int Samples = 64;
    const double step = CirclePeriod / Samples;
    const auto offset2 = [&](const int k) {
        return LengthSquared(AcrossPoleAxis(f, o, step * static_cast<double>(k)));
    };
    std::vector<double> crossings;
    for (int k = 0; k < Samples; ++k) {
        if (offset2(k) <= offset2(k - 1) && offset2(k) < offset2(k + 1)) {
            const double t = NearestPoleAxis(f, o, step * (k - 1), step * (k + 1));
            if (Length(AcrossPoleAxis(f, o, t)) <= reach) {
                crossings.push_back(t - CirclePeriod * std::floor(t / CirclePeriod));
            }
        }
    }
    std::ranges::sort(crossings);
    return crossings;
}

/// The longitude and latitude at the pole the conic passes at t, as their
/// limits on the piece that leaves it (`after`) or reaches it, with their
/// rates. Near the pole the conic's offset across the axis is a tau + b
/// tau^2 / 2, tau = t - t_p, so the longitude tends to the angle of +-a and
/// turns at cross(a, b) / (2 |a|^2) on either side, and the latitude moves
/// off the pole at |a|.
[[nodiscard]] inline OvalUv PoleLimit(const OvalChart& f, const Oval& o, const double t,
                                      const bool after)
{
    const double c = std::cos(t);
    const double sn = std::sin(t);
    const Vec3 s = OvalLocal(f, (o.Center - f.Center) + c * o.P + sn * o.Q);
    const Vec3 ds = OvalLocal(f, c * o.Q - sn * o.P);
    const Vec3 dds = OvalLocal(f, -(c * o.P + sn * o.Q));
    const double side = after ? 1.0 : -1.0;
    const double a2 = ds.X * ds.X + ds.Y * ds.Y;
    const double du = (ds.X * dds.Y - ds.Y * dds.X) / (2.0 * a2);
    const double dv = -side * std::sqrt(a2) / s.Z;
    const double pole = std::copysign(0.5 * std::numbers::pi, s.Z);
    return {Point2{WrappedAngle(side * ds.Y, side * ds.X), pole}, Vec2{du, dv}};
}

/// Where the conic crosses the chart's seam, the half-plane of local y = 0
/// and x > 0, in [0, 2 pi), in order. A touch of the seam is not a
/// crossing: the pcurve there reaches u = 0 or 2 pi and turns back.
[[nodiscard]] inline std::vector<double> OvalSeamCrossings(const OvalChart& f, const Oval& o)
{
    const double c = Dot(o.Center - f.Center, f.Y);
    const double a = Dot(o.P, f.Y);
    const double b = Dot(o.Q, f.Y);
    const double r = std::hypot(a, b);
    std::vector<double> crossings;
    if (!(r > std::abs(c))) {
        return crossings;
    }
    const double phi = std::atan2(b, a);
    const double alpha = std::acos(-c / r);
    for (const double t : {phi + alpha, phi - alpha}) {
        const double placed = t - CirclePeriod * std::floor(t / CirclePeriod);
        const Vec3 at = (o.Center - f.Center) + std::cos(placed) * o.P + std::sin(placed) * o.Q;
        if (Dot(at, f.X) > 0.0) {
            crossings.push_back(placed);
        }
    }
    std::ranges::sort(crossings);
    return crossings;
}

/// The longitudes along a piece, unwrapped from its middle, which lies off
/// the seam, and clamped into the base turn: at a piece's ends on the seam
/// they reach 0 or 2 pi to rounding. An end within `reach` of the polar
/// axis is treated as a pole only by callers that explicitly enable pole
/// splitting (OvalPoleCrossings); use the one-sided limit (PoleLimit).
[[nodiscard]] inline std::vector<OvalUv> OvalSamples(const OvalChart& f, const Oval& o,
                                                     const Interval& piece, const std::size_t n,
                                                     const double reach)
{
    STEREON_PROFILE_SCOPE("SSI: sample oval pcurve");
    std::vector<OvalUv> samples(n + 1);
    const double width = piece.GetUpper() - piece.GetLower();
    for (std::size_t k = 0; k <= n; ++k) {
        const double t =
            k == n ? piece.GetUpper()
                   : piece.GetLower() + width * (static_cast<double>(k) / static_cast<double>(n));
        if (reach > 0.0 && (k == 0 || k == n) && Length(AcrossPoleAxis(f, o, t)) <= reach) {
            samples[k] = PoleLimit(f, o, t, k == 0);
        } else {
            samples[k] = OvalUvAt(f, o, t);
        }
    }
    const auto unwrap = [&](const std::size_t from, const std::size_t to) {
        const double near = samples[from].At.X;
        double& u = samples[to].At.X;
        u -= CirclePeriod * std::round((u - near) / CirclePeriod);
    };
    const std::size_t middle = n / 2;
    for (std::size_t k = middle + 1; k <= n; ++k) {
        unwrap(k - 1, k);
    }
    for (std::size_t k = middle; k-- > 0;) {
        unwrap(k + 1, k);
    }
    for (OvalUv& s : samples) {
        s.At.X = std::clamp(s.At.X, 0.0, CirclePeriod);
    }
    return samples;
}

/// The pieces of the conic's angle between seam crossings: the whole turn
/// when it crosses none, from a crossing round to the next otherwise.
[[nodiscard]] inline std::vector<Interval> OvalPieces(const std::vector<double>& crossings)
{
    if (crossings.empty()) {
        return {Interval{0.0, CirclePeriod}};
    }
    std::vector<Interval> pieces;
    for (std::size_t i = 0; i < crossings.size(); ++i) {
        const double end =
            i + 1 < crossings.size() ? crossings[i + 1] : crossings.front() + CirclePeriod;
        pieces.emplace_back(crossings[i], end);
    }
    return pieces;
}

/// The cubic interpolant through the samples of a piece, on the conic's own
/// angle; nothing at a sample on a pole to rounding, where the longitude's
/// rate is 0 / 0. The control points are held in the base turn
/// (HoldInBaseTurn), and the caller certifies the curve as held.
[[nodiscard]] inline Result<std::optional<Curve2d>>
OvalInterpolant(const std::vector<OvalUv>& samples, const Interval& piece)
{
    STEREON_PROFILE_SCOPE("SSI: interpolate oval pcurve");
    for (const OvalUv& s : samples) {
        if (!std::isfinite(s.Rate.X) || !std::isfinite(s.Rate.Y)) {
            return std::optional<Curve2d>{};
        }
    }
    std::vector<Point2> points;
    points.reserve(samples.size());
    for (const OvalUv& s : samples) {
        points.push_back(s.At);
    }
    // The fit runs on [0, 1], `width` times faster than the angle.
    const double width = piece.GetUpper() - piece.GetLower();
    const EndDerivatives2d ends{width * samples.front().Rate, width * samples.back().Rate};
    STEREON_TRY(const CurveFit2d fit, Interpolate(points, 3, ends, Parametrization::Uniform));
    STEREON_TRY(BSplineCurve2d pcurve, Reparametrized(fit.Curve, piece));
    HoldInBaseTurn(pcurve);
    return std::optional<Curve2d>{Curve2d(std::move(pcurve))};
}

/// A fitted pcurve and the certificate of that very curve over the fit range.
struct CertifiedOvalFit {
    Curve2d Pcurve;
    DeviationCertificate Certificate;
};

/// Try a unit-speed parallel in the canonical longitude chart. The
/// analytical midpoint supplies the phase, and the existing seam piece
/// determines the admissible lift. A clipped phase is only a candidate.
[[nodiscard]] inline std::optional<Curve2d> CanonicalParallel(const AnalyticOvalSample& mid,
                                                              const Interval& piece)
{
    if (mid.Tangent.X == 0.0) {
        return std::nullopt;
    }
    const double sense = mid.Tangent.X > 0.0 ? 1.0 : -1.0;
    const double lo = sense > 0.0 ? -piece.GetLower() : piece.GetUpper();
    const double hi =
        sense > 0.0 ? CirclePeriod - piece.GetUpper() : CirclePeriod + piece.GetLower();
    if (lo > hi) {
        return std::nullopt;
    }
    const double origin = std::clamp(mid.Value.X - sense * Midpoint(piece), lo, hi);
    const Line2d line{Point2{origin, mid.Value.Y}, Vec2{sense, 0.0}};
    const Interval longitude{0.0, CirclePeriod};
    if (!Contains(longitude, Eval(line, piece.GetLower()).X) ||
        !Contains(longitude, Eval(line, piece.GetUpper()).X) ||
        std::abs(mid.Value.Y) >= SpherePoleLatitude) {
        return std::nullopt;
    }
    return Curve2d{line};
}

/// A bounded production attempt for regular, nearly parallel oval charts.
/// The normalized-map proof establishes radial regularity; its midpoint
/// only proposes a line. Independently certify the actual stored Line2d
/// using the coefficient proof, never transferring the normalized-map
/// bound to a different parameter curve. Refusal preserves spline fitting.
[[nodiscard]] inline std::optional<CertifiedOvalFit> TryAnalyticParallel(const Curve& conic,
                                                                         const Surface& surface,
                                                                         const Interval& piece,
                                                                         const Context& ctx)
{
    STEREON_PROFILE_SCOPE("SSI: analytic parallel attempt");
    const double target = 0.5 * ctx.GetResolution();
    const auto proof = ProveAnalyticOval(conic, surface, target);
    if (!proof) {
        STEREON_PROFILE_COUNTER("SSI analytic parallel outcome", 1);
        return std::nullopt;
    }
    const auto mid = EvaluateAnalyticOval(proof->Map, Midpoint(piece));
    if (!mid) {
        STEREON_PROFILE_COUNTER("SSI analytic parallel outcome", 2);
        return std::nullopt;
    }
    auto line = CanonicalParallel(*mid, piece);
    if (!line) {
        STEREON_PROFILE_COUNTER("SSI analytic parallel outcome", 3);
        return std::nullopt;
    }
    const auto certificate = TryClosedFormDeviation(conic, surface, *line, piece, target);
    if (!certificate) {
        STEREON_PROFILE_COUNTER("SSI analytic parallel outcome", 4);
        return std::nullopt;
    }
    STEREON_PROFILE_COUNTER("SSI analytical parallel success", 1);
    STEREON_PROFILE_COUNTER("SSI analytic parallel outcome", 0);
    return CertifiedOvalFit{std::move(*line), *certificate};
}

/// The pcurve on the surface over a piece: samples doubled from 32 to 2^14
/// until the interpolant is proved within half the Context's resolution of
/// the surface along the conic. Only callers that split the chart at poles
/// opt into one-sided endpoint limits with a positive poleReach. Other
/// callers retain the original sampling and fail-closed behavior.
/// Past the budget, or at a sample within rounding of a pole
/// inside the piece, IntersectionFailed: the conic passes so near a pole
/// that its longitude turns by a half turn in a short distance.
[[nodiscard]] inline Result<CertifiedOvalFit>
FitCertifiedOvalPcurve(const OvalChart& f, const Oval& o, const Curve& conic,
                       const Surface& surface, const Interval& piece, const Context& ctx,
                       const std::string_view handler, const double poleReach = 0.0)
{
    STEREON_PROFILE_SCOPE("SSI: fit and certify oval pcurve");
    const double target = 0.5 * ctx.GetResolution();
    for (std::size_t n = 32; n <= (std::size_t{1} << 14); n *= 2) {
        STEREON_PROFILE_SCOPE("SSI: oval fit attempt");
        STEREON_PROFILE_COUNTER("SSI oval attempted intervals", n);
        STEREON_TRY(const std::optional<Curve2d> pcurve,
                    OvalInterpolant(OvalSamples(f, o, piece, n, poleReach), piece));
        if (!pcurve) {
            STEREON_PROFILE_COUNTER("SSI oval fit outcome", 2);
            break;
        }
        const Result<DeviationCertificate> proved =
            CertifyDeviation(conic, surface, *pcurve, piece, target);
        if (proved) {
            STEREON_PROFILE_COUNTER("SSI oval fit outcome", 0);
            STEREON_PROFILE_COUNTER("SSI oval accepted intervals", n);
            return CertifiedOvalFit{*pcurve, *proved};
        }
        STEREON_PROFILE_COUNTER("SSI oval fit outcome", 1);
        if (proved.error().GetCode() != ErrorCode::CertificationFailed) {
            return std::unexpected(proved.error());
        }
    }
    return Fail(ErrorCode::IntersectionFailed,
                std::string(handler) +
                    ": the curve passes within rounding of a pole of the surface's chart, where "
                    "its pcurve has no longitude, and could not be certified (ADR-0009)");
}

/// Callers that do not carry a proof into branch construction keep the
/// original curve-only interface and certify as before.
[[nodiscard]] inline Result<Curve2d> FittedOvalPcurve(const OvalChart& f, const Oval& o,
                                                      const Curve& conic, const Surface& surface,
                                                      const Interval& piece, const Context& ctx,
                                                      const std::string_view handler)
{
    STEREON_TRY(CertifiedOvalFit fit,
                FitCertifiedOvalPcurve(f, o, conic, surface, piece, ctx, handler));
    return std::move(fit.Pcurve);
}

} // namespace
} // namespace Stereon::Detail
