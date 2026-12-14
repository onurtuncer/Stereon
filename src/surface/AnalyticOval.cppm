// SPDX-FileCopyrightText: 2026 Onur Tuncer and Stereon contributors
// SPDX-License-Identifier: MPL-2.0

module;

#include <array>
#include <cstddef>
#include <optional>
#include <vector>

export module Stereon.Surface:AnalyticOval;

import Stereon.Curve;
import :Erased;

export namespace Stereon::Detail {

/// Experimental RS-0002 data, not a public Curve2d geometry.
struct AnalyticOvalCoefficients {
    Vec3 Constant;
    Vec3 Cosine;
    Vec3 Sine;
};

/// Exact stored column vectors of a chart frame and space conic.
struct AnalyticOvalData {
    Point3 Center;
    std::array<Vec3, 3> Frame;
    Point3 OvalCenter;
    Vec3 Cosine;
    Vec3 Sine;
};

/// A mathematical normalized-chart certificate; not a spline certificate.
struct AnalyticOvalProof {
    AnalyticOvalCoefficients Map;
    double Bound;
    double RadialSquaredLower;
};

/// Prove the whole-turn residual using the actual rounded map coefficients.
/// If provided, stored replaces the constructed map (also useful for tests).
/// Empty means fallback, including unsupported numerical scale and poles.
[[nodiscard]] std::optional<AnalyticOvalProof>
ProveAnalyticOval(const AnalyticOvalData& data, double target,
                  const AnalyticOvalCoefficients* stored = nullptr);

/// Adapter from the actual conic and surface fields. Column products and
/// the frame cross product are enclosed before rounding the candidate map.
[[nodiscard]] std::optional<AnalyticOvalProof>
ProveAnalyticOval(const Curve& curve, const Surface& surface, double target);

/// Enclosure of chart coordinates and their 2-by-3 Jacobian with respect
/// to w, plus the derivative along the original conic parameter.
struct AnalyticOvalJet {
    Box2 Value;
    std::array<Interval, 3> Du;
    std::array<Interval, 3> Dv;
    Interval AlongU;
    Interval AlongV;
};

/// Canonical longitude uses [0, 2*pi]. SeamCentered uses the signed local
/// chart (-pi/2, pi/2), only when positive X is proved on the whole span.
/// The latter is a lift, not a canonical parameter on a trimmed surface.
enum class OvalLongitudeChart { Canonical, SeamCentered };

/// Enclose the mathematical chart on a bounded parameter interval.
/// Refuse if the selected chart's regularity cannot be proved.
[[nodiscard]] std::optional<AnalyticOvalJet>
EncloseAnalyticOval(const AnalyticOvalCoefficients& map, const Interval& range,
                    OvalLongitudeChart chart = OvalLongitudeChart::Canonical);

/// Reference binary64 evaluator. The enclosure accounts for the returned
/// coordinates and derivatives; it is not yet a spatial fit certificate.
struct AnalyticOvalSample {
    Point2 Value;
    Vec2 Tangent;
    AnalyticOvalJet Enclosure;
};

/// Select finite representatives inside certified point-interval enclosures.
/// No unchecked libm angle evaluation and no ambiguous chart switch.
[[nodiscard]] std::optional<AnalyticOvalSample>
EvaluateAnalyticOval(const AnalyticOvalCoefficients& map, double parameter,
                     OvalLongitudeChart chart = OvalLongitudeChart::Canonical);

enum class OvalClipKind { Inside, Outside, Unresolved };

struct OvalClipSpan {
    Interval Range;
    OvalClipKind Kind;
};

/// A conservative partition: inside/outside spans are proved, every
/// other span is explicitly unresolved, including seam/box contacts.
/// Complete is true only when no unresolved interval remains.
struct OvalClipResult {
    std::vector<OvalClipSpan> Spans;
    bool Complete;
};

/// Experimental interval clipping; unresolved spans require the original
/// robust clipping path. No partial partition is published as an SSI.
[[nodiscard]] OvalClipResult ClipAnalyticOval(const AnalyticOvalCoefficients& map,
                                              const Interval& range, const Box2& box,
                                              double parameterWidth, std::size_t budget,
                                              OvalLongitudeChart chart = OvalLongitudeChart::Canonical);

} // namespace Stereon::Detail
