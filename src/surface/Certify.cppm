// SPDX-FileCopyrightText: 2026 Onur Tuncer and Stereon contributors
// SPDX-License-Identifier: MPL-2.0
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

module;

#include <Stereon/Core/Contracts.hpp>

#include <array>
#include <cstddef>
#include <optional>

export module Stereon.Surface:Certify;

import Stereon.Curve;
import :Erased;

/// Certificates (ADR-0009, section 4): a bound on a curve's deviation from
/// a surface that holds over a whole parameter range, not at samples. The
/// bound comes from interval evaluation: IntervalScalar is a Scalar
/// (ADR-0021) whose arithmetic is core's outward-rounded Interval, so the
/// geometry templates, given it, evaluate over parameter intervals and
/// return rigorous enclosures. CertifyDeviation bisects the range until the
/// enclosure of |c(t) - S(p(t))| on every span is within the target.

export namespace Stereon {

/// A real number known to lie within an interval, with the Scalar
/// interface: every operation returns an interval containing every result
/// the operands' numbers could give (ADR-0002). The default value is the
/// number 0, so that T{} in generic code is zero. The ordering is the
/// certain one, a < b when every number of a is below every number of b,
/// which a geometric decision on enclosures must read as "undecided" when
/// neither holds.
///
/// Every operation is defined out of line, in Certify.cpp: inline
/// functions here that call core's Interval arithmetic make GCC 16.2 write
/// a module file its importers cannot read
/// (docs/toolchain/gcc16-feature-probe.md, "Bad file data").
struct IntervalScalar {
    Interval Value;

    IntervalScalar();
    // Implicit, so that constants written T{2} in generic code are enclosures
    // of the constant.
    IntervalScalar(double x); // NOLINT(google-explicit-constructor)
    explicit IntervalScalar(const Interval& value);

    bool operator==(const IntervalScalar&) const = default;

    friend bool operator<(const IntervalScalar& a, const IntervalScalar& b);
    friend bool operator>(const IntervalScalar& a, const IntervalScalar& b);
    friend IntervalScalar operator+(const IntervalScalar& a, const IntervalScalar& b);
    friend IntervalScalar operator-(const IntervalScalar& a, const IntervalScalar& b);
    friend IntervalScalar operator-(const IntervalScalar& a);
    friend IntervalScalar operator*(const IntervalScalar& a, const IntervalScalar& b);
    friend IntervalScalar operator/(const IntervalScalar& a, const IntervalScalar& b);

    // Found by ADL from generic code that writes `using std::sin; sin(x);`
    // (Stereon.Core:Trigonometry): enclosures of the functions over the
    // interval.
    friend IntervalScalar sin(const IntervalScalar& x);
    friend IntervalScalar cos(const IntervalScalar& x);
    /// Over the non-negative part of the interval; [0, inf] when it has none.
    friend IntervalScalar sqrt(const IntervalScalar& x);
    /// The hyperbolic functions of a hyperbola's parameter.
    friend IntervalScalar sinh(const IntervalScalar& x);
    friend IntervalScalar cosh(const IntervalScalar& x);
};

/// What CertifyDeviation proves: the bound, and the spans it took. Its own
/// type, because a declaration returning Result<double> here makes GCC
/// 16.2 write a module file its importers cannot read ("Bad file data";
/// the Curve module declares that specialisation too).
struct DeviationCertificate {
    /// A bound on sup |c(t) - S(p(t))| over the range, in millimetres.
    double Bound = 0.0;
    /// How many spans the range was bisected into to prove it; 1 for the
    /// closed-form certificate, which proves the whole range at once.
    std::size_t Spans = 0;

    bool operator==(const DeviationCertificate&) const = default;
};

/// A proved bound on the deviation of a 3D curve from a surface along a
/// pcurve, sup over `range` of |c(t) - S(p(t))| (ADR-0009, section 4).
/// When the curve is a line, circle or ellipse and the surface along the
/// pcurve is of the same form K0 + Kc cos t + Ks sin t + Kt t (a plane with
/// a line, circle or ellipse pcurve; a cylinder along a ruling or a
/// unit-speed turn), the bound is |dK0| + |dKc| + |dKs| + |dKt| max|t| over
/// enclosed coefficient differences, in one step. Otherwise, or when that
/// bound exceeds the target, the range is cut at every knot of the curve
/// and the pcurve and bisected until the bound on every span is within
/// `target`, and the largest is the bound. A span's bound is the smaller of
/// the mean-value form f(m) + f'(span) (t - m) and a Taylor form of the
/// third order at the midpoint m with its remainder from the fourth
/// derivative enclosed over the span, from the geometry templates evaluated
/// over IntervalScalar; a B-spline's derivatives over a span are the hulls
/// of its derivative curves' poles, narrowed by mean-value forms. A
/// rational B-spline A / w is enclosed through its numerator A (poles
/// w_i P_i) and denominator w, each order of the quotient by Leibniz's rule
/// on A = w C, divided by an enclosure of w within [min w_i, max w_i]. A
/// bounded single-span rational pair on a plane or unit Bezier patch can
/// instead certify the cross-multiplied homogeneous Bernstein residual in
/// one step.
///
/// Covers lines, circles, ellipses, parabolas, hyperbolas and B-splines as
/// the curve, lines, circles, ellipses and B-splines as the pcurve, and
/// planes, cylinders, cones, spheres, tori, ellipsoids and B-spline
/// surfaces, rational or not, as the surface; a rational B-spline curve or
/// pcurve only when every weight is finite and positive. NotSupported
/// otherwise. On a B-spline surface the Taylor form is used over a span
/// whose pcurve stays within one knot span each way, where the surface is
/// smooth, and the mean-value form alone elsewhere (ADR-0066); the
/// derivatives are enclosed by the hulls of the poles active over a
/// parameter box. InvalidInput for geometry with a value that is not finite,
/// for a pcurve that leaves a B-spline surface's domain, for an empty or
/// unbounded range or a target that is not finite and positive. CertificationFailed when the span
/// budget runs out before every span is within the target, with the message naming the span and the
/// bound it reached; nothing is sampled, so the failure is never a guess.
[[nodiscard]] Result<DeviationCertificate> CertifyDeviation(const Curve& curve,
                                                            const Surface& surface,
                                                            const Curve2d& pcurve,
                                                            const Interval& range, double target);

} // namespace Stereon

export namespace Stereon::Detail {

/// Attempt only the one-span coefficient proof, with no subdivision.
/// Empty means the caller must use its existing certified fallback.
[[nodiscard]] std::optional<DeviationCertificate>
TryClosedFormDeviation(const Curve& curve, const Surface& surface, const Curve2d& pcurve,
                       const Interval& range, double target);

/// A B-spline surface's homogeneous value (w x, w y, w z, w) and its first
/// partials at one parameter, each as the certificate encloses it there:
/// the sum over the active poles, widened by the rounding margin.
struct EnclosedHomogeneousJet {
    std::array<Interval, 4> Value;
    std::array<Interval, 4> AlongU;
    std::array<Interval, 4> AlongV;
};

/// For tests: the enclosures CertifyDeviation's mean-value forms start from
/// on a B-spline surface, at (u, v). Nothing for any other surface, or for
/// one a partial of which the certificate cannot form.
[[nodiscard]] std::optional<EnclosedHomogeneousJet> HomogeneousJetAt(const Surface& surface,
                                                                     double u, double v);

} // namespace Stereon::Detail
