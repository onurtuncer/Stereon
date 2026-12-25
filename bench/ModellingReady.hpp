// SPDX-FileCopyrightText: 2026 Onur Tuncer and Stereon contributors
// SPDX-License-Identifier: MPL-2.0
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

// ADR-0060 profile M, modelling-ready output: the neutral record both
// libraries' answers are reduced to, and the obligations a record must meet
// for its case to count as qualified. Nothing here is timed: the timed loops
// of the B2.M rows call each library's own operation (IntersectBench.cpp,
// occt/OcctIntersectBench.cpp), and the records are scored once per case.
//
// The record keeps each library's own curves as evaluators on the library's
// own parameter: the 3D curve and both pcurves of a branch are evaluated at
// the same parameter, and no correspondence is taken from the nearness of
// unrelated points. The surfaces a record is checked against are the
// case's, in the case's own charts and requested boxes, for both libraries.
//
// What M checks is sampled, 65 parameters a branch. That is a diagnosis of
// the output's form, not a proof of it: the uniform bound and the
// completeness witness are profile C's.

#pragma once

// Include after IntersectCases.hpp and what it asks for, and after <array>
// and <functional>: with GCC a standard header first included after
// `import Stereon.Intersect;` clashes with the module's own.

namespace StereonBench::B2::M {

/// The schema of the counters below; a change of their meaning changes it.
inline constexpr double Schema = 2.0;

/// A branch on one common parameter. An absent pcurve is an empty function.
struct Branch {
    std::function<Point3(double)> Curve;
    std::function<Point2(double)> OnA;
    std::function<Point2(double)> OnB;
    /// The branch's own range, infinite ends included.
    double First = 0.0;
    double Last = 0.0;
    /// Whether each pcurve is defined over that whole range.
    bool CoversA = false;
    bool CoversB = false;
    /// The finite stretch of the range the samples are taken from: the
    /// range, or a window of an unbounded branch about the case's anchor.
    double From = 0.0;
    double To = 0.0;
};

/// An isolated point with its parameters on both surfaces.
struct Contact {
    Point3 Position;
    Point2 OnA;
    Point2 OnB;
};

/// A library's answer to one case.
struct Answer {
    /// False for a failed construction, an unsupported result or an
    /// unresolved search; true with nothing below is a claimed empty answer.
    bool Done = false;
    /// An overlap reported with the regions of both surfaces it covers.
    bool OverlapWithDomains = false;
    /// An overlap reported without them (a flag alone).
    bool OverlapFlagOnly = false;
    /// Output the library produced that the record cannot carry.
    int Unrepresented = 0;
    /// Conversions of the library's output that failed.
    int ConversionFailures = 0;
    std::vector<Branch> Branches;
    std::vector<Contact> Contacts;
};

/// The evidence counters of a B2.M row (tools/bench_report.py, M_EVIDENCE).
struct Score {
    double Manifest = 0.0;
    double Qualified = 0.0;
    double MissingPcurves = 0.0;
    double RangeFailures = 0.0;
    double CorrespondenceFailures = 0.0;
    double DomainFailures = 0.0;
    double ContactFailures = 0.0;
    double CoverageFailures = 0.0;
    double ConversionFailures = 0.0;

    /// Every failure counted, of every kind.
    [[nodiscard]] double Failures() const
    {
        return MissingPcurves + RangeFailures + CorrespondenceFailures + DomainFailures +
               ContactFailures + CoverageFailures + ConversionFailures;
    }
};

inline constexpr int Intervals = 64;

/// How far a branch's curve may lie from a surface's point at its pcurve's
/// parameters: the tolerance both libraries were asked for, and no less
/// than the model resolution.
[[nodiscard]] inline double Reach(const SsiCase& c)
{
    return std::max(c.Tolerance, Ctx().GetResolution());
}

/// A surface's period in each parameter, 0 where it has none.
[[nodiscard]] inline std::array<double, 2> PeriodsOf(const Surface& s)
{
    constexpr double turn = 2.0 * std::numbers::pi;
    if (s.Target<Stereon::Torus>() != nullptr) {
        return {turn, turn};
    }
    const bool revolved =
        s.Target<Stereon::Sphere>() != nullptr || s.Target<Stereon::Cylinder>() != nullptr ||
        s.Target<Stereon::Cone>() != nullptr || s.Target<Stereon::Ellipsoid>() != nullptr;
    return {revolved ? turn : 0.0, 0.0};
}

/// Whether x lies in the interval, to within a slack of the parameter's
/// size, after a whole number of periods where the direction has one: a
/// library may report a periodic parameter on another lift of the chart.
[[nodiscard]] inline bool Within(const Stereon::Interval& box, double x, const double period)
{
    if (!std::isfinite(x)) {
        return false;
    }
    const double slack = 1e-9 * (1.0 + std::abs(x));
    if (period > 0.0 && std::isfinite(box.GetLower())) {
        x -= period * std::floor((x - box.GetLower() + slack) / period);
    }
    return x >= box.GetLower() - slack && x <= box.GetUpper() + slack;
}

/// Whether a parameter pair lies in a surface's requested box (Within).
[[nodiscard]] inline bool InBox(const Surface& s, const Box2& box, const Point2& uv)
{
    const std::array<double, 2> periods = PeriodsOf(s);
    return Within(box.X, uv.X, periods[0]) && Within(box.Y, uv.Y, periods[1]);
}

/// What one side of a branch or a contact fails at one parameter.
struct Verdict {
    bool Correspondence = false;
    bool Domain = false;
};

/// One side at one parameter: the curve's point against the surface's
/// point at the pcurve's parameters, and those parameters against the box.
inline void Observe(const SsiCase& c, const bool onA, const Point3& xyz, const Point2& uv,
                    Verdict& fails)
{
    const Surface& s = onA ? c.A : c.B;
    const double off = Distance(xyz, Eval(s, uv));
    fails.Correspondence = fails.Correspondence || !std::isfinite(off) || off > Reach(c);
    fails.Domain = fails.Domain || !InBox(s, onA ? c.BoxA : c.BoxB, uv);
}

/// Whether a branch may be unbounded: only where each surface's requested
/// box is unbounded in some direction, so that its pcurve can be.
[[nodiscard]] inline bool MayBeUnbounded(const SsiCase& c)
{
    const auto open = [](const Box2& box) { return !box.X.IsBounded() || !box.Y.IsBounded(); };
    return open(c.BoxA) && open(c.BoxB);
}

/// Whether a branch has a range it can be sampled over: both pcurves
/// defined over it, a finite window, and unbounded only where it may be.
[[nodiscard]] inline bool HasRange(const SsiCase& c, const Branch& branch)
{
    const bool bounded = std::isfinite(branch.First) && std::isfinite(branch.Last);
    const bool window =
        std::isfinite(branch.From) && std::isfinite(branch.To) && branch.From <= branch.To;
    return branch.CoversA && branch.CoversB && window && (bounded || MayBeUnbounded(c));
}

/// One branch against its obligations: both pcurves, a range they cover,
/// the same point at the same parameter, inside the requested boxes.
inline void ScoreBranch(const SsiCase& c, const Branch& branch, Score& score)
{
    if (!branch.Curve || !branch.OnA || !branch.OnB) {
        score.MissingPcurves += 1.0;
        return;
    }
    if (!HasRange(c, branch)) {
        score.RangeFailures += 1.0;
        return;
    }
    Verdict fails;
    for (int k = 0; k <= Intervals; ++k) {
        const double t =
            k == Intervals ? branch.To : branch.From + (branch.To - branch.From) * k / Intervals;
        const Point3 xyz = branch.Curve(t);
        Observe(c, true, xyz, branch.OnA(t), fails);
        Observe(c, false, xyz, branch.OnB(t), fails);
    }
    score.CorrespondenceFailures += fails.Correspondence ? 1.0 : 0.0;
    score.DomainFailures += fails.Domain ? 1.0 : 0.0;
}

/// Whether a closed form of the case is an overlap.
[[nodiscard]] inline bool WantsOverlap(const SsiCase& c)
{
    return std::ranges::any_of(c.Readings, &Shape::Overlap);
}

/// What the record does not cover: no answer at all, output it cannot
/// carry, or an overlap of the case without the regions it covers. A class
/// one library cannot report is a failure of that library's row here, never
/// an empty success.
[[nodiscard]] inline double CoverageFailuresOf(const SsiCase& c, const Answer& answer)
{
    if (!answer.Done) {
        return 1.0;
    }
    const bool overlapUncovered =
        (WantsOverlap(c) || answer.OverlapFlagOnly) && !answer.OverlapWithDomains;
    return static_cast<double>(answer.Unrepresented) + (overlapUncovered ? 1.0 : 0.0);
}

/// One case's answer against every obligation; the case is qualified, and
/// true is returned, when it fails none.
inline bool ScoreCase(const SsiCase& c, const Answer& answer, Score& score)
{
    const double before = score.Failures();
    score.Manifest += 1.0;
    score.CoverageFailures += CoverageFailuresOf(c, answer);
    score.ConversionFailures += static_cast<double>(answer.ConversionFailures);
    for (const Branch& branch : answer.Branches) {
        ScoreBranch(c, branch, score);
    }
    for (const Contact& contact : answer.Contacts) {
        Verdict fails;
        Observe(c, true, contact.Position, contact.OnA, fails);
        Observe(c, false, contact.Position, contact.OnB, fails);
        score.ContactFailures += fails.Correspondence || fails.Domain ? 1.0 : 0.0;
    }
    const bool qualified = score.Failures() == before;
    score.Qualified += qualified ? 1.0 : 0.0;
    return qualified;
}

// --- The comparable subset -------------------------------------------------------
//
// A family's speed is compared on the cases both libraries qualify (ADR-0060,
// the owner's decision of 2026-12-25). Stereon must qualify its whole
// manifest, so the subset is the cases the comparator qualifies: the
// comparator's rows decide it, once and outside every timed loop, and both
// libraries then time exactly those cases.

/// Which cases of a pair's manifest are comparable, one flag a case, in the
/// manifest's order.
using Subset = std::vector<char>;

/// The comparator's answer to "which cases of this pair do you qualify":
/// set by the comparator's benchmarks where they are linked in, empty in a
/// binary without them.
[[nodiscard]] inline std::function<const Subset&(const std::string&)>& ComparatorSubset()
{
    static std::function<const Subset&(const std::string&)> subset;
    return subset;
}

/// The comparable cases of a pair of `count` cases: the comparator's, or
/// every case where no comparator is linked in. A row without its twin is
/// MISSING for the release checker whatever it times.
[[nodiscard]] inline Subset ComparableCases(const std::string& pair, const std::size_t count)
{
    return ComparatorSubset() ? ComparatorSubset()(pair) : Subset(count, 1);
}

/// How many cases a subset holds.
[[nodiscard]] inline double CountOf(const Subset& subset)
{
    return static_cast<double>(std::ranges::count(subset, 1));
}

/// The row's M counters, beside the shape counters of B2::Report: the
/// library's own evidence over the whole manifest, and how many of its
/// cases the timed loop ran. `cases` is the manifest's count, whatever
/// subset the shape counters were scored on.
template <typename State>
void Report(State& state, const Score& score, const Subset& compared)
{
    state.counters["cases"] = score.Manifest;
    state.counters["m_schema"] = Schema;
    state.counters["m_manifest_cases"] = score.Manifest;
    state.counters["m_qualified_cases"] = score.Qualified;
    state.counters["m_comparable_cases"] = CountOf(compared);
    state.counters["m_missing_pcurves"] = score.MissingPcurves;
    state.counters["m_range_failures"] = score.RangeFailures;
    state.counters["m_correspondence_failures"] = score.CorrespondenceFailures;
    state.counters["m_domain_failures"] = score.DomainFailures;
    state.counters["m_contact_failures"] = score.ContactFailures;
    state.counters["m_coverage_failures"] = score.CoverageFailures;
    state.counters["m_conversion_failures"] = score.ConversionFailures;
}

} // namespace StereonBench::B2::M
