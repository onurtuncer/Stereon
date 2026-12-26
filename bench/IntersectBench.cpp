// SPDX-FileCopyrightText: 2026 Onur Tuncer and Stereon contributors
// SPDX-License-Identifier: MPL-2.0
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

// The intersection benchmarks of docs/benchmarks.md, Phase 2, Stereon's side;
// the OCCT twins are bench/occt/OcctIntersectBench.cpp, on the cases of
// bench/IntersectCases.hpp:
//
//   B2.1  curve-curve on corpus/planar-curves/ (lines and conics; splines and
//         rational arcs) against Geom2dAPI_InterCurveCurve, and lines through
//         a rational NURBS sphere and cylinder against GeomAPI_IntCS;
//   B2.2  surface-surface on the SSI corpus, nurbs-ssi and curved-ssi by
//         family, against GeomAPI_IntSS;
//   B2.3  the Tier A pairs of planes, spheres and cylinders of analytic-ssi,
//         by pair, against IntAna_QuadQuadGeo.
//
// An iteration intersects every case of the row once; the time per item is
// the time per case. The counters score the row's answers once, outside the
// timed loop, against the closed forms (IntersectCases.hpp). The Benchmarks
// workflow runs this file in stereon_bench for the trend; the OCCT reference
// run compiles it into stereon_occt_bench beside its twins, so that both
// libraries run interleaved in one process.

#include "Json.hpp"
#include <benchmark/benchmark.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdlib>
#include <filesystem>
#include <functional>
#include <limits>
#include <map>
#include <numbers>
#include <optional>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

import Stereon.Intersect;

#include "IntersectCases.hpp"
#include "ModellingReady.hpp"

namespace {

namespace B2 = StereonBench::B2;

/// A row's cases and score, made on first use: benchmark functions run many
/// times (each repetition, and the iteration estimate before it).
template <typename Cases>
struct Row {
    Cases Items;
    B2::Score Score;
};

const Row<std::vector<B2::PlanarCase>>& PlanarRow(const bool splines)
{
    static std::map<bool, Row<std::vector<B2::PlanarCase>>> rows;
    if (const auto found = rows.find(splines); found != rows.end()) {
        return found->second;
    }
    Row<std::vector<B2::PlanarCase>> row{B2::PlanarCases(splines), {}};
    for (const B2::PlanarCase& c : row.Items) {
        row.Score.Cases += 1.0;
        const auto result = Intersect(c.A, c.DomainA, c.B, c.DomainB, B2::Ctx());
        if (!result) {
            row.Score.Unresolved += 1.0;
            row.Score.Expected += static_cast<double>(c.Roots.size());
            continue;
        }
        std::vector<Stereon::Point2> points;
        for (const Stereon::PlanarPoint& p : result->Points) {
            points.push_back(p.Position);
        }
        B2::ScoreRoots(c.Roots, c.Within, points, row.Score);
    }
    return rows.emplace(splines, std::move(row)).first->second;
}

void CurveCurve(benchmark::State& state, const bool splines)
{
    const auto& row = PlanarRow(splines);
    for (auto _ : state) {
        for (const B2::PlanarCase& c : row.Items) {
            auto result = Intersect(c.A, c.DomainA, c.B, c.DomainB, B2::Ctx());
            benchmark::DoNotOptimize(result);
        }
    }
    state.SetItemsProcessed(state.iterations() * static_cast<std::int64_t>(row.Items.size()));
    B2::Report(state, row.Score);
}

struct LineRow {
    Stereon::Surface Surface;
    std::vector<B2::LineCase> Lines;
    B2::Score Score;
};

const LineRow& LineRowOf(const bool sphere)
{
    static std::map<bool, LineRow> rows;
    if (const auto found = rows.find(sphere); found != rows.end()) {
        return found->second;
    }
    LineRow row{
        Stereon::Surface{sphere ? B2::CorpusSpline("nurbs-ssi/sphere-plane/circle-origin-x1", 0)
                                : B2::CorpusSpline("nurbs-ssi/cylinder-plane/circle-origin-x1", 0)},
        sphere ? B2::LinesThroughSphere() : B2::LinesThroughCylinder(),
        {}};
    for (const B2::LineCase& line : row.Lines) {
        row.Score.Cases += 1.0;
        const auto result = Intersect(Stereon::Curve{line.Line}, row.Surface, B2::Ctx());
        if (!result) {
            row.Score.Unresolved += 1.0;
            row.Score.Expected += static_cast<double>(line.Roots.size());
            continue;
        }
        std::vector<Stereon::Point3> points;
        for (const Stereon::CurveSurfacePoint& p : result->Points) {
            points.push_back(p.Position);
        }
        B2::ScoreRoots(line.Roots, std::vector<double>(line.Roots.size(), B2::RootReach), points,
                       row.Score);
    }
    return rows.emplace(sphere, std::move(row)).first->second;
}

void CurveSurface(benchmark::State& state, const bool sphere)
{
    const LineRow& row = LineRowOf(sphere);
    std::vector<Stereon::Curve> curves;
    for (const B2::LineCase& line : row.Lines) {
        curves.emplace_back(line.Line);
    }
    for (auto _ : state) {
        for (const Stereon::Curve& curve : curves) {
            auto result = Intersect(curve, row.Surface, B2::Ctx());
            benchmark::DoNotOptimize(result);
        }
    }
    state.SetItemsProcessed(state.iterations() * static_cast<std::int64_t>(curves.size()));
    B2::Report(state, row.Score);
}

/// The surface-pair rows by name: "nurbs/<family>", "curved/<family>" or
/// "analytic/<pair>".
const Row<std::vector<B2::SsiCase>>& SsiRow(const std::string& name)
{
    static std::map<std::string, Row<std::vector<B2::SsiCase>>> rows;
    if (const auto found = rows.find(name); found != rows.end()) {
        return found->second;
    }
    const std::string kind = name.substr(0, name.find('/'));
    const std::string which = name.substr(name.find('/') + 1);
    std::vector<B2::SsiCase> cases =
        kind == "analytic" ? B2::PairCases(which) : B2::FramedCases(kind + "-ssi", which);
    const B2::Score score = B2::ScoreSsi(cases, B2::StereonAnswers(cases));
    return rows.emplace(name, Row<std::vector<B2::SsiCase>>{std::move(cases), score}).first->second;
}

void SurfaceSurface(benchmark::State& state, const std::string& name)
{
    const auto& row = SsiRow(name);
    for (auto _ : state) {
        for (const B2::SsiCase& c : row.Items) {
            auto result = Intersect(c.A, c.BoxA, c.B, c.BoxB, c.Tolerance, B2::Ctx());
            benchmark::DoNotOptimize(result);
        }
    }
    state.SetItemsProcessed(state.iterations() * static_cast<std::int64_t>(row.Items.size()));
    B2::Report(state, row.Score);
}

/// Sample the actual fixed-parameter pcurves, not a nearest-point projection.
void ScoreNativeBranch(const B2::SsiCase& item, const Stereon::IntersectionBranch& branch,
                       B2::NativePcurveScore& score)
{
    score.Branches += 1.0;
    if (!branch.Range.IsBounded() || branch.Range.IsEmpty()) {
        score.RangeFailures += 1.0;
        return;
    }
    B2::NativeSamples(branch.Range.GetLower(), branch.Range.GetUpper(), [&](const double t) {
        const auto xyz = Eval(branch.Curve3d, t);
        B2::ObserveNativeResidual(score, Distance(xyz, Eval(item.A, Eval(branch.OnA, t))));
        B2::ObserveNativeResidual(score, Distance(xyz, Eval(item.B, Eval(branch.OnB, t))));
    });
}

/// Compute the native diagnostic scores once per family.
const B2::NativePcurveScore& NativeScores(const std::string& pair)
{
    static std::map<std::string, B2::NativePcurveScore> scores;
    if (const auto found = scores.find(pair); found != scores.end()) {
        return found->second;
    }
    B2::NativePcurveScore score;
    const std::string name = "analytic/" + pair;
    for (const auto& item : SsiRow(name).Items) {
        score.OverlapCandidates += B2::NativeOverlapCandidate(item) ? 1.0 : 0.0;
        const auto result =
            Intersect(item.A, item.BoxA, item.B, item.BoxB, item.Tolerance, B2::Ctx());
        if (!result) {
            continue;
        }
        for (const auto& branch : result->Branches) {
            ScoreNativeBranch(item, branch, score);
        }
        for (const auto& point : result->Points) {
            B2::ObserveNativeResidual(score, Distance(point.Position, Eval(item.A, point.OnA)));
            B2::ObserveNativeResidual(score, Distance(point.Position, Eval(item.B, point.OnB)));
        }
    }
    return scores.emplace(pair, score).first->second;
}

/// Time the unchanged public operation, including its native certificate.
void NativePcurveSurface(benchmark::State& state, const std::string& pair)
{
    const std::string name = "analytic/" + pair;
    const auto& row = SsiRow(name);
    const auto& score = NativeScores(pair);
    for (auto _ : state) {
        for (const auto& item : row.Items) {
            auto result =
                Intersect(item.A, item.BoxA, item.B, item.BoxB, item.Tolerance, B2::Ctx());
            benchmark::DoNotOptimize(result);
        }
    }
    state.SetItemsProcessed(state.iterations() * static_cast<std::int64_t>(row.Items.size()));
    B2::Report(state, row.Score);
    B2::ReportNativePcurves(state, score);
}

// --- ADR-0060 M: modelling-ready output -----------------------------------------

/// A branch of Stereon's result as a neutral record: its own curve and
/// pcurves, which share the branch's range, on the branch's parameter. An
/// unbounded branch is sampled over the window B2's shape scoring uses.
B2::M::Branch ModellingBranch(const B2::SsiCase& c, const Stereon::IntersectionBranch& branch)
{
    const std::vector<double> window = B2::BranchParameters(branch, c.Anchor, c.Scale);
    const bool empty = branch.Range.IsEmpty();
    return {[&branch](const double t) { return Eval(branch.Curve3d, t); },
            [&branch](const double t) { return Eval(branch.OnA, t); },
            [&branch](const double t) { return Eval(branch.OnB, t); },
            branch.Range.GetLower(),
            branch.Range.GetUpper(),
            !empty,
            !empty,
            window.front(),
            window.back()};
}

/// Stereon's result as a neutral record. A refusal is no answer; an overlap
/// carries its regions on both surfaces (OverlapRegion).
B2::M::Answer ModellingAnswer(const B2::SsiCase& c,
                              const Stereon::Result<Stereon::SurfaceSurfaceIntersection>& result)
{
    B2::M::Answer answer;
    if (!result) {
        return answer;
    }
    answer.Done = true;
    answer.OverlapWithDomains = !result->Overlaps.empty();
    for (const Stereon::IntersectionBranch& branch : result->Branches) {
        answer.Branches.push_back(ModellingBranch(c, branch));
    }
    for (const Stereon::IntersectionPoint& point : result->Points) {
        answer.Contacts.push_back({point.Position, point.OnA, point.OnB});
    }
    return answer;
}

/// A B2.M row's cases with their shape score and their M evidence over the
/// whole manifest, and the cases the timed loop runs, made on first use,
/// outside the timed loop.
struct ModellingRow {
    std::vector<B2::SsiCase> Items;
    B2::Score Shape;
    B2::M::Score Evidence;
    B2::M::Subset Compared;
    std::vector<const B2::SsiCase*> Timed;
};

/// The row of a pair: every case of its manifest intersected, reduced to a
/// record and scored, once; then the comparable subset fixed.
const ModellingRow& ModellingRowOf(const std::string& pair)
{
    static std::map<std::string, ModellingRow> rows;
    if (const auto found = rows.find(pair); found != rows.end()) {
        return found->second;
    }
    ModellingRow& row = rows[pair];
    row.Items = B2::PairCases(pair);
    std::vector<B2::Found> answers;
    for (const B2::SsiCase& c : row.Items) {
        const auto result = Intersect(c.A, c.BoxA, c.B, c.BoxB, c.Tolerance, B2::Ctx());
        // The record's evaluators refer to the result: score it while it lives.
        static_cast<void>(B2::M::ScoreCase(c, ModellingAnswer(c, result), row.Evidence));
        answers.push_back(B2::FoundOf(result, c.Anchor, c.Scale));
    }
    row.Shape = B2::ScoreSsi(row.Items, answers);
    row.Compared = B2::M::ComparableCases(pair, row.Items.size());
    for (std::size_t i = 0; i < row.Items.size(); ++i) {
        if (row.Compared[i] != 0) {
            row.Timed.push_back(&row.Items[i]);
        }
    }
    return row;
}

/// B2.M: the unchanged public operation with its certificate, on the
/// comparable cases of the pair's B2.3 manifest. The result is the
/// modelling-ready output itself, so nothing is added to the timed call.
/// The shape and M counters are Stereon's over the whole manifest.
void ModellingSurface(benchmark::State& state, const std::string& pair)
{
    const ModellingRow& row = ModellingRowOf(pair);
    for (auto _ : state) {
        for (const B2::SsiCase* c : row.Timed) {
            auto result = Intersect(c->A, c->BoxA, c->B, c->BoxB, c->Tolerance, B2::Ctx());
            benchmark::DoNotOptimize(result);
        }
    }
    state.SetItemsProcessed(state.iterations() * static_cast<std::int64_t>(row.Timed.size()));
    B2::Report(state, row.Shape);
    B2::M::Report(state, row.Evidence, row.Compared);
}

/// Benchmark one analytic SSI fixture; score correctness before the timed loop.
/// Time the full Intersect call and result destruction, including certification.
void SurfaceFixture(benchmark::State& state, const B2::SsiCase& item)
{
    const std::vector<B2::SsiCase> cases{item};
    const auto baseline =
        Intersect(item.A, item.BoxA, item.B, item.BoxB, item.Tolerance, B2::Ctx());
    const std::vector<B2::Found> answers{B2::FoundOf(baseline, item.Anchor, item.Scale)};
    const B2::Score score = B2::ScoreSsi(cases, answers);
    // Capture the typed refusal and its diagnostic outside the timed loop.
    // A refusal is not an empty success and must remain visible in attribution.
    state.SetLabel(baseline ? "success" : std::string{baseline.error().GetMessage()});
    for (auto _ : state) {
        auto result = Intersect(item.A, item.BoxA, item.B, item.BoxB, item.Tolerance, B2::Ctx());
        benchmark::DoNotOptimize(result);
    }
    state.SetItemsProcessed(state.iterations());
    B2::Report(state, score);
}

/// Register per-fixture benchmarks only when STEREON_ATTRIBUTE_ANALYTIC_PAIR
/// selects a corpus pair, keeping ordinary B2 benchmark runs unchanged: an
/// analytic-ssi pair by name ("sphere-sphere"), or a B2.2 family as
/// "curved/<family>" or "nurbs/<family>".
void RegisterAttribution()
{
    const char* selected = std::getenv("STEREON_ATTRIBUTE_ANALYTIC_PAIR");
    if (selected == nullptr) {
        return;
    }
    const std::string pair = selected;
    const std::size_t slash = pair.find('/');
    const std::vector<B2::SsiCase> cases =
        slash == std::string::npos
            ? B2::PairCases(pair)
            : B2::FramedCases(pair.substr(0, slash) + "-ssi", pair.substr(slash + 1));
    for (const B2::SsiCase& item : cases) {
        benchmark::RegisterBenchmark(("Attribution/" + item.Id).c_str(), SurfaceFixture, item);
    }
}

/// Every B2 row, registered by name at start-up.
void Register(const std::string& name, void (*row)(benchmark::State&, bool), const bool which)
{
    benchmark::RegisterBenchmark(name.c_str(), row, which);
}

void Register(const std::string& name, const std::string& cases)
{
    benchmark::RegisterBenchmark(name.c_str(), SurfaceSurface, cases);
}

[[maybe_unused]] const bool registered = [] {
    Register("B2.1/CurveCurve/conics/Stereon", CurveCurve, false);
    Register("B2.1/CurveCurve/splines/Stereon", CurveCurve, true);
    Register("B2.1/CurveSurface/line-nurbs-sphere/Stereon", CurveSurface, true);
    Register("B2.1/CurveSurface/line-nurbs-cylinder/Stereon", CurveSurface, false);
    for (const std::string& family : B2::NurbsFamilies) {
        Register("B2.2/SSI/nurbs-" + family + "/Stereon", "nurbs/" + family);
    }
    for (const std::string& family : B2::CurvedFamilies) {
        Register("B2.2/SSI/curved-" + family + "/Stereon", "curved/" + family);
    }
    for (const std::string& pair : B2::AnalyticPairs) {
        Register("B2.3/AnalyticSSI/" + pair + "/Stereon", "analytic/" + pair);
    }
    for (const std::string& pair : B2::NativePcurvePairs) {
        benchmark::RegisterBenchmark(("M0/NativePcurves/" + pair + "/Stereon").c_str(),
                                     NativePcurveSurface, pair);
    }
    for (const std::string& pair : B2::AnalyticPairs) {
        benchmark::RegisterBenchmark(("B2.M/SSI/" + pair + "/Stereon").c_str(), ModellingSurface,
                                     pair);
    }
    RegisterAttribution();
    return true;
}();

} // namespace
