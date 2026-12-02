// SPDX-FileCopyrightText: 2026 Onur Tuncer and Stereon contributors
// SPDX-License-Identifier: MPL-2.0
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#include <algorithm>
#include <cstddef>
#include <cstdio>
#include <numbers>
#include <print>

import Stereon.Mesh;

using namespace Stereon;

/// Samples a quarter circle of radius 10 to a 0.01 chord tolerance and checks
/// that both ends are exact and no chord strays further than the tolerance.
int main()
{
    constexpr double radius = 10.0;
    const Curve circle(Circle{{0, 0, 0}, radius, {1, 0, 0}, {0, 1, 0}});
    const DisplayTolerance tolerance{.Chord = 0.01};
    const auto arc = SampleCurve(circle, tolerance, Interval{0.0, std::numbers::pi / 2});
    if (!arc) {
        std::println(stderr, "sampling: {}", arc.error().GetMessage());
        return 1;
    }

    // For a circular arc the largest gap is at the midpoint of each chord.
    const auto& points = arc->Points;
    if (points.size() < 2 || Length(points.front() - Point3{radius, 0, 0}) > 1e-12 ||
        Length(points.back() - Point3{0, radius, 0}) > 1e-12) {
        return 1;
    }
    double largestGap = 0.0;
    for (std::size_t i = 1; i < points.size(); ++i) {
        const auto midpoint = points[i - 1] + (points[i] - points[i - 1]) * 0.5;
        largestGap = std::max(largestGap, radius - Length(midpoint - Point3{0, 0, 0}));
    }
    std::println("{} segments, largest chord deviation {:.6f} mm", points.size() - 1, largestGap);
    return largestGap <= tolerance.Chord ? 0 : 1;
}
