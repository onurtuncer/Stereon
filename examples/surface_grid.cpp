// SPDX-FileCopyrightText: 2026 Onur Tuncer and Stereon contributors
// SPDX-License-Identifier: MPL-2.0
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

#include <array>
#include <cstddef>
#include <cstdio>
#include <print>

import Stereon.Surface;

using namespace Stereon;

/// Evaluates a bilinear patch on a 3 by 4 grid of parameters and checks each
/// point against its closed form (4u, 2v, 3uv).
int main()
{
    // Raising one corner gives the bilinear patch (4u, 2v, 3uv).
    const auto patch = MakeBSplineSurface(1, 1, {0, 0, 1, 1}, {0, 0, 1, 1},
                                          {{0, 0, 0}, {0, 2, 0}, {4, 0, 0}, {4, 2, 3}});
    if (!patch) {
        std::println(stderr, "patch: {}", patch.error().GetMessage());
        return 1;
    }

    constexpr std::array u{0.0, 0.5, 1.0};
    constexpr std::array v{0.0, 0.25, 0.75, 1.0};
    std::array<Point3, u.size() * v.size()> points{};
    EvalGrid(*patch, u, v, points);
    for (std::size_t i = 0; i < u.size(); ++i) {
        for (std::size_t j = 0; j < v.size(); ++j) {
            const Point3 p = points[i * v.size() + j];
            std::println("({}, {}) -> ({}, {}, {})", u[i], v[j], p.X, p.Y, p.Z);
            // All coordinates in this grid are exactly representable in binary.
            if (p.X != 4 * u[i] || p.Y != 2 * v[j] || p.Z != 3 * u[i] * v[j]) {
                return 1;
            }
        }
    }
    return 0;
}
