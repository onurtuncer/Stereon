// SPDX-FileCopyrightText: 2026 Onur Tuncer and Stereon contributors
// SPDX-License-Identifier: MPL-2.0
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at https://mozilla.org/MPL/2.0/.

// The parametric-implicit trace with the pair tolerance its isolated
// contacts and nodes are declared within (ImplicitTrace.cpp), for the
// handlers of the same module (ElementaryPairs.cpp). Not exported: module
// linkage, in the purview after `import :Dispatch;`.

#pragma once

namespace Stereon::Detail {

/// ImplicitTrace, contacts and nodes declared within `tolerance` (at least
/// the Context's resolution) rather than within the resolution.
[[nodiscard]] Result<SurfaceSurfaceIntersection>
ImplicitTraceWithin(const Surface& a, const Box2& boxA, const Surface& b, const Box2& boxB,
                    double tolerance, const Context& ctx);

} // namespace Stereon::Detail
