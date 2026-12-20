// SPDX-FileCopyrightText: 2026 Onur Tuncer and Stereon contributors
// SPDX-License-Identifier: MPL-2.0

import StereonCE.Probe;

static_assert(Double(21) == 42);

int main()
{
    return Increment(Double(20)) == 41 ? 0 : 1;
}
