// SPDX-FileCopyrightText: 2026 Onur Tuncer and Stereon contributors
// SPDX-License-Identifier: MPL-2.0

// Standalone language reproducer. Not production geometry.
export module StereonCE.Probe;

export constexpr int Double(const int value)
{
    return value + value;
}

// Non-inline symbol: the consumer must link the compiled module archive.
export int Increment(const int value)
{
    return value + 1;
}
