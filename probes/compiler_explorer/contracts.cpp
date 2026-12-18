// SPDX-FileCopyrightText: 2026 Onur Tuncer and Stereon contributors
// SPDX-License-Identifier: MPL-2.0

// Standalone language reproducer, not a Stereon numerical implementation.
// ADR-0016: compile a checked boundary under the reference contract semantic.
int increment(int n) pre(n >= 0) post(r : r > n)
{
    return n + 1;
}
