// SPDX-FileCopyrightText: 2026 Onur Tuncer and Stereon contributors
// SPDX-License-Identifier: MPL-2.0

// Standalone language reproducer, not a Stereon numerical implementation.
// ADR-0016: static reflection and splicing under -freflection.
#include <meta>

using ReflectedInt = [:^^int:];
static_assert(std::meta::is_type(^^ReflectedInt));

ReflectedInt identity(ReflectedInt n)
{
    return n;
}
