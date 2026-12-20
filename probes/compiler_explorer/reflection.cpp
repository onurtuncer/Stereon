// SPDX-FileCopyrightText: 2026 Onur Tuncer and Stereon contributors
// SPDX-License-Identifier: MPL-2.0

// Standalone language reproducer, not a Stereon numerical implementation.
// ADR-0016: static reflection and splicing under -freflection.

// CE-0 is qualified only against the reference release and target.
#if !defined(__GNUC__) || defined(__clang__) || __GNUC__ != 16 || __GNUC_MINOR__ != 2 ||           \
    __GNUC_PATCHLEVEL__ != 0 || !defined(__linux__) || !defined(__x86_64__)
#error "CE-0 requires Linux x86-64 GCC 16.2.0"
#endif

#include <meta>

using ReflectedInt = [:^^int:];
static_assert(std::meta::is_type(^^ReflectedInt));

ReflectedInt identity(ReflectedInt n)
{
    return n;
}
