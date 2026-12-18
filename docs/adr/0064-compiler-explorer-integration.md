# ADR-0064: Compiler Explorer integration and automated compiler-assisted performance engineering

- **Status:** Proposed
- **Date:** 2026-12-18
- **Owner:** Onur Tuncer
- **Phase:** v0.2 development onward; experimental public distribution targeted for v0.3–v0.4
- **Related:** ADR-0007 (determinism), ADR-0008 (licence), ADR-0016 (C++26 adoption and contracts), ADR-0019 (linking and ABI), ADR-0021 (shape derivatives), ADR-0043 (profiling), ADR-0045 (CppAD), ADR-0059 (proposed SDK distribution), ADR-0060 (proposed equivalent benchmarks), ADR-0063 (AD release gate)

## Context

Stereon requires both algorithmic improvements and low-level numerical-kernel optimization. Tracy and the native OCCT reference benchmarks locate and measure bottlenecks; they do not by themselves explain compiler code generation. Compiler Explorer (CE) provides reproducible compilation, assembly inspection and, for supported configurations, execution. Public CE availability would also reduce the friction of evaluating Stereon's C++ interface.

Stereon is a compiled, named-module C++26 kernel. Its reference build is GCC 16.2, CMake and Ninja, with pinned stdexec and xsimd; contracts, reflection, module dependencies and compiler-specific workarounds constrain consumption. A BMI is not a portable interface or cross-compiler ABI. CE's ability to build, import and link the complete module graph is unverified. The public CE service and experimental MCP server are external dependencies, not guaranteed components of every developer or agent environment.

The v0.2 intersection qualification, numerical proof requirements, determinism and AD gate must not be weakened to enable a demonstration.

## Options

1. **Manual CE snippets only.** Low initial cost and useful for compiler bugs, but no systematic provenance, repeatability or library distribution.
2. **Automated CE probes plus staged native library integration.** Use REST API or optional MCP for diagnostics, validate real module consumption locally, then submit a qualified SDK configuration upstream. More packaging effort, but preserves the architecture and supports adoption.
3. **Separate header-only CE port.** Easier initial snippets but duplicated implementation, divergent behavior and an incompatible architectural direction. Reject.
4. **Defer CE entirely to the general SDK release.** Low short-term risk but loses early performance and compiler-debugging benefits.

## Decision

Adopt option 2 in stages, with the implementation and exit gates in [CE_TODO.md](../../CE_TODO.md). Start compiler feasibility and automated probes during v0.2; qualify a local integration and experimental Linux/GCC SDK before any public library submission. CE integration is an engineering/distribution track, not an additional v0.2 release blocker.

### 1. Source of truth and toolchain

- The production C++26 module graph is authoritative. CE examples import real Stereon modules; standalone reproducer snippets are labeled as such. Any extracted numerical probe is mechanically reproducible from a pinned source revision.
- Start on Linux x86-64 with the exact reference compiler version/configuration when available. Record compiler ID, version, target, standard library, C++ dialect, contract/checked-handle settings, ABI and floating-point flags. Match the module and link configuration; do not distribute compiler-independent BMIs.
- Preserve C++26 modules, contracts, reflection, the existing dependency and licensing policy and CppAD's test-only linkage. Use project mode or a controlled local CE installation if normal CE library selection cannot represent the module graph.
- The early experimental SDK is a scoped packaging spike, not a change to the general SDK rollout of proposed ADR-0059 or a promise of ABI stability.

### 2. Automated compiler investigations

- Store probes under `probes/compiler_explorer/` and tooling under `tools/compiler_explorer/`; use versioned manifests and deterministic extraction, tested locally.
- The CE REST API is the reproducible programmatic baseline. An experimental CE MCP server may augment interactive agent workflows when explicitly connected; repository automation does not depend on MCP availability.
- Every result records source hash/revision, extraction recipe, compiler identity and options, compile/execute status, diagnostics, assembly and relevant output. Use bounded request budgets, caching, explicit failure statuses and timeouts. Never upload secrets or unpublished source without authorization.
- Test remote-client behavior offline with mocks. Scheduled/manual remote runs are diagnostic; external service failures must be reported as unavailable, not silently accepted as passing evidence.

### 3. Optimization and qualification discipline

- Locate a measured bottleneck with Tracy or native profiling; use CE to investigate inlining, allocation, SIMD, code generation and arithmetic structure; validate candidates with native CI and matched uninstrumented benchmarks.
- Do not infer elapsed-time gains from assembly length, vector instruction counts or shared CE execution times. Record measured before/after runtime separately, with hardware, compiler, workload and assurance conditions.
- Preserve certified predicates, interval/expansion arithmetic, error semantics, existing tolerances, and ADR-0007 determinism. Do not use unsafe reassociation, uncontrolled floating-point contraction or `-ffast-math` to manufacture speed gains.
- Preserve native robustness, mutation, metamorphic and AD release gates, including supported-domain statuses under ADR-0063. The existing B2 maximum tenfold OCCT slowdown requirement remains unchanged; CE cannot qualify it.

### 4. Public library integration

- Qualify a clean local build and consumer first; use the genuine module interface sources and matching compiled libraries, explicit dependency versions, licensing notices and revision metadata.
- Consult upstream CE maintainers and use the current library integration mechanism (including its infrastructure and UI configuration repositories where applicable). Public availability is conditional on demonstrated module/build compatibility and upstream acceptance.
- Advertise only tested release/toolchain combinations. Provide runnable examples and verified links. Expand compiler/platform coverage only after equivalent native and CE qualification.

## Consequences

Compiler-specific assembly investigations become reproducible, and the public library can provide a low-friction evaluation path. The early packaging spike exercises the planned consumer interface without creating another kernel implementation.

Additional maintenance is required for compiler IDs, module compatibility, dependency pins, extraction manifests and upstream configuration. Public CE may not yet support the full reference build; a local or project-mode route remains valuable even if public integration is deferred. No performance speedup is implied by adopting CE.

## Verification

- **CE-0:** feature/toolchain spike reports actual compile, link and execution results with exact compiler identity; either a working module path or a precise documented blocker.
- **CE-1:** clean checkout runs the API tooling, passes mocked tests, archives real revision-bound outputs and demonstrates one source-backed numerical-kernel investigation; stale extraction and failed remote calls are detected.
- **CE-2:** fresh local CE installation consumes genuine Stereon modules, links and executes representative geometry, certified intersection and AD examples against native results.
- **CE-3:** install, relocate and consume the experimental SDK in a clean environment; no developer paths; compiler/configuration mismatches fail explicitly; license and checksums included.
- **CE-4:** upstream integration accepted and representative real examples compile/link/run on the advertised CE configuration; unsupported capabilities are documented.
- **CE-5:** reference compiler changes and qualified releases retain CE compatibility evidence; any claimed performance gain also passes the existing native correctness, AD, determinism and benchmark requirements.

References: [CE API](https://github.com/compiler-explorer/compiler-explorer/blob/main/docs/API.md), [CE MCP](https://github.com/compiler-explorer/ce-mcp), [library integration guide](https://github.com/compiler-explorer/compiler-explorer/blob/main/docs/AddingALibrary.md), [library wizard](https://github.com/compiler-explorer/ce-library-wizard).

This decision does not assert that CE integration, SDK qualification or an upstream submission has already been completed.
