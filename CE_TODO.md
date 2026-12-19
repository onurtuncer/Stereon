# Compiler Explorer integration — TODO

**Owner:** Onur Tuncer  
**Status:** Proposed; implementation started in PR #449, qualification remains open.  
**Baseline:** Stereon main at `266e5369e8129b9ed4f426e482f74cb7e55ef176`, 2026-12-18.  
**Goal:** Make the real C++26 Stereon kernel usable in Compiler Explorer (CE), first for autonomous compiler-assisted engineering and subsequently as a public selectable library on [godbolt.org](https://godbolt.org/).

See [ADR-0064](docs/adr/0064-compiler-explorer-integration.md), [release roadmap](docs/planning/roadmap-and-versioning.md), [ADR-0059 — SDK distribution (proposed)](docs/adr/0059-sdk-distribution-channels-and-release-rollout.md), [ADR-0063 — permanent AD release gate](docs/adr/0063-permanent-ad-release-gate.md), [v0.2 acceptance ledger](docs/planning/v0.2-acceptance-ledger.md) and [benchmark methodology](docs/benchmarks.md).

## Scope and milestones

| Work package | Target | Dependencies | Estimated engineering effort |
| --- | --- | --- | --- |
| CE-0 feasibility | During v0.2 | None | 2–3 days |
| CE-1 autonomous probes | During v0.2 | CE-0 API discovery; can overlap | 3–5 days |
| CE-2 local native integration | v0.2–v0.3 | CE-0 module spike | ~1 week |
| CE-3 experimental Linux/GCC SDK | v0.3 | CE-2; packaging spike | 1–2 weeks |
| CE-4 public library | v0.3–v0.4 | CE-2, CE-3, upstream agreement | 1–2 weeks preparation, plus upstream review |
| CE-5 maintenance | Each qualified release | CE-1 onward | Recurring |

Estimates are planning assumptions, not commitments. CE is not an additional v0.2 intersection release blocker. General SDK distribution, Conan and vcpkg retain the proposed ADR-0059 milestones; the experimental CE bundle does not promise a stable C++ ABI.

## CE-0 — Feasibility

Initial observation (2026-12-18): the [CE public compiler inventory](https://godbolt.org/api/compilers/c%2B%2B) lists `g162` (x86-64 GCC 16.2) and `g162assert` (assertions build). Select `g162` for the first live diagnostic in [PR #449](https://github.com/onurtuncer/Stereon/pull/449). Exact compiler macros, actual assembly results and module/link behavior still require run evidence. Do not close the feasibility items on this observation alone.

- [ ] Discover available CE Linux x86-64 compiler IDs and exact versions using the API; select the reference GCC 16.2 or a qualified matching compiler. Do not infer availability from a version label.
- [ ] Record CMake >= 3.30, Ninja, stdexec, xsimd and the module/contract feature requirements from the actual repository configuration; pin dependencies and compiler identity.
- [ ] Compile, link and execute minimal C++26 probes for reflection, contracts (including imported-contract behavior and the existing contract anchor workaround), named module interfaces, partitions and transitive imports.
- [ ] Check constexpr geometry, scalar-generic evaluation and the project's strict floating-point flags; record compiler diagnostics and differences.
- [ ] Test multi-file or CMake project support, linker flags, BMI lookup/rebuild and compiled-library availability in CE. Distinguish assembly-only, link and execute capabilities.
- [ ] Verify current CE library onboarding and module limitations with upstream documentation or maintainer feedback. Record unsupported combinations and a decision: direct integration, project-mode integration, or local-only pending upstream changes.
- [ ] Report native/CE commands, exact compiler versions, source revision, logs and results in a reproducible feasibility record.

**Exit:** independently reproduce a minimal module-linked executable on the proposed path, or document the precise blocker and a tested local alternative. No public claim on a failed spike.

## CE-1 — Autonomous compiler-assisted engineering

- [ ] Add `tools/compiler_explorer/` containing a standard-library Python API client, probe runner, compiler discovery/selection, assembly comparison and documentation.
- [ ] Add `probes/compiler_explorer/` with a manifest and source-backed probes for modules, reflection, contracts, interval arithmetic, expansions, Bernstein evaluation, B-splines, small matrices, SIMD and AD. Use actual source or a mechanical extraction with provenance; label any standalone language reproducer explicitly.
- [ ] Implement compiler-ID validation, explicit compile options, timeouts, bounded retries, rate limiting, caching keyed by source/options/compiler, and structured failure reporting. Test the API client with mocked responses; network absence must be explicit, never a green synthetic compilation.
- [ ] Save source revision/hash, extraction recipe, compiler ID/version, target/ISA, flags, compile/execute status, diagnostics, assembly and relevant output. Redact secrets; send only approved public source to external CE.
- [ ] Compare assembly semantically (calls, branches, allocation sites, vector instructions and instruction patterns); do not equate instruction count with runtime.
- [ ] Add optional CE MCP usage documentation; treat MCP connectivity as a separate environment requirement. API-based probes must remain usable without an agent or MCP.
- [ ] Add a manual and bounded scheduled diagnostic workflow `.github/workflows/compiler-explorer.yml`. Mock-based tests may run in normal CI; remote service failures are not native release passes or correctness failures.
- [ ] Demonstrate one repeatable performance investigation: Tracy hotspot → CE baseline and candidate → native correctness/AD tests → uninstrumented benchmark. Record before/after without claiming an unmeasured speedup.

**Exit:** a clean checkout can execute the probe runner against a supported CE instance, archive revision-bound results, and distinguish compile refusal, transport failure and successful compilation. At least one real Stereon numerical kernel is covered.

## CE-2 — Local CE integration

- [ ] Configure a reproducible local CE deployment, initially Linux x86-64 and the exact reference GCC build; document resource limits and setup commands.
- [ ] Build the real Stereon modules and libraries in a minimal release configuration, with tests/tools/viewer/Python/docs/profiling disabled for the library package as appropriate.
- [ ] Use CE project-mode builds or compiler-specific module artifacts only if the feasibility spike establishes reliable consumption; rebuild BMIs for incompatible configurations.
- [ ] Expose module sources, import search paths, libraries in correct link order and required public compile definitions. Respect the aggregate consumer target intended by ADR-0019.
- [ ] Test module consumers for geometry evaluation, robust predicates, one certified intersection and scalar-generic AD. Compare outputs to the same native build.
- [ ] Test both compilation/assembly inspection and linked execution; ensure missing libraries and compiler mismatches fail clearly.
- [ ] Document use of the local instance for internal investigations and repeatable compiler defect reproducers.

**Exit:** a fresh local CE deployment builds and executes a real module-based Stereon consumer with no hidden developer paths or hand-maintained duplicate implementation.

## CE-3 — Experimental SDK slice

- [ ] Review ADR-0019 and proposed ADR-0059; record the limited early Linux/GCC package exception without accelerating the general SDK schedule.
- [ ] Implement relocatable install/export rules and a minimal downstream consumer using the agreed CMake target `stereon::stereon`.
- [ ] Package source module interfaces, matching static libraries, required headers, licensing/third-party notices and build metadata. Treat BMI artifacts as compiler/configuration-specific, not portable SDK interfaces.
- [ ] Implement pinned dependency discovery or documented build-time dependency provisioning; preserve CppAD's test-only linkage policy (ADR-0045).
- [ ] Record revision/tag, compiler and standard library identity, target architecture, C++ standard, contract/check flags, floating-point flags, dependency pins and SHA-256 checksums.
- [ ] Verify install and consume in a clean environment with no source/build-tree references; test relocation, link success, execution and explicit rejection of mismatched compiler/configuration.
- [ ] Automate SDK smoke tests and retain artifacts for the qualified build; no stable ABI or extra platform promise before qualification.

**Exit:** local CE consumes the relocatable experimental SDK from a clean runner and produces the same representative certified results as native CI.

## CE-4 — Public Godbolt integration

- [ ] Confirm upstream library acceptance and build/configuration requirements, including named-module support. Consult [AddingALibrary](https://github.com/compiler-explorer/compiler-explorer/blob/main/docs/AddingALibrary.md), [library wizard](https://github.com/compiler-explorer/ce-library-wizard) and [infra](https://github.com/compiler-explorer/infra).
- [ ] Agree on a supported compiler/version matrix and distribution mechanism. Start with Linux x86-64 GCC only; Clang/MSVC remain experimental until qualified.
- [ ] Prepare reproducible installation configuration and versioned library metadata, include/import and link options, license and maintainer contact.
- [ ] Prepare upstream infrastructure and user-facing library configuration PRs; keep their links and review decisions in this checklist.
- [ ] Verify a selectable Stereon version on a staging or public CE instance; compile, link and execute representative examples. If module handling is blocked, retain the project-mode/local route and track the upstream blocker instead of publishing a fake header-only library.
- [ ] Publish runnable examples (and verified share links where supported) for vectors/constexpr, intervals, exact predicates, curves, surfaces, certified SSI, singularity status, AD, and qualified Boolean operations. Advertise only capabilities actually supported by the chosen release.
- [ ] Add README/manual links and supported-toolchain instructions after public verification.

**Exit:** upstream-approved, selectable version or explicitly documented upstream-approved equivalent integration, with tested real Stereon examples and documented limitations.

## CE-5 — Permanent maintenance

- [ ] Run CE compatibility checks on reference-toolchain changes and qualified release candidates; update compiler IDs and package metadata when needed.
- [ ] Retain previous supported versions where upstream permits; record deprecation and known compiler limitations.
- [ ] For every optimization proposal, preserve revision-bound assembly evidence, native regression/metamorphic/AD evidence, determinism and matched-run benchmark data.
- [ ] Maintain CE probes when production kernels change; fail local provenance checks if a generated probe is stale.
- [ ] Monitor CE API/configuration changes and upstream integration issues. Treat service outages as unavailable evidence.
- [ ] Review coverage of numerical hotspots and supported examples at release audits.

## Non-negotiable gates

- No duplicate implementation or C++26 architecture downgrade for CE.
- No unsafe floating-point reassociation, contraction or tolerance relaxation; existing exact/interval certificates and fail-closed behavior remain authoritative.
- No performance qualification using CE shared-runner timings; use the existing uninstrumented OCCT reference benchmarks and B2 threshold (maximum 10x slowdown for gated comparable correct workloads).
- No bypass of native CI, sanitizer, robustness, mutation, deterministic or permanent AD evidence.
- No claims of upstream acceptance, compiler compatibility or speedup before actual evidence.

## References

- [Compiler Explorer API](https://github.com/compiler-explorer/compiler-explorer/blob/main/docs/API.md)
- [Compiler Explorer MCP (experimental)](https://github.com/compiler-explorer/ce-mcp)
- [Compiler Explorer library integration guide](https://github.com/compiler-explorer/compiler-explorer/blob/main/docs/AddingALibrary.md)
- [Compiler Explorer library wizard](https://github.com/compiler-explorer/ce-library-wizard)
- [Compiler Explorer infrastructure](https://github.com/compiler-explorer/infra)
