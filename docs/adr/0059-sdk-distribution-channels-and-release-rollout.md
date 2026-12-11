# ADR-0059: SDK distribution channels and release rollout

- **Status:** Proposed
- **Date:** 2026-12-11
- **Owner:** Onur Tuncer
- **Phase:** Release 0.5.0 to 1.0.0 (packaging; no kernel phase)
- **Related:** ADR-0019 (library linking, packaging and ABI), ADR-0020 (C ABI and Python bindings), ADR-0033 (modular SDK scope), ADR-0016 (C++26 adoption)

## Context

ADR-0019 decides how Stereon is linked and what binary-compatibility it promises: one aggregate consumer target `stereon::stereon`, static by default with an optional shared kernel, no stable C++ ABI before 1.0, and a versioned C ABI (ADR-0020) before any compiler-independent binary SDK. ADR-0033 decides the SDK's capability boundaries. Neither decides how the SDK reaches consumers: which channels exist, who owns each dependency, in which release each channel appears, and what the project promises before it can test it.

Three consumer groups drive the requirements:

- **Internal applications**, such as CellForge Studio (C++23/Qt6, currently on the incumbent open-source kernel) and the volumetric stock and machining-simulation work (ADR-0044, ADR-0049). They iterate against kernel `main` and patch locally.
- **External C++ developers**, the incumbent kernel's audience. They expect `find_package(Stereon)`, a vcpkg or Conan port and pre-built binaries on Windows. A kernel that can only be built from source loses them at the first CMake error.
- **Scripting and tooling users** (Python bindings, CLI tools, ADR-0020), who need a relocatable binary with a narrow ABI surface.

Constraints:

- C++26 (ADR-0016) compiles only on recent toolchains, and the C++ API has no stable ABI across compilers (ADR-0019). Binaries can therefore only be promised per platform, compiler and configuration.
- The team is small and has no release-engineering staff. Every channel adds a CI matrix and a maintenance commitment.
- Licensing and commercial packaging are decided in ADR-0008 and elsewhere; this ADR must not block an all-open or a split distribution.

## Options

| Option | Build cost for consumer | Reach | Maintenance for us |
| --- | --- | --- | --- |
| A. Source only (`add_subdirectory`, FetchContent) | High: full kernel build per consumer | Medium | Low |
| B. Package-manager ports (vcpkg, Conan 2) | Low once cached | High | Medium: two recipes, CI |
| C. Pre-built SDK bundles per release | Lowest | High on Windows | Medium to high: release matrix |
| D. System packages (apt, brew, winget, Chocolatey) | Lowest | Medium | High: per-distribution policy, slow updates |

Header-only distribution and a C-ABI-only monolith are not options here: ADR-0019 rejects the first and ADR-0020 adopts the second only as a facade.

## Decision

Distribute Stereon through three layered channels, all ending in `find_package(Stereon CONFIG REQUIRED)` and the consumer target defined by ADR-0019, and phase them across releases so that nothing is promised before it is tested.

1. **Channel A, source.** `add_subdirectory` and `FetchContent` work without extra steps, and `CMakePresets.json` carries the supported toolchain presets. This is the primary path for CellForge Studio and for contributors.
2. **Channel B, package-manager ports.** A vcpkg overlay port and a Conan 2 recipe live in the repository under `packaging/` and are tested in CI. Upstreaming to the public registries waits for 1.0, because both pin the toolchain, which is the only safe way to share C++26 binaries.
3. **Channel C, pre-built SDK bundles.** Tagged releases produce `stereon-<version>-<os>-<arch>-<compiler>.tar.zst` (`.zip` on Windows) with `include/`, `lib/`, `lib/cmake/Stereon/` and `share/doc/`. Launch triples are Windows x64 MSVC, Linux x64 GCC and Clang, and macOS arm64 AppleClang: one compiler per operating system until a named consumer needs more. Each bundle records the metadata ADR-0019 requires (kernel revision, architecture, compiler and standard library, runtime, configuration).
4. **Dependencies belong to the consumer.** The kernel calls `find_package` for its dependencies and never vendors them into the install tree. `STEREON_FETCH_DEPS=ON` enables a FetchContent fallback for standalone builds only. A minimum-version table is published.
5. **One contract, one smoke test.** Every channel is verified the same way: install, `find_package`, link `examples/consumer`, run. Non-CMake consumers receive the bundle plus `stereon.pc` generated from the same export.
6. **System packages are deferred** until after 1.0, and only if a packager volunteers.

### Rollout by version

| Version | What ships |
| --- | --- |
| 0.5.0 | Channel A with presets, consumer-owned dependencies (item 4), the installed config package and the `examples/consumer` smoke test in CI |
| 0.6.0 | Channels B and C: in-repo vcpkg overlay port and Conan 2 recipe, first bundles for the three launch triples |
| 0.7 to 0.9 | The C ABI of ADR-0020 as experimental, with ABI checks in CI; bundles may then be advertised as toolchain-independent only for the C facade |
| 1.0.0 | C ABI frozen for the major version; ports upstreamed; semantic-versioning guarantees take effect |
| after 1.0 | Additional compiler triples and system packages, on demand |

Releases before 0.5.0 are built from `main` through Channel A and make no packaging promise.

## Consequences

Easier: any consumer integrates with one line whichever channel they used; evaluators on Windows can try the kernel from a bundle without compiling it; the C facade lets bindings and plugins survive C++ API changes.

Harder: every public header change is also a packaging event, so the install export, both recipes and the bundle smoke test run in CI on each pull request; three toolchains at C++26 means tracking compiler gaps on three fronts; consumer-owned dependencies need a maintained version table and a working `find_package` for each on Windows.

To revisit: additional compiler triples when a named consumer needs one; whether the C facade is complete enough to be the plugin ABI (ADR-0019, section 5).

## Verification

- **Install and consume.** For each channel, install the kernel and build `examples/consumer` using only `find_package(Stereon CONFIG REQUIRED)`; no source or build-tree path may be required (ADR-0019 verification).
- **Matrix.** CI builds the vcpkg port, the Conan recipe and the three bundles on every tagged release and on pull requests that touch `packaging/` or the install rules.
- **Provenance.** Each bundle carries SHA-256 sums and the ADR-0019 metadata.
- **Dependency table.** CI configures against the minimum versions in the published table.

## Relationship to existing decisions

This ADR adds distribution channels and a release rollout and changes none of ADR-0019. Two points of an earlier draft of this decision are not carried over because ADR-0019 and ADR-0020 already decide them differently, and the owner should confirm that the existing ADRs stand:

- **Targets.** The draft proposed component targets `Stereon::core`, `Stereon::topo`, `Stereon::io-step` and `Stereon::stock`. ADR-0019 decides one aggregate target `stereon::stereon` with internal components that are not independently versioned. Component-level packages would need an amendment of ADR-0019 and are not assumed here.
- **Modules.** The draft offered C++26 named modules as a later additive target. ADR-0019 already treats module interface sources as part of the development package and makes their consumption part of its spike, so no separate decision is taken here.
