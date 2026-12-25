# CE-0: native named-module feasibility fixture

This tiny standalone project isolates the next CE integration risk: compile
a C++26 named-module interface, archive the compiled object, import the
module in a separate translation unit, link the executable and run it.
It does not depend on Stereon libraries or any third-party library, and is
not a replacement implementation of geometry.

The module exports a constexpr function (verified by a static assertion in
the consumer) and a non-inline function (verified by linking and execution).
The fixture deliberately omits reflection, contracts and module partitions
so that a failure can be attributed to the minimal module/build path first.
It requires Linux x86-64 GCC 16.2.0, CMake 3.30+ and Ninja, with floating-point
contraction disabled to mirror the reference numerical build policy.

From the repository root, using the reference compiler:

```sh
cmake -S probes/compiler_explorer/modules -B build/ce-module -G Ninja \
  -DCMAKE_CXX_COMPILER=g++ -DCMAKE_BUILD_TYPE=Release
cmake --build build/ce-module --verbose
ctest --test-dir build/ce-module --output-on-failure --no-tests=error
```

The separate native CI job uses the same GCC container as the kernel and
archives the checkout revision, toolchain metadata, configure/build/test
logs and compile commands. This provides native evidence independently of
the public CE service and any failures in the full kernel build.

## Public CE build experiment

The [official API documentation](https://github.com/compiler-explorer/compiler-explorer/blob/main/docs/API.md)
describes a CMake project endpoint, `POST /api/compiler/g162/build/cmake`
(also `/api/compiler/g162/cmake`). The source is the CMakeLists.txt content;
the files array contains Probe.cppm and main.cpp. This is the next candidate
route for the same fixture, not a claim that the public runner supports
CMake modules. Use the documented build-system arguments, select Ninja if
necessary, and request the main executable. Keep the full response and
distinguish configure, compile, link and execution failures.

The public job in the native feasibility workflow requires the native
compile/link/run job to pass, runs offline tests and the two live reference
language probes on the same revision, then makes one CMake build request.
It is enabled only for manual dispatch and this repository's own
`ce/public-module-build-spike` branch. No external fork triggers it.

The response, exact request, committed source hashes and revision are
archived. A refusal, timeout or missing build/disassembly evidence is
not a pass. Even a reported build success does not verify remote execution;
that is a distinct next experiment after reviewing actual output.

Partitions, transitive imports, imported contracts, real Stereon consumers
and SDK installation remain follow-up slices.
