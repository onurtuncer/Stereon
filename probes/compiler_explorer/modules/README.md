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

## Subsequent public CE experiment (not enabled here)

The [official API documentation](https://github.com/compiler-explorer/compiler-explorer/blob/main/docs/API.md)
describes a CMake project endpoint, `POST /api/compiler/g162/build/cmake`
(also `/api/compiler/g162/cmake`). The source is the CMakeLists.txt content;
the files array contains Probe.cppm and main.cpp. This is the next candidate
route for the same fixture, not a claim that the public runner supports
CMake modules. Use the documented build-system arguments, select Ninja if
necessary, and request the main executable. Keep the full response and
distinguish configure, compile, link and execution failures.

Do not send the CMake project to public CE until the first language-probe
results and the native fixture are reviewed. No external request is made
by this project or its native CI job. Partitions, transitive imports,
imported contracts, real Stereon consumers and SDK installation remain
separate follow-up slices.
