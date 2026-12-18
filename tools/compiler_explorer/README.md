# Compiler Explorer: first feasibility slice

See [CE_TODO.md](../../CE_TODO.md) and [ADR-0064](../../docs/adr/0064-compiler-explorer-integration.md).

This is an assembly-only diagnostic client using the public CE REST API. It
does not establish a matching compiler build, native link/execute support,
module graph support or numerical performance. No production kernel is sent.

From the repository root:

```sh
python3 -m unittest discover -s tools/compiler_explorer -p 'test_*.py'
python3 tools/compiler_explorer/run_probes.py --output build/ce/compilers.json
python3 tools/compiler_explorer/run_probes.py --compiler g162 --output build/ce/probes.json
```

On 2026-12-18, the [public CE compiler inventory](https://godbolt.org/api/compilers/c%2B%2B)
listed `g162` as x86-64 GCC 16.2 and `g162assert` as the assertions variant.
Select `g162` for the first reference attempt, with no implicit fallback.
This confirms the published ID, not binary identity with the native GCC
container. The two probes check GCC 16.2.0 and Linux x86-64 predefined
macros; a different compiler is expected to refuse them. The two
standalone language reproducers are read from the Git HEAD revision,
not the working tree. Each compilation records source and SHA-256,
revision, compiler metadata, options, status and complete JSON response.
The fixed flags match the relevant reference language/rounding options;
this is not the full Stereon build configuration. No linking or execution
is requested. Refusal or unavailable evidence returns nonzero.

The manual workflow runs offline tests first and archives the diagnostic
JSON even on failure. For initial feasibility only, the same workflow
also runs the two fixed public probes on the repository's own
`ce/first-probe-runner` PR branch with compiler `g162`. No external fork
or other PR branch triggers this live job. Remove this bootstrap
condition after capturing and reviewing the first real evidence. Each invocation makes at most three requests, with a
30-second socket timeout and bounded response size; no automatic retry.
No credentials, arbitrary file upload, remote execution or nightly polling.
Further phases will add cache/rate policy, exact compiler version checking,
native multi-file module/link/execute tests and mechanically sourced
numerical probes only after reviewing this first result.

API reference: https://github.com/compiler-explorer/compiler-explorer/blob/main/docs/API.md
