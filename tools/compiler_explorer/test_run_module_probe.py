# SPDX-FileCopyrightText: 2026 Onur Tuncer and Stereon contributors
# SPDX-License-Identifier: MPL-2.0

import unittest
from unittest.mock import patch

import run_module_probe as module


class ModuleProbeTests(unittest.TestCase):
    def test_payload_is_bounded_and_no_execution(self):
        sources = {name: {"contents": name} for name in module.FILES}
        payload = module.request_body(sources)
        self.assertEqual(payload["source"], "CMakeLists.txt")
        self.assertEqual([f["filename"] for f in payload["files"]],
                         ["Probe.cppm", "main.cpp"])
        options = payload["options"]
        self.assertFalse(options["compilerOptions"]["executorRequest"])
        self.assertFalse(options["filters"]["execute"])
        self.assertEqual(options["compilerOptions"]["customOutputFilename"], "main")
        self.assertEqual(module.ENDPOINT, "/compiler/g162/build/cmake")

    @patch.object(module.subprocess, "check_output", return_value=b"source")
    def test_only_committed_fixture_files(self, git):
        self.assertEqual(tuple(module.committed_files("abc")), module.FILES)
        self.assertEqual([call.args[0][-1] for call in git.call_args_list],
                         [f"abc:probes/compiler_explorer/modules/{name}"
                          for name in module.FILES])

    def test_prior_language_results_required(self):
        rows = [{"revision": "abc", "status": "compiled", "compiler": {"id": "g162"},
                 "probe": name} for name in module.ce.PROBE_NAMES]
        evidence = {"revision": "abc", "records": rows}
        module.check_language_evidence(evidence, "abc")
        with self.assertRaises(module.ce.CEError):
            module.check_language_evidence(evidence, "other")
        rows[0]["status"] = "refused"
        with self.assertRaises(module.ce.CEError):
            module.check_language_evidence(evidence, "abc")

    def test_failed_stage_cannot_pass(self):
        self.assertEqual(module.classify({"code": 0, "buildsteps": [{"code": 1}],
                                         "asm": [{"text": "ret"}]}), "refused")
        self.assertEqual(module.classify({"code": 1}), "refused")

    def test_incomplete_evidence_cannot_pass(self):
        for response in ({}, {"code": 0}, {"code": 0, "asm": []},
                         {"code": 0, "timedOut": True, "asm": [{"text": "ret"}]}):
            self.assertEqual(module.classify(response), "unavailable")

    def test_build_success_is_not_execution_evidence(self):
        self.assertEqual(module.classify({"code": 0, "buildsteps": [{"code": 0}],
                                         "asm": [{"text": "ret"}]}),
                         "build-reported-success")

    def test_nested_cmake_response(self):
        """The final compile and its disassembly nest under "result" (godbolt /build/cmake)."""
        def response(inner):
            """A clean two-step cmake build whose final compile is inner."""
            return {"code": 0, "buildsteps": [{"code": 0}, {"code": 0}], "result": inner}
        self.assertEqual(module.classify(response({"code": 0, "asm": [{"text": "main:"}]})),
                         "build-reported-success")
        self.assertEqual(module.classify(response({"code": 1, "asm": [{"text": "main:"}]})),
                         "refused")
        for inner in ({"code": 0, "asm": []}, {"code": 0},
                      {"code": 0, "timedOut": True, "asm": [{"text": "main:"}]}):
            self.assertEqual(module.classify(response(inner)), "unavailable")


if __name__ == "__main__":
    unittest.main()
