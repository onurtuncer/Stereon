# SPDX-FileCopyrightText: 2026 Onur Tuncer and Stereon contributors
# SPDX-License-Identifier: MPL-2.0

import hashlib
import unittest
from unittest.mock import patch

import run_probes as ce


class CompilerExplorerTests(unittest.TestCase):
    @patch.object(ce, "request_json", return_value=[{"id": "gcc-test", "semver": "16.2"}])
    def test_discovery_and_exact_selection(self, request):
        inventory = ce.compilers()
        request.assert_called_once_with("/compilers/c++")
        self.assertEqual(ce.select_compiler(inventory, "gcc-test")["semver"], "16.2")
        with self.assertRaises(ce.CEError):
            ce.select_compiler(inventory, "gcc")

    @patch.object(ce, "request_json", return_value={"unexpected": True})
    def test_malformed_inventory(self, request):
        with self.assertRaises(ce.CEError):
            ce.compilers()

    @patch.object(ce, "request_json", return_value={"code": 0, "asm": [{"text": "ret"}]})
    def test_compile_assembly_only(self, request):
        self.assertEqual(ce.compile_probe("a/b", "int f();")["code"], 0)
        path, payload = request.call_args.args
        self.assertEqual(path, "/compiler/a%2Fb/compile")
        self.assertFalse(payload["options"]["filters"]["execute"])
        self.assertFalse(payload["options"]["compilerOptions"]["executorRequest"])
        self.assertEqual(payload["options"]["userArguments"], ce.FLAGS)

    @patch.object(ce, "request_json", return_value={"code": 0})
    def test_missing_assembly_is_not_success(self, request):
        with self.assertRaises(ce.CEError):
            ce.compile_probe("gcc-test", "int f();")

    @patch.object(ce, "request_json", return_value={"code": 1, "timedOut": True})
    def test_timeout_is_not_compiler_refusal(self, request):
        with self.assertRaises(ce.CEError):
            ce.compile_probe("gcc-test", "int f();")

    @patch.object(ce.subprocess, "check_output")
    @patch.object(ce, "compile_probe")
    def test_unapproved_probe_never_reads_or_uploads(self, compile_probe, git):
        with self.assertRaises(ce.CEError):
            ce.probe_record({"id": "g162"}, "../private", "abc")
        git.assert_not_called()
        compile_probe.assert_not_called()

    @patch.object(ce.subprocess, "check_output", return_value=b"int f();")
    @patch.object(ce, "compile_probe", return_value={"code": 1})
    def test_refusal_with_provenance(self, compile_probe, git):
        record = ce.probe_record({"id": "gcc-test"}, "contracts", "abc")
        self.assertEqual(record["status"], "refused")
        self.assertEqual(record["revision"], "abc")
        self.assertEqual(record["sha256"], hashlib.sha256(b"int f();").hexdigest())
        self.assertEqual(git.call_args.args[0][-1],
                         "abc:probes/compiler_explorer/contracts.cpp")

    @patch.object(ce.subprocess, "check_output", return_value=b"int f();")
    @patch.object(ce, "compile_probe", side_effect=ce.CEError("offline"))
    def test_unavailable_not_success(self, compile_probe, git):
        record = ce.probe_record({"id": "gcc-test"}, "reflection", "abc")
        self.assertEqual(record["status"], "unavailable")
        self.assertNotIn("result", record)


if __name__ == "__main__":
    unittest.main()
