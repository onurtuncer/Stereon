#!/usr/bin/env python3
# SPDX-FileCopyrightText: 2026 Onur Tuncer and Stereon contributors
# SPDX-License-Identifier: MPL-2.0

"""CE-0: submit only the approved standalone module fixture, without execution."""

import argparse
import hashlib
import json
from pathlib import Path
import subprocess
import sys

import run_probes as ce

COMPILER = "g162"
FILES = ("CMakeLists.txt", "Probe.cppm", "main.cpp")
ENDPOINT = f"/compiler/{COMPILER}/build/cmake"


def committed_files(commit):
    sources = {}
    for name in FILES:
        path = f"probes/compiler_explorer/modules/{name}"
        raw = subprocess.check_output(["git", "show", f"{commit}:{path}"], cwd=ce.ROOT)
        sources[name] = {"contents": raw.decode("utf-8"),
                         "sha256": hashlib.sha256(raw).hexdigest()}
    return sources


def request_body(sources):
    return {
        "source": sources["CMakeLists.txt"]["contents"],
        "files": [{"filename": name, "contents": sources[name]["contents"]}
                  for name in FILES[1:]],
        "options": {
            "userArguments": "",
            "compilerOptions": {
                "executorRequest": False,
                "buildSystemArgs": "-G Ninja -DCMAKE_BUILD_TYPE=Release",
                "customOutputFilename": "main",
            },
            "filters": {"binary": True, "execute": False},
            "tools": [],
            "libraries": [],
        },
        "allowStoreCodeDebug": False,
    }


def check_language_evidence(evidence, commit):
    if not isinstance(evidence, dict) or evidence.get("revision") != commit:
        raise ce.CEError("language evidence is not for this revision")
    records = evidence.get("records")
    if not isinstance(records, list) or len(records) != len(ce.PROBE_NAMES):
        raise ce.CEError("language evidence is incomplete")
    names = []
    for row in records:
        if (not isinstance(row, dict) or row.get("revision") != commit
                or row.get("status") != "compiled"
                or not isinstance(row.get("compiler"), dict)
                or row["compiler"].get("id") != COMPILER):
            raise ce.CEError("reference language probes have not passed")
        names.append(row.get("probe"))
    if set(names) != set(ce.PROBE_NAMES):
        raise ce.CEError("reference language probes are missing or duplicated")


def stage_status(stage):
    """Classify one CE compile stage by its exit code and timeout flags, or None if it passed."""
    if not isinstance(stage, dict) or type(stage.get("code")) is not int:
        return "unavailable"
    if stage.get("timedOut") or stage.get("timedOutInCompilation"):
        return "unavailable"
    return None if stage["code"] == 0 else "refused"


def final_compile(result):
    """The stage holding the disassembly: CE's cmake endpoint nests it under "result"."""
    inner = result.get("result")
    return inner if isinstance(inner, dict) else result


def classify(result):
    """Classify a CE cmake build response; only a clean build with disassembly passes."""
    # A successful HTTP response alone is not a successful build.
    if not isinstance(result, dict) or type(result.get("code")) is not int:
        return "unavailable"
    if result.get("timedOut") or result.get("timedOutInCompilation"):
        return "unavailable"
    final = final_compile(result)
    if final is not result and (status := stage_status(final)) is not None:
        return status
    steps = result.get("buildsteps", [])
    if not isinstance(steps, list) or any(
        not isinstance(step, dict) or type(step.get("code")) is not int
        for step in steps
    ):
        return "unavailable"
    if result["code"] != 0 or any(step["code"] != 0 for step in steps):
        return "refused"
    # Require evidence of the selected executable's disassembly. A success
    # lacking that evidence is deliberately inconclusive.
    asm = final.get("asm")
    if not isinstance(asm, list) or not any(
        isinstance(line, dict) and isinstance(line.get("text"), str)
        and line["text"].strip() for line in asm
    ):
        return "unavailable"
    return "build-reported-success"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--language-evidence", required=True, type=Path)
    parser.add_argument("--output", required=True, type=Path)
    args = parser.parse_args()
    record = {"service": ce.BASE_URL, "endpoint": ENDPOINT, "compiler": COMPILER,
              "mode": "cmake-build-and-disassembly-only", "execution_verified": False}
    try:
        commit = ce.revision()
        record["revision"] = commit
        evidence = json.loads(args.language_evidence.read_text(encoding="utf-8"))
        check_language_evidence(evidence, commit)
        sources = committed_files(commit)
        payload = request_body(sources)
        record.update(sources=sources, request=payload)
        result = ce.request_json(ENDPOINT, payload)
        record.update(result=result, status=classify(result))
    except (ce.CEError, OSError, ValueError, subprocess.CalledProcessError) as error:
        record.update(status="unavailable", error=str(error))
    ce.write_record(args.output, record)
    print(f"CE module project: {record['status']}")
    return 0 if record["status"] == "build-reported-success" else 1


if __name__ == "__main__":
    sys.exit(main())
