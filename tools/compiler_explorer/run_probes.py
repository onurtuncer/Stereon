#!/usr/bin/env python3
# SPDX-FileCopyrightText: 2026 Onur Tuncer and Stereon contributors
# SPDX-License-Identifier: MPL-2.0

"""CE-0 discovery and assembly-only language probes; no native qualification."""

import argparse
import hashlib
import json
from pathlib import Path
import subprocess
import sys
from urllib.error import URLError
from urllib.parse import quote
from urllib.request import Request, urlopen

ROOT = Path(__file__).resolve().parents[2]
PROBES = ROOT / "probes" / "compiler_explorer"
BASE_URL = "https://godbolt.org/api"
FLAGS = ("-std=c++26 -O2 -freflection -fcontracts "
         "-fcontract-evaluation-semantic=enforce -ffp-contract=off")
PROBE_NAMES = ("contracts", "reflection")
TIMEOUT = 30
MAX_RESPONSE = 8 * 1024 * 1024


class CEError(Exception):
    """Transport or response failure, not a compiler refusal."""


def request_json(path, payload=None):
    headers = {"Accept": "application/json", "User-Agent": "Stereon-CE-probes/0.1"}
    data = None
    if payload is not None:
        headers["Content-Type"] = "application/json"
        data = json.dumps(payload).encode("utf-8")
    request = Request(BASE_URL + path, data=data, headers=headers)
    try:
        with urlopen(request, timeout=TIMEOUT) as response:
            raw = response.read(MAX_RESPONSE + 1)
        if len(raw) > MAX_RESPONSE:
            raise CEError("CE response exceeded the size limit")
        return json.loads(raw)
    except (OSError, URLError, ValueError) as error:
        raise CEError(f"CE request failed: {error}") from error


def compilers():
    result = request_json("/compilers/c++")
    if not isinstance(result, list) or any(
        not isinstance(row, dict) or not isinstance(row.get("id"), str) for row in result
    ):
        raise CEError("unexpected CE compiler inventory")
    return result


def select_compiler(inventory, compiler_id):
    matches = [row for row in inventory if row["id"] == compiler_id]
    if len(matches) != 1:
        raise CEError(f"compiler ID absent or ambiguous: {compiler_id}")
    return matches[0]


def compile_probe(compiler_id, source):
    payload = {
        "source": source,
        "options": {
            "userArguments": FLAGS,
            "compilerOptions": {"skipAsm": False, "executorRequest": False},
            "filters": {"execute": False, "binary": False, "binaryObject": False},
            "tools": [],
            "libraries": [],
        },
    }
    result = request_json("/compiler/" + quote(compiler_id, safe="") + "/compile", payload)
    if not isinstance(result, dict) or type(result.get("code")) is not int:
        raise CEError("CE response has no integer compiler exit code")
    if result.get("timedOut") or result.get("timedOutInCompilation"):
        raise CEError("CE compilation timed out")
    if result["code"] == 0 and not isinstance(result.get("asm"), list):
        raise CEError("successful CE response has no assembly list")
    return result


def revision():
    return subprocess.check_output(
        ["git", "rev-parse", "HEAD"], cwd=ROOT, text=True
    ).strip()


def probe_record(compiler, name, commit):
    if name not in PROBE_NAMES:
        raise CEError(f"probe is not approved for public submission: {name}")
    path = PROBES / (name + ".cpp")
    # Only the two explicitly approved public language probes can be sent.
    source_bytes = subprocess.check_output(
        ["git", "show", f"{commit}:{path.relative_to(ROOT).as_posix()}"], cwd=ROOT
    )
    record = {
        "revision": commit,
        "probe": name,
        "kind": "standalone-language-reproducer",
        "source": source_bytes.decode("utf-8"),
        "sha256": hashlib.sha256(source_bytes).hexdigest(),
        "compiler": compiler,
        "flags": FLAGS,
        "mode": "assembly-only",
        "service": BASE_URL,
    }
    try:
        result = compile_probe(compiler["id"], record["source"])
    except CEError as error:
        record.update(status="unavailable", error=str(error))
        return record
    record.update(status="compiled" if result["code"] == 0 else "refused", result=result)
    return record


def write_record(path, record):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(record, indent=2, sort_keys=True) + "\n", encoding="utf-8")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--compiler", help="exact CE compiler ID; omit to discover only")
    parser.add_argument("--output", required=True, type=Path, help="output JSON path")
    args = parser.parse_args()
    commit = None
    try:
        commit = revision()
        inventory = compilers()
        if args.compiler is None:
            write_record(args.output, {"revision": commit, "service": BASE_URL,
                                       "status": "discovered", "compilers": inventory})
            return 0
        compiler = select_compiler(inventory, args.compiler)
        records = [probe_record(compiler, name, commit) for name in PROBE_NAMES]
        print(f"CE compiler: {compiler['id']} ({compiler.get('name', 'unknown name')})")
        for row in records:
            print(f"{row['probe']}: {row['status']}")
        write_record(args.output, {"revision": commit, "records": records})
        return 0 if all(row["status"] == "compiled" for row in records) else 1
    except (CEError, OSError, subprocess.CalledProcessError, UnicodeError) as error:
        write_record(args.output, {"revision": commit, "service": BASE_URL,
                                   "status": "unavailable", "error": str(error)})
        print(error, file=sys.stderr)
        return 1


if __name__ == "__main__":
    sys.exit(main())
