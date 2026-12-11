#!/usr/bin/env python3
"""Replay the pinned, dependency-free Paley proof and compare it with the differential certificate."""
import hashlib
import json
from pathlib import Path
import re
import subprocess
import sys

HERE = Path(__file__).resolve().parent


def run(*args):
    result = subprocess.run(args, cwd=HERE, text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    if result.returncode:
        sys.exit(result.stdout)
    return result.stdout.strip()


def main():
    version = run("lake", "env", "lean", "--version")
    if not re.search(r"version 4\.32\.2\b", version):
        sys.exit(f"Unexpected Lean version: {version}")
    print(version)
    if json.loads((HERE / "lake-manifest.json").read_text())["packages"] != []:
        sys.exit("Expected an empty external dependency list")
    declarations = (HERE / "Paley12.lean").read_text()
    forbidden = r"\b(sorry|admit|axiom|native_decide|implemented_by|unsafe)\b|debug\.skipKernelTC"
    if re.search(forbidden, declarations):
        sys.exit("Disallowed source directive in Paley12.lean")
    print("Source scan passed; the locked manifest has zero external packages.")
    print(run("lake", "build", "Paley12"))
    print(run("lake", "env", "leanchecker", "-v", "Paley12"))
    audit = run("lake", "env", "lean", "Audit.lean")
    print(audit)
    expected = set(re.findall(r"^theorem (\w+)", declarations, flags=re.M))
    reports = re.findall(r"^'HadamardEuler\.Paley12\.(\w+)' depends on axioms: \[([^\]]*)\]$", audit, flags=re.M)
    if {name for name, _ in reports} != expected:
        sys.exit("Axiom report did not cover all public theorem declarations")
    allowed = {"propext", "Classical.choice", "Quot.sound"}
    for name, axioms in reports:
        if set(axioms.split(", ")) - allowed:
            sys.exit(f"Unexpected axiom in {name}")
    cert_bytes = (HERE.parent / "differential/paley12_differential.json").read_bytes()
    cert = json.loads(cert_bytes)
    exported = json.loads(run("lake", "env", "lean", "--run", "Export.lean"))
    fields = {"generators", "hadamard", "tangent_skew_matrix", "entry_square_jacobian",
              "energy_jacobian", "entry_square_derivative_vector"}
    if fields != set(exported):
        sys.exit("Incomplete Lean export")
    for field in sorted(fields):
        if cert[field] != exported[field]:
            sys.exit(f"Lean and JSON differ at {field}")
    print("Six computed fields match: two matrices, 66 generators, both Jacobians and 144 slopes.")
    print(f"Certificate SHA-256 {hashlib.sha256(cert_bytes).hexdigest()}")


if __name__ == "__main__":
    main()
