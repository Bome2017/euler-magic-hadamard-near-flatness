#!/usr/bin/env python3
"""Rebuild and kernel-check the rational secant lemmas, then audit every theorem."""
import json
import re

from audit_paley import HERE, run


def main():
    version = run("lake", "env", "lean", "--version")
    if "version 4.32.2" not in version:
        raise SystemExit(f"Unexpected Lean version: {version}")
    print(version)
    if json.loads((HERE / "lake-manifest.json").read_text())["packages"] != []:
        raise SystemExit("Unexpected external dependencies")
    for name in ("Secant.lean", "AuditSecant.lean"):
        source = (HERE / name).read_text()
        if re.search(r"\b(sorry|admit|axiom|native_decide|implemented_by|unsafe)\b|debug\.skipKernelTC", source):
            raise SystemExit(f"Unexpected proof directive in {name}")
    print(run("lake", "build", "Secant"))
    print(run("lake", "env", "leanchecker", "-v", "Secant"))
    report = run("lake", "env", "lean", "AuditSecant.lean")
    print(report)
    declarations = set(re.findall(r"^theorem (\w+)", (HERE / "Secant.lean").read_text(), re.M))
    checks = re.findall(
        r"^'HadamardEuler\.Secant\.(\w+)' (?:depends on axioms: \[([^\]]*)\]|does not depend on any axioms)\s*$",
        report, re.M)
    if not declarations or len(checks) != len(declarations) or {name for name, _ in checks} != declarations:
        raise SystemExit("Incomplete Secant theorem audit")
    allowed = {"propext", "Classical.choice", "Quot.sound"}
    for name, axioms in checks:
        if {a.strip() for a in axioms.split(",") if a.strip()} - allowed:
            raise SystemExit(f"Unexpected axiom for {name}")
    print(f"Checked all {len(checks)} public Secant theorems.")


if __name__ == "__main__":
    main()
