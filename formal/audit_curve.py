#!/usr/bin/env python3
"""Audit the paired-rotation finite theorems and cross-check their computed data."""
import hashlib
import json
import re
import sys

from audit_paley import HERE, run


def main():
    print(run("lake", "env", "lean", "--version"))
    source = (HERE / "Curve12.lean").read_text()
    if re.search(r"\b(sorry|admit|axiom|native_decide|implemented_by|unsafe)\b|debug\.skipKernelTC", source):
        sys.exit("Unexpected proof directive in Curve12.lean")
    print(run("lake", "build", "Curve12"))
    print(run("lake", "env", "leanchecker", "-v", "Curve12"))
    report, exported = run("lake", "env", "lean", "--run", "AuditCurve.lean").rsplit("\n", 1)
    print(report)
    names = set(re.findall(r"^theorem (\w+)", source, flags=re.M))
    public = re.findall(r"^'HadamardEuler\.Curve12\.(\w+)' depends on axioms: \[([^\]]*)\]$", report, flags=re.M)
    if {n for n, _ in public} != names:
        sys.exit("Incomplete Curve12 axiom report")
    for name, axioms in public:
        if set(axioms.split(", ")) - {"propext", "Classical.choice", "Quot.sound"}:
            sys.exit(f"Unexpected axiom in {name}")
    data = json.loads(exported)
    raw = (HERE.parent / "constructions/order12_curve.json").read_bytes()
    cert = json.loads(raw)
    fields = {"row_pairs", "column_pairs", "paley_row_order", "paley_column_order", "flat_point",
              "vertices", "row_frequencies", "signed_column_frequencies", "cell_jets", "comparisons",
              "linear_ties", "distinct_linear_coefficients", "least_quadratic_gap_among_linear_ties",
              "extreme_slopes"}
    if set(data) != fields:
        sys.exit("Incomplete Lean data export")
    for k in sorted(fields):
        if data[k] != cert[k]:
            sys.exit(f"Certificate mismatch at {k}")
    print(f"All {len(data)} finite data fields match the paired-rotation certificate.")
    print(f"Certificate SHA-256 {hashlib.sha256(raw).hexdigest()}")


if __name__ == "__main__":
    main()
