#!/usr/bin/env python3
"""Master verification suite for lieb-alternating-group-explicit-finiteness (v2.0.0).

Runs all seven pure-stdlib exact rational verification scripts sequentially and
audits every Python file in the repository for zero bare assert statements.
"""
import ast
import os
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent
SCRIPTS = [
    ROOT / "scripts" / "certify_split_threshold_1e11.py",
    ROOT / "scripts" / "verify_two_slot_and_A16_A20_A25.py",
    ROOT / "scripts" / "verify_small_order_A8_A17_certs.py",
    ROOT / "scripts" / "verify_split_regimes_and_entropy.py",
    ROOT / "scripts" / "verify_double_hooks_and_one_contraction.py",
    ROOT / "scripts" / "verify_diamond_squares_and_peeling.py",
    ROOT / "scripts" / "verify_commutator_and_obstruction.py",
]


def check(cond, msg):
    if not cond:
        raise RuntimeError(msg)


def audit_zero_asserts():
    py_files = sorted(p for p in ROOT.rglob("*.py") if ".git" not in p.parts)
    check(len(py_files) == 8, f"expected 8 Python files, found {len(py_files)}: {[p.name for p in py_files]}")
    for p in py_files:
        tree = ast.parse(p.read_text(encoding="utf-8"), filename=str(p))
        hits = [node.lineno for node in ast.walk(tree) if isinstance(node, ast.Assert)]
        check(not hits, f"bare assert found in {p.relative_to(ROOT)} at lines {hits}")
    print(f"AST AUDIT PASS: 0 ast.Assert nodes across {len(py_files)} Python files")


def main():
    audit_zero_asserts()
    env = dict(os.environ)
    env["OMP_NUM_THREADS"] = "1"
    env["OPENBLAS_NUM_THREADS"] = "1"
    flags = ["-O"] if not __debug__ else ["-I", "-B"]
    for script in SCRIPTS:
        print(f"=== Running {script.relative_to(ROOT)} ===", flush=True)
        proc = subprocess.run(
            [sys.executable, *flags, str(script)],
            cwd=str(ROOT),
            env=env,
            text=True,
            capture_output=True,
        )
        if proc.returncode != 0:
            raise RuntimeError(
                f"{script.name} failed (exit {proc.returncode}):\n{proc.stdout}\n{proc.stderr}"
            )
        print(proc.stdout.strip(), flush=True)
    print("ALL 7 VERIFICATION MODULES PASSED (0 AST ASSERT NODES)")


if __name__ == "__main__":
    main()
