#!/usr/bin/env python3
"""Master exact-rational verification runner for all certificates in the preprint:
  1. scripts/certify_split_threshold_2_5120.py          (Theorem A: explicit finite threshold N_split = 2^5120)
  2. scripts/verify_split_regimes_and_entropy.py        (Theorem A: small-width, large-Q, local, and entropy regimes)
  3. scripts/verify_small_order_A8_A17_certs.py         (Theorem B: 22 classical exact rational split certs for n = 8..17)
  4. scripts/verify_double_hooks_and_one_contraction.py (Theorem C: all-order even double hooks & one-contraction checks)
  5. scripts/verify_diamond_squares_and_peeling.py      (Theorem C: diamond split bound, squares (d^d), outer-hook peeling)
  6. scripts/verify_commutator_and_obstruction.py       (Theorem C & Obstruction: commutator majorant & r >= 55 barrier)

Zero ast.Assert nodes across all modules; pure Python 3 stdlib; byte-identical under `-I -B` and `-O`.
"""

import ast
import pathlib
import subprocess
import sys

SCRIPTS = [
    "certify_split_threshold_2_5120.py",
    "verify_split_regimes_and_entropy.py",
    "verify_small_order_A8_A17_certs.py",
    "verify_double_hooks_and_one_contraction.py",
    "verify_diamond_squares_and_peeling.py",
    "verify_commutator_and_obstruction.py",
]


def main():
    root = pathlib.Path(__file__).resolve().parent
    scripts_dir = root / "scripts"

    # 1. Verify zero ast.Assert nodes across verify_all.py and all 6 modules
    all_py = [root / "verify_all.py"] + [scripts_dir / name for name in SCRIPTS]
    for p in all_py:
        tree = ast.parse(p.read_text(encoding="utf-8"))
        asserts = [node for node in ast.walk(tree) if isinstance(node, ast.Assert)]
        if asserts:
            raise RuntimeError(f"Found {len(asserts)} ast.Assert nodes in {p.name}")
    print(f"AST check passed: 0 ast.Assert nodes across {len(all_py)} Python files.")

    # 2. Propagate isolation/optimization flags consistently to child processes
    flags = []
    if sys.flags.isolated:
        flags.append("-I")
    if sys.flags.dont_write_bytecode:
        flags.append("-B")
    if sys.flags.optimize:
        flags.append("-" + "O" * sys.flags.optimize)

    for idx, name in enumerate(SCRIPTS, 1):
        script_path = scripts_dir / name
        print(f"[{idx}/{len(SCRIPTS)}] Running {name} ...")
        proc = subprocess.run(
            [sys.executable, *flags, str(script_path)],
            capture_output=True,
            text=True,
        )
        if proc.returncode != 0:
            sys.stderr.write(proc.stdout)
            sys.stderr.write(proc.stderr)
            raise RuntimeError(f"{name} exited with status {proc.returncode}")
        for line in proc.stdout.strip().splitlines():
            print(f"    {line}")

    print("ALL 6 EXACT-RATIONAL VERIFICATION MODULES PASSED.")


if __name__ == "__main__":
    main()
