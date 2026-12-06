#!/usr/bin/env python3
"""Run all algebraic identity, coefficient, saturated-repair, regular, and cographic verifiers."""
import os, subprocess, sys, tempfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
PY_CHECKS = [
    "check_identities.py",
    "combinatorics.py",
    "exterior.py",
    "matrix_checks.py",
    "coefficients.py",
    "check_coefficients.py",
    "saturated.py",
    "regular.py",
    "short_identity.py",
]

def main() -> None:
    for name in PY_CHECKS:
        print(f"=== {name} ===")
        subprocess.run([sys.executable, "-B", str(HERE / name)], cwd=str(HERE), check=True)
    if "--skip-cpp" not in sys.argv:
        print("=== cographic7.cpp ===")
        with tempfile.TemporaryDirectory() as td:
            exe = Path(td) / "cographic7"
            subprocess.run(["c++", "-O3", "-std=c++17", str(HERE / "cographic7.cpp"), "-o", str(exe)], cwd=str(HERE), check=True)
            subprocess.run([str(exe)], cwd=str(HERE), check=True)
    print("ALL IDENTITY AND INTEGRAL PREFIX CHECKS PASSED")

if __name__ == "__main__":
    main()
