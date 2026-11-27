"""Run every verification script and report a combined status.

Usage:  python3 verification/run_all.py
Requires only the Python 3 standard library (tested with Python 3.13).
"""
import os
import subprocess
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
SCRIPTS = [
    "check_A_qseries.py",
    "check_B_singular_values.py",
    "check_C_tower.py",
    "check_D_class_groups.py",
]

failed = []
for s in SCRIPTS:
    print("=" * 78)
    print(f"running {s}")
    print("=" * 78, flush=True)
    t0 = time.time()
    rc = subprocess.call([sys.executable, os.path.join(HERE, s)])
    print(f"--> {s}: {'OK' if rc == 0 else 'FAILED'} ({time.time() - t0:.1f}s)\n", flush=True)
    if rc:
        failed.append(s)

if failed:
    print("FAILED scripts:", ", ".join(failed))
    sys.exit(1)
print("All verification scripts passed.")
