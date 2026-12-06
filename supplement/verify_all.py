"""Replay the stored certificates in this private classification package."""
from pathlib import Path
import json
import subprocess
import sys

root = Path(__file__).resolve().parent
sys.path.insert(0, str(root / "finite"))
from verify_families import check_euler, require

base = json.loads((root / "finite" / "base_cases.json").read_text())["records"]
require([r["n"] for r in base] == [1, 4, 6, 7], "Small-order coverage mismatch")
for record in base:
    M, n = record["matrix"], record["n"]
    require(len(M) == n and all(len(row) == n for row in M), "Base matrix shape")
    require(all(type(x) is int for row in M for x in row), "Base matrix integrality")
    check_euler(M, record["gamma"])
    require(len({x*x for row in M for x in row}) == n*n, "Base matrix properness")
    print(f"Base case {n}: gamma={record['gamma']}, {n*n} distinct squared entries", flush=True)

for script in (
    "finite/replay_original.py",
    "finite/verify_families.py",
    "proposition-4/euler-prop4-symbolic.py",
    "theorem-b/check_coefficients.py",
    "theorem-b/check_interpolation.py",
):
    print(f"Running {script}", flush=True)
    subprocess.run([sys.executable, "-B", str(root / script)], check=True)
print("PASS: finite certificates and symbolic identities. See Theorem B and Corollary 5 of the paper for the uniform proof and classification.")
