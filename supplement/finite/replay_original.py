"""Re-extract the fixed parameter data from the original September scripts."""
import hashlib
import json
from pathlib import Path
import sys

here = Path(__file__).resolve().parent
source = here.parent / "september"
records = json.loads((here / "certificates.json").read_text())

for name, expected in records["sha256_september_sources"].items():
    if hashlib.sha256((source / name).read_bytes()).hexdigest() != expected:
        raise ValueError(f"Source digest differs: {name}")

sys.path.insert(0, str(source))
from householder_families import certify

for record in records["records"]:
    n, t = record["n"], record["t0"]
    result = certify(n, t_user=t)
    if result is None:
        raise ValueError(f"Original generator did not certify order {n}")
    agreement = (
        result["M"] == record["matrix"] and result["V"] == record["v_polynomials_ascending"]
        and result["q"] == record["q"] and result["t0"] == t
        and result["deg_v"] == record["degree"]
        and result["diag_identities"] and result["gram_identity"] and result["coprime"]
    )
    if not agreement:
        raise ValueError(f"Original source disagrees at order {n}")
    print(f"September source reproduced order {n} at t={t}")
