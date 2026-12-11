"""Verify the exact equivalence of two published order-seven matrices.

K is transcribed from Theorem 1.1 of A. Kishore, Zenodo v1.0.0,
https://doi.org/10.5281/zenodo.24590093. W is Mehat's order-seven base case.
The permutation is written in zero-based coordinates.
"""
import json
from pathlib import Path

K = [[36, -27, 20, 242, -6, 230, -314],
     [260, 266, 42, -45, 264, 22, -14],
     [118, 142, 168, -180, -327, 88, -56],
     [312, -234, -134, -54, -52, -158, -109],
     [-175, 16, -46, -280, 106, -68, -292],
     [-24, 18, 294, 146, 4, -307, -98],
     [-34, 256, -275, 130, -148, -166, -62]]
pi = (2, 5, 6, 3, 0, 1, 4)
left = (-1, 1, -1, -1, -1, 1, 1)
right = (1, 1, -1, -1, 1, -1, -1)
cells = range(7)
data = json.loads((Path(__file__).resolve().parent / "supplement/finite/base_cases.json").read_text())
W, = [row["matrix"] for row in data["records"] if row["n"] == 7]

def require(condition, description):
    if not condition:
        raise ValueError(description)

require(sorted(pi) == list(cells) and all(pi[6-i] == 6-pi[i] for i in cells),
        "Invalid reversal-preserving permutation")
for name, matrix in (("Kishore", K), ("Mehat", W)):
    require(len(matrix) == 7 and all(len(row) == 7 for row in matrix), "Invalid shape")
    require(all(sum(matrix[i][k]*matrix[j][k] for k in cells) == (461**2 if i == j else 0)
                for i in cells for j in cells), "Invalid Gram identity")
    require(sum(matrix[i][i]**2 for i in cells) == sum(matrix[i][6-i]**2 for i in cells)
            == 461**2, "Invalid diagonal sums")
    require(len({x*x for row in matrix for x in row}) == 49, "Repeated entry square")
    print(name, "passes both diagonal sums, Gram identity and 49 distinct squares.")
require(all(W[i][j] == left[i]*right[j]*K[pi[j]][pi[i]] for i in cells for j in cells),
        "Representatives do not satisfy the signed-transpose certificate")
print("All 49 signed-transpose identities pass. The permutation preserves reversal.")
