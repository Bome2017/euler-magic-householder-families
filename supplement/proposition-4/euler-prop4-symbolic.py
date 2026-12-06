"""Exact dimension-independent check of Proposition 4 in Mehat's 22 Sep 2026 note.

Run: python3 euler-prop4-symbolic.py   (Python 3 and SymPy).
No inputs or searches. Each local identity is a polynomial over the integers.
"""

import sympy as sp

N, C, S, W = sp.symbols("N C S W")
a, b, c, x, y, A, B = sp.symbols("a b c x y A B")
CHECKS = []


def certify(label, expression):
    if sp.expand(expression) != 0:
        raise AssertionError(f"{label}: nonzero discrepancy {sp.factor(expression)}")
    CHECKS.append(label)


def diagonal_sum(values, perm, norm, total):
    """Sum entries squared directly from H(1)H(v), restricted to these slots."""
    entries = []
    for i, j in enumerate(perm):
        dot = (N if i == j else 0) * norm - 2 * norm
        dot += -2 * N * values[i] * values[j] + 4 * total * values[j]
        entries.append(dot)
    return sum(e**2 for e in entries)


def check_block(label, data):
    vals = list(data) + [-z for z in data]
    h = len(data)
    length = 2 * h
    q = [(i + 1) % length for i in range(length)]
    qr = [(i + h + 1) % length for i in range(length)]
    norm = sum(z**2 for z in vals)
    P = sum(z**2 * vals[q[i]]**2 for i, z in enumerate(vals))
    baseline = 4 * length * C**2 + 16 * S**2 * norm + 4 * N**2 * P
    # In the harmonic case a*b+b*c-a*c=0. Exhibit the exact multiple
    # off this locus as well, without division by any block parameter.
    harmonic_defect = (a * b + b * c - a * c) if h == 3 else 0
    for name, perm, sign in [("q", q, 1), ("q∘r", qr, -1)]:
        actual = diagonal_sum(vals, perm, C, S)
        certify(f"{label} / {name}", actual - baseline - sign * 16 * N * C * harmonic_defect)
    if h == 2:
        kappa = sp.Symbol("kappa")
        g = 2*N*x**2*y**2 - kappa*(x**2 + y**2)
        certify("four-cycle contribution = 2g", N*P - kappa*norm - 2*g)


def check_centre(label, vals, q, r, kappa, K0):
    h = len(vals)
    total = sum(vals)                 # Signed blocks all sum to zero.
    norm = sum(v**2 for v in vals) + W # W = sum of squared norms over all blocks.
    qr = [q[j] for j in r]
    for name, perm in [("q", q), ("q∘r", qr)]:
        core = diagonal_sum(vals, perm, norm, total)
        # There are N-h block slots. Subtract the Gram constant N²*norm².
        # After subtracting 4N²*sum P_B on both sides, this is the entire defect.
        residual = core + 4*(N-h)*norm**2 + 16*total**2*W - N**2*norm**2
        certify(f"{label} / {name}", residual - 4*N*(K0 - kappa*W))


def main():
    check_block("signed four-cycle", (x, y))
    check_block("signed harmonic six-cycle", (a, b, c))
    check_centre("odd middle", [1], [0], [0], N-4, 0)
    # Slot order: g, f, r(f), r(g). q fixes f and cycles g,r(g),r(f).
    kappa = (N-2)*A**2 + 4*A*B - 2*B**2
    K0 = -(A-B)**2 * ((N+12)*A**2 + 2*(N-4)*A*B - (N-4)*B**2)
    check_centre("even core", [B, A, B-2*A, -A], [3, 1, 0, 2], [3, 2, 1, 0], kappa, K0)
    print("SymPy", sp.__version__)
    for label in CHECKS:
        print("PASS", label)
    print("Both permutation defects equal 4*N*(K0 + sum_B(N*P_B - kappa*c_B)).")


if __name__ == "__main__":
    main()
