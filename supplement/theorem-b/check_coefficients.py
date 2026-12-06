#!/usr/bin/env python3
"""Verify the ambient collision claim in Theorem B(iv) over all integer dimensions.

The indeterminate N denotes the dimension. The four-block coordinate labels
are representatives only: N is never replaced by their number. Coefficients
in the free variables are affine functions of N, with exact integer
coefficients after clearing a common denominator in the vector v.
"""

from collections import Counter
from fractions import Fraction
from itertools import combinations, combinations_with_replacement
from math import comb, lcm


def fixed_slots(residue):
    """Fixed entries, up to a simultaneous relabelling of rows and columns."""
    if residue in (1, 3):
        fixed = [Fraction(1)]
    else:
        b = Fraction(2, 5) if residue == 0 else Fraction(1, 3)
        fixed = [Fraction(1), b - 2, b, Fraction(-1)]
    harmonic = {
        3: [Fraction(3), Fraction(15, 8), Fraction(5)],
        2: [Fraction(2), Fraction(6, 5), Fraction(3)],
    }.get(residue, [])
    return fixed + harmonic + [-v for v in harmonic]


# z[0]=1; z[1],...,z[8] are the x and y of the four free blocks.
BASIS = list(combinations_with_replacement(range(9), 2))
BASIS_INDEX = {m: i for i, m in enumerate(BASIS)}


def term_index(i, j):
    return BASIS_INDEX[min(i, j), max(i, j)]


def four_block_cells(residue):
    fixed = fixed_slots(residue)
    scale = lcm(*(v.denominator for v in fixed))
    # Each pair (a,j) represents the value a*z[j] after scaling v.
    slots = [(int(scale * value), 0) for value in fixed]
    for j in range(1, 9, 2):
        slots.extend([(scale, j), (scale, j + 1), (-scale, j), (-scale, j + 1)])

    # The free blocks each have zero sum. Norm includes every retained slot.
    s = sum(a for a, j in slots if j == 0)
    norm = [0] * len(BASIS)
    for a, j in slots:
        norm[term_index(j, j)] += a * a

    cells = []
    for i, (a, r) in enumerate(slots):
        for j, (b, u) in enumerate(slots):
            # M[i,j] = (N*delta_ij-2)*norm - 2*N*v_i*v_j + 4*s*v_j.
            intercept = [-2 * coefficient for coefficient in norm]
            slope = norm.copy() if i == j else [0] * len(norm)
            intercept[term_index(0, u)] += 4 * s * b
            slope[term_index(r, u)] -= 2 * a * b
            cells.append(tuple(zip(intercept, slope)))
    return cells


def common_integer_root(left, right, sign):
    """Find integer N with left(N)=sign*right(N) coefficient by coefficient."""
    root = None
    for (a, b), (c, d) in zip(left, right):
        constant = a - sign * c
        linear = b - sign * d
        if root is not None:
            if constant + linear * root != 0:
                return None
        elif linear:
            quotient, remainder = divmod(-constant, linear)
            if remainder:
                return None
            root = quotient
        elif constant:
            return None
    if root is None:
        raise ArithmeticError("Distinct cells have an identical signed entry for every N")
    return root


def check_class(residue):
    cells = four_block_cells(residue)
    exceptions = Counter()
    signed_tests = 0
    for left, right in combinations(cells, 2):
        for sign in (1, -1):
            root = common_integer_root(left, right, sign)
            if root is not None:
                exceptions[root] += 1
            signed_tests += 1
    if signed_tests != 2 * comb(len(cells), 2):
        raise ArithmeticError("Incomplete pair enumeration")
    compatible = sorted(n for n in exceptions if n > 0 and n % 4 == residue)
    print(f"class {residue}: {len(cells)} cells, {signed_tests} signed comparisons")
    print("  integer root -> number of signed collisions:", dict(sorted(exceptions.items())))
    print("  positive roots in the dimension class:", compatible)
    expected = {0: [4, 8], 1: [], 2: [2, 6, 10], 3: []}[residue]
    if compatible != expected:
        raise ArithmeticError(f"Unexpected positive roots for dimension class {residue}")
    return signed_tests


if __name__ == "__main__":
    total = sum(check_class(residue) for residue in range(4))
    print(f"PASS: {total} signed comparisons; no in-range ambient identities.")
