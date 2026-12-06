"""Second exact check of the four-block collision table by quadratic interpolation.

At each test vector, form the ordinary Householder matrix H(v) directly. The
retained entries of H(1)H(v) are N*H(v)[i,j] minus twice the jth column sum.
N is a formal integer dimension. The tests form a determining set for all
polynomials of total degree at most two in the eight free coordinates.
"""

from fractions import Fraction
from itertools import combinations
from math import lcm


# Each template is listed in a different coordinate order from the first check.
# The indices of the fixed centre are g, f, r(f), r(g) in the even cases.
def fixed_coordinates(residue):
    if residue == 1:
        return [1]
    if residue == 3:
        return [1, 3, Fraction(15, 8), 5, -3, -Fraction(15, 8), -5]
    b = Fraction(2, 5) if residue == 0 else Fraction(1, 3)
    centre = [b, 1, b - 2, -1]
    if residue == 2:
        centre += [2, Fraction(6, 5), 3, -2, -Fraction(6, 5), -3]
    return centre


def evaluation_points():
    # An extra point shortens most comparisons. The next 45 points suffice.
    yield [2, -3, 5, 7, -11, 13, 17, -19]
    yield [0] * 8
    for i in range(8):
        for sign in (-1, 1):
            vector = [0] * 8
            vector[i] = sign
            yield vector
    for i, j in combinations(range(8), 2):
        vector = [0] * 8
        vector[i] = vector[j] = 1
        yield vector


def pencil_values(fixed, parameters, scale):
    v = [int(scale * x) for x in fixed]
    for x, y in zip(parameters[::2], parameters[1::2]):
        v.extend([scale * y, -scale * x, -scale * y, scale * x])
    norm = sum(x*x for x in v)
    h = [[(norm if i == j else 0) - 2*a*b for j, b in enumerate(v)]
         for i, a in enumerate(v)]
    column_sums = [sum(column) for column in zip(*h)]
    return [(entry, -2 * col_sum) for row in h
            for entry, col_sum in zip(row, column_sums)]


def collision_dimension(a, b, sign):
    # Intersect all 46 affine equations N*slope + intercept = 0 over Z.
    candidate = None
    for (a_slope, a_intercept), (b_slope, b_intercept) in zip(a, b):
        slope = a_slope - sign * b_slope
        intercept = a_intercept - sign * b_intercept
        if candidate is not None:
            if candidate * slope + intercept:
                return None
        elif slope:
            candidate, remainder = divmod(-intercept, slope)
            if remainder:
                return None
        elif intercept:
            return None
    if candidate is None:
        raise ValueError("A signed collision is identical for every dimension")
    return candidate


def verify_class(residue):
    fixed = fixed_coordinates(residue)
    scale = lcm(*(Fraction(x).denominator for x in fixed))
    values = list(zip(*(pencil_values(fixed, pt, scale) for pt in evaluation_points())))
    totals = {}
    for a, b in combinations(values, 2):
        for sign in (1, -1):
            n = collision_dimension(a, b, sign)
            if n is not None:
                totals[n] = totals.get(n, 0) + 1
    return len(values) * (len(values) - 1), dict(sorted(totals.items()))


def main():
    expected = [[4, 8], [], [2, 6, 10], []]
    total = 0
    for residue in range(4):
        count, roots = verify_class(residue)
        in_class = [n for n in roots if n > 0 and n % 4 == residue]
        if in_class != expected[residue]:
            raise ValueError(f"Unexpected roots for class {residue}: {in_class}")
        print(f"class {residue}: {count} signed comparisons")
        print("  integer root -> number of signed collisions:", roots)
        print("  positive roots in the dimension class:", in_class)
        total += count
    print(f"PASS: {total} signed comparisons using interpolation.")


if __name__ == "__main__":
    main()
