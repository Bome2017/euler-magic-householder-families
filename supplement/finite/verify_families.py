"""Independently verify the September family data without importing its generator."""
import json
from math import gcd
from pathlib import Path
from sympy import Poly, QQ, symbols

HERE = Path(__file__).resolve().parent
ORDERS = [5, 8, 9, 10, 11, 12, 13, 14, 15, 16, 18, 19, 22]
X = symbols("t")


def require(condition, message):
    if not condition:
        raise ValueError(message)


def value(coeff, t):
    total = 0
    for a in reversed(coeff):
        total = total * t + a
    return total


def reflect_matrix(v):
    norm = sum(z*z for z in v)
    return [[(norm if i == j else 0) - 2*a*b for j, b in enumerate(v)]
            for i, a in enumerate(v)]


def raw_matrix(v, q):
    ones = reflect_matrix([1] * len(v))
    cols = list(zip(*reflect_matrix(v)))
    return [[sum(a * b for a, b in zip(row, cols[j])) for j in q] for row in ones]


def check_euler(matrix, gamma, check_gram=True):
    n = len(matrix)
    require(gamma > 0, "Nonpositive constant")
    require(sum(matrix[i][i]**2 for i in range(n)) == gamma, "Main diagonal")
    require(sum(matrix[i][n-1-i]**2 for i in range(n)) == gamma, "Antidiagonal")
    if check_gram:
        for rows in (matrix, list(zip(*matrix))):
            for i, row in enumerate(rows):
                for j in range(i + 1):
                    dot = sum(x*y for x, y in zip(row, rows[j]))
                    require(dot == (gamma if i == j else 0), "Gram identity")


def verify(record):
    n, q = record["n"], record["q"]
    coeff = record["v_polynomials_ascending"]
    require(len(coeff) == n and sorted(q) == list(range(n)), "Invalid dimensions")
    require(all(type(a) is int for row in coeff for a in row), "Noninteger coefficient")
    polys = [Poly.from_list(list(reversed(row)), gens=X, domain=QQ) for row in coeff]
    degree = int(max(p.degree() for p in polys))
    require(degree == record["degree"], "Degree differs from metadata")
    common = polys[0]
    for p in polys[1:]:
        common = common.gcd(p)
    require(common.degree() == 0, "Coordinate polynomials have a common root")

    # Gram follows identically from H(v)^2 = (v.v)^2 I. Independently check
    # both diagonal identities as polynomials of degree at most 4*degree.
    for t in range(-2 * degree, 2 * degree + 1):
        v = [value(row, t) for row in coeff]
        M = raw_matrix(v, q)
        gamma = (n * sum(a*a for a in v))**2
        check_euler(M, gamma, check_gram=False)

    t = record["t0"]
    v0 = [value(row, t) for row in coeff]
    raw = raw_matrix(v0, q)
    content = gcd(*(a for row in raw for a in row))
    require(content > 0, "Zero matrix")
    primitive = [[x // content for x in row] for row in raw]
    require(primitive == record["matrix"], "Certificate has different entries")
    gamma = record["gamma"]
    require(gamma * content**2 == (n * sum(a*a for a in v0))**2, "Scaling mismatch")
    check_euler(primitive, gamma)
    squares = {a*a for row in primitive for a in row}
    require(len(squares) == n*n, "Repeated square")
    v1 = [value(row, t+1) for row in coeff]
    require(any(v0[i]*v1[j] != v1[i]*v0[j] for i in range(n) for j in range(i)),
            "No projective variation between the tested parameters")
    print(f"order {n}: degree {degree}, {4*degree+1} exact interpolation points; "
          f"both Gram identities and both diagonals at t={t}, {len(squares)} distinct squares")


def main():
    data = json.loads((HERE / "certificates.json").read_text())
    require([r["n"] for r in data["records"]] == ORDERS, "Order coverage mismatch")
    for r in data["records"]:
        verify(r)
    print("PASS: all 13 families, including all 12 orders outside Theorem B between 8 and 22.")


if __name__ == "__main__":
    main()
