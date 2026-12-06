#!/usr/bin/env python3
"""
One-parameter families of proper Euler magic matrices

    M_n(t) = H(1) * H(v_n(t)) * P_n ,        n = 5 and every n >= 8,

in the conventions of verify_5.py:

    H(v) = (v.v) I - 2 v v^T ,   A = H(1) H(v) ,   M[i][j] = A[i][q[j]] .

For every v and q, M M^T = gamma I with gamma = n^2 (v.v)^2.  M is Euler magic iff

    D_q(v)  = sum_i A[i][q(i)]^2       - gamma = 0      (main diagonal)
    D_qr(v) = sum_i A[i][q(n-1-i)]^2   - gamma = 0      (antidiagonal).

Where the families come from (details in the accompanying note):

  * n = 5: the family of verify_5.py.
  * n = 8, 10, 11, 14: explicit integer families, stored in householder_small_n.py
    (asymptotic lines on balanced templates).
  * every other n >= 9: a centre (the middle coordinate if n is odd, a 4-point core if n is even), one harmonic
    6-cycle if n = 2, 3 (mod 4), and m free 4-cycles with values (x_l, y_l, -x_l, -y_l).  On this template
        D_q = D_qr = 4n * Gamma,   Gamma = K + 2 * sum_l (2n x_l^2 y_l^2 - kappa (x_l^2 + y_l^2)),
    where K and kappa depend only on the centre and the 6-cycle.  The y_l are fixed on the sphere
    sum_l y_l^2 = rho, and x runs through the quadric sum_l alpha_l x_l^2 = kappa rho - K/2 (alpha_l = 2n y_l^2 - kappa),
    by reflecting its rational point p = (1/k, ..., 1/k) in the lines of a pencil.  This makes v_n(t) quadratic in t.

For each n the script proves, in exact integer arithmetic:

  (1) D_q(v) = 0 and D_qr(v) = 0 as identities in Z[t]           (plain polynomial arithmetic);
  (2) M M^T = gamma I as an identity in Z[t]: each entry of M M^T - gamma I has degree <= 2 deg M = 4 deg v,
      and it vanishes at 4 deg v + 1 integer points;
  (3) M(t0) is proper (and Euler magic) for one integer t0;
  (4) the coordinates of v_n(t) have no common factor, so v_n(t) != 0 and gamma(t) > 0 for every real t.

By (3), no collision polynomial M_a(t) -+ M_b(t) vanishes identically.  Each has at most deg M roots, so M_n(t) is
proper for all but finitely many t.  (Note on degrees: if deg v = e, then deg M = 2e and gamma has degree 4e.)

Usage:
    python3 householder_families.py                       # n = 5 and 8..40
    python3 householder_families.py 5 8-30 57 100
    python3 householder_families.py 5 8-20 --write-solutions hh_examples.py
    ./verify hh_examples                                  # Peter's verify.py accepts the written file

Plain Python 3 (integers and fractions only).
"""
import sys
from fractions import Fraction as Fr
from itertools import chain
from math import gcd, isqrt

from householder_small_n import FAMILIES


# ----------------------------------------------------------------------------------------------------------------
# integer / rational polynomials: coefficient lists, t^0 first
# ----------------------------------------------------------------------------------------------------------------
def trim(a):
    a = list(a)
    while a and a[-1] == 0:
        a.pop()
    return a


def padd(a, b):
    r = [0] * max(len(a), len(b))
    for i, x in enumerate(a):
        r[i] += x
    for i, x in enumerate(b):
        r[i] += x
    return trim(r)


def psub(a, b):
    return padd(a, [-x for x in b])


def pscale(a, c):
    return trim([c * x for x in a])


def pmul(a, b):
    if not a or not b:
        return []
    r = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b):
                r[i + j] += x * y
    return trim(r)


def peval(a, t):
    r = 0
    for x in reversed(a):
        r = r * t + x
    return r


def pdeg(a):
    return len(trim(a)) - 1


def pgcd(a, b):
    """monic gcd over Q"""
    a, b = trim([Fr(x) for x in a]), trim([Fr(x) for x in b])
    while b:
        while len(a) >= len(b) and a:
            f = a[-1] / b[-1]
            s = len(a) - len(b)
            a = trim([x - f * (b[i - s] if 0 <= i - s < len(b) else 0) for i, x in enumerate(a)])
        a, b = b, a
    return [x / a[-1] for x in a] if a else []


def pdivexact(a, g):
    a = [Fr(x) for x in a]
    out = [Fr(0)] * (len(a) - len(g) + 1)
    for s in range(len(out) - 1, -1, -1):
        f = a[s + len(g) - 1] / g[-1]
        out[s] = f
        for i, y in enumerate(g):
            a[s + i] -= f * y
    assert not trim(a)
    return trim(out)


def coprime(V):
    """True if the coordinates have no common factor over Q, i.e. no common complex zero"""
    g = []
    for x in V:
        g = pgcd(g, x) if g else pgcd(x, x)
    return len(g) == 1


def normalise(V):
    """Remove the common polynomial factor, clear denominators, remove the integer content."""
    g = []
    for x in V:
        g = pgcd(g, x) if g else pgcd(x, x)
    if len(g) > 1:
        V = [pdivexact(x, g) for x in V]
    den = 1
    for x in V:
        for c in x:
            den = den * Fr(c).denominator // gcd(den, Fr(c).denominator)
    W = [[int(Fr(c) * den) for c in x] for x in V]
    cont = 0
    for x in W:
        for c in x:
            cont = gcd(cont, c)
    return [trim([c // cont for c in x]) for x in W]


# ----------------------------------------------------------------------------------------------------------------
# Euler magic tests (as in verify.py) and the product M = H(1) H(v) P
# ----------------------------------------------------------------------------------------------------------------
def is_proper(M):
    S = set(chain.from_iterable(M))
    if len(S) < len(M) ** 2:
        return False
    return not any(-s in S for s in S if s != 0)


def is_magic(M):
    n = len(M)
    gamma = sum(z ** 2 for z in M[0])
    for j in range(n):
        for i in range(j + 1):
            if sum(x * y for x, y in zip(M[i], M[j])) != (gamma if i == j else 0):
                return False
    if sum(M[i][i] ** 2 for i in range(n)) != gamma:
        return False
    return sum(M[i][n - 1 - i] ** 2 for i in range(n)) == gamma


def householder(tup):
    n = len(tup)
    c = sum(z ** 2 for z in tup)
    return [[(c if i == j else 0) - 2 * tup[i] * tup[j] for j in range(n)] for i in range(n)]


def prod(A, B):
    return [[sum(A[i][k] * B[k][j] for k in range(len(B))) for j in range(len(B[0]))] for i in range(len(A))]


def product_matrix(v, q):
    """M[i][j] = (H(1) H(v))[i][q[j]], via the closed form A_ik = n c d_ik - 2n v_i v_k - 2c + 4 s v_k."""
    n = len(v)
    c = sum(x * x for x in v)
    s = sum(v)
    A = [[(n * c if i == k else 0) - 2 * n * v[i] * v[k] - 2 * c + 4 * s * v[k] for k in range(n)] for i in range(n)]
    return [[A[i][q[j]] for j in range(n)] for i in range(n)]


def reduce_matrix(M):
    g = 0
    for x in chain.from_iterable(M):
        g = gcd(g, x)
    return [[x // g for x in row] for row in M] if g > 1 else M


# ----------------------------------------------------------------------------------------------------------------
# the uniform template (centre + fixed harmonic 6-cycle + m free 4-cycles)
# ----------------------------------------------------------------------------------------------------------------
CLASSES = {  # n mod 4 : (centre, fixed 6-cycles, rule for k, number of coordinates outside the free 4-cycles)
    1: (("MID", Fr(1)), [], lambda n: Fr(1), 1),
    3: (("MID", Fr(1)), [(Fr(3), Fr(15, 8), Fr(5))], lambda n: Fr(n), 7),
    0: (("C4", Fr(1), Fr(2, 5)), [], lambda n: Fr(1), 4),
    2: (("C4", Fr(1), Fr(1, 3)), [(Fr(2), Fr(6, 5), Fr(3))], lambda n: Fr(n), 10),
}


def layout(n, sixes, m, centre):
    """Positions are filled from the outside in.  A 2h-cycle i1 -> .. -> ih -> r(i1) -> .. -> r(ih) -> i1 (r = reversal)
    carries values (a1, .., ah, -a1, .., -ah); so q^h = r on it.  The 6-cycles need 1/b = 1/a + 1/c (harmonic).
    Centre MID: the middle point, fixed by q, value mu.  Centre C4: positions g < f < r(f) < r(g) with q(f) = f and
    g -> r(g) -> r(f) -> g, values v_f = A, v_r(f) = B - 2A, v_g = B, v_r(g) = -A.
    Returns q and, for each position, ('c', value) or ('x'|'y', l, sign)."""
    r = lambda i: n - 1 - i
    q, slot, lo = [None] * n, [None] * n, 0
    cycles = [[("c", a) for a in six] for six in sixes] + [[("x", l, 1), ("y", l, 1)] for l in range(m)]
    for vals in cycles:
        h = len(vals)
        idx = list(range(lo, lo + h))
        lo += h
        cyc = idx + [r(i) for i in idx]
        full = vals + [("c", -s[1]) if s[0] == "c" else (s[0], s[1], -s[2]) for s in vals]
        for j in range(2 * h):
            q[cyc[j]] = cyc[(j + 1) % (2 * h)]
            slot[cyc[j]] = full[j]
    rest = [i for i in range(n) if q[i] is None]
    if centre[0] == "MID":
        assert len(rest) == 1
        q[rest[0]] = rest[0]
        slot[rest[0]] = ("c", centre[1])
    else:
        assert len(rest) == 4
        g, f, rf, rg = sorted(rest)
        A, B = centre[1], centre[2]
        q[f], q[g], q[rg], q[rf] = f, rg, rf, g
        slot[f], slot[rf], slot[g], slot[rg] = ("c", A), ("c", B - 2 * A), ("c", B), ("c", -A)
    assert sorted(q) == list(range(n))
    return q, slot


def D_number(v, sigma):
    n = len(v)
    c = sum(x * x for x in v)
    s = sum(v)
    return sum(((n * c if i == sigma[i] else 0) - 2 * n * v[i] * v[sigma[i]] - 2 * c + 4 * s * v[sigma[i]]) ** 2
               for i in range(n)) - n * n * c * c


# --- sums of squares (deterministic; Miller-Rabin + Pollard rho for the factorisations) ---------------------------
def is_prime(n):
    if n < 2:
        return False
    small = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41)
    for p in small:
        if n % p == 0:
            return n == p
    d, s = n - 1, 0
    while d % 2 == 0:
        d //= 2
        s += 1
    for a in small:
        x = pow(a, d, n)
        if x in (1, n - 1):
            continue
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True


def pollard_rho(n):
    if n % 2 == 0:
        return 2
    for c in range(1, 200):
        x = y = 2
        d = 1
        f = lambda z: (z * z + c) % n
        while d == 1:
            x, y = f(x), f(f(y))
            d = gcd(abs(x - y), n)
        if d != n:
            return d
    raise ArithmeticError("factorisation failed")


def factor(n, out=None):
    out = {} if out is None else out
    if n == 1:
        return out
    if is_prime(n):
        out[n] = out.get(n, 0) + 1
        return out
    for p in (2, 3, 5, 7, 11, 13):
        if n % p == 0:
            return factor(n // p, factor(p, out))
    d = pollard_rho(n)
    return factor(n // d, factor(d, out))


def gauss_prime(p):
    """p = a^2 + b^2 for p = 2 or p = 1 mod 4 (Hermite-Serret)"""
    if p == 2:
        return (1, 1)
    c = 2
    while pow(c, (p - 1) // 2, p) != p - 1:
        c += 1
    a, b = p, pow(c, (p - 1) // 4, p)
    while b * b > p:
        a, b = b, a % b
    e = isqrt(p - b * b)
    assert b * b + e * e == p
    return (b, e)


def two_squares(N, nonzero):
    if N == 0:
        return None if nonzero else [0, 0]
    f = factor(N)
    if any(p % 4 == 3 and e % 2 for p, e in f.items()):
        return None
    real = 1
    choices = [[(1, 0)]]
    for p, e in sorted(f.items()):
        if p % 4 == 3:
            real *= p ** (e // 2)
        elif p == 2:
            z = (1, 0)
            for _ in range(e):
                z = (z[0] - z[1], z[0] + z[1])
            choices.append([z])
        else:
            a, b = gauss_prime(p)
            opts = []
            for j in range(e + 1):  # (a+bi)^j (a-bi)^(e-j)
                z = (1, 0)
                for _ in range(j):
                    z = (z[0] * a - z[1] * b, z[0] * b + z[1] * a)
                for _ in range(e - j):
                    z = (z[0] * a + z[1] * b, -z[0] * b + z[1] * a)
                opts.append(z)
            choices.append(opts)
    combos = [(1, 0)]
    for opts in choices:
        combos = [(x * u - y * w, x * w + y * u) for (x, y) in combos for (u, w) in opts][:4096]
    for x, y in combos:
        x, y = abs(x) * real, abs(y) * real
        if not nonzero or (x and y):
            return [x, y]
    return None


def rep_squares(N, m, nonzero, budget=20000):
    if m == 1:
        s = isqrt(N)
        return [s] if s * s == N and (s or not nonzero) else None
    if m == 2:
        return two_squares(N, nonzero)
    a = isqrt(N)
    while a >= (1 if nonzero else 0) and budget > 0:
        budget -= 1
        rest = rep_squares(N - a * a, m - 1, nonzero, 200)
        if rest is not None:
            return [a] + rest
        a -= 1
    return None


def sphere_point(rho, m):
    """a rational point on sum_{l<m} y_l^2 = rho (all y_l nonzero when m < 4)"""
    k4 = min(m, 4)
    z = rep_squares(rho.numerator * rho.denominator, k4, nonzero=(m < 4))
    if z is None:
        return None
    return [Fr(a, rho.denominator) for a in z] + [Fr(0)] * (m - k4)


def template_family(n, attempt):
    """the family for (k, y0, line) number `attempt` in a fixed enumeration; None if that attempt is not available"""
    centre, sixes, krule, fixed_size = CLASSES[n % 4]
    m = (n - fixed_size) // 4
    q, slot = layout(n, sixes, m, centre)
    r = [n - 1 - i for i in range(n)]
    qr = [q[r[i]] for i in range(n)]
    v0 = [s[1] if s[0] == "c" else Fr(0) for s in slot]
    assert D_number(v0, q) == D_number(v0, qr)  # the template is balanced
    K = Fr(D_number(v0, q), 4 * n)
    kappa = Fr(n - 4) if centre[0] == "MID" else (n - 2) * centre[1] ** 2 + 4 * centre[1] * centre[2] - 2 * centre[2] ** 2
    ks = [krule(n)] + [Fr(j) for j in range(1, 61) if j != krule(n)] + [Fr(2 * j + 1, 2) for j in range(60)]
    # Lines {y = R_w(y0) fixed, d = d0 + t d1}.  Quadratic sequences come first: with affine sequences in l the
    # free blocks form arithmetic progressions, and for special n some entries then coincide identically
    # (this happens at n = 84 and 96, for example).
    e0 = [Fr(1)] + [Fr(0)] * (m - 1)
    e1 = [Fr(0), Fr(1)] + [Fr(0)] * (m - 2)
    quad_w = [Fr(l * l + l + 1) for l in range(m)]
    quad_d = [Fr(l * l + 1) for l in range(m)]
    aff_w = [Fr(l + 1) for l in range(m)]
    lines = [(quad_w, quad_d, e1), (quad_w, [Fr(1), Fr(3)] + quad_d[2:], e0),
             (aff_w, [Fr(1), Fr(2)] + [Fr(l + 2) for l in range(2, m)], e1),
             (aff_w, [Fr(1), Fr(3)] + [Fr(l + 2) for l in range(2, m)], e0)]
    count = 0
    for k in ks:
        den = k * k * kappa - 2 * n
        if den == 0:
            continue
        rho = (k * k * K / 2 - m * kappa) / den
        if rho <= 0:
            continue
        y0 = sphere_point(rho, m)
        if y0 is None:
            continue
        for w, d0, d1 in lines:
            ww = sum(a * a for a in w)
            yw = sum(a * b for a, b in zip(y0, w))
            y = [y0[l] - 2 * yw / ww * w[l] for l in range(m)]
            assert sum(a * a for a in y) == rho
            alpha = [2 * n * yl * yl - kappa for yl in y]
            p = [1 / k] * m
            a0 = sum(alpha[l] * p[l] * d0[l] for l in range(m))
            a1 = sum(alpha[l] * p[l] * d1[l] for l in range(m))
            Q = [sum(alpha[l] * d0[l] ** 2 for l in range(m)), 2 * sum(alpha[l] * d0[l] * d1[l] for l in range(m)),
                 sum(alpha[l] * d1[l] ** 2 for l in range(m))]
            if len(trim(Q)) < 2:  # need <d(t), d(t)>_alpha to be a nonconstant polynomial
                continue
            if count < attempt:
                count += 1
                continue
            # x_l(t) = p_l - 2 <p,d>_alpha / <d,d>_alpha * d_l ; everything is multiplied by Q(t) = <d,d>_alpha
            X = [psub(pscale(Q, p[l]), pscale(pmul([a0, a1], [d0[l], d1[l]]), 2)) for l in range(m)]
            V = []
            for s in slot:
                if s[0] == "c":
                    V.append(pscale(Q, s[1]))
                elif s[0] == "x":
                    V.append(pscale(X[s[1]], s[2]))
                else:
                    V.append(pscale(Q, s[2] * y[s[1]]))
            info = {"m": m, "k": str(k), "rho": str(rho), "kappa": str(kappa), "K": str(K),
                    "y": [str(a) for a in y], "line": [[str(a) for a in d0], [str(a) for a in d1]]}
            return normalise(V), q, info
    return None


# ----------------------------------------------------------------------------------------------------------------
# verification
# ----------------------------------------------------------------------------------------------------------------
def diagonal_defects(V, q):
    """D_q and D_qr as polynomials in Z[t]"""
    n = len(V)
    c = []
    for x in V:
        c = padd(c, pmul(x, x))
    s = []
    for x in V:
        s = padd(s, x)

    def A(i, k):
        e = padd(pscale(c, -2), pscale(pmul(V[i], V[k]), -2 * n))
        e = padd(e, pscale(pmul(s, V[k]), 4))
        return padd(e, pscale(c, n)) if i == k else e

    gamma = pscale(pmul(c, c), n * n)
    main, anti = [], []
    for i in range(n):
        a = A(i, q[i])
        main = padd(main, pmul(a, a))
        b = A(i, q[n - 1 - i])
        anti = padd(anti, pmul(b, b))
    return psub(main, gamma), psub(anti, gamma)


def gram_identity(V, q):
    """M M^T = gamma I at 4 deg V + 1 integer points (each entry of M M^T - gamma I has degree <= 4 deg V)"""
    e = max(pdeg(x) for x in V)
    for t in range(-2 * e, 2 * e + 1):
        v = [peval(x, t) for x in V]
        M = product_matrix(v, q)
        gamma = len(v) ** 2 * sum(x * x for x in v) ** 2
        n = len(M)
        for i in range(n):
            for j in range(i, n):
                if sum(a * b for a, b in zip(M[i], M[j])) != (gamma if i == j else 0):
                    return False
    return True


def family(n, attempt=0):
    if n in FAMILIES:
        f = FAMILIES[n]
        return [list(x) for x in f["V"]], list(f["q"]), {"source": f["source"]}
    if n in (6, 7) or n < 5:
        raise ValueError("no family for n = %d (n = 6, 7 are open for this mechanism)" % n)
    out = template_family(n, attempt)
    if out is None:
        return None
    V, q, info = out
    info["source"] = "template: %s centre%s + %d free 4-cycles (k = %s)" % (
        "middle" if n % 2 else "4-point", " + harmonic 6-cycle" if n % 4 in (2, 3) else "", info["m"], info["k"])
    return V, q, info


def magic(V, q, t):
    """the integer matrix M(t) for an integer t (divided by the gcd of its entries)"""
    return reduce_matrix(product_matrix([peval(x, t) for x in V], q))


def cycle_type(q):
    seen, out = set(), []
    for i in range(len(q)):
        if i not in seen:
            j, L = i, 0
            while j not in seen:
                seen.add(j)
                j = q[j]
                L += 1
            out.append(L)
    return sorted(out)


T0_LIST = (2, 3, 5, 7, -2, -3, 11, 4, 6, 13, -5, 1, 0, -1)


def certify(n, t_user=None):
    for attempt in range(40):
        fam = family(n, attempt)
        if fam is None:
            break
        V, q, info = fam
        Dm, Da = diagonal_defects(V, q)
        if Dm or Da:
            raise AssertionError("n = %d: diagonal identity fails (bug)" % n)
        # cross-check the closed form of A against the matrix product of verify_5.py at one point
        v1 = [peval(x, 1) for x in V]
        H = prod(householder((1,) * n), householder(v1))
        assert product_matrix(v1, q) == [[H[i][q[j]] for j in range(n)] for i in range(n)]
        ts = [t_user] if t_user is not None else T0_LIST
        for t0 in ts:
            M = magic(V, q, t0)
            if any(M[0]) and is_magic(M) and is_proper(M):
                gram = gram_identity(V, q)
                g = sum(x * x for x in M[0])
                return {"n": n, "V": V, "q": q, "deg_v": max(pdeg(x) for x in V), "diag_identities": True,
                        "gram_identity": gram, "coprime": coprime(V), "t0": t0, "M": M,
                        "sqrt_gamma_digits": len(str(isqrt(g))), "cycle_type": cycle_type(q), **info}
        if n in FAMILIES:
            break
    return None


def parse(args):
    ns, out, t_user = [], None, None
    it = iter(args)
    for a in it:
        if a == "--write-solutions":
            out = next(it)
        elif a == "--t":
            t_user = int(next(it))
        elif "-" in a[1:]:
            lo, hi = a.split("-")
            ns += list(range(int(lo), int(hi) + 1))
        else:
            ns.append(int(a))
    return ns or [5] + list(range(8, 41)), out, t_user


def main():
    ns, out, t_user = parse(sys.argv[1:])
    sols = []
    for n in ns:
        if n in (6, 7) or n < 5:
            print("n = %3d: open for this mechanism (skipped)" % n)
            continue
        rec = certify(n, t_user)
        if rec is None:
            print("n = %3d: FAILED" % n)
            continue
        ok = rec["diag_identities"] and rec["gram_identity"] and rec["coprime"]
        print("n = %3d: identities in Z[t] %s, deg v = %d, q cycle type %s, proper at t = %d, sqrt(gamma) has %d digits"
              " | %s" % (n, "OK" if ok else "FAIL", rec["deg_v"], rec["cycle_type"], rec["t0"],
                         rec["sqrt_gamma_digits"], rec["source"]), flush=True)
        sols.append(rec["M"])
    if out:
        with open(out, "w") as fh:
            fh.write("solutions = [\n")
            for M in sols:
                fh.write("################ degree = %d ################\n" % len(M))
                fh.write(repr([tuple(r) for r in M]) + ",\n")
            fh.write("]\n")
        print("wrote", out)


if __name__ == "__main__":
    main()
