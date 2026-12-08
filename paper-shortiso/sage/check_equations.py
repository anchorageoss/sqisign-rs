#!/usr/bin/env python3
"""
check_equations.py -- arithmetic checks for "Shortest isogenies between supersingular
elliptic curves with complex multiplication".  Pure Python (standard library only); no curves are involved.

An admissible quadruple (delta; X, c, e) for D satisfies
    D*delta^2 = X^2 + p*(c^2 + e^2),   X = c (mod 2),   e = t*delta (mod 2),   t = D mod 2.
The script checks, over ranges of primes p = 3 (mod 4):
  1. Theorem (single equation): for D = 3, 8, 11, 12, 27 no admissible quadruple has delta below
     the least d with D*d^2 - p a perfect square;
  2. Proposition (D = 7): least delta = least d with 7d^2 - p or 7d^2 - 2p a square;
  3. Proposition (D = 28): least delta = least d with 28d^2 - p or 7d^2 - p a square;
  4. every claim made about the descent formulas in the proofs (D = 27, 11, 28);
  5. the table of primes c*2^f - 1 (pair (D, m) and class number).
Run:  python3 check_equations.py          (a few minutes)
      python3 check_equations.py --fast   (smaller ranges, a few seconds)
"""
from math import gcd, isqrt
import sys

FAST = "--fast" in sys.argv          # smaller ranges, for a quick run


# ------------------------------------------------------------------ basic tools
def primes_upto(n):
    sieve = bytearray([1]) * (n + 1)
    sieve[0:2] = b"\x00\x00"
    for i in range(2, isqrt(n) + 1):
        if sieve[i]:
            sieve[i * i::i] = bytearray(len(range(i * i, n + 1, i)))
    return [i for i in range(n + 1) if sieve[i]]


def sqrt_exact(r):
    """The square root of r if r is a perfect square, else None."""
    if r < 0 or (r & 15) not in (0, 1, 4, 9):
        return None
    x = isqrt(r)
    return x if x * x == r else None


def legendre(a, p):
    r = pow(a % p, (p - 1) // 2, p)
    return -1 if r == p - 1 else r


def inert(p, D0):
    """p = 3 (mod 4), p > 3, and p inert in Q(sqrt(-D0))."""
    return p > 3 and p % 4 == 3 and legendre(-D0, p) == -1


def least_square(p, D, s=1):
    """Least d >= 1 with D*d^2 - s*p a perfect square; returns (d, X)."""
    d = max(1, isqrt(s * p // D))
    while True:
        X = sqrt_exact(D * d * d - s * p)
        if X is not None:
            return d, X
        d += 1


def quadruples(p, D, delta):
    """All (X, c, e), X >= 0, such that (delta; X, c, e) is admissible for D."""
    t, T = D % 2, D * delta * delta
    B = isqrt(T // p)
    out = []
    for c in range(-B, B + 1):
        for e in range(-B, B + 1):
            X = sqrt_exact(T - p * (c * c + e * e))
            if X is not None and (X - c) % 2 == 0 and (e - t * delta) % 2 == 0:
                out.append((X, c, e))
    return out


def least_delta(p, D):
    delta = 1
    while True:
        Q = quadruples(p, D, delta)
        if Q:
            return delta, Q
        delta += 1


def sum_of_two_squares_classes(smax):
    """For each s <= smax that is a sum of two squares: the set of (c mod 2, e mod 2) over all
       representations s = c^2 + e^2."""
    cls = {}
    for c in range(isqrt(smax) + 1):
        for e in range(isqrt(smax) + 1):
            s = c * c + e * e
            if 1 <= s <= smax:
                cls.setdefault(s, set()).add((c % 2, e % 2))
    return cls


def smaller_admissible(p, D, d, classes):
    """Is there an admissible quadruple for D with delta < d?  Every s = c^2 + e^2 with
       s*p <= D*d^2 is tried, with both parity conditions."""
    t = D % 2
    for s, par in classes.items():
        if s * p > D * d * d:
            continue
        for delta in range(max(1, isqrt(s * p // D)), d):
            X = sqrt_exact(D * delta * delta - s * p)
            if X is not None and (X % 2, (t * delta) % 2) in par:
                return True
    return False


LIMIT = 300000 if FAST else 3000000
PRIMES = primes_upto(LIMIT)


# ------------------------------------------------------------------ 1. single equation
print("1. Theorem (single equation): no admissible quadruple below d_D")
for D, D0, lim in [(3, 3, 2000), (8, 8, 2000), (12, 3, 60000), (11, 11, LIMIT), (27, 3, LIMIT)]:
    classes = sum_of_two_squares_classes(14)      # B_D <= 27/2 in all five cases
    n = bad = 0
    for p in PRIMES:
        if p >= lim:
            break
        if inert(p, D0):
            d = least_square(p, D)[0]
            n += 1
            bad += smaller_admissible(p, D, d, classes)
            if lim <= 2000 and least_delta(p, D)[0] != d:     # full search, small range
                bad += 1
    print("   D = %2d: %6d primes below %d, exceptions: %d" % (D, n, lim, bad))

# ------------------------------------------------------------------ 2. D = 7
print("2. Proposition (D = 7): 7d^2 - p or 7d^2 - 2p a square")
n = bad = first = only_second = 0
for p in PRIMES:
    if p >= 300000:
        break
    if inert(p, 7):
        d1, d2 = least_square(p, 7)[0], least_square(p, 7, 2)[0]
        n += 1
        if d2 < d1:
            only_second += 1
            first = first or p
        if p < 20000 and least_delta(p, 7)[0] != min(d1, d2):
            bad += 1
print("   disagreements with the proposition on the quadratic form below 20000: %d" % bad)
print("   %d primes below 300000: first equation gives the minimum for %d, only the second for %d "
      "(first such prime: %d)" % (n, n - only_second, only_second, first))

# ------------------------------------------------------------------ 3. D = 28
print("3. Proposition (D = 28): 28d^2 - p or 7d^2 - p a square")
classes = {s: par for s, par in sum_of_two_squares_classes(18).items()}
n = bad = bad_s = from28 = equal7 = 0
svalues = set()
for p in PRIMES:
    if p >= 300000:
        break
    if inert(p, 7):
        a, b = least_square(p, 28)[0], least_square(p, 7)[0]
        d = min(a, b)
        n += 1
        from28 += (a <= b)
        equal7 += (d == min(b, least_square(p, 7, 2)[0]))
        bad += smaller_admissible(p, 28, d, classes)
        if p < 20000:
            delta, Q = least_delta(p, 28)
            bad += (delta != d)
            svalues.update(c * c + e * e for (_, c, e) in Q)
print("   %d primes below 300000, exceptions: %d; values of c^2+e^2 at the minimum (p < 20000): %s"
      % (n, bad, sorted(svalues)))
print("   minimum from 28d^2 - p: %d; from 7d^2 - p only: %d; least degrees to j = 16581375 and "
      "j = -3375 equal: %d" % (from28, n - from28, equal7))

# ------------------------------------------------------------------ 4. descent formulas
print("4. Descent formulas, applied to every solution with delta <= 400 and p < 4000")
def divides(a, b):
    return b % a == 0

res = {"27/13": [0, 0], "11/5": [0, 0], "28/9": [0, 0], "28/8": [0, 0]}
for p in PRIMES:
    if p >= 4000:
        break
    if p <= 3 or p % 4 != 3:
        continue
    for d in range(1, 401):
        # D = 27, s = 13
        X = sqrt_exact(27 * d * d - 13 * p)
        if p % 3 == 2 and X and d % 13:
            for XX in (X, -X):
                r = res["27/13"]
                eps = 1 if divides(13, XX - d) else (-1 if divides(13, XX + d) else 0)
                r[0] += 1
                good = eps != 0 and divides(13, 4 * XX + 9 * eps * d) and divides(13, 12 * d + eps * XX)
                if good:
                    x1, y1 = (4 * XX + 9 * eps * d) // 13, (12 * d + eps * XX) // 13
                    good = x1 * x1 - 3 * y1 * y1 == -p and y1 % 3 != 0 and x1 % 3 != 0
                if good:
                    sg = 1 if divides(3, 2 * y1 + x1) else -1
                    good = divides(3, 2 * y1 + sg * x1)
                if good:
                    d2 = (2 * y1 + sg * x1) // 3
                    good = 27 * d2 * d2 - p == (3 * y1 + 2 * sg * x1) ** 2
                    if good and 2 * d * d < p:
                        good = X < d and 0 < y1 < d and abs(x1) < d and 0 < d2 < d
                r[1] += not good
        # D = 11, s = 5
        X = sqrt_exact(11 * d * d - 5 * p)
        if legendre(p, 11) == -1 and X is not None and d % 5:
            for XX in (X, -X):
                r = res["11/5"]
                eps = 1 if divides(5, XX - d) else -1
                r[0] += 1
                good = divides(5, 4 * d + eps * XX) and divides(5, 4 * XX + 11 * eps * d)
                if good:
                    d1, X1 = (4 * d + eps * XX) // 5, (4 * XX + 11 * eps * d) // 5
                    good = X1 * X1 - 11 * d1 * d1 == -p
                    if good and 2 * d * d < p:
                        good = X < d and 0 < d1 < d
                r[1] += not good
        if legendre(p, 7) == -1:
            # D = 28, s = 9
            X = sqrt_exact(28 * d * d - 9 * p)
            if X is not None and d % 3:
                for XX in (X, -X):
                    r = res["28/9"]
                    eps = 1 if divides(9, XX - d) else (-1 if divides(9, XX + d) else 0)
                    r[0] += 1
                    nums = (11 * d - 2 * eps * XX, 11 * XX - 56 * eps * d, 8 * d + eps * XX, 4 * XX + 14 * eps * d)
                    good = eps != 0 and all(divides(9, v) for v in nums)
                    if good:
                        d1, X1, y, x = (v // 9 for v in nums)
                        good = (28 * d1 * d1 - X1 * X1 == p and 7 * y * y - x * x == p and d1 > 0 and y > 0
                                and X1 % 2 == 1 and ((eps * XX > d and d1 < d) or (eps * XX < d and y < d)))
                    r[1] += not good
            # D = 28, s = 8
            X = sqrt_exact(7 * d * d - 2 * p)
            if X is not None:
                r = res["28/8"]
                r[0] += 1
                good = d % 2 == 1 and X % 2 == 1
                if good:
                    yp, ym, xp, xm = (3 * d + X) // 2, (3 * d - X) // 2, (7 * d + 3 * X) // 2, (7 * d - 3 * X) // 2
                    good = (7 * yp * yp - xp * xp == p and 7 * ym * ym - xm * xm == p and yp > 0 and ym > 0
                            and yp % 2 != ym % 2)
                    if good and ym % 2 == 0:
                        good = xm % 2 == 1 and ym // 2 < d
                    elif good:
                        good = xp % 2 == 1 and not (yp // 2 >= d and ym >= d)
                r[1] += not good
for key, (cases, failures) in res.items():
    D, s = key.split("/")
    print("   D = %s, c^2+e^2 = %s: %d cases, %d failures" % (D, s, cases, failures))

# ------------------------------------------------------------------ 5. table of primes c*2^f - 1
def class_number(D):
    """Number of reduced primitive forms of discriminant -D."""
    h, b = 0, D % 2
    while 3 * b * b <= D:
        q = (b * b + D) // 4
        for a in range(max(b, 1), isqrt(q) + 1):
            if q % a == 0:
                c = q // a
                if gcd(gcd(a, b), c) == 1:
                    h += 1 if (b == 0 or a == b or a == c) else 2
        b += 2
    return h

print("5. Primes c*2^f - 1: the pair (D, m) of the corollary, and the class number of discriminant -D")
for c, f in [(3, 324), (27, 500), (17, 664), (117, 374), (77, 566), (41, 758), (633, 308), (593, 474), (317, 628)]:
    if f % 2 == 0:
        D, k = (c, f // 2) if c % 4 == 3 else (4 * c, f // 2 - 1)
    else:
        D, k = 8 * c, (f - 3) // 2
    assert D * 4 ** k == c * 2 ** f and D % 4 in (0, 3)
    print("   p = %3d*2^%d - 1: D = %4d, m = 2^%d, h(-D) = %d" % (c, f, D, k, class_number(D)))
