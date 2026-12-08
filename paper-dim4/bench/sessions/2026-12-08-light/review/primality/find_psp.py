#!/usr/bin/env python3
"""A composite n of level-I size that sum_of_two_squares accepts.

sum_of_two_squares(n) (crates/verify/src/hd/kani.rs) accepts n = 1 mod 4 when,
for b the least integer >= 2 with Jacobi symbol (b / n) = -1 (b < 1000),
t = b^((n-1)/4) mod n has t^2 = -1 mod n; the Euclidean descent then always
ends on a1^2 + a2^2 = n.  For n = p q with p, q prime, b^((n-1)/2) = -1
mod n holds exactly when the order of b has the same 2-adic valuation
modulo p and modulo q, equal to v2(n - 1), and divides n - 1.

Take q = c (p - 1) + 1 with c even and p = 5 mod 8.  Then n - 1 =
(p - 1)(q + c), v2(n - 1) = 2 = v2(p - 1), and gcd(q - 1, n - 1) = p - 1.
The condition is: b a non-residue modulo p, and b^((p-1)/2) = -1 modulo q
(b a c-th power modulo q whose order keeps the factor 4).  For c = 2 one
pair of primes in four qualifies, but then n = 1 mod 3 and 2^e - n is
divisible by 3 for even e.  With c = 6 and p = 2 mod 3, n = 2 mod 3 and
2^e - n can be prime, which the explicit entry's test needs to build an
isogeny of that degree; about one pair in twelve qualifies.
"""
import random, sys, time

SMALL = [2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61, 67, 71,
         73, 79, 83, 89, 97, 101, 103, 107, 109, 113, 127, 131, 137, 139, 149, 151,
         157, 163, 167, 173]

def is_prime(n):
    if n < 2:
        return False
    for s in SMALL:
        if n % s == 0:
            return n == s
    d, r = n - 1, 0
    while d % 2 == 0:
        d //= 2
        r += 1
    for a in SMALL:
        x = pow(a, d, n)
        if x in (1, n - 1):
            continue
        for _ in range(r - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True

def jacobi(a, n):
    a %= n
    r = 1
    while a:
        while a % 2 == 0:
            a //= 2
            if n % 8 in (3, 5):
                r = -r
        a, n = n, a
        if a % 4 == 3 and n % 4 == 3:
            r = -r
        a %= n
    return r if n == 1 else 0

def isqrt(n):
    import math
    return math.isqrt(n)

def sum_of_two_squares(n):
    """The routine of kani.rs, line for line."""
    if n % 4 != 1:
        return None
    b = next((b for b in range(2, 1000) if jacobi(b, n) == -1), None)
    if b is None:
        return None
    t = pow(b, (n - 1) // 4, n)
    if t * t % n != n - 1:
        return None
    x0 = t if t <= n // 2 else n - t
    limit = isqrt(n)
    a, bb = n, x0
    while bb > limit:
        a, bb = bb, a % bb
    c = n - bb * bb
    s = isqrt(c)
    if s * s != c:
        return None
    return (bb, s, b) if bb % 2 else (s, bb, b)

def main():
    e = int(sys.argv[1]) if len(sys.argv) > 1 else 174
    seed = int(sys.argv[2]) if len(sys.argv) > 2 else 20261208
    rng = random.Random(seed)
    c = int(sys.argv[3]) if len(sys.argv) > 3 else 6
    bits = (e - 2) // 2 - 2          # n = c p^2 - ... below 2^(e-2), so a1, a2 < 2^(e/2 - 1)
    t0 = time.time()
    tried = pairs = accepted = 0
    while True:
        p = rng.getrandbits(bits) | (1 << (bits - 1))
        p = p - (p % 24) + 5      # 5 mod 8 and 2 mod 3
        tried += 1
        if not is_prime(p) or not is_prime(c * (p - 1) + 1):
            continue
        pairs += 1
        n = p * (c * (p - 1) + 1)
        r = sum_of_two_squares(n)
        if r is None:
            continue
        accepted += 1
        q = (1 << e) - n
        if not is_prime(q):
            continue
        a1, a2, b = r
        assert a1 * a1 + a2 * a2 == n and a1 % 2 == 1 and not is_prime(n)
        print(f"e = {e}, seed {seed}: {tried} candidates p, {pairs} prime pairs (p, {c}(p - 1) + 1), "
              f"{accepted} accepted by the routine, the first with 2^e - n prime after "
              f"{time.time() - t0:.1f} s")
        print(f"p  = {p}")
        print(f"n  = p ({c} (p - 1) + 1) = {n}")
        print(f"n  = 0x{n:x}  ({n.bit_length()} bits)")
        print(f"base b = {b}; b^((n-1)/2) = -1 mod n: {pow(b, (n - 1) // 2, n) == n - 1}")
        print(f"a1 = {a1}")
        print(f"a2 = {a2}  (v2 = {(a2 & -a2).bit_length() - 1})")
        print(f"q  = 2^{e} - n = {q}  (prime: {is_prime(q)})")
        print(f"q  = 0x{q:x}")
        return

main()
