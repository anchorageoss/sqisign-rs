# shortiso.sage -- common definitions for the verification scripts of
#   "Shortest isogenies between supersingular elliptic curves with complex multiplication".
# Load with  load("shortiso.sage").  Tested with SageMath 10.10.
#
# Notation follows the paper: p = 3 (mod 4) is a prime, E: y^2 = x^3 + x has j = 1728,
# iota(x, y) = (-x, i*y), pi is the p-power Frobenius, O_D is the order of discriminant -D,
# with generator tau satisfying tau^2 - t*tau + n = 0, t = D mod 2, n = (D + t)/4.

from sage.schemes.elliptic_curves.mod_poly import classical_modular_polynomial

# rational j-invariants of the orders of class number one
J = {3: 0, 4: 1728, 7: -3375, 8: 8000, 11: -32768, 12: 54000, 16: 287496, 19: -884736,
     27: -12288000, 28: 16581375, 43: -884736000, 67: -147197952000, 163: -262537412640768000}


# ---------------------------------------------------------------- admissible quadruples

def quadruples(p, D, delta):
    """All (X, c, e) with X >= 0 such that (delta; X, c, e) is an admissible quadruple for D:
       D*delta^2 = X^2 + p*(c^2 + e^2),  X = c (mod 2),  e = t*delta (mod 2)."""
    t, T = D % 2, D * delta^2
    B = isqrt(T // p)
    out = []
    for c in range(-B, B + 1):
        for e in range(-B, B + 1):
            r = T - p * (c^2 + e^2)
            if r >= 0 and is_square(r):
                X = isqrt(r)
                if (X - c) % 2 == 0 and (e - t * delta) % 2 == 0:
                    out.append((X, c, e))
    return out


def least_delta(p, D):
    """Least delta occurring in an admissible quadruple for D, with its quadruples (the proposition on the quadratic form)."""
    delta = 1
    while True:
        Q = quadruples(p, D, delta)
        if Q:
            return delta, Q
        delta += 1


def least_square(p, D, s=1):
    """Least d >= 1 such that D*d^2 - s*p is a perfect square; returns (d, X)."""
    d = max(1, isqrt(s * p // D))
    while True:
        r = D * d^2 - s * p
        if r >= 0 and is_square(r):
            return d, isqrt(r)
        d += 1


# ---------------------------------------------------------------- the curve and its endomorphisms

def base_curve(p, k=1):
    """E: y^2 = x^3 + x over F_{p^(2k)}, with iota and the p-power Frobenius acting on points,
       and M such that E(F_{p^(2k)}) = (Z/M)^2."""
    F = GF(p^2, 'a', modulus=[1, 0, 1]) if k == 1 else GF(p^(2 * k), 'a')
    i = F(-1).sqrt()
    E = EllipticCurve(F, [1, 0])
    M = abs((-p)^k - 1)
    E.set_order(M^2)
    iota = lambda P: P if P.is_zero() else E(-P[0], i * P[1])
    frob = lambda P: P if P.is_zero() else E(P[0]^p, P[1]^p)
    return F, E, M, iota, frob


def kernel_point(p, D, delta, X, c, e, max_k=None):
    """A generator K of G = theta(E[delta]), theta = (t*delta + X*iota + c*pi + e*iota*pi)/2,
       computed as (2*theta)(P) for a random P in E[2*delta].  Returns (E, K), or None if the
       2*delta-torsion needs an extension F_{p^(2k)} with k > max_k."""
    t, n = D % 2, 2 * delta
    k = Mod(-p, n).multiplicative_order()
    if max_k is not None and k > max_k:
        return None
    F, E, M, iota, frob = base_curve(p, k)
    while True:
        P = (M // n) * E.random_point()
        K = (t * delta) * P + X * iota(P) + c * frob(P) + e * iota(frob(P))
        if K.order() == delta:
            return E, K


def quotient_j(E, K):
    """j-invariant of E/<K>."""
    return E.isogeny(K, algorithm="factored").codomain().j_invariant()


# ---------------------------------------------------------------- target curves

def cm_targets(D, F):
    """j-invariants in F of the curves that admit O_D: roots of the class polynomials of the
       orders containing O_D."""
    S = set()
    for g in divisors(D):
        if is_square(g) and (D // g) % 4 in (0, 3):
            S.update(hilbert_class_polynomial(-D // g).change_ring(F).roots(multiplicities=False))
    return S


# ---------------------------------------------------------------- least degrees by modular polynomials

class Reach:
    """R(d) = set of j-invariants of the curves admitting an isogeny of degree d from j = 1728,
       computed from the classical modular polynomials of prime level only:
       R(1) = {1728},  R(d) = union over the primes l | d of the l-neighbors of R(d/l)."""

    def __init__(self, p):
        self.F = GF(p^2, 'a')
        self.R = {1: {self.F(1728)}}
        self.nb = {}

    def neighbors(self, l, j):
        if (l, j) not in self.nb:
            self.nb[l, j] = classical_modular_polynomial(l, j).roots(multiplicities=False)
        return self.nb[l, j]

    def level(self, d):
        if d not in self.R:
            S = set()
            for l in prime_divisors(d):
                for j in self.level(d // l):
                    S.update(self.neighbors(l, j))
            self.R[d] = S
        return self.R[d]

    def least_degree(self, targets, bound):
        """Least d <= bound such that R(d) meets the set 'targets' (None if there is none)."""
        for d in range(1, bound + 1):
            if not targets.isdisjoint(self.level(d)):
                return d
        return None
