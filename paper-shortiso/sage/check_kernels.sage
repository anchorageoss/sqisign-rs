# check_kernels.sage -- check (N2) of the paper: the explicit kernels, on the curve.
# For an admissible quadruple (delta; X, c, e), the subgroup G = theta(E[delta]) is computed from
# random torsion points over an extension of F_p, and the j-invariant of E/G is compared with
# the expected one.
# Run:  sage check_kernels.sage        (several minutes)

load("shortiso.sage")

# ---- Proposition "quadratic form": every minimal admissible quadruple, sixteen discriminants
print("Proposition (quadratic form): j(E/G) among the curves admitting O_D, p < 1500, extension degree <= 8:")
for D in [3, 7, 8, 11, 19, 43, 67, 163, 12, 27, 28, 15, 20, 23, 68, 344]:
    primes = kernels = bad = 0
    for p in prime_range(11, 1500):
        if p % 4 != 3 or kronecker(-D, p) != -1:
            continue
        delta, Q = least_delta(p, D)
        if delta == 1 or Mod(-p, 2 * delta).multiplicative_order() > 4:
            continue
        primes += 1
        for (X, c, e) in Q:
            E, K = kernel_point(p, D, delta, X, c, e)
            kernels += 1
            bad += (quotient_j(E, K) not in cm_targets(D, E.base_field()))
    print("  D = %3d: %3d primes, %3d kernels, %d failures" % (D, primes, kernels, bad))

# ---- Theorem "single equation", part (c): the kernel written in the statement
print("Theorem (single equation): j(E/G) = j_D, p < 3000, extension degree <= 12:")
for D, cond in [(3, lambda p: p % 12 == 11), (8, lambda p: p % 8 == 7)]:
    n = bad = 0
    for p in prime_range(11, 3000):
        if not cond(p):
            continue
        d, X = least_square(p, D)
        if d == 1:
            continue
        c, e = (1, 0) if X % 2 else (0, 1)
        EK = kernel_point(p, D, d, X, c, e, max_k=6)
        if EK is None:
            continue
        n += 1
        bad += (quotient_j(*EK) != J[D])
    print("  D = %d: %d primes, %d failures" % (D, n, bad))

# ---- Proposition for D = 28: which endomorphism leads to which curve
print("Proposition (D = 28), minimum given by 7*delta^2 - p = X^2, p < 3000, extension degree <= 10:")
n = ok28 = ok7 = 0
for p in prime_range(5, 3000):
    if p % 4 != 3 or kronecker(p, 7) != -1:
        continue
    d28, d7 = least_square(p, 28)[0], least_square(p, 7)[0]
    if d7 >= d28 or d7 == 1:
        continue                                   # the minimum comes from 28*delta^2 - p
    d, X = least_square(p, 7)
    A = kernel_point(p, 28, d, 2 * X, 2, 0, max_k=5)   # theta = X*iota + pi
    if A is None:
        continue
    B = kernel_point(p, 28, d, 2 * X, 0, 2, max_k=5)   # theta = X*iota + iota*pi
    n += 1
    ok28 += (quotient_j(*A) == J[28])
    ok7 += (quotient_j(*B) == J[7])
print("  %d primes: X*iota + pi gives j = 16581375 in %d, X*iota + iota*pi gives j = -3375 in %d" % (n, ok28, ok7))
