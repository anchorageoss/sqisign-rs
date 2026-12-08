# check_least_degree.sage -- check (N1) of the paper: least degrees by modular polynomials.
# For each prime p, the sets R(d) of j-invariants at isogeny degree d from j = 1728 are computed
# from classical modular polynomials alone and compared with the statements of the paper.
# Run:  sage check_least_degree.sage        (a few minutes)

load("shortiso.sage")

def relevant(p, D):                       # p = 3 mod 4, p > 3, p does not split in Q(sqrt(-D))
    return p > 3 and p % 4 == 3 and kronecker(-D, p) != 1

# ---- Proposition "quadratic form": least delta in an admissible quadruple = least degree to j_D
print("Proposition (quadratic form), maximal orders of class number one, p < 2000:")
Ds = [3, 7, 8, 11, 19, 43, 67, 163]
count = {D: [0, 0] for D in Ds}
for p in prime_range(5, 2000):
    todo = {D: least_delta(p, D)[0] for D in Ds if relevant(p, D)}
    if todo:
        R = Reach(p)
        for D, delta in todo.items():
            count[D][0] += 1
            count[D][1] += (R.least_degree({R.F(J[D])}, delta + 1) == delta)
for D in Ds:
    print("  D = %3d: %d of %d primes agree" % (D, count[D][1], count[D][0]))

print("Proposition (quadratic form), targets = roots of class polynomials, p < 1500:")
Ds = [12, 15, 16, 20, 23, 24, 27, 28, 31, 35, 39, 40, 47, 68, 71, 84, 95, 104, 119, 344]
for D in Ds:
    n = ok = 0
    for p in prime_range(7, 1500):
        if relevant(p, D) and D % p != 0:
            delta = least_delta(p, D)[0]
            R = Reach(p)
            n += 1
            ok += (R.least_degree(cm_targets(D, R.F), delta + 1) == delta)
    print("  D = %3d (class number %2d): %d of %d primes agree" % (D, len(BinaryQF_reduced_representatives(-D, primitive_only=True)), ok, n))

# ---- Theorem "single equation" (D = 3, 8, 12, 27), Propositions for D = 7 and D = 28
def one_equation(D, primes, label):
    n = ok = 0
    for p in primes:
        d = least_square(p, D)[0]
        R = Reach(p)
        n += 1
        ok += (R.least_degree({R.F(J[D])}, d + 1) == d)
    print("  D = %2d, %s: %d of %d primes agree" % (D, label, ok, n))

print("Theorem (single equation): d_D = least degree at which j_D appears:")
one_equation(3, [p for p in prime_range(5, 2500) if p % 12 == 11], "p = 11 mod 12, p < 2500")
one_equation(8, [p for p in prime_range(8, 2500) if p % 8 == 7], "p = 7 mod 8, 7 < p < 2500")
for D in (12, 27):
    one_equation(D, [p for p in prime_range(5, 1500) if p % 12 == 11], "p = 11 mod 12, p < 1500")

def two_equations(D, eqs, primes, label):
    """eqs: list of (D', s); the claimed least degree is the least d with D'*d^2 - s*p a square for some pair."""
    n = ok = 0
    for p in primes:
        d = min(least_square(p, Dp, s)[0] for Dp, s in eqs)
        R = Reach(p)
        n += 1
        ok += (R.least_degree({R.F(J[D])}, d + 1) == d)
    print("  D = %2d, %s: %d of %d primes agree" % (D, label, ok, n))

inert7 = [p for p in prime_range(5, 2000) if p % 4 == 3 and kronecker(p, 7) == -1]
print("Propositions for D = 7 and D = 28:")
two_equations(7, [(7, 1), (7, 2)], inert7, "p < 2000")
two_equations(28, [(28, 1), (7, 1)], inert7, "p < 2000")
