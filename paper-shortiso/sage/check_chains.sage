# check_chains.sage -- check (N3) of the paper: primes p = D*m^2 - 1.
# The subgroup G = (iota + pi - m)(E[2m]) for odd D, G = (iota + pi)(E[2m]) for even D, is computed
# over F_{p^2}; the isogeny with kernel G is evaluated as a chain of isogenies of prime degree, and
# we check that G is cyclic of order m, that the chain ends at the expected curve, that no
# j-invariant is repeated, and that every j-invariant on the way lies in F_p.
# Run:  sage check_chains.sage        (several minutes)

load("shortiso.sage")

def chain(D, m):
    """Returns (bits of p, number of steps, end j correct, no repeats, all j in F_p)."""
    p = D * m^2 - 1
    assert p % 4 == 3 and is_pseudoprime(p)
    F, E, M, iota, frob = base_curve(p)
    t = D % 2
    while True:
        P = (M // (2 * m)) * E.random_point()
        K = iota(P) + frob(P) - (t * m) * P
        if K.order() == m:
            break
    phi = E.isogeny(K, algorithm="factored")
    steps = phi.factors() if hasattr(phi, 'factors') else [phi]    # a single step if m is prime
    js = [E.j_invariant()] + [f.codomain().j_invariant() for f in steps]
    end_ok = (js[-1] == J[D]) if D in J else (js[-1] in cm_targets(D, F))
    return p.nbits(), len(js) - 1, end_ok, len(set(js)) == len(js), all(j^p == j for j in js)

def run(title, cases):
    print(title)
    for D, m in cases:
        bits, steps, end_ok, distinct, rational = chain(D, m)
        f = factor(m)
        print("  D = %4d, m = %-12s (%3d-bit p): %3d steps; ends at the expected curve: %s; "
              "no repeated j: %s; all j in F_p: %s" % (D, str(f).replace(" ", ""), bits, steps, end_ok, distinct, rational))

def c2f(c, f):                            # the pair (D, m) of Corollary "c2f" for p = c*2^f - 1
    if f % 2 == 0:
        return (c, 2^(f // 2)) if c % 4 == 3 else (4 * c, 2^(f // 2 - 1))
    return (8 * c, 2^((f - 3) // 2))

run("D = 3:", [(3, 2^(f // 2)) for f in (2, 4, 6, 18, 34, 38, 64, 76, 94, 206, 216, 306, 324, 458, 470)]
              + [(3, 3 * 2^(f // 2)) for f in (4, 500, 574)] + [(3, 9 * 2^329)])
run("D = 8:", [(8, 2^((f - 3) // 2)) for f in (5, 7, 13, 17, 19, 31, 61, 89, 107, 127, 521, 607)] + [(8, 3 * 2^170)])
run("D = 12 and D = 27:", [(12, 2^161), (27, 2^250)])
run("D = 7 and D = 28:", [(7, 3 * 2^8), (7, 3 * 2^149), (7, 9 * 2^207), (28, 3 * 2^148)])
run("D = 11, 19, 43, 67, 163:",
    [(11, 2^13), (11, 2^123), (11, 2^181), (11, 3 * 2^106), (19, 3 * 2^5), (19, 3 * 2^99), (19, 9 * 2^150),
     (43, 3 * 2^8), (43, 3 * 2^44), (43, 9 * 2^160), (67, 3 * 2^16), (67, 3 * 2^100), (67, 9 * 2^105),
     (163, 3 * 2^7), (163, 3 * 2^108), (163, 9 * 2^133)])
run("Primes c*2^f - 1 used in isogeny-based cryptography, with the pair (D, m) of the corollary:",
    [c2f(c, f) for c, f in [(3, 324), (27, 500), (17, 664), (117, 374), (77, 566), (41, 758),
                             (633, 308), (593, 474), (317, 628)]])
