
/// Not part of the suite: appended to tests/hd_explicit.rs on the branch of
/// pull request 38 for one run (session 2026-12-08-light, review/primality).
///
/// n = p (6 (p - 1) + 1) is composite and `sum_of_two_squares` accepts it
/// (a strong pseudoprime to its own first base, 2). An isogeny of the prime
/// degree q = 2^174 - n is built with the ideal-to-isogeny layer and given
/// to the explicit entry with the squares the routine returns.
#[test]
fn zz_composite_sum_the_two_squares_routine_accepts() {
    use sqisign_verify::hd::kani::sum_of_two_squares;
    use sqisign_verify::hd::{is_good_degree, is_probable_prime};
    let dec = |s: &str| Ibz::<N1>::from_str_radix(s, 10).unwrap();
    let n = dec("1434848689813274298464818246754502377581240250098181");
    let a1 = dec("32726600406950986176899759");
    let a2 = dec("19074022009451227547407990");
    let e = 174;
    let q = pow2::<N1>(e).sub(&n);
    let (n6, q6) = (U6(limbs(&n)), U6(limbs(&q)));
    assert!(!is_probable_prime(&n6), "n is composite");
    assert!(is_probable_prime(&q6), "q is prime");
    assert!(!is_good_degree(e, &q6), "the verifier with the test refuses q");
    let (s1, s2) = sum_of_two_squares(&n6).expect("the routine accepts n");
    assert_eq!((s1, s2), (U6(limbs(&a1)), U6(limbs(&a2))));
    let mut rng = ShakeRng::new(b"composite sum accepted by the routine", b"kat");
    let x = explicit_isogeny::<P324_3, N1>(&level1(), e, &a1, &a2, &q, &mut rng);
    let mut accepted = 0;
    for opts in all_options() {
        assert_eq!(explicit(&x, opts), Ok(()), "{opts:?}");
        assert_eq!(chain_only(&x, opts), Ok(()), "chain only, {opts:?}");
        accepted += 2;
    }
    assert_eq!(bound(&x, TWO_ONE), Ok(()), "bound");
    println!(
        "composite n = a1^2 + a2^2 accepted by sum_of_two_squares; an isogeny of degree 2^174 - n \
         verifies through the explicit entry: {accepted} runs over {} option sets accepted, and \
         the run with the third component compared accepted",
        all_options().len()
    );
}
