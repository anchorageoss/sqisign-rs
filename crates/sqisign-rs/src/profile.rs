//! Stage timing of the signers for the paper's bench (SECENG-2852).
//!
//! The signing code brackets its stages with [`now`] and [`add`]. Without
//! the cargo feature `instrument` both are empty and compile away, so the
//! shipped signer carries no timing code. With it, the caller registers a
//! cycle counter with [`set_clock`], and [`take`] returns what the calling
//! thread accumulated since the last `take`: per slot, how many times the
//! stage ran and the counter units spent in it. The slots time public
//! stage boundaries only; nothing secret is recorded.

/// The good-degree loop of the compact signer: the Gram matrix of the
/// response lattice (`product_gram_matrix`).
pub const LOOP_GRAM: usize = 0;
/// The loop: the dual lattice reduction and the parallelogram
/// (`bound_parallelogram`).
pub const LOOP_REDUCTION: usize = 1;
/// The loop: the four coordinates of one attempt (`Ibz::rand_interval`).
pub const LOOP_DRAW: usize = 2;
/// The loop: the coefficient vector and its norm from the Gram matrix, with
/// the ball test, for one attempt.
pub const LOOP_NORM: usize = 3;
/// The loop: the quaternion of a sample (`BallSampler::element`).
pub const LOOP_ELEMENT: usize = 4;
/// The loop: the parity, mod-4 and range tests on `q`.
pub const LOOP_PARITY: usize = 5;
/// The loop: the signer's trial division of `2^e - q`.
pub const LOOP_TRIAL: usize = 6;
/// The loop: the verifier's goodness test (`is_good_degree`).
pub const LOOP_GOODNESS: usize = 7;
/// The loop: the norm equation of a good degree and the gluing bound.
pub const LOOP_NORM_EQUATION: usize = 8;
/// Compact signer: the commitment ideal.
pub const HD_COMMIT_IDEAL: usize = 9;
/// Compact signer: the commitment isogeny (`arbitrary_isogeny_evaluation`).
pub const HD_COMMIT_ISOGENY: usize = 10;
/// Compact signer: the hinted basis of the commitment curve and the change
/// of basis by Tate pairings.
pub const HD_COMMIT_BASIS: usize = 11;
/// Compact signer: the challenge and its ideal.
pub const HD_CHALLENGE: usize = 12;
/// Compact signer: the intersection with the secret ideal, its small
/// equivalent and the response lattice.
pub const HD_RESPONSE_LATTICE: usize = 13;
/// Compact signer: the good-degree loop as a whole.
pub const HD_LOOP: usize = 14;
/// Compact signer: the action matrix of the response, the scalars and the
/// encoding.
pub const HD_RESPONSE: usize = 15;
/// Dimension-2 signer: the commitment.
pub const D2_COMMIT: usize = 16;
/// Dimension-2 signer: the challenge and its ideal.
pub const D2_CHALLENGE: usize = 17;
/// Dimension-2 signer: the response quaternion (`response_element`).
pub const D2_RESPONSE_QUAT: usize = 18;
/// Dimension-2 signer: the auxiliary ideal, the isogeny of its
/// intersection with the response ideal, and the response applied to the
/// image basis.
pub const D2_AUX: usize = 19;
/// Dimension-2 signer: the dimension-2 chain with its kernel.
pub const D2_CHAIN: usize = 20;
/// Dimension-2 signer: the rest of the response (bases, hints, matrices).
pub const D2_REST: usize = 21;
/// The number of slots.
pub const SLOTS: usize = 22;

/// The names of the slots, in order.
pub const SLOT_NAMES: [&str; SLOTS] = [
    "loop: Gram matrix of the response lattice (product_gram_matrix)",
    "loop: dual lattice reduction and parallelogram (bound_parallelogram)",
    "loop: drawing the four coordinates of one attempt (Ibz::rand_interval)",
    "loop: coefficient vector and norm from the Gram matrix, ball test, one attempt",
    "loop: building the quaternion of the sample (BallSampler::element)",
    "loop: parity, mod-4 and range tests on q",
    "loop: trial division of 2^e - q by the signer's table",
    "loop: goodness test of the verifier (is_good_degree)",
    "loop: norm equation of a good degree and the gluing bound",
    "compact: commitment ideal (random_given_prime_norm, small_equivalent_coprime)",
    "compact: commitment isogeny (arbitrary_isogeny_evaluation)",
    "compact: hinted basis of the commitment curve, change of basis (Tate)",
    "compact: challenge hash and challenge ideal",
    "compact: intersection with the secret ideal, small equivalent, response lattice",
    "compact: the good-degree loop as a whole",
    "compact: action matrix of the response, scalars, encoding",
    "dimension 2: commitment",
    "dimension 2: challenge and its ideal",
    "dimension 2: response quaternion (response_element)",
    "dimension 2: auxiliary ideal, ideal_to_isogeny_qlapoty of the intersection, response on the image basis",
    "dimension 2: basis doublings, kernel scalars and theta_chain_compute_and_eval",
    "dimension 2: canonical bases with hints, change of basis matrices",
];

/// One slot of a record: how many times the stage ran and the counter
/// units spent in it.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct Slot {
    /// Runs of the stage.
    pub count: u64,
    /// Counter units (cycles with a cycle counter).
    pub units: u64,
}

#[cfg(feature = "instrument")]
mod on {
    extern crate std;
    use super::{Slot, SLOTS};
    use core::cell::Cell;
    use std::sync::OnceLock;

    static CLOCK: OnceLock<fn() -> u64> = OnceLock::new();
    std::thread_local! {
        static ACC: Cell<[Slot; SLOTS]> = const { Cell::new([Slot { count: 0, units: 0 }; SLOTS]) };
    }

    pub fn set_clock(clock: fn() -> u64) {
        let _ = CLOCK.set(clock);
    }

    #[inline(always)]
    pub fn now() -> u64 {
        CLOCK.get().map_or(0, |c| c())
    }

    #[inline(always)]
    pub fn add(slot: usize, since: u64) {
        let Some(c) = CLOCK.get() else { return };
        let d = c().wrapping_sub(since);
        ACC.with(|a| {
            let mut v = a.get();
            v[slot].count += 1;
            v[slot].units += d;
            a.set(v);
        });
    }

    pub fn take() -> [Slot; SLOTS] {
        ACC.with(|a| a.replace([Slot::default(); SLOTS]))
    }
}

/// Register the counter the stages are timed with (the first call wins).
/// Nothing is recorded before this.
#[cfg(feature = "instrument")]
pub fn set_clock(clock: fn() -> u64) {
    on::set_clock(clock)
}

/// What the calling thread accumulated since the last call, per slot.
#[cfg(feature = "instrument")]
pub fn take() -> [Slot; SLOTS] {
    on::take()
}

/// The counter's value, to pass to [`add`]; `0` without the feature or
/// before [`set_clock`].
#[inline(always)]
pub fn now() -> u64 {
    #[cfg(feature = "instrument")]
    {
        on::now()
    }
    #[cfg(not(feature = "instrument"))]
    {
        0
    }
}

/// Charge the time since `since` to `slot` and count one run of it.
#[inline(always)]
pub fn add(slot: usize, since: u64) {
    #[cfg(feature = "instrument")]
    on::add(slot, since);
    #[cfg(not(feature = "instrument"))]
    let _ = (slot, since);
}
