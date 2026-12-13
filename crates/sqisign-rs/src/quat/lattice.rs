//! Lattices of the quaternion algebra: membership, inclusion, Gram
//! matrices and sampling from a ball.

use super::dim4::{qf_base_change, qf_eval};
use super::lll::applications::bound_parallelogram;
use super::{Mat4x4, QuatAlg, QuatAlgElem, QuatLattice, Vec4};
use crate::mp::{Ibz, Rng};
use crate::profile;
use zeroize::Zeroize;

impl<const N: usize> QuatLattice<N> {
    /// Divide basis and denominator by their gcd; the denominator becomes
    /// positive.
    pub fn reduce_denom(&self) -> Self {
        let mut gcd = self.basis.gcd();
        gcd = gcd.gcd(&self.denom);
        let (basis, _) = self.basis.scalar_div(&gcd);
        let (denom, _) = self.denom.div(&gcd);
        Self {
            denom: denom.abs(),
            basis,
        }
    }

    /// Whether `elem` lies in the lattice (which must have a full-rank
    /// upper-triangular basis), and its coordinates in the basis.
    pub fn contains(&self, elem: &QuatAlgElem<N>) -> (bool, Vec4<N>) {
        debug_assert!(self.basis.is_triangular());
        debug_assert!((0..4).all(|i| !self.basis.0[i][i].is_zero()));
        let mut res = true;
        let mut elem_vec = elem.coord.scalar_mul(&self.denom);
        let prod = self.basis.scalar_mul(&elem.denom);
        let mut coords = Vec4::zero();
        for i in (0..4).rev() {
            let (q, r) = elem_vec.0[i].div(&prod.0[i][i]);
            coords.0[i] = q;
            res = res && r.is_zero();
            let col = Vec4([prod.0[0][i], prod.0[1][i], prod.0[2][i], prod.0[3][i]]);
            elem_vec = elem_vec.sub(&col.scalar_mul(&coords.0[i]));
        }
        (res, coords)
    }

    /// Whether `self` is included in `overlat` (upper-triangular basis).
    pub fn inclusion(&self, overlat: &Self) -> bool {
        let mut res = true;
        for i in 0..4 {
            let elem = QuatAlgElem {
                denom: self.denom,
                coord: Vec4([
                    self.basis.0[0][i],
                    self.basis.0[1][i],
                    self.basis.0[2][i],
                    self.basis.0[3][i],
                ]),
            };
            res = res && overlat.contains(&elem).0;
        }
        res
    }

    /// Equality of lattices with triangular bases.
    pub fn equals(&self, b: &Self) -> bool {
        self.inclusion(b) && b.inclusion(self)
    }

    /// Gram matrix of the trace form `denom^2 Tr(a conj(b))` on the basis.
    pub fn gram(&self, alg: &QuatAlg<N>) -> Mat4x4<N> {
        let mut g = Mat4x4::zero();
        for i in 0..4 {
            for j in 0..=i {
                let mut acc = Ibz::zero();
                for k in 0..4 {
                    let mut tmp = self.basis.0[k][i].mul(&self.basis.0[k][j]);
                    if k >= 2 {
                        tmp = tmp.mul(&alg.p);
                    }
                    acc = acc.add(&tmp);
                }
                g.0[i][j] = acc.mul(&Ibz::two());
            }
        }
        for i in 0..4 {
            for j in i + 1..4 {
                g.0[i][j] = g.0[j][i];
            }
        }
        g
    }

    /// What sampling the ball of radius `radius` needs from the lattice
    /// alone, with no randomness: see [`BallSampler`]. `None` if the ball is
    /// trivial. A caller that samples the same lattice many times computes
    /// this once and calls [`BallSampler::draw`] per sample; the vectors and
    /// the randomness consumed are those of [`Self::sample_from_ball`].
    pub fn ball_sampler(&self, radius: &Ibz<N>, alg: &QuatAlg<N>) -> Option<BallSampler<N>> {
        let frame = Parallelogram::new(self, radius, alg)?;
        let t = profile::now();
        let form = frame.form();
        profile::add(profile::LOOP_GRAM, t);
        Some(BallSampler { frame, form })
    }

    /// [`Self::ball_sampler`] for a signer whose security argument asks for
    /// uniform draws: the vectors of the ball are exactly those of the
    /// parallelogram that pass the test on the norm, whatever basis the
    /// reduction returned, and each coordinate is drawn with
    /// [`STRICT_SLACK_BITS`] bits of slack. See [`Parallelogram::strict`].
    /// The randomness consumed differs from that of
    /// [`Self::sample_from_ball`].
    pub fn ball_sampler_strict(&self, radius: &Ibz<N>, alg: &QuatAlg<N>) -> Option<BallSampler<N>> {
        let frame = Parallelogram::new(self, radius, alg)?;
        let t = profile::now();
        let form = frame.form();
        let frame = frame.strict(&form);
        profile::add(profile::LOOP_GRAM, t);
        Some(BallSampler {
            frame: frame?,
            form,
        })
    }

    /// Sample a uniform non-zero element of norm at most `radius` (relative
    /// to the ideal norm) from a product lattice as output by
    /// [`super::QuatIdeal::mul_o0`]. Returns the element and the norm
    /// divided by the ideal norm, or `None` if the ball is trivial or the
    /// randomness failed.
    pub fn sample_from_ball(
        &self,
        radius: &Ibz<N>,
        alg: &QuatAlg<N>,
        rng: &mut impl Rng,
    ) -> Option<(QuatAlgElem<N>, Ibz<N>)> {
        let frame = Parallelogram::new(self, radius, alg)?;
        Self::sample_from_frame(&frame, rng)
    }

    /// [`Self::sample_from_ball`] with the parallelogram and the draws of
    /// [`Self::ball_sampler_strict`]: the same attempts, in the same order
    /// and on the same randomness, as [`BallSampler::draw`] on that
    /// sampler.
    pub fn sample_from_ball_strict(
        &self,
        radius: &Ibz<N>,
        alg: &QuatAlg<N>,
        rng: &mut impl Rng,
    ) -> Option<(QuatAlgElem<N>, Ibz<N>)> {
        let frame = Parallelogram::new(self, radius, alg)?;
        let form = frame.form();
        let frame = frame.strict(&form)?;
        Self::sample_from_frame(&frame, rng)
    }

    fn sample_from_frame(
        frame: &Parallelogram<N>,
        rng: &mut impl Rng,
    ) -> Option<(QuatAlgElem<N>, Ibz<N>)> {
        loop {
            let x = frame.coordinates(rng)?;
            let t = profile::now();
            let y = frame.u.eval_t(&x);
            let twice_norm = qf_eval(&frame.gram, &y);
            let accepted = frame.accepts(&twice_norm);
            profile::add(profile::LOOP_NORM, t);
            if accepted {
                return Some((frame.element(&y), frame.norm(&twice_norm)));
            }
        }
    }
}

/// Bits of slack of a coordinate drawn for [`QuatLattice::ball_sampler_strict`].
pub const STRICT_SLACK_BITS: i32 = 128;

/// A parallelogram that contains the ball of a product lattice, and what
/// the rejection sampling from it uses.
#[derive(Clone, Copy)]
struct Parallelogram<const N: usize> {
    lat: QuatLattice<N>,
    /// Gram matrix of the lattice divided by the ideal norm; its value at a
    /// coefficient vector is twice the relative norm.
    gram: Mat4x4<N>,
    /// Twice the radius.
    rad: Ibz<N>,
    radius_bound: i32,
    /// Half-widths of the parallelogram, and the map from its coordinates
    /// `x` to coefficient vectors on the lattice basis, `u.eval_t(x)`.
    box_: Vec4<N>,
    u: Mat4x4<N>,
    /// Bits of slack of a drawn coordinate: 64, as the reference, or
    /// [`STRICT_SLACK_BITS`].
    slack: i32,
}

/// `x` with the tightest bound that holds its value.
fn tight<const N: usize>(mut x: Ibz<N>) -> Ibz<N> {
    let b = x.bitsize() + 1;
    x.set_bound(b);
    x
}

/// Determinant of the 3 by 3 matrix of the rows `r` and columns `c` of `m`.
fn det3<const N: usize>(m: &Mat4x4<N>, r: [usize; 3], c: [usize; 3]) -> Ibz<N> {
    let e = |i: usize, j: usize| &m.0[r[i]][c[j]];
    let minor = |i0: usize, i1: usize, j0: usize, j1: usize| {
        tight(e(i0, j0).mul(e(i1, j1))).sub(&tight(e(i0, j1).mul(e(i1, j0))))
    };
    let t0 = tight(e(0, 0).mul(&tight(minor(1, 2, 1, 2))));
    let t1 = tight(e(0, 1).mul(&tight(minor(1, 2, 0, 2))));
    let t2 = tight(e(0, 2).mul(&tight(minor(1, 2, 0, 1))));
    tight(tight(t0.sub(&t1)).add(&t2))
}

/// The indices of `0..4` other than `i`, in order.
fn others(i: usize) -> [usize; 3] {
    let mut out = [0usize; 3];
    let mut k = 0;
    for j in 0..4 {
        if j != i {
            out[k] = j;
            k += 1;
        }
    }
    out
}

/// The smallest box that contains the ball `x F x^T <= rad` of a positive
/// definite integer form `F`: half-widths `floor(sqrt(rad (F^-1)_ii))`,
/// computed exactly as `floor(sqrt(floor(rad adj(F)_ii / det F)))`. By the
/// Cauchy--Schwarz inequality for `F`, `x_i^2 <= (x F x^T) (F^-1)_ii` for
/// every `x`, with equality for some real `x`; so an integer vector of the
/// ball has `|x_i|` at most the half-width, whatever `F` is. `None` if `F`
/// is not positive definite.
fn exact_box<const N: usize>(form: &Mat4x4<N>, rad: &Ibz<N>) -> Option<Vec4<N>> {
    let mut det = Ibz::<N>::zero();
    let mut box_ = Vec4::<N>::zero();
    let mut adj = [Ibz::<N>::zero(); 4];
    for i in 0..4 {
        adj[i] = det3(form, others(i), others(i));
        // expansion of the determinant along row 0
        let cof = det3(form, [1, 2, 3], others(i));
        let term = tight(form.0[0][i].mul(&cof));
        det = if i % 2 == 0 {
            tight(det.add(&term))
        } else {
            tight(det.sub(&term))
        };
    }
    if !det.is_positive() {
        return None;
    }
    for i in 0..4 {
        if !adj[i].is_positive() {
            return None;
        }
        let (q, _) = tight(adj[i].mul(rad)).div(&det);
        let mut w = q.sqrt_floor();
        let b = w.bitsize() + 1;
        w.set_bound(b);
        box_.0[i] = w;
    }
    Some(box_)
}

impl<const N: usize> Parallelogram<N> {
    /// `u gram u^T`: twice the relative norm as a form in the coordinates
    /// of the parallelogram, exactly.
    fn form(&self) -> Mat4x4<N> {
        let mut form = qf_base_change(&self.gram, &self.u);
        for row in form.0.iter_mut() {
            for v in row.iter_mut() {
                let b = v.bitsize() + 1;
                v.set_bound(b);
            }
        }
        form
    }

    /// The parallelogram of a signer that needs uniform draws. Its
    /// half-widths are recomputed exactly from `form`, which must be
    /// [`Self::form`], so that it contains the ball whatever the reduction
    /// returned (the half-widths of [`Self::new`] come from a dual Gram
    /// diagonal that the reduction computes approximately); and its
    /// coordinates are drawn with [`STRICT_SLACK_BITS`] bits of slack.
    /// `None` when only the origin lies in it.
    fn strict(mut self, form: &Mat4x4<N>) -> Option<Self> {
        let box_ = exact_box(form, &self.rad)?;
        if (0..4).all(|i| box_.0[i].is_zero()) {
            return None;
        }
        self.box_ = box_;
        self.slack = STRICT_SLACK_BITS;
        Some(self)
    }

    /// The Gram matrix, the dual lattice reduction and the parallelogram.
    /// `None` when only the origin lies in it.
    fn new(lat: &QuatLattice<N>, radius: &Ibz<N>, alg: &QuatAlg<N>) -> Option<Self> {
        debug_assert!(*radius > Ibz::zero());
        let lat = *lat;
        let t = profile::now();
        let gram = super::ideal::product_gram_matrix(&lat, alg);
        profile::add(profile::LOOP_GRAM, t);
        let rad = radius.mul_2exp(1);
        let t = profile::now();
        let parallelogram = bound_parallelogram(&lat, &rad, alg);
        profile::add(profile::LOOP_REDUCTION, t);
        let (box_, u) = parallelogram?;
        Some(Self {
            lat,
            gram,
            rad,
            radius_bound: radius.get_bound(),
            box_,
            u,
            slack: 64,
        })
    }

    /// One uniform point of the parallelogram: the four coordinates drawn
    /// in order, none for a coordinate whose half-width is zero. `None` if
    /// the randomness failed.
    fn coordinates(&self, rng: &mut impl Rng) -> Option<Vec4<N>> {
        let t = profile::now();
        let mut x = Vec4::zero();
        for i in 0..4 {
            if !self.box_.0[i].is_zero() {
                let two_b = self.box_.0[i].mul_2exp(1);
                let v = Ibz::rand_interval_slack(&Ibz::zero(), &two_b, self.slack, rng)?;
                let mut v = v.sub(&self.box_.0[i]);
                v.set_bound(self.box_.0[i].get_bound());
                x.0[i] = v;
            }
        }
        profile::add(profile::LOOP_DRAW, t);
        Some(x)
    }

    /// Whether a point of the parallelogram is kept, from twice its
    /// relative norm: inside the ball, and not the origin or one of the
    /// vectors the sampler has always excluded (value divisible by 4).
    fn accepts(&self, twice_norm: &Ibz<N>) -> bool {
        !((twice_norm.get() % 4 == 0) || *twice_norm > self.rad)
    }

    /// The relative norm of an accepted point.
    fn norm(&self, twice_norm: &Ibz<N>) -> Ibz<N> {
        debug_assert!(twice_norm.is_even());
        let mut norm = twice_norm.div_2exp(1);
        norm.set_bound(self.radius_bound);
        norm
    }

    /// The lattice element with the coefficients `y` on the lattice basis.
    fn element(&self, y: &Vec4<N>) -> QuatAlgElem<N> {
        let t = profile::now();
        let mut res = QuatAlgElem {
            denom: self.lat.denom,
            coord: self.lat.basis.eval(y),
        };
        res.normalize();
        res.denom.set_bound(3);
        for i in 0..4 {
            res.coord.0[i].set_bound(
                (self.radius_bound + self.lat.basis.0[0][0].get_bound()) / 2
                    + res.denom.get_bound()
                    + 3,
            );
        }
        profile::add(profile::LOOP_ELEMENT, t);
        res
    }
}

/// The ball of a product lattice, ready to be sampled many times: the
/// parallelogram of [`QuatLattice::sample_from_ball`] and the Gram form
/// carried to the parallelogram's coordinates, so that a draw costs one
/// evaluation of a quadratic form and nothing else. See
/// [`QuatLattice::ball_sampler`]. As secret as the lattice.
#[derive(Clone, Copy)]
pub struct BallSampler<const N: usize> {
    frame: Parallelogram<N>,
    /// `u gram u^T`: twice the relative norm as a form in the coordinates
    /// of the parallelogram.
    form: Mat4x4<N>,
}

impl<const N: usize> BallSampler<N> {
    /// One uniform non-zero vector of the ball: its coefficients on the
    /// lattice basis and its norm divided by the ideal norm. The same
    /// attempts, in the same order and on the same randomness, as
    /// [`QuatLattice::sample_from_ball`]. `None` if the randomness failed.
    pub fn draw(&self, rng: &mut impl Rng) -> Option<(Vec4<N>, Ibz<N>)> {
        loop {
            let x = self.frame.coordinates(rng)?;
            let t = profile::now();
            let twice_norm = qf_eval(&self.form, &x);
            let accepted = self.frame.accepts(&twice_norm);
            profile::add(profile::LOOP_NORM, t);
            if accepted {
                return Some((self.frame.u.eval_t(&x), self.frame.norm(&twice_norm)));
            }
        }
    }

    /// The lattice element with the coefficients `y` that [`Self::draw`]
    /// returned: what [`QuatLattice::sample_from_ball`] returns for it.
    pub fn element(&self, y: &Vec4<N>) -> QuatAlgElem<N> {
        self.frame.element(y)
    }
}

impl<const N: usize> Zeroize for BallSampler<N> {
    fn zeroize(&mut self) {
        self.frame.lat.zeroize();
        self.frame.gram.zeroize();
        self.frame.rad.zeroize();
        self.frame.box_.zeroize();
        self.frame.u.zeroize();
        self.form.zeroize();
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    const L: usize = 8;

    fn int(x: i64) -> Ibz<L> {
        Ibz::set(x, 62)
    }

    /// A small xorshift generator: the test needs no more.
    fn next(state: &mut u64) -> i64 {
        *state ^= *state << 13;
        *state ^= *state >> 7;
        *state ^= *state << 17;
        (*state >> 11) as i64
    }

    fn det3i(m: &[[i128; 4]; 4], r: [usize; 3], c: [usize; 3]) -> i128 {
        let e = |i: usize, j: usize| m[r[i]][c[j]];
        e(0, 0) * (e(1, 1) * e(2, 2) - e(1, 2) * e(2, 1))
            - e(0, 1) * (e(1, 0) * e(2, 2) - e(1, 2) * e(2, 0))
            + e(0, 2) * (e(1, 0) * e(2, 1) - e(1, 1) * e(2, 0))
    }

    /// `exact_box` against machine integers: the half-widths are the exact
    /// floors, and no vector of the ball lies outside the box, on random
    /// positive definite forms `B^T B + I` and by enumeration of a cube
    /// that contains the ball (the form is at least the identity, so a
    /// vector of the ball has coordinates at most `sqrt(rad)`).
    #[test]
    fn exact_box_contains_the_ball() {
        let mut state = 0x9e37_79b9_7f4a_7c15u64;
        for case in 0..24 {
            let mut b = [[0i128; 4]; 4];
            for row in b.iter_mut() {
                for v in row.iter_mut() {
                    *v = (next(&mut state) % 13 - 6) as i128;
                }
            }
            let mut f = [[0i128; 4]; 4];
            for i in 0..4 {
                for j in 0..4 {
                    f[i][j] = (0..4).map(|k| b[k][i] * b[k][j]).sum::<i128>() + i128::from(i == j);
                }
            }
            let rad = 1 + (next(&mut state) % 90) as i128 + case as i128;
            let mut form = Mat4x4::<L>::zero();
            for i in 0..4 {
                for j in 0..4 {
                    form.0[i][j] = tight(int(f[i][j] as i64));
                }
            }
            let got = exact_box(&form, &tight(int(rad as i64))).expect("positive definite");
            let det: i128 = (0..4)
                .map(|i| {
                    let s = if i % 2 == 0 { 1 } else { -1 };
                    s * f[0][i] * det3i(&f, [1, 2, 3], others(i))
                })
                .sum();
            assert!(det > 0);
            let mut w = [0i128; 4];
            for i in 0..4 {
                let adj = det3i(&f, others(i), others(i));
                w[i] = (0..)
                    .find(|k: &i128| (k + 1) * (k + 1) * det > adj * rad)
                    .expect("bounded");
                assert_eq!(got.0[i], int(w[i] as i64), "half-width {i} of case {case}");
            }
            let side = (0..)
                .find(|k: &i128| (k + 1) * (k + 1) > rad)
                .expect("bounded");
            let mut inside = 0u32;
            for x0 in -side..=side {
                for x1 in -side..=side {
                    for x2 in -side..=side {
                        for x3 in -side..=side {
                            let x = [x0, x1, x2, x3];
                            let mut q = 0i128;
                            for i in 0..4 {
                                for j in 0..4 {
                                    q += x[i] * f[i][j] * x[j];
                                }
                            }
                            if q <= rad {
                                inside += 1;
                                for i in 0..4 {
                                    assert!(
                                        x[i].abs() <= w[i],
                                        "case {case}: {x:?} outside the box"
                                    );
                                }
                            }
                        }
                    }
                }
            }
            assert!(inside >= 1);
        }
    }

    /// A form that is not positive definite has no box.
    #[test]
    fn exact_box_rejects_indefinite_forms() {
        let mut form = Mat4x4::<L>::zero();
        for i in 0..4 {
            form.0[i][i] = int(if i == 2 { -1 } else { 1 });
        }
        assert!(exact_box(&form, &int(10)).is_none());
    }
}
