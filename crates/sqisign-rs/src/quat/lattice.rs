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
        let mut form = qf_base_change(&frame.gram, &frame.u);
        for row in form.0.iter_mut() {
            for v in row.iter_mut() {
                let b = v.bitsize() + 1;
                v.set_bound(b);
            }
        }
        profile::add(profile::LOOP_GRAM, t);
        Some(BallSampler { frame, form })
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
}

impl<const N: usize> Parallelogram<N> {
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
                let v = Ibz::rand_interval(&Ibz::zero(), &two_b, rng)?;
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
