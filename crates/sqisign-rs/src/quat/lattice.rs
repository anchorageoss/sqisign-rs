//! Lattices of the quaternion algebra: membership, inclusion, Gram
//! matrices and sampling from a ball.

use super::dim4::qf_eval;
use super::lll::applications::bound_parallelogram;
use super::{Mat4x4, QuatAlg, QuatAlgElem, QuatLattice, Vec4};
use crate::mp::{Ibz, Rng};
use crate::profile;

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

    /// What [`Self::sample_from_ball`] derives from the lattice and the
    /// radius alone, with no randomness: the Gram matrix, the reduced dual
    /// basis and the parallelogram that contains the ball. `None` if the
    /// ball is trivial. A caller that samples the same lattice many times
    /// computes this once and calls [`BallSampler::draw`] per sample.
    pub fn ball_sampler(&self, radius: &Ibz<N>, alg: &QuatAlg<N>) -> Option<BallSampler<N>> {
        debug_assert!(*radius > Ibz::zero());
        let lat = *self;
        let t = profile::now();
        let gram = super::ideal::product_gram_matrix(&lat, alg);
        profile::add(profile::LOOP_GRAM, t);
        let rad = radius.mul_2exp(1);
        let t = profile::now();
        let parallelogram = bound_parallelogram(&lat, &rad, alg);
        profile::add(profile::LOOP_REDUCTION, t);
        let (box_, u) = parallelogram?;
        Some(BallSampler {
            lat,
            gram,
            rad,
            radius_bound: radius.get_bound(),
            box_,
            u,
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
        let sampler = self.ball_sampler(radius, alg)?;
        let (x, norm) = sampler.draw(rng)?;
        Some((sampler.element(&x), norm))
    }
}

/// The ball of a product lattice, ready to be sampled: see
/// [`QuatLattice::ball_sampler`]. Holds no secret beyond the lattice.
#[derive(Clone, Copy)]
pub struct BallSampler<const N: usize> {
    lat: QuatLattice<N>,
    /// Gram matrix of the lattice divided by the ideal norm; its value at a
    /// coefficient vector is twice the relative norm.
    gram: Mat4x4<N>,
    /// Twice the radius.
    rad: Ibz<N>,
    radius_bound: i32,
    /// Half-widths of the parallelogram, and the map from its coordinates
    /// to coefficient vectors on the lattice basis.
    box_: Vec4<N>,
    u: Mat4x4<N>,
}

impl<const N: usize> BallSampler<N> {
    /// One uniform non-zero vector of the ball: its coefficients on the
    /// lattice basis and its norm divided by the ideal norm. Rejection
    /// sampling from the parallelogram; each attempt draws the four
    /// coordinates in order (none for a coordinate whose half-width is
    /// zero). `None` if the randomness failed.
    pub fn draw(&self, rng: &mut impl Rng) -> Option<(Vec4<N>, Ibz<N>)> {
        let mut x = Vec4::zero();
        loop {
            let t = profile::now();
            for i in 0..4 {
                if self.box_.0[i].is_zero() {
                    x.0[i] = Ibz::zero();
                } else {
                    let two_b = self.box_.0[i].mul_2exp(1);
                    let v = Ibz::rand_interval(&Ibz::zero(), &two_b, rng)?;
                    let mut v = v.sub(&self.box_.0[i]);
                    v.set_bound(self.box_.0[i].get_bound());
                    x.0[i] = v;
                }
            }
            profile::add(profile::LOOP_DRAW, t);
            let t = profile::now();
            let y = self.u.eval_t(&x);
            let tmp = qf_eval(&self.gram, &y);
            let rejected = (tmp.get() % 4 == 0) || tmp > self.rad;
            profile::add(profile::LOOP_NORM, t);
            if !rejected {
                debug_assert!(tmp.is_even());
                let mut norm = tmp.div_2exp(1);
                norm.set_bound(self.radius_bound);
                return Some((y, norm));
            }
        }
    }

    /// The lattice element with the coefficients `x` that [`Self::draw`]
    /// returned.
    pub fn element(&self, x: &Vec4<N>) -> QuatAlgElem<N> {
        let t = profile::now();
        let mut res = QuatAlgElem {
            denom: self.lat.denom,
            coord: self.lat.basis.eval(x),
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
