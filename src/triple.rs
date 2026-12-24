//! Row vectors of three octavian integers, their reflections, and Leech lattices.

use crate::{albert::Albert, octavian::Octavian, Scalar};
use core::ops::{Add, Neg, Sub};

/// A row vector (a, b, c) of octavian integers. Matrices act on the right.
#[derive(Debug, Clone, Copy, Hash, PartialEq, Eq)]
pub struct Triple<T: Scalar>(pub [Octavian<T>; 3]);

impl<T: Scalar> Triple<T> {
    pub const fn new(a: Octavian<T>, b: Octavian<T>, c: Octavian<T>) -> Self {
        Triple([a, b, c])
    }

    /// The norm N(a) + N(b) + N(c). Short vectors of a Leech lattice have norm 4.
    pub fn norm(&self) -> T {
        self.0.iter().fold(T::zero(), |sum, x| sum + x.norm())
    }

    /// The sum of the inner products of the entries, which is 2 Re(x y†). So the
    /// inner product of x with itself is twice its norm.
    pub fn inner_product(&self, other: &Self) -> T {
        (0..3).fold(T::zero(), |sum, k| {
            sum + self.0[k].inner_product(&other.0[k])
        })
    }

    /// Whether the entries commute. Then they lie in one complex subalgebra.
    pub fn is_commutative(&self) -> bool {
        let [a, b, c] = self.0;
        a * b == b * a && b * c == c * b && a * c == c * a
    }

    /// The Hermitian matrix r†r, whose entry (i, j) is conj(r_i) r_j. If the entries
    /// of r lie in one associative subalgebra, the projector of r is [r] = r†r / N(r).
    pub fn gram(&self) -> Albert<T> {
        let [a, b, c] = self.0;
        Albert::new(
            [a.norm(), b.norm(), c.norm()],
            [b.conjugate() * c, c.conjugate() * a, a.conjugate() * b],
        )
    }

    /// The product of a row vector and a Hermitian matrix.
    pub fn times(&self, matrix: &Albert<T>) -> Self {
        let m = matrix.matrix();
        Triple(core::array::from_fn(|j| {
            (0..3).fold(Octavian::zero(), |sum, i| sum + self.0[i] * m[i][j])
        }))
    }

    /// The reflection x ↦ x (I - 2[r]), where [r] is the projector of r. Returns
    /// `None` if the result is not integral.
    ///
    /// Panics if r is zero, or its entries do not commute.
    pub fn reflect(&self, r: &Self) -> Option<Self> {
        assert!(r.is_commutative(), "the entries of r must commute");
        let n = r.norm();
        assert!(!n.is_zero(), "r must not be zero");
        // x (r†r) has entries sum_i x_i (conj(r_i) r_j). The entries of r lie in one
        // complex subalgebra, and any octonion generates an associative algebra with
        // it, so this is (sum_i x_i conj(r_i)) r_j. That takes 6 products, not 12.
        let product = (0..3).fold(Octavian::zero(), |sum, i| {
            sum + self.0[i] * r.0[i].conjugate()
        });
        let change = Triple(r.0.map(|x| (product * x).scale(2.into())));
        let integral = |x: &Octavian<T>| x.coefficients.iter().all(|&c| (c % n).is_zero());
        change.0.iter().all(integral).then(|| {
            let divided = change
                .0
                .map(|x| Octavian::new(x.coefficients.map(|c| c / n)));
            *self - Triple(divided)
        })
    }

    /// A basis of the lattice Λ(s, t): the vectors (xs, xs, 0), (0, xs, xs) and
    /// (xt, xt, xt) for x in the basis of the octavian integers.
    ///
    /// If s and t have norm 2 and s + t has odd norm, this is a Leech lattice for half
    /// the inner product above. In [Nasmith 2023](https://espace.rmc.ca/jspui/handle/11264/1423),
    /// section 6.3, the standard choice is Λ(conj(λ), λ) with λ a root of x² + x + 2.
    /// That lattice is preserved by the reflection in (1, 1, λ).
    pub fn leech_basis(s: Octavian<T>, t: Octavian<T>) -> [Self; 24] {
        let basis = Octavian::basis_vectors();
        let zero = Octavian::zero();
        core::array::from_fn(|k| {
            let (xs, xt) = (basis[k % 8] * s, basis[k % 8] * t);
            match k / 8 {
                0 => Triple::new(xs, xs, zero),
                1 => Triple::new(zero, xs, xs),
                _ => Triple::new(xt, xt, xt),
            }
        })
    }
}

impl<T: Scalar> Add for Triple<T> {
    type Output = Self;
    fn add(self, other: Self) -> Self {
        Triple(core::array::from_fn(|k| self.0[k] + other.0[k]))
    }
}

impl<T: Scalar> Neg for Triple<T> {
    type Output = Self;
    fn neg(self) -> Self {
        Triple(self.0.map(|x| -x))
    }
}

impl<T: Scalar> Sub for Triple<T> {
    type Output = Self;
    fn sub(self, other: Self) -> Self {
        self + -other
    }
}
