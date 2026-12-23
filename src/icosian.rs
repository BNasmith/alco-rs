//! The icosian ring over the golden integers and larger rings, and vectors of icosians.

use crate::golden::GoldenRing;
use core::ops::{Add, Mul, Neg, Sub};

/// An icosian, stored as four coordinates in a basis of simple roots of H4.
///
/// The icosians are a maximal order in the quaternion algebra over Q(√5), described in
/// Conway and Sloane's book *Sphere Packings, Lattices and Groups*, chapter 8, section 2.
/// The basis is the one called `IcosianH4Generators` in ALCO:
///
/// ```text
/// -i,   (φi + j + (1 - φ)k) / 2,   -j,   (1 - φ + j + φk) / 2
/// ```
///
/// The coordinates can come from any ring that contains Z[φ]. With
/// [`Golden`](crate::golden::Golden) coordinates this is the icosian ring itself.
#[derive(Debug, Clone, Copy, Hash, PartialEq, Eq)]
pub struct Icosian<S: GoldenRing> {
    pub coefficients: [S; 4],
}

/// In the constants below, [a, b] stands for a + bφ.
type Constant = [i8; 2];

fn golden<S: GoldenRing>([a, b]: Constant) -> S {
    S::golden(a, b)
}

/// Twice the basis, in quaternion coordinates 1, i, j, k.
const TWICE_BASIS: [[Constant; 4]; 4] = [
    [[0, 0], [-2, 0], [0, 0], [0, 0]],
    [[0, 0], [0, 1], [1, 0], [1, -1]],
    [[0, 0], [0, 0], [-2, 0], [0, 0]],
    [[1, -1], [0, 0], [1, 0], [0, 1]],
];

/// The inverse of `GRAM_MATRIX`. Its entries are golden integers, because the
/// determinant 5 - 3φ is a unit.
const INVERSE_GRAM_MATRIX: [[Constant; 4]; 4] = [
    [[8, 12], [9, 15], [6, 10], [3, 5]],
    [[9, 15], [12, 18], [8, 12], [4, 6]],
    [[6, 10], [8, 12], [6, 8], [3, 4]],
    [[3, 5], [4, 6], [3, 4], [2, 2]],
];

/// The coordinates of the identity.
const ONE: [Constant; 4] = [[-2, -3], [-2, -4], [-1, -3], [0, -2]];

/// Entry (i, j) holds the coordinates of the product of basis vectors i and j.
const PRODUCTS: [[[Constant; 4]; 4]; 4] = [
    [
        [[2, 3], [2, 4], [1, 3], [0, 2]],
        [[-1, -2], [-2, -2], [-2, -1], [-1, -1]],
        [[-1, -1], [0, -2], [0, -1], [0, 0]],
        [[1, 0], [0, 1], [0, 0], [0, 0]],
    ],
    [
        [[-2, -3], [-2, -4], [-1, -3], [-1, -1]],
        [[2, 3], [2, 4], [1, 3], [0, 2]],
        [[-1, 0], [0, -1], [0, -1], [0, -1]],
        [[0, -1], [0, -1], [0, 0], [0, 0]],
    ],
    [
        [[1, 1], [0, 2], [0, 1], [0, 0]],
        [[-1, -3], [-2, -3], [-1, -2], [0, -1]],
        [[2, 3], [2, 4], [1, 3], [0, 2]],
        [[-1, -1], [-1, -2], [0, -2], [0, -1]],
    ],
    [
        [[0, -1], [0, -1], [0, 0], [0, 0]],
        [[0, 1], [1, 0], [0, 0], [0, 0]],
        [[-1, -2], [-1, -2], [0, -2], [0, -1]],
        [[2, 3], [2, 4], [1, 3], [1, 1]],
    ],
];

impl<S: GoldenRing> Icosian<S> {
    /// The inner products of the basis vectors, with [a, b] standing for a + bφ.
    pub const GRAM_MATRIX: [[[i8; 2]; 4]; 4] = [
        [[2, 0], [0, -1], [0, 0], [0, 0]],
        [[0, -1], [2, 0], [-1, 0], [0, 0]],
        [[0, 0], [-1, 0], [2, 0], [-1, 0]],
        [[0, 0], [0, 0], [-1, 0], [2, 0]],
    ];

    pub const fn new(coefficients: [S; 4]) -> Self {
        Icosian { coefficients }
    }

    pub fn zero() -> Self {
        Self::new([S::zero(); 4])
    }

    pub fn one() -> Self {
        Self::new(ONE.map(golden))
    }

    /// The four basis vectors. Each is a unit.
    pub fn basis_vectors() -> [Self; 4] {
        core::array::from_fn(|k| {
            let mut x = Self::zero();
            x.coefficients[k] = S::one();
            x
        })
    }

    /// The 120 units of norm 1 in the icosian ring over Z[φ], starting with the identity.
    /// They form the binary icosahedral group.
    pub fn unit_vectors() -> Vec<Self> {
        let generators = Self::basis_vectors();
        let mut units = vec![Self::one()];
        let mut next = 0;
        while next < units.len() {
            for g in generators {
                let x = units[next] * g;
                if !units.contains(&x) {
                    units.push(x);
                }
            }
            next += 1;
        }
        units
    }

    /// Multiplies `self` by the central element `t`.
    pub fn scale(&self, t: S) -> Self {
        Self::new(self.coefficients.map(|x| x * t))
    }

    /// Divides by the central element `t`, or returns `None` if the result is not in the
    /// ring or `t` is zero.
    pub fn divide(&self, t: S) -> Option<Self> {
        let mut result = *self;
        for x in &mut result.coefficients {
            *x = x.divide(&t)?;
        }
        Some(result)
    }

    /// The trace x + conj(x). Only the last basis vector has nonzero trace, 1 - φ.
    pub fn trace(&self) -> S {
        self.coefficients[3] * S::golden(1, -1)
    }

    /// The quaternion conjugate.
    pub fn conjugate(&self) -> Self {
        Self::one().scale(self.trace()) - *self
    }

    /// The norm N(x) = x conj(x). It is multiplicative.
    pub fn norm(&self) -> S {
        let x = self.coefficients;
        let mut sum = S::zero();
        for i in 0..4 {
            sum = sum + x[i] * x[i];
            for j in i + 1..4 {
                sum = sum + x[i] * x[j] * golden(Self::GRAM_MATRIX[i][j]);
            }
        }
        sum
    }

    /// The inner product N(x + y) - N(x) - N(y), which is the trace of x conj(y). So the
    /// inner product of x with itself is 2 N(x).
    pub fn inner_product(&self, other: &Self) -> S {
        let mut sum = S::zero();
        for i in 0..4 {
            for j in 0..4 {
                let entry = golden(Self::GRAM_MATRIX[i][j]);
                sum = sum + self.coefficients[i] * other.coefficients[j] * entry;
            }
        }
        sum
    }

    /// The quaternion coordinates [a, b, c, d] of 2x = a + bi + cj + dk.
    pub fn twice_quaternion(&self) -> [S; 4] {
        core::array::from_fn(|c| {
            (0..4).fold(S::zero(), |sum, k| {
                sum + self.coefficients[k] * golden(TWICE_BASIS[k][c])
            })
        })
    }

    /// The icosian x with 2x = a + bi + cj + dk, or `None` if x is not in the ring.
    pub fn from_twice_quaternion(q: [S; 4]) -> Option<Self> {
        // An element is in the ring exactly when its inner products with the basis are
        // in the coordinate ring, because the Gram matrix is invertible there.
        let mut products = [S::zero(); 4];
        for k in 0..4 {
            let twice = (0..4).fold(S::zero(), |sum, c| sum + q[c] * golden(TWICE_BASIS[k][c]));
            products[k] = twice.divide(&S::golden(2, 0))?;
        }
        Some(Self::new(core::array::from_fn(|i| {
            (0..4).fold(S::zero(), |sum, j| {
                sum + products[j] * golden(INVERSE_GRAM_MATRIX[i][j])
            })
        })))
    }
}

impl<S: GoldenRing> Add for Icosian<S> {
    type Output = Self;
    fn add(self, other: Self) -> Self {
        Self::new(core::array::from_fn(|k| {
            self.coefficients[k] + other.coefficients[k]
        }))
    }
}

impl<S: GoldenRing> Sub for Icosian<S> {
    type Output = Self;
    fn sub(self, other: Self) -> Self {
        Self::new(core::array::from_fn(|k| {
            self.coefficients[k] - other.coefficients[k]
        }))
    }
}

impl<S: GoldenRing> Neg for Icosian<S> {
    type Output = Self;
    fn neg(self) -> Self {
        Self::new(self.coefficients.map(|x| -x))
    }
}

impl<S: GoldenRing> Mul for Icosian<S> {
    type Output = Self;
    fn mul(self, other: Self) -> Self {
        let mut result = Self::zero();
        for i in 0..4 {
            for j in 0..4 {
                let t = self.coefficients[i] * other.coefficients[j];
                for k in 0..4 {
                    result.coefficients[k] = result.coefficients[k] + t * golden(PRODUCTS[i][j][k]);
                }
            }
        }
        result
    }
}

/// A row vector (a, b, c) of icosians. Icosians multiply it on the left, and matrices act
/// on the right.
#[derive(Debug, Clone, Copy, Hash, PartialEq, Eq)]
pub struct IcosianTriple<S: GoldenRing>(pub [Icosian<S>; 3]);

impl<S: GoldenRing> IcosianTriple<S> {
    pub const fn new(a: Icosian<S>, b: Icosian<S>, c: Icosian<S>) -> Self {
        IcosianTriple([a, b, c])
    }

    /// The norm N(a) + N(b) + N(c).
    pub fn norm(&self) -> S {
        self.0.iter().fold(S::zero(), |sum, x| sum + x.norm())
    }

    /// The Hermitian product x y†, the sum of the products x_i conj(y_i).
    pub fn hermitian_product(&self, other: &Self) -> Icosian<S> {
        (0..3).fold(Icosian::zero(), |sum, k| {
            sum + self.0[k] * other.0[k].conjugate()
        })
    }

    /// The vector (ua, ub, uc). It has the same projector as `self` if u is not zero.
    pub fn left_multiply(&self, u: Icosian<S>) -> Self {
        IcosianTriple(self.0.map(|x| u * x))
    }

    /// The reflection x ↦ x (I - 2[r]), where [r] = r†r / N(r) is the projector of r.
    /// Returns `None` if the result is not in the ring, or r is zero.
    pub fn reflect(&self, r: &Self) -> Option<Self> {
        // x r†r = (x r†) r, because quaternions are associative.
        let twice = self.hermitian_product(r).scale(S::golden(2, 0));
        let [a, b, c] = r.left_multiply(twice).0;
        let n = r.norm();
        Some(*self - Self::new(a.divide(n)?, b.divide(n)?, c.divide(n)?))
    }
}

impl<S: GoldenRing> Add for IcosianTriple<S> {
    type Output = Self;
    fn add(self, other: Self) -> Self {
        IcosianTriple(core::array::from_fn(|k| self.0[k] + other.0[k]))
    }
}

impl<S: GoldenRing> Neg for IcosianTriple<S> {
    type Output = Self;
    fn neg(self) -> Self {
        IcosianTriple(self.0.map(|x| -x))
    }
}

impl<S: GoldenRing> Sub for IcosianTriple<S> {
    type Output = Self;
    fn sub(self, other: Self) -> Self {
        IcosianTriple(core::array::from_fn(|k| self.0[k] - other.0[k]))
    }
}
