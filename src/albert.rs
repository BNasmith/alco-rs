//! The Albert algebra of 3 × 3 Hermitian matrices over the octavian integers.

use crate::{octavian::Octavian, triple::Triple, Scalar};
use core::ops::{Add, Mul, Neg, Sub};

/// The Hermitian matrix (d, e, f | D, E, F), with D, E, F octavian integers:
///
/// ```text
/// d        F        conj(E)
/// conj(F)  e        D
/// E        conj(D)  f
/// ```
///
/// This is the notation of [Nasmith 2023](https://espace.rmc.ca/jspui/handle/11264/1423),
/// section 2.3, following Elkies and Gross. The names `diagonal` and `off_diagonal`
/// hold (d, e, f) and (D, E, F). All formulas are symmetric under rotating
/// (d, D), (e, E), (f, F) cyclically.
#[derive(Debug, Clone, Copy, Hash, PartialEq, Eq)]
pub struct Albert<T: Scalar> {
    pub diagonal: [T; 3],
    pub off_diagonal: [Octavian<T>; 3],
}

impl<T: Scalar> Albert<T> {
    pub const fn new(diagonal: [T; 3], off_diagonal: [Octavian<T>; 3]) -> Self {
        Albert {
            diagonal,
            off_diagonal,
        }
    }

    pub fn zero() -> Self {
        Self::new([T::zero(); 3], [Octavian::zero(); 3])
    }

    /// The identity matrix.
    pub fn one() -> Self {
        Self::new([T::one(); 3], [Octavian::zero(); 3])
    }

    /// The 27 integer coordinates: d, e, f, then D, E and F in the octavian basis.
    pub fn coordinates(&self) -> [T; 27] {
        core::array::from_fn(|k| match k {
            0..=2 => self.diagonal[k],
            _ => self.off_diagonal[(k - 3) / 8].coefficients[(k - 3) % 8],
        })
    }

    /// The element with the given coordinates.
    pub fn from_coordinates(x: [T; 27]) -> Self {
        Self::new(
            core::array::from_fn(|k| x[k]),
            core::array::from_fn(|s| Octavian::new(core::array::from_fn(|k| x[3 + 8 * s + k]))),
        )
    }

    /// The entries of the 3 × 3 matrix.
    pub fn matrix(&self) -> [[Octavian<T>; 3]; 3] {
        let [d, e, f] = self.diagonal.map(|t| Octavian::one().scale(t));
        let [x, y, z] = self.off_diagonal;
        [
            [d, z, y.conjugate()],
            [z.conjugate(), e, x],
            [y, x.conjugate(), f],
        ]
    }

    /// Multiplies `self` by the scalar `t`.
    pub fn scale(&self, t: T) -> Self {
        Self::new(
            self.diagonal.map(|x| x * t),
            self.off_diagonal.map(|x| x.scale(t)),
        )
    }

    /// Divides by the scalar `t`, or returns `None` if the result is not integral.
    pub fn divide(&self, t: T) -> Option<Self> {
        let x = self.coordinates();
        x.iter()
            .all(|&c| (c % t).is_zero())
            .then(|| Self::from_coordinates(x.map(|c| c / t)))
    }

    /// The trace d + e + f.
    pub fn trace(&self) -> T {
        let [d, e, f] = self.diagonal;
        d + e + f
    }

    /// The trace form T(x, y) = tr(x ∘ y), where ∘ is the Jordan product.
    pub fn inner_product(&self, other: &Self) -> T {
        (0..3).fold(T::zero(), |sum, k| {
            sum + self.diagonal[k] * other.diagonal[k]
                + self.off_diagonal[k].inner_product(&other.off_diagonal[k])
        })
    }

    /// The determinant def + 2 Re(DEF) - d N(D) - e N(E) - f N(F).
    pub fn determinant(&self) -> T {
        let [d, e, f] = self.diagonal;
        let [x, y, z] = self.off_diagonal;
        // The trace of an octavian is twice its real part.
        d * e * f + ((x * y) * z).trace() - d * x.norm() - e * y.norm() - f * z.norm()
    }

    /// The cross product x × y = (x + y)# - x# - y#, where # is `sharp`.
    pub fn cross(&self, other: &Self) -> Self {
        let ((a, x), (b, y)) = (
            (self.diagonal, self.off_diagonal),
            (other.diagonal, other.off_diagonal),
        );
        let mut result = Self::zero();
        for k in 0..3 {
            let (i, j) = ((k + 1) % 3, (k + 2) % 3);
            result.diagonal[k] = a[i] * b[j] + a[j] * b[i] - x[k].inner_product(&y[k]);
            result.off_diagonal[k] =
                (x[i] * y[j] + y[i] * x[j]).conjugate() - y[k].scale(a[k]) - x[k].scale(b[k]);
        }
        result
    }

    /// The adjoint x# = x² - tr(x) x + σ(x) I. It satisfies x ∘ x# = det(x) I, and is
    /// zero exactly when x has rank at most one.
    pub fn sharp(&self) -> Self {
        let (a, x) = (self.diagonal, self.off_diagonal);
        let mut result = Self::zero();
        for k in 0..3 {
            let (i, j) = ((k + 1) % 3, (k + 2) % 3);
            result.diagonal[k] = a[i] * a[j] - x[k].norm();
            result.off_diagonal[k] = (x[i] * x[j]).conjugate() - x[k].scale(a[k]);
        }
        result
    }

    /// Twice the Jordan product: 2 (x ∘ y) = xy + yx. The Jordan product itself need
    /// not be integral.
    pub fn twice_jordan_product(&self, other: &Self) -> Self {
        let (s, t) = (self.trace(), other.trace());
        self.cross(other) + self.scale(t) + other.scale(s)
            - Self::one().scale(s * t - self.inner_product(other))
    }

    /// The quadratic map P(x)y = 2 x ∘ (x ∘ y) - x² ∘ y, computed as T(x, y) x - x# × y.
    /// If x and y lie in matrices over one associative subalgebra, this is xyx.
    pub fn quadratic(&self, other: &Self) -> Self {
        self.scale(self.inner_product(other)) - self.sharp().cross(other)
    }

    /// The reflection P(I - 2[r]) applied to `self`, where [r] is the projector of r.
    /// Returns `None` if the result is not integral. To reflect a projector, multiply
    /// it by an integer that clears its denominators first.
    ///
    /// Panics if r is zero, or its entries do not commute.
    pub fn reflect(&self, r: &Triple<T>) -> Option<Self> {
        assert!(r.is_commutative(), "the entries of r must commute");
        let n = r.norm();
        assert!(!n.is_zero(), "r must not be zero");
        // I - 2[r] = (N(r) I - 2 r†r) / N(r).
        let a = Self::one().scale(n) - r.gram().scale(2.into());
        a.quadratic(self).divide(n * n)
    }
}

impl<T: Scalar> Add for Albert<T> {
    type Output = Self;
    fn add(self, other: Self) -> Self {
        Self::new(
            core::array::from_fn(|k| self.diagonal[k] + other.diagonal[k]),
            core::array::from_fn(|k| self.off_diagonal[k] + other.off_diagonal[k]),
        )
    }
}

impl<T: Scalar> Neg for Albert<T> {
    type Output = Self;
    fn neg(self) -> Self {
        Self::new(self.diagonal.map(|x| -x), self.off_diagonal.map(|x| -x))
    }
}

impl<T: Scalar> Sub for Albert<T> {
    type Output = Self;
    fn sub(self, other: Self) -> Self {
        self + -other
    }
}

/// Right multiplication by a scalar.
impl<T: Scalar> Mul<T> for Albert<T> {
    type Output = Self;
    fn mul(self, t: T) -> Self {
        self.scale(t)
    }
}
