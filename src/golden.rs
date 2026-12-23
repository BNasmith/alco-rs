//! The golden integers Z[φ], where φ² = φ + 1, and their extensions of degree two.

use crate::Scalar;
use core::fmt::Debug;
use core::hash::Hash;
use core::marker::PhantomData;
use core::ops::{Add, Mul, Neg, Sub};

/// A commutative ring without zero divisors that contains Z[φ].
pub trait GoldenRing:
    Copy
    + Debug
    + Eq
    + Hash
    + Add<Output = Self>
    + Sub<Output = Self>
    + Mul<Output = Self>
    + Neg<Output = Self>
{
    /// The element a + bφ.
    fn golden(a: i8, b: i8) -> Self;

    /// The quotient `self / other`, or `None` if it is not in the ring or `other` is zero.
    fn divide(&self, other: &Self) -> Option<Self>;

    fn zero() -> Self {
        Self::golden(0, 0)
    }

    fn one() -> Self {
        Self::golden(1, 0)
    }

    fn is_zero(&self) -> bool {
        *self == Self::zero()
    }
}

/// The golden integer a + bφ, with coefficients [a, b].
#[derive(Debug, Clone, Copy, Hash, PartialEq, Eq)]
pub struct Golden<T: Scalar> {
    pub coefficients: [T; 2],
}

impl<T: Scalar> Golden<T> {
    pub const fn new(a: T, b: T) -> Self {
        Golden {
            coefficients: [a, b],
        }
    }

    /// The image under √5 ↦ -√5, which sends φ to 1 - φ.
    pub fn conjugate(&self) -> Self {
        let [a, b] = self.coefficients;
        Self::new(a + b, -b)
    }

    /// The product of `self` and its conjugate: a² + ab - b².
    pub fn norm(&self) -> T {
        let [a, b] = self.coefficients;
        a * a + a * b - b * b
    }
}

impl<T: Scalar + Debug + Eq + Hash> GoldenRing for Golden<T> {
    fn golden(a: i8, b: i8) -> Self {
        Self::new(a.into(), b.into())
    }

    fn divide(&self, other: &Self) -> Option<Self> {
        let n = other.norm();
        if n.is_zero() {
            return None;
        }
        let [a, b] = (*self * other.conjugate()).coefficients;
        ((a % n).is_zero() && (b % n).is_zero()).then(|| Self::new(a / n, b / n))
    }
}

impl<T: Scalar> Add for Golden<T> {
    type Output = Self;
    fn add(self, other: Self) -> Self {
        let ([a, b], [c, d]) = (self.coefficients, other.coefficients);
        Self::new(a + c, b + d)
    }
}

impl<T: Scalar> Sub for Golden<T> {
    type Output = Self;
    fn sub(self, other: Self) -> Self {
        let ([a, b], [c, d]) = (self.coefficients, other.coefficients);
        Self::new(a - c, b - d)
    }
}

impl<T: Scalar> Neg for Golden<T> {
    type Output = Self;
    fn neg(self) -> Self {
        let [a, b] = self.coefficients;
        Self::new(-a, -b)
    }
}

impl<T: Scalar> Mul for Golden<T> {
    type Output = Self;
    fn mul(self, other: Self) -> Self {
        let ([a, b], [c, d]) = (self.coefficients, other.coefficients);
        // bd φ² = bd φ + bd.
        Self::new(a * c + b * d, a * d + b * c + b * d)
    }
}

/// The rule ω² = sω + t that defines a [`GoldenExtension`]. Here s = S\[0\] + S\[1\]φ
/// and t = T\[0\] + T\[1\]φ. The polynomial x² - sx - t must have no root in Q(√5).
pub trait Relation: Copy + Debug + Eq + Hash {
    const S: [i8; 2];
    const T: [i8; 2];
}

/// The element a + bω, with a and b in Z[φ], where ω² = sω + t is given by `R`.
///
/// These elements form an extension of Z[φ] of degree two, inside a quartic field that
/// contains √5. The ring of integers of every such field has this form, for a suitable
/// ω, because Z[φ] is a principal ideal domain. For a field in common use, define a
/// name such as [`Zeta15Real`].
#[derive(Debug, Clone, Copy, Hash, PartialEq, Eq)]
pub struct GoldenExtension<T: Scalar, R: Relation> {
    /// The golden integers a and b.
    pub coefficients: [Golden<T>; 2],
    relation: PhantomData<R>,
}

impl<T: Scalar + Debug + Eq + Hash, R: Relation> GoldenExtension<T, R> {
    pub const fn new(a: Golden<T>, b: Golden<T>) -> Self {
        GoldenExtension {
            coefficients: [a, b],
            relation: PhantomData,
        }
    }

    /// The element ω.
    pub fn omega() -> Self {
        Self::new(Golden::zero(), Golden::one())
    }

    fn s() -> Golden<T> {
        Golden::golden(R::S[0], R::S[1])
    }

    fn t() -> Golden<T> {
        Golden::golden(R::T[0], R::T[1])
    }

    /// The image under the automorphism that fixes Z[φ] and sends ω to s - ω.
    pub fn conjugate(&self) -> Self {
        let [a, b] = self.coefficients;
        Self::new(a + b * Self::s(), -b)
    }

    /// The product of `self` and its conjugate, a golden integer: a² + sab - tb².
    pub fn relative_norm(&self) -> Golden<T> {
        let [a, b] = self.coefficients;
        a * a + Self::s() * a * b - Self::t() * b * b
    }
}

impl<T: Scalar + Debug + Eq + Hash, R: Relation> GoldenRing for GoldenExtension<T, R> {
    fn golden(a: i8, b: i8) -> Self {
        Self::new(Golden::golden(a, b), Golden::zero())
    }

    fn divide(&self, other: &Self) -> Option<Self> {
        let n = other.relative_norm();
        let [a, b] = (*self * other.conjugate()).coefficients;
        Some(Self::new(a.divide(&n)?, b.divide(&n)?))
    }
}

impl<T: Scalar + Debug + Eq + Hash, R: Relation> Add for GoldenExtension<T, R> {
    type Output = Self;
    fn add(self, other: Self) -> Self {
        let ([a, b], [c, d]) = (self.coefficients, other.coefficients);
        Self::new(a + c, b + d)
    }
}

impl<T: Scalar + Debug + Eq + Hash, R: Relation> Sub for GoldenExtension<T, R> {
    type Output = Self;
    fn sub(self, other: Self) -> Self {
        let ([a, b], [c, d]) = (self.coefficients, other.coefficients);
        Self::new(a - c, b - d)
    }
}

impl<T: Scalar + Debug + Eq + Hash, R: Relation> Neg for GoldenExtension<T, R> {
    type Output = Self;
    fn neg(self) -> Self {
        let [a, b] = self.coefficients;
        Self::new(-a, -b)
    }
}

impl<T: Scalar + Debug + Eq + Hash, R: Relation> Mul for GoldenExtension<T, R> {
    type Output = Self;
    fn mul(self, other: Self) -> Self {
        let ([a, b], [c, d]) = (self.coefficients, other.coefficients);
        // bd ω² = bd sω + bd t.
        let bd = b * d;
        Self::new(a * c + bd * Self::t(), a * d + b * c + bd * Self::s())
    }
}

/// The rule ω² = (1 + φ)ω + 1 for [`Zeta15Real`].
#[derive(Debug, Clone, Copy, Hash, PartialEq, Eq)]
pub struct Zeta15Relation;

impl Relation for Zeta15Relation {
    const S: [i8; 2] = [1, 1];
    const T: [i8; 2] = [1, 0];
}

/// The integers of the real subfield of Q(ζ₁₅), where ζ₁₅ = exp(2πi/15). This is the
/// quartic field of discriminant 1125. As a real number, ω = φ + 2cos(4π/15).
pub type Zeta15Real<T> = GoldenExtension<T, Zeta15Relation>;
