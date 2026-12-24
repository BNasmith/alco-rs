//! Exact fields of characteristic zero: the rationals and real quadratic fields Q(√D).
//!
//! Elements use big integers, so arithmetic never overflows. Code that needs angles,
//! design parameters or other exact constants is written for any type implementing
//! [`Field`] (and [`RealField`] when it must compare numbers). Fields of higher degree
//! can be added later as further implementations of these traits.

use core::cmp::Ordering;
use core::fmt;
use core::ops::{Add, Div, Mul, Neg, Sub};
use num_bigint::BigInt;
use num_integer::Integer;
use num_traits::{One, Signed, Zero};

pub use num_rational::BigRational;

/// The rational number n / d. Panics if d is zero.
pub fn rational(n: i64, d: i64) -> BigRational {
    BigRational::new(BigInt::from(n), BigInt::from(d))
}

/// A field containing the rationals, with exact arithmetic.
///
/// The operators panic on division by zero; [`Field::inverse`] returns `None` instead.
pub trait Field:
    Clone
    + fmt::Debug
    + PartialEq
    + Add<Output = Self>
    + Sub<Output = Self>
    + Mul<Output = Self>
    + Div<Output = Self>
    + Neg<Output = Self>
{
    /// The image of a rational number.
    fn from_rational(q: BigRational) -> Self;

    /// The multiplicative inverse, or `None` for zero.
    fn inverse(&self) -> Option<Self>;

    /// The element as a rational number, if it is one.
    fn to_rational(&self) -> Option<BigRational>;

    /// The degree of the field over Q.
    fn degree() -> usize;

    fn from_integer(n: i64) -> Self {
        Self::from_rational(BigRational::from_integer(BigInt::from(n)))
    }

    fn zero() -> Self {
        Self::from_integer(0)
    }

    fn one() -> Self {
        Self::from_integer(1)
    }

    fn is_zero(&self) -> bool {
        *self == Self::zero()
    }

    /// `self` raised to a nonnegative power.
    fn pow(&self, n: u32) -> Self {
        let mut result = Self::one();
        for _ in 0..n {
            result = result * self.clone();
        }
        result
    }
}

/// A subfield of the real numbers, with exact comparison.
pub trait RealField: Field + PartialOrd {
    /// The sign: `Less` for negative numbers, `Equal` for zero, `Greater` for positive numbers.
    fn sign(&self) -> Ordering;

    /// The absolute value.
    fn abs(&self) -> Self {
        match self.sign() {
            Ordering::Less => -self.clone(),
            _ => self.clone(),
        }
    }
}

impl Field for BigRational {
    fn from_rational(q: BigRational) -> Self {
        q
    }

    fn inverse(&self) -> Option<Self> {
        if Zero::is_zero(self) {
            None
        } else {
            Some(self.recip())
        }
    }

    fn to_rational(&self) -> Option<BigRational> {
        Some(self.clone())
    }

    fn degree() -> usize {
        1
    }
}

impl RealField for BigRational {
    fn sign(&self) -> Ordering {
        self.cmp(&<BigRational as Zero>::zero())
    }
}

/// The element a + b√D of the real quadratic field Q(√D).
///
/// D is a square-free integer greater than 1, fixed in the type: `Quadratic<5>` is Q(√5),
/// `Quadratic<29>` is Q(√29). Constructors panic if D is not square-free or not greater than 1.
#[derive(Clone, PartialEq, Eq, Hash)]
pub struct Quadratic<const D: i64> {
    /// The rational part a.
    pub a: BigRational,
    /// The coefficient b of √D.
    pub b: BigRational,
}

/// Whether n > 1 has no square factor other than 1.
pub fn is_square_free(n: i64) -> bool {
    if n < 2 {
        return false;
    }
    let mut k: i64 = 2;
    while k * k <= n {
        if n % (k * k) == 0 {
            return false;
        }
        k += 1;
    }
    true
}

impl<const D: i64> Quadratic<D> {
    /// The element a + b√D.
    pub fn new(a: BigRational, b: BigRational) -> Self {
        assert!(
            is_square_free(D),
            "Quadratic<{D}>: D must be square-free and greater than 1"
        );
        Quadratic { a, b }
    }

    /// The element (a + b√D) / c for integers a, b, c, with c nonzero.
    pub fn from_ints(a: i64, b: i64, c: i64) -> Self {
        Self::new(rational(a, c), rational(b, c))
    }

    /// The element √D.
    pub fn sqrt_d() -> Self {
        Self::from_ints(0, 1, 1)
    }

    /// The image a - b√D under the nontrivial automorphism of Q(√D).
    pub fn conjugate(&self) -> Self {
        Self::new(self.a.clone(), -self.b.clone())
    }

    /// The norm (a + b√D)(a - b√D) = a² - D b², a rational number.
    pub fn norm(&self) -> BigRational {
        &self.a * &self.a - BigRational::from_integer(BigInt::from(D)) * &self.b * &self.b
    }

    /// The trace (a + b√D) + (a - b√D) = 2a, a rational number.
    pub fn trace(&self) -> BigRational {
        &self.a + &self.a
    }

    /// An approximation by a floating-point number, for display or for choosing candidates only.
    pub fn to_f64(&self) -> f64 {
        use num_traits::ToPrimitive;
        self.a.to_f64().unwrap_or(f64::NAN)
            + self.b.to_f64().unwrap_or(f64::NAN) * (D as f64).sqrt()
    }
}

impl<const D: i64> Add for Quadratic<D> {
    type Output = Self;
    fn add(self, other: Self) -> Self {
        Self::new(self.a + other.a, self.b + other.b)
    }
}

impl<const D: i64> Sub for Quadratic<D> {
    type Output = Self;
    fn sub(self, other: Self) -> Self {
        Self::new(self.a - other.a, self.b - other.b)
    }
}

impl<const D: i64> Neg for Quadratic<D> {
    type Output = Self;
    fn neg(self) -> Self {
        Self::new(-self.a, -self.b)
    }
}

impl<const D: i64> Mul for Quadratic<D> {
    type Output = Self;
    /// (a + b√D)(c + d√D) = (ac + D bd) + (ad + bc)√D.
    fn mul(self, other: Self) -> Self {
        let d = BigRational::from_integer(BigInt::from(D));
        Self::new(
            &self.a * &other.a + d * &self.b * &other.b,
            &self.a * &other.b + &self.b * &other.a,
        )
    }
}

impl<const D: i64> Div for Quadratic<D> {
    type Output = Self;
    #[allow(clippy::suspicious_arithmetic_impl)]
    fn div(self, other: Self) -> Self {
        self * other.inverse().expect("division by zero in Q(√D)")
    }
}

impl<const D: i64> Field for Quadratic<D> {
    fn from_rational(q: BigRational) -> Self {
        Self::new(q, <BigRational as Zero>::zero())
    }

    /// 1 / (a + b√D) = (a - b√D) / (a² - D b²). The norm is nonzero for nonzero elements
    /// because D is not a square.
    fn inverse(&self) -> Option<Self> {
        let n = self.norm();
        if Zero::is_zero(&n) {
            return None;
        }
        Some(Self::new(&self.a / &n, -(&self.b / &n)))
    }

    fn to_rational(&self) -> Option<BigRational> {
        if Zero::is_zero(&self.b) {
            Some(self.a.clone())
        } else {
            None
        }
    }

    fn degree() -> usize {
        2
    }
}

impl<const D: i64> RealField for Quadratic<D> {
    /// The sign of a + b√D, computed exactly. If a and b have the same sign, that is the
    /// answer. Otherwise compare a² with D b²: the term with the larger square wins.
    fn sign(&self) -> Ordering {
        let sa = self.a.cmp(&<BigRational as Zero>::zero());
        let sb = self.b.cmp(&<BigRational as Zero>::zero());
        if sb == Ordering::Equal {
            return sa;
        }
        if sa == Ordering::Equal || sa == sb {
            return sb;
        }
        // a and b have opposite signs: a + b√D has the sign of a exactly when a² > D b².
        let d = BigRational::from_integer(BigInt::from(D));
        match (&self.a * &self.a).cmp(&(d * &self.b * &self.b)) {
            Ordering::Greater => sa,
            Ordering::Less => sb,
            Ordering::Equal => unreachable!("D is not a square"),
        }
    }
}

impl<const D: i64> PartialOrd for Quadratic<D> {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}

impl<const D: i64> Ord for Quadratic<D> {
    fn cmp(&self, other: &Self) -> Ordering {
        (self.clone() - other.clone()).sign()
    }
}

impl<const D: i64> fmt::Debug for Quadratic<D> {
    fn fmt(&self, f: &mut fmt::Formatter) -> fmt::Result {
        write!(f, "{}", self)
    }
}

impl<const D: i64> fmt::Display for Quadratic<D> {
    /// Written as `a + b√D` over a common denominator, for example `(-1 + √29)/2`.
    fn fmt(&self, f: &mut fmt::Formatter) -> fmt::Result {
        let den = self.a.denom().lcm(self.b.denom());
        let a = self.a.numer() * (&den / self.a.denom());
        let b = self.b.numer() * (&den / self.b.denom());
        let mut s = String::new();
        if !a.is_zero() || b.is_zero() {
            s.push_str(&a.to_string());
        }
        if !b.is_zero() {
            let sign = if b.is_negative() {
                "-"
            } else if s.is_empty() {
                ""
            } else {
                "+"
            };
            let size = b.abs();
            let coefficient = if size.is_one() {
                String::new()
            } else {
                size.to_string()
            };
            if s.is_empty() {
                s = format!("{sign}{coefficient}√{D}");
            } else {
                s = format!("{s} {sign} {coefficient}√{D}");
            }
        }
        if den.is_one() {
            write!(f, "{s}")
        } else if b.is_zero() {
            write!(f, "{s}/{den}")
        } else {
            write!(f, "({s})/{den}")
        }
    }
}
