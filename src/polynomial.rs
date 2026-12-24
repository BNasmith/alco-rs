//! Polynomials in one variable with coefficients in an exact field.

use crate::field::Field;
use core::fmt;
use core::ops::{Add, Mul, Neg, Sub};

/// A polynomial c_0 + c_1 x + ... + c_n x^n, stored with the constant term first.
///
/// The coefficient list never ends in a zero, so the zero polynomial has no coefficients
/// and two polynomials are equal exactly when their lists are equal.
#[derive(Clone, PartialEq)]
pub struct Polynomial<F: Field> {
    coefficients: Vec<F>,
}

impl<F: Field> Polynomial<F> {
    /// The polynomial with the given coefficients, constant term first.
    pub fn new(mut coefficients: Vec<F>) -> Self {
        while coefficients.last().is_some_and(|c| c.is_zero()) {
            coefficients.pop();
        }
        Polynomial { coefficients }
    }

    pub fn zero() -> Self {
        Polynomial {
            coefficients: Vec::new(),
        }
    }

    /// The constant polynomial c.
    pub fn constant(c: F) -> Self {
        Self::new(vec![c])
    }

    /// The polynomial x.
    pub fn x() -> Self {
        Self::new(vec![F::zero(), F::one()])
    }

    /// The coefficients, constant term first, without trailing zeros.
    pub fn coefficients(&self) -> &[F] {
        &self.coefficients
    }

    /// The coefficient of x^k (zero beyond the degree).
    pub fn coefficient(&self, k: usize) -> F {
        self.coefficients.get(k).cloned().unwrap_or_else(F::zero)
    }

    /// The degree, or `None` for the zero polynomial.
    pub fn degree(&self) -> Option<usize> {
        self.coefficients.len().checked_sub(1)
    }

    pub fn is_zero(&self) -> bool {
        self.coefficients.is_empty()
    }

    /// The value at x, by Horner's rule.
    pub fn evaluate(&self, x: &F) -> F {
        let mut value = F::zero();
        for c in self.coefficients.iter().rev() {
            value = value * x.clone() + c.clone();
        }
        value
    }

    /// The polynomial p(q(x)).
    pub fn compose(&self, q: &Self) -> Self {
        let mut result = Self::zero();
        for c in self.coefficients.iter().rev() {
            result = result * q.clone() + Self::constant(c.clone());
        }
        result
    }

    /// Every coefficient multiplied by c.
    pub fn scale(&self, c: &F) -> Self {
        Self::new(
            self.coefficients
                .iter()
                .map(|a| a.clone() * c.clone())
                .collect(),
        )
    }
}

impl<F: Field> Add for Polynomial<F> {
    type Output = Self;
    fn add(self, other: Self) -> Self {
        let n = self.coefficients.len().max(other.coefficients.len());
        Self::new(
            (0..n)
                .map(|k| self.coefficient(k) + other.coefficient(k))
                .collect(),
        )
    }
}

impl<F: Field> Neg for Polynomial<F> {
    type Output = Self;
    fn neg(self) -> Self {
        Self::new(self.coefficients.into_iter().map(|c| -c).collect())
    }
}

impl<F: Field> Sub for Polynomial<F> {
    type Output = Self;
    fn sub(self, other: Self) -> Self {
        self + (-other)
    }
}

impl<F: Field> Mul for Polynomial<F> {
    type Output = Self;
    fn mul(self, other: Self) -> Self {
        if self.is_zero() || other.is_zero() {
            return Self::zero();
        }
        let mut c = vec![F::zero(); self.coefficients.len() + other.coefficients.len() - 1];
        for (i, a) in self.coefficients.iter().enumerate() {
            for (j, b) in other.coefficients.iter().enumerate() {
                c[i + j] = c[i + j].clone() + a.clone() * b.clone();
            }
        }
        Self::new(c)
    }
}

impl<F: Field + fmt::Display> fmt::Display for Polynomial<F> {
    /// Written with the highest power first, for example `3/2*x^2 - 1/2`.
    fn fmt(&self, f: &mut fmt::Formatter) -> fmt::Result {
        if self.is_zero() {
            return write!(f, "0");
        }
        let mut terms = Vec::new();
        for (k, c) in self.coefficients.iter().enumerate().rev() {
            if c.is_zero() {
                continue;
            }
            let monomial = match k {
                0 => String::new(),
                1 => "x".to_string(),
                _ => format!("x^{k}"),
            };
            terms.push(if k == 0 {
                format!("{c}")
            } else if *c == F::one() {
                monomial
            } else {
                format!("{c}*{monomial}")
            });
        }
        write!(f, "{}", terms.join(" + "))
    }
}

impl<F: Field + fmt::Display> fmt::Debug for Polynomial<F> {
    fn fmt(&self, f: &mut fmt::Formatter) -> fmt::Result {
        write!(f, "{self}")
    }
}
