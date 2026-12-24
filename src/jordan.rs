//! Simple Euclidean Jordan algebras given by structure constants.
//!
//! This is a port of the Jordan-algebra constructions of the GAP package ALCO
//! (`SimpleEuclideanJordanAlgebra`, `HermitianSimpleJordanAlgebra`, `JordanSpinFactor`), with
//! the same bases, so that coefficients can be compared with ALCO directly:
//!
//! - **Rank 2, degree d:** the spin factor of dimension d + 2, with basis e_0 (the identity)
//!   and e_1, ..., e_{d+1}, where e_i e_j = G_ij e_0 for a symmetric matrix G (the identity
//!   matrix by default).
//! - **Rank r ≥ 3, degree d ∈ {1, 2, 4, 8}:** Hermitian r × r matrices over R, C, H or O with
//!   the product A ∘ B = (AB + BA)/2. The basis is the r diagonal matrix units, followed, for
//!   each pair i < j in lexicographic order, by the matrices with a basis element x of the
//!   composition algebra in position (i, j) and its conjugate in position (j, i).
//!
//! Elements are coefficient vectors over any exact [`Field`]. The integer Albert algebra in
//! [`crate::albert`] uses other coordinates and is meant for fast searches; this module is
//! meant for exact computations that follow ALCO.

use crate::field::{BigRational, Field};
use crate::polynomial::Polynomial;

/// A composition algebra over Q (R, C, H or O) with a fixed basis, as in GAP and ALCO.
///
/// `table[i][j] = (sign, k)` means b_i b_j = sign · b_k.
#[derive(Clone, Debug)]
pub struct CompositionAlgebra {
    pub dimension: usize,
    /// The position of the identity in the basis.
    pub unit: usize,
    pub table: Vec<Vec<(i8, usize)>>,
}

impl CompositionAlgebra {
    /// The real numbers, with basis [1].
    pub fn real() -> Self {
        CompositionAlgebra {
            dimension: 1,
            unit: 0,
            table: vec![vec![(1, 0)]],
        }
    }

    /// The complex numbers, with basis [1, i] (ALCO uses `Basis(CF(4), [1, E(4)])`).
    pub fn complex() -> Self {
        CompositionAlgebra {
            dimension: 2,
            unit: 0,
            table: vec![vec![(1, 0), (1, 1)], vec![(1, 1), (-1, 0)]],
        }
    }

    /// The quaternions, with basis [e, i, j, k] as in GAP's `QuaternionAlgebra(Rationals)`:
    /// i² = j² = k² = -1 and ij = k.
    pub fn quaternion() -> Self {
        Self::from_signed_table(
            4,
            0,
            &[[1, 2, 3, 4], [2, -1, 4, -3], [3, -4, -1, 2], [4, 3, -2, -1]],
        )
    }

    /// The octonions, with basis [e1, ..., e8] as in ALCO's `OctonionAlgebra(Rationals)`.
    /// The identity is e8.
    pub fn octonion() -> Self {
        Self::from_signed_table(
            8,
            7,
            &[
                [-8, 4, 7, -2, 6, -5, -3, 1],
                [-4, -8, 5, 1, -3, 7, -6, 2],
                [-7, -5, -8, 6, 2, -4, 1, 3],
                [2, -1, -6, -8, 7, 3, -5, 4],
                [-6, 3, -2, -7, -8, 1, 4, 5],
                [5, -7, 4, -3, -1, -8, 2, 6],
                [3, 6, -1, 5, -4, -2, -8, 7],
                [1, 2, 3, 4, 5, 6, 7, 8],
            ],
        )
    }

    /// A table given as in GAP: entry ±k means b_i b_j = ±b_k, counting from 1.
    fn from_signed_table<const N: usize>(dimension: usize, unit: usize, t: &[[i8; N]]) -> Self {
        let table = t
            .iter()
            .map(|row| {
                row.iter()
                    .map(|&s| (s.signum(), (s.unsigned_abs() - 1) as usize))
                    .collect()
            })
            .collect();
        CompositionAlgebra {
            dimension,
            unit,
            table,
        }
    }

    /// The product of two elements given by coefficients.
    fn multiply<F: Field>(&self, x: &[F], y: &[F]) -> Vec<F> {
        let mut z = vec![F::zero(); self.dimension];
        for (i, a) in x.iter().enumerate() {
            if a.is_zero() {
                continue;
            }
            for (j, b) in y.iter().enumerate() {
                if b.is_zero() {
                    continue;
                }
                let (sign, k) = self.table[i][j];
                let term = a.clone() * b.clone();
                z[k] = if sign > 0 {
                    z[k].clone() + term
                } else {
                    z[k].clone() - term
                };
            }
        }
        z
    }

    /// The conjugate: the identity coefficient is kept and the others change sign.
    fn conjugate<F: Field>(&self, x: &[F]) -> Vec<F> {
        x.iter()
            .enumerate()
            .map(|(i, a)| {
                if i == self.unit {
                    a.clone()
                } else {
                    -a.clone()
                }
            })
            .collect()
    }
}

/// A Euclidean Jordan algebra with a basis b_0, ..., b_{n-1} and structure constants in F.
#[derive(Clone, Debug)]
pub struct JordanAlgebra<F: Field> {
    /// The rank: the number of idempotents in a Jordan frame.
    pub rank: usize,
    /// The degree: the dimension of each off-diagonal Peirce space.
    pub degree: usize,
    dimension: usize,
    /// `products[i * n + j]` holds the coefficients of b_i b_j.
    products: Vec<Vec<F>>,
    one: Vec<F>,
    basis_traces: Vec<F>,
}

impl<F: Field> JordanAlgebra<F> {
    /// The simple Euclidean Jordan algebra of the given rank and degree, with ALCO's basis.
    ///
    /// Rank 2 gives the spin factor with the identity Gram matrix, for any degree d ≥ 1. Rank
    /// r ≥ 3 needs degree 1, 2, 4 or 8, and degree 8 needs rank 3. Returns `None` otherwise.
    pub fn simple_euclidean(rank: usize, degree: usize) -> Option<Self> {
        if rank < 2 || degree < 1 {
            return None;
        }
        if rank == 2 {
            let gram = (0..=degree)
                .map(|i| {
                    (0..=degree)
                        .map(|j| if i == j { F::one() } else { F::zero() })
                        .collect()
                })
                .collect();
            return Some(Self::spin_factor(gram));
        }
        let composition = match degree {
            1 => CompositionAlgebra::real(),
            2 => CompositionAlgebra::complex(),
            4 => CompositionAlgebra::quaternion(),
            8 if rank == 3 => CompositionAlgebra::octonion(),
            _ => return None,
        };
        Some(Self::hermitian(rank, &composition))
    }

    /// The spin factor with basis e_0, ..., e_{d+1}: e_0 is the identity and e_i e_j = G_ij e_0
    /// for 1 ≤ i, j ≤ d + 1, where G is the given symmetric (d+1) × (d+1) matrix.
    pub fn spin_factor(gram: Vec<Vec<F>>) -> Self {
        let n = gram.len() + 1;
        let mut products = vec![vec![F::zero(); n]; n * n];
        for i in 0..n {
            for j in 0..n {
                let z = &mut products[i * n + j];
                if i == 0 {
                    z[j] = F::one();
                } else if j == 0 {
                    z[i] = F::one();
                } else {
                    z[0] = gram[i - 1][j - 1].clone();
                }
            }
        }
        let mut one = vec![F::zero(); n];
        one[0] = F::one();
        Self::from_products(2, n - 2, products, one)
    }

    /// Hermitian matrices of size `rank` over a composition algebra, with A ∘ B = (AB + BA)/2.
    pub fn hermitian(rank: usize, c: &CompositionAlgebra) -> Self {
        let d = c.dimension;
        let pairs: Vec<(usize, usize)> = (0..rank)
            .flat_map(|i| (i + 1..rank).map(move |j| (i, j)))
            .collect();
        let n = rank + pairs.len() * d;
        // A matrix is a rank × rank array of composition-algebra elements.
        type Matrix<F> = Vec<Vec<Vec<F>>>;
        let zero_matrix = || -> Matrix<F> { vec![vec![vec![F::zero(); d]; rank]; rank] };
        let unit = |k: usize| -> Vec<F> {
            (0..d)
                .map(|i| if i == k { F::one() } else { F::zero() })
                .collect()
        };
        // The basis matrices, in ALCO's order.
        let mut basis: Vec<Matrix<F>> = Vec::with_capacity(n);
        for i in 0..rank {
            let mut m = zero_matrix();
            m[i][i] = unit(c.unit);
            basis.push(m);
        }
        for &(i, j) in &pairs {
            for k in 0..d {
                let mut m = zero_matrix();
                m[i][j] = unit(k);
                m[j][i] = c.conjugate(&unit(k));
                basis.push(m);
            }
        }
        let matrix_product = |a: &Matrix<F>, b: &Matrix<F>| -> Matrix<F> {
            let mut p = zero_matrix();
            for i in 0..rank {
                for k in 0..rank {
                    for j in 0..rank {
                        let t = c.multiply(&a[i][j], &b[j][k]);
                        for (s, v) in p[i][k].iter_mut().zip(t) {
                            *s = s.clone() + v;
                        }
                    }
                }
            }
            p
        };
        // Coordinates of a Hermitian matrix: the real parts of the diagonal entries, then the
        // entries above the diagonal.
        let coordinates = |m: &Matrix<F>| -> Vec<F> {
            let mut v: Vec<F> = (0..rank).map(|i| m[i][i][c.unit].clone()).collect();
            for &(i, j) in &pairs {
                v.extend(m[i][j].iter().cloned());
            }
            v
        };
        let half = F::from_rational(BigRational::new(1.into(), 2.into()));
        let mut products = Vec::with_capacity(n * n);
        for a in &basis {
            for b in &basis {
                let ab = coordinates(&matrix_product(a, b));
                let ba = coordinates(&matrix_product(b, a));
                products.push(
                    ab.into_iter()
                        .zip(ba)
                        .map(|(x, y)| (x + y) * half.clone())
                        .collect(),
                );
            }
        }
        let one = (0..n)
            .map(|i| if i < rank { F::one() } else { F::zero() })
            .collect();
        Self::from_products(rank, d, products, one)
    }

    /// Fill in the basis traces, tr(b_i) = (rank / dimension) · trace of multiplication by b_i.
    fn from_products(rank: usize, degree: usize, products: Vec<Vec<F>>, one: Vec<F>) -> Self {
        let n = one.len();
        let ratio = F::from_integer(rank as i64) / F::from_integer(n as i64);
        let basis_traces = (0..n)
            .map(|i| {
                (0..n).fold(F::zero(), |s, k| s + products[i * n + k][k].clone()) * ratio.clone()
            })
            .collect();
        JordanAlgebra {
            rank,
            degree,
            dimension: n,
            products,
            one,
            basis_traces,
        }
    }

    pub fn dimension(&self) -> usize {
        self.dimension
    }

    /// The coefficients of b_i b_j.
    pub fn basis_product(&self, i: usize, j: usize) -> &[F] {
        &self.products[i * self.dimension + j]
    }

    /// The basis vector b_i.
    pub fn basis_vector(&self, i: usize) -> Vec<F> {
        (0..self.dimension)
            .map(|k| if k == i { F::one() } else { F::zero() })
            .collect()
    }

    /// The identity element.
    pub fn one(&self) -> Vec<F> {
        self.one.clone()
    }

    /// The traces of the basis vectors (each primitive idempotent has trace 1).
    pub fn basis_traces(&self) -> &[F] {
        &self.basis_traces
    }

    /// The Jordan product x ∘ y.
    pub fn multiply(&self, x: &[F], y: &[F]) -> Vec<F> {
        let n = self.dimension;
        let mut z = vec![F::zero(); n];
        for (i, a) in x.iter().enumerate() {
            if a.is_zero() {
                continue;
            }
            for (j, b) in y.iter().enumerate() {
                if b.is_zero() {
                    continue;
                }
                let ab = a.clone() * b.clone();
                for (s, c) in z.iter_mut().zip(&self.products[i * n + j]) {
                    if !c.is_zero() {
                        *s = s.clone() + ab.clone() * c.clone();
                    }
                }
            }
        }
        z
    }

    /// The power x^k, with x^0 the identity. Jordan algebras are power-associative.
    pub fn power(&self, x: &[F], k: usize) -> Vec<F> {
        (0..k).fold(self.one(), |p, _| self.multiply(x, &p))
    }

    /// The trace, a linear form with tr(1) = rank.
    pub fn trace(&self, x: &[F]) -> F {
        x.iter()
            .zip(&self.basis_traces)
            .fold(F::zero(), |s, (a, t)| s + a.clone() * t.clone())
    }

    /// The Gram matrix of the trace form, tr(b_i ∘ b_j).
    pub fn gram_matrix(&self) -> Vec<Vec<F>> {
        let n = self.dimension;
        (0..n)
            .map(|i| {
                (0..n)
                    .map(|j| self.trace(self.basis_product(i, j)))
                    .collect()
            })
            .collect()
    }

    /// The generic minimal polynomial of x, of degree equal to the rank and monic, computed
    /// from the traces of the powers of x by Newton's identities (as in ALCO).
    pub fn generic_minimal_polynomial(&self, x: &[F]) -> Polynomial<F> {
        let r = self.rank;
        // s[k] = -tr(x^(k+1)); c[k] is the coefficient of t^(r-k-1).
        let mut s = Vec::with_capacity(r);
        let mut c: Vec<F> = Vec::with_capacity(r);
        let mut power = self.one();
        for k in 1..=r {
            power = self.multiply(x, &power);
            s.push(-self.trace(&power));
            let mut value = s[k - 1].clone();
            for j in 1..k {
                value = value + s[k - j - 1].clone() * c[j - 1].clone();
            }
            c.push(value / F::from_integer(k as i64));
        }
        let mut coefficients: Vec<F> = c.into_iter().rev().collect();
        coefficients.push(F::one());
        Polynomial::new(coefficients)
    }

    /// The determinant, (-1)^rank times the constant term of the generic minimal polynomial.
    pub fn determinant(&self, x: &[F]) -> F {
        let c0 = self.generic_minimal_polynomial(x).coefficient(0);
        if self.rank % 2 == 0 {
            c0
        } else {
            -c0
        }
    }

    /// The adjugate x^#, with x ∘ x^# = det(x) · 1. It is (-1)^(rank+1) q(x), where q is the
    /// generic minimal polynomial with its constant term removed and divided by t.
    pub fn adjugate(&self, x: &[F]) -> Vec<F> {
        let p = self.generic_minimal_polynomial(x);
        let mut sum = vec![F::zero(); self.dimension];
        for (k, c) in p.coefficients().iter().enumerate().skip(1) {
            let term = self.power(x, k - 1);
            for (s, t) in sum.iter_mut().zip(term) {
                *s = s.clone() + c.clone() * t;
            }
        }
        if self.rank % 2 == 1 {
            sum
        } else {
            sum.into_iter().map(|a| -a).collect()
        }
    }
}
