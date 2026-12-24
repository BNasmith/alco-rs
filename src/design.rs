//! Designs in spheres and projective spaces described by their angle sets.
//!
//! A port of the design tools of the GAP package ALCO (`JordanDesignByAngleSet` and the
//! attributes computed from it). A design is given by the rank and degree of the space (as in
//! [`crate::jacobi`]), its angle set A (the values of tr(a ∘ b) between distinct points, each
//! in [0, 1)), and optionally its cardinality v. Angles may be irrational: they live in any
//! exact real field, such as Q or Q(√D).
//!
//! The main tool is the normalized annihilator F(x) = ∏_{a ∈ A} (x - a)/(1 - a), written in the
//! basis of zonal polynomials Q_0, ..., Q_s (s = |A|). Its coefficients f_0, ..., f_s are the
//! normalized indicator coefficients. When all of them are positive, v ≥ 1/f_0 (the special
//! bound), and a set attaining the bound is a design whose strength can be read off the f_k.
//!
//! Unlike ALCO, a cardinality can be given even when the special bound does not exist.

use crate::field::{BigRational, RealField};
use crate::jacobi::q_polynomial;
use crate::linalg::solve;
use crate::polynomial::Polynomial;
use core::cmp::Ordering;

/// The zonal polynomial Q_k (ε = 0) of the space, with coefficients mapped into F.
fn q_in<F: RealField>(k: usize, rank: usize, degree: usize) -> Polynomial<F> {
    let q = q_polynomial(k, 0, rank as u32, degree as u32);
    Polynomial::new(
        q.coefficients()
            .iter()
            .cloned()
            .map(F::from_rational)
            .collect(),
    )
}

/// The coefficients c_0, ..., c_n of a polynomial p of degree at most n in the basis Q_0, ..., Q_n,
/// by back-substitution from the top degree (Q_k has degree exactly k).
fn in_zonal_basis<F: RealField>(p: &Polynomial<F>, n: usize, rank: usize, degree: usize) -> Vec<F> {
    let mut rest = p.clone();
    let mut c = vec![F::zero(); n + 1];
    for k in (0..=n).rev() {
        let q = q_in::<F>(k, rank, degree);
        let ck = rest.coefficient(k) / q.coefficient(k);
        rest = rest - q.scale(&ck);
        c[k] = ck;
    }
    assert!(rest.is_zero(), "polynomial of degree above {n}");
    c
}

/// The connection coefficients up to s: row k holds the coefficients of x^k in the basis
/// Q_0, ..., Q_s (ALCO's `JordanDesignConnectionCoefficients(D)(s)`).
pub fn connection_coefficients(s: usize, rank: usize, degree: usize) -> Vec<Vec<BigRational>> {
    (0..=s)
        .map(|k| {
            let mut monomial = vec![BigRational::from_integer(0.into()); k + 1];
            monomial[k] = BigRational::from_integer(1.into());
            in_zonal_basis(&Polynomial::new(monomial), s, rank, degree)
        })
        .collect()
}

/// A set of points in a sphere or projective space, described by its angle set and,
/// optionally, its cardinality.
#[derive(Clone, Debug)]
pub struct Design<F: RealField> {
    pub rank: usize,
    pub degree: usize,
    angles: Vec<F>,
    cardinality: Option<u64>,
}

impl<F: RealField> Design<F> {
    /// A design with the given angle set, which is sorted and freed of repeats.
    ///
    /// Returns `None` unless rank ≥ 2, degree ≥ 1, rank > 2 only with degree 1, 2, 4 or 8,
    /// degree 8 only with rank ≤ 3, the angle set is nonempty, and every angle lies in [0, 1).
    pub fn new(rank: usize, degree: usize, angles: Vec<F>) -> Option<Self> {
        if rank < 2 || degree < 1 || angles.is_empty() {
            return None;
        }
        if rank > 2 && ![1, 2, 4, 8].contains(&degree) || (degree == 8 && rank > 3) {
            return None;
        }
        if angles
            .iter()
            .any(|a| a.sign() == Ordering::Less || *a >= F::one())
        {
            return None;
        }
        let mut angles = angles;
        angles.sort_by(|a, b| a.partial_cmp(b).unwrap());
        angles.dedup();
        Some(Design {
            rank,
            degree,
            angles,
            cardinality: None,
        })
    }

    /// The same design with a given number of points.
    pub fn with_cardinality(mut self, v: u64) -> Self {
        self.cardinality = Some(v);
        self
    }

    /// The angle set, in increasing order.
    pub fn angles(&self) -> &[F] {
        &self.angles
    }

    /// The number s of angles.
    pub fn degree_of_set(&self) -> usize {
        self.angles.len()
    }

    pub fn cardinality(&self) -> Option<u64> {
        self.cardinality
    }

    /// Whether 0 is an angle, that is, whether the set contains orthogonal points.
    pub fn has_orthogonal_points(&self) -> bool {
        self.angles[0].is_zero()
    }

    /// F(x) = ∏ (x - a)/(1 - a) over the angles a, which is 1 at x = 1 and 0 at each angle.
    pub fn normalized_annihilator(&self) -> Polynomial<F> {
        self.angles
            .iter()
            .fold(Polynomial::constant(F::one()), |p, a| {
                let factor = Polynomial::new(vec![-a.clone(), F::one()])
                    .scale(&(F::one() / (F::one() - a.clone())));
                p * factor
            })
    }

    /// The coefficients f_0, ..., f_s of the normalized annihilator in the basis Q_0, ..., Q_s.
    pub fn normalized_indicator_coefficients(&self) -> Vec<F> {
        in_zonal_basis(
            &self.normalized_annihilator(),
            self.angles.len(),
            self.rank,
            self.degree,
        )
    }

    /// Whether every normalized indicator coefficient is positive.
    pub fn has_positive_indicator_coefficients(&self) -> bool {
        self.normalized_indicator_coefficients()
            .iter()
            .all(|f| f.sign() == Ordering::Greater)
    }

    /// The special bound 1/f_0 on the number of points, which holds when all the normalized
    /// indicator coefficients are positive; `None` otherwise.
    pub fn special_bound(&self) -> Option<F> {
        if !self.has_positive_indicator_coefficients() {
            return None;
        }
        Some(F::one() / self.normalized_indicator_coefficients()[0].clone())
    }

    /// v · F(x), for a design with a cardinality.
    pub fn annihilator(&self) -> Option<Polynomial<F>> {
        let v = F::from_integer(self.cardinality? as i64);
        Some(self.normalized_annihilator().scale(&v))
    }

    /// v · f_k for k = 0, ..., s, for a design with a cardinality.
    pub fn indicator_coefficients(&self) -> Option<Vec<F>> {
        let v = F::from_integer(self.cardinality? as i64);
        Some(
            self.normalized_indicator_coefficients()
                .into_iter()
                .map(|f| f * v.clone())
                .collect(),
        )
    }

    /// Whether the cardinality equals the special bound.
    pub fn is_special_bound_design(&self) -> bool {
        match (self.cardinality, self.special_bound()) {
            (Some(v), Some(b)) => b == F::from_integer(v as i64),
            _ => false,
        }
    }

    /// The strength t of a design attaining the special bound: t = s + i for the largest
    /// i ≤ s with v · f_i = 1. `None` for other sets, as in ALCO.
    pub fn strength(&self) -> Option<usize> {
        if !self.is_special_bound_design() {
            return None;
        }
        let s = self.angles.len();
        let coefficients = self.indicator_coefficients()?;
        (0..=s)
            .filter(|&i| coefficients[i] == F::one())
            .map(|i| s + i)
            .max()
    }

    /// Whether the design attains the special bound and t = 2s - ε, where ε = 1 if 0 is an angle.
    pub fn is_tight(&self) -> bool {
        let e = usize::from(self.has_orthogonal_points());
        self.strength() == Some(2 * self.angles.len() - e)
    }

    /// Whether the design attains the special bound and t ≥ 2s - 2, so that its angles define
    /// a Q-polynomial association scheme.
    pub fn is_association_scheme(&self) -> bool {
        self.strength()
            .is_some_and(|t| t + 2 >= 2 * self.angles.len())
    }

    /// Whether the design attains the special bound, so that the number of points at each angle
    /// from a given point is the same for every point (ALCO's regular scheme category).
    pub fn is_regular_scheme(&self) -> bool {
        self.is_special_bound_design()
    }

    /// The subdegrees n_a, the number of points at angle a from a given point, in the order of
    /// the angles. They solve Σ_a n_a a^i = v · E[x^i] - 1 for i < s, where E[x^i] is the first
    /// connection coefficient of x^i. `None` unless the design is a regular scheme.
    pub fn subdegrees(&self) -> Option<Vec<F>> {
        if !self.is_regular_scheme() {
            return None;
        }
        let s = self.angles.len();
        let v = F::from_integer(self.cardinality? as i64);
        let f = connection_coefficients(s, self.rank, self.degree);
        let matrix: Vec<Vec<F>> = (0..s)
            .map(|i| self.angles.iter().map(|a| a.pow(i as u32)).collect())
            .collect();
        let rhs: Vec<F> = (0..s)
            .map(|i| v.clone() * F::from_rational(f[i][0].clone()) - F::one())
            .collect();
        solve(&matrix, &rhs)
    }
}

/// The association-scheme data of a design, following ALCO's conventions.
///
/// The relations are numbered 0, ..., s - 1 for the angles in increasing order, and s for the
/// identity relation (angle 1). The primitive idempotents are numbered E_1, ..., E_s, E_0: the
/// last one is E_0 = J/v. For k < s, E_k is built from the zonal polynomial Q_k, and E_s is
/// what remains of the identity. Unlike ALCO, this also works for a single angle and for
/// irrational angles.
impl<F: RealField> Design<F> {
    /// The intersection numbers: `p[k][i][j]` is the number of points z with (x, z) in relation
    /// i and (z, y) in relation j, for any x, y in relation k. `None` unless the design is an
    /// association scheme.
    ///
    /// For an angle γ, the p^γ_{ab} with a, b angles solve the s² equations
    /// Σ_{a,b} a^i b^j p^γ_{ab} = v · F_{ij}(γ) - γ^i - γ^j (0 ≤ i, j < s), where
    /// F_{ij} = Σ_k f_{ik} f_{jk} Q_k is the product x^i x^j averaged over the space, written
    /// with the connection coefficients f.
    pub fn intersection_numbers(&self) -> Option<Vec<Vec<Vec<F>>>> {
        if !self.is_association_scheme() {
            return None;
        }
        let s = self.angles.len();
        let v = F::from_integer(self.cardinality? as i64);
        let f = connection_coefficients(s - 1, self.rank, self.degree);
        let q: Vec<Polynomial<F>> = (0..s)
            .map(|k| q_in::<F>(k, self.rank, self.degree))
            .collect();
        // Row (i, j) and column (a, b) of the system: a^i b^j.
        let mut matrix = Vec::with_capacity(s * s);
        for i in 0..s {
            for j in 0..s {
                let mut row = Vec::with_capacity(s * s);
                for a in &self.angles {
                    for b in &self.angles {
                        row.push(a.pow(i as u32) * b.pow(j as u32));
                    }
                }
                matrix.push(row);
            }
        }
        let mut result = Vec::with_capacity(s + 1);
        for (k, gamma) in self.angles.iter().enumerate() {
            let mut rhs = Vec::with_capacity(s * s);
            for i in 0..s {
                for j in 0..s {
                    let convolution = (0..=i.min(j)).fold(F::zero(), |sum, l| {
                        let c = F::from_rational(f[i][l].clone() * f[j][l].clone());
                        sum + c * q[l].evaluate(gamma)
                    });
                    rhs.push(v.clone() * convolution - gamma.pow(i as u32) - gamma.pow(j as u32));
                }
            }
            let solution = solve(&matrix, &rhs)?;
            let mut p = vec![vec![F::zero(); s + 1]; s + 1];
            for a in 0..s {
                for b in 0..s {
                    p[a][b] = solution[a * s + b].clone();
                }
            }
            // A point at angle γ from x is reached by one step of relation k and one of the identity.
            p[k][s] = F::one();
            p[s][k] = F::one();
            result.push(p);
        }
        // For the identity relation, p^0_{ij} is the valency of i when i = j, and 0 otherwise.
        let mut identity = vec![vec![F::zero(); s + 1]; s + 1];
        for (i, n) in self.subdegrees()?.into_iter().enumerate() {
            identity[i][i] = n;
        }
        identity[s][s] = F::one();
        result.push(identity);
        Some(result)
    }

    /// The reduced adjacency matrices B_i, with (B_i)_{jk} = p^k_{ij}. They multiply as the
    /// adjacency matrices of the scheme do.
    pub fn reduced_adjacency_matrices(&self) -> Option<Vec<Vec<Vec<F>>>> {
        let p = self.intersection_numbers()?;
        let n = p.len();
        Some(
            (0..n)
                .map(|i| {
                    (0..n)
                        .map(|j| (0..n).map(|k| p[k][i][j].clone()).collect())
                        .collect()
                })
                .collect(),
        )
    }

    /// Row j holds the coefficients of the idempotent E_j (in the order E_1, ..., E_s, E_0) in
    /// the basis of adjacency matrices A_0, ..., A_{s-1}, A_s = I.
    fn idempotent_coefficients(&self) -> Option<Vec<Vec<F>>> {
        if !self.is_association_scheme() {
            return None;
        }
        let s = self.angles.len();
        let v = F::from_integer(self.cardinality? as i64);
        let mut rows = Vec::with_capacity(s + 1);
        // E_i = (Σ_a Q_i(a) A_a + Q_i(1) I) / v for 1 ≤ i < s.
        for i in 1..s {
            let q = q_in::<F>(i, self.rank, self.degree);
            let mut row: Vec<F> = self
                .angles
                .iter()
                .map(|a| q.evaluate(a) / v.clone())
                .collect();
            row.push(q.evaluate(&F::one()) / v.clone());
            rows.push(row);
        }
        // E_0 = J / v, and E_s = I - E_0 - (E_1 + ... + E_{s-1}).
        let e0 = vec![F::one() / v.clone(); s + 1];
        let mut es: Vec<F> = (0..=s)
            .map(|i| if i == s { F::one() } else { F::zero() })
            .collect();
        for row in rows.iter().chain(std::iter::once(&e0)) {
            for (x, y) in es.iter_mut().zip(row) {
                *x = x.clone() - y.clone();
            }
        }
        rows.push(es);
        rows.push(e0);
        Some(rows)
    }

    /// The first eigenmatrix P: `P[i][j]` is the eigenvalue of A_i on the image of E_j.
    pub fn first_eigenmatrix(&self) -> Option<Vec<Vec<F>>> {
        // A_i = Σ_j P_ij E_j, so P is the inverse of the coefficient matrix of the E_j.
        crate::linalg::inverse(&self.idempotent_coefficients()?)
    }

    /// The second eigenmatrix Q: v E_j = Σ_i Q_ji A_i (rows in the order E_1, ..., E_s, E_0).
    pub fn second_eigenmatrix(&self) -> Option<Vec<Vec<F>>> {
        let v = F::from_integer(self.cardinality? as i64);
        let c = self.idempotent_coefficients()?;
        Some(
            c.into_iter()
                .map(|row| row.into_iter().map(|x| x * v.clone()).collect())
                .collect(),
        )
    }

    /// The ranks of E_1, ..., E_s, E_0: the coefficients of the identity in v E_j.
    pub fn multiplicities(&self) -> Option<Vec<F>> {
        let q = self.second_eigenmatrix()?;
        let s = q.len() - 1;
        Some(q.into_iter().map(|row| row[s].clone()).collect())
    }

    /// The valencies of the relations A_0, ..., A_s: their eigenvalues on E_0 = J/v.
    pub fn valencies(&self) -> Option<Vec<F>> {
        let p = self.first_eigenmatrix()?;
        let s = p.len() - 1;
        Some(p.into_iter().map(|row| row[s].clone()).collect())
    }

    /// The Krein numbers q^l_{ij}, defined by E_i ∘ E_j = (1/v) Σ_l q^l_{ij} E_l (entrywise
    /// product), given as `q[l][i][j]` and computed by
    /// q^l_{ij} = (m_i m_j / v) Σ_r P_ri P_rj P_rl / k_r², with m the multiplicities and k the
    /// valencies (Bannai, Bannai, Ito and Tanaka, Theorem 2.23).
    pub fn krein_numbers(&self) -> Option<Vec<Vec<Vec<F>>>> {
        let p = self.first_eigenmatrix()?;
        let m = self.multiplicities()?;
        let k = self.valencies()?;
        let v = F::from_integer(self.cardinality? as i64);
        let n = p.len();
        Some(
            (0..n)
                .map(|l| {
                    (0..n)
                        .map(|i| {
                            (0..n)
                                .map(|j| {
                                    let sum = (0..n).fold(F::zero(), |acc, r| {
                                        acc + p[r][i].clone() * p[r][j].clone() * p[r][l].clone()
                                            / (k[r].clone() * k[r].clone())
                                    });
                                    m[i].clone() * m[j].clone() / v.clone() * sum
                                })
                                .collect()
                        })
                        .collect()
                })
                .collect(),
        )
    }
}
