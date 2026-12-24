//! Jacobi polynomials and their renormalized forms for spheres and projective spaces.
//!
//! These are the zonal polynomials of the compact rank-one symmetric spaces, used to define
//! designs and to compute their parameters. The functions follow the GAP package ALCO
//! (`JacobiPolynomial`, `Q_k_epsilon`, `R_k_epsilon`) and give the same values.
//!
//! A space is described by a rank and a degree, as for a simple Euclidean Jordan algebra:
//! rank 2 and degree d give the sphere S^d, and rank r ≥ 3 with degree d ∈ {1, 2, 4, 8} give
//! the projective space of dimension r - 1 over R, C, H or O (degree 8 only with rank 3).
//! The variable x is the angle tr(a ∘ b) between two primitive idempotents a and b.

use crate::field::BigRational;
use crate::polynomial::Polynomial;
use num_bigint::BigInt;

fn int(n: i64) -> BigRational {
    BigRational::from_integer(BigInt::from(n))
}

/// The Jacobi polynomial P_k^(a, b)(x), with the standard normalization
/// P_k^(a, b)(1) = binomial(k + a, k).
///
/// Computed by the three-term recurrence. Panics unless a > -1 and b > -1.
pub fn jacobi(k: usize, a: &BigRational, b: &BigRational) -> Polynomial<BigRational> {
    assert!(
        *a > int(-1) && *b > int(-1),
        "Jacobi parameters must exceed -1"
    );
    let (a, b) = (a.clone(), b.clone());
    // P_0 = 1 and P_1 = ((a - b) + (a + b + 2) x) / 2.
    let mut previous = Polynomial::constant(int(1));
    if k == 0 {
        return previous;
    }
    let half = BigRational::new(1.into(), 2.into());
    let mut current = Polynomial::new(vec![
        (a.clone() - b.clone()) * half.clone(),
        (a.clone() + b.clone() + int(2)) * half,
    ]);
    // For n ≥ 1:
    // 2(n+1)(n+a+b+1)(2n+a+b) P_{n+1}
    //   = (2n+a+b+1) [ (a² - b²) + (2n+a+b)(2n+a+b+2) x ] P_n - 2(n+a)(n+b)(2n+a+b+2) P_{n-1}.
    for n in 1..k {
        let n = int(n as i64);
        let s = int(2) * n.clone() + a.clone() + b.clone();
        let a1 = int(2)
            * (n.clone() + int(1))
            * (n.clone() + a.clone() + b.clone() + int(1))
            * s.clone();
        let a2 = (s.clone() + int(1)) * (a.clone() * a.clone() - b.clone() * b.clone());
        let a3 = s.clone() * (s.clone() + int(1)) * (s.clone() + int(2));
        let a4 = int(2) * (n.clone() + a.clone()) * (n.clone() + b.clone()) * (s + int(2));
        let linear = Polynomial::new(vec![a2 / a1.clone(), a3 / a1.clone()]);
        let next = linear * current.clone() - previous.scale(&(a4 / a1));
        previous = current;
        current = next;
    }
    current
}

/// The rising factorial a (a + 1) ... (a + n - 1), equal to 1 for n = 0.
fn pochhammer(a: &BigRational, n: usize) -> BigRational {
    (0..n).fold(int(1), |product, i| product * (a.clone() + int(i as i64)))
}

/// The polynomial Q_k^ε of a sphere or projective space, for ε = 0 or 1.
///
/// Q_k^0 is the zonal polynomial of degree k, normalized so that Q_k^0(1) is the dimension
/// of the space of harmonic polynomials of degree k. Q_k^1 is used for designs that contain
/// orthogonal points. In terms of Jacobi polynomials, with m = degree/2 and N = rank·m,
///
///   Q_k^ε(x) = [(N)_{k+ε-1} (N-m)_k (2k+N+ε-1)] / [k! (m)_{k+ε}] · P_k(2x - 1) / P_k(1),
///
/// where P_k = P_k^(N-m-1, m-1+ε) and (a)_n is the rising factorial. As in ALCO,
/// Q_0^0 = 1.
pub fn q_polynomial(k: usize, epsilon: u8, rank: u32, degree: u32) -> Polynomial<BigRational> {
    assert!(epsilon <= 1, "epsilon must be 0 or 1");
    assert!(
        rank >= 2 && degree >= 1,
        "rank must be at least 2 and degree at least 1"
    );
    if k == 0 && epsilon == 0 {
        return Polynomial::constant(int(1));
    }
    let m = BigRational::new(BigInt::from(degree), 2.into());
    let n = m.clone() * int(rank as i64);
    let e = int(epsilon as i64);
    let p = jacobi(
        k,
        &(n.clone() - m.clone() - int(1)),
        &(m.clone() - int(1) + e.clone()),
    );
    let p = p.compose(&Polynomial::new(vec![int(-1), int(2)]));
    let k_rational = int(k as i64);
    let leading = pochhammer(&n, k + epsilon as usize - 1)
        * pochhammer(&(n.clone() - m.clone()), k)
        * (int(2) * k_rational + n + e - int(1));
    let factorial = (1..=k).fold(int(1), |product, i| product * int(i as i64));
    let scale = leading / (factorial * pochhammer(&m, k + epsilon as usize)) / p.evaluate(&int(1));
    p.scale(&scale)
}

/// The sum R_k^ε = Q_0^ε + Q_1^ε + ... + Q_k^ε.
pub fn r_polynomial(k: usize, epsilon: u8, rank: u32, degree: u32) -> Polynomial<BigRational> {
    (0..=k).fold(Polynomial::zero(), |sum, n| {
        sum + q_polynomial(n, epsilon, rank, degree)
    })
}
