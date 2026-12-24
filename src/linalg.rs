//! Exact linear algebra over a field: solving square systems and inverting matrices.

use crate::field::Field;

/// The solution x of the square system A x = b, or `None` if A is singular.
///
/// Gaussian elimination with exact arithmetic: any nonzero pivot will do.
pub fn solve<F: Field>(a: &[Vec<F>], b: &[F]) -> Option<Vec<F>> {
    let n = a.len();
    assert!(
        a.iter().all(|row| row.len() == n) && b.len() == n,
        "solve needs a square system"
    );
    // The augmented matrix [A | b].
    let mut m: Vec<Vec<F>> = a
        .iter()
        .zip(b)
        .map(|(row, bi)| {
            let mut r = row.clone();
            r.push(bi.clone());
            r
        })
        .collect();
    for col in 0..n {
        let pivot = (col..n).find(|&r| !m[r][col].is_zero())?;
        m.swap(col, pivot);
        let inv = m[col][col].inverse()?;
        for entry in m[col].iter_mut() {
            *entry = entry.clone() * inv.clone();
        }
        let pivot_row = m[col].clone();
        for (r, row) in m.iter_mut().enumerate() {
            if r != col && !row[col].is_zero() {
                let factor = row[col].clone();
                for (entry, p) in row.iter_mut().zip(&pivot_row).skip(col) {
                    *entry = entry.clone() - factor.clone() * p.clone();
                }
            }
        }
    }
    Some(m.into_iter().map(|row| row[n].clone()).collect())
}

/// The inverse of a square matrix, or `None` if it is singular.
pub fn inverse<F: Field>(a: &[Vec<F>]) -> Option<Vec<Vec<F>>> {
    let n = a.len();
    let mut columns = Vec::with_capacity(n);
    for j in 0..n {
        let e: Vec<F> = (0..n)
            .map(|i| if i == j { F::one() } else { F::zero() })
            .collect();
        columns.push(solve(a, &e)?);
    }
    Some(
        (0..n)
            .map(|i| (0..n).map(|j| columns[j][i].clone()).collect())
            .collect(),
    )
}

/// The product of two matrices.
pub fn multiply<F: Field>(a: &[Vec<F>], b: &[Vec<F>]) -> Vec<Vec<F>> {
    let inner = b.len();
    let cols = b.first().map_or(0, |row| row.len());
    a.iter()
        .map(|row| {
            (0..cols)
                .map(|j| (0..inner).fold(F::zero(), |s, k| s + row[k].clone() * b[k][j].clone()))
                .collect()
        })
        .collect()
}
