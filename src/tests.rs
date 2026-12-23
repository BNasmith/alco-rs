use super::*;
use octavian::Octavian;
use rayon::prelude::*;
use std::collections::HashSet;

#[test]
/// Ensure that the norm works.
fn test_norm() {
    let u = Octavian::<i32>::unit_vectors();
    for i in 0..8 {
        assert_eq!(1, u[i].norm());
    }
}

#[test]
/// Ensure that the trace works.
fn test_trace() {
    let b = Octavian::<i8>::basis_vectors();
    for i in 0..7 {
        assert_eq!(0, b[i].trace());
    }
    assert_eq!(-1, b[7].trace());
}

#[test]
/// Ensure that the definition of the identity Octavian is correct.
fn test_one() {
    let one = Octavian::<i8>::one();
    assert_eq!(one, Octavian::new([-2, -3, -4, -6, -5, -4, -3, -2]));
}

#[test]
/// Test the inner product against the known Gram matrix.
fn test_inner_product() {
    let b = Octavian::<f32>::basis_vectors();
    for i in 0..8 {
        for j in 0..8 {
            assert_eq!(
                Octavian::<f32>::GRAM_MATRIX[i][j] as f32,
                b[i].inner_product(&b[j])
            );
        }
    }
}

#[test]
/// Ensure that addition works.
fn test_addition() {
    let one = Octavian::<i8>::one();
    assert_eq!(
        one.clone() + one,
        Octavian::new([-4, -6, -8, -12, -10, -8, -6, -4])
    );
}

#[test]
/// Ensure that subtraction works.
fn test_subtraction() {
    let one = Octavian::<i8>::one();
    assert_eq!(one.clone() - one, Octavian::new([0i8; 8]));
}

#[test]
/// Ensure that negation works.
fn test_negation() {
    let one = Octavian::<i8>::one();
    assert_eq!(-one, Octavian::new([2, 3, 4, 6, 5, 4, 3, 2]));
}

#[test]
/// Ensure that the 240 Octavian units form a closed set under multiplication.
fn closure_of_units() {
    let mut units: HashSet<Octavian<i8>> = HashSet::new();
    for u in Octavian::<i8>::OCTAVIAN_UNITS_COEFFICIENTS {
        let x = Octavian::new(u);
        units.insert(x);
    }
    assert_eq!(240, units.len());
    let mut result = HashSet::<Octavian<i8>>::new();
    for u in &units {
        for v in &units {
            result.insert(*u * *v);
        }
    }
    assert_eq!(240, result.len())
}

#[test]
fn closure_of_units_parallel() {
    let units: HashSet<Octavian<i8>> = Octavian::<i8>::OCTAVIAN_UNITS_COEFFICIENTS
        .iter()
        .map(|&u| Octavian::new(u))
        .collect();

    assert_eq!(240, units.len());

    let result: HashSet<Octavian<i8>> = units
        .par_iter()
        .flat_map(|u| units.par_iter().map(move |v| u.clone() * v.clone()))
        .collect();

    assert_eq!(240, result.len());
}

#[test]
/// Ensure that B(x)y = (xy)x = x(yx).
/// Each side is quadratic in x and linear in y, so it is determined by its values at
/// x = b_i and x = b_i + b_j, with y = b_k. Checking those cases proves the identity.
fn test_bimultiplication() {
    let b = Octavian::<i32>::basis_vectors();
    let mut xs = b.to_vec();
    for i in 0..8 {
        for j in 0..i {
            xs.push(b[i] + b[j]);
        }
    }
    assert_eq!(36, xs.len());
    for &x in &xs {
        for &y in &b {
            assert_eq!((x * y) * x, x.bimultiplication(y));
            assert_eq!(x * (y * x), x.bimultiplication(y));
        }
    }
}

/// Twice the coordinates of the octavian basis vectors in the octonion basis
/// i_1, ..., i_6, i_0, 1. This is the order used by the GAP package ALCO, where
/// these vectors are called `OctonionE8Basis`.
const DOUBLED_BASIS: [[i32; 8]; 8] = [
    [-1, 0, 0, 0, 1, 1, 1, 0],
    [-1, -1, 0, -1, 0, 0, -1, 0],
    [0, 1, 1, 0, -1, 0, -1, 0],
    [1, 0, -1, 1, 1, 0, 0, 0],
    [0, -1, 1, 0, -1, 0, 1, 0],
    [0, 1, 0, -1, 1, -1, 0, 0],
    [-1, 0, -1, 1, -1, 0, 0, 0],
    [1, 0, 0, -1, 0, 1, 0, -1],
];

/// The octonion product from the rule i_t i_{t+1} = i_{t+3} (indices mod 7).
/// Positions 0 to 6 hold i_1, ..., i_6, i_0 and position 7 holds 1.
fn standard_product(x: [i32; 8], y: [i32; 8]) -> [i32; 8] {
    let mut z = [0; 8];
    z[7] = x[7] * y[7];
    for t in 0..7 {
        z[7] -= x[t] * y[t];
        z[t] += x[7] * y[t] + x[t] * y[7];
        // The quaternion triple i_t, i_{t+1}, i_{t+3} and its cyclic shifts.
        let triple = [t, (t + 1) % 7, (t + 3) % 7];
        for k in 0..3 {
            let (p, q, r) = (triple[k], triple[(k + 1) % 3], triple[(k + 2) % 3]);
            z[r] += x[p] * y[q] - x[q] * y[p];
        }
    }
    z
}

#[test]
/// Ensure that the product agrees with the octonion multiplication rule.
/// The product is bilinear, so the 64 pairs of basis vectors determine it.
fn test_product_against_octonion_rule() {
    let b = Octavian::<i32>::basis_vectors();
    for i in 0..8 {
        for j in 0..8 {
            // Both sides are scaled by 4 = 2 * 2.
            let expected = standard_product(DOUBLED_BASIS[i], DOUBLED_BASIS[j]);
            let product = (b[i] * b[j]).coefficients;
            let mut actual = [0; 8];
            for k in 0..8 {
                for l in 0..8 {
                    actual[l] += 2 * product[k] * DOUBLED_BASIS[k][l];
                }
            }
            assert_eq!(expected, actual);
        }
    }
}
