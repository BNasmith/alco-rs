use super::*;
use albert::Albert;
use octavian::Octavian;
use rayon::prelude::*;
use std::collections::HashSet;
use triple::Triple;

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

/// The 576 roots of x^2 + x + 2 in the octavian integers.
fn roots() -> Vec<Octavian<i64>> {
    let units = Octavian::<i64>::unit_vectors();
    let mut found = HashSet::new();
    for x in units {
        for y in units {
            // Sums of two orthogonal units are the elements of norm 2.
            if x.inner_product(&y) == 0 && (x + y).trace() == -1 {
                found.insert(x + y);
            }
        }
    }
    let mut found: Vec<_> = found.into_iter().collect();
    found.sort_by_key(|x| x.coefficients);
    assert_eq!(576, found.len());
    found
}

/// Elements of the Albert algebra with small varied coordinates.
fn albert_samples() -> Vec<Albert<i64>> {
    (1..9i64)
        .map(|n| {
            Albert::from_coordinates(std::array::from_fn(|k| {
                (n * n * (k as i64 + 2) * (k as i64 + n)) % 7 - 3
            }))
        })
        .collect()
}

#[test]
/// Compare the Jordan product with matrix multiplication, and check the identities
/// that define the trace form, adjoint, cross product and determinant.
fn test_albert_algebra() {
    let samples = albert_samples();
    let one = Albert::<i64>::one();
    for x in &samples {
        assert_eq!(*x, Albert::from_coordinates(x.coordinates()));
        for y in &samples {
            // 2(x o y) = xy + yx, entry by entry.
            let (a, b, c) = (x.matrix(), y.matrix(), x.twice_jordan_product(y).matrix());
            for i in 0..3 {
                for j in 0..3 {
                    let sum = (0..3).fold(Octavian::zero(), |s, k| {
                        s + a[i][k] * b[k][j] + b[i][k] * a[k][j]
                    });
                    assert_eq!(sum, c[i][j]);
                }
            }
            assert_eq!(2 * x.inner_product(y), x.twice_jordan_product(y).trace());
            assert_eq!((*x + *y).sharp() - x.sharp() - y.sharp(), x.cross(y));
            // P(x)y = 2 x o (x o y) - x^2 o y, multiplied by 4.
            let square = x.twice_jordan_product(x);
            assert_eq!(
                x.quadratic(y) * 4,
                x.twice_jordan_product(&x.twice_jordan_product(y)) * 2
                    - square.twice_jordan_product(y)
            );
        }
        assert_eq!(x.scale(2), x.twice_jordan_product(&one));
        assert_eq!(
            one * (2 * x.determinant()),
            x.twice_jordan_product(&x.sharp())
        );
        assert_eq!(x.scale(x.determinant()), x.sharp().sharp());
    }
}

#[test]
/// The Elkies-Gross element E = (2, 2, 2 | r, r, r) has determinant 1.
fn test_elkies_gross_determinant() {
    for r in roots() {
        assert_eq!(1, Albert::new([2; 3], [r; 3]).determinant());
    }
}

#[test]
/// The lattice L(conj(r), r) is even and unimodular, contains (1, 1, r) but not
/// (1, 1, conj(r)), and is preserved by the reflection in (1, 1, r).
fn test_leech_lattice() {
    let one = Octavian::one();
    let r = roots()[0];
    let basis = Triple::leech_basis(r.conjugate(), r);
    // The lattice equals its dual, so x lies in it when all these are integers.
    let contains = |x: &Triple<i64>| basis.iter().all(|b| x.inner_product(b) % 2 == 0);
    assert!(basis.iter().all(contains));
    assert!(basis.iter().all(|x| x.norm() % 2 == 0));

    let mirror = Triple::new(one, one, r);
    assert!(contains(&mirror));
    assert!(!contains(&Triple::new(one, one, r.conjugate())));
    for x in &basis {
        let image = x.reflect(&mirror).unwrap();
        assert!(contains(&image));
        assert_eq!(x.norm(), image.norm());
        assert_eq!(*x, image.reflect(&mirror).unwrap());
    }
}

#[test]
/// Reflections in three suitable sets of vectors generate the tight projective
/// 5-design of 819 points in the octonion projective plane (Nasmith 2023, Example
/// 6.42). Each point is at inner product 0, 1/4, 1/2 with 18, 512, 288 others.
fn test_octonion_projective_design() {
    let (zero, one) = (Octavian::<i64>::zero(), Octavian::<i64>::one());
    let all = roots();
    // Three roots that are congruent mod 2.
    let congruent = |x: &&Octavian<i64>| {
        let difference = **x - all[0];
        difference.coefficients.iter().all(|c| c % 2 == 0)
    };
    let mirrors: Vec<Triple<i64>> = all
        .iter()
        .filter(congruent)
        .take(3)
        .flat_map(|&r| {
            let s = r.conjugate();
            [
                Triple::new(one.scale(2), zero, zero),
                Triple::new(s, zero, s),
                Triple::new(one, one, r),
            ]
        })
        .collect();
    assert_eq!(9, mirrors.len());

    // Every projector in the design, multiplied by 4, is integral.
    let mut points: Vec<Albert<i64>> = vec![];
    let mut seen = HashSet::new();
    for r in &mirrors {
        assert_eq!(4, r.norm());
        if seen.insert(r.gram()) {
            points.push(r.gram());
        }
    }
    let mut next = 0;
    while next < points.len() {
        for r in &mirrors {
            let image = points[next].reflect(r).unwrap();
            if seen.insert(image) {
                points.push(image);
            }
        }
        next += 1;
        assert!(points.len() <= 819);
    }
    assert_eq!(819, points.len());
    for x in &points {
        assert_eq!((4, Albert::zero()), (x.trace(), x.sharp()));
        // Inner products are multiplied by 16.
        let count = |t| points.iter().filter(|y| x.inner_product(y) == t).count();
        assert_eq!([18, 512, 288, 1], [0, 4, 8, 16].map(count));
    }
}
