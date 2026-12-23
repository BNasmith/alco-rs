use super::*;
use albert::Albert;
use golden::{Golden, GoldenRing, Zeta15Real};
use icosian::{Icosian, IcosianTriple};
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

/// Small repeatable numbers between -4 and 4.
fn small_numbers() -> impl FnMut() -> i64 {
    let mut state = 1u64;
    move || {
        state = state * 48271 % 2147483647;
        (state % 9) as i64 - 4
    }
}

fn golden_samples(count: usize) -> Vec<Golden<i64>> {
    let mut next = small_numbers();
    (0..count).map(|_| Golden::new(next(), next())).collect()
}

fn extension_samples(count: usize) -> Vec<Zeta15Real<i64>> {
    golden_samples(2 * count)
        .chunks(2)
        .map(|c| Zeta15Real::new(c[0], c[1]))
        .collect()
}

/// Check the ring laws and exact division on every pair of samples.
fn check_ring<S: GoldenRing>(samples: &[S]) {
    let phi = S::golden(0, 1);
    assert_eq!(phi * phi, phi + S::one());
    for &x in samples {
        assert_eq!(None, x.divide(&S::zero()));
        for &y in samples {
            assert_eq!(x * y, y * x);
            assert_eq!((x * y) * phi, x * (y * phi));
            assert_eq!((x + y) * phi, x * phi + y * phi);
            assert_eq!(x, (x - y) + y);
            if !y.is_zero() {
                assert_eq!(Some(x), (x * y).divide(&y));
            }
        }
    }
    assert_eq!(None, S::one().divide(&S::golden(2, 0)));
}

#[test]
fn golden_integers() {
    let samples = golden_samples(30);
    check_ring(&samples);
    for x in &samples {
        for y in &samples {
            assert_eq!((*x * *y).norm(), x.norm() * y.norm());
            assert_eq!((*x * *y).conjugate(), x.conjugate() * y.conjugate());
        }
    }
    // 1 / φ = φ - 1.
    let phi = Golden::<i64>::golden(0, 1);
    assert_eq!(Some(Golden::new(-1, 1)), Golden::one().divide(&phi));
}

#[test]
fn golden_extension() {
    let samples = extension_samples(30);
    check_ring(&samples);
    for x in &samples {
        for y in &samples {
            assert_eq!(
                (*x * *y).relative_norm(),
                x.relative_norm() * y.relative_norm()
            );
        }
    }
    // ω - φ = 2cos(4π/15), a root of x⁴ - x³ - 4x² + 4x + 1. That polynomial has
    // discriminant 1125, so its root generates the field of `Zeta15Real`.
    let integer = |n| Zeta15Real::<i64>::golden(n, 0);
    let c = Zeta15Real::omega() - Zeta15Real::golden(0, 1);
    let value = c * c * c * c - c * c * c - integer(4) * c * c + integer(4) * c + integer(1);
    assert!(value.is_zero());
}

/// The product of the quaternions with coordinates p and q.
fn quaternion_product<S: GoldenRing>(p: [S; 4], q: [S; 4]) -> [S; 4] {
    [
        p[0] * q[0] - p[1] * q[1] - p[2] * q[2] - p[3] * q[3],
        p[0] * q[1] + p[1] * q[0] + p[2] * q[3] - p[3] * q[2],
        p[0] * q[2] - p[1] * q[3] + p[2] * q[0] + p[3] * q[1],
        p[0] * q[3] + p[1] * q[2] - p[2] * q[1] + p[3] * q[0],
    ]
}

/// Compare icosians with ordinary quaternion arithmetic, which does not use the tables.
fn check_icosians<S: GoldenRing>(coordinates: &[S]) {
    let two = S::golden(2, 0);
    let basis = Icosian::<S>::basis_vectors();
    let one = Icosian::<S>::one();
    assert_eq!(
        [two, S::zero(), S::zero(), S::zero()],
        one.twice_quaternion()
    );

    let mut samples: Vec<Icosian<S>> = coordinates
        .chunks_exact(4)
        .map(|c| Icosian::new([c[0], c[1], c[2], c[3]]))
        .collect();
    samples.extend(basis);
    for &x in &samples {
        let q = x.twice_quaternion();
        assert_eq!(Some(x), Icosian::from_twice_quaternion(q));
        assert_eq!(
            [q[0], -q[1], -q[2], -q[3]],
            x.conjugate().twice_quaternion()
        );
        assert_eq!(q[0], x.trace());
        assert_eq!(one.scale(x.norm()), x * x.conjugate());
        assert_eq!((x, x), (one * x, x * one));
        for &y in &samples {
            // (2x)(2y) = 2(2xy).
            assert_eq!(
                quaternion_product(q, y.twice_quaternion()),
                (x * y).scale(two).twice_quaternion()
            );
            assert_eq!((x * y).norm(), x.norm() * y.norm());
            assert_eq!(x.inner_product(&y), (x * y.conjugate()).trace());
            assert_eq!(x.inner_product(&y), (x + y).norm() - x.norm() - y.norm());
        }
    }

    // The element i/2 is not an icosian.
    let half_i = [S::zero(), S::one(), S::zero(), S::zero()];
    assert_eq!(None, Icosian::from_twice_quaternion(half_i));

    // The Gram matrix agrees with the inner product.
    for i in 0..4 {
        for j in 0..4 {
            let [a, b] = Icosian::<S>::GRAM_MATRIX[i][j];
            assert_eq!(S::golden(a, b), (basis[i] * basis[j].conjugate()).trace());
        }
    }
}

#[test]
fn icosian_arithmetic() {
    check_icosians(&golden_samples(40));
    check_icosians(&extension_samples(40));
}

/// The number of units with each inner product with the identity. These are twice the
/// real parts, so they count the classes of the binary icosahedral group.
fn check_icosian_units<S: GoldenRing>() {
    let units = Icosian::<S>::unit_vectors();
    let set: HashSet<_> = units.iter().copied().collect();
    assert_eq!((120, 120), (units.len(), set.len()));
    for x in &units {
        assert_eq!(S::one(), x.norm());
        assert!(units.iter().all(|y| set.contains(&(*x * *y))));
    }
    let count = |a, b| {
        let t = S::golden(a, b);
        units.iter().filter(|x| x.trace() == t).count()
    };
    assert_eq!([1, 1], [count(2, 0), count(-2, 0)]);
    assert_eq!([20, 20, 30], [count(1, 0), count(-1, 0), count(0, 0)]);
    assert_eq!([12, 12], [count(0, 1), count(0, -1)]);
    assert_eq!([12, 12], [count(-1, 1), count(1, -1)]);
}

#[test]
fn icosian_units() {
    check_icosian_units::<Golden<i64>>();
    check_icosian_units::<Zeta15Real<i64>>();
}

fn check_icosian_reflections<S: GoldenRing>(coordinates: &[S]) {
    let samples: Vec<IcosianTriple<S>> = coordinates
        .chunks_exact(12)
        .map(|c| {
            let entry = |k: usize| Icosian::new([c[k], c[k + 1], c[k + 2], c[k + 3]]);
            IcosianTriple::new(entry(0), entry(4), entry(8))
        })
        .collect();
    let unit = Icosian::<S>::basis_vectors()[1];
    let (zero, one) = (Icosian::<S>::zero(), Icosian::<S>::one());
    // These have norm 1 or 2, so their reflections preserve all vectors of icosians.
    let mirrors = [
        IcosianTriple::new(one, zero, zero),
        IcosianTriple::new(one, one, zero),
        IcosianTriple::new(zero, unit, one),
    ];
    for r in &mirrors {
        assert_eq!(Some(-*r), r.reflect(r));
        for x in &samples {
            let image = x.reflect(r).unwrap();
            assert_eq!(Some(*x), image.reflect(r));
            // The mirror depends only on the projector.
            assert_eq!(Some(image), x.reflect(&r.left_multiply(unit)));
            // Reflections commute with left multiplication, and preserve x y†.
            assert_eq!(
                Some(image.left_multiply(unit)),
                x.left_multiply(unit).reflect(r)
            );
            for y in &samples {
                assert_eq!(
                    x.hermitian_product(y),
                    image.hermitian_product(&y.reflect(r).unwrap())
                );
            }
        }
    }
    for x in &samples {
        assert_eq!(one.scale(x.norm()), x.hermitian_product(x));
    }
    // A mirror of norm 3 need not preserve them.
    let r = IcosianTriple::new(one, one, one);
    assert_eq!(None, mirrors[0].reflect(&r));
    let nothing = IcosianTriple::new(zero, zero, zero);
    assert_eq!(None, mirrors[0].reflect(&nothing));
}

#[test]
fn icosian_reflections() {
    check_icosian_reflections(&golden_samples(120));
    check_icosian_reflections(&extension_samples(120));
}

// Exact fields: the rationals and real quadratic fields.

use field::{rational, BigRational, Field, Quadratic, RealField};
use std::cmp::Ordering;

type Q5 = Quadratic<5>;
type Q29 = Quadratic<29>;

#[test]
/// Square-free checks used by the constructor.
fn test_square_free() {
    let free: Vec<i64> = (0..31).filter(|&n| field::is_square_free(n)).collect();
    assert_eq!(free, vec![2, 3, 5, 6, 7, 10, 11, 13, 14, 15, 17, 19, 21, 22, 23, 26, 29, 30]);
}

#[test]
#[should_panic]
/// Q(√4) is not a quadratic field.
fn test_square_rejected() {
    let _ = Quadratic::<4>::sqrt_d();
}

#[test]
/// √D squared is D, and the field axioms hold on a few elements.
fn test_quadratic_arithmetic() {
    let r = Q29::sqrt_d();
    assert_eq!(r.clone() * r.clone(), Q29::from_integer(29));
    let x = Q29::from_ints(3, -2, 7);
    let y = Q29::from_ints(-5, 4, 3);
    let z = Q29::from_ints(1, 1, 2);
    assert_eq!((x.clone() * y.clone()) * z.clone(), x.clone() * (y.clone() * z.clone()));
    assert_eq!(x.clone() * (y.clone() + z.clone()), x.clone() * y.clone() + x.clone() * z.clone());
    assert_eq!(x.clone() * x.inverse().unwrap(), Q29::one());
    assert_eq!((x.clone() / y.clone()) * y.clone(), x);
    assert_eq!(Q29::zero().inverse(), None);
    assert_eq!(<Q29 as Field>::degree(), 2);
}

#[test]
/// The conjugate is a field automorphism, and the norm and trace are rational.
fn test_conjugate_norm_trace() {
    let x = Q5::from_ints(2, 3, 5);
    let y = Q5::from_ints(-1, 7, 2);
    assert_eq!((x.clone() * y.clone()).conjugate(), x.conjugate() * y.conjugate());
    assert_eq!(x.clone() * x.conjugate(), Q5::from_rational(x.norm()));
    assert_eq!(x.clone() + x.conjugate(), Q5::from_rational(x.trace()));
    // The norm of the golden ratio φ = (1 + √5)/2 is -1.
    assert_eq!(Q5::from_ints(1, 1, 2).norm(), rational(-1, 1));
}

#[test]
/// Exact signs, including elements extremely close to zero.
fn test_quadratic_sign() {
    // Solutions of the Pell equation x² - 2y² = 1 give x - y√2 = 1/(x + y√2), tiny but positive.
    let tiny = Quadratic::<2>::from_ints(665857, -470832, 1);
    assert_eq!(tiny.sign(), Ordering::Greater);
    assert_eq!((-tiny.clone()).sign(), Ordering::Less);
    assert!(tiny.to_f64() > 0.0 && tiny.to_f64() < 1e-5);
    // Larger than i64 allows: (1 + √2)^60 has coefficients near 10^22.
    let big = Quadratic::<2>::from_ints(1, 1, 1).pow(60);
    let back = big.conjugate() * big.clone();
    assert_eq!(back, Quadratic::<2>::one()); // norm of 1 + √2 is -1, and 60 is even
    assert_eq!((big.conjugate()).sign(), Ordering::Greater);
    // 3 - √10 < 0 < 3 - √8 = 3 - 2√2.
    assert_eq!(Quadratic::<10>::from_ints(3, -1, 1).sign(), Ordering::Less);
    assert_eq!(Quadratic::<2>::from_ints(3, -2, 1).sign(), Ordering::Greater);
    assert_eq!(Q29::zero().sign(), Ordering::Equal);
}

#[test]
/// The order is total and agrees with floating point on well-separated values.
fn test_quadratic_order() {
    let mut v: Vec<Q29> = vec![
        Q29::from_ints(13, 1, 42),
        Q29::from_ints(13, -1, 42),
        Q29::from_ints(1, 0, 3),
        Q29::from_ints(-1, 1, 2),
        Q29::from_ints(-1, -1, 2),
    ];
    v.sort();
    let f: Vec<f64> = v.iter().map(|x| x.to_f64()).collect();
    assert!(f.windows(2).all(|w| w[0] < w[1]));
    assert_eq!(v[0], Q29::from_ints(-1, -1, 2));
    assert!(Q29::from_ints(1, 0, 3) < Q29::from_ints(13, 1, 42));
}

#[test]
/// The eigenvalues (-1 ± √v)/2 of a conference graph on v vertices satisfy y² + y = (v - 1)/4.
fn test_conference_eigenvalues() {
    for y in [Q29::from_ints(-1, 1, 2), Q29::from_ints(-1, -1, 2)] {
        assert_eq!(y.clone() * y.clone() + y.clone(), Q29::from_integer(7));
        assert_eq!(y.to_rational(), None);
    }
    let y = Quadratic::<17>::from_ints(-1, 1, 2);
    assert_eq!(y.clone() * y.clone() + y, Quadratic::<17>::from_integer(4));
}

#[test]
/// The rationals as a field, and printing of quadratic elements.
fn test_rationals_and_display() {
    let q = rational(6, -4);
    assert_eq!(q, rational(-3, 2));
    assert_eq!(q.inverse(), Some(rational(-2, 3)));
    assert_eq!(q.sign(), Ordering::Less);
    assert_eq!(<BigRational as Field>::degree(), 1);
    assert_eq!(BigRational::from_integer(5.into()).to_rational(), Some(rational(5, 1)));
    assert_eq!(Q29::from_ints(-1, 1, 2).to_string(), "(-1 + √29)/2");
    assert_eq!(Q29::from_ints(13, -1, 42).to_string(), "(13 - √29)/42");
    assert_eq!(Q29::from_ints(0, 2, 3).to_string(), "(2√29)/3");
    assert_eq!(Q29::from_ints(5, 0, 1).to_string(), "5");
    assert_eq!(Q29::from_ints(1, 0, 3).to_string(), "1/3");
    assert_eq!(Q29::from_ints(1, 0, 3).to_rational(), Some(rational(1, 3)));
}
