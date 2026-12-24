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
    assert_eq!(
        free,
        vec![2, 3, 5, 6, 7, 10, 11, 13, 14, 15, 17, 19, 21, 22, 23, 26, 29, 30]
    );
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
    assert_eq!(
        (x.clone() * y.clone()) * z.clone(),
        x.clone() * (y.clone() * z.clone())
    );
    assert_eq!(
        x.clone() * (y.clone() + z.clone()),
        x.clone() * y.clone() + x.clone() * z.clone()
    );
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
    assert_eq!(
        (x.clone() * y.clone()).conjugate(),
        x.conjugate() * y.conjugate()
    );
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
    assert_eq!(
        Quadratic::<2>::from_ints(3, -2, 1).sign(),
        Ordering::Greater
    );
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
    assert_eq!(
        BigRational::from_integer(5.into()).to_rational(),
        Some(rational(5, 1))
    );
    assert_eq!(Q29::from_ints(-1, 1, 2).to_string(), "(-1 + √29)/2");
    assert_eq!(Q29::from_ints(13, -1, 42).to_string(), "(13 - √29)/42");
    assert_eq!(Q29::from_ints(0, 2, 3).to_string(), "(2√29)/3");
    assert_eq!(Q29::from_ints(5, 0, 1).to_string(), "5");
    assert_eq!(Q29::from_ints(1, 0, 3).to_string(), "1/3");
    assert_eq!(Q29::from_ints(1, 0, 3).to_rational(), Some(rational(1, 3)));
}

/// The order of a permutation group, by the Schreier-Sims method.
fn group_order(generators: &[[u8; 24]]) -> u64 {
    type P = [u8; 24];
    let identity: P = core::array::from_fn(|k| k as u8);
    // First p, then q.
    let then = |p: &P, q: &P| -> P { p.map(|k| q[k as usize]) };
    let inverse = |p: &P| -> P {
        let mut q = identity;
        (0..24).for_each(|k| q[p[k] as usize] = k as u8);
        q
    };
    let moved = |p: &P| (0..24).find(|&k| p[k] != k as u8);
    let (mut strong, mut base): (Vec<P>, Vec<usize>) = (vec![], vec![]);
    // The generators that fix the first i base points, and for each point in the orbit
    // of base point i, an element that takes the base point there.
    let level = |strong: &[P], base: &[usize], i: usize| -> Vec<P> {
        let fixes = |p: &&P| base[..i].iter().all(|&b| p[b] == b as u8);
        strong.iter().filter(fixes).copied().collect()
    };
    let transversal = |gens: &[P], point: usize| -> [Option<P>; 24] {
        let mut reach = [None; 24];
        reach[point] = Some(identity);
        let mut queue = vec![point];
        while let Some(x) = queue.pop() {
            for g in gens {
                let y = g[x] as usize;
                if reach[y].is_none() {
                    reach[y] = Some(then(&reach[x].unwrap(), g));
                    queue.push(y);
                }
            }
        }
        reach
    };
    for &g in generators {
        if let Some(k) = moved(&g) {
            if base.iter().all(|&b| g[b] == b as u8) {
                base.push(k);
            }
            strong.push(g);
        }
    }
    let mut i = base.len();
    'level: while i > 0 {
        i -= 1;
        let gens = level(&strong, &base, i);
        let reach: Vec<_> = (0..base.len())
            .map(|j| transversal(&level(&strong, &base, j), base[j]))
            .collect();
        for x in 0..24 {
            let Some(a) = reach[i][x] else { continue };
            for g in &gens {
                // A Schreier generator: it fixes base point i. Divide out the levels.
                let mut h = then(&then(&a, g), &inverse(&reach[i][g[x] as usize].unwrap()));
                let mut j = 0;
                while j < base.len() {
                    let Some(b) = reach[j][h[base[j]] as usize] else {
                        break;
                    };
                    h = then(&h, &inverse(&b));
                    j += 1;
                }
                if h != identity {
                    if j == base.len() {
                        base.push(moved(&h).unwrap());
                    }
                    strong.push(h);
                    i = j + 1;
                    continue 'level;
                }
            }
        }
    }
    (0..base.len())
        .map(|j| transversal(&level(&strong, &base, j), base[j]))
        .map(|reach| reach.iter().flatten().count() as u64)
        .product()
}

#[test]
/// The code has the size and weights of the Golay code.
fn golay_code_weights() {
    let code = golay::golay_code();
    let distinct: HashSet<_> = code.iter().collect();
    assert_eq!(4096, distinct.len());
    for (weight, count) in [(0, 1), (8, 759), (12, 2576), (16, 759), (24, 1)] {
        let found = code.iter().filter(|w| w.count_ones() == weight).count();
        assert_eq!(count, found);
    }
    assert!(code.iter().all(|&w| golay::is_golay_word(w)));
    // The accepted words form the dual of the code, of dimension 24 - 12 = 12. The dual
    // contains the code, so it accepts nothing else. Check some words outside.
    for a in 0..24 {
        assert!(!golay::is_golay_word(1 << a));
    }
    assert!(!golay::is_golay_word(1 << 24));
}

#[test]
/// Any five labels lie in exactly one octad.
fn octads_form_a_steiner_system() {
    let octads = golay::octads();
    for x in &octads {
        for y in octads.iter().filter(|y| *y != x) {
            assert!((x & y).count_ones() <= 4);
        }
    }
    // So the 759 · 56 five-element subsets of octads are distinct. They are all of them.
    assert_eq!(24 * 23 * 22 * 21 * 20 / 120, 759 * 56);
}

#[test]
fn m24_generators() {
    let g = golay::M24_GENERATORS;
    let octads: HashSet<_> = golay::octads().into_iter().collect();
    for p in &g {
        assert!(octads
            .iter()
            .all(|&w| octads.contains(&golay::permute(p, w))));
    }
    // Check the third generator against its description, t ↦ -1/t.
    for t in 1..7 {
        let image = (1..7).find(|s| (s * t + 1) % 7 == 0).unwrap();
        let (from, to) = (golay::label(0, Some(t)), golay::label(0, Some(image)));
        assert_eq!(to, g[2][from] as usize);
    }
    assert_eq!(168, group_order(&g[..3]));
    assert_eq!(168 * 6, group_order(&g[..5]));
    assert_eq!(244_823_040, group_order(&g));
    assert_eq!(244_823_040, group_order(&[g[0], g[3], g[4], g[5]]));
}

#[test]
fn leech_lattice_of_the_golay_code() {
    let vectors = golay::leech_short_vectors();
    let distinct: HashSet<_> = vectors.iter().collect();
    assert_eq!(196_560, distinct.len());
    for v in &vectors {
        assert!(golay::is_leech_vector(v));
        assert_eq!(32, v.iter().map(|x| x * x).sum::<i64>());
    }
    let mut v = [1; 24];
    assert!(!golay::is_leech_vector(&v));
    v[0] = -3;
    assert!(golay::is_leech_vector(&v));
}

/// Four times the octonion product, for doubled coordinates in the order 1, i_0, ..., i_6.
fn raw_product(x: [i64; 8], y: [i64; 8]) -> [i64; 8] {
    // Move to the order i_0, ..., i_6, 1. The rule is the same for any shift of indices.
    let turn = |v: [i64; 8]| core::array::from_fn(|k| v[(k + 1) % 8] as i32);
    let z = standard_product(turn(x), turn(y));
    core::array::from_fn(|k| z[(k + 7) % 8].into())
}

#[test]
fn octonion_coordinates() {
    let units = Octavian::<i64>::unit_vectors();
    assert_eq!(
        [2, 0, 0, 0, 0, 0, 0, 0],
        Octavian::<i64>::one().twice_octonion()
    );
    for x in units {
        for y in units.iter().step_by(7) {
            let doubled = (x * *y).twice_octonion().map(|c| 2 * c);
            assert_eq!(doubled, raw_product(x.twice_octonion(), y.twice_octonion()));
        }
    }
}

/// Whether (x, y, z), given by doubled coordinates, is in Wilson's Leech lattice.
fn is_wilson_vector(v: &[i64; 24]) -> bool {
    // L is spanned by the vectors ±i_r ± i_t, and by (±1 ± i_0 ... ± i_6)/2 with an odd
    // number of minus signs. In doubled coordinates: all even with sum divisible by 4,
    // or all odd with sum 2 mod 4.
    let in_l = |x: &[i64; 8]| {
        let odd = x[0].rem_euclid(2);
        x.iter().all(|c| c.rem_euclid(2) == odd) && x.iter().sum::<i64>().rem_euclid(4) == 2 * odd
    };
    // x is in Ls exactly when x conj(s) is in 2L, because s conj(s) = 2.
    let s = [-1, 1, 1, 1, 1, 1, 1, 1];
    let s_bar = [-1; 8];
    let in_twice_l = |x: [i64; 8]| x.iter().all(|c| c % 4 == 0) && in_l(&x.map(|c| c / 4));
    let sum = |terms: &[usize]| -> [i64; 8] {
        core::array::from_fn(|k| terms.iter().map(|t| v[8 * t + k]).sum())
    };
    [[0], [1], [2]].iter().all(|t| in_l(&sum(t)))
        && [[0, 1], [1, 2], [0, 2]]
            .iter()
            .all(|t| in_twice_l(raw_product(sum(t), s)))
        && in_twice_l(raw_product(sum(&[0, 1, 2]), s_bar))
}

/// Conjugates each entry of (x, y, z).
fn conjugate_entries(v: &[i64; 24]) -> [i64; 24] {
    core::array::from_fn(|k| if k % 8 == 0 { v[k] } else { -v[k] })
}

#[test]
/// Conjugating the entries takes Wilson's lattice to the Leech lattice of the code.
/// Both are Leech lattices spanned by their short vectors, so one inclusion is enough.
fn golay_code_of_wilsons_lattice() {
    let vectors = golay::leech_short_vectors();
    assert!(vectors
        .iter()
        .all(|v| is_wilson_vector(&conjugate_entries(v))));
    // Without the conjugation this fails.
    assert!(!vectors.iter().all(is_wilson_vector));
}

#[test]
/// The octavian lattice Λ(conj(λ), λ) maps onto the same Leech lattice.
fn golay_coordinates_of_an_octavian_leech_lattice() {
    let r = golay::golay_lambda::<i64>();
    assert_eq!([-1, -1, -1, -1, 1, -1, 1, 1], r.twice_octonion());
    assert_eq!(r * r + r + Octavian::one().scale(2), Octavian::zero());
    let maps_onto = |r: Octavian<i64>| {
        // The basis has the right determinant, so it is enough that it maps inside.
        let basis = Triple::leech_basis(r.conjugate(), r);
        let coordinates = basis.map(|x| golay::golay_coordinates(&x));
        for (x, v) in basis.iter().zip(&coordinates) {
            assert_eq!(8 * x.norm(), v.iter().map(|c| c * c).sum::<i64>());
        }
        coordinates.iter().all(golay::is_leech_vector)
    };
    assert!(maps_onto(r));
    // λ matters only mod 2, and only this class works: 8 of the 576 roots.
    let working: Vec<_> = roots().into_iter().filter(|&r| maps_onto(r)).collect();
    assert_eq!(8, working.len());
    let even = |x: Octavian<i64>| x.coefficients.iter().all(|c| c % 2 == 0);
    assert!(working.iter().all(|&x| even(x - r)));
}

// Polynomials and Jacobi polynomials.

use jacobi::{jacobi, q_polynomial, r_polynomial};
use polynomial::Polynomial;

fn poly(c: &[(i64, i64)]) -> Polynomial<BigRational> {
    Polynomial::new(c.iter().map(|&(n, d)| rational(n, d)).collect())
}

#[test]
/// Ring operations, evaluation and composition of polynomials.
fn test_polynomial_arithmetic() {
    let p = poly(&[(1, 1), (2, 1)]); // 1 + 2x
    let q = poly(&[(-1, 1), (0, 1), (1, 3)]); // -1 + x²/3
    assert_eq!(
        p.clone() * q.clone(),
        poly(&[(-1, 1), (-2, 1), (1, 3), (2, 3)])
    );
    assert_eq!(p.clone() - p.clone(), Polynomial::zero());
    assert_eq!((p.clone() - p.clone()).degree(), None);
    assert_eq!(q.degree(), Some(2));
    assert_eq!(q.evaluate(&rational(3, 1)), rational(2, 1));
    // q(p(x)) = -1 + (1 + 2x)²/3
    assert_eq!(q.compose(&p), poly(&[(-2, 3), (4, 3), (4, 3)]));
    assert_eq!(
        q.compose(&p).evaluate(&rational(1, 1)),
        q.evaluate(&p.evaluate(&rational(1, 1)))
    );
    assert_eq!(format!("{}", q), "1/3*x^2 + -1");
}

#[test]
/// Legendre and Chebyshev cases of the Jacobi polynomials, and the value at 1.
fn test_jacobi_known_values() {
    let zero = rational(0, 1);
    // Legendre: P_2 = (3x² - 1)/2, P_3 = (5x³ - 3x)/2.
    assert_eq!(jacobi(2, &zero, &zero), poly(&[(-1, 2), (0, 1), (3, 2)]));
    assert_eq!(
        jacobi(3, &zero, &zero),
        poly(&[(0, 1), (-3, 2), (0, 1), (5, 2)])
    );
    // P_k^(a,b)(1) = binomial(k + a, k) = (a+1)(a+2)...(a+k)/k!.
    let a = rational(5, 2);
    let b = rational(1, 2);
    for k in 0..6 {
        let expected = (1..=k).fold(rational(1, 1), |p, i| {
            p * (a.clone() + rational(i as i64, 1)) / rational(i as i64, 1)
        });
        assert_eq!(jacobi(k, &a, &b).evaluate(&rational(1, 1)), expected);
    }
}

#[test]
/// Q_k^0(1) is the dimension of the harmonics of degree k, and Q_1² = m_1 + c_1 Q_1 + c_2 Q_2
/// with the standard constants of the three-term recurrence.
fn test_q_polynomial_dimensions() {
    // Projective plane over H (rank 3, degree 4): dimensions 1, 14, 90.
    let dims: Vec<BigRational> = (0..3)
        .map(|k| q_polynomial(k, 0, 3, 4).evaluate(&rational(1, 1)))
        .collect();
    assert_eq!(dims, vec![rational(1, 1), rational(14, 1), rational(90, 1)]);
    // The sphere S^2 (rank 2, degree 2): dimensions 2k + 1.
    for k in 0..6 {
        assert_eq!(
            q_polynomial(k, 0, 2, 2).evaluate(&rational(1, 1)),
            rational(2 * k as i64 + 1, 1)
        );
    }
    for (rho, d) in [(3i64, 1i64), (3, 2), (3, 4), (3, 8), (4, 2), (5, 4), (7, 1)] {
        let q1 = q_polynomial(1, 0, rho as u32, d as u32);
        let q2 = q_polynomial(2, 0, rho as u32, d as u32);
        let m1 = q1.evaluate(&rational(1, 1));
        assert_eq!(m1, rational((rho - 1) * (d * rho + 2), 2));
        let c1 = rational(2 * (rho - 2) * (d * rho + 2), d * rho + 4);
        let c2 = rational(
            2 * rho * (d + 2) * (d * rho + 2),
            (d * rho + 4) * (d * rho + 6),
        );
        let rhs = Polynomial::constant(m1) + q1.scale(&c1) + q2.scale(&c2);
        assert_eq!(q1.clone() * q1, rhs);
    }
}

#[test]
/// R_k^ε is the running sum of the Q_k^ε.
fn test_r_polynomial() {
    let r = r_polynomial(3, 1, 3, 8);
    let sum = (0..=3).fold(Polynomial::zero(), |s, k| s + q_polynomial(k, 1, 3, 8));
    assert_eq!(r, sum);
    assert_eq!(
        q_polynomial(0, 1, 5, 2),
        Polynomial::constant(rational(5, 1))
    );
}

// Simple Euclidean Jordan algebras with ALCO's bases.

use jordan::JordanAlgebra;

fn jordan_q(rank: usize, degree: usize) -> JordanAlgebra<BigRational> {
    JordanAlgebra::simple_euclidean(rank, degree).unwrap()
}

/// A fixed element with small, varied rational coefficients.
fn sample(n: usize, seed: i64) -> Vec<BigRational> {
    (0..n)
        .map(|k| rational(((k as i64 * 7 + seed) % 11) - 5, 1 + (k as i64 + seed) % 3))
        .collect()
}

#[test]
/// Dimensions, the identity, traces, and the parameters that are refused.
fn test_jordan_basics() {
    for (rank, degree, dim) in [
        (2, 1, 3),
        (2, 5, 7),
        (3, 1, 6),
        (3, 2, 9),
        (3, 4, 15),
        (3, 8, 27),
        (4, 4, 28),
    ] {
        let j = jordan_q(rank, degree);
        assert_eq!(j.dimension(), dim);
        let x = sample(dim, 3);
        assert_eq!(j.multiply(&j.one(), &x), x);
        assert_eq!(j.trace(&j.one()), rational(rank as i64, 1));
    }
    assert!(JordanAlgebra::<BigRational>::simple_euclidean(4, 8).is_none());
    assert!(JordanAlgebra::<BigRational>::simple_euclidean(3, 3).is_none());
    assert!(JordanAlgebra::<BigRational>::simple_euclidean(1, 1).is_none());
}

#[test]
/// The Jordan identity (x² ∘ y) ∘ x = x² ∘ (y ∘ x), commutativity, and x ∘ x^# = det(x) · 1.
fn test_jordan_identities() {
    for (rank, degree) in [(2, 3), (3, 2), (3, 4), (3, 8), (4, 2)] {
        let j = jordan_q(rank, degree);
        let n = j.dimension();
        let (x, y) = (sample(n, 1), sample(n, 5));
        let x2 = j.multiply(&x, &x);
        assert_eq!(j.multiply(&x, &y), j.multiply(&y, &x));
        assert_eq!(
            j.multiply(&j.multiply(&x2, &y), &x),
            j.multiply(&x2, &j.multiply(&y, &x))
        );
        let det = j.determinant(&x);
        let expected: Vec<BigRational> = j.one().into_iter().map(|a| a * det.clone()).collect();
        assert_eq!(j.multiply(&x, &j.adjugate(&x)), expected);
        // Cayley–Hamilton: the generic minimal polynomial vanishes at x.
        let p = j.generic_minimal_polynomial(&x);
        let mut value = vec![rational(0, 1); n];
        for (k, c) in p.coefficients().iter().enumerate() {
            for (v, t) in value.iter_mut().zip(j.power(&x, k)) {
                *v = v.clone() + c.clone() * t;
            }
        }
        assert!(value.iter().all(|v| *v == rational(0, 1)));
    }
}

#[test]
/// The Peirce decomposition of a diagonal idempotent e in rank 3: multiplication by e has
/// eigenvalue 1 once, 1/2 on 2d dimensions, and 0 on the rest.
fn test_jordan_peirce() {
    for degree in [1, 2, 4, 8] {
        let j = jordan_q(3, degree);
        let n = j.dimension();
        let e = j.basis_vector(0);
        let (mut ones, mut halves, mut zeros) = (0, 0, 0);
        for i in 0..n {
            // Every basis vector is an eigenvector of multiplication by e.
            let image = j.multiply(&e, &j.basis_vector(i));
            let lambda = image[i].clone();
            let expected: Vec<BigRational> = j
                .basis_vector(i)
                .into_iter()
                .map(|a| a * lambda.clone())
                .collect();
            assert_eq!(image, expected);
            if lambda == rational(1, 1) {
                ones += 1
            } else if lambda == rational(1, 2) {
                halves += 1
            } else {
                assert_eq!(lambda, rational(0, 1));
                zeros += 1
            }
        }
        assert_eq!((ones, halves, zeros), (1, 2 * degree, n - 1 - 2 * degree));
    }
}

#[test]
/// A spin factor with a non-identity Gram matrix: e_1² = 2, so e_1 has determinant -2.
fn test_spin_factor_gram() {
    let gram = vec![
        vec![rational(2, 1), rational(1, 1)],
        vec![rational(1, 1), rational(3, 1)],
    ];
    let j = JordanAlgebra::spin_factor(gram);
    assert_eq!(j.dimension(), 3);
    assert_eq!(
        j.multiply(&j.basis_vector(1), &j.basis_vector(1)),
        vec![rational(2, 1), rational(0, 1), rational(0, 1)]
    );
    assert_eq!(j.determinant(&j.basis_vector(1)), rational(-2, 1));
}

// Exact linear algebra and designs.

use design::Design;

#[test]
/// Solving, inverting and multiplying small rational matrices.
fn test_linalg() {
    let a = vec![
        vec![rational(2, 1), rational(1, 1), rational(0, 1)],
        vec![rational(1, 1), rational(3, 1), rational(1, 1)],
        vec![rational(0, 1), rational(1, 1), rational(4, 1)],
    ];
    let x = linalg::solve(&a, &[rational(3, 1), rational(5, 1), rational(5, 1)]).unwrap();
    assert_eq!(x, vec![rational(1, 1), rational(1, 1), rational(1, 1)]);
    let inv = linalg::inverse(&a).unwrap();
    let id: Vec<Vec<BigRational>> = (0..3)
        .map(|i| (0..3).map(|j| rational((i == j) as i64, 1)).collect())
        .collect();
    assert_eq!(linalg::multiply(&a, &inv), id);
    let singular = vec![
        vec![rational(1, 1), rational(2, 1)],
        vec![rational(2, 1), rational(4, 1)],
    ];
    assert_eq!(
        linalg::solve(&singular, &[rational(1, 1), rational(1, 1)]),
        None
    );
}

#[test]
/// The 27 points of a tight 2-design in the octonionic projective plane form a regular
/// simplex in the 26-dimensional traceless part, so their one angle is 1/3 - 1/39 = 4/13.
fn test_design_27_points() {
    let d = Design::new(3, 8, vec![rational(4, 13)]).unwrap();
    assert_eq!(d.special_bound(), Some(rational(27, 1)));
    let d = d.with_cardinality(27);
    assert_eq!(d.strength(), Some(2));
    assert!(d.is_tight() && d.is_association_scheme());
    assert_eq!(d.subdegrees(), Some(vec![rational(26, 1)]));
    // With fewer points the bound is not attained and the strength is not defined.
    let d = Design::new(3, 8, vec![rational(4, 13)])
        .unwrap()
        .with_cardinality(26);
    assert_eq!(d.strength(), None);
    assert!(!d.is_regular_scheme());
}

#[test]
/// Inputs that do not describe a design are refused, and angle sets are sorted.
fn test_design_inputs() {
    assert!(Design::new(3, 3, vec![rational(1, 4)]).is_none());
    assert!(Design::new(4, 8, vec![rational(1, 4)]).is_none());
    assert!(Design::new(3, 2, vec![rational(1, 1)]).is_none());
    assert!(Design::new(3, 2, vec![rational(-1, 4)]).is_none());
    assert!(Design::<BigRational>::new(3, 2, vec![]).is_none());
    let d = Design::new(4, 2, vec![rational(1, 3), rational(0, 1), rational(1, 3)]).unwrap();
    assert_eq!(d.angles(), &[rational(0, 1), rational(1, 3)]);
    assert!(d.has_orthogonal_points());
    // The first row of the connection coefficients is Q_0 = 1.
    let f = design::connection_coefficients(2, 4, 2);
    assert_eq!(f[0], vec![rational(1, 1), rational(0, 1), rational(0, 1)]);
}

#[test]
/// The regular pentagon in the real projective line: irrational angles cos²36° and cos²72°.
/// Its indicator coefficients are not all positive, so there is no special bound, but unlike
/// ALCO a cardinality can still be given.
fn test_design_pentagon() {
    let d = Design::new(2, 1, vec![Q5::from_ints(5, 1, 8), Q5::from_ints(5, -1, 8)]).unwrap();
    assert!(d.angles()[0] < d.angles()[1]);
    assert!(!d.has_positive_indicator_coefficients());
    assert_eq!(d.special_bound(), None);
    let d = d.with_cardinality(5);
    assert_eq!(
        d.annihilator().unwrap().evaluate(&Q5::one()),
        Q5::from_integer(5)
    );
    assert_eq!(d.strength(), None);
}

// Association-scheme data, checked by identities that do not depend on ALCO.

type Q29d = Quadratic<29>;

/// P Q = Q P = v I; the reduced adjacency matrices multiply by the intersection numbers;
/// the Krein numbers are nonnegative and satisfy Q_il Q_jl = Σ_k q^k_ij Q_kl.
fn check_scheme_identities<F: RealField + std::fmt::Debug>(d: &Design<F>) {
    let v = F::from_integer(d.cardinality().unwrap() as i64);
    let p = d.first_eigenmatrix().unwrap();
    let q = d.second_eigenmatrix().unwrap();
    let n = p.len();
    let v_identity: Vec<Vec<F>> = (0..n)
        .map(|i| {
            (0..n)
                .map(|j| if i == j { v.clone() } else { F::zero() })
                .collect()
        })
        .collect();
    assert_eq!(linalg::multiply(&p, &q), v_identity);
    assert_eq!(linalg::multiply(&q, &p), v_identity);
    let b = d.reduced_adjacency_matrices().unwrap();
    let pk = d.intersection_numbers().unwrap();
    for i in 0..n {
        for j in 0..n {
            let mut sum = vec![vec![F::zero(); n]; n];
            for k in 0..n {
                for r in 0..n {
                    for c in 0..n {
                        sum[r][c] = sum[r][c].clone() + pk[k][i][j].clone() * b[k][r][c].clone();
                    }
                }
            }
            assert_eq!(linalg::multiply(&b[i], &b[j]), sum);
        }
    }
    let krein = d.krein_numbers().unwrap();
    for i in 0..n {
        for j in 0..n {
            for l in 0..n {
                assert!(krein[l][i][j].sign() != std::cmp::Ordering::Less);
                let rhs = (0..n).fold(F::zero(), |s, k| {
                    s + krein[k][i][j].clone() * q[k][l].clone()
                });
                assert_eq!(q[i][l].clone() * q[j][l].clone(), rhs);
            }
        }
    }
}

#[test]
/// One angle, where ALCO fails: a SIC in CP² (9 points, angle 1/4) and the 27-point tight
/// 2-design in OP² (angle 4/13). The scheme is the complete graph.
fn test_scheme_one_angle() {
    for (rank, degree, angle, v, m1) in [
        (3, 2, rational(1, 4), 9, 8),
        (3, 8, rational(4, 13), 27, 26),
    ] {
        let d = Design::new(rank, degree, vec![angle])
            .unwrap()
            .with_cardinality(v);
        assert!(d.is_association_scheme());
        assert_eq!(
            d.multiplicities().unwrap(),
            vec![rational(m1, 1), rational(1, 1)]
        );
        assert_eq!(
            d.valencies().unwrap(),
            vec![rational(v as i64 - 1, 1), rational(1, 1)]
        );
        // The complete graph K_v has eigenvalues v - 1 (once) and -1.
        assert_eq!(
            d.first_eigenmatrix().unwrap()[0],
            vec![rational(-1, 1), rational(v as i64 - 1, 1)]
        );
        check_scheme_identities(&d);
    }
}

#[test]
/// Irrational angles, where ALCO fails: 29 points in HP² with angles (13 ± √29)/42 form a
/// conference graph, whose nontrivial eigenvalues are (-1 ± √29)/2, each with multiplicity 14.
fn test_scheme_irrational_angles() {
    let d = Design::new(
        3,
        4,
        vec![Q29d::from_ints(13, 1, 42), Q29d::from_ints(13, -1, 42)],
    )
    .unwrap()
    .with_cardinality(29);
    assert!(d.is_association_scheme());
    assert_eq!(
        d.multiplicities().unwrap(),
        vec![Q29d::from_integer(14), Q29d::from_integer(14), Q29d::one()]
    );
    assert_eq!(
        d.valencies().unwrap(),
        vec![Q29d::from_integer(14), Q29d::from_integer(14), Q29d::one()]
    );
    let p = d.first_eigenmatrix().unwrap();
    let mut eigenvalues = vec![p[0][0].clone(), p[0][1].clone()];
    eigenvalues.sort();
    assert_eq!(
        eigenvalues,
        vec![Q29d::from_ints(-1, -1, 2), Q29d::from_ints(-1, 1, 2)]
    );
    check_scheme_identities(&d);
    // The regular icosahedron as six lines of the complex projective line, from the ALCO manual.
    let d = Design::new(
        2,
        2,
        vec![rational(0, 1)]
            .into_iter()
            .map(Q5::from_rational)
            .chain([Q5::from_ints(5, -1, 10), Q5::from_ints(5, 1, 10)])
            .collect(),
    )
    .unwrap();
    let v = d.special_bound().unwrap().to_rational().unwrap();
    let d = d.with_cardinality(v.to_integer().try_into().unwrap());
    assert!(d.is_association_scheme());
    check_scheme_identities(&d);
}

#[test]
/// Rational schemes from the reference examples satisfy the same identities, for example the
/// 819-point design in OP² and the 240 roots of E8 on the sphere S^7.
fn test_scheme_identities_rational() {
    let a = |x: &[(i64, i64)]| x.iter().map(|&(n, d)| rational(n, d)).collect::<Vec<_>>();
    for (rank, degree, angles) in [
        (3, 8, a(&[(0, 1), (1, 4), (1, 2)])),
        (2, 7, a(&[(0, 1), (1, 4), (1, 2), (3, 4)])),
        (4, 4, a(&[(1, 9), (1, 3)])),
    ] {
        let d = Design::new(rank, degree, angles).unwrap();
        let v = d.special_bound().unwrap().to_integer().try_into().unwrap();
        let d = d.with_cardinality(v);
        assert!(d.is_association_scheme());
        check_scheme_identities(&d);
    }
}

#[test]
/// Compare the product with the left adjoint matrix, which uses a separate table, and
/// check the conversion to octonion coordinates on the basis.
fn test_product_against_adjoint_matrix() {
    for (x, row) in Octavian::<i32>::basis_vectors().iter().zip(DOUBLED_BASIS) {
        // DOUBLED_BASIS lists the coordinates as i_1, ..., i_6, i_0, 1.
        let u = x.twice_octonion();
        assert_eq!(row, [u[2], u[3], u[4], u[5], u[6], u[7], u[1], u[0]]);
    }
    let samples: Vec<Octavian<i64>> = (1..60i64)
        .map(|n| {
            Octavian::new(std::array::from_fn(|k| {
                (n * n * (k as i64 + 3)) % 1009 - 504
            }))
        })
        .collect();
    for x in &samples {
        let matrix = x.left_adjoint_matrix();
        for y in &samples {
            let expected =
                matrix.map(|row| row.iter().zip(y.coefficients).map(|(a, b)| a * b).sum());
            assert_eq!(Octavian::new(expected), *x * *y);
        }
    }
}

#[test]
/// Compare the reflection of a triple with multiplication by the matrix I - 2[r].
fn test_reflection_against_matrix() {
    let one = Octavian::one();
    let units = Octavian::<i64>::unit_vectors();
    for r in roots().iter().step_by(48) {
        let mirror = Triple::new(one, one, *r);
        for k in 0..230 {
            // Multiplying by 2 makes every reflection integral, since N(mirror) = 4.
            let x = Triple([units[k], units[k + 5], units[k + 9]].map(|u| u.scale(2)));
            let matrix = Albert::one().scale(4) - mirror.gram().scale(2);
            assert_eq!(
                x.times(&matrix),
                Triple(x.reflect(&mirror).unwrap().0.map(|u| u.scale(4)))
            );
        }
    }
}
