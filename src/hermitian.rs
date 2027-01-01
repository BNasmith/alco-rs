//! Hermitian matrices over orders in composition algebras, as integral Jordan rings.
//!
//! # Orders
//! An [`Order`] is a ring R that is a free Z-module of finite rank m, given by its structure
//! constants in a Z-basis e_0, …, e_{m-1}, together with its involution x ↦ x̄. Elements
//! are vectors of m integers. Six orders are built in:
//!
//! | constructor | R | m | real subring R₀ = {x : x̄ = x} |
//! |---|---|---|---|
//! | [`Order::integers`] | Z | 1 | Z |
//! | [`Order::gaussian`] | Z[i] | 2 | Z |
//! | [`Order::eisenstein`] | Z[ω], ω² + ω + 1 = 0 | 2 | Z |
//! | [`Order::hurwitz`] | Hurwitz quaternions | 4 | Z |
//! | [`Order::icosian`] | icosians over Z[φ] | 8 | Z[φ] |
//! | [`Order::octavian`] | octavian integers | 8 | Z |
//!
//! The icosian and octavian orders take their structure constants from
//! [`crate::icosian::Icosian`] and [`crate::octavian::Octavian`], so their coordinates are the
//! ones used there. The icosian Z-basis is b_0, φb_0, b_1, φb_1, … for the icosian basis b_k.
//!
//! Each order also carries the rational trace t(x) = Tr_{K₀/Q}(x + x̄), where K₀ = R₀ ⊗ Q.
//! Then t(x ȳ) is an even, positive definite integral form on R: twice the norm form for
//! every order but the icosians, where it is twice Tr_{Q(√5)/Q} of the norm.
//!
//! # Hermitian matrices
//! [`HermitianMatrices`] is Herm(n, R), the n × n matrices x with x_ji = x̄_ij and diagonal
//! in R₀. It is closed under
//! - xy + yx, twice the Jordan product x ∘ y ([`HermitianMatrices::twice_jordan`]);
//! - the quadratic map P(a)x = 2a ∘ (a ∘ x) − a² ∘ x ([`HermitianMatrices::quadratic`]), which
//!   is axa when R is associative.
//!
//! For the octavians only n ≤ 3 gives a Jordan algebra, and [`HermitianMatrices::new`]
//! refuses larger n. For n = 3 this is the Albert ring of [`crate::albert`], and the tests
//! compare the two implementations.
//!
//! The trace form T(x, y) = Tr_{K₀/Q} tr(x ∘ y) ([`HermitianMatrices::trace_form`]) is
//! integral and positive definite. The generic norm ([`HermitianMatrices::determinant`]) is
//! computed from the traces of powers by Newton's identities. It is the ordinary determinant
//! over Z, Z[i] and Z[ω], the Moore determinant over the quaternion orders, and the
//! determinant of [`crate::albert`] over the octavians.
//!
//! # Coordinates
//! [`HermitianMatrices::coordinates`] lists the coordinates of each diagonal entry in a
//! Z-basis of R₀, then the coordinates of the entries x_ij with i < j, row by row.
//!
//! # Size of numbers
//! Elements and matrices use `i64`; overflow checks in release builds stop the program
//! rather than give a wrong answer. Determinants use exact big rationals.

use crate::field::BigRational;
use crate::golden::Golden;
use crate::icosian::Icosian;
use crate::octavian::Octavian;
use num_bigint::BigInt;
use num_traits::{One, Zero};

/// An element of an order: its integer coordinates in the order's Z-basis.
pub type Element = Vec<i64>;

/// A square matrix of elements of an order, not necessarily Hermitian.
pub type Matrix = Vec<Vec<Element>>;

/// An order in a composition algebra, given by structure constants in a Z-basis.
#[derive(Clone, Debug)]
pub struct Order {
    name: &'static str,
    /// `products[i][j]` holds e_i e_j.
    products: Vec<Vec<Element>>,
    /// `conjugates[i]` holds conj(e_i).
    conjugates: Vec<Element>,
    one: Element,
    /// `trace[i]` = t(e_i) = Tr_{K₀/Q}(e_i + conj(e_i)).
    trace: Vec<i64>,
    /// A Z-basis of the real subring R₀ = {x : conj(x) = x}.
    real_basis: Vec<Element>,
    associative: bool,
    degree: usize,
}

fn unit_vector(m: usize, k: usize) -> Element {
    let mut v = vec![0; m];
    v[k] = 1;
    v
}

fn rational(n: i64) -> BigRational {
    BigRational::from_integer(BigInt::from(n))
}

/// The integer coefficients c with Σ c_k basis_k = v, or `None` if there are none.
/// The basis vectors must be linearly independent. Exact elimination over Q.
fn express(basis: &[Element], v: &[i64]) -> Option<Element> {
    let k = basis.len();
    let m = v.len();
    // Rows are coordinates: the augmented system [B | v] with B of size m × k.
    let mut rows: Vec<Vec<BigRational>> = (0..m)
        .map(|i| {
            let mut r: Vec<BigRational> = (0..k).map(|j| rational(basis[j][i])).collect();
            r.push(rational(v[i]));
            r
        })
        .collect();
    let mut pivot_row = 0;
    for col in 0..k {
        let p = (pivot_row..m).find(|&r| !rows[r][col].is_zero());
        let p = p.expect("basis vectors are dependent");
        rows.swap(pivot_row, p);
        let inv = BigRational::one() / rows[pivot_row][col].clone();
        for e in rows[pivot_row].iter_mut() {
            *e = e.clone() * inv.clone();
        }
        let pr = rows[pivot_row].clone();
        for (r, row) in rows.iter_mut().enumerate() {
            if r != pivot_row && !row[col].is_zero() {
                let f = row[col].clone();
                for (e, q) in row.iter_mut().zip(&pr) {
                    *e = e.clone() - f.clone() * q.clone();
                }
            }
        }
        pivot_row += 1;
    }
    // The remaining rows must be consistent.
    if rows[k..].iter().any(|r| !r[k].is_zero()) {
        return None;
    }
    let c: Vec<BigRational> = (0..k).map(|i| rows[i][k].clone()).collect();
    if c.iter().any(|x| !x.is_integer()) {
        return None;
    }
    Some(c.iter().map(|x| i64::try_from(x.to_integer()).unwrap()).collect())
}

/// The Hamilton product of quaternions in coordinates 1, i, j, k.
fn quaternion_product(x: [i64; 4], y: [i64; 4]) -> [i64; 4] {
    let [a, b, c, d] = x;
    let [e, f, g, h] = y;
    [
        a * e - b * f - c * g - d * h,
        a * f + b * e + c * h - d * g,
        a * g - b * h + c * e + d * f,
        a * h + b * g - c * f + d * e,
    ]
}

impl Order {
    /// The rational integers Z, with the trivial involution.
    pub fn integers() -> Self {
        Order {
            name: "Z",
            products: vec![vec![vec![1]]],
            conjugates: vec![vec![1]],
            one: vec![1],
            trace: vec![2],
            real_basis: vec![vec![1]],
            associative: true,
            degree: 1,
        }
    }

    /// The Gaussian integers Z[i], with basis 1, i.
    pub fn gaussian() -> Self {
        Order {
            name: "Z[i]",
            products: vec![vec![vec![1, 0], vec![0, 1]], vec![vec![0, 1], vec![-1, 0]]],
            conjugates: vec![vec![1, 0], vec![0, -1]],
            one: vec![1, 0],
            trace: vec![2, 0],
            real_basis: vec![vec![1, 0]],
            associative: true,
            degree: 2,
        }
    }

    /// The Eisenstein integers Z[ω], with basis 1, ω, where ω² = −1 − ω.
    pub fn eisenstein() -> Self {
        Order {
            name: "Z[w]",
            products: vec![vec![vec![1, 0], vec![0, 1]], vec![vec![0, 1], vec![-1, -1]]],
            conjugates: vec![vec![1, 0], vec![-1, -1]],
            one: vec![1, 0],
            trace: vec![2, -1],
            real_basis: vec![vec![1, 0]],
            associative: true,
            degree: 2,
        }
    }

    /// The Hurwitz quaternions, with basis 1, i, j, h = (1 + i + j + k)/2.
    pub fn hurwitz() -> Self {
        // Twice each basis vector, in coordinates 1, i, j, k.
        let twice: [[i64; 4]; 4] = [[2, 0, 0, 0], [0, 2, 0, 0], [0, 0, 2, 0], [1, 1, 1, 1]];
        let basis: Vec<Element> = twice.iter().map(|t| t.to_vec()).collect();
        // From twice-coordinates of x to coordinates in the basis.
        let coords = |t: [i64; 4]| express(&basis, &t).expect("not a Hurwitz quaternion");
        let products = (0..4)
            .map(|i| {
                (0..4)
                    .map(|j| {
                        // 2(xy) = (2x)(2y)/2.
                        let p = quaternion_product(twice[i], twice[j]);
                        assert!(p.iter().all(|c| c % 2 == 0));
                        coords(p.map(|c| c / 2))
                    })
                    .collect()
            })
            .collect();
        let conjugates = (0..4)
            .map(|i| {
                let [a, b, c, d] = twice[i];
                coords([a, -b, -c, -d])
            })
            .collect();
        Order {
            name: "Hurwitz",
            products,
            conjugates,
            one: unit_vector(4, 0),
            // x + conj(x) is the real part of 2x.
            trace: twice.iter().map(|t| t[0]).collect(),
            real_basis: vec![unit_vector(4, 0)],
            associative: true,
            degree: 4,
        }
    }

    /// The icosian ring, a maximal order over Z[φ], with Z-basis b_0, φb_0, …, b_3, φb_3
    /// for the basis b_k of [`Icosian`].
    pub fn icosian() -> Self {
        type I = Icosian<Golden<i64>>;
        let to_z = |x: &I| -> Element {
            x.coefficients.iter().flat_map(|g| g.coefficients).collect()
        };
        let phi = Golden::new(0i64, 1);
        let basis: Vec<I> = I::basis_vectors()
            .into_iter()
            .flat_map(|b| [b, b.scale(phi)])
            .collect();
        let products = basis
            .iter()
            .map(|x| basis.iter().map(|y| to_z(&(*x * *y))).collect())
            .collect();
        let conjugates = basis.iter().map(|x| to_z(&x.conjugate())).collect();
        // Tr_{Q(√5)/Q}(a + bφ) = 2a + b.
        let trace = basis
            .iter()
            .map(|x| {
                let [a, b] = x.trace().coefficients;
                2 * a + b
            })
            .collect();
        let one = I::one();
        Order {
            name: "icosian",
            products,
            conjugates,
            one: to_z(&one),
            trace,
            real_basis: vec![to_z(&one), to_z(&one.scale(phi))],
            associative: true,
            degree: 4,
        }
    }

    /// The octavian integers, in the E8 coordinates of [`Octavian`]. Not associative.
    pub fn octavian() -> Self {
        type O = Octavian<i64>;
        let basis = O::basis_vectors();
        let products = basis
            .iter()
            .map(|x| basis.iter().map(|y| (*x * *y).coefficients.to_vec()).collect())
            .collect();
        let conjugates = basis.iter().map(|x| x.conjugate().coefficients.to_vec()).collect();
        let one = O::one().coefficients.to_vec();
        Order {
            name: "octavian",
            products,
            conjugates,
            one: one.clone(),
            trace: basis.iter().map(|x| x.trace()).collect(),
            real_basis: vec![one],
            associative: false,
            degree: 8,
        }
    }

    pub fn name(&self) -> &'static str {
        self.name
    }

    /// The rank m of the order as a Z-module.
    pub fn rank(&self) -> usize {
        self.one.len()
    }

    /// The dimension over R of the composition algebra: 1, 2, 4 or 8.
    pub fn degree(&self) -> usize {
        self.degree
    }

    pub fn is_associative(&self) -> bool {
        self.associative
    }

    /// A Z-basis of the real subring R₀.
    pub fn real_basis(&self) -> &[Element] {
        &self.real_basis
    }

    pub fn zero(&self) -> Element {
        vec![0; self.rank()]
    }

    pub fn one(&self) -> Element {
        self.one.clone()
    }

    pub fn add(&self, x: &[i64], y: &[i64]) -> Element {
        x.iter().zip(y).map(|(a, b)| a + b).collect()
    }

    pub fn sub(&self, x: &[i64], y: &[i64]) -> Element {
        x.iter().zip(y).map(|(a, b)| a - b).collect()
    }

    pub fn neg(&self, x: &[i64]) -> Element {
        x.iter().map(|a| -a).collect()
    }

    pub fn scale(&self, x: &[i64], t: i64) -> Element {
        x.iter().map(|a| a * t).collect()
    }

    pub fn is_zero(&self, x: &[i64]) -> bool {
        x.iter().all(|&a| a == 0)
    }

    pub fn mul(&self, x: &[i64], y: &[i64]) -> Element {
        let mut z = self.zero();
        for (i, &a) in x.iter().enumerate() {
            if a == 0 {
                continue;
            }
            for (j, &b) in y.iter().enumerate() {
                if b == 0 {
                    continue;
                }
                for (zk, &p) in z.iter_mut().zip(&self.products[i][j]) {
                    *zk += a * b * p;
                }
            }
        }
        z
    }

    pub fn conjugate(&self, x: &[i64]) -> Element {
        let mut z = self.zero();
        for (i, &a) in x.iter().enumerate() {
            for (zk, &c) in z.iter_mut().zip(&self.conjugates[i]) {
                *zk += a * c;
            }
        }
        z
    }

    /// The rational trace t(x) = Tr_{K₀/Q}(x + x̄).
    pub fn trace(&self, x: &[i64]) -> i64 {
        x.iter().zip(&self.trace).map(|(a, t)| a * t).sum()
    }

    /// The form t(x ȳ). It is twice the norm form, traced down to Q.
    pub fn inner_product(&self, x: &[i64], y: &[i64]) -> i64 {
        self.trace(&self.mul(x, &self.conjugate(y)))
    }

    /// The coordinates of a real element in [`Order::real_basis`], or `None` if x is not in R₀.
    pub fn real_coordinates(&self, x: &[i64]) -> Option<Element> {
        express(&self.real_basis, x)
    }

    /// The element with the given coordinates in the real basis.
    pub fn from_real_coordinates(&self, c: &[i64]) -> Element {
        let mut x = self.zero();
        for (ck, b) in c.iter().zip(&self.real_basis) {
            x = self.add(&x, &self.scale(b, *ck));
        }
        x
    }

    /// Product of elements with rational coordinates.
    fn mul_rational(&self, x: &[BigRational], y: &[BigRational]) -> Vec<BigRational> {
        let m = self.rank();
        let mut z = vec![rational(0); m];
        for i in 0..m {
            if x[i].is_zero() {
                continue;
            }
            for j in 0..m {
                if y[j].is_zero() {
                    continue;
                }
                for k in 0..m {
                    let p = self.products[i][j][k];
                    if p != 0 {
                        z[k] = z[k].clone() + x[i].clone() * y[j].clone() * rational(p);
                    }
                }
            }
        }
        z
    }
}

/// The Jordan ring Herm(n, R) of n × n Hermitian matrices over an order R.
#[derive(Clone, Debug)]
pub struct HermitianMatrices<'a> {
    order: &'a Order,
    n: usize,
}

impl<'a> HermitianMatrices<'a> {
    /// Herm(n, R), or `None` for a non-associative order with n > 3, which is not a Jordan
    /// algebra.
    pub fn new(order: &'a Order, n: usize) -> Option<Self> {
        (n >= 1 && (order.associative || n <= 3)).then_some(HermitianMatrices { order, n })
    }

    pub fn order(&self) -> &Order {
        self.order
    }

    /// The size n of the matrices.
    pub fn size(&self) -> usize {
        self.n
    }

    /// The rank of Herm(n, R) as a Z-module: n m₀ + n(n − 1)m/2.
    pub fn dimension(&self) -> usize {
        let (n, m) = (self.n, self.order.rank());
        n * self.order.real_basis.len() + n * (n - 1) / 2 * m
    }

    pub fn zero(&self) -> Matrix {
        vec![vec![self.order.zero(); self.n]; self.n]
    }

    pub fn identity(&self) -> Matrix {
        let mut x = self.zero();
        for i in 0..self.n {
            x[i][i] = self.order.one();
        }
        x
    }

    /// Whether x is Hermitian, with diagonal entries in R₀.
    pub fn is_hermitian(&self, x: &Matrix) -> bool {
        let o = self.order;
        (0..self.n).all(|i| {
            (0..self.n).all(|j| x[j][i] == o.conjugate(&x[i][j]))
                && o.real_coordinates(&x[i][i]).is_some()
        })
    }

    /// The coordinates of a Hermitian matrix: diagonal entries in the real basis, then the
    /// entries above the diagonal, row by row. Panics if x is not Hermitian.
    pub fn coordinates(&self, x: &Matrix) -> Vec<i64> {
        assert!(self.is_hermitian(x), "not a Hermitian matrix");
        let o = self.order;
        let mut c = Vec::with_capacity(self.dimension());
        for i in 0..self.n {
            c.extend(o.real_coordinates(&x[i][i]).unwrap());
        }
        for i in 0..self.n {
            for j in i + 1..self.n {
                c.extend(x[i][j].iter().copied());
            }
        }
        c
    }

    /// The Hermitian matrix with the given coordinates.
    pub fn from_coordinates(&self, c: &[i64]) -> Matrix {
        assert_eq!(c.len(), self.dimension());
        let o = self.order;
        let (m0, m) = (o.real_basis.len(), o.rank());
        let mut x = self.zero();
        for i in 0..self.n {
            x[i][i] = o.from_real_coordinates(&c[i * m0..(i + 1) * m0]);
        }
        let mut k = self.n * m0;
        for i in 0..self.n {
            for j in i + 1..self.n {
                x[i][j] = c[k..k + m].to_vec();
                x[j][i] = o.conjugate(&x[i][j]);
                k += m;
            }
        }
        x
    }

    /// The i-th basis element, for i < [`HermitianMatrices::dimension`].
    pub fn basis_element(&self, i: usize) -> Matrix {
        self.from_coordinates(&unit_vector(self.dimension(), i))
    }

    pub fn add(&self, x: &Matrix, y: &Matrix) -> Matrix {
        let o = self.order;
        x.iter().zip(y).map(|(r, s)| r.iter().zip(s).map(|(a, b)| o.add(a, b)).collect()).collect()
    }

    pub fn sub(&self, x: &Matrix, y: &Matrix) -> Matrix {
        let o = self.order;
        x.iter().zip(y).map(|(r, s)| r.iter().zip(s).map(|(a, b)| o.sub(a, b)).collect()).collect()
    }

    pub fn scale(&self, x: &Matrix, t: i64) -> Matrix {
        let o = self.order;
        x.iter().map(|r| r.iter().map(|a| o.scale(a, t)).collect()).collect()
    }

    /// The matrix product xy, with entries Σ_k x_ik y_kj.
    pub fn multiply(&self, x: &Matrix, y: &Matrix) -> Matrix {
        let o = self.order;
        (0..self.n)
            .map(|i| {
                (0..self.n)
                    .map(|j| {
                        (0..self.n).fold(o.zero(), |s, k| o.add(&s, &o.mul(&x[i][k], &y[k][j])))
                    })
                    .collect()
            })
            .collect()
    }

    /// xy + yx, twice the Jordan product.
    pub fn twice_jordan(&self, x: &Matrix, y: &Matrix) -> Matrix {
        self.add(&self.multiply(x, y), &self.multiply(y, x))
    }

    /// The quadratic map P(a)x = 2a ∘ (a ∘ x) − a² ∘ x, which is axa when R is associative.
    /// It is computed as ½[a(ax + xa) + (ax + xa)a − a²x − xa²], and the halving is exact.
    pub fn quadratic(&self, a: &Matrix, x: &Matrix) -> Matrix {
        let o = self.order;
        let s = self.twice_jordan(a, x);
        let a2 = self.multiply(a, a);
        let t = self.sub(
            &self.add(&self.multiply(a, &s), &self.multiply(&s, a)),
            &self.add(&self.multiply(&a2, x), &self.multiply(x, &a2)),
        );
        t.iter()
            .map(|r| {
                r.iter()
                    .map(|e| {
                        assert!(e.iter().all(|c| c % 2 == 0), "P(a)x is not integral");
                        o.scale(e, 1).iter().map(|c| c / 2).collect()
                    })
                    .collect()
            })
            .collect()
    }

    /// The trace form T(x, y) = Tr_{K₀/Q} tr(x ∘ y) of Hermitian matrices. It is
    /// Σ_i Tr(x_ii y_ii) + Σ_{i<j} t(x_ij conj(y_ij)).
    pub fn trace_form(&self, x: &Matrix, y: &Matrix) -> i64 {
        let o = self.order;
        let mut sum = 0;
        for i in 0..self.n {
            let d = o.trace(&o.mul(&x[i][i], &y[i][i]));
            assert!(d % 2 == 0);
            sum += d / 2;
            for j in i + 1..self.n {
                sum += o.inner_product(&x[i][j], &y[i][j]);
            }
        }
        sum
    }

    /// The Gram matrix of [`HermitianMatrices::trace_form`] twisted by a:
    /// entry (i, j) is T(P(a)e_i, e_j) for the basis elements e_i. This is the trace form of
    /// the a-isotope Herm(n, R)^(a) when det a = 1.
    pub fn isotope_gram(&self, a: &Matrix) -> Vec<Vec<i64>> {
        let basis: Vec<Matrix> = (0..self.dimension()).map(|i| self.basis_element(i)).collect();
        let images: Vec<Matrix> = basis.iter().map(|e| self.quadratic(a, e)).collect();
        images
            .iter()
            .map(|pe| basis.iter().map(|f| self.trace_form(pe, f)).collect())
            .collect()
    }

    /// The Hermitian matrix v†v with entries conj(v_i) v_j. It has rank one when v ≠ 0 and
    /// the entries of v lie in an associative subalgebra.
    pub fn rank_one(&self, v: &[Element]) -> Matrix {
        let o = self.order;
        (0..self.n)
            .map(|i| (0..self.n).map(|j| o.mul(&o.conjugate(&v[i]), &v[j])).collect())
            .collect()
    }

    /// Whether x has rank at most one: x² = tr(x) x. (If x ≠ 0 satisfies this, its
    /// eigenvalues lie in {0, tr x} and sum to tr x.)
    pub fn has_rank_at_most_one(&self, x: &Matrix) -> bool {
        let o = self.order;
        let t = (0..self.n).fold(o.zero(), |s, i| o.add(&s, &x[i][i]));
        let tx: Matrix = x.iter().map(|r| r.iter().map(|e| o.mul(&t, e)).collect()).collect();
        self.multiply(x, x) == tx
    }

    /// The Hermitian form v a w† = Σ_{i,j} (v_i a_ij) conj(w_j), for associative R.
    pub fn hermitian_form(&self, a: &Matrix, v: &[Element], w: &[Element]) -> Element {
        let o = self.order;
        assert!(o.associative, "the Hermitian form needs an associative order");
        let mut s = o.zero();
        for i in 0..self.n {
            for j in 0..self.n {
                s = o.add(&s, &o.mul(&o.mul(&v[i], &a[i][j]), &o.conjugate(&w[j])));
            }
        }
        s
    }

    /// The coefficients e_1, …, e_n of the generic characteristic polynomial
    /// λⁿ − e_1 λⁿ⁻¹ + e_2 λⁿ⁻² − … of a Hermitian matrix x, as elements of R₀ ⊗ Q with
    /// coordinates in the order's basis. From the power traces p_k = Re tr(x^k) by Newton's
    /// identities k e_k = Σ_{i=1}^{k} (−1)^{i−1} e_{k−i} p_i. The powers x^k = x x^{k−1} are
    /// matrix products; Re tr of such a product equals the trace of the Jordan power, also
    /// over the octavians (n ≤ 3).
    pub fn characteristic_coefficients(&self, x: &Matrix) -> Vec<Vec<BigRational>> {
        let o = self.order;
        let m = o.rank();
        let half = BigRational::new(1.into(), 2.into());
        // p_k as rational elements: the real part (z + z̄)/2 of the trace z of x^k.
        let mut p: Vec<Vec<BigRational>> = Vec::with_capacity(self.n);
        let mut power = x.clone();
        for k in 1..=self.n {
            if k > 1 {
                power = self.multiply(x, &power);
            }
            let z = (0..self.n).fold(o.zero(), |s, i| o.add(&s, &power[i][i]));
            let re = o.add(&z, &o.conjugate(&z));
            p.push(re.iter().map(|&c| rational(c) * half.clone()).collect());
        }
        let one: Vec<BigRational> = o.one.iter().map(|&c| rational(c)).collect();
        let mut e: Vec<Vec<BigRational>> = vec![one];
        for k in 1..=self.n {
            let mut s = vec![rational(0); m];
            for i in 1..=k {
                let term = o.mul_rational(&e[k - i], &p[i - 1]);
                let sign = if i % 2 == 1 { BigRational::one() } else { -BigRational::one() };
                for (a, b) in s.iter_mut().zip(term) {
                    *a = a.clone() + sign.clone() * b;
                }
            }
            let inv = BigRational::new(1.into(), BigInt::from(k as i64));
            e.push(s.into_iter().map(|a| a * inv.clone()).collect());
        }
        e.remove(0);
        e
    }

    /// The generic norm (determinant) of a Hermitian matrix, an element of R₀. Panics if it
    /// is not integral, which cannot happen for matrices over the order.
    pub fn determinant(&self, x: &Matrix) -> Element {
        let e = self.characteristic_coefficients(x);
        e[self.n - 1]
            .iter()
            .map(|c| {
                assert!(c.is_integer(), "non-integral determinant");
                i64::try_from(c.to_integer()).expect("determinant too large")
            })
            .collect()
    }

    /// Whether the determinant of x is 1.
    pub fn has_determinant_one(&self, x: &Matrix) -> bool {
        self.determinant(x) == self.order.one
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::albert::Albert;

    fn all_orders() -> Vec<Order> {
        vec![
            Order::integers(),
            Order::gaussian(),
            Order::eisenstein(),
            Order::hurwitz(),
            Order::icosian(),
            Order::octavian(),
        ]
    }

    /// A small pseudo-random generator, for repeatable test inputs.
    struct Lcg(u64);
    impl Lcg {
        fn next(&mut self, lo: i64, hi: i64) -> i64 {
            self.0 = self.0.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            lo + ((self.0 >> 33) % ((hi - lo + 1) as u64)) as i64
        }
        fn element(&mut self, o: &Order) -> Element {
            (0..o.rank()).map(|_| self.next(-1, 1)).collect()
        }
        fn hermitian(&mut self, h: &HermitianMatrices) -> Matrix {
            let c: Vec<i64> = (0..h.dimension()).map(|_| self.next(-1, 1)).collect();
            h.from_coordinates(&c)
        }
    }

    #[test]
    fn orders_are_rings_with_involution() {
        for o in all_orders() {
            let m = o.rank();
            let e: Vec<Element> = (0..m).map(|k| unit_vector(m, k)).collect();
            for x in &e {
                assert_eq!(o.mul(&o.one, x), *x, "{}", o.name);
                assert_eq!(o.mul(x, &o.one), *x, "{}", o.name);
                assert_eq!(o.conjugate(&o.conjugate(x)), *x, "{}", o.name);
                for y in &e {
                    // conj(xy) = conj(y) conj(x).
                    assert_eq!(
                        o.conjugate(&o.mul(x, y)),
                        o.mul(&o.conjugate(y), &o.conjugate(x)),
                        "{}",
                        o.name
                    );
                    for z in &e {
                        let (l, r) = (o.mul(&o.mul(x, y), z), o.mul(x, &o.mul(y, z)));
                        if o.associative {
                            assert_eq!(l, r, "{}", o.name);
                        }
                    }
                    // Alternative laws hold in every case: (xx)y = x(xy).
                    assert_eq!(o.mul(&o.mul(x, x), y), o.mul(x, &o.mul(x, y)), "{}", o.name);
                }
            }
        }
        // The octavians are not associative.
        let o = Order::octavian();
        let e: Vec<Element> = (0..8).map(|k| unit_vector(8, k)).collect();
        assert!(e.iter().any(|x| e.iter().any(|y| e
            .iter()
            .any(|z| o.mul(&o.mul(x, y), z) != o.mul(x, &o.mul(y, z))))));
    }

    #[test]
    fn norm_form_is_multiplicative_and_traces_agree() {
        let mut g = Lcg(1);
        for o in all_orders() {
            for _ in 0..50 {
                let (x, y) = (g.element(&o), g.element(&o));
                // x conj(x) is real, and t(xy ȳ x̄) = t(x x̄ · y ȳ) / … via the norm:
                let nx = o.mul(&x, &o.conjugate(&x));
                assert!(o.real_coordinates(&nx).is_some(), "{}", o.name);
                let ny = o.mul(&y, &o.conjugate(&y));
                let xy = o.mul(&x, &y);
                let nxy = o.mul(&xy, &o.conjugate(&xy));
                assert_eq!(nxy, o.mul(&nx, &ny), "{}", o.name);
                assert_eq!(o.inner_product(&x, &x), o.trace(&nx), "{}", o.name);
            }
            // t(1) = 2 [K₀ : Q].
            assert_eq!(o.trace(&o.one), 2 * o.real_basis.len() as i64, "{}", o.name);
        }
    }

    #[test]
    fn unit_counts() {
        // Elements with t(x x̄) = 2 [K₀ : Q] in a box of coordinates: the units.
        let expected = [("Z", 2), ("Z[i]", 4), ("Z[w]", 6), ("Hurwitz", 24)];
        for (o, (name, count)) in all_orders().into_iter().zip(expected) {
            assert_eq!(o.name, name);
            let m = o.rank() as u32;
            let mut found = 0;
            for code in 0..5i64.pow(m) {
                let x: Element = (0..m).map(|k| (code / 5i64.pow(k)) % 5 - 2).collect();
                if o.inner_product(&x, &x) == 2 {
                    found += 1;
                }
            }
            assert_eq!(found, count, "{name}");
        }
        // The 240 octavian units and 120 icosian units have norm form 2 and 4.
        let o = Order::octavian();
        for u in Octavian::<i64>::unit_vectors() {
            assert_eq!(o.inner_product(&u.coefficients, &u.coefficients), 2);
        }
        let o = Order::icosian();
        for u in Icosian::<Golden<i64>>::unit_vectors() {
            let x: Element = u.coefficients.iter().flat_map(|g| g.coefficients).collect();
            assert_eq!(o.inner_product(&x, &x), 4);
        }
    }

    #[test]
    fn dimensions() {
        let cases = [(0, 8, 36), (1, 3, 9), (2, 6, 36), (3, 5, 45), (4, 3, 30), (5, 3, 27)];
        let orders = all_orders();
        for (k, n, d) in cases {
            assert_eq!(HermitianMatrices::new(&orders[k], n).unwrap().dimension(), d);
        }
        assert!(HermitianMatrices::new(&orders[5], 4).is_none());
    }

    #[test]
    fn coordinates_round_trip() {
        let mut g = Lcg(2);
        for o in all_orders() {
            let h = HermitianMatrices::new(&o, 3).unwrap();
            for _ in 0..10 {
                let x = g.hermitian(&h);
                assert!(h.is_hermitian(&x));
                assert_eq!(h.from_coordinates(&h.coordinates(&x)), x);
            }
        }
    }

    /// Cartan matrices over Z: det A_n = n + 1, det D_n = 4, det E_8 = 1.
    #[test]
    fn integer_determinants() {
        let z = Order::integers();
        let cartan = |n: usize, edges: &[(usize, usize)]| -> Matrix {
            let mut a = vec![vec![vec![0]; n]; n];
            for i in 0..n {
                a[i][i] = vec![2];
            }
            for &(i, j) in edges {
                a[i][j] = vec![-1];
                a[j][i] = vec![-1];
            }
            a
        };
        let h = HermitianMatrices::new(&z, 8).unwrap();
        let a8: Vec<(usize, usize)> = (0..7).map(|i| (i, i + 1)).collect();
        assert_eq!(h.determinant(&cartan(8, &a8)), vec![9]);
        let d8 = [(0, 1), (1, 2), (2, 3), (3, 4), (4, 5), (5, 6), (5, 7)];
        assert_eq!(h.determinant(&cartan(8, &d8)), vec![4]);
        let e8 = [(0, 1), (1, 2), (2, 3), (3, 4), (4, 5), (5, 6), (4, 7)];
        assert_eq!(h.determinant(&cartan(8, &e8)), vec![1]);
    }

    /// The Gaussian Hermitian matrix [[2, 1 + i], [1 − i, 2]] has determinant 4 − 2 = 2.
    #[test]
    fn small_hermitian_determinants() {
        let g = Order::gaussian();
        let h = HermitianMatrices::new(&g, 2).unwrap();
        let x = vec![vec![vec![2, 0], vec![1, 1]], vec![vec![1, -1], vec![2, 0]]];
        assert_eq!(h.determinant(&x), vec![2, 0]);
        // Over the Hurwitz order, [[2, h], [h̄, 1]] has Moore determinant 2 − N(h) = 1.
        let q = Order::hurwitz();
        let hq = HermitianMatrices::new(&q, 2).unwrap();
        let hh = unit_vector(4, 3);
        let x = vec![vec![q.scale(&q.one, 2), hh.clone()], vec![q.conjugate(&hh), q.one()]];
        assert_eq!(hq.determinant(&x), q.one());
    }

    /// P(a)x = axa over associative orders, and det P(a)x = det(a)² det(x) everywhere.
    #[test]
    fn quadratic_map() {
        let mut g = Lcg(3);
        for o in all_orders() {
            for n in [2, 3, 4] {
                let Some(h) = HermitianMatrices::new(&o, n) else { continue };
                for _ in 0..5 {
                    let (a, x) = (g.hermitian(&h), g.hermitian(&h));
                    let p = h.quadratic(&a, &x);
                    assert!(h.is_hermitian(&p));
                    if o.associative {
                        assert_eq!(p, h.multiply(&h.multiply(&a, &x), &a), "{}", o.name);
                    }
                    let (da, dx, dp) = (h.determinant(&a), h.determinant(&x), h.determinant(&p));
                    assert_eq!(dp, o.mul(&o.mul(&da, &da), &dx), "{} n={n}", o.name);
                }
            }
        }
    }

    /// Against the separate implementation in `albert`.
    #[test]
    fn octavian_case_agrees_with_albert() {
        let o = Order::octavian();
        let h = HermitianMatrices::new(&o, 3).unwrap();
        let to_matrix = |x: &Albert<i64>| -> Matrix {
            x.matrix().iter().map(|r| r.iter().map(|e| e.coefficients.to_vec()).collect()).collect()
        };
        let mut g = Lcg(4);
        for _ in 0..30 {
            let rx: [i64; 27] = core::array::from_fn(|_| g.next(-1, 1));
            let ry: [i64; 27] = core::array::from_fn(|_| g.next(-1, 1));
            let (x, y) = (Albert::from_coordinates(rx), Albert::from_coordinates(ry));
            let (mx, my) = (to_matrix(&x), to_matrix(&y));
            assert!(h.is_hermitian(&mx));
            assert_eq!(h.determinant(&mx), o.scale(&o.one, x.determinant()));
            assert_eq!(h.trace_form(&mx, &my), x.inner_product(&y));
            assert_eq!(h.twice_jordan(&mx, &my), to_matrix(&x.twice_jordan_product(&y)));
            assert_eq!(h.quadratic(&mx, &my), to_matrix(&x.quadratic(&y)));
            assert_eq!(h.has_rank_at_most_one(&mx), x.sharp() == Albert::zero());
        }
    }

    #[test]
    fn trace_form_and_rank_one() {
        let mut g = Lcg(5);
        for o in all_orders() {
            let h = HermitianMatrices::new(&o, 3).unwrap();
            let i = h.identity();
            assert_eq!(h.trace_form(&i, &i), 3 * o.real_basis.len() as i64);
            for _ in 0..10 {
                let x = g.hermitian(&h);
                let y = g.hermitian(&h);
                assert_eq!(h.trace_form(&x, &y), h.trace_form(&y, &x));
                assert!(h.trace_form(&x, &x) >= 0);
                // A vector with entries in Z[e] for one basis element e gives rank one.
                let e = unit_vector(o.rank(), g.next(0, o.rank() as i64 - 1) as usize);
                let v: Vec<Element> = (0..3)
                    .map(|_| o.add(&o.scale(&o.one, g.next(-2, 2)), &o.scale(&e, g.next(-2, 2))))
                    .collect();
                assert!(h.has_rank_at_most_one(&h.rank_one(&v)), "{}", o.name);
            }
            // diag(1, 1, 0) does not have rank one.
            let mut x = h.identity();
            x[2][2] = o.zero();
            assert!(!h.has_rank_at_most_one(&x));
        }
    }

    /// T(P(a)x, x) = (v a v†)² for x = v†v, over associative orders.
    #[test]
    fn isotope_form_on_rank_one() {
        let mut g = Lcg(6);
        for o in all_orders().into_iter().filter(|o| o.associative && o.real_basis.len() == 1) {
            let h = HermitianMatrices::new(&o, 3).unwrap();
            for _ in 0..10 {
                let a = g.hermitian(&h);
                let v: Vec<Element> = (0..3).map(|_| g.element(&o)).collect();
                let x = h.rank_one(&v);
                let r = o.real_coordinates(&h.hermitian_form(&a, &v, &v)).unwrap()[0];
                assert_eq!(h.trace_form(&h.quadratic(&a, &x), &x), r * r, "{}", o.name);
            }
        }
    }

    #[test]
    fn isotope_gram_is_symmetric() {
        let o = Order::eisenstein();
        let h = HermitianMatrices::new(&o, 3).unwrap();
        let mut g = Lcg(7);
        let a = g.hermitian(&h);
        let gram = h.isotope_gram(&a);
        for i in 0..gram.len() {
            for j in 0..gram.len() {
                assert_eq!(gram[i][j], gram[j][i]);
            }
        }
        // With a = I it is the Gram matrix of the trace form.
        let id = h.isotope_gram(&h.identity());
        assert_eq!(id[0][0], 1);
        assert_eq!(id[3][3], 2);
    }
}
