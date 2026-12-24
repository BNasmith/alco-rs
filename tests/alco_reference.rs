//! Tests against the values computed by the GAP package ALCO in `tests/reference/`.

use alco_rs::field::BigRational;
use alco_rs::jacobi::{jacobi, q_polynomial, r_polynomial};
use serde_json::Value;

fn reference() -> Value {
    let path = concat!(
        env!("CARGO_MANIFEST_DIR"),
        "/tests/reference/alco_reference.json"
    );
    serde_json::from_str(&std::fs::read_to_string(path).unwrap()).unwrap()
}

/// A rational written as "p/q" or "n".
fn rational(v: &Value) -> BigRational {
    v.as_str()
        .expect("a rational number as a string")
        .parse()
        .unwrap()
}

/// A list of rationals, as in ALCO's coefficient lists.
fn rationals(v: &Value) -> Vec<BigRational> {
    v.as_array().unwrap().iter().map(rational).collect()
}

/// A nonnegative integer, written either as a JSON number or as a string.
fn int(v: &Value) -> u64 {
    v.as_u64()
        .or_else(|| v.as_str().and_then(|s| s.parse().ok()))
        .expect("an integer")
}

fn entries(kind: &str) -> Vec<Value> {
    reference()["entries"]
        .as_array()
        .unwrap()
        .iter()
        .filter(|e| e["kind"] == kind)
        .cloned()
        .collect()
}

#[test]
fn jacobi_polynomials_match_alco() {
    let cases = entries("jacobi");
    assert_eq!(cases.len(), 42);
    for e in cases {
        let p = jacobi(
            int(&e["k"]) as usize,
            &rational(&e["a"]),
            &rational(&e["b"]),
        );
        assert_eq!(
            p.coefficients(),
            rationals(&e["coefficients"]).as_slice(),
            "{e}"
        );
    }
}

#[test]
fn renormalized_jacobi_polynomials_match_alco() {
    let cases = entries("renormalized_jacobi");
    assert_eq!(cases.len(), 120);
    for e in cases {
        let (k, eps) = (int(&e["k"]) as usize, int(&e["epsilon"]) as u8);
        let (rank, degree) = (int(&e["rank"]) as u32, int(&e["degree"]) as u32);
        assert_eq!(
            q_polynomial(k, eps, rank, degree).coefficients(),
            rationals(&e["Q"]).as_slice(),
            "Q: {e}"
        );
        assert_eq!(
            r_polynomial(k, eps, rank, degree).coefficients(),
            rationals(&e["R"]).as_slice(),
            "R: {e}"
        );
    }
}

use alco_rs::jordan::JordanAlgebra;

#[test]
fn jordan_algebras_match_alco() {
    let cases = entries("jordan_algebra");
    assert_eq!(cases.len(), 10);
    for e in cases {
        let (rank, degree) = (int(&e["rank"]) as usize, int(&e["degree"]) as usize);
        let j: JordanAlgebra<BigRational> = JordanAlgebra::simple_euclidean(rank, degree).unwrap();
        let n = j.dimension();
        assert_eq!(n as u64, int(&e["dimension"]), "{rank} {degree}");
        assert_eq!(j.basis_traces(), rationals(&e["basis_traces"]).as_slice());
        let gram: Vec<Vec<BigRational>> = e["gram_matrix"]
            .as_array()
            .unwrap()
            .iter()
            .map(rationals)
            .collect();
        assert_eq!(j.gram_matrix(), gram);
        // Products b_i b_j for i <= j, as sparse lists [k, c].
        let products = e["products"].as_array().unwrap();
        assert_eq!(products.len(), n * (n + 1) / 2);
        for p in products {
            let (i, jj) = (int(&p[0]) as usize, int(&p[1]) as usize);
            let mut expected = vec![BigRational::from_integer(0.into()); n];
            for kc in p[2].as_array().unwrap() {
                expected[int(&kc[0]) as usize] = rational(&kc[1]);
            }
            assert_eq!(
                j.basis_product(i, jj),
                expected.as_slice(),
                "rank {rank}, degree {degree}, product {i} {jj}"
            );
        }
        let y = rationals(&e["test_element_coefficients"]);
        assert_eq!(
            j.generic_minimal_polynomial(&y).coefficients(),
            rationals(&e["test_element_minimal_polynomial"]).as_slice()
        );
        assert_eq!(j.adjugate(&y), rationals(&e["test_element_adjugate"]));
    }
}

use alco_rs::design::{connection_coefficients, Design};
use alco_rs::field::{Quadratic, RealField};

/// Numbers in the reference file: rationals as strings, a + b√D as {"D", "a", "b"}.
trait ReferenceNumber: RealField {
    fn read(v: &Value) -> Self;
}

impl ReferenceNumber for BigRational {
    fn read(v: &Value) -> Self {
        rational(v)
    }
}

impl<const D: i64> ReferenceNumber for Quadratic<D> {
    fn read(v: &Value) -> Self {
        if v.is_string() {
            return Quadratic::new(rational(v), BigRational::from_integer(0.into()));
        }
        assert_eq!(
            v["D"].as_i64(),
            Some(D),
            "number from another quadratic field: {v}"
        );
        Quadratic::new(rational(&v["a"]), rational(&v["b"]))
    }
}

fn read_list<F: ReferenceNumber>(v: &Value) -> Vec<F> {
    v.as_array().unwrap().iter().map(F::read).collect()
}

/// The square-free D of the field containing the angles (1 for the rationals).
fn field_of(e: &Value) -> i64 {
    e["angle_set"]
        .as_array()
        .unwrap()
        .iter()
        .find_map(|a| a["D"].as_i64())
        .unwrap_or(1)
}

fn check_design<F: ReferenceNumber>(e: &Value) {
    let (rank, degree) = (int(&e["rank"]) as usize, int(&e["degree"]) as usize);
    let reference_angles: Vec<F> = read_list(&e["angle_set"]);
    let mut design = Design::new(rank, degree, reference_angles.clone()).expect("valid design");
    let label = format!("rank {rank}, degree {degree}, angles {:?}", design.angles());
    let mut sorted = reference_angles.clone();
    sorted.sort_by(|a, b| a.partial_cmp(b).unwrap());
    assert_eq!(design.angles(), sorted.as_slice(), "{label}");
    assert_eq!(
        design.normalized_annihilator().coefficients(),
        read_list::<F>(&e["normalized_annihilator"]).as_slice(),
        "{label}"
    );
    assert_eq!(
        design.normalized_indicator_coefficients(),
        read_list::<F>(&e["normalized_indicator"]),
        "{label}"
    );
    assert_eq!(
        Value::Bool(design.has_positive_indicator_coefficients()),
        e["positive_indicator"],
        "{label}"
    );
    match &e["special_bound"] {
        Value::Null => assert_eq!(design.special_bound(), None, "{label}"),
        b => assert_eq!(design.special_bound(), Some(F::read(b)), "{label}"),
    }
    let Some(v) = e.get("cardinality") else {
        return;
    };
    design = design.with_cardinality(int(v));
    if e.get("annihilator").is_none() {
        return; // ALCO could not take the cardinality (see tests/reference/README.md).
    }
    assert_eq!(
        design.annihilator().unwrap().coefficients(),
        read_list::<F>(&e["annihilator"]).as_slice(),
        "{label}"
    );
    assert_eq!(
        design.indicator_coefficients().unwrap(),
        read_list::<F>(&e["indicator"]),
        "{label}"
    );
    let strength = match &e["strength"] {
        Value::Null => None,
        t => Some(int(t) as usize),
    };
    assert_eq!(design.strength(), strength, "{label}");
    assert_eq!(
        Value::Bool(design.is_regular_scheme()),
        e["regular_scheme"],
        "{label}"
    );
    assert_eq!(
        Value::Bool(design.is_special_bound_design()),
        e["special_bound_design"],
        "{label}"
    );
    assert_eq!(
        Value::Bool(design.is_association_scheme()),
        e["association_scheme"],
        "{label}"
    );
    assert_eq!(Value::Bool(design.is_tight()), e["tight"], "{label}");
    if let Some(sub) = e.get("subdegrees") {
        // ALCO lists subdegrees in its own order of the angles; match them by angle.
        let ours = design.subdegrees().unwrap();
        for (a, n) in reference_angles.iter().zip(read_list::<F>(sub)) {
            let position = design.angles().iter().position(|b| b == a).unwrap();
            assert_eq!(ours[position], n, "{label}");
        }
    }
    if e.get("intersection_numbers").is_some() {
        check_scheme(&design, &reference_angles, e, &label);
    }
    if let Some(cc) = e.get("connection_coefficients") {
        let s = design.angles().len();
        let expected: Vec<Vec<BigRational>> =
            cc.as_array().unwrap().iter().map(rationals).collect();
        assert_eq!(
            connection_coefficients(s, rank, degree),
            expected,
            "{label}"
        );
    }
}

#[test]
fn designs_match_alco() {
    let cases = entries("design");
    assert_eq!(cases.len(), 33);
    for e in &cases {
        match field_of(e) {
            1 => check_design::<BigRational>(e),
            5 => check_design::<Quadratic<5>>(e),
            17 => check_design::<Quadratic<17>>(e),
            29 => check_design::<Quadratic<29>>(e),
            53 => check_design::<Quadratic<53>>(e),
            d => panic!("no test field for D = {d}"),
        }
    }
}

fn read_matrix<F: ReferenceNumber>(v: &Value) -> Vec<Vec<F>> {
    v.as_array().unwrap().iter().map(read_list).collect()
}

/// Compare the association-scheme data with ALCO. ALCO numbers the relations by its own order
/// of the angles; `relation[r]` is our index for ALCO's relation r (the identity stays last).
/// Values that ALCO could not compute are null and skipped.
fn check_scheme<F: ReferenceNumber>(
    design: &Design<F>,
    reference_angles: &[F],
    e: &Value,
    label: &str,
) {
    let s = reference_angles.len();
    let mut relation: Vec<usize> = reference_angles
        .iter()
        .map(|a| design.angles().iter().position(|b| b == a).unwrap())
        .collect();
    relation.push(s);
    let p = design
        .intersection_numbers()
        .expect("an association scheme");
    let reference_p: Vec<Vec<Vec<F>>> = e["intersection_numbers"]
        .as_array()
        .unwrap()
        .iter()
        .map(read_matrix)
        .collect();
    for k in 0..=s {
        for i in 0..=s {
            for j in 0..=s {
                assert_eq!(
                    p[relation[k]][relation[i]][relation[j]], reference_p[k][i][j],
                    "{label}: p^{k}_{i}{j}"
                );
            }
        }
    }
    let b = design.reduced_adjacency_matrices().unwrap();
    let reference_b: Vec<Vec<Vec<F>>> = e["reduced_adjacency_matrices"]
        .as_array()
        .unwrap()
        .iter()
        .map(read_matrix)
        .collect();
    for i in 0..=s {
        for j in 0..=s {
            for k in 0..=s {
                assert_eq!(
                    b[relation[i]][relation[j]][relation[k]], reference_b[i][j][k],
                    "{label}: B"
                );
            }
        }
    }
    // The idempotents E_1, ..., E_s, E_0 do not depend on the order of the angles.
    if !e["first_eigenmatrix"].is_null() {
        let pm = design.first_eigenmatrix().unwrap();
        let qm = design.second_eigenmatrix().unwrap();
        let reference_pm: Vec<Vec<F>> = read_matrix(&e["first_eigenmatrix"]);
        let reference_qm: Vec<Vec<F>> = read_matrix(&e["second_eigenmatrix"]);
        for i in 0..=s {
            for j in 0..=s {
                assert_eq!(pm[relation[i]][j], reference_pm[i][j], "{label}: P");
                assert_eq!(qm[j][relation[i]], reference_qm[j][i], "{label}: Q");
            }
        }
        assert_eq!(
            design.multiplicities().unwrap(),
            read_list::<F>(&e["multiplicities"]),
            "{label}"
        );
        let valencies = design.valencies().unwrap();
        for (r, k) in read_list::<F>(&e["valencies"]).into_iter().enumerate() {
            assert_eq!(valencies[relation[r]], k, "{label}: valencies");
        }
        let krein = design.krein_numbers().unwrap();
        let reference_krein: Vec<Vec<Vec<F>>> = e["krein_numbers"]
            .as_array()
            .unwrap()
            .iter()
            .map(read_matrix)
            .collect();
        assert_eq!(krein, reference_krein, "{label}: Krein numbers");
    }
    let q_polynomials: Vec<Vec<BigRational>> = e["q_polynomials"]
        .as_array()
        .unwrap()
        .iter()
        .map(rationals)
        .collect();
    for (k, expected) in q_polynomials.iter().enumerate() {
        let q = q_polynomial(k, 0, design.rank as u32, design.degree as u32);
        assert_eq!(q.coefficients(), expected.as_slice(), "{label}: Q_{k}");
    }
}
