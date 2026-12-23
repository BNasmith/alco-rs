//! Tests against the values computed by the GAP package ALCO in `tests/reference/`.

use alco_rs::field::BigRational;
use alco_rs::jacobi::{jacobi, q_polynomial, r_polynomial};
use serde_json::Value;

fn reference() -> Value {
    let path = concat!(env!("CARGO_MANIFEST_DIR"), "/tests/reference/alco_reference.json");
    serde_json::from_str(&std::fs::read_to_string(path).unwrap()).unwrap()
}

/// A rational written as "p/q" or "n".
fn rational(v: &Value) -> BigRational {
    v.as_str().expect("a rational number as a string").parse().unwrap()
}

/// A list of rationals, as in ALCO's coefficient lists.
fn rationals(v: &Value) -> Vec<BigRational> {
    v.as_array().unwrap().iter().map(rational).collect()
}

/// A nonnegative integer, written either as a JSON number or as a string.
fn int(v: &Value) -> u64 {
    v.as_u64().or_else(|| v.as_str().and_then(|s| s.parse().ok())).expect("an integer")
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
        let p = jacobi(int(&e["k"]) as usize, &rational(&e["a"]), &rational(&e["b"]));
        assert_eq!(p.coefficients(), rationals(&e["coefficients"]).as_slice(), "{e}");
    }
}

#[test]
fn renormalized_jacobi_polynomials_match_alco() {
    let cases = entries("renormalized_jacobi");
    assert_eq!(cases.len(), 120);
    for e in cases {
        let (k, eps) = (int(&e["k"]) as usize, int(&e["epsilon"]) as u8);
        let (rank, degree) = (int(&e["rank"]) as u32, int(&e["degree"]) as u32);
        assert_eq!(q_polynomial(k, eps, rank, degree).coefficients(), rationals(&e["Q"]).as_slice(), "Q: {e}");
        assert_eq!(r_polynomial(k, eps, rank, degree).coefficients(), rationals(&e["R"]).as_slice(), "R: {e}");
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
        let gram: Vec<Vec<BigRational>> = e["gram_matrix"].as_array().unwrap().iter().map(rationals).collect();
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
            assert_eq!(j.basis_product(i, jj), expected.as_slice(), "rank {rank}, degree {degree}, product {i} {jj}");
        }
        let y = rationals(&e["test_element_coefficients"]);
        assert_eq!(j.generic_minimal_polynomial(&y).coefficients(), rationals(&e["test_element_minimal_polynomial"]).as_slice());
        assert_eq!(j.adjugate(&y), rationals(&e["test_element_adjugate"]));
    }
}
