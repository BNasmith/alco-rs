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

fn int(v: &Value) -> u64 {
    v.as_u64().unwrap()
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
