# Reference values from ALCO

`alco_reference.json` holds values computed by the GAP package [ALCO](https://bnasmith.github.io/alco/) (version 1.1.2, GAP 4.14.0). The Rust port of ALCO's Jordan-algebra and design tools is tested against these values, so the expected answers never come from the Rust code itself.

To regenerate, with GAP 4.14 or later and ALCO installed:

```
gap -q alco_reference.g < /dev/null > alco_reference.json
```

## Format

The file has three keys: `source`, `alco_errors` (calls that ALCO could not complete, see below) and `entries`. Each entry has a `kind`:

| `kind` | Contents |
|---|---|
| `jacobi` | `JacobiPolynomial(k, a, b)` for k ≤ 5 and seven pairs (a, b) |
| `renormalized_jacobi` | `Q_k_epsilon` and `R_k_epsilon` for k ≤ 5, ε = 0, 1, and ten pairs (rank, degree) |
| `design` | a design given by rank, degree, angle set and cardinality: annihilator and indicator coefficients, special bound, strength, the scheme categories, and, for association schemes, intersection numbers, eigenmatrices, multiplicities, valencies, Krein numbers, Q-polynomials and connection coefficients |
| `jordan_algebra` | `SimpleEuclideanJordanAlgebra(rank, degree)`: dimension, basis traces, Gram matrix, all products of basis vectors, and the generic minimal polynomial and adjugate of the element Σ (k+1) b_k |

Numbers are exact. A rational is a string such as `"-3/2"`. An element a + b√D of a real quadratic field is `{"D": D, "a": "...", "b": "..."}`. Polynomials are coefficient lists with the constant term first. Products are lists `[i, j, [[k, c], ...]]`, meaning b_i b_j = Σ c b_k, with indices from 0.

The designs are the examples of the ALCO manual, the regular pentagon, and three angle sets with two irrational angles in the projective planes over C, H and O (17, 29 and 53 points).

## Calls ALCO could not complete

These are listed in `alco_errors` and recorded as `null`:

- **Bose–Mesner data for one angle** (rank 3, degree 2, angle 1/4; rank 8, degree 2, angle 1/9). `JordanDesignBoseMesnerIdempotentBasis` calls `One` on an empty list of idempotents when there is a single angle, so the eigenmatrices, multiplicities, valencies and Krein numbers fail.
- **Bose–Mesner data for irrational angles** (the icosahedron example and the three projective-plane cases). The intersection numbers and subdegrees are computed, but the eigenmatrices and the quantities built from them fail with `Coefficients` called on `fail`.
- **The regular pentagon** (rank 2, degree 1). `JordanDesignSpecialBound` has no method for this angle set, and adding the cardinality 5 fails.

The Rust port should compute these values correctly. Its tests for them will use values derived independently, not this file.
