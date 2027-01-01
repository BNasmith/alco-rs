# Changelog

Version numbers follow [Semantic Versioning](https://semver.org/).

## Unreleased

### Added
- `hermitian`: Hermitian matrices Herm(n, R) over orders given by structure constants, with six built-in orders (Z, Z[i], Z[ω], Hurwitz, icosian, octavian): coordinates, matrix and Jordan products, the quadratic map P(a)x, the integral trace form and its twist T(P(a)x, y), rank-one matrices v†v and a rank test, Hermitian forms, and generic characteristic coefficients and determinants by Newton's identities. Over the octavians (n ≤ 3) it agrees with `albert`.
- `design`: association-scheme data for designs with t ≥ 2s - 2: intersection numbers, reduced adjacency matrices, first and second eigenmatrices, multiplicities, valencies and Krein numbers, as in ALCO, and also for a single angle and for irrational angles.
- `design`: designs in spheres and projective spaces given by an angle set (rational or quadratic irrational) and a cardinality: normalized annihilator and indicator coefficients, the special bound, strength, tightness, the scheme categories, subdegrees and connection coefficients, as in ALCO. Unlike ALCO, a cardinality can be given when there is no special bound.
- `linalg`: exact solution of square linear systems, inverses and matrix products over any field.
- `jordan`: simple Euclidean Jordan algebras with ALCO's bases (spin factors, and Hermitian matrices over R, C, H and O), with products, traces, the Gram matrix, generic minimal polynomials, determinants and adjugates, over any exact field. Tested against ALCO.
- `polynomial`: polynomials in one variable over an exact field.
- `jacobi`: Jacobi polynomials and the renormalized polynomials Q_k^ε and R_k^ε of spheres and projective spaces, ported from ALCO and tested against its values in `tests/reference/`.
- `field`: exact fields with big-integer coefficients. The traits `Field` and `RealField`, implemented for the rationals (`BigRational`) and for real quadratic fields Q(√D) (`Quadratic<D>`), with exact signs, conjugates, norms and traces.
- `albert::Albert`: the Albert algebra over the octavian integers, with its trace form, determinant, adjoint, cross product, Jordan product and quadratic map.
- `triple::Triple`: row vectors of three octavians, their reflections, and bases of octonion Leech lattices.
- `golden::Golden`: the golden integers a + bφ, and `golden::GoldenExtension`, their extensions of degree two. `Zeta15Real` is the first named example.
- `golay`: the extended binary Golay code and generators of M24, in the octonion coordinates of Wilson's Leech lattice, with the standard Leech lattice of the code and a map onto it from an octavian Leech lattice.
- `Octavian::twice_octonion`: the coordinates of 2x in the basis 1, i_0, ..., i_6.
- `icosian::Icosian`: the icosian ring over the golden integers or a larger ring, and `icosian::IcosianTriple`, row vectors of three icosians and their reflections.
- `Scalar`: a name for the conditions on the coordinate type.

### Changed
- The product of octavians is computed in octonion coordinates, and `Triple::reflect` uses fewer products. The results are the same, several times faster.
- New dependencies `num-bigint`, `num-rational` and `num-integer`, for exact arithmetic without overflow.
- Removed the unused dependency `num`. `rayon` is now needed only to run the tests.

## 0.1.1

### Fixed
- `Octavian::bimultiplication` now returns xyx. In 0.1.0 it returned a wrong value for most pairs of units.

### Added
- Tests of `bimultiplication`, and of the product against the rule i_t i_{t+1} = i_{t+3}.
- README, changelog and license file.

## 0.1.0

- First release: the `Octavian` type.
