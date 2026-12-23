# alco-rs

Tools for algebraic combinatorics in Rust. The crate currently provides the octavian integers, a maximal order in the octonion algebra whose lattice is a copy of E8.

It is a companion to [ALCO](https://bnasmith.github.io/alco/), a package for the computer algebra system GAP.

## Example

```rust
use alco_rs::octavian::Octavian;

let units = Octavian::<i32>::unit_vectors();
assert_eq!(units.len(), 240);

let x = units[10];
let y = units[100];

// The norm is multiplicative.
assert_eq!((x * y).norm(), x.norm() * y.norm());

// Bimultiplication is B(x)y = xyx.
assert_eq!(x.bimultiplication(y), (x * y) * x);
```

## Conventions

- An `Octavian` stores its eight coordinates in a basis of simple roots of E8. This is the basis called `OctonionE8Basis` in ALCO.
- The octonion product satisfies i_t i_{t+1} = i_{t+3}, with indices mod 7.
- `norm` is N(x) = x conj(x), so the 240 units have norm 1.
- `inner_product` is N(x + y) - N(x) - N(y), so the inner product of x with itself is 2 N(x).

The basis is described in B. Nasmith, [*Tight Projective 5-Designs and Exceptional Structures*](https://espace.rmc.ca/jspui/handle/11264/1423) (2023), pp. 89-90.

Arithmetic uses the integer type you choose, such as `i32`. Choose one large enough for your values, because Rust does not check for overflow in release builds by default.

## License

MIT. See the LICENSE file.
