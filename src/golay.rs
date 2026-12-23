//! The extended binary Golay code and generators of M24, in octonion coordinates.
//!
//! # Labels
//!
//! The 24 coordinates are those of a vector (x, y, z) of three octonions. Write
//! PL(7) = {∞, 0, ..., 6} and i_∞ = 1, so that the octonions have basis i_t for t in
//! PL(7). The coordinate of i_t in entry s = 0, 1, 2 has [`label`] 8s + j, where j = 0
//! for t = ∞ and j = t + 1 otherwise. A set of labels is a [`Word`]: bit k of a `u32`
//! stands for label k.
//!
//! # The code
//!
//! The octonion rule i_t i_{t+1} = i_{t+3} picks out the seven sets {∞, t, t+1, t+3}.
//! They span a Hamming code H of length 8, and the sets {∞, -t, -t-1, -t-3} span
//! another, H'. The Golay code is Turyn's construction from the two:
//!
//! C = { (a + x, b + x, a + b + x) : a, b in H, x in H' }.
//!
//! # Why this code
//!
//! Many choices of 24 labels give a Golay code. This one belongs to the octonion Leech
//! lattices in B. Nasmith, [*Tight Projective 5-Designs and Exceptional
//! Structures*](https://espace.rmc.ca/jspui/handle/11264/1423) (2023).
//!
//! - *Wilson's lattice* (section 2.3.2): the (x, y, z) with x, y, z in L; x + y, y + z
//!   and x + z in L conj(s); and x + y + z in Ls, where s = (-1 + i_0 + ... + i_6)/2.
//!   Conjugate all three entries, and double the coordinates. The result is the
//!   standard Leech lattice of C, described at [`is_leech_vector`].
//! - *The integral lattices* (section 6.3): Λ(conj(λ), λ), with λ a root of x² + x + 2.
//!   For λ = [`golay_lambda`], the map (x, y, z) ↦ (1 + i_0)(u(x, y, z)) carries this
//!   lattice onto Wilson's, where u = (1 + i_3 + i_5 + i_6)/2. The map
//!   [`golay_coordinates`] does this and then conjugates.
//!
//! The tests check these statements.

use crate::{octavian::Octavian, triple::Triple, Scalar};

/// A set of labels. Bit k is set when label k is in the set.
pub type Word = u32;

/// All 24 labels.
pub const ALL: Word = (1 << 24) - 1;

/// The label of the coordinate of i_t in entry `slot` (0, 1 or 2) of a vector of three
/// octonions. `None` stands for t = ∞, that is, for the real unit.
pub const fn label(slot: usize, t: Option<usize>) -> usize {
    assert!(slot < 3);
    match t {
        None => 8 * slot,
        Some(t) => 8 * slot + t % 7 + 1,
    }
}

/// The set {∞, a, b, c} in the first entry, as a word.
const fn quadruple(a: usize, b: usize, c: usize) -> Word {
    1 | 1 << label(0, Some(a)) | 1 << label(0, Some(b)) | 1 << label(0, Some(c))
}

/// Twelve words that span the code: (a, 0, a) and (0, a, a) for a in a basis of H, then
/// (x, x, x) for x in a basis of H'.
pub fn golay_basis() -> [Word; 12] {
    core::array::from_fn(|k| {
        let t = k % 4;
        let a = quadruple(t, t + 1, t + 3);
        let x = quadruple(7 - t, 7 - t - 1, 7 - t - 3);
        match k / 4 {
            0 => a | a << 16,
            1 => a << 8 | a << 16,
            _ => x | x << 8 | x << 16,
        }
    })
}

/// The 4096 words of the code. The weights 0, 8, 12, 16, 24 occur 1, 759, 2576, 759
/// and 1 times.
pub fn golay_code() -> Vec<Word> {
    let mut words = vec![0];
    for b in golay_basis() {
        for k in 0..words.len() {
            words.push(words[k] ^ b);
        }
    }
    words
}

/// Whether a set of labels is a word of the code. The code is its own dual, so it is
/// enough to test that the word meets each basis word in an even number of labels.
pub fn is_golay_word(word: Word) -> bool {
    word & !ALL == 0
        && golay_basis()
            .iter()
            .all(|b| (word & b).count_ones() % 2 == 0)
}

/// The 759 words of weight 8, in increasing order. Any five labels lie in exactly one.
pub fn octads() -> Vec<Word> {
    let mut octads = golay_code();
    octads.retain(|w| w.count_ones() == 8);
    octads.sort_unstable();
    octads
}

/// The permutation that acts on every entry by the same permutation of PL(7).
const fn diagonal(images: [u8; 8]) -> [u8; 24] {
    let mut p = [0; 24];
    let mut k = 0;
    while k < 24 {
        p[k] = 8 * (k / 8) as u8 + images[k % 8];
        k += 1;
    }
    p
}

/// The permutation that moves entry s to entry `images[s]`.
const fn entries(images: [u8; 3]) -> [u8; 24] {
    let mut p = [0; 24];
    let mut k = 0;
    while k < 24 {
        p[k] = 8 * images[k / 8] + (k % 8) as u8;
        k += 1;
    }
    p
}

/// Generators of M24, the group of all permutations of the labels that preserve the
/// code. A permutation p sends label k to p\[k\].
///
/// 1. t ↦ t + 1 in every entry.
/// 2. t ↦ 2t in every entry.
/// 3. t ↦ -1/t in every entry. The first three generate PSL(2, 7).
/// 4. The cyclic shift of the three entries.
/// 5. The exchange of the first two entries.
/// 6. An involution that mixes the entries. The first five generate PSL(2, 7) × S3,
///    which preserves the partition into three entries, so one more is needed. This is
///    the first involution, in the order of the lists p, that completes M24.
///
/// Numbers 1, 4, 5 and 6 are already enough to generate M24.
pub const M24_GENERATORS: [[u8; 24]; 6] = [
    diagonal([0, 2, 3, 4, 5, 6, 7, 1]),
    diagonal([0, 1, 3, 5, 7, 2, 4, 6]),
    diagonal([1, 0, 7, 4, 3, 6, 5, 2]),
    entries([1, 2, 0]),
    entries([1, 0, 2]),
    [
        0, 1, 2, 3, 5, 4, 7, 6, 8, 20, 15, 17, 21, 19, 14, 10, 22, 11, 18, 13, 9, 12, 16, 23,
    ],
];

/// The image of a set of labels under a permutation.
pub fn permute(p: &[u8; 24], word: Word) -> Word {
    (0..24)
        .filter(|k| word >> k & 1 == 1)
        .fold(0, |image, k| image | 1 << p[k])
}

/// Whether v is in the standard Leech lattice of the code, scaled to integers, so that
/// its shortest vectors have sum of squares 32. The conditions, for m = 0 or 1, are:
///
/// - every coordinate is congruent to m mod 2;
/// - the labels k with v_k ≡ m + 2 mod 4 form a word of the code;
/// - the sum of the coordinates is congruent to 4m mod 8.
pub fn is_leech_vector(v: &[i64; 24]) -> bool {
    let m = v[0].rem_euclid(2);
    let word = (0..24)
        .filter(|&k| v[k].rem_euclid(4) == m + 2)
        .fold(0, |w, k| w | 1 << k);
    v.iter().all(|x| x.rem_euclid(2) == m)
        && is_golay_word(word)
        && v.iter().sum::<i64>().rem_euclid(8) == 4 * m
}

/// The 196560 shortest vectors of the standard Leech lattice of the code. There are
/// 1104 of shape (±4², 0²²), 97152 of shape (±2⁸, 0¹⁶) and 98304 of shape (∓3, ±1²³).
pub fn leech_short_vectors() -> Vec<[i64; 24]> {
    let mut vectors = Vec::with_capacity(196_560);
    for i in 0..24 {
        for j in 0..i {
            for (a, b) in [(4, 4), (4, -4), (-4, 4), (-4, -4)] {
                let mut v = [0; 24];
                (v[i], v[j]) = (a, b);
                vectors.push(v);
            }
        }
    }
    for octad in octads() {
        let labels: Vec<usize> = (0..24).filter(|k| octad >> k & 1 == 1).collect();
        // The number of minus signs is even.
        for signs in (0u32..256).filter(|s| s.count_ones() % 2 == 0) {
            let mut v = [0; 24];
            for (n, &k) in labels.iter().enumerate() {
                v[k] = if signs >> n & 1 == 1 { -2 } else { 2 };
            }
            vectors.push(v);
        }
    }
    for word in golay_code() {
        for i in 0..24 {
            vectors.push(core::array::from_fn(|k| {
                let x = if k == i { -3 } else { 1 };
                if word >> k & 1 == 1 {
                    -x
                } else {
                    x
                }
            }));
        }
    }
    vectors
}

/// The root λ = (-1 - i_0 - i_1 - i_2 + i_3 - i_4 + i_5 + i_6)/2 of x² + x + 2.
///
/// The lattice Λ(conj(λ), λ) depends only on λ mod 2, and the roots form 72 classes.
/// This is the only class for which [`golay_coordinates`] gives the Leech lattice of
/// the code.
pub fn golay_lambda<T: Scalar>() -> Octavian<T> {
    Octavian::new([2i8, 3, 3, 4, 3, 2, 1, 1].map(T::from))
}

/// Twice the coordinates of conj((1 + i_0)(ux)), for each entry x of a vector of three
/// octavian integers, listed by label. Here u is the unit (1 + i_3 + i_5 + i_6)/2.
///
/// This map multiplies the norm of `Triple` by 8. It carries Λ(conj(λ), λ), for
/// λ = [`golay_lambda`], onto the standard Leech lattice of the code.
pub fn golay_coordinates<T: Scalar>(v: &Triple<T>) -> [T; 24] {
    let i_0 = Octavian::new([0i8, -1, -1, -1, 0, 0, 0, 0].map(T::from));
    let u = Octavian::new([0i8, -1, -1, -2, -2, -2, -2, -1].map(T::from));
    let entries = v.0.map(|x| {
        ((Octavian::one() + i_0) * (u * x))
            .conjugate()
            .twice_octonion()
    });
    core::array::from_fn(|k| entries[k / 8][k % 8])
}
