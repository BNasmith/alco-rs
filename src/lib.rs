#![doc = include_str!("../README.md")]

use core::ops::Neg;
use num_traits::{FromPrimitive, Num};

pub mod albert;
pub mod design;
pub mod field;
pub mod golay;
pub mod golden;
pub mod hermitian;
pub mod icosian;
pub mod jacobi;
pub mod jordan;
pub mod linalg;
pub mod octavian;
pub mod polynomial;
pub mod triple;

/// The number types that can be used for coordinates, such as `i32` and `i64`.
pub trait Scalar: FromPrimitive + Num + Copy + Neg<Output = Self> + From<i8> {}

impl<T: FromPrimitive + Num + Copy + Neg<Output = T> + From<i8>> Scalar for T {}

#[cfg(test)]
mod tests;
