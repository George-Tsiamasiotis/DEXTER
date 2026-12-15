//! Utility functions over arrays and slices of `f64`.

use std::mem::MaybeUninit;

use ndarray::{Array1, s};

/// Prepends `value` to the passed `slice` and returns the new slice as a [`Box<[f64]>`][Box].
#[must_use]
pub fn prepend_value_to_slice(slice: &[f64], value: f64) -> Box<[f64]> {
    [vec![value], slice.to_vec()].concat().into_boxed_slice()
}

/// Prepends `value` to the passed `array` and returns the new array.
///
/// # Panics
///
/// This method panics if `array` is empty.
#[must_use]
pub fn prepend_value_to_array(array: &mut Array1<f64>, value: f64) -> Array1<f64> {
    let mut new = Array1::uninit(array.len() + 1);

    new[0] = MaybeUninit::new(value);
    array.assign_to(new.slice_mut(s![1..]));

    // SAFETY: The above assignments cover the whole span of the array
    let new = unsafe { new.assume_init() };

    assert_eq!(new.first(), Some(&value), "prepend: incorrect first value");
    assert_eq!(new[1], array[0], "prepend: incorrect second value");
    assert_eq!(new.last(), array.last(), "prepend: incorrect last value");

    new
}
