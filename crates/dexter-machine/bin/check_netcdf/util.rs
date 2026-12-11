//! FIXME: the `is_all_nan` method is bugged at the current version (0.17.2)
//! There is merged PR <https://github.com/rust-ndarray/ndarray/pull/1614>,
//! so this must be fixed when the crate is updated. Also fix the status
//! checks in `main`.

use crate::*;
use ndarray::{ArrayView1, ArrayView2};

#[derive(Debug)]
pub(crate) enum Monotonicity {
    Increasing,
    Decreasing,
    NonMonotonic,
}

impl Monotonicity {
    pub(crate) fn from_view(view: &ArrayView1<'_, f64>) -> Self {
        let diff = view.diff(1, ndarray::Axis(0));

        if diff.iter().all(|value| value.is_sign_positive()) {
            Self::Increasing
        } else if diff.iter().all(|value| value.is_sign_negative()) {
            Self::Decreasing
        } else {
            Self::NonMonotonic
        }
    }
}

#[derive(Debug)]
pub(crate) enum Sign {
    Positive,
    Negative,
    Varies,
}

impl Sign {
    pub(crate) fn from_view(view: &ArrayView1<'_, f64>) -> Self {
        if view.iter().all(|value| value.is_sign_positive()) {
            Self::Positive
        } else if view.iter().all(|value| value.is_sign_negative()) {
            Self::Negative
        } else {
            Self::Varies
        }
    }
}

pub(crate) fn print_1d(view: &ArrayView1<'_, f64>, args: &Args, field: &str) {
    if view.is_empty() {
        eprintln!(
            "\t{} '{}' 1D array exists, {}",
            emoji(&ERROR),
            error(&field),
            error(&"but has no values")
        );
        return;
    }
    if !view.is_all_nan() {
        eprintln!(
            "\t{} '{}' 1D array exists, {}",
            emoji(&ERROR),
            error(&field),
            error(&"but is all NaN")
        );
        return;
    }
    if view.is_any_nan() {
        eprintln!(
            "\t{} '{}' 1D array exists, {}",
            emoji(&ERROR),
            error(&field),
            error(&"but contains NaN values")
        );
        return;
    }

    if args.vv {
        println!("\t\t{} {} values: {}", emoji(&DEBUG), blue(&field), view);
    }
    println!(
        "\t{} {}: {} elements",
        emoji(&LENGTH),
        blue(&"length"),
        view.len()
    );

    println!(
        "\t{} {}: {:.9?}",
        emoji(&FIRST),
        blue(&"first value"),
        view.first()
    );
    if args.v {
        println!("\t\t{DEBUG} full value: {:?}", view.first());
    }

    println!(
        "\t{} {}: {:.9?}",
        emoji(&LAST),
        blue(&"last value"),
        view.last()
    );
    if args.v {
        println!("\t\t{DEBUG} full value: {:?}", view.last());
    }

    let monotonicity = Monotonicity::from_view(view);
    println!(
        "\t{} {}: {monotonicity:?}",
        emoji(&MONOTONICITY),
        blue(&"monotonicity")
    );
    let sign = Sign::from_view(view);
    println!("\t{} {}: {sign:?}", emoji(&SIGN), blue(&"sign"));
}

pub(crate) fn print_2d(view: &ArrayView2<'_, f64>, args: &Args, field: &str) {
    if view.is_empty() {
        eprintln!(
            "\t{} '{}' 2D array exists, {}",
            emoji(&ERROR),
            error(&field),
            error(&"but has no values")
        );
        return;
    }
    if !view.is_all_nan() {
        eprintln!(
            "\t{} '{}' 2D array exists, {}",
            emoji(&ERROR),
            error(&field),
            error(&"but is all NaN")
        );
        return;
    }
    if view.is_any_nan() {
        eprintln!(
            "\t{} '{}' 2D array exists, {}",
            emoji(&ERROR),
            error(&field),
            error(&"but contains NaN values")
        );
        return;
    }

    let shape = view.shape();
    println!("\t{SHAPE} shape: ({}, {})", shape[0], shape[1]);

    let axis_values = view.row(0);
    let len = axis_values.len();
    println!("\t{AXIS} On-axis values:",);
    println!(
        "\t  ({:.3}, {:.3}, {:.3}, ..., {:.3}, {:.3}, {:.3})",
        axis_values[0],
        axis_values[1],
        axis_values[2],
        axis_values[len - 3],
        axis_values[len - 2],
        axis_values[len - 1],
    );
    if args.v {
        println!("\t\t{DEBUG} full on-axis value: {}", axis_values[0]);
    }
}
