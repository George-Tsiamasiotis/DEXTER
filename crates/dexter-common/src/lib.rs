//! Common utilities across the workspace.

mod array;
mod bsearch;
mod interp;
mod macros;
mod threads;

pub use array::{prepend_value_to_array, prepend_value_to_slice};
pub use bsearch::{bsearch, find};
pub use interp::{DynInterpolator, DynInterpolator2d, Interpolation1dType, Interpolation2dType};
pub use interp::{make_interp, make_interp2d};
pub use threads::{get_max_threads, set_num_threads};
