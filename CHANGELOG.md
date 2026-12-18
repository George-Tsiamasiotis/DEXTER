# Changelog

## [0.2.9] - <!-- TODO: -->

### Changed

- **breaking**: Remove `ArrayFluteMode.FromCustomValues` redundant `machine` parameter.
- Deprecate `Current` objects. Functionality is transferred to `Bfield` objects.
- Change `Geometry::rlast` to return `Option<f64>` instead of `f64`.
- Change `NcQfactor` to return an error if neither flux is found.

### Added

- Add `check_netcdf` binary.
- Add `OwnedMachine` build methods.
- Add proper axis extrapolation of netCDF objects.
- Implement `Into<Box<dyn Trait>>` for machine objects (as From).
- Add `use_latex` function. Latex is also enabled if the `DEXTER_USE_LATEX` environment variable is set.
- Add `Qfactor::{eval_q_packed, eval_iota_packed}` optimized methods.
- Add `Bfield::{eval_g_packed, eval_i_packed, eval_g_packed2, eval_i_packed2}` optimized methods.
- Add `Bfield::{eval_packed, eval_packed2}` optimized methods.

### Removed

- Remove `Geometry::eval_jacobian` method.
- Remove non-essential fields from `falcon_to_dexter` script.
- Remove all kinds of padding from `falcon_to_dexter`.


## [0.2.8] - 2026/12/08

### Changed

- **breaking**: Refactor `FluteMode` to `StaticFluteMode`.
- **breaking**: `Mode` objects `m` and `n` keyword arguments.
- **breaking**: `GCHamiltonian`'s `eval_rho` methods' energy and mu arguments are now keyword arguments.
- **breaking**: Remove `Particle` and `Queue` plot wrappers.
- Change `Particle::close` to not ignore the perturbation.
- Make `StaticFluteMode`'s `phase` argument optional and default to 0.
- Change order of the cosine terms of the flute modes.
- Refactor `Mode` and `Perturbation` evaluation methods' names to include `m` and `phi`.
- Refactor perturbation-related terms on a `PerturbationTerms` struct in `GCState`.
- Split the electric potential on the integrable and perturbative components in `GCState`.
- Rename `Perturbation::count` to `Perturbation::len`.
- Make `pi_mod` a public method.

### Added

- Add `ArrayFluteMode` type.
- Add `ConstEta` Poincare intersection surface.
- Re-implement `NcFluteMode` to me a wrapper around `ArrayFluteMode`
- Add `GCHamiltonian` methods: `eval_rho_array`, `eval_rho_array_perturbed` and `eval_rho_array_line`.
- Add `PzetaAdaptiveStep` and `EprimeAdaptiveStep` stepping methods.
- Add electric potential evaluation methods for `Mode` trait and `Perturbation` type.
- Add `dΦ/dθ` and `dΦ/dζ` terms in the GC equations of motion.
- Add `is_good_flux` method for `MachineObject`.
- Add `Mode::omega()`, `Mode::mf64()` and `Mode::nf64()` trait methods.
- Add `Machine::add_perturbation` method.
- Add `PerturbationKind` enum.
- Add `Perturbation::single` getter.
- Add `Queue::theta_dot_array` getter.
- Add `Particle::pzeta_rsd` getter.
- Add `eprime_initial_conditions` example.
- Add `theta_dot_sign_color` utility method.
- Add `OwnedMachine` helper type.

### Removed

- Remove `ModeCache` trait and replaced it with `ModeCache` concrete type.
- Remove `InitialConditions::ensure_finalized` method.

[0.2.8]: https://github.com/George-Tsiamasiotis/DEXTER/releases/tag/v0.2.8
[0.2.9]: https://github.com/George-Tsiamasiotis/DEXTER/releases/tag/v0.2.9
