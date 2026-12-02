# Changelog

## [0.2.8] - DATE

### Changed

- **breaking**: Refactor `FluteMode` to `StaticFluteMode`.
- **breaking**: `Mode` objects `m` and `n` keyword arguments.
- Make `StaticFluteMode`'s `phase` argument optional and default to 0.
- Change order of the cosine terms of the flute modes.
- Refactor `Mode` and `Perturbation` evaluation methods' names to include `m` and `phi`.
- Refactor perturbation-related terms on a `PerturbationTerms` struct in `GCState`.
- Split the electric potential on the integrable and perturbative components in `GCState`.
- Rename `Perturbation::count` to `Perturbation::len`.

### Added

- Add `ArrayFluteMode` type.
- Re-implement `NcFluteMode` to me a wrapper around `ArrayFluteMode`
- Add electric potential evaluation methods for `Mode` trait and `Perturbation` type.
- Add `dΦ/dθ` and `dΦ/dζ` terms in the GC equations of motion.
- Add `is_good_flux` method for `MachineObject`.
- Add `Mode::omega()` trait method.
- Add `Machine::add_perturbation` method.
- Add `PerturbationKind` enum.
- Add `Perturbation::single` getter.
- Add `OwnedMachine` helper type.

### Removed

- Remove `ModeCache` trait and replaced it with `ModeCache` concrete type.

[0.2.8]: https://github.com/George-Tsiamasiotis/DEXTER/releases/tag/v0.2.8
