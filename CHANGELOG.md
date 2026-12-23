# Changelog

Version numbers follow [Semantic Versioning](https://semver.org/).

## Unreleased

### Changed
- Removed the unused dependency `num`. `rayon` is now needed only to run the tests.

## 0.1.1

### Fixed
- `Octavian::bimultiplication` now returns xyx. In 0.1.0 it returned a wrong value for most pairs of units.

### Added
- Tests of `bimultiplication`, and of the product against the rule i_t i_{t+1} = i_{t+3}.
- README, changelog and license file.

## 0.1.0

- First release: the `Octavian` type.
