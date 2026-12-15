# SSWSORT Changelog

All notable changes to this project will be documented in this file. The format
is roughly based on [Keep a Changelog], and this project tries to adheres to
[Semantic Versioning].

## [2.4.0] - 2026-12-15

### Added

- Added Human metapneumovirus module

## [2.3.0] - 2026-11-24

### Changed

- Replaced the library scoring configuration API based on `Weights` with Zoe
  `ScoreParams`
- Updated internal API to use new Zoe `Fasta` struct and relevant fields
- Removed deprecated `Weights` and `WeightsAndMatrix` types (the module TOMLs still use `weights`)

## [2.2.6] - 2026-10-07

### Changes

- Changes internal API to remove deprecated `FastaNTAnnot` struct from Zoe and
  replace it with an SSWSort-specific `Reference` struct

## [2.2.5] - 2026-07-17

### Changes

- Adds `influenza` as an alternative name for the `flu` module, and `betacoronavirus` for `cov` module
- Makes the `alternative_names` field for modules in the `config.toml` optional
- Adds short CLI option `-o` as an alias for `--output-file`
- An error is now thrown if any file is both an input and an output, or if any output files coincide

## [2.2.4] - 2026-06-29

### Changes

- Updates the Dockerfile to use trixie-dev (needs apt). Default user is still
  nonroot. Adds image signing.

### Fixes

- The container dpkg data is no longer incorrectly deleted (needed by scanners)

## [2.2.3] - 2026-06-24

### Changes

- Bump dependencies and add better image metadata

## [2.2.2] - 2026-05-16

### Changes

- Provides record id when throwing error for empty sequence in a TSV input

## [2.2.1] - 2026-05-13

### Changes

- MacOS Intel builds require AVX2.

### Fixes

- Actually produce the appropriate release artifacts from now that immutable
  releases are active. Use in lieu of v2.2.0

## [2.2.0] - 2026-05-13

### Added

- Added option for reading TSV input instead of FASTA, with boolean flag
  `--input-is-tsv`

### Fixed

- Fixed bug where timestamp was printing in `UTC+0` time zone rather than in the
  system's current time zone

## [2.1.0] - 2026-04-29

### Added

- Added a constructor for `TomlConfig`, as well as a method `get` to attempt to
  fetch a set of module parameters by name
- Added ability to override default SSW scoring weights at a module level in the
  `config.toml`

### Fixed

- Fixed upstream bug where piped inputs were being read as empty and throwing
  error
- Fixed SSW scoring weights in README
- Made classification methods infallible

### Changed

- Removed redundant `Strand::Unknown` enum variant in library. This does not
  change any outputs in the command-line tool
- Generalized public API in `lib` to take `AsRef<[u8]>` for classification
  functions instead of requiring a `FastaNT`
- Dockerfile now uses hardened images (requires login to dhi.io)

### Removed

- Removed `ModuleParameters::load` in favor of accessing the module from the
  `TomlConfig` with `get`

## [2.0.0] - 2026-04-13

### Changed

- Rewrites SSWSort into Rust with a provided binary CLI tool and library. See
  `Migration.md` for details about updating existing pipelines to use SSWSort2,
  and for differences with outputs.

## [1.6.3] 2024-12

### Fixed

- Grid engine execution was broken from v1.4+, now it is fixed.

## [1.6.2] 2024-08

### Changed

- RSV compound types renamed to match the conventions of other tooling, e.g., RSVA becomes RSV_AD.

## [1.6.1] 2024-05

### Added

- adds configurable working directories with `IFX_WORK_DIR`.

## [1.6.0] 2024-04

### Added

- adds an RSV module. Many thanks to C. Paden and M. Mandal!

## [1.5.0] 2022-09

- **Fix:** Flu reference data reduced and refined for public access.
- **Change:** chimera annotation list now sorts by annotation name.

## [1.4.0] 2022-07

- Removed git dependency, re-licensed, cleaned and formatted, better error output.

## [1.3.0] 2020-11

- Added support for SC2 (thanks to K. Lacek and G. Stott). Upgrade GNU Parallel and SSW.

## [1.2.0] 2019-01

- Re-factored to make more self-contained

## [1.1.0] 2018-08

- Cleaned up output and added fields such as program version.

## [1.0.0] 2018-08

- Initial release after alternatives testing. Smith-Waterman gave the most sensitive results for this purose.

<!-- Versions -->
[2.4.0]: https://github.com/CDCgov/sswsort/compare/v2.3.0...v2.4.0
[2.3.0]: https://github.com/CDCgov/sswsort/compare/v2.2.6...v2.3.0
[2.2.6]: https://github.com/CDCgov/sswsort/compare/v2.2.5...v2.2.6
[2.2.5]: https://github.com/CDCgov/sswsort/compare/v2.2.4...v2.2.5
[2.2.4]: https://github.com/CDCgov/sswsort/compare/v2.2.3...v2.2.4
[2.2.3]: https://github.com/CDCgov/sswsort/compare/v2.2.2...v2.2.3
[2.2.2]: https://github.com/CDCgov/sswsort/compare/v2.2.1...v2.2.2
[2.2.1]: https://github.com/CDCgov/sswsort/compare/v2.2.0...v2.2.1
[2.2.0]: https://github.com/CDCgov/sswsort/compare/v2.1.0...v2.2.0
[2.1.0]: https://github.com/CDCgov/sswsort/compare/v2.0.0...v2.1.0
[2.0.0]: https://github.com/CDCgov/sswsort/compare/v1.6.3...v2.0.0
[1.6.3]: https://github.com/CDCgov/sswsort/compare/v1.6.2...v1.6.3
[1.6.2]: https://github.com/CDCgov/sswsort/compare/v1.6.1...v1.6.2

<!-- Links -->
[keep a changelog]: https://keepachangelog.com/en/1.0.0/
[semantic versioning]: https://semver.org/spec/v2.0.0.html
