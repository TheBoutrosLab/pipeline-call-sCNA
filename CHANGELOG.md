# Changelog

All notable changes to the pipeline-name pipeline.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.0.0/).

This project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [Unreleased]

### Added

- Add DELLY somatic CNV calling with optional SNP and DELLY SV inputs and tumour purity and ploidy settings

### Changed

- Update release action to use GitHub App

## [3.2.0] - 2026-12-15

### Changed

- Split Battenberg outputs into `output/`, per-process `QC/` and `intermediate/` directories, with `save_battenberg_intermediate_files` to skip the last
- Compress retained Battenberg intermediate text files with gzip level 9

## [3.1.1] - 2026-12-04

### Changed

- Trigger Nextflow configuration tests with `pull_request` instead of `pull_request_target`

## [3.1.0] - 2026-11-20

### Changed

- Disable `ociAutoPull` when library or cache dir is given

## [3.0.0] - 2026-10-30

### Changed

- Update to support Nextflow v25.10.5

## [2.0.2] - 2026-10-09

### Changed

- Update config submodule to fix task property access

## [2.0.1] - 2026-10-05

### Changed

- Update module submodule with compatible CRAM validation

## [2.0.0] - 2026-09-04

### Changed

- Rename `sample_sex` to more generic `genetic_sex`
- Update allowed values of `genetic_sex` param to `XY` and `XX` rather than `male` and `female`

## [1.1.0] - 2026-08-28

### Changed

- Tar process logs on success

## [1.0.0] - 2026-07-29

### Added

- Add `FACETS` workflow
- Add `Battenberg` workflow

[1.0.0]: https://github.com/TheBoutrosLab/pipeline-call-sCNA/releases/tag/v1.0.0
[1.1.0]: https://github.com/TheBoutrosLab/pipeline-call-sCNA/compare/v1.0.0...v1.1.0
[2.0.0]: https://github.com/TheBoutrosLab/pipeline-call-sCNA/compare/v1.1.0...v2.0.0
[2.0.1]: https://github.com/TheBoutrosLab/pipeline-call-sCNA/compare/v2.0.0...v2.0.1
[2.0.2]: https://github.com/TheBoutrosLab/pipeline-call-sCNA/compare/v2.0.1...v2.0.2
[3.0.0]: https://github.com/TheBoutrosLab/pipeline-call-sCNA/compare/v2.0.2...v3.0.0
[3.1.0]: https://github.com/TheBoutrosLab/pipeline-call-sCNA/compare/v3.0.0...v3.1.0
[3.1.1]: https://github.com/TheBoutrosLab/pipeline-call-sCNA/compare/v3.1.0...v3.1.1
[3.2.0]: https://github.com/TheBoutrosLab/pipeline-call-sCNA/compare/v3.1.1...v3.2.0
[unreleased]: https://github.com/TheBoutrosLab/pipeline-call-sCNA/compare/v3.2.0...HEAD
