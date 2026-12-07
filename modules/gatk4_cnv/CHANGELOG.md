# Changelog

All notable changes to the `gatk4_cnv` module will be documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.0.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [1.1] - 2026-12-06

This release was authored by Brett Collinge.

- Capture mode (`switches.mode` per `seq_type`): read counts on the capture-space targets of each sample, panels per
  capture space, the Rascal segment weight from `options.capture.segment_weight`, and an optional projection of the
  corrected profile onto a fixed grid (`99-outputs/projected/`, not in the default targets).
- A sample is denoised against the whole declared panel; panels are no longer rebuilt without the sample's patient.
- Intervals and panels are filed under `{seq_type}--{genome_build}` and the setting that shapes the intervals
  (`bin<N>` or `pad<N>`).
- A genome-mode sample may use a genome-mode panel of another `seq_type` at its build.
- `options.contigs` may be keyed by `genome_build`.
- `_gatk4_cnv_capture_bed` keeps a log and runs in the gatk env; DNAcopy is pinned to 1.76.0 in the rascal env.

## [1.0] - 2026-10-30

This release was authored by Brett Collinge.

- Shallow whole-genome copy number from read depth: GATK 4.1.8.1 `PreprocessIntervals`, `AnnotateIntervals` (GC),
  `CollectReadCounts`, `CreateReadCountPanelOfNormals` and `DenoiseReadCounts`, then CBS (DNAcopy) of the denoised
  log2 copy ratio, a Rascal purity and ploidy fit and the purity-corrected profile.
- A sample is denoised against its configured panel without the normals of its own patient.
- The Rascal solution of record is chosen with the ACE ploidy and cellularity penalties on Rascal's distance; fits with
  a near-tie runner-up of different purity are flagged as `ambiguous_fit`.
- Outputs per sample: the lcr seg, the purity-corrected bin profile, the purity table and a profile plot.
