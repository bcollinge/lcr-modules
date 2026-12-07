# gatk4_cnv

## Purpose

`gatk4_cnv` is a Level 2 module for copy number without a matched normal, from shallow (low-pass) or deeper whole
genomes in fixed-length bins (genome mode) or from exome/capture data on the capture-space targets (capture mode). Read
counts are denoised against a panel of normals with the GATK4 somatic CNV tools (`CreateReadCountPanelOfNormals`,
`DenoiseReadCounts`), segmented with CBS (DNAcopy), fitted for purity and ploidy with Rascal and purity corrected. No
allelic counts are used. `switches.mode` sets the mode per `seq_type`.

## Rules

`<tag>` is `bin<bin_length>` in genome mode and `pad<options.capture.padding>` in capture mode.

| Rule | Command | Output |
|---|---|---|
| `_gatk4_cnv_input_bam` | symlink BAM/CRAM and index | `00-inputs/bam/{seq_type}--{genome_build}/{sample_id}.{bam,cram}` |
| `_gatk4_cnv_preprocess_intervals` | genome: `PreprocessIntervals -L <contig>... --bin-length --padding` | `01-intervals/{seq_type}--{genome_build}/bin<N>/preprocessed.interval_list` |
| `_gatk4_cnv_annotate_intervals` | genome: `AnnotateIntervals` (GC content) | `01-intervals/{seq_type}--{genome_build}/bin<N>/annotated.tsv` |
| `_gatk4_cnv_capture_bed` | capture: targets on the configured contigs, sorted | `01-intervals/{seq_type}--{genome_build}/capture/{capture_space}/targets.bed` |
| `_gatk4_cnv_preprocess_targets` | capture: `PreprocessIntervals` (one interval per target) | `01-intervals/.../capture/{capture_space}/pad<N>/targets.interval_list` |
| `_gatk4_cnv_annotate_targets` | capture: `AnnotateIntervals` | `01-intervals/.../capture/{capture_space}/pad<N>/targets.annotated.tsv` |
| `_gatk4_cnv_target_grid` | capture: `src/gatk4_cnv_grid.R` | `01-intervals/.../capture/{capture_space}/pad<N>/targets.grid.tsv` |
| `_gatk4_cnv_collect_read_counts` | `CollectReadCounts --format HDF5` | `02-counts/{seq_type}--{genome_build}/{sample_id}.counts.hdf5` |
| `_gatk4_cnv_create_pon` | `CreateReadCountPanelOfNormals --annotated-intervals` | `03-pon/{seq_type}--{genome_build}/<tag>/{panel}.pon.hdf5` |
| `_gatk4_cnv_denoise` | `DenoiseReadCounts` | `04-denoised/{seq_type}--{genome_build}/{sample_id}--{panel}.denoisedCR.tsv` |
| `_gatk4_cnv_cbs` | `src/gatk4_cnv_cbs.R` | `05-cbs/.../{sample_id}--{panel}.ratio.tsv` |
| `_gatk4_cnv_fit` | `src/gatk4_cnv_fit.R` (genome), `src/gatk4_cnv_fit_capture.R` (capture) | `06-fit/.../{sample_id}--{panel}.{purity,solutions}.tsv` |
| `_gatk4_cnv_correct` | `src/gatk4_cnv_correct.R` | `07-corrected/.../{sample_id}--{panel}.{ratio.tsv,seg,png}` |
| `_gatk4_cnv_project` | capture: `src/gatk4_cnv_project.R` | `08-projected/.../{sample_id}--{panel}.grid.tsv` |
| `_gatk4_cnv_output_*` | symlinks | `99-outputs/{seg,ratio,purity,plot}/{seq_type}--{genome_build}/`, `99-outputs/pon/{seq_type}--{genome_build}/<tag>/` |

The default targets are the seg, ratio, purity and plot of every `denoise` entry and every panel those use.
`99-outputs/projected/` (capture mode) is built only when requested.

- **CBS**: copy ratios are floored at `options.cbs.floor` before log2; `segment(alpha, undo.splits = "sdundo", undo.SD)`
  with `set.seed` from `options.cbs.seed_key`, so reruns give the same segments. `MedianRatio` is the median copy ratio
  of the bin's segment.
- **Fit**: Rascal `find_best_fit_solutions` on the segments of the profile divided by its median `MedianRatio`. The
  solution of record has the lowest `distance x (1 + |ploidy - 2|)^penploidy / cellularity^penalty` (ACE's penalties);
  `ambiguous_fit` is TRUE when a solution within `ambiguous_distance` of the lowest distance has a purity more than
  `ambiguous_purity` away from the lowest-distance solution's. A segment weighs its length in genome mode and
  `options.capture.segment_weight` in capture mode.
- **Correction**: `r' = max((r / m - (1 - p)) / p, 0)`, `m` the median `MedianRatio`, `p` the purity. Without a fit the
  profile is divided by `m` only.
- **Seg**: `ID, chrom, start, end, LOH_flag (NA), log.ratio`, one row per run of equal corrected `MedianRatio`;
  `log.ratio` is log2 of the corrected value floored at `options.cbs.floor`. No blacklist is applied.

## Configuration

- `panels`: panel name -> normal sample_ids. `denoise`: sample_id -> panel name. A sample is denoised against the
  whole panel. A panel's members share one `seq_type`, `genome_build`, mode and (capture) `capture_space`; a sample
  must match its panel on all of them, except that a genome-mode sample may use a genome-mode panel of another
  `seq_type` at its build, taking that panel's bins.
- `options.contigs`: one list for every build, or a dict keyed by `genome_build`.
- `conda_envs.rascal`: R with DNAcopy, data.table, ggplot2 and Rascal 0.7.0, which is not on conda; the env's
  post-deploy script installs it from GitHub. An existing environment can be named by its prefix path instead.
