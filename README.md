# Crossed evaluation of gene expression predictions

This repository compares the same predictions under two target processing choices. It scores the observed case-control contrast or the mean within-patient difference in a new study. It does not predict individual outcomes.

## Try your own data

Run `Rscript --vanilla code/crossed_score.R code/example.tsv calculated.tsv` from the repository root. Only R and data.table are needed. Supply a tab-delimited file with one row per task and gene. Use unique task/gene keys, two centres (eO and eR), corresponding positive half-widths (hO and hR) for nominal 95% prediction intervals, and two target effects (yO and yR). Select genes without target information. Align genes, sign, units, patients and assay before comparison. The example contains 1,000 fixed genes per disease.

OO, OR, RO and RR denote mean interval scores. The first letter indicates development processing and the second the target. O means deposited and R means study-specific RMA. Each score averages width plus 40 times the distance outside the interval. Lower is better. Both is RR minus OO. FixedO is RO minus OO and fixedR is RR minus OR. A sign change between both and fixedR is flagged as reversal. A sign change between the two fixed-target comparisons is flagged as dependent. Development and assessment are averages of the two simple differences along each factor. They sum to both. Interaction is fixedR minus fixedO. These are descriptive, scale-dependent comparisons. Near-zero differences can easily change signs.

## Reproduce the study

* `sh run.sh demo` runs the example and an independent Python arithmetic audit of the 256 evaluation combinations from supplied aggregate predictions and observations. Compare code/calculated.tsv with code/example_result.tsv at numerical tolerance 1e-8.
* `sh run.sh raw` downloads the eight series matrices and selected 257 arrays from NCBI GEO (about 2.1 GB compressed), checks hashes and design, processes them and runs all models, diagnostics and figures. Run from a writable copy. See rebuild/README.md for dependencies and sampling details. Use a UTF-8 locale. Figure generation needs Cairo and Arial or a compatible font. R and Bioconductor versions are in rebuild/session.txt.
* `sh run.sh processed` starts from rebuild/local/full and rebuild/local/input created by the raw workflow. Re-running replaces generated tables. Numerical reproduction may depend on package versions. Derived donor matrices and downloads are excluded from version control.

## Outputs and scope

The two designated target series are GSE9452 and GSE60542. Their predictions were fixed before expression retrieval within this project. Prior exploration informed the method. Pooling, rotations, factorial summaries, all-study resampling and tolerance analyses must not be interpreted as independent replications. See code/results.tsv for each rule and processing combination. N disables quantile normalization and C centres N. The R column in results.tsv is a development disagreement statistic. The columns dev and target specify processing. Missingness is disallowed for the selected data. contrasts.tsv is based on 2,000 target-only draws. joint_summary.tsv uses 1,000 all-study draws. Differences and anchors are descriptive, repeated uses of eight studies. K varies from 100 to 5,000. The primary score comparison is grouped. Development includes two studies per design.

The raw resources remain at GEO. See rebuild/files.tsv for URLs and SHA-256 digests, rebuild/samples.tsv for public array accessions, within-series labels and eligibility. No clinical records, individual expression vectors or private correspondence are distributed. Software was developed with OpenAI Codex assistance. Original third-party terms apply to the respective data and software.
