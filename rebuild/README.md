# Rebuilding cohort inputs from GEO

Work inside this directory. The workflow needs Python 3.11+, R with data.table, matrixStats, affy, affyio, hgu133plus2cdf, hgu133plus2.db, AnnotationDbi and limma, and the command-line programs curl, gzip and sed. Use the package versions in session.txt to reproduce the original annotation. The original run used macOS with the C locale for R. No login or private data are needed.

```sh
python3 fetch.py
python3 verify_design.py
Rscript --vanilla rebuild.R
Rscript --vanilla shortlist.R
```

The first command retrieves approximately 2.11 GB of compressed files into local/raw. It verifies all file sizes and SHA-256 digests from files.tsv. Existing files are checked and reused. To check a populated cache without networking, use python3 fetch.py --verify-only. A changed upstream file must be reconciled before analysis. Preserve the supplied manifest. The original execution used an existing cache and tested hash verification, header parsing, preprocessing, ranking and numerical comparison. Network retrieval of the entire archive was not repeated.

The series matrix includes public metadata for included and excluded arrays. verify_design.py independently decodes these headers and compares them with samples.tsv. Run Python without optimization so validation assertions remain active. Donor labels have meaning only within a series. D denotes inflamed ulcerative colitis tissue or primary papillary thyroid carcinoma. C denotes control mucosa or paired normal thyroid. Excluded records have blank arm and donor fields. No extra array enters preprocessing.

|Series|Available|Included|Contrast|
|---|---:|---:|---|
|GSE16879|133|30|24 baseline UC and 6 colon controls|
|GSE38713|43|28|15 active involved UC and 13 controls|
|GSE9452|26|13|8 macroscopically inflamed UC and 5 controls|
|GSE13367|56|18|8 inflamed UC and 10 control biopsies|
|GSE3467|18|18|9 pairs|
|GSE3678|14|14|7 pairs|
|GSE60542|92|48|24 distinct primary-normal pairs|
|GSE33630|105|88|44 complete PTC-normal pairs|

rebuild.R writes local/full/GSE*.rds with 20,823 gene symbols. Each file contains four lists. O uses the deposited series matrix with log2(maximum(value, 1)) for linear data (99th percentile above 100 or nonnegative range with 99th minus 1st percentile above 50). R applies RMA to included CEL arrays within study. N disables quantile normalization within RMA. C centers N by the all-gene median per UC sample or per PTC paired difference. Only probes mapping to a single symbol are retained, then averaged by symbol. Within each list a contains cases and b controls for UC. For PTC, a contains matched differences and b is NULL. Align by symbol before analyzing. The R script also accepts one or more GSE identifiers for selective reconstruction.

shortlist.R ranks genes by absolute inverse-variance weighted Z using only O from GSE16879 and GSE38713 or GSE3467 and GSE3678. Ties are ordered by symbol. The rankings are written as local/*_ranking.tsv and the corresponding first 1,000 genes for all eight series as local/input/GSE*.rds. The earlier analysis used GSE13367 and GSE33630 as targets. They are retained for rotational sensitivity analyses. GSE9452 and GSE60542 are the designated evaluation targets. Neither the initial discovery of the question nor the later sensitivity analyses are blinded.
