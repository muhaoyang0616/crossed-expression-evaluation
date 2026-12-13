#!/bin/sh
set -eu
cd "$(dirname "$0")"
case "${1:-demo}" in
demo) cd code; Rscript --vanilla crossed_score.R example.tsv calculated.tsv; python3 audit.py; Rscript --vanilla bound_cli.R example.tsv bounds_demo.tsv; python3 audit_rna.py; exit 0;;
raw) cd rebuild; python3 fetch.py; python3 verify_design.py; Rscript --vanilla rebuild.R; Rscript --vanilla shortlist.R; cd ..; sh uc/run.sh; sh ptc/run.sh;;
processed) ;;
*) echo "Usage: sh run.sh [demo|raw|processed]"; exit 1;;
esac
cd code
mkdir -p input
cp ../rebuild/local/input/*.rds input/
Rscript --vanilla summarize.R ../rebuild/local/full
for f in predict score export diagnostic rotations checks stress example figures;do Rscript --vanilla "$f.R";done
python3 audit.py
Rscript --vanilla crossed_score.R example.tsv calculated.tsv
Rscript --vanilla freeze.R UC GSE128682 14 16
Rscript --vanilla freeze.R UC GSE109142 206 20
Rscript --vanilla freeze.R PTC TCGA-THCA 59 59
Rscript --vanilla test_bounds.R
Rscript --vanilla bound_cli.R example.tsv bounds_demo.tsv
for f in array_bounds rna swaps;do Rscript --vanilla "$f.R";done

python3 audit_rna.py
Rscript --vanilla extension_figures.R
