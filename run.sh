#!/bin/sh
set -eu
cd "$(dirname "$0")"
case "${1:-demo}" in
demo) cd code; Rscript --vanilla crossed_score.R example.tsv calculated.tsv; python3 audit.py; exit 0;;
raw) cd rebuild; python3 fetch.py; python3 verify_design.py; Rscript --vanilla rebuild.R; Rscript --vanilla shortlist.R; cd ..;;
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
