#!/bin/sh
set -eu
cd "$(dirname "$0")"
mkdir -p local/raw
if ! python3 fetch.py >local/files.log; then
    python3 batch.py
    python3 fetch.py >local/files.log
fi
Rscript --vanilla normalize.R >local/normalize.log 2>&1
cat local/normalize.log
