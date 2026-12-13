#!/bin/sh
set -eu
cd "$(dirname "$0")"
mkdir -p local
if [ "${CHECK_GEO:-0}" = 1 ]; then python3 design.py; fi
python3 fetch.py
Rscript --vanilla prepare.R
