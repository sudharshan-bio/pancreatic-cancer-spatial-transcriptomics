#!/bin/bash
set -eu
bash download.sh
if command -v sha256sum >/dev/null; then sha256sum -c checksums; else shasum -a 256 -c checksums; fi
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python -u analysis.py
python followup.py
