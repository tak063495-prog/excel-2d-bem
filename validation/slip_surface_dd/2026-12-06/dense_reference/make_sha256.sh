#!/bin/sh
# SHA256 of every file under dense_reference (except this list itself)
cd "$(dirname "$0")" && find . -type f ! -name SHA256SUMS.txt ! -path '*/__pycache__/*' | sort | xargs sha256sum > SHA256SUMS.txt
