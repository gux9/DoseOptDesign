#!/bin/sh
# =============================================================================
# run_all.sh -- run every script; a thin wrapper around run_all.R
#
#   sh scripts/run_all.sh                       # 10^6 replications everywhere
#   DOSEOPT_NSIM=20000 sh scripts/run_all.sh    # quick check of the pipeline
#   DOSEOPT_CORES=8 sh scripts/run_all.sh       # limit the worker processes
#
# In RStudio, source scripts/run_all.R instead; its settings are at the top.
# Environment variables set here are passed through to every script.
# =============================================================================
set -e
DIR=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
exec Rscript "$DIR/run_all.R"
