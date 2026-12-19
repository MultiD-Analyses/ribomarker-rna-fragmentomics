#!/bin/bash
# Container entrypoint: runs the pipeline's run command inside the ribomarker conda environment.
#
# Usage (from docker run; the starter scripts write this command):
#   docker run ... IMAGE run SHEET OUTPUT [options]
#   docker run ... IMAGE run --demo OUTPUT
#   docker run ... IMAGE run --help
#   docker run ... IMAGE merge OUT --sheet COHORT_SHEET RUN_DIR ...   (release 0.4.1: batches of a cohort into one folder)
#   apptainer run ... SIF batches SHEET OUT --fastq-dir DIR ...         (release 0.4.1: a cohort split for SLURM)
#   docker run ... IMAGE report RUN_DIR --sheet METADATA.csv            (release 0.4.1: the report with new metadata)

set -euo pipefail

# Activate conda environment
source /opt/conda/etc/profile.d/conda.sh
conda activate ribomarker

# The run command: docker run ... IMAGE run SHEET OUTPUT [options]. It works only in
# OUTPUT (Snakemake's working folder), so the image can be read-only and any --user works. exec, so
# that a Ctrl-C or `docker stop` reaches it; no --unlock here (a lock is only removed with run --unlock).
if [ "${1:-}" = "run" ]; then
  shift
  if [ ! -w "${HOME:-/}" ]; then
    export HOME=/tmp       # a --user without a home folder: Snakemake and MultiQC keep caches under $HOME
  fi
  exec python /pipeline/scripts/main.py run "$@"
fi

# The merge command (release 0.4.1): joins the batch run folders of a cohort; it writes only into OUT.
if [ "${1:-}" = "merge" ]; then
  shift
  if [ ! -w "${HOME:-/}" ]; then
    export HOME=/tmp       # merge runs MultiQC (the cohort's report), which keeps caches under $HOME
  fi
  exec python /pipeline/scripts/main.py merge "$@"
fi

# The report command (release 0.4.1): a run's QC report made again with a metadata sheet; it writes only into the
# run folder's qc/ (and a cohort folder's summary).
if [ "${1:-}" = "report" ]; then
  shift
  if [ ! -w "${HOME:-/}" ]; then
    export HOME=/tmp       # MultiQC keeps caches under $HOME
  fi
  exec python /pipeline/scripts/main.py report "$@"
fi

# The batches command (release 0.4.1): writes the batch sheets and the SLURM script into OUT; runs nothing.
if [ "${1:-}" = "batches" ]; then
  shift
  exec python /pipeline/scripts/main.py batches "$@"
fi

# Without arguments, or with --help: the run command's help. Anything else is refused.
case "${1:-}" in
  ""|-h|--help) exec python /pipeline/scripts/main.py run --help ;;
esac
echo "ERROR: unknown command '$1'. This image runs: run SHEET OUTPUT [options]   (help: run --help)" >&2
echo "       and: merge OUT --sheet COHORT_SHEET RUN_DIR ...   (help: merge --help)" >&2
echo "       and: batches SHEET OUT --fastq-dir DIR ...   (help: batches --help)" >&2
echo "       and: report RUN_DIR --sheet METADATA.csv   (help: report --help)" >&2
exit 2
