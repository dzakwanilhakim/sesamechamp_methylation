#!/usr/bin/env bash
# run_pipeline.sh
# End-to-end HNSCC methylation preprocessing pipeline.
#
# Usage:
#   bash run_pipeline.sh              # run both stages
#   bash run_pipeline.sh setup        # one-time install of R deps
#   bash run_pipeline.sh sesame       # stage 1 only
#   bash run_pipeline.sh champ        # stage 2 only
#
# Run from the project root. Exits on first error.

set -euo pipefail

# cd to the directory containing this script so config.yml and R/ resolve
# regardless of where the user invoked it from.
cd "$(dirname "$(readlink -f "$0")")"

CONFIG="config.yml"

run_setup()  { Rscript scripts/00_setup.R; }
run_sesame() { Rscript scripts/01_sesame.R --config "$CONFIG"; }
run_champ()  { Rscript scripts/02_champ.R  --config "$CONFIG"; }

stage="${1:-all}"
case "$stage" in
  setup)  run_setup ;;
  sesame) run_sesame ;;
  champ)  run_champ ;;
  all)
    run_sesame
    run_champ
    ;;
  *)
    echo "Unknown stage: $stage" >&2
    echo "Usage: $0 [setup|sesame|champ|all]" >&2
    exit 1
    ;;
esac

echo
echo "Done."
