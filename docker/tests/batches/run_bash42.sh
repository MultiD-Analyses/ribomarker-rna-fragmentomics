#!/usr/bin/env bash
# Test layer 2 of `batches` under bash 4.2 (a cluster's bash may be that old), in Docker's bash:4.2 image.
#   bash docker/tests/batches/run_bash42.sh       (from the repository root; Docker running; pipeline conda environment)
# Makes a test cohort with `batches` (as test_batches_script.py does), then runs script_tests.sh with bash 4.2.
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")/../../.."
W=$(mktemp -d)
python - "$W" <<'PY'
import sys
from pathlib import Path
sys.path.insert(0, 'docker/tests/batches')
import test_batches_script
test_batches_script.make_cohort(Path(sys.argv[1]))
PY
docker run --rm -u "$(id -u):$(id -g)" -v "$W:$W" -v "$PWD/docker/tests/batches:/tests:ro" bash:4.2 \
  bash /tests/script_tests.sh "$W"
echo "(test folder: $W)"
