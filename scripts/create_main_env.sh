#!/usr/bin/env bash
set -euo pipefail

ENVIRONMENT_NAME="${1:-scDRBench_env}"
PROJECT_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"

if ! command -v conda >/dev/null 2>&1; then
  echo "conda was not found on PATH. Install Miniconda/Miniforge first." >&2
  exit 1
fi

conda env create --name "$ENVIRONMENT_NAME" --file "$PROJECT_ROOT/environments/main.yml"
echo "Environment created. Verify it with:"
echo "conda run -n $ENVIRONMENT_NAME python '$PROJECT_ROOT/cli.py' doctor --methods ''"
echo "conda run -n $ENVIRONMENT_NAME python '$PROJECT_ROOT/tests/smoke_test.py'"
