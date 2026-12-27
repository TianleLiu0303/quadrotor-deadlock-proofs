#!/usr/bin/env bash
# Run from a clean checkout on Linux or WSL2. No administrative privileges needed.
set -euo pipefail
cd "$(dirname "$0")"
python_bin="${PYTHON:-python3}"
export PYTHONNOUSERSITE=1
export PYTHONDONTWRITEBYTECODE=1
if [[ "$(uname -s)" != Linux ]] || ! command -v "${CXX:-g++}" >/dev/null; then
    echo 'The full run needs Linux or WSL2 and a C++17 compiler (g++).' >&2
    exit 2
fi
"$python_bin" -c 'import sys; sys.exit(0 if sys.version_info[:2] == (3,12) else "Use Python 3.12, e.g. PYTHON=python3.12 bash reproduce.sh")'
pins=experiments/paired/requirements.txt
if ! "$python_bin" - "$pins" <<'PY'
import sys
from importlib import metadata
from pathlib import Path
for line in Path(sys.argv[1]).read_text().splitlines():
    name, version = line.split("==")
    try:
        if metadata.version(name) != version:
            sys.exit(1)
    except metadata.PackageNotFoundError:
        sys.exit(1)
PY
then
    env_dir=.venv-certdar
    if [[ ! -x "$env_dir/bin/python" ]]; then
        "$python_bin" -m venv "$env_dir"
    fi
    python_bin="$env_dir/bin/python"
    unset PYTHONPATH
    "$python_bin" -m pip install --disable-pip-version-check --only-binary=:all: -r "$pins"
fi
exec "$python_bin" -B reproduce.py "$@"
