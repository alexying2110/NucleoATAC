#!/bin/bash
# Run the Rust unit tests. The test binary links libpython (pyo3), so point it at the env's lib dir.
set -euo pipefail
PY=${PYO3_PYTHON:-$(command -v python3)}
LIB=$("$PY" -c 'import sysconfig; print(sysconfig.get_config_var("LIBDIR"))')
cd "$(dirname "$0")"
BIN=$(PYO3_PYTHON="$PY" cargo test --release -j 2 --no-run --message-format=json 2>/dev/null \
      | "$PY" -c 'import sys,json; print([json.loads(l)["executable"] for l in sys.stdin if "\"executable\":\"" in l][-1])')
DYLD_LIBRARY_PATH="$LIB" LD_LIBRARY_PATH="$LIB" "$BIN"
