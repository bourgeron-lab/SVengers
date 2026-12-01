#!/bin/bash
# One-command SVengers benchmark: SVengers from this checkout on the benchmark genomes (SLURM), evaluated against
# the frozen call sets of the other callers, one summary directory per tag. See README.md and bench.example.toml.
#   bench.sh --config site.toml --tag NAME [--arms platinum,hg002,ghfc] [--eval-only] [--dry-run]
# The driver needs Python >= 3.11 (tomllib): $BENCH_PYTHON, else [run] python of the configuration, else python3.
set -euo pipefail
here=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
cfg=""; prev=""
for a in "$@"; do
  case $a in --config=*) cfg=${a#--config=} ;; esac
  [ "$prev" = --config ] && cfg=$a
  prev=$a
done
py=${BENCH_PYTHON:-}
if [ -z "$py" ] && [ -n "$cfg" ] && [ -f "$cfg" ]; then
  py=$(sed -n 's/^[[:space:]]*python[[:space:]]*=[[:space:]]*"\([^"]*\)".*/\1/p' "$cfg" | head -n 1)
fi
py=${py:-python3}
if ! "$py" -c 'import sys, tomllib; sys.exit(sys.version_info < (3, 11))' 2>/dev/null; then
  echo "bench.sh: $py is not Python >= 3.11; set BENCH_PYTHON or [run] python" >&2
  exit 1
fi
exec "$py" "$here/bench.py" "$@"
