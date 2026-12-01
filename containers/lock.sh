#!/bin/bash
# Regenerate containers/environment.linux-64.lock, the explicit lock the Docker and
# Apptainer images and CI install from, out of containers/environment.yml.
# Run on linux-64 with micromamba (>= 1.5) after editing environment.yml, then commit both:
#   containers/lock.sh
# The lock pins every package by URL and md5: a rebuild installs exactly the same
# environment. To update dependencies, edit environment.yml and rerun.
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd)
[ "$(uname -s)-$(uname -m)" = "Linux-x86_64" ] || { echo "run on linux-64" >&2; exit 1; }
tmp=$(mktemp -d); trap 'rm -rf "$tmp"' EXIT
export MAMBA_ROOT_PREFIX="$tmp/root"
micromamba create -y -q -p "$tmp/env" -f "$here/environment.yml"
micromamba env export -p "$tmp/env" --explicit --md5 > "$here/environment.linux-64.lock"
echo "$(grep -c '^https' "$here/environment.linux-64.lock") packages -> $here/environment.linux-64.lock"
