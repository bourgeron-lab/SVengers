#!/bin/bash
# Regenerate containers/environment.linux-64.lock, the explicit lock the Docker and
# Apptainer images and CI install from, out of containers/environment.yml.
# Run on linux-64 with micromamba (>= 1.5) after editing environment.yml, then commit both:
#   containers/lock.sh
# The lock pins every package by URL and md5: a rebuild installs exactly the same
# environment. To update dependencies, edit environment.yml and rerun.
# The build tools of the Cython extension (build-environment.yml: compiler, Cython,
# setuptools) are not in this lock: the container builder stages and CI install them over
# it with --freeze-installed, and the runtime image never carries them. After a pysam
# change here, rebuild svengers (its extension is compiled against this pysam); keep
# setuptools at the version pinned in pyproject.toml [build-system].
# The lock also carries what the images need beyond svengers' own dependencies, and
# environment.yml (also used on macOS) cannot list: procps-ng, Linux-only, for `ps`, which
# Nextflow reads task CPU and memory with.
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd)
[ "$(uname -s)-$(uname -m)" = "Linux-x86_64" ] || { echo "run on linux-64" >&2; exit 1; }
tmp=$(mktemp -d); trap 'rm -rf "$tmp"' EXIT
export MAMBA_ROOT_PREFIX="$tmp/root"
micromamba create -y -q -p "$tmp/env" -f "$here/environment.yml" procps-ng
micromamba env export -p "$tmp/env" --explicit --md5 > "$here/environment.linux-64.lock"
echo "$(grep -c '^https' "$here/environment.linux-64.lock") packages -> $here/environment.linux-64.lock"
