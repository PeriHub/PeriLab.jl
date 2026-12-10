#!/bin/sh
# SPDX-FileCopyrightText: 2023 Christian Willberg <christian.willberg@dlr.de>, Jan-Timo Hesse <jan-timo.hesse@dlr.de>
#
# SPDX-License-Identifier: BSD-3-Clause

# Runs the HTTP API against the working tree, without building the image:
#   app/dev.sh [uvicorn args, e.g. --reload]
# Needs uv and the PeriLab app shim (`pkg> app dev .` -> ~/.julia/bin/PeriLab). The repo .env
# (licensed modules in local dev mode, machine settings such as PERILAB_JOBS_DIR or
# MAX_CONCURRENT_JOBS) is loaded if present and wins over the environment; the defaults below
# apply to variables set in neither.
# After a change in src/ the next request precompiles first (see the precompile workload in
# src/PeriLab.jl, which developers can switch off).
set -eu
cd "$(dirname "$0")/.."
if [ -f .env ]; then set -a; . ./.env; set +a; fi
export PERILAB_BIN="${PERILAB_BIN:-$HOME/.julia/bin/PeriLab}"
export PERILAB_JOBS_DIR="${PERILAB_JOBS_DIR:-${TMPDIR:-/tmp}/perilab-api-dev}"
export PERILAB_VERSION_FILE="${PERILAB_VERSION_FILE:-$PWD/Project.toml}"
export PERILAB_COMMIT="${PERILAB_COMMIT:-$(git rev-parse --short=9 HEAD)$(git diff --quiet || echo -dirty)}"
# the image's port and interfaces, so that PeriHub reaches it in place of the container
exec uv run --no-project --with-requirements requirements.txt \
    uvicorn app.main:app --host "${HOST:-0.0.0.0}" --port "${PORT:-3000}" "$@"
