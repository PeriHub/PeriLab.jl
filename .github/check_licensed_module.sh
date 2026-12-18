#!/usr/bin/env bash
# SPDX-FileCopyrightText: 2023 Christian Willberg <christian.willberg@dlr.de>, Jan-Timo Hesse <jan-timo.hesse@dlr.de>
#
# SPDX-License-Identifier: BSD-3-Clause

# Checks that a compiled PeriLab loads a licensed module that uses one of its packages, as the ones from the license
# server do (local dev mode of ModuleLoader.jl): check_licensed_module.sh <program> <PeriLab source folder>
set -euo pipefail
program=$(realpath "$1")
source=$(realpath "$2")
work=$(mktemp -d)
cat > "$work/Check.jl" << 'EOF'
module Check
using LinearAlgebra: dot
println("licensed module loaded: ", dot([1, 2], [3, 4]))
end
EOF
printf 'features:\n  check:\n    modules:\n      - file: Check.jl\n        type: Interlayer\n' > "$work/config.yaml"
cp "$source"/examples/Additive/Zugstab.* "$work/"
cd "$work"
# The deck fails later without the real additive models; only the loading counts.
LICENSED_MODULES_CONFIG="$work/config.yaml" LICENSED_MODULES_DIR="$work" "$program" Zugstab.yaml > output.txt 2>&1 || true
grep -q "licensed module loaded: 11" output.txt || { tail -n 30 output.txt; echo "the licensed module did not load"; exit 1; }
echo "a licensed module loads"
