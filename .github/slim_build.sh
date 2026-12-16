#!/usr/bin/env bash
# SPDX-FileCopyrightText: 2023 Christian Willberg <christian.willberg@dlr.de>, Jan-Timo Hesse <jan-timo.hesse@dlr.de>
#
# SPDX-License-Identifier: BSD-3-Clause

# Removes from a JuliaC bundle what only compilers and debuggers need: slim_build.sh <bundle> <program>
# share/licenses stays, the licenses of the bundled libraries require it.
set -euo pipefail
bundle=$1
program=$bundle/bin/$2
artifacts=$bundle/share/julia/artifacts
size() { echo "$1: $(du -sm "$bundle" | cut -f1) MB, $(find "$bundle" -type f | wc -l) files"; }

size before
find "$artifacts" -type f \( -name '*.a' -o -name '*.lib' -o -name '*.la' -o -name '*.pc' -o -name '*.cmake' \) -delete
rm -rf "$artifacts"/*/{include,logs,lib/tests} \
    "$artifacts"/*/share/{doc,man,info,gtk-doc,locale,gettext,aclocal}
strip --strip-debug "$program"
size after
