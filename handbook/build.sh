#!/usr/bin/env bash
set -euo pipefail

DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
python3 "$DIR/lint_tex.py"

for tex in "$DIR"/*.tex; do
    [ -e "$tex" ] || continue
    echo "Compiling $(basename "$tex")..."
    /opt/homebrew/bin/tectonic "$tex"
done
