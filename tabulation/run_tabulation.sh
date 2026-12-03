#!/usr/bin/env bash
# Rebuild the paper's tables and figures from the archived public-repository results.
# Usage: bash tabulation/run_tabulation.sh [output folder]
# If no output folder is given, write under the current working directory.
set -eu

HERE="$(cd "$(dirname "$0")" && pwd)"
ROOT="$(cd "$HERE/.." && pwd)"
OUT="${1:-$PWD}"
mkdir -p "$OUT"

RS=""
for c in "$(command -v Rscript 2>/dev/null || true)" \
         /Library/Frameworks/R.framework/Resources/bin/Rscript \
         /opt/homebrew/bin/Rscript /usr/local/bin/Rscript /usr/bin/Rscript; do
  if [ -n "$c" ] && [ -x "$c" ]; then
    RS="$c"
    break
  fi
done

[ -n "$RS" ] || {
  echo "Rscript not found; install R or add it to PATH." >&2
  exit 1
}

cd "$OUT"
REPRO_ROOT="$ROOT" "$RS" "$HERE/tabulate_all_aligned.R"
echo "Tables and figures written under $OUT/results/"
