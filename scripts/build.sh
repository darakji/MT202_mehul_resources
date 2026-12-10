#!/usr/bin/env bash
set -euo pipefail
root="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
mkdir -p "$root/build"
compile() {
  local volume="$1" entry="$2" output="$3"
  (
    cd "$root/latex/$volume"
    latexmk -g -pdf -interaction=nonstopmode -halt-on-error -file-line-error "$entry.tex"
    if grep -E 'Overfull \\[hv]box|Missing character:|There were undefined references|There were undefined citations|Rerun to get cross-references right|Label\(s\) may have changed' "$entry.log"; then
      echo "Compilation quality check failed: $volume" >&2
      exit 1
    fi
    cp "$entry.pdf" "$root/build/$output"
  )
}
compile volume-I full-book Volume-I-Theory.pdf
compile volume-II main Volume-II-Solutions.pdf
compile volume-III revision Volume-III-Revision.pdf
