#!/bin/sh
# Build PDFs of the docs with pandoc + Typst.
#   build/pdf/seqhash-<version>.pdf   combined: SPEC, SECURITY, DESIGN, HISTORY
#                                     (TOC and each document start on a new page)
#   build/pdf/SPEC-<version>.pdf      standalone specification
# Requires pandoc (>= 3.1) and typst on PATH. VERSION defaults to `git describe`.
set -e
cd "$(dirname "$0")/.."
DOCS="SPEC SECURITY DESIGN HISTORY"
VERSION=${VERSION:-$(git describe --tags --always --dirty 2>/dev/null || echo draft)}
OUT=build/pdf
mkdir -p "$OUT"
rm -f "$OUT"/*.pdf

# Fail on warnings (e.g. missing glyphs) so broken renders don't ship silently.
COMMON="-f gfm+tex_math_dollars --pdf-engine=typst --lua-filter=scripts/pdf.lua
  -V papersize=a4 -V margin.x=2.2cm -V margin.y=2.4cm -V fontsize=10.5pt
  --include-in-header=scripts/pdf-header.typ --fail-if-warnings"

META="-M seqhash-docdir=docs"
for d in $DOCS; do META="$META -M seqhash-docs=$d"; done

echo "== SPEC"
# shellcheck disable=SC2086
pandoc docs/SPEC.md $COMMON $META -M seqhash-self=SPEC -M date="$VERSION" -o "$OUT/SPEC-$VERSION.pdf"

echo "== combined"
# shellcheck disable=SC2086
pandoc $(for d in $DOCS; do printf 'docs/%s.md ' "$d"; done) $COMMON $META \
  -M seqhash-combined=true \
  -M title="Associative Hash for Ordered Sequences" \
  -M subtitle="seqhash: specification, security analysis, design, and history" \
  -M author=infogulch -M date="$VERSION" \
  --toc --toc-depth=2 --include-before-body=scripts/pdf-toc-break.typ \
  -o "$OUT/seqhash-$VERSION.pdf"

ls -l "$OUT"
