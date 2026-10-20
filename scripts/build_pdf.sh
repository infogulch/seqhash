#!/bin/sh
# Build PDFs for a construction.
#   CONSTRUCTION=gf2e64|gf2e127 (default gf2e64)
#   VERSION defaults to git describe / tag name
# Outputs:
#   build/pdf/<construction>-SPEC-<version>.pdf
#   build/pdf/<construction>-<version>.pdf   (combined, gf2e64 only)
set -e
cd "$(dirname "$0")/.."
CONSTRUCTION=${CONSTRUCTION:-gf2e64}
VERSION=${VERSION:-$(git describe --tags --always --dirty 2>/dev/null || echo draft)}
OUT=build/pdf
mkdir -p "$OUT"

COMMON="-f gfm+tex_math_dollars --pdf-engine=typst --lua-filter=scripts/pdf.lua
  -V papersize=a4 -V margin.x=2.2cm -V margin.y=2.4cm -V fontsize=10.5pt
  --include-in-header=scripts/pdf-header.typ --fail-if-warnings"

case "$CONSTRUCTION" in
  gf2e64)
    DOCS_DIR=docs/gf2e64
    # combined uses SPEC SECURITY + shared DESIGN HISTORY
    META="-M seqhash-docdir=docs/gf2e64 -M seqhash-docs=SPEC -M seqhash-docs=SECURITY"
    META="$META -M seqhash-docdir-shared=docs -M seqhash-docs=DESIGN -M seqhash-docs=HISTORY"
    echo "== SPEC ($CONSTRUCTION)"
    # shellcheck disable=SC2086
    pandoc "$DOCS_DIR/SPEC.md" $COMMON -M seqhash-docdir="$DOCS_DIR" -M seqhash-self=SPEC \
      -M date="$VERSION" -o "$OUT/${CONSTRUCTION}-SPEC-${VERSION}.pdf"
    echo "== combined"
    # shellcheck disable=SC2086
    pandoc "$DOCS_DIR/SPEC.md" "$DOCS_DIR/SECURITY.md" docs/DESIGN.md docs/HISTORY.md $COMMON \
      -M seqhash-combined=true \
      -M title="Associative Hash for Ordered Sequences" \
      -M subtitle="gf2e64: specification, security, design, history" \
      -M author=infogulch -M date="$VERSION" \
      --toc --toc-depth=2 --include-before-body=scripts/pdf-toc-break.typ \
      -o "$OUT/${CONSTRUCTION}-${VERSION}.pdf"
    ;;
  gf2e127)
    echo "== SPEC ($CONSTRUCTION)"
    # shellcheck disable=SC2086
    pandoc docs/gf2e127/SPEC.md $COMMON -M seqhash-docdir=docs/gf2e127 -M seqhash-self=SPEC \
      -M date="$VERSION" -o "$OUT/${CONSTRUCTION}-SPEC-${VERSION}.pdf"
    ;;
  *)
    echo "unknown CONSTRUCTION=$CONSTRUCTION" >&2
    exit 1
    ;;
esac
ls -l "$OUT"
