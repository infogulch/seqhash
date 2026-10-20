#!/bin/sh
# Build PDFs for a construction.
#   CONSTRUCTION=gf2e64|gf2e127 (default gf2e64)
#   VERSION = release label. Prefer a bare construction version like "gf2e64-v1.1".
#             If VERSION already starts with the construction name it is used as-is;
#             a legacy tag "v1.1" becomes "gf2e64-v1.1".
# Outputs (release asset names):
#   build/pdf/SPEC-<label>.pdf
#   build/pdf/seqhash-<label>.pdf   (combined; gf2e64 only)
set -e
cd "$(dirname "$0")/.."
CONSTRUCTION=${CONSTRUCTION:-gf2e64}
VERSION=${VERSION:-$(git describe --tags --always --dirty 2>/dev/null || echo draft)}

# Derive a single label without doubling the construction prefix.
case "$VERSION" in
  gf2e64-*|gf2e127-*) LABEL="$VERSION" ;;
  v*) LABEL="${CONSTRUCTION}-${VERSION}" ;;   # legacy tag v1.0 → gf2e64-v1.0
  *)  LABEL="${CONSTRUCTION}-${VERSION}" ;;
esac

OUT=build/pdf
mkdir -p "$OUT"
# Remove previous outputs for this label only
rm -f "$OUT/SPEC-${LABEL}.pdf" "$OUT/seqhash-${LABEL}.pdf"

COMMON="-f gfm+tex_math_dollars --pdf-engine=typst --lua-filter=scripts/pdf.lua
  -V papersize=a4 -V margin.x=2.2cm -V margin.y=2.4cm -V fontsize=10.5pt
  --include-in-header=scripts/pdf-header.typ --fail-if-warnings"

case "$CONSTRUCTION" in
  gf2e64)
    DOCS_DIR=docs/gf2e64
    echo "== SPEC → SPEC-${LABEL}.pdf"
    # shellcheck disable=SC2086
    pandoc "$DOCS_DIR/SPEC.md" $COMMON -M seqhash-docdir="$DOCS_DIR" -M seqhash-self=SPEC \
      -M date="$LABEL" -o "$OUT/SPEC-${LABEL}.pdf"
    echo "== combined → seqhash-${LABEL}.pdf"
    # shellcheck disable=SC2086
    pandoc "$DOCS_DIR/SPEC.md" "$DOCS_DIR/SECURITY.md" docs/DESIGN.md docs/HISTORY.md $COMMON \
      -M seqhash-combined=true \
      -M title="Associative Hash for Ordered Sequences" \
      -M subtitle="gf2e64: specification, security, design, history" \
      -M author=infogulch -M date="$LABEL" \
      --toc --toc-depth=2 --include-before-body=scripts/pdf-toc-break.typ \
      -o "$OUT/seqhash-${LABEL}.pdf"
    ;;
  gf2e127)
    echo "== SPEC → SPEC-${LABEL}.pdf"
    # shellcheck disable=SC2086
    pandoc docs/gf2e127/SPEC.md $COMMON -M seqhash-docdir=docs/gf2e127 -M seqhash-self=SPEC \
      -M date="$LABEL" -o "$OUT/SPEC-${LABEL}.pdf"
    ;;
  *)
    echo "unknown CONSTRUCTION=$CONSTRUCTION" >&2
    exit 1
    ;;
esac
ls -l "$OUT"/SPEC-"${LABEL}".pdf "$OUT"/seqhash-"${LABEL}".pdf 2>/dev/null || ls -l "$OUT"/SPEC-"${LABEL}".pdf
