#!/usr/bin/env bash
# Optional: install PharmCAT's own VCF preprocessor (3.4.0) for the independent
# "native" cross-check (pgx analyze --pharmcat-native --reference-fasta ...).
# Both downloads are verified against scripts/pharmcat_preprocessor.sha256.
# Needs: bcftools >= 1.18 and bgzip on PATH, Python packages pandas + colorama
# (pip install -c requirements.lock -c requirements-native.lock -e '.[native]').
set -euo pipefail
HERE="$(cd "$(dirname "$0")" && pwd)"
DEST="$(cd "$HERE/.." && pwd)/tools/preprocessor"
VERSION=3.4.0
BASE="https://github.com/PharmGKB/PharmCAT/releases/download/v${VERSION}"
sha256() { if command -v sha256sum >/dev/null; then sha256sum "$1" | cut -d' ' -f1; else shasum -a 256 "$1" | cut -d' ' -f1; fi; }
pinned() { grep " $1\$" "$HERE/pharmcat_preprocessor.sha256" | cut -d' ' -f1; }

fetch() {   # fetch <file> <dest>; verifies the pinned SHA-256, also for a cached copy
  local name="$1" dest="$2"
  if [[ -f "$dest" && "$(sha256 "$dest")" == "$(pinned "$name")" ]]; then echo "cached, SHA-256 OK: $name"; return; fi
  local tmp; tmp="$(mktemp "${dest}.XXXXXX.part")"
  curl -fL --retry 3 -o "$tmp" "$BASE/$name"
  if [[ "$(sha256 "$tmp")" != "$(pinned "$name")" ]]; then rm -f "$tmp"; echo "SHA-256 mismatch: $name" >&2; exit 1; fi
  mv "$tmp" "$dest"; echo "downloaded, SHA-256 OK: $name"
}

for tool in bcftools bgzip; do
  command -v "$tool" >/dev/null || { echo "missing $tool (e.g. sudo apt install bcftools tabix)" >&2; exit 1; }
done
mkdir -p "$DEST"
fetch "pharmcat-preprocessor-${VERSION}.tar.gz" "$DEST/../pharmcat-preprocessor.tar.gz"
tar -xzf "$DEST/../pharmcat-preprocessor.tar.gz" -C "$DEST" --strip-components=1
fetch "pharmcat_positions_${VERSION}.vcf.bgz" "$DEST/pharmcat_positions.vcf.bgz"
python3 -c "import pandas, colorama" 2>/dev/null || echo "note: pip install -c requirements.lock -c requirements-native.lock -e '.[native]' before use" >&2
echo "PharmCAT preprocessor ${VERSION} -> $DEST"
