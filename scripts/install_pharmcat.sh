#!/usr/bin/env bash
# Download the PharmCAT release that matches the vendored knowledge files and
# verify its SHA-256 before it is ever executed.
#
# The pinned checksum was recorded from the official v3.4.0 release asset.
# To use another version, set both PHARMCAT_VERSION and PHARMCAT_SHA256.
set -euo pipefail
VERSION="${PHARMCAT_VERSION:-3.4.0}"
if [[ "$VERSION" == "3.4.0" ]]; then
  EXPECTED="${PHARMCAT_SHA256:-9317ef632bf6c9786ff0d9d455d4c9f6d2882ebd66ad7256b4ae958ddf454741}"
else
  EXPECTED="${PHARMCAT_SHA256:?set PHARMCAT_SHA256 when overriding PHARMCAT_VERSION}"
fi
DEST="$(cd "$(dirname "$0")/.." && pwd)/tools"
mkdir -p "$DEST"
URL="https://github.com/PharmGKB/PharmCAT/releases/download/v${VERSION}/pharmcat-${VERSION}-all.jar"
TMP="$(mktemp "${DEST}/pharmcat.XXXXXX.part")"
trap 'rm -f "$TMP"' EXIT

echo "Downloading PharmCAT ${VERSION}"
curl -fL --retry 3 -o "$TMP" "$URL"

if command -v sha256sum >/dev/null; then ACTUAL="$(sha256sum "$TMP" | cut -d' ' -f1)"
else ACTUAL="$(shasum -a 256 "$TMP" | cut -d' ' -f1)"; fi
if [[ "$ACTUAL" != "$EXPECTED" ]]; then
  echo "SHA-256 mismatch for PharmCAT ${VERSION}: expected ${EXPECTED}, got ${ACTUAL}" >&2
  exit 1
fi
mv "$TMP" "${DEST}/pharmcat.jar"
trap - EXIT
echo "Checksum OK -> ${DEST}/pharmcat.jar"
java -jar "${DEST}/pharmcat.jar" -version
