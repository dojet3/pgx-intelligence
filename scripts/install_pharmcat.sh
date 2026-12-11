#!/usr/bin/env bash
# Install the PharmCAT release that matches the vendored knowledge files.
# The jar is verified against the pinned SHA-256 in scripts/pharmcat.sha256
# whenever it is installed AND whenever an existing (e.g. cached) jar is reused.
#
# To use another version, set PHARMCAT_VERSION and PHARMCAT_SHA256 together.
set -euo pipefail
HERE="$(cd "$(dirname "$0")" && pwd)"
DEST="$(cd "$HERE/.." && pwd)/tools"
JAR="${DEST}/pharmcat.jar"
VERSION="${PHARMCAT_VERSION:-3.4.0}"
if [[ "$VERSION" == "3.4.0" ]]; then
  EXPECTED="${PHARMCAT_SHA256:-$(cut -d' ' -f1 "$HERE/pharmcat.sha256")}"
else
  EXPECTED="${PHARMCAT_SHA256:?set PHARMCAT_SHA256 when overriding PHARMCAT_VERSION}"
fi

sha256() { if command -v sha256sum >/dev/null; then sha256sum "$1" | cut -d' ' -f1; else shasum -a 256 "$1" | cut -d' ' -f1; fi; }

mkdir -p "$DEST"
if [[ -f "$JAR" ]]; then
  if [[ "$(sha256 "$JAR")" == "$EXPECTED" ]]; then
    echo "Existing PharmCAT jar verified (SHA-256 OK) -> $JAR"
    exit 0
  fi
  echo "Existing jar does not match the pinned checksum; replacing it" >&2
  rm -f "$JAR"
fi

URL="https://github.com/PharmGKB/PharmCAT/releases/download/v${VERSION}/pharmcat-${VERSION}-all.jar"
TMP="$(mktemp "${DEST}/pharmcat.XXXXXX.part")"
trap 'rm -f "$TMP"' EXIT
echo "Downloading PharmCAT ${VERSION}"
curl -fL --retry 3 -o "$TMP" "$URL"
ACTUAL="$(sha256 "$TMP")"
if [[ "$ACTUAL" != "$EXPECTED" ]]; then
  echo "SHA-256 mismatch for PharmCAT ${VERSION}: expected ${EXPECTED}, got ${ACTUAL}" >&2
  exit 1
fi
mv "$TMP" "$JAR"
trap - EXIT
echo "Checksum OK -> $JAR"
java -jar "$JAR" -version
