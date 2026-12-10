#!/usr/bin/env bash
# Download the PharmCAT release that matches the vendored knowledge files.
set -euo pipefail
VERSION="${PHARMCAT_VERSION:-3.4.0}"
DEST="$(cd "$(dirname "$0")/.." && pwd)/tools"
mkdir -p "$DEST"
URL="https://github.com/PharmGKB/PharmCAT/releases/download/v${VERSION}/pharmcat-${VERSION}-all.jar"
echo "Downloading PharmCAT ${VERSION} -> ${DEST}/pharmcat.jar"
curl -fL --retry 3 -o "${DEST}/pharmcat.jar" "$URL"
java -jar "${DEST}/pharmcat.jar" -version
