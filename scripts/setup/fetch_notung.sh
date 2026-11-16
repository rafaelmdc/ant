#!/usr/bin/env bash
# Download Notung 2.9.1.5 (proposal Step 8) into tools/notung/ and verify its checksum.
# Notung is free for academic use and is not on conda; Java comes from the ant-phylo
# environment. The tools/ directory is ignored by Git.
#
# Usage (from anywhere):  bash scripts/setup/fetch_notung.sh
# Run Notung:             java -jar tools/notung/Notung-2.9.1.5/Notung-2.9.1.5.jar --help
set -euo pipefail

VERSION="2.9.1.5"
URL="https://amberjack.compbio.cs.cmu.edu/Notung/Notung-${VERSION}.zip"
SHA256="81cbff670ab4d2416c01eba503f81c454aa5a724b0982373dd17510113882ae6"  # checked 2026-11-16

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
DEST="${ROOT}/tools/notung"
ZIP="${DEST}/Notung-${VERSION}.zip"
JAR="${DEST}/Notung-${VERSION}/Notung-${VERSION}.jar"

if [[ -f "${JAR}" ]]; then
  echo "Notung ${VERSION} already present: ${JAR}"
  exit 0
fi

mkdir -p "${DEST}"
echo "Downloading ${URL}"
curl -fsSL --retry 3 -o "${ZIP}" "${URL}"

echo "${SHA256}  ${ZIP}" | sha256sum --check --status || {
  echo "Checksum mismatch for ${ZIP}; expected ${SHA256}" >&2
  rm -f "${ZIP}"
  exit 1
}

unzip -q -o "${ZIP}" -d "${DEST}/Notung-${VERSION}"
echo "Notung ${VERSION} installed: ${JAR}"
echo "Run with: java -jar ${JAR} --help   (Java from the ant-phylo environment)"
