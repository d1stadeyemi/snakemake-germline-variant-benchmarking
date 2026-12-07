#!/usr/bin/env bash
# Download a URL to a file safely.
#   fetch.sh <url> <output>
# Writes to <output>.part first and renames on success, so an interrupted
# download never looks finished. Retries transient errors and resumes partial
# files. Works for https://, ftp:// and file:// URLs.
set -euo pipefail

url="$1"
out="$2"
mkdir -p "$(dirname "$out")"

echo "[fetch] $url -> $out"
curl --fail --location --silent --show-error \
     --retry 5 --retry-delay 15 --retry-all-errors \
     --continue-at - \
     --output "$out.part" "$url"
mv "$out.part" "$out"
echo "[fetch] done: $(du -h "$out" | cut -f1)"
