#!/usr/bin/env bash
# Download the archived proteomes used to build the S matrix, check them, and
# unpack them into Data/proteomes/.
#
# Usage (from anywhere): bash Scripts/2_GetTheProteomes/download_proteomes.sh
# An interrupted download is resumed when the script is run again.
set -euo pipefail

# ── FILL IN after publishing the deposit ─────────────────────────────────────
# Zenodo:   https://zenodo.org/records/<RECORD_ID>/files/msmp_proteomes_v1.tar.gz?download=1
# Figshare: https://ndownloader.figshare.com/files/<FILE_ID>
URL="${URL:-https://zenodo.org/records/25797004/files/msmp_proteomes_v1.tar.gz?download=1}"
MD5="${MD5:-2d4e5db576d630937eda57bd330434e2}"
# ─────────────────────────────────────────────────────────────────────────────

die() { echo "ERROR: $*" >&2; exit 1; }
[[ -n "$URL" && -n "$MD5" ]] || die "URL and MD5 are not set at the top of this script."
for t in curl tar md5sum; do command -v "$t" >/dev/null || die "$t is not installed"; done

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
DEST="$ROOT/Data/proteomes"
PART="$ROOT/Data/.msmp_proteomes_v1.tar.gz.part"
md5_of() { md5sum < "$1" | cut -d' ' -f1; }

verify() {   # every file listed in the manifest is present and identical
  [[ -f "$DEST/proteome_manifest.tsv" ]] || return 1
  ( cd "$DEST" && tail -n +2 proteome_manifest.tsv | awk -F'\t' '{print $5 "  " $3}' | md5sum -c --quiet - )
}
count() { echo $(($(wc -l < "$DEST/proteome_manifest.tsv") - 1)); }

if verify 2>/dev/null; then echo "All $(count) proteomes are already in $DEST"; exit 0; fi

mkdir -p "$ROOT/Data"
if [[ ! -f "$PART" || "$(md5_of "$PART")" != "$MD5" ]]; then
  echo "Downloading $URL"
  curl -fL --retry 5 --retry-delay 5 -C - -o "$PART" "$URL" || die "Download failed. Run the script again to resume."
fi
if [[ "$(md5_of "$PART")" != "$MD5" ]]; then
  rm -f "$PART"; die "Wrong checksum: the file was discarded. Check URL and MD5, then run again."
fi

mkdir -p "$DEST"
tar xzf "$PART" -C "$DEST" --strip-components=1
verify || die "Some proteomes do not match the manifest."
rm -f "$PART"
echo "Done: $(count) proteomes in $DEST"
