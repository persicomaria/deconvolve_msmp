#!/usr/bin/env bash
# Build the proteome archive to deposit on Zenodo or Figshare.
#
# Usage: bash Scripts/2_GetTheProteomes/package_proteomes.sh <folder_with_fasta> [out_dir]
#
# Expects one file per organism, named output.<id>.fasta (as written by
# getProteomeFromNCBI.pl or collect_proteomes.py), for every id listed in Data/proteome_ids.tsv.
# Writes: msmp_proteomes_v1.tar.gz, its .md5, and proteome_manifest.tsv
set -euo pipefail

[[ $# -ge 1 ]] || { echo "Usage: $0 <folder_with_fasta> [out_dir]" >&2; exit 1; }
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)"
IDS="${IDS:-$ROOT/Data/proteome_ids.tsv}"
SRC="$(cd "$1" && pwd)"
OUT="${2:-.}"; mkdir -p "$OUT"; OUT="$(cd "$OUT" && pwd)"
NAME=msmp_proteomes_v1

[[ -f "$IDS" ]] || { echo "ERROR: $IDS not found" >&2; exit 1; }
WORK="$(mktemp -d)"; trap 'rm -rf "$WORK"' EXIT
mkdir -p "$WORK/$NAME/fasta"
MAN="$WORK/$NAME/proteome_manifest.tsv"
printf 'id\ttaxon\tfile\tn_proteins\tmd5\trelease\n' > "$MAN"

bad=0
while IFS=$'\t' read -r id taxon; do
  f="$SRC/output.$id.fasta"
  if [[ ! -s "$f" ]]; then echo "MISSING or empty: output.$id.fasta ($taxon)" >&2; bad=$((bad+1)); continue; fi
  n="$(grep -c '^>' "$f" || true)"
  if [[ "$n" -eq 0 ]]; then echo "NOT FASTA: output.$id.fasta ($taxon)" >&2; bad=$((bad+1)); continue; fi
  if [[ "$n" -gt 8000 ]]; then echo "CHECK: $id ($taxon) has $n proteins, probably several genomes" >&2; fi
  cp "$f" "$WORK/$NAME/fasta/"
  rel="$(awk -F'\t' -v i="$id" '$1 == i {print $2}' "$SRC/release.tsv" 2>/dev/null || true)"
  printf '%s\t%s\t%s\t%s\t%s\t%s\n' "$id" "$taxon" "fasta/output.$id.fasta" "$n" "$(md5sum < "$f" | cut -d' ' -f1)" "${rel:-NA}" >> "$MAN"
done < <(tail -n +2 "$IDS" | tr -d '\r')
[[ "$bad" -eq 0 ]] || { echo "ERROR: $bad proteome(s) missing or invalid; no archive written." >&2; exit 1; }

# Fixed order, dates and owner: the same input always gives the same checksum
tar --sort=name --mtime='2026-01-01 00:00Z' --owner=0 --group=0 --numeric-owner \
    -C "$WORK" -cf - "$NAME" | gzip -n -9 > "$OUT/$NAME.tar.gz"
( cd "$OUT" && md5sum "$NAME.tar.gz" > "$NAME.tar.gz.md5" )
cp "$MAN" "$OUT/proteome_manifest.tsv"
echo "Done: $OUT/$NAME.tar.gz ($(($(wc -l < "$MAN") - 1)) proteomes)"
cat "$OUT/$NAME.tar.gz.md5"
