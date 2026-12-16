#!/bin/bash
# Fetches every input. About 2.2 GB and 15-20 minutes on a good connection.
# Run from a login node: compute nodes on many clusters have no outbound network.
#
# Three sources:
#   1. the authors' sgRNA read counts    Mendeley doi:10.17632/k6wm46g4tw.1
#   2. the paper's supplementary tables  bioRxiv
#   3. DepMap 24Q2                       figshare
#
# Note on Mendeley: the per-file download URLs recorded in
# manifests/deposit_sha256.csv are served behind Cloudflare and refuse automated
# requests. The whole-archive endpoint used below works and redirects to a signed
# S3 link. That link is GET-only, so a HEAD request against it returns 403 and
# means nothing.
set -u
source "$(dirname "$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)")/settings.sh" || { echo "FATAL: settings.sh failed" >&2; exit 1; }
cd "$DATA" || exit 1

echo "### 1/3  authors' read counts (Mendeley)"
mkdir -p authors_sgrna_counts
if [ ! -s authors_sgrna_counts/k6wm46g4tw-1.zip ]; then
  wget --content-disposition --timeout=600 \
    -O authors_sgrna_counts/k6wm46g4tw-1.zip.part \
    'https://data.mendeley.com/public-api/zip/k6wm46g4tw/download/1' || exit 1
  mv authors_sgrna_counts/k6wm46g4tw-1.zip.part authors_sgrna_counts/k6wm46g4tw-1.zip
fi
( cd authors_sgrna_counts && unzip -qo k6wm46g4tw-1.zip )
# The archive nests the three screen folders under one long directory whose name is
# the paper's title, truncated. Flatten it, so every step can address the screen
# folders directly. Found by the replicate run on 14 Dec 2026: without this, step 01
# cannot find a single count file.
nest=$(find authors_sgrna_counts -mindepth 1 -maxdepth 1 -type d -name 'Data set*' | head -1)
if [ -n "$nest" ]; then
  # Merge rather than move: on a re-run the screen folders already exist, and mv cannot
  # replace a folder that is not empty. The nest is extracted afresh from the zip on every
  # run, so removing it afterwards loses nothing.
  for d in "$nest"/*/; do
    t="authors_sgrna_counts/$(basename "$d")"
    mkdir -p "$t" && cp -a "$d." "$t/" || exit 1
  done
  rm -rf "$nest"
fi
find authors_sgrna_counts -mindepth 1 -maxdepth 1 -type d -printf '   %P/\n'

echo "### 2/3  supplementary tables (bioRxiv)"
mkdir -p supplements && cd supplements
BASE="https://www.biorxiv.org/content/biorxiv/early/2026/01/25/2026.01.25.701589"
for i in $(seq 1 9); do
  [ -s "media-${i}.xlsx" ] || \
    { wget -q --timeout=120 -O "media-${i}.xlsx.part" "${BASE}/DC${i}/embed/media-${i}.xlsx?download=true" \
      && mv "media-${i}.xlsx.part" "media-${i}.xlsx"; }
  printf "   %-16s %10s\n" "media-${i}.xlsx" "$(stat -c%s "media-${i}.xlsx" 2>/dev/null)"
done
cd "$DATA"

echo "### 3/3  DepMap 24Q2 (figshare, ~1.5 GB)"
mkdir -p depmap_24Q2 && cd depmap_24Q2
while read -r name id; do
  case "$name" in \#*|"") continue;; esac
  # Download to .part and rename only on success: an interrupted download must never be
  # taken for a finished file by the [ -s ] test of the next run.
  [ -s "$name" ] || { wget -q --timeout=900 -O "$name.part" "https://ndownloader.figshare.com/files/${id}" \
                      && mv "$name.part" "$name"; }
  printf "   %-28s %s\n" "$name" "$(du -h "$name" | cut -f1)"
done < "$DATA/manifests/depmap_24Q2_figshare_ids.txt"

echo "### done - now run input/verify_inputs.sh"
