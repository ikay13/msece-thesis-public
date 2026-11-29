#!/usr/bin/env bash
# Rebuild the input folders of the native 3840x2160 runs of 2026-11-23, so that run_thesis.sh and the wrappers
# run_batches_1123.sh, run_verify_1123.sh and run_verify2_1123.sh see the same clips in the same order.
#
# Usage: make_batches_1123.sh <run root> [batch table]
#   <run root>/inputs/4k_testing/ must already hold the 41 recordings (data/field-4k-2026-10/videos.sha256) as
#   regular files: Savant's media-file source and run_thesis.sh skip symbolic links.
#   The batch table defaults to batches_1123.tsv next to this script.
#
# Steps, all inside <run root>/inputs:
#   1. check every recording in 4k_testing/: regular file, size, sha256 (CHECK_SHA256=0 skips the sha256);
#      the folder must hold no other regular file;
#   2. set every recording's mtime to the recorded value (touch -m -d @<mtime>): Savant's media-file source
#      (SORT_BY_TIME=True) and run_thesis.sh process the clips of a folder in mtime order;
#   3. create the folders 4k_testing_<batch> and hard-link the recordings into them (same inode, same mtime);
#   4. check that every folder holds exactly its clips and that their mtime order is the recorded order.
# 4k_testing_v3 and 4k_testing_v4 are not made here: run_verify2_1123.sh makes them itself and skips a batch whose
# folder exists.
# The script never deletes, moves or overwrites a file. A link target that exists must already be a hard link of
# the same recording; anything else stops the script. A hard link shares its inode, so step 2 also sets the mtime
# of every other link to the same recording.
set -euo pipefail
die() { echo "make_batches_1123.sh: $*" >&2; exit 2; }

ROOT=${1:?usage: make_batches_1123.sh <run root> [batch table]}
TSV=${2:-$(dirname -- "$0")/batches_1123.tsv}
IN=$ROOT/inputs
MAIN=4k_testing
SKIP=" 4k_testing_v3 4k_testing_v4 "
HEADER=$'batch\trun\torder\tclip\tbytes\tmtime\tsha256'
[ -f "$TSV" ] || die "no batch table: $TSV"
[ "$(head -n 1 -- "$TSV" | tr -d '\r')" = "$HEADER" ] || die "unexpected header in $TSV"
[ -d "$IN/$MAIN" ] || die "missing $IN/$MAIN: put the 41 recordings there first"
rows() { tail -n +2 -- "$TSV" | tr -d '\r'; }

# 1 + 2: the recordings in 4k_testing/
n=0
while IFS=$'\t' read -r batch run order clip bytes mtime sha; do
  [ "$batch" = "$MAIN" ] || continue
  f=$IN/$MAIN/$clip
  [ -f "$f" ] && [ ! -L "$f" ] || die "not a regular file: $f"
  [ "$(stat -c %s -- "$f")" = "$bytes" ] || die "size of $f is not $bytes"
  if [ "${CHECK_SHA256:-1}" != 0 ]; then
    [ "$(sha256sum -- "$f" | cut -d' ' -f1)" = "$sha" ] || die "sha256 of $f is not $sha"
  fi
  touch -m -d "@$mtime" -- "$f"
  n=$((n + 1))
done < <(rows)
m=$(find "$IN/$MAIN" -mindepth 1 -maxdepth 1 -type f | wc -l)
[ "$m" -eq "$n" ] || die "$IN/$MAIN holds $m regular files; the table lists $n"
echo "$MAIN: $n recordings checked (sha256: $([ "${CHECK_SHA256:-1}" != 0 ] && echo yes || echo skipped)), mtimes set"

# 3: the batch folders (hard links)
while IFS=$'\t' read -r batch run order clip bytes mtime sha; do
  [ "$batch" = "$MAIN" ] && continue
  [[ $SKIP == *" $batch "* ]] && continue
  src=$IN/$MAIN/$clip
  dst=$IN/$batch/$clip
  mkdir -p -- "$IN/$batch"
  if [ -e "$dst" ] || [ -L "$dst" ]; then
    [ ! -L "$dst" ] && [ "$(stat -c %i -- "$dst")" = "$(stat -c %i -- "$src")" ] \
      || die "$dst exists and is not a hard link of $src"
  else
    ln -- "$src" "$dst"
  fi
done < <(rows)

# 4: content and order of every folder, as run_thesis.sh lists it (regular files, top level, by mtime)
for batch in $(rows | cut -f1 | awk '!seen[$0]++'); do
  if [[ $SKIP == *" $batch "* ]]; then
    [ -e "$IN/$batch" ] && echo "note: $IN/$batch exists, so run_verify2_1123.sh will not run that batch"
    continue
  fi
  got=$(find "$IN/$batch" -mindepth 1 -maxdepth 1 -type f -printf '%T@\t%f\n' | sort -n | cut -f2-)
  want=$(rows | awk -F'\t' -v b="$batch" '$1 == b {print $3 "\t" $4}' | sort -n | cut -f2-)
  [ "$got" = "$want" ] || die "content or mtime order of $IN/$batch differs from $TSV"
  echo "$batch: $(printf '%s\n' "$want" | wc -l) clips, recorded order"
done
