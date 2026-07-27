#!/usr/bin/env bash
set -euo pipefail

if [[ $# -ne 5 ]]; then
  echo "usage: $0 CT HEART_SEG SINUS_SEG CANDIDATE METADATA_JSON" >&2
  exit 2
fi

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
SLICER="${SLICER:-/Applications/Slicer.app/Contents/MacOS/Slicer}"

if [[ ! -x "$SLICER" ]]; then
  echo "Slicer not found: $SLICER" >&2
  exit 1
fi

MS_CT="$1" \
MS_HEART_SEG="$2" \
MS_SINUS_SEG="$3" \
MS_CANDIDATE="$4" \
MS_METADATA="$5" \
  "$SLICER" --no-splash --python-script "$SCRIPT_DIR/load_candidate.py"
