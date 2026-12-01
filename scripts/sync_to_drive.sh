#!/usr/bin/env bash
# Mirror the code (not data) into Google Drive so Colab can install it without GitHub credentials.
# Usage: GEYNIUS_DRIVE="<path to My Drive>" scripts/sync_to_drive.sh
set -euo pipefail
: "${GEYNIUS_DRIVE:?set GEYNIUS_DRIVE to your Google Drive 'My Drive' folder}"
ROOT="$(cd "$(dirname "$0")/.." && pwd)"
DEST="$GEYNIUS_DRIVE/geynius-research/code"
mkdir -p "$DEST"
# Notebooks open in Colab must not be overwritten mid-run (Colab reloads the remote copy and loses
# in-tab edits such as PART). They are copied only when SYNC_NOTEBOOKS=1.
NB_EXCLUDE=(--exclude 'notebooks/colab/*.ipynb')
[ "${SYNC_NOTEBOOKS:-0}" = "1" ] && NB_EXCLUDE=()
rsync -a --delete ${NB_EXCLUDE[@]+"${NB_EXCLUDE[@]}"} --exclude '.venv' --exclude '.git' --exclude '/data/' --exclude '/results/' \
  --exclude '__pycache__' --exclude '*.egg-info' "$ROOT/" "$DEST/"
git -C "$ROOT" rev-parse --short HEAD > "$DEST/GIT_COMMIT"
echo "Synced $(cat "$DEST/GIT_COMMIT") to $DEST"
