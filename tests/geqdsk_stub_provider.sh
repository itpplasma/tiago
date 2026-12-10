#!/bin/sh
# Provider stand-in for fast tests: answers every request with one G-EQDSK.
# Usage: geqdsk_stub_provider.sh GEQDSK REQUEST OUTPUT
# With TIAGO_STUB_LOG set, each solve appends "start", waits 0.3 s and appends
# "end" there, so that overlapping solves show up in the log.
set -eu
if [ -n "${TIAGO_STUB_LOG:-}" ]; then
    echo start >> "$TIAGO_STUB_LOG"
    sleep 0.3
    echo end >> "$TIAGO_STUB_LOG"
fi
cp "$1" "$3"
printf 'converged 1\n' > "$3.status"
