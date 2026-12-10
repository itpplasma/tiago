#!/bin/sh
# Provider stand-in for fast tests: answers every request with one G-EQDSK.
# Usage: geqdsk_stub_provider.sh GEQDSK REQUEST OUTPUT
# With TIAGO_STUB_LOG set, each solve appends "start", waits 0.3 s and appends
# "end" there, so that overlapping solves show up in the log. With
# TIAGO_STUB_REQUIRE set, a solve in a point directory p<j> fails unless its
# request contains that text.
set -eu
if [ -n "${TIAGO_STUB_LOG:-}" ]; then
    echo start >> "$TIAGO_STUB_LOG"
    sleep 0.3
    echo end >> "$TIAGO_STUB_LOG"
fi
case "$3" in
    */p[0-9]*/equilibrium.geqdsk)
        if [ -n "${TIAGO_STUB_REQUIRE:-}" ] && ! grep -q "$TIAGO_STUB_REQUIRE" "$2"; then
            printf 'converged 0\n' > "$3.status"
            exit 0
        fi ;;
esac
cp "$1" "$3"
printf 'converged 1\n' > "$3.status"
