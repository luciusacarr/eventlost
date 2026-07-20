#!/bin/bash
# End-to-end parity gate: run the full pipeline on the real track_60_30 recording and check the
# headline numbers against the recorded baseline from the original tracker:
#   assoc 48.331479%, refresh 1, reacq 0, intervals 59, median 40.450190760 arcsec.
# Skips (successfully) when EVENTLOST_DATA_DIR is unset — the recording is too big for the repo.
set -e

if [ -z "$EVENTLOST_DATA_DIR" ]; then
    echo "track-parity: EVENTLOST_DATA_DIR not set, skipping"
    exit 0
fi

EVENTS="$EVENTLOST_DATA_DIR/track_60_30.ebin"
CATALOG="${EVENTLOST_CATALOG:-$EVENTLOST_DATA_DIR/../tycho2-color-catalog.tsv}"
if [ ! -f "$EVENTS" ] || [ ! -f "$CATALOG" ]; then
    echo "track-parity: $EVENTS or $CATALOG missing, skipping"
    exit 0
fi

OUT=$(./eventlost track --events "$EVENTS" --catalog "$CATALOG" 2>/dev/null)

check() {  # key, expected, tolerance
    value=$(echo "$OUT" | awk -v k="$1" '$1 == k { print $2 }')
    python3 -c "import sys; v=float('$value'); e=float('$2'); t=float('$3'); sys.exit(0 if abs(v-e)<=t else 1)" \
        || { echo "track-parity FAIL: $1 = $value, expected $2 +/- $3"; exit 1; }
    echo "track-parity ok: $1 = $value"
}

check num_events_processed   721687        0
check association_rate       0.48331479    0.0005
check num_candidate_refreshes 1            0
check num_reacquisitions     0             0
check tracker_num_intervals  59            0
check tracker_arcsec_median  40.450190760  0.01
check smoother_num_windows   594           0
check smoother_arcsec_median 27.783424500  0.02
echo "track-parity PASS"
