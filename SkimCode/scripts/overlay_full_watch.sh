#!/usr/bin/env bash
# overlay_full_watch.sh — periodic refresh + lgd for the Pb+Pb-2024 HIJING-overlay FULL sample.
# Tracking doc: Analysis/docs/tracking/hijing_overlay_pbpb24_full_sample_skim.md (Runbook).
#
# Every POLL_MIN minutes: `overlay_full_bookkeeping.py refresh` then `lgd`. Exits (one line on
# stdout, for whoever waits on it) when
#   DONE    every skimmed row is available_ok and nothing is READY_unskimmed, or
#   ACTION  something needs a human/agent: a skim task failed/broken/exhausted, an entry MISMATCH,
#           an ORPHAN / CHANGED / NAME-MISMATCH / TAG-MISMATCH warning, more started-task EVNT
#           overlaps than the known baseline (16, doc R1), newly READY datasets to submit, or a
#           script error, or
#   TIMEOUT after MAX_ITER polls.
# Usage (from SkimCode/run_pythia_fullsim_HIJING_overlay, after lsetup panda rucio + ROOT setup):
#   bash ../scripts/overlay_full_watch.sh [POLL_MIN=30] [MAX_ITER=96]
POLL_MIN=${1:-30}
MAX_ITER=${2:-96}
OVERLAP_BASELINE=16
BK=pbpb24_full_sample
LOG=${BK}/watch.log

for ((i = 1; i <= MAX_ITER; i++)); do
	echo "=== $(date '+%F %T') iter $i" >> "$LOG"
	if ! timeout 3000 python3 ../scripts/overlay_full_bookkeeping.py refresh >> "$LOG" 2>&1; then
		echo "ACTION: refresh failed (see $LOG)"; exit 1
	fi
	if ! timeout 5000 python3 ../scripts/overlay_full_bookkeeping.py lgd >> "$LOG" 2>&1; then
		echo "ACTION: lgd failed (see $LOG)"; exit 1
	fi
	# lgd output problems of THIS iteration
	if sed -n "/=== .* iter $i\$/,\$p" "$LOG" | grep -q -E "RULE FAILED|PFN PROBLEM|MISMATCH|Traceback"; then
		echo "ACTION: lgd problem in iter $i (see $LOG)"; exit 1
	fi
	python3 ../scripts/overlay_full_bookkeeping.py refresh --no-rucio > /dev/null 2>&1   # pick up new farms
	ov=$(grep -oP 'duplicated events!\): \K[0-9]+' ${BK}/summary.txt)
	warn=$(grep -c -E "ORPHAN|CHANGED|NAME-MISMATCH|TAG-MISMATCH|ENTRY-MISMATCH|UNPARSED" ${BK}/summary.txt)
	bad=$(awk -F'\t' 'NR>2 && $19 ~ /^skim:(failed|broken|exhausted|aborted)/' ${BK}/bookkeeping.tsv | wc -l)
	ready=$(awk -F'\t' 'NR>2 && $19 == "READY_unskimmed"' ${BK}/bookkeeping.tsv | wc -l)
	pend=$(awk -F'\t' 'NR>2 && $19 ~ /^skim:/' ${BK}/bookkeeping.tsv | wc -l)
	ok=$(awk -F'\t' 'NR>2 && $19 ~ /^available_ok/' ${BK}/bookkeeping.tsv | wc -l)
	echo "iter $i: available_ok $ok, skim-in-flight $pend, READY_unskimmed $ready, skim-bad $bad, warnings $warn, overlaps $ov" >> "$LOG"
	if [[ "${ov:-0}" -gt $OVERLAP_BASELINE || "$warn" -gt 0 || "$bad" -gt 0 ]]; then
		echo "ACTION: ok=$ok inflight=$pend ready=$ready skim-bad=$bad warnings=$warn overlaps=$ov"; exit 1
	fi
	if [[ "$ready" -gt 0 ]]; then
		echo "ACTION: $ready newly READY datasets to submit (ok=$ok inflight=$pend)"; exit 0
	fi
	if [[ "$pend" -eq 0 ]]; then
		echo "DONE: all $ok skimmed datasets available_ok on LGD"; exit 0
	fi
	sleep $((POLL_MIN * 60))
done
echo "TIMEOUT after $MAX_ITER iterations (ok=$ok inflight=$pend)"
