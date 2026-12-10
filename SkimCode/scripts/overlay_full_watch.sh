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
#   AUTO_SUBMIT=1 (env): submit newly READY datasets inside the loop instead of exiting (needs
#   `source ../setup_25.sh; lsetup panda rucio` in the calling shell).
POLL_MIN=${1:-30}
MAX_ITER=${2:-96}
# EVNT overlaps: every OVERLAP warning must be listed VERBATIM in ${BK}/known_overlaps.txt (accepted R1 one-file pTH70_125 pattern,
# 16 on 2026-12-09 incl. the restarted ip12+ simul tasks); a count baseline hid a swap of one known for one new overlap (review 2026-12-09)
BK=pbpb24_full_sample
LOG=${BK}/watch.log

for ((i = 1; i <= MAX_ITER; i++)); do
	echo "=== $(date '+%F %T') iter $i" >> "$LOG"
	if ! timeout 3000 python3 ../scripts/overlay_full_bookkeeping.py refresh >> "$LOG" 2>&1; then
		echo "ACTION: refresh failed (see $LOG)"; exit 1
	fi
	# lgd output of THIS iteration only (the shared log spans earlier runs)
	ITER_OUT=$(mktemp "${BK}/.lgd_iter_XXXXXX")
	timeout 5000 python3 ../scripts/overlay_full_bookkeeping.py lgd > "$ITER_OUT" 2>&1
	rc=$?
	cat "$ITER_OUT" >> "$LOG"
	if [[ $rc -ne 0 ]] || grep -q -E "RULE FAILED|PFN PROBLEM|MISMATCH|Traceback" "$ITER_OUT"; then
		rm -f "$ITER_OUT"; echo "ACTION: lgd problem/failure in iter $i (rc=$rc, see $LOG)"; exit 1
	fi
	rm -f "$ITER_OUT"
	python3 ../scripts/overlay_full_bookkeeping.py refresh --no-rucio > /dev/null 2>&1   # pick up new farms
	# holds: merges waiting for their input to be replicated to BNL LGD -> stop when a rule is OK
	# (AUTO_SUBMIT=1: autofix re-skims held merges itself once their rule is OK -> no exit here)
	if [[ "${AUTO_SUBMIT:-0}" != 1 && -f ${BK}/holds.tsv ]]; then
		while IFS=$'\t' read -r hm hr _; do
			[[ -z "$hm" || "$hm" == \#* ]] && continue
			if rucio rule-info "$hr" 2>/dev/null | grep -qE '^ *State: *OK'; then
				echo "ACTION: input staged at BNL for held merge $hm (rule $hr OK) -> re-skim it"; exit 0
			fi
		done < ${BK}/holds.tsv
	fi
	ov=$(grep '^  OVERLAP' ${BK}/summary.txt | grep -c -v -x -F -f ${BK}/known_overlaps.txt)
	held=$(awk -F'\t' 'NR>2 && $19 ~ /^held:/' ${BK}/bookkeeping.tsv | wc -l)
	# CHANGED (production retried a merge we skimmed) is handled automatically: re-skim once READY again
	warn=$(grep -c -E "ORPHAN|NAME-MISMATCH|TAG-MISMATCH|ENTRY-MISMATCH|UNPARSED" ${BK}/summary.txt)
	changed=$(grep -c "^  CHANGED" ${BK}/summary.txt)
	bad=$(awk -F'\t' 'NR>2 && $19 ~ /^skim:(failed|broken|exhausted|aborted)/ && $19 !~ /CHANGED/' ${BK}/bookkeeping.tsv | wc -l)
	ready=$(awk -F'\t' 'NR>2 && ($19 == "READY_unskimmed" || ($19 ~ /\+CHANGED$/ && $12 ~ /^(done|finished)$/ && $21 !~ /^(|ready|pending|running|scouting)$/))' ${BK}/bookkeeping.tsv | wc -l)
	pend=$(awk -F'\t' 'NR>2 && $19 ~ /^skim:/' ${BK}/bookkeeping.tsv | wc -l)
	ok=$(awk -F'\t' 'NR>2 && $19 ~ /^available_ok/' ${BK}/bookkeeping.tsv | wc -l)
	echo "iter $i: available_ok $ok, skim-in-flight $pend, READY_unskimmed $ready, skim-bad $bad, warnings $warn, changed $changed, unknown-overlaps $ov, held-short $held" >> "$LOG"
	if [[ "${AUTO_SUBMIT:-0}" == 1 ]]; then
		# every pass: site-side failed skims -> resubmit; partial 'finished' skims -> retryTask; else stop
		fx=$(python3 ../scripts/overlay_full_bookkeeping.py autofix 2>&1); frc=$?; echo "$fx" >> "$LOG"
		if [[ $frc -ne 0 ]] || echo "$fx" | grep -q "SUBMIT FAILED"; then
			echo "ACTION: failed skim(s) need a human: $(echo "$fx" | grep -E 'NEEDS-HUMAN|SUBMIT FAILED' | head -3 | tr '\n' ' ')"; exit 1
		fi
		echo "iter $i: autofix resubmitted $(echo "$fx" | grep -c 'skim jediTaskID'), retried $(echo "$fx" | grep -c '^RETRY')" >> "$LOG"
		bad=0
	fi
	if [[ "${ov:-0}" -gt 0 || "$warn" -gt 0 || "$bad" -gt 0 ]]; then
		echo "ACTION: ok=$ok inflight=$pend ready=$ready skim-bad=$bad warnings=$warn unknown-overlaps=$ov held-short=$held"; exit 1
	fi
	if [[ "$ready" -gt 0 ]]; then
		if [[ "${AUTO_SUBMIT:-0}" == 1 ]]; then
			# needs pathena in the env (source ../setup_25.sh; lsetup panda) -- same step as Runbook 3
			sub=$(python3 ../scripts/overlay_full_bookkeeping.py submit 2>&1); echo "$sub" >> "$LOG"
			if echo "$sub" | grep -q "SUBMIT FAILED"; then echo "ACTION: auto-submit failed (see $LOG)"; exit 1; fi
			echo "iter $i: auto-submitted $(echo "$sub" | grep -c 'skim jediTaskID') datasets" >> "$LOG"
			pend=$((pend + ready))
		else
			echo "ACTION: $ready newly READY datasets to submit (ok=$ok inflight=$pend)"; exit 0
		fi
	fi
	if [[ "$pend" -eq 0 ]]; then
		echo "DONE: $ok skimmed datasets available_ok on LGD; $held HELD short skims (skim_short.tsv, not farmed)"; exit 0
	fi
	sleep $((POLL_MIN * 60))
done
echo "TIMEOUT after $MAX_ITER iterations (ok=$ok inflight=$pend)"
