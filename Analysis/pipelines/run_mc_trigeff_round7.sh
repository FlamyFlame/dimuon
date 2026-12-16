#!/usr/bin/env bash
# =============================================================================
# Round-7 MC trigger-efficiency regeneration driver
# (docs/tracking/mc_trigger_efficiency.md, round-7 Autonomy Contract item 1).
#
# Regenerates the COMPLETE MC trig-eff product set on top of the two round-7 code changes:
#   (a) the TRUTH FIDUCIAL (truth pT > 4.5, |truth eta| < 2.4) is now part of the sample
#       selection for every sample and every step (FillMCTrigEffHists.cxx);
#   (b) the Step-3/Step-4 ratio ERROR BARS use the conditional (binomial-correct) form
#       instead of TH1::Divide's independent propagation (errA/errB/covP/covQ histograms
#       + SetConditionalRatioErrors in plot_mc_trig_eff.cxx). Central values unchanged.
#
# Matrix: {pp_full, overlay, noovl} x {Tight, Medium} x {step1/2, fit, step3, step4} -> plots.
#
# CONCURRENCY: the three ACLiC macros are pre-compiled ONCE (a race on the shared _cxx.so is
# the one real hazard), after which the per-sample fill/fit chains are independent -- they
# read different input files and write different output files -- so they run in parallel.
# The PLOTTING is serialized at the end because "noovl" makes a three-way comparison and
# needs the pp_full and overlay fits to exist.
#
# Usage:  ./run_mc_trigeff_round7.sh            (everything)
#         SAMPLES="overlay noovl" ./run_mc_trigeff_round7.sh
#         WPS="tight" ./run_mc_trigeff_round7.sh
#         SAMPLES=overlay WPS=tight OVERLAY_YEAR=24 CTR_BIN=1 ./run_mc_trigeff_round7.sh
#
# CTR_BIN (default 0 = 0-5 %, the nominal): HIJING-overlay centrality bin, an index into the
# "default" Pb+Pb binning of PbPbBaseClass.h (edges + "_ctr<lo>_<hi>" tag resolved by
# GetDrCorrCtrBin in dr_correction_sample_cfg.h -- NOT retyped here). Passed as the LAST argument
# to FillMCTrigEffHists / FitMCSinglesEffcy / plot_mc_trig_eff. CTR_BIN=0 keeps every product
# name, plot directory and log name unchanged; a non-zero bin suffixes them with _ctr<lo>_<hi>.
# Only valid with SAMPLES=overlay (the pp-collision samples have no centrality). The 2D-singles
# and statistics-table macros are not centrality-aware, so they are SKIPPED for CTR_BIN != 0.
#
# OVERLAY SAMPLES (D39, 2026-11-11): "overlay" = the HIJING-overlay FULL production (config set
# b0to12p, Pb+Pb 2024; OVERLAY_YEAR must be 24; Step 1 from 4 GeV, D37); "overlay_test" = the
# LEGACY test samples (OVERLAY_YEAR 24 or 23). Inputs: hadded NTP outputs
# (NTupleProcessingCode/hadd_pythia_fullsim_overlay_full_sample.sh, modes mc_trig_pair +
# mc_trig_single_muon_mupt4).
# TODO (D39a, future agent): ALL Pb+Pb efficiencies incl. this MC trig eff must be binned in
# centrality over 0-80 % (50-80 % may be skipped until the "12+ fm" slices are regenerated):
# loop CTR_BIN over the PbPbBaseClass "default" bins HERE (one chain per bin; products are
# already distinct per bin via _ctr<lo>_<hi>), and make the 2D-singles / statistics-table macros
# centrality-aware. Today one CTR_BIN per invocation.
# =============================================================================
set -Euo pipefail

SAMPLES="${SAMPLES:-pp_full overlay noovl}"
WPS="${WPS:-tight medium}"
CTR_BIN="${CTR_BIN:-0}"

ANALYSIS_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
RDF_DIR="${ANALYSIS_DIR}/RDFBasedHistFilling"
PLOT_DIR="${ANALYSIS_DIR}/plotting_codes/trig_effcy/mc_based"
LOG_DIR="${ANALYSIS_DIR}/pipelines/logs_round7"
mkdir -p "$LOG_DIR"

ts(){ date "+%Y-%m-%d %H:%M:%S"; }
log(){ echo "[$(ts)] $*"; }
fail(){ echo "[$(ts)] FATAL: $*" >&2; exit 1; }

export ATLAS_LOCAL_ROOT_BASE=/cvmfs/atlas.cern.ch/repo/ATLASLocalRootBase
set +eu
source "$ATLAS_LOCAL_ROOT_BASE/user/atlasLocalSetup.sh" --quiet
lsetup "views LCG_107a_ATLAS_2 x86_64-el9-gcc13-opt"
set -eu

# sample -> sample directory + hist-file label + product layout: fullsim_sample_layout.sh, the
# shell twin of FullSimSampleType.h / dr_correction_sample_cfg.h (what the macros read).
# OVERLAY_YEAR (default 24; 23 = the _pbpb23 overlay) is honoured here and passed to every macro.
source "$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)/fullsim_sample_layout.sh"
outdir_of(){ fullsim_sample_dir "$1" || fail "unknown sample $1"; }

# Centrality-bin product token: "" for the nominal bin 0; otherwise resolved by the C++ table
# (GetDrCorrCtrBin) so the shell never re-derives the bin edges.
[[ "$CTR_BIN" =~ ^[0-9]+$ ]] || fail "CTR_BIN must be a non-negative integer, got '$CTR_BIN'"
CTR_SUF=""
if [[ "$CTR_BIN" != 0 ]]; then
    for s in $SAMPLES; do
        [[ $s == overlay || $s == overlay_test ]] || fail "CTR_BIN=$CTR_BIN is valid for SAMPLES=overlay|overlay_test only (got '$s')"
    done
    CTR_SUF="$(cd "$PLOT_DIR" && root -l -b -q -e '#include "dr_correction_sample_cfg.h"' \
                 -e "std::cout << \"CTRTAG=\" << GetDrCorrCtrBin(${CTR_BIN}, ${OVERLAY_YEAR}).tag << std::endl;" \
                 2>&1 | sed -n 's/^CTRTAG=//p' || true)"
    # (`root -e '<expression>'` exits 255 even on success; under set -e + pipefail that killed the
    #  driver silently. The regex check below is the real guard.)
    [[ "$CTR_SUF" =~ ^_ctr[0-9]+_[0-9]+$ ]] \
        || fail "could not resolve CTR_BIN=$CTR_BIN to a _ctr<lo>_<hi> tag (got '$CTR_SUF')"
    log "CTR_BIN=$CTR_BIN -> centrality token $CTR_SUF"
fi
# The FULL overlay ("overlay") tags EVERY bin, 0-5 % included (DrCorrSample::ctr_file_suffix since 2026-11-12,
# pbpb_overlay_full_efficiencies.md); the legacy overlay_test keeps "" for bin 0. Resolved by the C++ table.
OVL_CTR_TAG="$(cd "$PLOT_DIR" && root -l -b -q -e '#include "dr_correction_sample_cfg.h"' \
                 -e "std::cout << \"CTRTAG=\" << GetDrCorrCtrBin(${CTR_BIN}, 24).tag << std::endl;" \
                 2>&1 | sed -n 's/^CTRTAG=//p' || true)"
[[ "$OVL_CTR_TAG" =~ ^_ctr[0-9]+_[0-9]+$ ]] || fail "could not resolve CTR_BIN=$CTR_BIN to the FULL-overlay tag (got '$OVL_CTR_TAG')"
# Product label = sample label + centrality token (DrCorrHistFile / DrCorrSinglesFitFile order).
label_of(){ local l; l="$(fullsim_sample_label "$1")" || fail "unknown sample $1"
            if [[ "$1" == overlay ]]; then echo "${l}${OVL_CTR_TAG}"; else echo "${l}${CTR_SUF}"; fi; }

# A ROOT macro that throws still exits 0 -- never trust the exit code, check the artefact.
# But "the artefact exists and is non-empty" is satisfied by EVERY stale file from the previous
# production, so on its own it proves nothing: a step-1 fill that throws on the migrated
# q*eta / pair-eta edges would leave last round's file in place and this chain would report
# CHAIN OK, with the fit, step-3, step-4 and the plots all built on the OLD histograms. The
# artefact must additionally be NEWER than the marker taken when this chain started. Same
# primitive as run_data_trigeff_medium_wp.sh's `val_new` and run_mc_trigeff_closure.sh's
# `val_fresh`; this driver was the one that never got it.
val_file(){
  [[ -s "$1" ]] || fail "missing/empty artefact: $1"
  [[ -n "${CHAIN_MARKER:-}" && "$1" -nt "$CHAIN_MARKER" ]] || fail "STALE artefact (not rewritten by this run): $1
      It predates this chain, so it is the PREVIOUS production's file -- the stage threw and ROOT
      exited 0 anyway. Do NOT let the chain continue on it."
}

# `run_root` exists because this script deliberately runs WITHOUT `set -e` (the chains run in
# parallel), so a bare `root ...` line ignores its exit status entirely. Every ROOT invocation in
# a chain goes through this so a hard failure is reported as one, in addition to the artefact
# check that catches the soft (exit-0) failures.
run_root(){  # $1 = human label, rest = command
  local what="$1"; shift
  "$@" || fail "$what exited non-zero"
}

# ---- 0. pre-compile the three macros ONCE (serial: shared _cxx.so) ----------------------
log "════ pre-compiling ACLiC macros ════"
# NB: `root -q 'X.cxx+'` compiles AND RUNS X() with default arguments -- use `.L X.cxx+`
# so this stage only builds the shared library.
( cd "$RDF_DIR"  && root -l -b -q -e '.L FillMCTrigEffHists.cxx+' ) >"$LOG_DIR/compile_fill.log" 2>&1 \
    || fail "FillMCTrigEffHists compile failed (see $LOG_DIR/compile_fill.log)"
( cd "$RDF_DIR"  && root -l -b -q -e '.L FitMCSinglesEffcy.cxx+'  ) >"$LOG_DIR/compile_fit.log"  2>&1 \
    || fail "FitMCSinglesEffcy compile failed"
( cd "$PLOT_DIR" && root -l -b -q -e '.L plot_mc_trig_eff.cxx+'   ) >"$LOG_DIR/compile_plot.log" 2>&1 \
    || fail "plot_mc_trig_eff compile failed"
( cd "$PLOT_DIR" && root -l -b -q -e '.L plot_mc_singles_2d_effcy.cxx+' ) \
    >"$LOG_DIR/compile_singles2d.log" 2>&1 || fail "plot_mc_singles_2d_effcy compile failed"
( cd "$PLOT_DIR" && root -l -b -q -e '.L write_mc_pair_statistics_tables.cxx+' ) \
    >"$LOG_DIR/compile_stats.log" 2>&1 || fail "write_mc_pair_statistics_tables compile failed"
log "  compiled OK"

# ---- 1. fill / fit chain, one background job per (sample, WP) ---------------------------
chain(){   # $1=sample $2=wp
    local s="$1" wp="$2" cpp suf out lbl lg
    cpp=$([[ $wp == tight ]] && echo true || echo false)
    suf=$([[ $wp == tight ]] && echo ""   || echo "_medium_wp")
    out="$(outdir_of "$s")"; lbl="$(label_of "$s")"
    lg="$LOG_DIR/${s}${CTR_SUF}_${wp}.log"
    # Per-chain marker: every artefact this chain validates must be newer than it.
    CHAIN_MARKER="$(mktemp)"
    trap 'rm -f "${CHAIN_MARKER:-}"' RETURN
    {
        echo "=== $s / $wp : step1+2 ==="
        # FillMCTrigEffHists(sample, do_step3, tight, do_step4, do_sanity, corrected, sf_closure, kn_stats, overlay_year, ctr_bin)
        run_root "step1+2 ($s/$wp)" bash -c 'cd "$1" && root -l -b -q "FillMCTrigEffHists.cxx+(\"$2\", false, $3, false, false, false, false, false, $4, $5)"' _ "$RDF_DIR" "$s" "$cpp" "$OVERLAY_YEAR" "$CTR_BIN"
        val_file "$(fullsim_hists_file "$out" "$lbl" "$suf")"
        echo "=== $s / $wp : fit ==="
        run_root "fit ($s/$wp)" bash -c 'cd "$1" && root -l -b -q "FitMCSinglesEffcy.cxx+(\"$2\", $3, false, false, $4, $5)"' _ "$RDF_DIR" "$s" "$cpp" "$OVERLAY_YEAR" "$CTR_BIN"
        val_file "$(fullsim_singles_fit_file "$out" "$lbl" "" "$suf")"
        echo "=== $s / $wp : step3 ==="
        run_root "step3 ($s/$wp)" bash -c 'cd "$1" && root -l -b -q "FillMCTrigEffHists.cxx+(\"$2\", true, $3, false, false, false, false, false, $4, $5)"' _ "$RDF_DIR" "$s" "$cpp" "$OVERLAY_YEAR" "$CTR_BIN"
        val_file "$(fullsim_hists_file "$out" "$lbl" "$suf" "_step3")"
        if [[ "$s" != pp && "$s" != pp_full ]]; then   # Step 4 = Pb+Pb-conditions samples only (D48, 2026-11-15)
        echo "=== $s / $wp : step4 ==="
        run_root "step4 ($s/$wp)" bash -c 'cd "$1" && root -l -b -q "FillMCTrigEffHists.cxx+(\"$2\", false, $3, true, false, false, false, false, $4, $5)"' _ "$RDF_DIR" "$s" "$cpp" "$OVERLAY_YEAR" "$CTR_BIN"
        val_file "$(fullsim_hists_file "$out" "$lbl" "$suf" "_step4")"
        fi
        # Step-1 SANITY CHECK (Physics Procedure 3.5). Without this stage a clean regeneration
        # would silently produce no sanity plots at all: the plot macro skips the block with a
        # note when the _sanity.root is absent, so its absence is NOT an error anywhere else.
        echo "=== $s / $wp : sanity ==="
        run_root "sanity ($s/$wp)" bash -c 'cd "$1" && root -l -b -q "FillMCTrigEffHists.cxx+(\"$2\", false, $3, false, true, false, false, false, $4, $5)"' _ "$RDF_DIR" "$s" "$cpp" "$OVERLAY_YEAR" "$CTR_BIN"
        val_file "$(fullsim_hists_file "$out" "$lbl" "$suf" "_sanity")"
        echo "=== $s / $wp : CHAIN OK ==="
    } >"$lg" 2>&1
}

pids=(); names=()
for s in $SAMPLES; do for wp in $WPS; do
    log "launching chain: $s / $wp  -> $LOG_DIR/${s}${CTR_SUF}_${wp}.log"
    chain "$s" "$wp" & pids+=($!); names+=("$s/$wp")
done; done

rc=0
for i in "${!pids[@]}"; do
    if wait "${pids[$i]}"; then log "  chain OK : ${names[$i]}"
    else log "  chain FAILED : ${names[$i]}"; rc=1; fi
done
[[ $rc -eq 0 ]] || fail "at least one fill/fit chain failed -- see $LOG_DIR/*.log"

# ---- 2. plots (serial; noovl is a three-way comparison and needs the other two fits) ----
# The fill/fit chains ran in background SUBSHELLS, so their CHAIN_MARKER never reaches this shell:
# val_file below would see an empty marker and call every fresh PNG STALE. Take a marker for this stage.
CHAIN_MARKER="$(mktemp)"
trap 'rm -f "${CHAIN_MARKER:-}"' EXIT
for wp in $WPS; do
    cpp=$([[ $wp == tight ]] && echo true || echo false)
    for s in $SAMPLES; do
        log "plotting $s / $wp"
        plog="$LOG_DIR/plot_${s}${CTR_SUF}_${wp}.log"
        ( cd "$PLOT_DIR" && root -l -b -q "plot_mc_trig_eff.cxx+(\"$s\", $cpp, $OVERLAY_YEAR, $CTR_BIN)" ) \
            >"$plog" 2>&1 || fail "plot $s/$wp failed"
        grep -q "done\." "$plog" || fail "plot $s/$wp did not reach the end"
        grep -q "SANITY CHECK" "$plog" \
            || fail "plot $s/$wp produced no Step-1 sanity block (missing _sanity.root?)"

        # The 2D-singles and statistics-table macros below take no centrality bin: for
        # CTR_BIN != 0 they would silently redo the 0-5 % products, so they are skipped.
        if [[ "$CTR_BIN" != 0 ]]; then
            log "  note: CTR_BIN=$CTR_BIN -- 2D singles maps + statistics tables skipped (not centrality-aware)"
            continue
        fi

        # Step-1 2D efficiency maps (round 9). r17663 is a one-time Step-1 cross-check and
        # deliberately gets no analysis-level plot set, so it is skipped here.
        #
        # The exit code proves nothing (see the val_file comment above): a throwing macro still
        # exits 0. The ARTEFACT is the pair of PNGs, and their directory is built in C++ from
        # DrCorrSampleCfg::out_base, which this shell must NOT re-derive (the dr-correction driver
        # records what happens when the two constructions drift). So take the paths from the
        # macro's own two "wrote" lines and check the files they name.
        if [[ $s != noovl ]]; then
            s2d_log="$LOG_DIR/singles2d_${s}_${wp}.log"
            ( cd "$PLOT_DIR" && root -l -b -q "plot_mc_singles_2d_effcy.cxx+(\"$s\", $cpp, $OVERLAY_YEAR)" ) \
                >"$s2d_log" 2>&1 || fail "2D singles plot $s/$wp failed"
            mapfile -t s2d_png < <(sed -n 's/^ *wrote //p' "$s2d_log")
            [[ ${#s2d_png[@]} -eq 2 ]] \
                || fail "2D singles plot $s/$wp wrote ${#s2d_png[@]} PNG(s), expected 2 -- see $s2d_log"
            for f in "${s2d_png[@]}"; do val_file "$f"; done
            for want in step1_eff_2d_pt_vs_q_eta_charge_sepr.png \
                        step1_eff_2d_pt_vs_q_eta_charge_comb.png; do
                printf '%s\n' "${s2d_png[@]}" | grep -q "/step1_singles_data_mc/${want}\$" \
                    || fail "2D singles plot $s/$wp did not write $want -- see $s2d_log"
            done
        fi

        # Muon-pair count / cross-section tables (round 9). ONE failure mode is benign and
        # expected during the transition: a sample filled BEFORE the round-9 STATISTICS
        # BOOKKEEPING block simply has no statistics histograms, and the macro says so with
        # "histogram '...' is MISSING from <file>". Every OTHER throw is a hard guard --
        # pair-pT bin count vs MCTrigEffPairPt::NBins(), axis-edge mismatch among the six TH2Ds,
        # an all-empty binned range -- i.e. a binning or provenance error, and downgrading those
        # to a log line is exactly how a wrong table gets published. So: note only the MISSING
        # case, fail on anything else.
        if [[ $s != noovl ]]; then
            st_log="$LOG_DIR/stats_tables_${s}_${wp}.log"
            ( cd "$PLOT_DIR" && root -l -b -q "write_mc_pair_statistics_tables.cxx+(\"$s\", $cpp, $OVERLAY_YEAR)" ) \
                >"$st_log" 2>&1 || true
            if grep -q "CSVs written to" "$st_log"; then
                :
            elif grep -q "is MISSING from" "$st_log"; then
                log "  note: no statistics tables for $s/$wp (needs a post-round-9 Step-3 fill)"
            else
                fail "statistics tables $s/$wp failed for a reason other than a pre-round-9 fill -- see $st_log"
            fi
        fi
    done
done

log "════ round-7 regeneration DONE ════"
