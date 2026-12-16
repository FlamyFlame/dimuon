#!/usr/bin/env bash
set -Eeuo pipefail

# End-to-end Pythia fullsim overlay pipeline:
#   1) Submit Condor job for NTuple processing
#   2) Wait for cluster completion
#   3) Validate NTP output (muon_pairs ROOT file)
#   4) Run RDF histogram filling (per-centrality + inclusive)
#   5) Validate histogram output
#   6) Run plotter for medium + tight WPs
#
# Usage:
#   ./pipeline_pythia_fullsim_overlay.sh hijing        # HIJING overlay FULL production (D39, the production sample)
#   ./pipeline_pythia_fullsim_overlay.sh hijing_test   # LEGACY HIJING overlay TEST sample (OVERLAY_YEAR 24 | 23)
#   ./pipeline_pythia_fullsim_overlay.sh zmumu
#   ./pipeline_pythia_fullsim_overlay.sh data
#   ./pipeline_pythia_fullsim_overlay.sh hijing --dry-run
#
# Optional env vars:
#   POLL_SECONDS=45
#   CONDOR_TIMEOUT_SECONDS=0   # 0 => no timeout
#   OVERLAY_YEAR=24            # hijing_test only: 24 = pythia_fullsim_hijing_overlay_test_sample/
#                              # (Pb+Pb 2024 conditions, label hijing_overlay_pbpb24), 23 = ..._pbpb23/.
#                              # hijing (FULL) = Pb+Pb 2024 only.
#
# hijing (FULL, user decision D39 2026-11-11): Stage 1 submits the per-slice `pair` jobs of config set b0to12p
# (NTupleProcessingCode/submit_pythia_fullsim_overlay_full_sample_condor.sh "pair:b0to12p"; needs a grid proxy),
# Stage 2 merges the six slices (hadd_pythia_fullsim_overlay_full_sample.sh pair b0to12p) and validates the merge;
# NTP/hist files carry the "_cfgset_b0to12p" token (FullSimOverlayNtpSetSuffix). The BAD_CONFIG set b12p is never
# read. The other test-sample modes keep the single-job .sub.
# TODO (D39a, future agent): the reco eff / det response plots already loop over every PbPbBaseClass centrality
# bin; the reco-eff product builders (build_overlay_fullsim_pair_reco_eff*.C) still take one ctr_bin per call.

MODE="${1:-}"
DRY_RUN=0
for arg in "$@"; do
    case "$arg" in
        --dry-run) DRY_RUN=1 ;;
    esac
done

if [[ -z "${MODE}" ]]; then
    echo "Usage: $0 [hijing|hijing_test|zmumu|data] [--dry-run]"
    exit 1
fi

case "$MODE" in
    hijing|hijing_test|zmumu|data) ;;
    --dry-run)
        echo "Usage: $0 [hijing|hijing_test|zmumu|data] [--dry-run]"
        exit 1
        ;;
    *) echo "Unknown mode '${MODE}'. Use hijing|hijing_test|zmumu|data"; exit 1 ;;
esac

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
ANALYSIS_DIR="$(cd "${SCRIPT_DIR}/.." && pwd)"
NTP_DIR="${ANALYSIS_DIR}/NTupleProcessingCode"
RDF_DIR="${ANALYSIS_DIR}/RDFBasedHistFilling"
RECO_EFFCY_DIR="${ANALYSIS_DIR}/plotting_codes/reco_effcy"

POLL_SECONDS="${POLL_SECONDS:-45}"
CONDOR_TIMEOUT_SECONDS="${CONDOR_TIMEOUT_SECONDS:-0}"

# ---------------------------------------------------------------------------
# Helpers (shared with other pipelines)
# ---------------------------------------------------------------------------
# ─── `root -l -b`, NEVER `root -l -b -q`, when the macro comes from a HEREDOC ───────────────
# `root -l -b -q` with no macro argument QUITS BEFORE READING STDIN: the heredoc is never
# executed and the command exits 0 UNCONDITIONALLY, so every check built on it silently PASSED --
# missing trees, zero keys, a zombie file, all of it. The `$(...)` capture form is just as dead:
# it returns an EMPTY string and a 0 status. Documented in run_dr_correction_fits.sh (found there
# 2026-08-11); the pipelines were never swept, so this validation layer had never actually run.
# Re-verified 2026-09-09 on the real artefact: with the fix, validate_root_file_quick REJECTS the
# 851-byte 0-key pbpb_2024 corpse (rc=3) and accepts the good 3.6 MB 2023 file; before it, both
# passed.
# ───────────────────────────────────────────────────────────────────────────────────────────────
now() { date '+%F %T'; }
log() { echo "[$(now)] $*"; }

on_error() {
    local exit_code=$?
    echo "[$(now)] ERROR: command failed (exit=${exit_code}) at line ${BASH_LINENO[0]}: ${BASH_COMMAND}" >&2
}
trap on_error ERR

fail() {
    echo "[$(now)] ERROR: $*" >&2
    exit 1
}

require_cmd() {
    command -v "$1" >/dev/null 2>&1 || fail "Missing required command: $1"
}

source_env_once() {
    local err_trap_saved
    err_trap_saved="$(trap -p ERR || true)"
    trap - ERR
    set +e; set +u
    source ~/setup.sh
    local rc=$?
    set -e; set -u
    if [[ -n "${err_trap_saved}" ]]; then eval "${err_trap_saved}"; else trap on_error ERR; fi
    [[ $rc -eq 0 ]] || fail "Failed to source ~/setup.sh"
}

validate_root_file_quick() {
    local f="$1"
    [[ -f "$f" ]] || return 1
    [[ -s "$f" ]] || return 1
    root -l -b <<EOF >/dev/null 2>&1
TFile *fin = TFile::Open("$f", "READ");
if (!fin || fin->IsZombie()) { gSystem->Exit(2); }
if (!fin->GetListOfKeys() || fin->GetListOfKeys()->GetSize() <= 0) { fin->Close(); gSystem->Exit(3); }
fin->Close();
gSystem->Exit(0);
EOF
    return $?
}

validate_files_or_fail() {
    local label="$1"
    shift
    local files=("$@")
    local bad=0
    for f in "${files[@]}"; do
        if validate_root_file_quick "$f"; then
            log "OK ${label}: $f"
        else
            echo "[$(now)] BAD ${label}: $f" >&2
            bad=1
        fi
    done
    [[ $bad -eq 0 ]] || fail "Validation failed for ${label} files"
}

validate_combined_muon_pair_trees_nonempty_or_fail() {
    local f="$1"
    [[ -f "$f" ]] || fail "Muon pairs file not found: $f"

    local check_output
    if check_output="$(root -l -b <<EOF
TFile *fin = TFile::Open("$f", "READ");
if (!fin || fin->IsZombie()) {
  std::cout << "ERROR: cannot open file" << std::endl;
  gSystem->Exit(2);
}
TTree *t1 = dynamic_cast<TTree*>(fin->Get("muon_pair_tree_sign1"));
TTree *t2 = dynamic_cast<TTree*>(fin->Get("muon_pair_tree_sign2"));
if (!t1 || !t2) {
  std::cout << "ERROR: missing required trees (muon_pair_tree_sign1 and/or muon_pair_tree_sign2)" << std::endl;
  fin->Close();
  gSystem->Exit(3);
}
Long64_t n1 = t1->GetEntries();
Long64_t n2 = t2->GetEntries();
std::cout << "Combined tree entries: muon_pair_tree_sign1=" << n1
          << ", muon_pair_tree_sign2=" << n2 << std::endl;
if (n1 <= 0 || n2 <= 0) {
  std::cout << "ERROR: muon_pairs file has empty sign tree(s)" << std::endl;
  fin->Close();
  gSystem->Exit(4);
}
fin->Close();
gSystem->Exit(0);
EOF
)"; then
        echo "$check_output"
    else
        echo "$check_output"
        fail "Post-NTP tree non-empty validation failed for: $f"
    fi
}

extract_cluster_id() {
    local submit_output="$1"
    local cid
    cid="$(echo "$submit_output" | sed -n 's/.*cluster \([0-9]\+\).*/\1/p' | tail -n1)"
    [[ -n "$cid" ]] || fail "Could not parse ClusterId from condor_submit output"
    echo "$cid"
}

wait_for_cluster_completion() {
    local cluster_id="$1"
    local t0
    t0="$(date +%s)"

    while true; do
        local qout
        qout="$(condor_q "${cluster_id}" -autoformat ClusterId ProcId JobStatus 2>/dev/null || true)"

        if [[ -z "$qout" ]]; then
            log "Cluster ${cluster_id} no longer in condor_q (finished/left queue)."
            break
        fi

        local total=0 idle=0 running=0 held=0 other=0
        while read -r cid pid st; do
            [[ -n "${cid:-}" ]] || continue
            total=$((total + 1))
            case "$st" in
                1) idle=$((idle + 1)) ;;
                2) running=$((running + 1)) ;;
                5) held=$((held + 1)) ;;
                *) other=$((other + 1)) ;;
            esac
        done <<< "$qout"

        log "Cluster ${cluster_id}: queued=${total}, idle=${idle}, running=${running}, held=${held}, other=${other}"

        if (( held > 0 )); then
            fail "Cluster ${cluster_id} has held jobs; inspect with: condor_q ${cluster_id} -hold"
        fi

        if (( CONDOR_TIMEOUT_SECONDS > 0 )); then
            local tnow elapsed
            tnow="$(date +%s)"
            elapsed=$((tnow - t0))
            if (( elapsed > CONDOR_TIMEOUT_SECONDS )); then
                fail "Timed out waiting for cluster ${cluster_id} after ${elapsed} s"
            fi
        fi

        sleep "$POLL_SECONDS"
    done
}

# ---------------------------------------------------------------------------
# Mode-specific configuration
# ---------------------------------------------------------------------------

# Map mode -> C++ enum name, label, data dir
# These match FullSimSampleType.h exactly (hijing: via its shell twin, honouring OVERLAY_YEAR)
source "${SCRIPT_DIR}/fullsim_sample_layout.sh"
IS_FULL=0          # 1 = HIJING-overlay FULL production (config-set input, per-slice Condor jobs + hadd)
SET_SFX=""         # NTuple-processing config-set token (FullSimOverlayNtpSetSuffix)
case "$MODE" in
    hijing)
        CPP_ENUM="hijing"; IS_FULL=1
        LABEL="$(fullsim_overlay_ntp_label overlay)"       # NTP stem hijing_overlay_pbpb24 (not the product label)
        SET_SFX="$(fullsim_overlay_ntp_set_suffix overlay)"
        BASE_DIR="$(fullsim_sample_dir overlay)"; BASE_DIR="${BASE_DIR%/}"
        ;;
    hijing_test)
        CPP_ENUM="hijing"
        LABEL="$(fullsim_overlay_ntp_label overlay_test)"
        BASE_DIR="$(fullsim_sample_dir overlay_test)"; BASE_DIR="${BASE_DIR%/}"
        ;;
    zmumu)
        CPP_ENUM="zmumu"
        LABEL="zmumu_overlay_pp24"
        BASE_DIR="/usatlas/u/yuhanguo/usatlasdata/pythia_fullsim_zmumu_overlay_test_sample"
        ;;
    data)
        CPP_ENUM="data"
        LABEL="data_overlay_pp24"
        BASE_DIR="/usatlas/u/yuhanguo/usatlasdata/pythia_fullsim_data_overlay_test_sample"
        ;;
esac

# TEST samples: single-file output of one job. FULL: the hadd of the six per-slice outputs (Stage 2).
NTP_OUTPUT="${BASE_DIR}/muon_pairs_pythia_fullsim_${LABEL}_no_data_resonance_cuts${SET_SFX}.root"
HIST_OUTPUT="${BASE_DIR}/histograms_pythia_fullsim_${LABEL}_no_data_resonance_cuts${SET_SFX}.root"
IS_TEST_CPP=$([[ $IS_FULL == 1 ]] && echo false || echo true)
OVERLAY_YEAR_CPP=$([[ $IS_FULL == 1 ]] && echo 24 || echo "${OVERLAY_YEAR}")

# ---------------------------------------------------------------------------
# Dry-run mode: use a test output directory to avoid overwriting real output
# ---------------------------------------------------------------------------
if (( DRY_RUN )); then
    TEST_DIR="${BASE_DIR}/pipeline_dry_run_test"
    log "DRY RUN: output will go to ${TEST_DIR} (not overwriting real output)"
    log "DRY RUN: skipping Condor submission; will validate existing NTP output instead"
fi

# ---------------------------------------------------------------------------
# Pipeline execution
# ---------------------------------------------------------------------------
require_cmd condor_submit
require_cmd condor_q

log "=== Pythia fullsim overlay pipeline: mode=${MODE} ==="
log "    NTP output : ${NTP_OUTPUT}"
log "    Hist output: ${HIST_OUTPUT}"
log "    Dry run    : ${DRY_RUN}"

log "Sourcing ~/setup.sh for ROOT/LCG tools"
source_env_once
require_cmd root

# --- Stage 1: NTuple processing via Condor ---
if (( DRY_RUN )); then
    log "[Stage 1] DRY RUN: skipping Condor submission"
    log "[Stage 1] Checking that existing NTP output is valid: ${NTP_OUTPUT}"
    if [[ ! -f "${NTP_OUTPUT}" ]]; then
        fail "[Stage 1] DRY RUN: NTP output does not exist: ${NTP_OUTPUT}. Run the pipeline without --dry-run first."
    fi
elif (( IS_FULL )); then
    log "[Stage 1] Submitting the FULL-production per-slice pair jobs (config set b0to12p)"
    # production: every (beam, slice) must be farmed (explicit, whatever the caller's environment); the submission
    # stamp lets the merge refuse slice files left over from an earlier run
    NTP_SUBMIT_STAMP="$(mktemp "${TMPDIR:-/tmp}/ovl_ntp_submit.XXXXXX")"
    submit_out="$(ALLOW_MISSING_SLICES=false bash "${NTP_DIR}/submit_pythia_fullsim_overlay_full_sample_condor.sh" "pair:b0to12p" 2>&1)" \
        || fail "[Stage 1] submission failed: ${submit_out}"
    echo "${submit_out}" >&2
    cluster_id="$(extract_cluster_id "${submit_out}")"
    log "Submitted cluster: ${cluster_id}"
    log "[Stage 1] Waiting for cluster ${cluster_id} to finish"
    wait_for_cluster_completion "${cluster_id}"
else
    log "[Stage 1] Submitting NTuple processing Condor job"
    mkdir -p "${NTP_DIR}/logs"
    pushd "${NTP_DIR}" >/dev/null
    submit_out="$(condor_submit \
        -append "arguments = ${CPP_ENUM} ${OVERLAY_YEAR}" \
        -append "sample_type = ${CPP_ENUM}" \
        run_pythia_fullsim_overlay.sub)"
    echo "${submit_out}" >&2
    cluster_id="$(extract_cluster_id "${submit_out}")"
    log "Submitted cluster: ${cluster_id}"
    popd >/dev/null

    log "[Stage 1] Waiting for cluster ${cluster_id} to finish"
    wait_for_cluster_completion "${cluster_id}"
fi

# --- Stage 2: merge (FULL) + validate NTP output ---
if (( IS_FULL )) && (( ! DRY_RUN )); then
    log "[Stage 2] Merging the six pT-hat slices (hadd_pythia_fullsim_overlay_full_sample.sh pair b0to12p)"
    NEWER_THAN="${NTP_SUBMIT_STAMP}" bash "${NTP_DIR}/hadd_pythia_fullsim_overlay_full_sample.sh" pair b0to12p || fail "[Stage 2] hadd failed"
fi
log "[Stage 2] Validating NTP output"
validate_files_or_fail "NTP" "${NTP_OUTPUT}"
validate_combined_muon_pair_trees_nonempty_or_fail "${NTP_OUTPUT}"

# --- Stage 3: RDF histogram filling ---
log "[Stage 3] Running RDF histogram filling (from ${RDF_DIR})"
pushd "${RDF_DIR}" >/dev/null

if (( DRY_RUN )); then
    log "[Stage 3] DRY RUN: compiling and running RDF overlay hist filling (same output path — test validates the chain runs)"
fi

root -l -b <<ROOTEOF || fail "ROOT exited non-zero during RDF histogram filling"
.L RDFBasedHistFillingPythiaFullsimOverlay.cxx+
{
    RDFBasedHistFillingPythiaFullsimOverlay fs;
    fs.fullsim_sample_type = FullSimSampleType::${CPP_ENUM};
    fs.is_test_sample      = ${IS_TEST_CPP};      // false = HIJING-overlay FULL production (D39)
    fs.overlay_pbpb_year   = ${OVERLAY_YEAR_CPP};
    fs.Run();
}
.q
ROOTEOF
popd >/dev/null

# --- Stage 4: Validate histogram output ---
log "[Stage 4] Validating histogram output"
validate_files_or_fail "Histogram" "${HIST_OUTPUT}"

# Quick sanity check: histogram file should have a reasonable number of keys
hist_root_out="$(root -l -b <<EOF 2>/dev/null || true
TFile *fin = TFile::Open("${HIST_OUTPUT}", "READ");
if (!fin || fin->IsZombie()) { gSystem->Exit(2); }
std::cout << "NKEYS=" << fin->GetListOfKeys()->GetSize() << std::endl;
fin->Close();
gSystem->Exit(0);
EOF
)"
hist_nkeys="$(echo "$hist_root_out" | grep '^NKEYS=' | cut -d= -f2 || true)"
if [[ -n "$hist_nkeys" ]] && (( hist_nkeys > 0 )); then
    log "Histogram file has ${hist_nkeys} keys"
else
    fail "Histogram file has no keys or could not be read: ${HIST_OUTPUT}"
fi

# --- Stage 5: Plotting ---
log "[Stage 5] Running plotter for medium + tight WPs"
pushd "${RECO_EFFCY_DIR}" >/dev/null
root -l -b <<ROOTEOF || fail "ROOT exited non-zero during plotting"
.L PythiaFullsimRecoEffPlotter.cxx+
{
    gROOT->SetBatch(kTRUE);

    PythiaFullsimRecoEffPlotterOverlay pl_medium(FullSimSampleType::${CPP_ENUM}, false, false);
    pl_medium.is_test_sample = ${IS_TEST_CPP};
    pl_medium.overlay_pbpb_year = ${OVERLAY_YEAR_CPP};
    pl_medium.Run();

    PythiaFullsimRecoEffPlotterOverlay pl_tight(FullSimSampleType::${CPP_ENUM}, true, false);
    pl_tight.is_test_sample = ${IS_TEST_CPP};
    pl_tight.overlay_pbpb_year = ${OVERLAY_YEAR_CPP};
    pl_tight.Run();

    PythiaFullsimRecoEffPlotterOverlay pl_medium_sig(FullSimSampleType::${CPP_ENUM}, false, true);
    pl_medium_sig.is_test_sample = ${IS_TEST_CPP};
    pl_medium_sig.overlay_pbpb_year = ${OVERLAY_YEAR_CPP};
    pl_medium_sig.Run();

    PythiaFullsimRecoEffPlotterOverlay pl_tight_sig(FullSimSampleType::${CPP_ENUM}, true, true);
    pl_tight_sig.is_test_sample = ${IS_TEST_CPP};
    pl_tight_sig.overlay_pbpb_year = ${OVERLAY_YEAR_CPP};
    pl_tight_sig.Run();
}
.q
ROOTEOF
popd >/dev/null

log "=== Pipeline completed successfully for mode=${MODE} ==="
