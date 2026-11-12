#!/bin/bash
# =================================================================================================
# pp24 MC 2mu4 trigger efficiency, TRUTH-BINNED chain + truth-vs-reco comparison figures
# (docs/tracking/mc_trigeff_truth_binned.md).
#
# The binning space is ONE switch, MCTRIGEFF_BINNING (Utilities/MCTrigEffBinningSpace.h):
#   unset / reco  -> the nominal reco-binned chain (run_dr_correction_fits.sh, run_mc_trigeff_*.sh)
#   truth         -> this script. Every product is named *_truthbin* and stamped "truth"; every
#                    loader refuses a product of the other space; the data crossx refuses truth.
# The reco-binned products are NOT produced here -- the comparison reads the existing ones.
#
# Stages (pp_full, Tight, all with MCTRIGEFF_BINNING=truth except the comparison):
#   1  FillMCTrigEffHists Step 1   -> mc_trig_eff_hists_pp24_full_truthbin.root
#   2  FitMCSinglesEffcy           -> single_mu_effcy_pT_fit_mc_pp24_full_truthbin.root
#   3  FillMCTrigEffHists Step 3   -> mc_trig_eff_hists_pp24_full_truthbin_step3.root
#   4  plot_mc_trig_eff (Step 3)   -> dr_correction_plateaus_pp24_full_truthbin.root
#   5  fit_dr_corrections          -> dr_correction_fits_pp24_full_truthbin_step3_<m>_<ss|os>_nocorr.root
#   6  FillMCTrigEffPairEff        -> pair_trig_eff_pp24_full_truthbin.root
#   7  FillMCTrigEffClosure nocorr -> mc_trig_eff_closure_pp24_full_truthbin_nocorr.root
#   8  plot_mc_trig_eff_truth_vs_reco -> plots/pp_trigger_efficiency/mc_based_truth_binned/*
#
# Usage:  ./run_mc_trigeff_truth_binned.sh            (all stages)
#         FIRST_STAGE=8 ./run_mc_trigeff_truth_binned.sh   (re-plot only)
# =================================================================================================
set -o pipefail
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
ANALYSIS_DIR="$(dirname "${SCRIPT_DIR}")"
RDF_DIR="${ANALYSIS_DIR}/RDFBasedHistFilling"
PLOT_DIR="${ANALYSIS_DIR}/plotting_codes/trig_effcy/mc_based"
LOG_DIR="${LOG_DIR:-${SCRIPT_DIR}/logs_truth_binned}"
FIRST_STAGE="${FIRST_STAGE:-1}"
mkdir -p "${LOG_DIR}"
source "${SCRIPT_DIR}/fullsim_sample_layout.sh"
MC_DIR="$(fullsim_sample_dir pp_full)"          # trailing slash
TE="${MC_DIR}mc_trig_eff"

log()  { echo "[$(date '+%H:%M:%S')] $*"; }
fail() { echo "[$(date '+%H:%M:%S')] FAIL: $*" >&2; exit 1; }

# A product is accepted only if it is NEWER than its stage start, carries a required key AND is
# stamped truth -- ROOT swallows exceptions thrown inside an RDF loop and still exits 0.
check_truth_artifact() {  # <file> <key> <t0> <what>
    local f="$1" key="$2" t0="$3" what="$4"
    [[ -f "$f" ]] || fail "${what}: ${f} was not produced"
    (( $(stat -c %Y "$f") >= t0 )) || fail "${what}: ${f} is older than this stage -- the macro threw"
    local r
    r=$(root -l -b -q -e "TFile* f = TFile::Open(\"${f}\"); auto* s = (TNamed*)f->Get(\"mctrigeff_binning_space\"); \
        printf(\"%s %s\\n\", f->Get(\"${key}\") ? \"KEYOK\" : \"MISSINGKEY\", s ? s->GetTitle() : \"nostamp\");" 2>/dev/null | tail -1)
    [[ "${r}" == "KEYOK truth" ]] || fail "${what}: ${f} -> '${r}' (need key ${key} and stamp truth)"
    log "  OK ${what}: $(basename "${f}")"
}

source /usatlas/u/yuhanguo/setup.sh >/dev/null 2>&1
command -v root >/dev/null 2>&1 || fail "root not on PATH"

log "compiling"
( cd "${RDF_DIR}" && for m in FillMCTrigEffHists FitMCSinglesEffcy FillMCTrigEffPairEff FillMCTrigEffClosure; do
    root -l -b -q -e ".L ${m}.cxx+" >"${LOG_DIR}/compile_${m}.log" 2>&1 || exit 1; done ) || fail "compile (RDF)"
( cd "${PLOT_DIR}" && for m in plot_mc_trig_eff fit_dr_corrections; do
    root -l -b -q -e ".L ${m}.cxx+" >"${LOG_DIR}/compile_${m}.log" 2>&1 || exit 1; done ) || fail "compile (plot)"

run() {  # <stage> <dir> <log> <root call>
    local st="$1" dir="$2" lg="$3" call="$4"
    (( st >= FIRST_STAGE )) || return 0
    log "stage ${st}: ${call}"
    ( cd "${dir}" && MCTRIGEFF_BINNING=truth root -l -b -q "${call}" ) >"${LOG_DIR}/${lg}.log" 2>&1 \
        || fail "stage ${st} (see ${LOG_DIR}/${lg}.log)"
    # (plot_mc_trig_eff probes for a Step-4 file, which truth space never produces, and skips Step 4)
    grep "Error in\|terminate called\|FATAL" "${LOG_DIR}/${lg}.log" | grep -qv "_step4.root does not exist" \
        && fail "stage ${st}: errors in ${LOG_DIR}/${lg}.log"
    return 0
}

t=$(date +%s); run 1 "${RDF_DIR}" fill_step1 'FillMCTrigEffHists.cxx+("pp_full", false, true)'
(( 1 >= FIRST_STAGE )) && check_truth_artifact "${TE}/hists/mc_trig_eff_hists_pp24_full_truthbin.root" h_mc_pt_vs_q_eta_num_muplus "$t" "Step-1 histograms"

t=$(date +%s); run 2 "${RDF_DIR}" fit_singles 'FitMCSinglesEffcy.cxx+("pp_full", true)'
(( 2 >= FIRST_STAGE )) && check_truth_artifact "${TE}/singles_fits/single_mu_effcy_pT_fit_mc_pp24_full_truthbin.root" h_mc_pt_vs_q_eta_ratio_muplus "$t" "single-muon fits"

t=$(date +%s); run 3 "${RDF_DIR}" fill_step3 'FillMCTrigEffHists.cxx+("pp_full", true, true)'
(( 3 >= FIRST_STAGE )) && check_truth_artifact "${TE}/hists/mc_trig_eff_hists_pp24_full_truthbin_step3.root" h_mc_dr_os_zoom_vs_pt_eta_num "$t" "Step-3 histograms"

t=$(date +%s); run 4 "${PLOT_DIR}" plateau 'plot_mc_trig_eff.cxx+("pp_full", true)'
(( 4 >= FIRST_STAGE )) && check_truth_artifact "${TE}/dr_correction/dr_correction_plateaus_pp24_full_truthbin.root" h_step3_os_plateau "$t" "plateau map"

if (( 5 >= FIRST_STAGE )); then
    t=$(date +%s)
    for m in expo polyu_fixedRp interp; do for s in os ss; do
        run 5 "${PLOT_DIR}" "fit_${m}_${s}" "fit_dr_corrections.cxx+(\"pp_full\", true, 3, \"${m}\", \"${s}\", \"nocorr\")"
        check_truth_artifact "${TE}/dr_correction/dr_correction_fits_pp24_full_truthbin_step3_${m}_${s}_nocorr.root" h_step3_fit_ok "$t" "dR fit ${m} ${s}"
    done; done
fi

t=$(date +%s); run 6 "${RDF_DIR}" pair_eff 'FillMCTrigEffPairEff.cxx+("pp_full", true)'
(( 6 >= FIRST_STAGE )) && check_truth_artifact "${TE}/pair_eff/pair_trig_eff_pp24_full_truthbin.root" provenance "$t" "single-value pair efficiency"

t=$(date +%s); run 7 "${RDF_DIR}" closure 'FillMCTrigEffClosure.cxx+("pp_full", true, "nocorr")'
(( 7 >= FIRST_STAGE )) && check_truth_artifact "${TE}/closure/mc_trig_eff_closure_pp24_full_truthbin_nocorr.root" h_closure_all_os_den "$t" "closure"

if (( 8 >= FIRST_STAGE )); then
    log "stage 8: truth-vs-reco comparison figures"
    ( cd "${PLOT_DIR}" && root -l -b -q -e ".L plot_mc_trig_eff_truth_vs_reco.cxx+" ) \
        >"${LOG_DIR}/compile_plot_mc_trig_eff_truth_vs_reco.log" 2>&1 || fail "compile (comparison)"
    # reco side of the comparison = the live coarse pair-pT chain, fit-only since D45 (2026-11-12: no interpolation units;
    # the `_mu4fitonly` products of MCTRIGEFF_MU4_FIT_ONLY=1 were archived by D40)
    ( cd "${PLOT_DIR}" && root -l -b -q 'plot_mc_trig_eff_truth_vs_reco.cxx+()' ) >"${LOG_DIR}/plot_compare.log" 2>&1 \
        || fail "stage 8 (see ${LOG_DIR}/plot_compare.log)"
    grep -q "Error in\|terminate called" "${LOG_DIR}/plot_compare.log" && fail "stage 8: errors in ${LOG_DIR}/plot_compare.log"
fi
log "DONE"
