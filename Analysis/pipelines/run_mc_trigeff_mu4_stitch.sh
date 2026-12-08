#!/bin/bash
# =================================================================================================
# pp24 MC 2mu4 trigger-efficiency chain (RECO-binned, mu4 eps in 0.1 q*eta bins), ONE chain per run
# (docs/tracking/mu4_fine_q_eta_no_dr_scale.md; low-pT stitch: mu4_low_pt_interp_dr_fine_pt.md):
#
# ONE VERSION (user 2026-11-11, doc D40): MU4FORM=interp PTVAR=coarse = the applied eps (default-form fit everywhere
# except the D36 interpolation units) on the canonical coarse pair-pT cells -- the defaults. The other values are kept
# only for reproducing archived studies (their products were moved to mc_trig_eff/backup/single_version_obsolete_20261111/)
# and need ALLOW_ALT_CHAIN=1: fit-only mixes no forms but is not the applied eps; the fine pair-pT cells (0.8-4 GeV wide)
# are far finer than twice the single-muon pT bins they divide by (5-9 GeV above 8 GeV), so they resolve nothing.
#   MU4FORM=interp    the applied eps (unsuffixed products). SINCE 2026-11-12 (doc D45) the interpolation-unit list is
#                     EMPTY, so this chain applies the fit everywhere and its products carry "<form>_fit_only".
#   MU4FORM=fit       the fit everywhere: MCTRIGEFF_MU4_FIT_ONLY=1 -> `_mu4fitonly` products
# Plots: the live chain directly in mc_based/ (D40); archived alternatives in mc_based/mu4_<interp_units|fit_only>_pair_pt_<coarse|fine>/.
#
#   PTVAR=coarse  ParamsSet::pair_pt_coarse_bins
#   PTVAR=fine    ParamsSet::pair_pt_reco_effcy_bins via MCTRIGEFF_PAIRPT_FINE=1 -> `_ptfine`
#                 products (never touches the coarse ones)
#
# Stages (pp_full, Tight):
#   1  FillMCTrigEffHists Step 3      -> mc_trig_eff_hists_pp24_full<ptvar>_step3.root  (+ mu4_eff_form)
#      (NO Step 4 for pp since 2026-11-15: 2mu4 needs Step 3 only, doc D48)
#   2  plot_mc_trig_eff               -> dr_correction_plateaus_pp24_full<ptvar>.root (+ Step 1-3 plots)
#   per GROUPING g in GROUPINGS (primary chain: "nocorr_9eta nocorr" = the APPLIED 9 signed eta^pair cells (D50) and the
#   3-group |eta^pair| comparison; archived alternatives: nocorr only):
#   3  fit_dr_corrections             -> dr_correction_fits_pp24_full<ptvar>_step3_<m>_<ss|os>_<g>.root
#   4  plot_dr_correction_fits        -> <chain dir>/step3_dr_fit/{9,3}_paireta_bin/<m>/{,dR0_2/}
#   5  FillMCTrigEffPairEff (coarse)  -> pair_trig_eff_pp24_full.root (region B; no pair-pT variant)
#   6  FillMCTrigEffClosure <g>       -> mc_trig_eff_closure_pp24_full<ptvar>_<g>.root
#   7  closure plots                  -> <chain dir>/closure/{9,3}_paireta_bin/...
#   8  (primary) 3-vs-9 comparisons   -> step3_dr_fit/compr_3_vs_9_paireta_bin/, closure/compr_3_vs_9_paireta_bin/
#      + the APPLIED eps_dR (D11 cascade = the crossx call) -> step3_dr_fit/applied/ (needs the data signal-region dR quantile
#        product of plot_dr_signal_region_quantiles.cxx; pp24_dr_fit_plateau_reach_highpt.md Stage 2)
# The crossx procedure only: no plateau correction, expo / polyu / interp (interp = the hybrid's fallback). Both sign
# series are fitted because the fit plotter overlays them; the closure and the crossx use opposite sign.
#
# Usage:  PTVAR=coarse ./run_mc_trigeff_mu4_stitch.sh ;  PTVAR=fine ./run_mc_trigeff_mu4_stitch.sh
#         FIRST_STAGE=6 PTVAR=fine ./run_mc_trigeff_mu4_stitch.sh
# =================================================================================================
set -o pipefail
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
ANALYSIS_DIR="$(dirname "${SCRIPT_DIR}")"
RDF_DIR="${ANALYSIS_DIR}/RDFBasedHistFilling"
PLOT_DIR="${ANALYSIS_DIR}/plotting_codes/trig_effcy/mc_based"
PTVAR="${PTVAR:-coarse}"
MU4FORM="${MU4FORM:-interp}"
if [[ "${PTVAR}/${MU4FORM}" != "coarse/interp" && "${ALLOW_ALT_CHAIN:-0}" != 1 ]]; then
    echo "run_mc_trigeff_mu4_stitch.sh: only MU4FORM=interp PTVAR=coarse is a live chain (doc D40); set ALLOW_ALT_CHAIN=1 for an archived study" >&2
    exit 1
fi
FIRST_STAGE="${FIRST_STAGE:-1}"
LOG_DIR="${LOG_DIR:-${SCRIPT_DIR}/logs_mu4_fine_qeta_${MU4FORM}_${PTVAR}}"
mkdir -p "${LOG_DIR}"
case "${PTVAR}" in
    coarse) unset MCTRIGEFF_PAIRPT_FINE; PSUF="" ;;
    fine)   export MCTRIGEFF_PAIRPT_FINE=1; PSUF="_ptfine" ;;
    *) echo "PTVAR must be coarse|fine" >&2; exit 1 ;;
esac
unset MCTRIGEFF_PAIRPT_4BIN MCTRIGEFF_MU4_FIT_ONLY MCTRIGEFF_BINNING
case "${MU4FORM}" in
    interp) STITCHED=true ;;
    fit)    export MCTRIGEFF_MU4_FIT_ONLY=1; PSUF="${PSUF}_mu4fitonly"; STITCHED=false ;;
    *) echo "MU4FORM must be interp|fit" >&2; exit 1 ;;
esac
PRIMARY=0; [[ "${PTVAR}" == coarse && "${MU4FORM}" == interp ]] && PRIMARY=1
# dR-fit cell groupings: the 9-eta^pair fits exist for the canonical coarse cells only (DrCorrectionCrossxEvaluator)
if (( PRIMARY )); then GROUPINGS="${GROUPINGS:-nocorr_9eta nocorr}"; else GROUPINGS="nocorr"; fi
source "${SCRIPT_DIR}/fullsim_sample_layout.sh"
MC_DIR="$(fullsim_sample_dir pp_full)"          # trailing slash
TE="${MC_DIR}mc_trig_eff"

log()  { echo "[$(date '+%F %T')] $*"; }
fail() { echo "[$(date '+%F %T')] FAIL: $*" >&2; exit 1; }

# ROOT swallows exceptions thrown inside an RDF loop and still exits 0: accept a product only if
# it is NEWER than its stage start and carries a required key.
check_artifact() {  # <file> <key> <t0> <what>
    local f="$1" key="$2" t0="$3" what="$4"
    [[ -f "$f" ]] || fail "${what}: ${f} was not produced"
    (( $(stat -c %Y "$f") >= t0 )) || fail "${what}: ${f} is older than this stage -- the macro threw"
    local r
    r=$(root -l -b -q -e "TFile* f = TFile::Open(\"${f}\"); printf(\"%s\\n\", f->Get(\"${key}\") ? \"KEYOK\" : \"MISSINGKEY\");" 2>/dev/null | tail -1)
    [[ "${r}" == "KEYOK" ]] || fail "${what}: ${f} lacks ${key}"
    log "  OK ${what}: $(basename "${f}")"
}
check_form() {  # <file> -- the mu4 eps form stamp must be the stitched one
    local r
    r=$(root -l -b -q -e "TFile* f = TFile::Open(\"$1\"); auto* t = (TNamed*)f->Get(\"mu4_eff_form\"); printf(\"%s\\n\", t ? t->GetTitle() : \"nostamp\");" 2>/dev/null | tail -1)
    [[ "${r}" == "${STITCH_FORM}" ]] || fail "$(basename "$1"): mu4_eff_form = '${r}', expected ${STITCH_FORM}"
    log "  OK mu4_eff_form = ${r}"
}

source /usatlas/u/yuhanguo/setup.sh >/dev/null 2>&1
command -v root >/dev/null 2>&1 || fail "root not on PATH"
# the expected stamp, read from the header (never retyped)
STITCH_FORM=$(root -l -b -q -e '#include "'"${ANALYSIS_DIR}"'/Utilities/Mu4EffLowPtStitch.h"' \
              -e "printf(\"FORM=%s\\n\", Mu4Stitch::FormToken(${STITCHED}, Mu4FineQEta::DefaultFormName()).c_str());" 2>/dev/null | sed -n 's/^FORM=//p')
[[ -n "${STITCH_FORM}" ]] || fail "could not read Mu4Stitch::FormToken"
log "expected mu4_eff_form = ${STITCH_FORM}"

log "PTVAR=${PTVAR} (suffix '${PSUF}'), compiling"
( cd "${RDF_DIR}" && for m in FillMCTrigEffHists FillMCTrigEffPairEff FillMCTrigEffClosure; do
    root -l -b -q -e ".L ${m}.cxx+" >"${LOG_DIR}/compile_${m}.log" 2>&1 || exit 1; done ) || fail "compile (RDF)"
( cd "${PLOT_DIR}" && for m in plot_mc_trig_eff fit_dr_corrections plot_dr_correction_fits plot_mc_trig_eff_closure plot_mc_trig_eff_closure_eta_mass \
                                 plot_dr_fit_compr_3_vs_9_paireta plot_mc_trig_eff_closure_compr_3_vs_9_paireta plot_mc_trig_eff_closure_compare \
                                 plot_mc_trig_eff_closure_regionB_compare plot_dr_fit_applied; do
    root -l -b -q -e ".L ${m}.cxx+" >"${LOG_DIR}/compile_${m}.log" 2>&1 || exit 1; done ) || fail "compile (plot)"
grep -l "Error in <ACLiC>\|Compilation failed" "${LOG_DIR}"/compile_*.log && fail "ACLiC errors"

run() {  # <stage> <dir> <log> <root call>
    local st="$1" dir="$2" lg="$3" call="$4"
    (( st >= FIRST_STAGE )) || return 0
    log "stage ${st}: ${call}"
    ( cd "${dir}" && root -l -b -q "${call}" ) >"${LOG_DIR}/${lg}.log" 2>&1 || fail "stage ${st} (see ${LOG_DIR}/${lg}.log)"
    grep "terminate called\|FATAL\|what():" "${LOG_DIR}/${lg}.log" && fail "stage ${st}: errors in ${LOG_DIR}/${lg}.log"
    return 0
}

t=$(date +%s); run 1 "${RDF_DIR}" fill_step3 'FillMCTrigEffHists.cxx+("pp_full", true, true)'
if (( 1 >= FIRST_STAGE )); then
    S3="${TE}/hists/mc_trig_eff_hists_pp24_full${PSUF}_step3.root"
    check_artifact "${S3}" h_mc_dr_os_zoom_vs_pt_eta_num "$t" "Step-3 histograms"; check_form "${S3}"
fi

t=$(date +%s); run 2 "${PLOT_DIR}" plateau 'plot_mc_trig_eff.cxx+("pp_full", true)'
(( 2 >= FIRST_STAGE )) && check_artifact "${TE}/dr_correction/dr_correction_plateaus_pp24_full${PSUF}.root" h_step3_os_plateau "$t" "plateau map"

if (( 3 >= FIRST_STAGE )); then
    t=$(date +%s)
    for g in ${GROUPINGS}; do for m in expo polyu_fixedRp interp; do for s in os ss; do
        run 3 "${PLOT_DIR}" "fit_${m}_${s}_${g}" "fit_dr_corrections.cxx+(\"pp_full\", true, 3, \"${m}\", \"${s}\", \"${g}\")"
        check_artifact "${TE}/dr_correction/dr_correction_fits_pp24_full${PSUF}_step3_${m}_${s}_${g}.root" h_step3_fit_ok "$t" "dR fit ${m} ${s} ${g}"
    done; done; done
fi

if (( 4 >= FIRST_STAGE )); then
    for g in ${GROUPINGS}; do for m in expo polyu_fixedRp interp; do for v in dr0_1 dr0_2; do
        run 4 "${PLOT_DIR}" "plotfit_${m}_${v}_${g}" "plot_dr_correction_fits.cxx+(\"pp_full\", true, 3, \"${m}\", \"${g}\", \"${v}\")"
    done; done; done
fi

if (( PRIMARY )); then
    t=$(date +%s); run 5 "${RDF_DIR}" pair_eff 'FillMCTrigEffPairEff.cxx+("pp_full", true)'
    (( 5 >= FIRST_STAGE )) && check_artifact "${TE}/pair_eff/pair_trig_eff_pp24_full.root" provenance "$t" "single-value pair efficiency"
fi

# opposite sign (nominal) and, since 2026-12-03 (pp24_dr_fit_plateau_reach_highpt.md), same sign (own dR fits; file suffix _ss)
for g in ${GROUPINGS}; do for s in os ss; do
    [[ "${s}" == ss && "${PRIMARY}" != 1 ]] && continue
    SSUF=""; [[ "${s}" == ss ]] && SSUF="_ss"
    t=$(date +%s); run 6 "${RDF_DIR}" "closure_${g}_${s}" "FillMCTrigEffClosure.cxx+(\"pp_full\", true, \"${g}\", \"${s}\")"
    if (( 6 >= FIRST_STAGE )); then
        CL="${TE}/closure/mc_trig_eff_closure_pp24_full${PSUF}_${g}${SSUF}.root"
        check_artifact "${CL}" h_closure_all_os_den "$t" "closure ${g} ${s}"; check_form "${CL}"
        grep -h "inclusive closure" "${LOG_DIR}/closure_${g}_${s}.log" | sed 's/^/  /'
    fi
done; done

for g in ${GROUPINGS}; do
    run 7 "${PLOT_DIR}" "plot_closure_${g}" "plot_mc_trig_eff_closure.cxx+(\"pp_full\", true, \"${g}\")"
    run 7 "${PLOT_DIR}" "plot_closure_em_${g}" "plot_mc_trig_eff_closure_eta_mass.cxx+(\"pp_full\", true, \"${g}\")"
    run 7 "${PLOT_DIR}" "plot_closure_em_hybrid_${g}" "plot_mc_trig_eff_closure_eta_mass.cxx+(\"pp_full\", true, \"${g}\", \"crossx_hybrid\")"
done

if (( PRIMARY )); then
    run 8 "${PLOT_DIR}" compr_dr_fit 'plot_dr_fit_compr_3_vs_9_paireta.cxx+("pp_full", true)'
    run 8 "${PLOT_DIR}" applied_dr_fit 'plot_dr_fit_applied.cxx+("pp_full", true)'
    for g in ${GROUPINGS}; do
        run 8 "${PLOT_DIR}" "regionB_compare_${g}" "plot_mc_trig_eff_closure_regionB_compare.cxx+(\"pp_full\", true, \"${g}\")"
    done
    run 8 "${PLOT_DIR}" compr_closure_applied 'plot_mc_trig_eff_closure_compr_3_vs_9_paireta.cxx+(true)'
    run 8 "${PLOT_DIR}" compr_closure_cascade 'plot_mc_trig_eff_closure_compare.cxx+("pp_full", true)'
fi
log "DONE (PTVAR=${PTVAR})"
