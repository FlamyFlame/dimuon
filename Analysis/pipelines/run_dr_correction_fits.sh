#!/usr/bin/env bash
set -Eeuo pipefail

# =============================================================================================
# DeltaR-CORRECTION FIT PIPELINE  (mc_trigger_efficiency.md §3.3 Step 3 / §3.4 Step 4,
# round-7 Autonomy-Contract item 6)
#
# One integrated flow, in the order the physics requires:
#
#   Stage 1  MEASURE + PLATEAU   plot_mc_trig_eff(sample, wp)
#              re-makes the Step-1..4 plots AND writes the per-(pair pT, pair eta) large-dR
#              plateau to  <sample dir>/mc_trig_eff/dr_correction/dr_correction_plateaus_<label><wp>.root
#   Stage 2  GUARD + FIT         fit_dr_corrections(sample, wp, step, method, sign, plateau mode)
#              reads that ROOT file (never a .txt / .md), enforces |plateau-1| <= 0.15 on a FULL
#              production and divides each cell's curve by ITS OWN plateau -- or, in the
#              no-plateau-correction mode, applies neither and fits a free baseline instead
#   Stage 3  PLOT + READ-BACK    plot_dr_correction_fits(sample, wp, step, method, mode, pmode)
#              re-opens the fit file(s) in a SEPARATE process, draws measured vs fitted -- 1 PNG
#              per pair-pT bin, 1 subplot per pair-eta bin -- and verifies every persisted
#              function outside its fit range
#
# PLATEAU MODE. The mode is the TOP level of the plot tree so the modes can never interleave
# (cleaned up 2026-10-15, user: plateau_corrected/ gone from step 3; the two trees that merged the
# last two pair-pT bins gone; sign_intgr/ gone; sign_sepr/ flattened):
#   step3_dr_fit/3_paireta_bin/<method>/            DEFAULT ("nocorr"). The RAW efficiency
#              is fitted with a FREE baseline C, so the baseline comes from the dR < 1 data itself
#              and the [2, 3.5] plateau window never enters the fit. Motivation (user, 2026-08-11):
#              the inverse-weighted dR distribution carries structure out to large dR, worst in the
#              pair-eta bins enclosing the detector gap, so a far-away plateau may be the wrong
#              baseline for the small-dR region the correction is about. The pair-eta bins are
#              MERGED into THREE SIGN-INDEPENDENT |eta^pair| BINS -- |eta| < 1.0 (barrel),
#              1.0 <= |eta| < 2.0, 2.0 <= |eta| < the source axis's top edge (2.2 since 2026-09-07,
#              tracking ParamsSet::pair_eta_fiducial_max) (user, 2026-08-24; SUPERSEDED
#              2026-09-03 -- the dR correlation barely depends on the SIGN of pair eta, but the
#              |eta|>2-vs-<2 split inside the endcap is much bigger than any negative/positive
#              asymmetry) -- so every canvas carries 3 panels instead of 9. The 9-bin pair-eta grid
#              is the CROSS-SECTION's presentation binning, never chosen for eps_dR's statistics;
#              the three bins triple the pairs per fit while keeping the one physically motivated
#              distinction. The barrel group is one contiguous source range; each forward group
#              FOLDS its negative- and positive-eta source bins together. NOT a new binning -- the
#              source bins are projected together at the fit stage and every |eta| boundary is
#              looked up as a symmetric pair of existing edges; see dr_correction_cell_groups.h.
#              The pp24 crossx applied this grouping until 2026-11-15; now the COMPARISON
#              (DrCorrCrossxAltMode()). Until 2026-10-15 this tree was called
#              no_plateau_correction_paireta_merged/.
#   step3_dr_fit/9_paireta_bin/<method>/   ("nocorr_9eta") The SAME raw fit
#              on the UN-merged 9 pair-eta bins. Until 2026-10-15 it was 3_paireta_bin/. Since 2026-11-15
#              (D50) the variant the pp24 crossx application uses (DrCorrCrossxMode(), opposite sign).
#   step4_dr_fit/...  Pb+Pb-conditions samples only (pp has no Step 4 since 2026-11-15, D48).
#   step4_dr_fit/plateau_corrected/<method>/                      ("corr") STEP 4 ONLY: each cell's
#              curve is divided by ITS OWN large-dR plateau and the fitted shape tends to 1. Step 4
#              (the single-leg correction) runs this mode and nothing else.
# REMOVED 2026-10-15 (user): step 3's plateau_corrected/, both no_plateau_correction_*last2ptbins_
# merged/ trees (the last-two-pair-pT-bins merge), sign_intgr/ and the old_4GeV_cut/ plot copies.
#
# SIGN SERIES. One run produces two fitted series per (sample, WP, step, method): same sign and
# opposite sign (the sign-INTEGRATED series was removed 2026-10-15). The plots are the two series
# OVERLAID on the same axes, written FLAT in
#   step<N>_dr_fit/<plateau mode>/<method>/             (dR in [0,1] = the fit domain)
#   step<N>_dr_fit/<plateau mode>/<method>/dR0_2/       (step 3: the dR in [0,2] reference view)
#   step<N>_dr_fit/<plateau mode>/<method>/ratio/       (step 3: same-sign / opposite-sign ratio)
# A sample without per-sign inputs (e.g. an overlay filled before the per-sign booking) skips its
# series with a printed note.
# NO PLATEAU GUARD ENFORCEMENT: the fatal |plateau-1| tier belonged to the sign-integrated
# plateau-corrected series (removed). The plateau guard report is still written per series
# (plateau_guard_report_<sign>.txt) and is informational everywhere.
#
# WHY ARTEFACT VALIDATION AND NOT EXIT CODES: a ROOT macro that throws still exits 0 (the
# exception aborts the interpreter after ROOT has already decided the batch job "ran"). Every
# stage below is therefore checked by looking at what it actually produced.
#
# Usage:
#   ./run_dr_correction_fits.sh
#
# Optional env vars:
#   SAMPLES="pp_full overlay"        samples to process (add `noovl` for the r17663 diagnostic)
#   WPS="tight medium"               working points
#   STEPS="3 4"                      3 = cross / 2mu4 term, 4 = single leg (Pb+Pb-conditions samples only; pp skips it, D48)
#   METHODS="..."                    fit methods; one output subdirectory each
#   SKIP_MEASURE=1                   reuse the existing plateau ROOT files (skip Stage 1)
#   SKIP_FIT=1                       reuse the existing fit ROOT files (skip Stage 2) -- for
#                                    re-making only the plots / the read-back audit
#   PLATEAU_MODES="nocorr nocorr_9eta"
#                                    plateau modes to run for STEP 3. `nocorr` = the raw fit with a
#                                    free baseline, pair-eta folded into 3 sign-independent |eta|
#                                    bins (DEFAULT); `nocorr_9eta` = the same on the 9 pair-eta
#                                    bins. Step 4 always runs `corr` (plateau-normalized) and
#                                    nothing else.
#   SIGNS="ss os"                    sign series to fit: `ss` = same sign, `os` = opposite sign.
#                                    The overlay plots need BOTH.
# =============================================================================================

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
ANALYSIS_DIR="$(cd "${SCRIPT_DIR}/.." && pwd)"
MC_PLOT_DIR="${ANALYSIS_DIR}/plotting_codes/trig_effcy/mc_based"
# Sample dirs / labels / product layout: the shell twin of FullSimSampleType.h. Honours
# OVERLAY_YEAR (default 24; 23 = the _pbpb23 overlay sample) and passes it to every macro.
# "overlay" = the HIJING-overlay FULL production (D39; OVERLAY_YEAR 24 only), "overlay_test" = legacy.
# CENTRALITY (overlay only): CTR_BIN (default 0) = one PbPbBaseClass "default" bin per invocation; loop it outside
# (pipelines/run_pbpb_overlay_mc_efficiencies.sh). The FULL overlay tags EVERY bin (0-5 % = _ctr0_5, 2026-11-12); pp: 0 only.
source "${SCRIPT_DIR}/fullsim_sample_layout.sh"
CTR_BIN="${CTR_BIN:-0}"
[[ "$CTR_BIN" =~ ^[0-9]+$ ]] || { echo "CTR_BIN must be a non-negative integer" >&2; exit 1; }

SAMPLES="${SAMPLES:-pp_full overlay}"
WPS="${WPS:-tight medium}"
STEPS="${STEPS:-3 4}"
# Default methods (user 2026-08-04): NOMINAL `expo`, BACKUP `polyu_fixedRp`, cross-check
# `interp`. The two power laws are DROPPED -- see MakeMethodCfg in fit_dr_corrections.cxx: the
# fitted exponent n rails to its lower limit 0.2 in many cells and n < 1 gives an INFINITE slope
# at Rp (a visible cusp), so they are not smooth. They remain constructible for reproducing old
# outputs, but nothing produces them by default.
METHODS_USER="${METHODS:-}"   # empty = per-sample default below (D15: the overlay FULL has its own forms)
METHODS="${METHODS:-expo polyu_fixedRp interp}"
# Sign series: "ss" / "os" (the sign-integrated series was removed 2026-10-15).
SIGNS="${SIGNS:-ss os}"
# Plateau modes of STEP 3. The C++ takes "nocorr" / "nocorr_9eta" (and "corr" for step 4); the
# directory names and the fit-file token are built by dr_correction_sample_cfg.h
# (DrCorrPlateauModeDir / DrCorrPlateauModeTag) and only MIRRORED here, in pmode_dir/pmode_fsuf
# below, for the artefact checks.
PLATEAU_MODES="${PLATEAU_MODES:-nocorr nocorr_9eta}"
STEP4_PMODE="corr"
# The pair-pT-binning token must MIRROR Utilities/MCTrigEffPairPtBinning.h: the C++ writes
# ..._pt4bin... when MCTRIGEFF_PAIRPT_4BIN is set, and these artefact checks look the files up by
# name. When they disagreed, a perfectly good 4-bin run was reported as 18 "missing fit files".
PTBIN_SUF=""; [[ -n "${MCTRIGEFF_PAIRPT_4BIN:-}" ]] && PTBIN_SUF="_pt4bin"
# fine low-pT variant (MCTrigEffPairPtBinning.h; docs/tracking/mu4_low_pt_interp_dr_fine_pt.md)
[[ -n "${MCTRIGEFF_PAIRPT_FINE:-}" ]] && PTBIN_SUF="_ptfine"
[[ -n "${MCTRIGEFF_PAIRPT_4BIN:-}" && -n "${MCTRIGEFF_PAIRPT_FINE:-}" ]] && { echo "MCTRIGEFF_PAIRPT_4BIN and _FINE both set" >&2; exit 1; }
[[ -n "${MCTRIGEFF_MU4_FIT_ONLY:-}" ]] && PTBIN_SUF="${PTBIN_SUF}_mu4fitonly"
PTBIN_DIR=""   # retired: the pair-pT variant is in the top-level base now
# Pair-pT binning token -- MUST match Utilities/MCTrigEffPairPtBinning.h::FileSuffix().
# The C++ builds the real filenames; this shell only VALIDATES them, and a name built in two
# places is exactly how the 4-bin pass came to report every artefact as missing while the
# files were in fact written correctly under their token.
SKIP_MEASURE="${SKIP_MEASURE:-0}"
SKIP_FIT="${SKIP_FIT:-0}"

now() { date '+%F %T'; }
log() { echo "[$(now)] $*"; }
fail() { echo "[$(now)] ERROR: $*" >&2; exit 1; }

on_error() {
  local exit_code=$?
  echo "[$(now)] ERROR: command failed (exit=${exit_code}) at line ${BASH_LINENO[0]}: ${BASH_COMMAND}" >&2
}
trap on_error ERR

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

# ---- artefact checks -------------------------------------------------------------------------

# A ROOT file that opens, is non-empty, and contains every named object.
#
# NO `-q` HERE, and that is not a style choice: `root -l -b -q` with no macro argument QUITS
# BEFORE READING STDIN, so the heredoc below was never executed and this function returned 0
# unconditionally -- i.e. every artefact check it backs silently PASSED, missing objects and all.
# Verified 2026-08-11: `root -l -b -q` fed `gSystem->Exit(7);` on stdin exits 0; `root -l -b`
# exits 7. Fixed 2026-08-11 together with the sign-series work.
root_file_has_objects() {
  local f="$1"; shift
  [[ -s "$f" ]] || return 1
  local names=("$@") checks=""
  for n in "${names[@]}"; do
    checks+="if (!fin->Get(\"${n}\")) { fin->Close(); gSystem->Exit(4); }"$'\n'
  done
  root -l -b <<EOF >/dev/null 2>&1
TFile *fin = TFile::Open("$f", "READ");
if (!fin || fin->IsZombie()) { gSystem->Exit(2); }
${checks}
fin->Close();
gSystem->Exit(0);
EOF
}

# sign token -> the file-name suffix / the human wording used in report names.
# Mirrors dr_correction_sample_cfg.h (DrCorrSignText / DrCorrSignFileTag): the C++ builds the real
# names, this shell only VALIDATES them.
sign_fsuf() { echo "_$1"; }
sign_rtag() {
  case "$1" in
    ss)    echo "_same_sign" ;;
    os)    echo "_opposite_sign" ;;
    *) fail "unknown sign '$1' (use ss | os)" ;;
  esac
}
# Plateau-mode -> plot subdirectory / fit-file token. MUST mirror dr_correction_sample_cfg.h:
# the C++ builds the real names, this shell only VALIDATES what it wrote.
PMODE_TOKENS="nocorr | nocorr_9eta | corr (step 4 only)"
pmode_dir() {
  case "$1" in
    corr)        echo "plateau_corrected/" ;;
    nocorr)      echo "3_paireta_bin/" ;;
    nocorr_9eta) echo "9_paireta_bin/" ;;
    *) fail "unknown plateau mode '$1' (use ${PMODE_TOKENS})" ;;
  esac
}
pmode_fsuf() {
  case "$1" in
    corr)        echo "" ;;
    nocorr)      echo "_nocorr" ;;
    nocorr_9eta) echo "_nocorr_9eta" ;;
    *) fail "unknown plateau mode '$1' (use ${PMODE_TOKENS})" ;;
  esac
}
pmode_text() {
  case "$1" in
    corr)        echo "plateau-corrected" ;;
    nocorr)      echo "no plateau corr., pair-eta folded into 3 |eta| bins" ;;
    nocorr_9eta) echo "no plateau corr., 9 pair-eta bins" ;;
  esac
}

sign_text() {
  case "$1" in
    ss)    echo "same sign" ;;
    os)    echo "opposite sign" ;;
  esac
}

# Number of pair-pT bins, READ FROM THE FIT FILE ITSELF (the x axis of h_step<N>_plateau) rather
# than hard-coded. The expected PNG count is that number + 1 (one canvas per pair-pT bin plus the
# inclusive one), so it follows the binning automatically: the literal 5 this check used to carry
# was the 4-bin variant's count and silently under-checked the 8-bin nominal (which makes 9).
fit_file_npt() {
  local f="$1" step="$2"
  [[ -s "$f" ]] || { echo 0; return; }
  root -l -b <<EOF 2>/dev/null | tail -1
TFile *fin = TFile::Open("$f", "READ");
TH2 *h = fin ? (TH2*)fin->Get("h_step${step}_plateau") : nullptr;
printf("%d\\n", h ? h->GetNbinsX() : 0);
gSystem->Exit(0);
EOF
}

wp_flag()   { [[ "$1" == "tight" ]] && echo "true" || echo "false"; }
wp_suffix() { [[ "$1" == "tight" ]] && echo ""     || echo "_medium_wp"; }
# retired: the WP is in the top-level base now, not a per-directory subdir
wp_dir()    { echo ""; }

# Sample identity: fullsim_sample_layout.sh (the shell twin of dr_correction_sample_cfg.h /
# FullSimSampleType.h). The shell only LOCATES artefacts; the macros read the header.
sample_mc_dir() { fullsim_sample_dir "$1" || fail "unknown sample '$1'"; }
sample_label()  { local l; l="$(fullsim_sample_label "$1")" || fail "unknown sample '$1'"
                  if [[ "$1" == overlay ]]; then echo "${l}$(ovl_ctr_tag)"
                  elif [[ "$1" == overlay_test && "$CTR_BIN" != 0 ]]; then echo "${l}$(ovl_ctr_tag)"
                  else [[ "$CTR_BIN" == 0 ]] || fail "CTR_BIN=$CTR_BIN is valid for the overlay samples only (got '$1')"; echo "$l"; fi; }
# the C++ table's tag of CTR_BIN (GetDrCorrCtrBin) -- never re-derived here
ovl_ctr_tag() { local t; t="$(cd "${MC_PLOT_DIR}" && root -l -b -q -e '#include "dr_correction_sample_cfg.h"' \
                  -e "std::cout << \"CTRTAG=\" << GetDrCorrCtrBin(${CTR_BIN}, ${OVERLAY_YEAR}).tag << std::endl;" 2>&1 \
                  | sed -n 's/^CTRTAG=//p' || true)"
                [[ "$t" =~ ^_ctr[0-9]+_[0-9]+$ ]] || fail "cannot resolve CTR_BIN=$CTR_BIN (got '$t')"; echo "$t"; }
# MUST mirror dr_correction_sample_cfg.h::DrCorrOutTag + the out_base strings: each variant is
# its OWN top-level tree, mc_based{_pt4bin}{_medium}. This shell only VALIDATES what the C++
# wrote, and every time the two constructions have drifted apart the driver has either reported
# real files as missing or (worse) deleted the other variant's outputs. Derive, never retype.
sample_plot_base() {
  local sample="$1" wp="$2" tag="${PTBIN_SUF%_mu4fitonly}"
  [[ "$wp" != "tight" ]] && tag="${tag}_medium"
  # pp_full Tight: one subdirectory per chain (DrCorrSample::out_base, dr_correction_sample_cfg.h)
  if [[ "$sample" == pp_full && "$wp" == tight && "${tag}" != "_pt4bin" ]]; then
    local form=mu4_interp_units ax=coarse
    [[ -n "${MCTRIGEFF_MU4_FIT_ONLY:-}" ]] && form=mu4_fit_only
    [[ -n "${MCTRIGEFF_PAIRPT_FINE:-}" ]] && ax=fine
    # the live chain (interp units, coarse cells; doc D40) writes directly into mc_based/ (= DrCorrSample::out_base)
    if [[ "$form/$ax" == "mu4_interp_units/coarse" ]]; then
      echo "/usatlas/u/yuhanguo/usatlasdata/dimuon_data/plots/pp_trigger_efficiency/mc_based/"
    else
      echo "/usatlas/u/yuhanguo/usatlasdata/dimuon_data/plots/pp_trigger_efficiency/mc_based/${form}_pair_pt_${ax}/"
    fi
    return
  fi
  case "$sample" in
    pp|pp_full) echo "/usatlas/u/yuhanguo/usatlasdata/dimuon_data/plots/pp_trigger_efficiency/mc_based${tag}/" ;;
    overlay)    echo "/usatlas/u/yuhanguo/usatlasdata/dimuon_data/plots/pbpb_trigger_efficiency/mc_based${tag}/pbpb24_full$(ovl_ctr_tag)/" ;;   # FULL production (D39); = DrCorrSample plot_leaf (every bin tagged)
    overlay_test) local t=""; [[ "$CTR_BIN" != 0 ]] && t="$(ovl_ctr_tag)"
                  echo "/usatlas/u/yuhanguo/usatlasdata/dimuon_data/plots/pbpb_trigger_efficiency/mc_based${tag}/pbpb${OVERLAY_YEAR}${t}/" ;;
    noovl)      echo "/usatlas/u/yuhanguo/usatlasdata/dimuon_data/plots/r17663_no_overlay_trigger_efficiency/mc_based${tag}/" ;;
    *) fail "unknown sample '$sample'" ;;
  esac
}

# SHELL TWIN of dr_correction_sample_cfg.h DrCorrFitDir (user 2026-11-16, pbpb_overlay_full_efficiencies.md D15): the
# Pb+Pb-conditions samples (single-mu4 trigger) name the physics of each step; pp keeps step<N>_dr_fit.
step_fit_dir() {   # $1 = sample key, $2 = step
  if [[ "$1" == pp || "$1" == pp_full ]]; then echo "step$2_dr_fit"
  elif [[ "$2" == 3 ]]; then echo "step3_cross_term_dr_fit"
  else echo "step4_single_mu4_dr_fit"; fi
}

# ---- go ---------------------------------------------------------------------------------------

log "sourcing ROOT environment"
source_env_once
command -v root >/dev/null 2>&1 || fail "root not on PATH after sourcing ~/setup.sh"

cd "${MC_PLOT_DIR}" || fail "cannot cd to ${MC_PLOT_DIR}"

# ---- Stage 0: compile ONCE ---------------------------------------------------------------------
# `root -q 'X.cxx+'` with no arguments compiles AND RUNS X() with its defaults; `-e '.L X.cxx+'`
# only compiles. Doing it here means the per-sample loops below just dlopen the .so.
log "Stage 0: compiling the three macros with ACLiC (once)"
for m in plot_mc_trig_eff fit_dr_corrections plot_dr_correction_fits; do
  root -l -b -q -e ".L ${m}.cxx+" >/dev/null 2>&1 || true
  [[ -s "${m}_cxx.so" ]] || fail "ACLiC did not produce ${m}_cxx.so -- compile it by hand to see the errors"
  log "  compiled ${m}_cxx.so"
done

declare -a ARTEFACT_FAILURES=()
declare -a CHI2_SUMMARY=()

for sample in ${SAMPLES}; do
  MCDIR="$(sample_mc_dir "${sample}")"
  LABEL="$(sample_label "${sample}")"

  for wp in ${WPS}; do
    WPF="$(wp_flag "${wp}")"
    WPS_SUF="$(wp_suffix "${wp}")"
    WPD="$(wp_dir "${wp}")"
    PLOTBASE="$(sample_plot_base "${sample}" "${wp}")"
    PLATEAU_FILE="$(fullsim_plateau_file "${MCDIR}" "${LABEL}" "${WPS_SUF}" "${PTBIN_SUF}")"

    # ---- Stage 1: measure + write the plateau ROOT file ---------------------------------------
    if [[ "${SKIP_MEASURE}" == "1" ]]; then
      log "Stage 1 [${sample}/${wp}]: SKIPPED (SKIP_MEASURE=1), reusing ${PLATEAU_FILE}"
    else
      log "Stage 1 [${sample}/${wp}]: plot_mc_trig_eff -> Step 1-4 plots + plateau ROOT file"
      root -l -b -q "plot_mc_trig_eff.cxx+(\"${sample}\", ${WPF}, ${OVERLAY_YEAR}, ${CTR_BIN})" > \
        "/tmp/drfit_measure_${sample}_${wp}.log" 2>&1 || true
    fi
    # Step 4 exists for the Pb+Pb-conditions samples only (D48, 2026-11-15; DrCorrHasStep4 in dr_correction_sample_cfg.h)
    HAS_STEP4=1; [[ "${sample}" == pp || "${sample}" == pp_full ]] && HAS_STEP4=0
    S4KEYS=""; (( HAS_STEP4 )) && S4KEYS="h_step4_ss_plateau h_step4_ss_plateau_inclusive h_step4_os_plateau h_step4_os_plateau_inclusive"
    if ! root_file_has_objects "${PLATEAU_FILE}" h_step3_ss_plateau h_step3_ss_plateau_inclusive \
                                                 h_step3_os_plateau h_step3_os_plateau_inclusive ${S4KEYS}; then
      ARTEFACT_FAILURES+=("plateau file missing/incomplete: ${PLATEAU_FILE}")
      log "  !! plateau file missing or incomplete -- skipping ${sample}/${wp}"
      continue
    fi
    log "  plateau file OK: ${PLATEAU_FILE}"

    for step in ${STEPS}; do
      if [[ "${step}" == "4" ]] && (( ! HAS_STEP4 )); then
        log "  Step 4 [${sample}]: SKIPPED -- pp (2mu4) has no Step 4 (D48)"; continue
      fi
      # the overlay FULL Step 4 = enhancement forms in the no-plateau modes, run by run_pbpb_overlay_mc_efficiencies.sh (D15);
      # this script's Step 4 is the plateau-corrected mode, which those forms do not support
      if [[ "${step}" == "4" && "${sample}" == overlay ]]; then
        log "  Step 4 [overlay FULL]: not run here -- use run_pbpb_overlay_mc_efficiencies.sh (D15)"; continue
      fi

      # STEP 4 RUNS THE PLATEAU-CORRECTED MODE ONLY; step 3 never runs it (removed 2026-10-15).
      STEP_PMODES="${PLATEAU_MODES}"
      [[ "${step}" == "4" ]] && STEP_PMODES="${STEP4_PMODE}"

      for pmode in ${STEP_PMODES}; do
        PMDIR="$(pmode_dir  "${pmode}")"
        PMSUF="$(pmode_fsuf "${pmode}")"
        PMTEXT="$(pmode_text "${pmode}")"

      # D15 (2026-11-16): the Pb+Pb overlay FULL fits the enhancement forms ONLY (fit_dr_corrections.cxx throws otherwise)
      SMETHODS="${METHODS}"
      [[ "${sample}" == overlay && -z "${METHODS_USER}" ]] && SMETHODS="expo_enh polyu_enh_rp05"
      for method in ${SMETHODS}; do
        MDIR="${PLOTBASE}$(step_fit_dir "${sample}" "${step}")/${PMDIR}${PTBIN_DIR}${method}/${WPD}"

        # ---- Stage 2: guard + fit, once per SIGN SERIES ----------------------------------------
        FITTED_SIGNS=""      # signs whose fit file came out complete -> drive Stage 3
        for sgn in ${SIGNS}; do
          SFSUF="$(sign_fsuf "${sgn}")"
          STEXT="$(sign_text "${sgn}")"
          FIT_FILE="$(fullsim_fit_file "${MCDIR}" "${LABEL}" "${WPS_SUF}" "${PTBIN_SUF}" "${step}" "${method}" "${SFSUF}" "${PMSUF}")"
          FITLOG="/tmp/drfit_fit_${sample}_${wp}_${step}_${method}_${sgn}_${pmode}.log"

          if [[ "${SKIP_FIT}" == "1" ]]; then
            log "Stage 2 [${sample}/${wp}/step${step}/${method}/${STEXT}/${PMTEXT}]: SKIPPED (SKIP_FIT=1)"
          else
            # deleted first so the artefact check below cannot pass on a stale file
            rm -f "${FIT_FILE}"
            log "Stage 2 [${sample}/${wp}/step${step}/${method}/${STEXT}/${PMTEXT}]: guard report + fit"
            root -l -b -q "fit_dr_corrections.cxx+(\"${sample}\", ${WPF}, ${step}, \"${method}\", \"${sgn}\", \"${pmode}\", ${OVERLAY_YEAR}, ${CTR_BIN})" \
              > "${FITLOG}" 2>&1 || true
          fi

          if ! root_file_has_objects "${FIT_FILE}" "h_step${step}_chi2ndf" \
                                                   "h_step${step}_plateau"; then
            # A series whose per-sign inputs do not exist yet is SKIPPED on purpose by the macro
            # (it says so on stdout) -- that is not an artefact failure, it is a sample that has
            # not been re-filled with the per-sign booking.
            if grep -q "SKIPPED:" "${FITLOG}" 2>/dev/null; then
              log "  note: no ${STEXT} inputs for ${sample} -- that series is skipped (see ${FITLOG})"
            else
              ARTEFACT_FAILURES+=("fit file missing/incomplete: ${FIT_FILE}")
              log "  !! fit file missing or incomplete -- see ${FITLOG}"
            fi
            continue
          fi
          FITTED_SIGNS="${FITTED_SIGNS} ${sgn}"

          # Summary line per method and series. The INCLUSIVE chi2/ndf and the median over
          # sane-plateau cells are the honest comparators; a plain mean is hostage to the
          # 10k-overlay cells whose plateau is not measurable at all (see fit_report.txt).
          SRTAG="$(sign_rtag "${sgn}")"
          if [[ -f "${MDIR}fit_report${SRTAG}.txt" ]]; then
            INCL=$(grep "INCLUSIVE cell" "${MDIR}fit_report${SRTAG}.txt" | tail -1 | awk -F'= ' '{print $NF}')
            # The "sane plateau" subset only exists in the plateau-corrected mode (a curve divided
            # by a bad plateau has an inflated chi2). Nothing is divided in the other modes, so the
            # honest comparator there is the statistic over ALL converged cells.
            if [[ "${pmode}" == "corr" ]]; then
              SANE=$(grep "cells with |plateau-1|" "${MDIR}fit_report${SRTAG}.txt" | tail -1 | sed 's/.*<= [0-9.]*: //')
            else
              SANE=$(grep "over all converged cells" "${MDIR}fit_report${SRTAG}.txt" | tail -1 | sed 's/.*converged cells: *//')
            fi
            # ... and the label must say WHICH subset the number is, or the two modes' summary
            # lines look comparable when they are not.
            SUBSET="sane-plateau cells"; [[ "${pmode}" == "corr" ]] || SUBSET="all fitted cells"
            CHI2_SUMMARY+=("$(printf '%-10s %-7s step%-2s %-22s %-16s %-16s incl chi2/ndf = %-8s | %s: %s' \
                              "${sample}" "${wp}" "${step}" "${PMTEXT}" "${method}" "${STEXT}" "${INCL:-n/a}" "${SUBSET}" "${SANE:-n/a}")")
          fi
        done

        # ---- Stage 3: plot + read-back verification --------------------------------------------
        # The overlay of the two charge combinations needs BOTH per-sign fit files.
        if [[ " ${FITTED_SIGNS} " == *" ss "* && " ${FITTED_SIGNS} " == *" os "* ]]; then
        # dR VIEWS (user, 2026-08-12). STEP 3 carries two views of the same fitted cells: the
        # DEFAULT dR in [0,1] -- the fit domain, the window the correction is applied in, written
        # at the top of <method>/ -- and the REFERENCE dR in [0,2] one level down in dR0_2/,
        # which keeps the large-dR points that DEFINED the plateau visible. Step 4 was NOT
        # restructured (the user asked for step3_dr_fit only), so it runs the [0,2] view alone and
        # keeps its flat layout; the C++ suppresses the dR0_2/ level for step != 3.
        VIEWS="dr0_1 dr0_2"; [[ "${step}" == "3" ]] || VIEWS="dr0_2"
        for view in ${VIEWS}; do
          VIEWDIR=""; [[ "${step}" == "3" && "${view}" == "dr0_2" ]] && VIEWDIR="dR0_2/"
          log "Stage 3 [${sample}/${wp}/step${step}/${method}/${PMTEXT}/${view}]: plots + read-back check"
          root -l -b -q "plot_dr_correction_fits.cxx+(\"${sample}\", ${WPF}, ${step}, \"${method}\", \"${pmode}\", \"${view}\", ${OVERLAY_YEAR}, false, ${CTR_BIN})" \
            > "/tmp/drfit_plot_${sample}_${wp}_${step}_${method}_${pmode}_${view}.log" 2>&1 || true

          # Expected PNG count DERIVED from the binning in the fit file: one canvas per pair-pT
          # bin plus the inclusive one. Never a literal -- the literal 5 that used to be here was
          # the 4-bin variant's count and passed silently on the 8-bin nominal, which makes 9.
          REF_FIT="$(fullsim_fit_file "${MCDIR}" "${LABEL}" "${WPS_SUF}" "${PTBIN_SUF}" "${step}" "${method}" "$(sign_fsuf ss)" "${PMSUF}")"
          NPT=$(fit_file_npt "${REF_FIT}" "${step}")
          EXP_PNG=$(( NPT + 1 ))
          # MAIN and RATIO canvases are counted SEPARATELY, and live in two directories: the main
          # overlay canvases at the top of the view directory, the same-sign/opposite-sign ratio
          # canvases in its ratio/ subdir. Separately, because when one glob covered both families
          # it summed to 2*(NPT+1) against an EXP_PNG of NPT+1 -- so the check passed with the
          # ENTIRE ratio set missing, the one figure the sign split exists to produce.
          # A MISSING directory means zero files, not a pipeline abort. `find` on a path that does
          # not exist returns 1, and under `set -o pipefail` that 1 survives the pipe to `wc` and
          # trips the ERR trap. Count what is there.
          count_png() {   # $1 = directory, $2 = -name pattern, $3.. = extra find predicates
            local dir="$1"; shift
            [[ -d "${dir}" ]] || { echo 0; return 0; }
            find "${dir}" -maxdepth 1 "$@" 2>/dev/null | wc -l
          }
          NPNG=$(count_png "${MDIR}${VIEWDIR}" -name "step${step}_dr_fit_${method}_*.png" \
                           ! -name "*_ratio.png")
          # MIRRORS THE C++ GATE (plot_dr_correction_fits.cxx: `rodir`): the ratio/ level is part
          # of the step-3 restructure only, so in step 4 the ratio canvases sit beside the main
          # ones. Checking for a ratio/ that the macro is not asked to write reported 6 x "0/9
          # ratio PNGs" for output that was in fact complete.
          RATIO_DIR="${MDIR}${VIEWDIR}"
          [[ "${step}" == "3" ]] && RATIO_DIR="${MDIR}${VIEWDIR}ratio"
          NPNG_RATIO=$(count_png "${RATIO_DIR}" \
                                 -name "step${step}_dr_fit_${method}_*_ratio.png")
          EXP_PNG_RATIO="${EXP_PNG}"
          if [[ "${NPT}" -lt 1 ]]; then
            ARTEFACT_FAILURES+=("cannot read the pair-pT binning from ${REF_FIT}")
          else
            if [[ "${NPNG}" -lt "${EXP_PNG}" ]]; then
              ARTEFACT_FAILURES+=("only ${NPNG}/${EXP_PNG} main PNGs in ${MDIR}${VIEWDIR}")
              log "  !! only ${NPNG} main PNGs (expected ${EXP_PNG}: ${NPT} pair-pT bins + inclusive)"
            fi
            # Pb+Pb-conditions samples draw NO same-sign/opposite-sign ratio canvases (D15; C++ `draw_sign_ratio`)
            if (( ! HAS_STEP4 )) && [[ "${NPNG_RATIO}" -lt "${EXP_PNG_RATIO}" ]]; then
              ARTEFACT_FAILURES+=("only ${NPNG_RATIO}/${EXP_PNG_RATIO} same-sign/opposite-sign ratio PNGs in ${RATIO_DIR}")
              log "  !! only ${NPNG_RATIO} ratio PNGs (expected ${EXP_PNG_RATIO}: ${NPT} pair-pT bins + inclusive)"
            fi
          fi
        done   # view
        else
          log "  note: no overlay plots for ${sample}/${wp}/step${step}/${method} -- that needs"
          log "        BOTH the same-sign and the opposite-sign fits (have:${FITTED_SIGNS:-none})"
        fi

        # PERSISTENCE is a hard failure (the compiled-TF1 read-back trap); FLATNESS beyond Rp is
        # a property of the chosen function and is reported, not enforced -- `expo` is expected
        # to miss it, and that is exactly the information the method comparison needs.
        # One read-back report per SERIES; it stays in <method>/ next to the fit reports.
        for sgn in ${FITTED_SIGNS}; do
          RB="${MDIR}readback_check$(sign_rtag "${sgn}").txt"
          if [[ ! -f "${RB}" ]]; then
            ARTEFACT_FAILURES+=("no $(basename "${RB}") in ${MDIR}")
          else
            if ! grep -qE "^checked [0-9]+ functions, 0 FAILED persistence" "${RB}"; then
              ARTEFACT_FAILURES+=("READ-BACK PERSISTENCE FAILURE in ${RB}")
              log "  !! READ-BACK FAILURE -- persisted functions do not evaluate correctly"
            fi
            FLATLINE=$(grep "^flatness beyond Rp" "${RB}" || true)
            [[ -n "${FLATLINE}" ]] && log "  [$(sign_text "${sgn}")] ${FLATLINE}"
          fi
        done
      done
      done
    done
  done
done

echo
echo "================================ SUMMARY ================================"
printf '%s\n' "${CHI2_SUMMARY[@]-}" | sed '/^$/d'
echo
if [[ ${#ARTEFACT_FAILURES[@]} -gt 0 ]]; then
  echo "ARTEFACT FAILURES:"
  printf '  %s\n' "${ARTEFACT_FAILURES[@]}"
fi
echo "========================================================================="

if [[ ${#ARTEFACT_FAILURES[@]} -gt 0 ]]; then exit 3; fi
log "all stages complete"
exit 0
