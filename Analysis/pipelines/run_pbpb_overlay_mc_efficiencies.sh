#!/bin/bash
# =============================================================================
# run_pbpb_overlay_mc_efficiencies.sh -- ONE-CLICK Pb+Pb-MC (HIJING overlay) efficiency chain, every centrality class
# (docs/tracking/pbpb_overlay_full_efficiencies.md). Inputs = the ntuple-processing outputs of the sample (FULL: produced by
# NTupleProcessingCode/submit_pythia_fullsim_overlay_full_sample_condor.sh + hadd_pythia_fullsim_overlay_full_sample.sh for the
# modes mc_trig_single_muon_mupt4, mc_trig_pair, pair) and the RDF overlay hist filling (reco-eff closure legs).
#
# Sample (the ONE switch; FULL = production, TEST = legacy alternative):
#   OVERLAY_KEY=overlay       HIJING-overlay FULL production, Pb+Pb 2024, config set b0to12p  (DEFAULT)
#   OVERLAY_KEY=overlay_test  LEGACY test sample of OVERLAY_YEAR (24 | 23); only 0-5 % is populated (b = 0-5 fm)
# All product / plot names come from the C++ tables (dr_correction_sample_cfg.h, pair_reco_eff_sample_cfg.h): FULL products carry
# hijing_overlay_pbpb24_full_ctr<lo>_<hi>, TEST ones hijing_overlay_pbpb<yy>[_ctr<lo>_<hi>] -> they never overwrite each other.
# PROCEDURE per sample (decided in the C++, not here): FULL = 0.1 q*eta, fermi_expu_wmin0p2_lmax15, CENTRALITY-BINNED free fits, pp D28
# forward exclusion (D8/D11), dR corrections = the FITTED enhancement forms expo_enh / polyu_enh_rp05 of Steps 3 AND 4, no interpolation,
# no raw-bin fallback, no C/plateau screen (D15, 2026-11-16); form ROLES (D22, 2026-11-25): nominal polyu_enh_rp05, form systematic
# expo_enh -- decided in dr_correction_sample_cfg.h (DrCorrPbPbNominalForm / DrCorrPbPbFormSystForm), never here; TEST = the legacy procedure (coarse q*eta Fermi + log, expo / polyu_fixedRp /
# interp, knots below R_p) -- Mu4FineQEta::UsedForMC / UsesDefaultForm and fit_dr_corrections.cxx decide.
#
# Stages (STAGES, default all, in this order):
#   trig     FillMCTrigEffHists Step 1+2 -> FitMCSinglesEffcy -> Step 3 -> Step 4, per centrality
#   drfit    FULL (D18, user 2026-11-23): plot_mc_trig_eff per class (Step 1-4 measurement plots), merge_pbpb_dr_ctr_hists (Step-3/4
#            histograms of the merged centrality units 0-10 / 20-80 / 0-80 %), fit_dr_corrections Steps 3 + 4 x expo_enh, polyu_enh_rp05
#            on the barrel / endcap |eta^pair| cells (nocorr_2eta): OPPOSITE sign in every centrality unit, SAME sign in 0-80 % (+ the
#            pair-pT-integrated nocorr_2eta_ptint, both signs, 0-80 %) for the same-sign study; plots plot_pbpb_dr_fits_d18 (os + ss, with
#            the D20 applied status per cell; ss_applied = the same-sign correction after joint S3/S4 rejection, BOTH forms (nominal, form_syst; user 2026-11-25), D20 (iv)).
#            + plot_pbpb_dr_fit_applied (D30): the APPLIED eps_dR of the Pb+Pb crossx (IntNote figures).
#            TEST: run_dr_correction_fits.sh Step 3 (expo, polyu_fixedRp, interp) x SS, OS x nocorr / nocorr_9eta + Step-4 fits
#            (interp both modes, expo nocorr; OS + SS) and their plots (Step 4: view dr0_2 only)
#   closure  [FULL only] FillPbPbMCTrigEffClosure (union eps_single (eps1+eps2) - eps1 eps2 eps_cross on the D20 cells: series no-dR,
#            nominal/nominal option A, nominal/nominal option B, form-syst/form-syst option A; D22 roles) per centrality, plot_pbpb_mc_trig_eff_closure (vs centrality,
#            3 pair-pT ranges) and plot_pbpb_mc_trig_eff_closure_views (pp-layout views, full pT range) per centrality, all under
#            mc_based/opposite_sign/closure/ (D20)
#   recoeff  pair reco eff, 3D cells (FULL: pp fine low-pT pair-pT axis + ln-pT interp, D17; TEST: coarse): migration fill, truth- and reco-binned products + plots, migration plots;
#            [FULL only] strict + split (MC prior, data-like eta^pair reweighting, D6/D7) closures + plots.
#            PREREQUISITE of the split closure: the Pb+Pb data rw target (reco_binned/fill_pbpb_data_pair_eta_smoothness.C, 4 years +
#            combine) -- checked before the stage.
# Event-geometry weight tag: trig / drfit / closure run with OVERLAY_EVGEO_WEIGHT = OverlayEvGeo::kTrigTag (full-range N_trk weight;
# since 2026-12-16 kTrigTag == kDefaultTag, ONE tag for every chain -- hijing_overlay_full_rerun_20261215.md). Set here only: an
# OVERLAY_EVGEO_WEIGHT inherited from the environment is refused.
# FULL reco efficiency (USER 2026-12-16): the centrality-class reco chain of the recoeff stage is LEGACY (results in legacy dirs, not
# rerun) -> STAGES with recoeff is REFUSED for OVERLAY_KEY=overlay; the nominal FULL reco chain is the N_trk-class one
# (pipelines/run_pbpb_overlay_ntrk_recoeff_interim.sh). recoeff stays for the TEST samples only.
# Not run here: the Step-1 sanity fill (do_sanity; a pp validation study) and the Medium WP (not ported).
# Env: CTR_BINS (default all PbPbBaseClass "default" bins FULL, "0" TEST), OVERLAY_YEAR (24).
# Safety: one run at a time (flock); git provenance in $L/provenance.txt; every step's log is grepped for exceptions, aborts, ROOT
# Error() lines and "SKIPPED" (ROOT exits 0 when an RDF loop throws: memory reference_root_swallows_rdf_exceptions); every product
# a key product rewritten IN THIS INVOCATION (hists, singles fits, Step-3 fits of the cascade, Step-4 interp OS fits, closure files) must
# be NEWER than this run's start marker (with a subset of STAGES, earlier products are reused by design); other outputs rely on rc + the
# log grep; the sub-driver's knobs are pinned and leaking env vars refused; any ACLiC library rebuilt after the compile phase is FATAL.
# Usage:  ./run_pbpb_overlay_mc_efficiencies.sh
#         STAGES="drfit closure" ./run_pbpb_overlay_mc_efficiencies.sh
#         OVERLAY_KEY=overlay_test OVERLAY_YEAR=23 STAGES="trig drfit recoeff" ./run_pbpb_overlay_mc_efficiencies.sh
# =============================================================================
set -uo pipefail

OVERLAY_KEY="${OVERLAY_KEY:-overlay}"
OVERLAY_YEAR="${OVERLAY_YEAR:-24}"
STAGES="${STAGES:-trig drfit closure$([[ "${OVERLAY_KEY:-overlay}" == overlay_test ]] && echo " recoeff")}"
case "$OVERLAY_KEY" in
  overlay)      CTR_BINS="${CTR_BINS:-0 1 2 3 4 5}"; IS_TEST=false
                [[ "$OVERLAY_YEAR" == 24 ]] || { echo "FATAL: the FULL overlay production exists for Pb+Pb 2024 only" >&2; exit 1; } ;;
  overlay_test) CTR_BINS="${CTR_BINS:-0}"; IS_TEST=true ;;
  *) echo "FATAL: OVERLAY_KEY must be overlay | overlay_test" >&2; exit 1 ;;
esac
for k in $CTR_BINS; do [[ "$k" =~ ^[0-5]$ ]] || { echo "FATAL: CTR_BINS entries must be 0..5 (PbPbBaseClass default bins), got '$k'" >&2; exit 1; }; done
# variables that would silently change which products are built or reused (other variants / reuse switches)
[[ -n "${OVERLAY_EVGEO_WEIGHT+x}" ]] && { echo "FATAL: OVERLAY_EVGEO_WEIGHT is set in the environment -- the driver sets the weight tag per stage (D29); unset it" >&2; exit 1; }
[[ -n "${OVERLAY_EVGEO_STUDY+x}" ]] && { echo "FATAL: OVERLAY_EVGEO_STUDY is set in the environment -- it switches the event-geometry weight to a D17 study variant; the driver runs the nominal chain only, unset it" >&2; exit 1; }
for v in MCTRIGEFF_PAIRPT_4BIN MCTRIGEFF_PAIRPT_FINE MCTRIGEFF_MU4_FIT_ONLY MCTRIGEFF_BINNING MCTRIGEFF_NO_GAPCUT MCTRIGEFF_SINGLES_PT80 MCTRIGEFF_SINGLES_QETA002 MCTRIGEFF_STEP1_ONLY PAIR_RECO_EFF_OVERLAY_PTFINE PAIR_RECO_EFF_OVERLAY_PTCOARSE SKIP_MEASURE SKIP_FIT; do
  [[ -n "${!v:-}" ]] && { echo "FATAL: $v is set in the environment -- this driver builds the nominal products only; unset it" >&2; exit 1; }
done
# OPT-IN MU4 SINGLES VARIANT (pbpb_mu4_fullpt_monotonic_fit.md step 6, USER 2026-12-10): MCTRIGEFF_MU4_SINGLES_VARIANT=<v> runs the
# Step-3/4 hists, the dR fits and the closure on the variant MC mu4 fits, EVERY product + plot in the separate variant tree
# (dr_correction_sample_cfg.h DrCorrMu4SinglesVariant; nominal products never written). The variant singles files must exist
# (make_mc_mu4_singles_variant_files.cxx); Step 1/2 + FitMCSinglesEffcy, the Stage-1 measurement plots, the D30 applied figures and
# the recoeff stage are NOT run in this mode.
MU4V="${MCTRIGEFF_MU4_SINGLES_VARIANT:-}"
if [[ -n "$MU4V" ]]; then
  [[ "$OVERLAY_KEY" == "overlay" ]] || { echo "FATAL: MCTRIGEFF_MU4_SINGLES_VARIANT is for the overlay FULL sample only" >&2; exit 1; }
  [[ " $STAGES " == *" recoeff "* ]] && { echo "FATAL: MCTRIGEFF_MU4_SINGLES_VARIANT: the recoeff stage does not use the mu4 fits -- drop it from STAGES" >&2; exit 1; }
fi

A="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
R="$A/RDFBasedHistFilling"; M="$A/plotting_codes/trig_effcy/mc_based"; RE="$A/plotting_codes/reco_effcy"
ts(){ date "+%F %T"; }; log(){ echo "[$(ts)] $*"; }; fail(){ echo "[$(ts)] FATAL: $*" >&2; exit 1; }
exec 9>"$A/pipelines/.pbpb_overlay_eff.lock"; flock -n 9 || fail "another run_pbpb_overlay_mc_efficiencies.sh is running (lock)"
L="$A/pipelines/logs_pbpb_overlay_eff/$(date +%Y%m%d_%H%M%S)_${OVERLAY_KEY}${OVERLAY_YEAR}"; mkdir -p "$L"
set +u; source /usatlas/u/yuhanguo/setup.sh >/dev/null 2>&1; set -u   # setup.sh is not nounset-clean
command -v root >/dev/null 2>&1 || fail "root not on PATH after sourcing setup.sh"
source "$A/pipelines/fullsim_sample_layout.sh"
START="$L/.start"; touch "$START"
{ echo "HEAD $(git -C "$A" rev-parse HEAD)"; echo "uncommitted changes in the chain's code:";
  git -C "$A" status --porcelain -- RDFBasedHistFilling Utilities MuonObjectsParamsAndHelpers plotting_codes/trig_effcy/mc_based plotting_codes/reco_effcy pipelines \
      ':!pipelines/logs_pbpb_overlay_eff' ':!pipelines/.pbpb_overlay_eff.lock'; } > "$L/provenance.txt"

# run <dir> <tag> <root -q argument...>; fails on rc != 0 OR an exception / abort / ROOT Error() / compile error / SKIPPED in the log
run(){ local d=$1 tag=$2; shift 2
  ( cd "$d" && root -l -b -q "$@" ) > "$L/$tag.log" 2>&1; local rc=$?
  local e; e=$(grep -c -E 'xception|[^_]error:|Error in <|terminate called|what\(\):|\*\*\* Break \*\*\*|SKIPPED' "$L/$tag.log")
  [[ $rc == 0 && $e == 0 ]] || fail "$tag (rc=$rc, $e error lines) -- see $L/$tag.log"
  log "  ok $tag"; }
# fresh <file>: the product must exist and be newer than this run's start marker (a step that returned early leaves the old one)
fresh(){ [[ -s "$1" && "$1" -nt "$START" ]] || fail "stale or missing product (not rewritten by this run): $1"; }
has(){ [[ " $STAGES " == *" $1 "* ]]; }
! $IS_TEST && has recoeff && { echo "FATAL: recoeff for the FULL overlay = the LEGACY centrality-class reco chain (user 2026-12-16); run pipelines/run_pbpb_overlay_ntrk_recoeff_interim.sh" >&2; exit 1; }
# each ACLiC macro compiled ALONE in its own session (two macros in one session poison each other's dictionary payload);
# only the macros of the selected stages
compile(){ run "$1" "compile_${2%%.*}" -e ".L $2+"; }
has trig    && { compile "$R" FillMCTrigEffHists.cxx; compile "$R" FitMCSinglesEffcy.cxx; }
has drfit   && { compile "$M" fit_dr_corrections.cxx; compile "$M" plot_mc_trig_eff.cxx; }   # Stage 1 = plot_mc_trig_eff
has drfit   && $IS_TEST && compile "$M" plot_dr_correction_fits.cxx
has drfit   && ! $IS_TEST && { compile "$M" merge_pbpb_dr_ctr_hists.cxx; compile "$M" plot_pbpb_dr_fits_d18.cxx; compile "$M" plot_pbpb_dr_fit_applied.cxx; compile "$M" plot_pbpb_dr_fits_presentation.cxx; }
if has closure && ! $IS_TEST; then
  for m in FillPbPbMCTrigEffClosure.cxx; do compile "$R" $m; done
  for m in plot_pbpb_mc_trig_eff_closure.cxx plot_pbpb_mc_trig_eff_closure_views.cxx; do compile "$M" $m; done
fi
if has recoeff; then
  compile "$RE/bin_migration" fill_overlay_fullsim_pair_bin_migration.C; compile "$RE/bin_migration" plot_overlay_fullsim_pair_bin_migration.cxx
  compile "$RE" build_overlay_fullsim_pair_reco_eff.C; compile "$RE" plot_overlay_fullsim_pair_reco_eff.cxx
  compile "$RE/reco_binned" build_overlay_fullsim_pair_reco_eff_reco_binned.C; compile "$RE/reco_binned" plot_overlay_fullsim_pair_reco_eff_reco_binned.cxx
  $IS_TEST || { compile "$RE/reco_binned" fill_overlay_fullsim_reco_eff_split_closure.C; compile "$RE/reco_binned" plot_overlay_fullsim_reco_eff_split_closure.cxx; }
fi
COMPILED="$L/.compiled"; touch "$COMPILED"   # every ACLiC library of the selected stages is built before this marker
log "sample $OVERLAY_KEY (year $OVERLAY_YEAR), centrality bins: $CTR_BINS, stages: $STAGES, logs $L"
SD="$(fullsim_sample_dir "$OVERLAY_KEY")" || fail "unknown sample $OVERLAY_KEY"
PLOTROOT="/usatlas/u/yuhanguo/usatlasdata/dimuon_data/plots/pbpb_trigger_efficiency/"
if [[ -n "$MU4V" ]]; then   # products root + plot root of the variant, from the C++ single source (validates the variant name)
  VQ="$( cd "$M" && root -l -b -q -e '#include "dr_correction_sample_cfg.h"' \
         -e 'auto s = GetDrCorrSample("overlay", true, 24, 0); std::cout << "PDIR=" << s.products_dir << std::endl << "PROOT=" << s.plot_root << std::endl;' 2>&1 || true )"
  SD="$(sed -n 's/^PDIR=//p' <<< "$VQ")"; PLOTROOT="$(sed -n 's/^PROOT=//p' <<< "$VQ")"
  [[ "$SD" == *"/mu4_singles_variants/$MU4V/" && "$PLOTROOT" == *"/mu4_singles_$MU4V/" ]] || fail "cannot resolve the variant tree (got '$VQ')"
  echo "MU4 SINGLES VARIANT $MU4V: products $SD, plots $PLOTROOT" >> "$L/provenance.txt"
  log "MU4 SINGLES VARIANT $MU4V: products $SD, plots $PLOTROOT"
fi
# $1 = a class (0..5) or, FULL only, a D18 merged unit (GetDrCorrSampleCtrUnit)
ctr_tag_raw(){ ( cd "$M" && root -l -b -q -e '#include "dr_correction_sample_cfg.h"' \
             -e "std::cout << \"CTRTAG=\" << GetDrCorrSampleCtrUnit(\"$OVERLAY_KEY\", true, $OVERLAY_YEAR, $1).ctr_file_suffix << std::endl;" 2>&1 \
           | sed -n 's/^CTRTAG=//p' ) || true; }
# validated: FULL -> always _ctr<lo>_<hi>; TEST -> "" for bin 0, _ctr<lo>_<hi> otherwise (GetDrCorrSample). Callers use T=$(ctr_tag k) and
# then check_tag, because `fail` inside $(...) would only end the subshell.
ctr_tag(){ ctr_tag_raw "$1"; }
check_tag(){ local k=$1 t=$2
  if $IS_TEST && [[ $k == 0 ]]; then [[ -z "$t" ]] || fail "unexpected TEST bin-0 tag '$t'"
  else [[ "$t" =~ ^_ctr[0-9]+_[0-9]+$ ]] || fail "cannot resolve the centrality tag of bin $k (got '$t')"; fi; }
LBL="$(fullsim_sample_label "$OVERLAY_KEY")" || fail "no label for $OVERLAY_KEY"
# D29: trigger-chain weight tag from the C++ header (never retyped here)
EVGEO_TAG_TRIG="$( cd "$A/MuonObjectsParamsAndHelpers" && root -l -b -q -e '#include "OverlayEventGeometryWeight.h"' \
                   -e 'std::cout << "TRIGTAG=" << OverlayEvGeo::kTrigTag << std::endl;' 2>&1 | sed -n 's/^TRIGTAG=//p' || true )"
[[ -n "$EVGEO_TAG_TRIG" ]] || fail "cannot resolve OverlayEvGeo::kTrigTag"
echo "event-geometry weight tag: trig/drfit/closure = $EVGEO_TAG_TRIG" >> "$L/provenance.txt"
export OVERLAY_EVGEO_WEIGHT="$EVGEO_TAG_TRIG"   # trig, drfit, closure

if has trig; then log "== trig"
  for k in $CTR_BINS; do
    T=$(ctr_tag $k); check_tag $k "$T"
    if [[ -n "$MU4V" ]]; then   # variant: the singles are the converted joint-fit files, never refitted here
      VSF="$(fullsim_singles_fit_file "$SD" "$LBL$T" "" "")"
      [[ -s "$VSF" ]] || fail "variant singles file missing: $VSF"
      VST="$( root -l -b -q -e "TFile f(\"$VSF\"); auto* n = dynamic_cast<TNamed*>(f.Get(\"mu4_singles_variant\")); std::cout << \"VSTAMP=\" << (n ? n->GetTitle() : \"\") << std::endl;" 2>&1 | sed -n 's/^VSTAMP=//p' || true )"
      [[ "$VST" == "$MU4V" ]] || fail "variant singles file is not stamped mu4_singles_variant=$MU4V (got '$VST'): $VSF"
      log "  variant: Step 1/2 + FitMCSinglesEffcy skipped (singles = $(fullsim_singles_fit_file "$SD" "$LBL$T" "" ""))"
    else
    run "$R" "s12_$k"  "FillMCTrigEffHists.cxx+(\"$OVERLAY_KEY\", false, true, false, false, false, false, false, $OVERLAY_YEAR, $k)"
    fresh "$(fullsim_hists_file "$SD" "$LBL$T" "")"
    run "$R" "fit_$k"  "FitMCSinglesEffcy.cxx+(\"$OVERLAY_KEY\", true, false, false, $OVERLAY_YEAR, $k)"
    fresh "$(fullsim_singles_fit_file "$SD" "$LBL$T" "" "")"
    fi
    run "$R" "s3_$k"   "FillMCTrigEffHists.cxx+(\"$OVERLAY_KEY\", true, true, false, false, false, false, false, $OVERLAY_YEAR, $k)"
    fresh "$(fullsim_hists_file "$SD" "$LBL$T" "" "_step3")"
    run "$R" "s4_$k"   "FillMCTrigEffHists.cxx+(\"$OVERLAY_KEY\", false, true, true, false, false, false, false, $OVERLAY_YEAR, $k)"
    fresh "$(fullsim_hists_file "$SD" "$LBL$T" "" "_step4")"
  done
fi

if has drfit && ! $IS_TEST; then log "== drfit (FULL, D18)"
  # the D18/D20 unit lists, from the C++ tables (never retyped here)
  D18Q="$( cd "$M" && root -l -b -q -e '#include "dr_correction_sample_cfg.h"' \
           -e 'std::cout << "UNITS="; for (int u : DrCorrD20AllUnits()) std::cout << u << " "; std::cout << std::endl;' \
           -e 'std::cout << "MERGED="; for (int u : DrCorrD20AllUnits()) if (GetDrCorrSampleCtrUnit("overlay", true, 24, u).ctr_members.size() > 1) std::cout << u << " "; std::cout << std::endl;' \
           -e 'std::cout << "INTEG=" << DrCorrD18IntegratedUnit() << std::endl;' 2>&1 || true )"
  D18_UNITS=$(sed -n 's/^UNITS=//p' <<< "$D18Q"); D18_MERGED=$(sed -n 's/^MERGED=//p' <<< "$D18Q"); D18_INT=$(sed -n 's/^INTEG=//p' <<< "$D18Q")
  [[ -n "$D18_UNITS" && -n "$D18_MERGED" && "$D18_INT" =~ ^[0-9]+$ ]] || fail "cannot resolve the D18 centrality units (got '$D18Q')"
  [[ "$CTR_BINS" == "0 1 2 3 4 5" ]] || log "  NOTE: CTR_BINS='$CTR_BINS' -- Stage 1 for these classes only; the D18 fits use every class's Step-3/4 histograms on disk"
  [[ -n "$MU4V" ]] && log "  variant: Stage-1 measurement plots skipped"
  for k in $( [[ -n "$MU4V" ]] || echo $CTR_BINS ); do   # Stage 1: Step 1-4 measurement plots (+ the plateau file, which the D18 fits no longer read)
    # same checks as run(), minus ONE expected line: the Step-1 sanity hist file is not produced by this driver (see header)
    ( cd "$M" && root -l -b -q "plot_mc_trig_eff.cxx+(\"$OVERLAY_KEY\", true, $OVERLAY_YEAR, $k)" ) > "$L/measure_$k.log" 2>&1; rc=$?
    e=$(grep -E 'xception|[^_]error:|Error in <|terminate called|what\(\):|\*\*\* Break \*\*\*|SKIPPED' "$L/measure_$k.log" \
        | grep -v -c -E 'Error in <TFile::TFile>: file .*mc_trig_eff_hists_[^ ]*_sanity\.root does not exist')
    [[ $rc == 0 && $e == 0 ]] || fail "measure_$k (rc=$rc, $e error lines) -- see $L/measure_$k.log"
    log "  ok measure_$k"
  done
  for u in $D18_MERGED; do for st in 3 4; do
    T=$(ctr_tag $u); [[ "$T" =~ ^_ctr[0-9]+_[0-9]+$ ]] || fail "cannot resolve the tag of D18 unit $u (got '$T')"
    run "$M" "merge_${st}_$u" "merge_pbpb_dr_ctr_hists.cxx+($u, $st, true, $OVERLAY_YEAR)"
    fresh "$(fullsim_hists_file "$SD" "$LBL$T" "" "_step$st")"
  done; done
  for u in $D18_UNITS; do
    T=$(ctr_tag $u); [[ "$T" =~ ^_ctr[0-9]+_[0-9]+$ ]] || fail "cannot resolve the tag of D18 unit $u (got '$T')"
    SG="os"; [[ $u == "$D18_INT" ]] && SG="os ss"   # same sign: the centrality-integrated study only (D18)
    for st in 3 4; do for m in expo_enh polyu_enh_rp05; do for sg in $SG; do
      run "$M" "fit${st}_${m}_${sg}_$u" "fit_dr_corrections.cxx+(\"$OVERLAY_KEY\", true, $st, \"$m\", \"$sg\", \"nocorr_2eta\", $OVERLAY_YEAR, $u)"
      fresh "$(fullsim_fit_file "$SD" "$LBL$T" "" "" $st "$m" "_$sg" "_nocorr_2eta")"
      if [[ $u == "$D18_INT" ]]; then
        run "$M" "fit${st}_${m}_${sg}_ptint" "fit_dr_corrections.cxx+(\"$OVERLAY_KEY\", true, $st, \"$m\", \"$sg\", \"nocorr_2eta_ptint\", $OVERLAY_YEAR, $u)"
        fresh "$(fullsim_fit_file "$SD" "$LBL$T" "" "" $st "$m" "_$sg" "_nocorr_2eta_ptint")"
      fi
    done; done; done
  done
  for st in 3 4; do for m in expo_enh polyu_enh_rp05; do for w in os ss; do
    run "$M" "plot_d18_${st}_${m}_$w" "plot_pbpb_dr_fits_d18.cxx+($st, \"$m\", \"$w\")"
  done; done; done
  for st in 3 4; do for r in nominal form_syst; do   # D20 (iv): the same-sign correction as applied, BOTH forms (user 2026-11-25)
    run "$M" "plot_d20_ss_applied_${st}_$r" "plot_pbpb_dr_fits_d18.cxx+($st, \"$r\", \"ss_applied\")"
  done; done
  for st in 3 4; do   # D31 (USER 2026-12-10): OS presentation set, one 2x2 PNG per (step, pair-pT bin), nominal form
    run "$M" "plot_d31_presentation_$st" "plot_pbpb_dr_fits_presentation.cxx+($st, \"nominal\")"
    fresh "$(ls -d "${PLOTROOT}"mc_based/opposite_sign/presentation/step${st}_*/ | head -1)polyu_enh_rp05/pair_pt_9.0_12.8.png"
  done
  # D30 (USER 2026-12-09): the APPLIED eps_dR (Steps 3 + 4, both signs) = PbPbPairTrigEffCrossxEvaluator itself, i.e. what the Pb+Pb
  # crossx / R_AA applies with THESE fits -- the internal-note figures (academic_writing_workflow.md G4). Needs the data dR-window
  # product of plot_pbpb_dr_signal_region_quantiles.cxx (data-side; rerun that only when the data NTuples / selection change).
  # Reads the nominal fit dir unless MCTRIGEFF_DRCORR_FIT_DIR is set; provenance.txt compares it with the crossx output stamps.
  if [[ "$OVERLAY_KEY" == "overlay" && "$OVERLAY_YEAR" == "24" && -z "$MU4V" ]]; then
    run "$M" "plot_d30_applied" "plot_pbpb_dr_fit_applied.cxx+"
    fresh "/usatlas/u/yuhanguo/usatlasdata/dimuon_data/plots/pbpb_trigger_efficiency/mc_based/applied_dr_correction/provenance.txt"
  fi
fi

if has drfit && $IS_TEST; then log "== drfit (TEST, legacy methods)"
  S3M="expo polyu_fixedRp interp"
  for k in $CTR_BINS; do
    T=$(ctr_tag $k); check_tag $k "$T"
    ( cd "$A/pipelines" && CTR_BIN=$k SAMPLES=$OVERLAY_KEY OVERLAY_YEAR=$OVERLAY_YEAR WPS=tight STEPS=3 \
        METHODS="$S3M" SIGNS="ss os" PLATEAU_MODES="nocorr nocorr_9eta" SKIP_MEASURE=0 \
        ./run_dr_correction_fits.sh ) > "$L/drfits3_$k.log" 2>&1 || fail "Step-3 dR fits ctr_bin $k -- see $L/drfits3_$k.log"
    grep -q "ARTEFACT FAILURES" "$L/drfits3_$k.log" && fail "Step-3 dR fit artefacts missing for ctr_bin $k -- see $L/drfits3_$k.log"
    # every Step-3 OS fit the closure reads must have been rewritten by this run (DrCorrFitFile naming)
    for pm in nocorr nocorr_9eta; do for m in $S3M; do
      fresh "$(fullsim_fit_file "$SD" "$LBL$T" "" "" 3 "$m" "_os" "_$pm")"
    done; done
    log "  ok drfits3_$k"
    for pm in nocorr nocorr_9eta; do
      S4M="interp"; [[ $pm == nocorr ]] && S4M="interp expo"
      for m in $S4M; do
        for sg in os ss; do
          run "$M" "s4_${m}_${pm}_${sg}_$k" "fit_dr_corrections.cxx+(\"$OVERLAY_KEY\", true, 4, \"$m\", \"$sg\", \"$pm\", $OVERLAY_YEAR, $k)"
        done
        fresh "$(fullsim_fit_file "$SD" "$LBL$T" "" "" 4 "$m" "_os" "_$pm")"
        # Step 4 has no dR-view sub-directory: draw it once, with dr0_2 (plot_dr_correction_fits.cxx header)
        run "$M" "p4_${m}_${pm}_$k" "plot_dr_correction_fits.cxx+(\"$OVERLAY_KEY\", true, 4, \"$m\", \"$pm\", \"dr0_2\", $OVERLAY_YEAR, false, $k)"
      done
    done
  done
fi

if has closure; then
  if $IS_TEST; then log "== closure: SKIPPED for the TEST sample (FillPbPbMCTrigEffClosure reads the FULL production)"
  else log "== closure"
    for k in $CTR_BINS; do
      T=$(ctr_tag $k); check_tag $k "$T"
      # D20 (user 2026-11-24): options A / B on the D20 dR cells (barrel / endcap, centrality units per (pair pT, |eta|) cell)
      run "$R" "closure_d20_$k" "FillPbPbMCTrigEffClosure.cxx+($k, true, \"nocorr_2eta\")"
      fresh "$(fullsim_closure_file "$SD" "$LBL$T" "" "_union_d20_nocorr_2eta")"
      run "$M" "closure_views_$k" "plot_pbpb_mc_trig_eff_closure_views.cxx+($k)"
    done
    if [[ "$CTR_BINS" == "0 1 2 3 4 5" ]]; then
      run "$M" plot_closure -e '.L plot_pbpb_mc_trig_eff_closure.cxx+' -e 'plot_pbpb_mc_trig_eff_closure()'
    else log "  NOTE: the across-centrality closure figures need all 6 bins -- skipped for CTR_BINS='$CTR_BINS'"; fi
  fi
fi

if has recoeff; then log "== recoeff"
  unset OVERLAY_EVGEO_WEIGHT   # D29: the reco chain stays on the helper default tag
  TF=$([[ $IS_TEST == true ]] && echo true || echo false)
  if ! $IS_TEST; then
    RW="$( cd "$RE/reco_binned" && root -l -b -q -e '#include "pbpb_pair_eta_smoothness_common.h"' \
             -e 'std::cout << "RWFILE=" << PbPbRwCombinedFile(true, "") << std::endl;' 2>&1 | sed -n 's/^RWFILE=//p' || true )"
    [[ -n "$RW" ]] || fail "cannot resolve the Pb+Pb data rw target (PbPbRwCombinedFile)"
    [[ -s "$RW" ]] || fail "missing the Pb+Pb data rw target $RW (run reco_binned/fill_pbpb_data_pair_eta_smoothness.C for 23-26 + combine)"
    # The rw target is filled with Pb+Pb trigger weights built from the overlay DeltaR fits: if those fits are newer, it carries the old
    # trigger weights (e.g. after a trig/drfit rerun, D29). Recorded + warned, not fatal (rebuilding it is a separate, data-side step).
    DRD="$(fullsim_mc_trig_eff_drcorr_dir "$SD")"
    NEWER_DR="$(find "$DRD" -maxdepth 1 -name '*.root' -newer "$RW" 2>/dev/null | wc -l)"
    echo "recoeff rw target: $RW (mtime $(date -r "$RW" '+%F %T')); DeltaR-fit files newer than it in $DRD: $NEWER_DR" >> "$L/provenance.txt"
    [[ "$NEWER_DR" == 0 ]] || log "  WARNING: rw target $RW is older than $NEWER_DR DeltaR-fit file(s) in $DRD -- its trigger weights predate the current fits"
  fi
  for k in $CTR_BINS; do
    run "$RE/bin_migration" "mig_fill_$k" "fill_overlay_fullsim_pair_bin_migration.C+($OVERLAY_YEAR, $k, \"\", \"\", $TF)"
    run "$RE" "truth_build_$k" "build_overlay_fullsim_pair_reco_eff.C+($OVERLAY_YEAR, $k, \"\", \"\", $TF)"
    run "$RE" "truth_plot_$k" "plot_overlay_fullsim_pair_reco_eff.cxx+($OVERLAY_YEAR, $k, true, \"\", $TF)"
    run "$RE/reco_binned" "rb_build_$k" "build_overlay_fullsim_pair_reco_eff_reco_binned.C+($OVERLAY_YEAR, $k, \"\", \"\", $TF)"
    run "$RE/reco_binned" "rb_plot_$k" "plot_overlay_fullsim_pair_reco_eff_reco_binned.cxx+($OVERLAY_YEAR, $k, true, \"\", $TF)"
    run "$RE/bin_migration" "mig_plot_$k" "plot_overlay_fullsim_pair_bin_migration.cxx+($OVERLAY_YEAR, $k, true, \"\", $TF)"
    if ! $IS_TEST; then
      for st in true false; do
        run "$RE/reco_binned" "cl_fill_${st}_$k" "fill_overlay_fullsim_reco_eff_split_closure.C+($k, true, $st)"
        run "$RE/reco_binned" "cl_plot_${st}_$k" "plot_overlay_fullsim_reco_eff_split_closure.cxx+($k, true, $st)"
      done
    fi
  done
fi
# no ACLiC library may have been rebuilt after the compile phase (another session editing a header / macro mid-chain): FATAL
newer=$(find "$R" "$M" "$RE" -maxdepth 2 \( -name '*_cxx.so' -o -name '*_C.so' \) -newer "$COMPILED" 2>/dev/null | head -5)
[[ -z "$newer" ]] || { echo "ACLiC rebuilt mid-run: $newer" >> "$L/provenance.txt"; fail "ACLiC libraries rebuilt during the run (code changed mid-chain?): $newer"; }
log "DONE ($OVERLAY_KEY, year $OVERLAY_YEAR) -- logs $L"
