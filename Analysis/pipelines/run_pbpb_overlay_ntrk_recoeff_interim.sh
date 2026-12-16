#!/bin/bash
# INTERIM (2026-12-07): replaced by the recoeff stage of run_pbpb_overlay_mc_efficiencies.sh once that driver is switched to the N_trk loop
# (another session holds uncommitted edits to the driver). docs/tracking/pbpb_reco_eff_ntrk_binning.md.
# Standalone N_trk-binned Pb+Pb reco-eff production (docs/tracking/pbpb_reco_eff_ntrk_binning.md step 4c): the driver
# run_pbpb_overlay_mc_efficiencies.sh recoeff stage, per N_trk class, with OVERLAY_EVGEO_WEIGHT = PbPbRecoEffNtrk::kWeightsTag.
# (The driver itself is updated once the sibling session's uncommitted edits to it are committed.)
# Phases: data (rw target 23-26 + combine; SKIP_DATA=1 to reuse) -> compile -> per class (3 classes in parallel): migration, truth-binned,
# reco-binned, SF_2024 cells + with_sf reco-binned (crossx input), plots, strict + split closures. Ends with a DONE / FATAL line.
set -u
A=/usatlas/u/yuhanguo/workarea/dimuon_codes/Analysis; RE=$A/plotting_codes/reco_effcy
L=$A/pipelines/logs_pbpb_overlay_eff/$(date +%Y%m%d_%H%M%S)_ntrk_recoeff; mkdir -p $L
ts(){ date "+%F %T"; }; log(){ echo "[$(ts)] $*"; }; fail(){ echo "[$(ts)] FATAL: $*"; exit 1; }
exec 9>"$A/pipelines/.pbpb_overlay_eff.lock"; flock -n 9 || fail "driver lock held"
set +u; source /usatlas/u/yuhanguo/setup.sh >/dev/null 2>&1; set -u
TAG=$(cd $A/MuonObjectsParamsAndHelpers && root -l -b -q -e '#include "PbPbRecoEffNtrkBins.h"' -e 'std::cout<<"TAG="<<PbPbRecoEffNtrk::kWeightsTag<<" NB="<<PbPbRecoEffNtrk::NBins()<<std::endl;' 2>&1 | grep '^TAG=' || true)
WT=$(echo "$TAG" | sed -n 's/^TAG=\([^ ]*\) .*/\1/p'); NB=$(echo "$TAG" | sed -n 's/.* NB=//p')
[[ -n "$WT" && -n "$NB" ]] || fail "cannot resolve kWeightsTag / NBins"
{ echo "HEAD $(git -C $A rev-parse HEAD)"; git -C $A status --porcelain -- plotting_codes/reco_effcy MuonObjectsParamsAndHelpers; echo "weights $WT, classes $NB"; } > $L/provenance.txt
export OVERLAY_EVGEO_WEIGHT=$WT
log "logs $L, weights $WT, $NB N_trk classes"
run(){ local d=$1 tag=$2; shift 2
  ( cd "$d" && root -l -b -q "$@" ) > "$L/$tag.log" 2>&1; local rc=$?
  local e; e=$(grep -c -E 'xception|[^_]error:|Error in <|terminate called|what\(\)|\*\*\* Break \*\*\*' "$L/$tag.log")
  [[ $rc == 0 && $e == 0 ]] || { echo "[$(ts)] FAIL $tag (rc=$rc, $e error lines)" | tee -a $L/FAILED; return 1; }
  log "  ok $tag"; }
# 1. data rw target (crossx mode; trigger weights = current crossx default)
if [[ "${SKIP_DATA:-0}" != 1 ]]; then
  for y in 23 24 25 26; do run $RE/reco_binned data_$y "fill_pbpb_data_pair_eta_smoothness.C+($y,true)" || fail "data $y"; done
  run $RE/reco_binned data_combine -e '.L fill_pbpb_data_pair_eta_smoothness.C+' -e 'combine_pbpb_data_pair_eta_smoothness(true)' || fail "combine"
fi
# 2. compile once
for m in bin_migration/fill_overlay_fullsim_pair_bin_migration.C build_overlay_fullsim_pair_reco_eff.C plot_overlay_fullsim_pair_reco_eff.cxx \
         reco_binned/build_overlay_fullsim_pair_reco_eff_reco_binned.C reco_binned/plot_overlay_fullsim_pair_reco_eff_reco_binned.cxx \
         bin_migration/plot_overlay_fullsim_pair_bin_migration.cxx reco_binned/fill_overlay_fullsim_reco_eff_split_closure.C \
         reco_binned/plot_overlay_fullsim_reco_eff_split_closure.cxx reco_binned/fill_overlay_fullsim_pair_reco_sf_cells.C; do
  run $RE/$(dirname $m) compile_$(basename $m) -e ".L $(basename $m)+" || fail "compile $m"; done
touch $L/.compiled
# 3. per class
one(){ local k=$1
  run $RE/bin_migration mig_fill_$k "fill_overlay_fullsim_pair_bin_migration.C+(24, $k, \"\", \"\", false, \"ntrk\")" || return 1
  run $RE truth_build_$k "build_overlay_fullsim_pair_reco_eff.C+(24, $k, \"\", \"\", false, \"ntrk\")" || return 1
  run $RE truth_plot_$k "plot_overlay_fullsim_pair_reco_eff.cxx+(24, $k, true, \"\", false, \"ntrk\")" || return 1
  run $RE/reco_binned rb_build_$k "build_overlay_fullsim_pair_reco_eff_reco_binned.C+(24, $k, \"\", \"\", false, false, \"ntrk\")" || return 1
  # SF_2024 product = the one the Pb+Pb crossx reads (RDFBasedHistFillingPbPb.cxx; crossx_raa_propagation_20261210.md step 1; in this
  # script since 2026-12-16, was a scratch script): SF cells from the NTP pair tree, then the with_sf reco-binned build
  run $RE/reco_binned sf_fill_$k "fill_overlay_fullsim_pair_reco_sf_cells.C+(24, $k, \"ntrk\")" || return 1
  run $RE/reco_binned sf_build_$k "build_overlay_fullsim_pair_reco_eff_reco_binned.C+(24, $k, \"\", \"\", false, true, \"ntrk\")" || return 1
  run $RE/reco_binned rb_plot_$k "plot_overlay_fullsim_pair_reco_eff_reco_binned.cxx+(24, $k, true, \"\", false, \"ntrk\")" || return 1
  run $RE/bin_migration mig_plot_$k "plot_overlay_fullsim_pair_bin_migration.cxx+(24, $k, true, \"\", false, \"ntrk\")" || return 1
  for st in true false; do
    run $RE/reco_binned cl_fill_${st}_$k "fill_overlay_fullsim_reco_eff_split_closure.C+($k, true, $st, true, \"\", \"\", -1, \"\", \"ntrk\")" || return 1
    run $RE/reco_binned cl_plot_${st}_$k "plot_overlay_fullsim_reco_eff_split_closure.cxx+($k, true, $st, true, \"\", \"ntrk\")" || return 1
  done; }
K=$(seq 0 $((NB-1)))
for grp in "0 3 6 9" "1 4 7" "2 5 8"; do ( for k in $grp; do one $k || exit 1; done ) & done
wait
[[ -e $L/FAILED ]] && fail "see $L/FAILED"
newer=$(find $RE -maxdepth 2 \( -name '*_cxx.so' -o -name '*_C.so' \) -newer $L/.compiled | head -3)
[[ -z "$newer" ]] || fail "ACLiC rebuilt mid-run: $newer"
log "DONE -- logs $L"
