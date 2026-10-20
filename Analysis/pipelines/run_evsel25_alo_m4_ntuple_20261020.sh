#!/usr/bin/env bash
# One-off (2026-10-20), tracking doc docs/tracking/pbpb_zdc_time_cut2_window.md:
# user relaxed the Pb+Pb 2025 cut-2 t^A lower edge -0.6 -> -4 ns (side-A HG/LG ZDC time miscalibration, TEMPORARY).
#  0. back up the -0.6 ns cuts files, event-selection plots and NTuples -> pre_cut2_alo_m4_20261020/
#  A. re-derive the 2025 event selection from cut 2: cuts(25) -> cuts_alt(25), SERIALLY (two in parallel OOM this node);
#     event_level not rerun (cut 1 does not depend on cut 2). Check the files carry the (-4, 1.5, -1.5, 1.5) window.
#  B. pbpb25 NTuple rerun (nominal + trig-eff) via run_ntuple_rerun_20261013.sh, IN PARALLEL with
#  C. the 4 FCal comparisons (2025 enters them).
# Last line: ALL DONE / FATAL.
source /usatlas/u/yuhanguo/setup.sh >/dev/null 2>&1
set -uo pipefail
A=/usatlas/u/yuhanguo/workarea/dimuon_codes/Analysis
L=$A/pipelines/logs/evsel25_alo_m4_20261020; mkdir -p $L
BD=$L/build; mkdir -p $BD    # own ACLiC build dir: header change must force a rebuild
T0=$(date +%s)
log(){ echo "[$(date '+%F %T')] $*"; }
fail(){ log "FATAL: $*"; exit 1; }

compile_once(){
  root -l -b -q -e "gSystem->SetBuildDir(\"$BD\", true); int e=0; gROOT->ProcessLine(\".L $1++\", &e); gSystem->Exit(e ? 2 : 0);" \
    > $L/compile_$(basename $1 .cxx).log 2>&1 < /dev/null || fail "compile $1 (see $L)"
}
run_dl(){
  local dl=$1 name=$2 mac=$3 call=$4 t
  t=$(date +%s)
  cat > $L/$name.C <<EOF
{
  gSystem->SetBuildDir("$BD", true);
  int e = 0;
  gROOT->ProcessLine(".L $mac+", &e);
  if (e) gSystem->Exit(2);
  gROOT->ProcessLine("$call", &e);
  gSystem->Exit(e ? 3 : 0);
}
EOF
  root -l -b -q $L/$name.C > $L/$name.log 2>&1 < /dev/null &
  local pid=$!
  while kill -0 $pid 2>/dev/null; do
    if (( $(date +%s) - t > dl )); then kill $pid 2>/dev/null; fail "$name exceeded ${dl}s (hang?) - see $L/$name.log"; fi
    sleep 20
  done
  wait $pid || fail "$name rc=$? - see $L/$name.log"
  grep -qE '^Error in|terminate called|Segmentation' $L/$name.log && fail "$name: error lines in $L/$name.log"
  log "$name OK ($(( ($(date +%s)-t)/60 )) min)"
}

D25=~/usatlasdata/dimuon_data/pbpb_2025
P=/usatlas/u/yuhanguo/usatlasdata/dimuon_data/plots/single_b_analysis
B=pre_cut2_alo_m4_20261020
log "0: backups"
mkdir -p $D25/$B
cp -p $D25/event_sel_cuts_pbpb_2025.root $D25/event_sel_cuts_pbpb_2025_alt.root \
      $D25/muon_pairs_pbpb_2025_single_mu4_mindR_0_02.root $D25/muon_pairs_pbpb_2025_single_mu4_mindR_0_02_res_cut_v2.root \
      $D25/hists_cut_acceptance_pbpb_2025_single_mu4_mindR_0_02.root $D25/hists_cut_acceptance_pbpb_2025_single_mu4_mindR_0_02_res_cut_v2.root \
      $D25/$B/ || fail "backup data"
for d in $P/event_selection/pbpb_2025 $P/event_selection_alternative_banana/pbpb_2025; do
  mkdir -p $d/$B; find $d -maxdepth 1 -type f -exec cp -p {} $d/$B/ \; || fail "backup $d"
done

cd $A/plotting_codes/event_selection
log "A: cuts(25) -> cuts_alt(25)"
compile_once plot_pbpb_event_sel_cuts.cxx
run_dl 7200 cuts_25     plot_pbpb_event_sel_cuts.cxx "plot_pbpb_event_sel_cuts(25)"
run_dl 7200 cuts_alt_25 plot_pbpb_event_sel_cuts.cxx "plot_pbpb_event_sel_cuts_alt(25)"
cat > $L/chk_window.C <<EOF
#include "$A/NTupleProcessingCode/PbPbEventSelConfig.h"
void chk_window(const char* fn) {
  auto f = TFile::Open(fn); auto w = PbPbReadZdcTimeWindow(f, 25);
  gSystem->Exit((w.a_lo == -4.0 && w.a_hi == 1.5 && w.c_lo == -1.5 && w.c_hi == 1.5) ? 0 : 4);
}
EOF
for f in $D25/event_sel_cuts_pbpb_2025.root $D25/event_sel_cuts_pbpb_2025_alt.root; do
  (( $(stat -c %Y $f) > T0 )) || fail "$f not refreshed"
  root -l -b -q "$L/chk_window.C(\"$f\")" > $L/chk_window.log 2>&1 < /dev/null || fail "$f does not carry the (-4,1.5,-1.5,1.5) window"
done
log "2025 cuts files fresh, window (-4,1.5)x(-1.5,1.5)"

log "B+C: pbpb25 NTuple rerun || 4 FCal comparisons"
( cd $A/pipelines; CUTS_AFTER=$T0 ./run_ntuple_rerun_20261013.sh pbpb25 > $L/ntuple_rerun_pbpb25.log 2>&1 ) & qn=$!
compile_once plot_pbpb_fcal_comparison.cxx
pids=()
for fn in plot_pbpb_fcal_comparison plot_pbpb_fcal_comparison_alt plot_pbpb_fcal_comparison_262524 plot_pbpb_fcal_comparison_262524_alt; do
  ( run_dl 14400 $fn plot_pbpb_fcal_comparison.cxx "$fn()"
    grep -q 'png file .* has been created' $L/$fn.log || fail "$fn wrote no PNG" ) &
  pids+=($!)
done
rf=0; for p in "${pids[@]}"; do wait $p || rf=1; done
wait $qn; rn=$?
tail -1 $L/ntuple_rerun_pbpb25.log
(( rf == 0 )) || fail "an FCal comparison failed (see $L)"
(( rn == 0 )) || fail "pbpb25 NTuple rerun rc=$rn"
log "ALL DONE"
