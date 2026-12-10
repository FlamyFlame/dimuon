#!/bin/bash
# pp24 JET-TRIGGERED dimuon skim (TRIGRATES_RUNMODE=pp2024jet): event filter = OR of jet-only chains, >= 2 offline
# muons; muon chain decisions + matching as in the nominal pp2024 skim.
# Tracking doc: Analysis/docs/tracking/pp24_jet_triggered_dimuon_skim.md
# Usage (from SkimCode/run_24pp, after `source ../setup_25.sh && lsetup panda`):  bash grid_sub_jettrig.sh <part> [<part> ...]
# outDS contains "pp2024jet" -> grid_monitor maps it to pp_2024_jettrig/data_pp24jet_partN.root (never pp_2024/).
VER=v2
for part in "$@"; do
  pathena --trf "TRIGRATES_RUNMODE=pp2024jet athena.py TrigRates_CA.py --filesInput=%IN --evtMax=-1" \
          --inDsTxt InDstxt_PP2024jet_part${part}.txt \
          --outDS user.yuhang.TrigRates.dimuon.pp2024jetdata.Dec2026.${VER}.part${part}. \
          --mergeOutput \
          --nGBPerJob MAX \
          --extFile physics_ppref2024_all_good.xml \
          --extOutFile myfile.root \
          --excludeFile=clean.sh \
          --excludeFile=vim_backup
done
