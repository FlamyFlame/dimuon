#!/bin/bash
# Merge the six per-pT-hat-slice outputs (_kin0.._kin5) of ONE (MODE, SET) of the HIJING-overlay Pb+Pb-2024
# FULL production (run_pythia_fullsim_overlay_full_sample.sh / submit_..._condor.sh) into the file the analysis
# chains read (FullSimOverlayNtpFile in MuonObjectsParamsAndHelpers/FullSimSampleType.h; shell twin
# pipelines/fullsim_sample_layout.sh). docs/tracking/hijing_overlay_pbpb24_full_sample_ntp_qa.md.
#
# Why a plain hadd is exact: each slice job normalizes its own events (weight = sigma*eps / N(beam, slice over
# the set) * r_iso * w_z, per (beam, slice)), so the slices are disjoint and additive.
#
# Usage: ./hadd_pythia_fullsim_overlay_full_sample.sh MODE SET
#   MODE = pair | single_muon | mc_trig_single_muon_mupt4 | mc_trig_pair | reco_seeded ;  SET = b0to12 | b12p
#   Merges BOTH the tree file (muon_pairs_*) and the ntuple-processing histogram file (hists_pythia_ntuple_processing_*).
#   Refuses (exit 1) unless all six slice files exist and are non-empty -- a missing slice would silently drop a
#   pT-hat slice from every sigma-weighted average. The previous merged file, if any, is moved to
#   <sample>/backup/<name>.bak_<stamp>.root first (never deleted).
# Env: OUT_SUFFIX (the extra output suffix the slice jobs were run with, default empty), DRY_RUN=1 (print only).
set -euo pipefail
MODE="${1:-}"; SET="${2:-}"
OUT_SUFFIX="${OUT_SUFFIX:-}"
SAMPLE_DIR=/usatlas/u/yuhanguo/usatlasdata/pythia_fullsim_hijing_overlay_full_sample/
STEM=hijing_overlay_pbpb24_no_data_resonance_cuts   # FullSimSampleLabel(hijing, 24) + cut token

case "$SET" in b0to12|b12p) ;; *) echo "usage: $0 MODE b0to12|b12p"; exit 1 ;; esac
# trig = token before _cfgset_ ; post = token(s) after _kin<k> (FullsimAutoSuffix order: cfgset, kin, mupt4; then extra)
case "$MODE" in
  pair)                      TRIG="";              POST="${OUT_SUFFIX}" ;;
  single_muon)               TRIG="";              POST="_single_muon${OUT_SUFFIX}" ;;
  mc_trig_single_muon_mupt4) TRIG="_mc_trig";      POST="_mupt4_single_muon${OUT_SUFFIX}" ;;
  mc_trig_pair)              TRIG="_mc_trig";      POST="${OUT_SUFFIX}" ;;
  reco_seeded)               TRIG="_reco_seeded";  POST="${OUT_SUFFIX}" ;;
  *) echo "usage: $0 pair|single_muon|mc_trig_single_muon_mupt4|mc_trig_pair|reco_seeded b0to12|b12p"; exit 1 ;;
esac

stamp="$(date +%Y%m%d_%H%M%S)"
for prefix in muon_pairs_pythia_fullsim hists_pythia_ntuple_processing_fullsim; do
  base="${SAMPLE_DIR}${prefix}_${STEM}${TRIG}_cfgset_${SET}"
  out="${base}${POST}.root"
  ins=()
  for k in 0 1 2 3 4 5; do
    f="${base}_kin${k}${POST}.root"
    [[ -s "$f" ]] || { echo "ERROR: missing/empty slice file $f -- refusing to merge (would drop slice ${k})"; exit 1; }
    ins+=("$f")
  done
  echo "hadd -> ${out}"; printf '   %s\n' "${ins[@]}"
  [[ "${DRY_RUN:-0}" == 1 ]] && continue
  if [[ -e "$out" ]]; then
    mkdir -p "${SAMPLE_DIR}backup"
    bak="${SAMPLE_DIR}backup/$(basename "${out%.root}").bak_${stamp}.root"
    mv "$out" "$bak"; echo "   previous merged file -> $bak"
  fi
  hadd -f "$out" "${ins[@]}" || { echo "ERROR: hadd failed for $out"; exit 1; }
  [[ -s "$out" ]] || { echo "ERROR: empty merged file $out"; exit 1; }
done
echo "HADD_DONE ${MODE} ${SET}"
