#!/bin/bash
# Pythia8 HIJING overlay, Pb+Pb 2024 conditions, FULL production (e8599 nPDF, 4 isospin beams).
# docs/tracking/hijing_overlay_pbpb24_full_sample_ntp_qa.md
#
# INPUT IS DYNAMIC: the reader chains every dataset recorded in
#   ~/usatlasdata/pythia_fullsim_hijing_overlay_full_sample/merging-record.txt
# (farmed to LGD + entries verified by SkimCode/scripts/overlay_full_bookkeeping.py lgd) for the configs
# of the chosen CONFIG SET -- rerun this script to pick up whatever has been farmed since.
#   SET = b0to12 : 5 vertex z x b {0-5, 5-9, 9-12} fm
#   SET = b12p   : 5 vertex z x "12+" (generated with b = 0 fm; never combine with b0to12)
# Weight = sigma*eps(e8599) * r_iso / N(beam, slice over the set) * w_z (Gaussian vertex-z weight).
# Reads the LGD farm over xrootd (needs a valid grid proxy).
#
# Usage: ./run_pythia_fullsim_overlay_full_sample.sh MODE SET [KIN]
#   MODE = pair | single_muon | mc_trig_single_muon_mupt4
#          pair                      : truth-seeded pair trees (no data resonance cuts) + event_tree
#          single_muon               : truth-gated single-muon tree (reco efficiency)
#          mc_trig_single_muon_mupt4 : reco-gated single-muon MC-trigger tree, reco good-muon pT >= 4.0
#                                      (mu4 turn-on from 4 GeV; mu4_fine_q_eta_no_dr_scale.md D15)
#   KIN  = pT-hat slice index 0-5 (optional; output suffix _kin<k>, hadd the six afterwards)
# Env: NEVENTS_MAX (default -1 = all; smoke tests only -- truncated runs are NOT normalized correctly
#      for an absolute cross-section), OUT_SUFFIX (extra output suffix, default empty),
#      NTP_LOAD (ROOT load line; default ACLiC ".L PythiaAnalysisClasses.h+"; Condor jobs load the snapshot's
#      PREBUILT library instead -- concurrent ACLiC recompiles in parallel jobs corrupt the .so, 2026-11-09).

cd "$(dirname "$0")"
MODE="$1"; SET="$2"; KIN="${3:--1}"
NEVENTS_MAX="${NEVENTS_MAX:--1}"
OUT_SUFFIX="${OUT_SUFFIX:-}"
case "$MODE" in
  pair)                      FLAGS="" ;;
  single_muon)               FLAGS="py.output_single_muon_tree = true; py.extra_output_suffix = \"_single_muon${OUT_SUFFIX}\";" ;;
  mc_trig_single_muon_mupt4) FLAGS="py.store_mc_trigger = true; py.output_single_muon_tree = true; py.fullsim_reco_mu_pt_min = 4.0; py.extra_output_suffix = \"_single_muon${OUT_SUFFIX}\";" ;;
  *) echo "usage: $0 pair|single_muon|mc_trig_single_muon_mupt4 b0to12|b12p [kin]"; exit 1 ;;
esac
[ "$MODE" = pair ] && FLAGS="py.extra_output_suffix = \"${OUT_SUFFIX}\";"
case "$SET" in b0to12|b12p) ;; *) echo "SET must be b0to12 or b12p"; exit 1 ;; esac

export ATLAS_LOCAL_ROOT_BASE=/cvmfs/atlas.cern.ch/repo/ATLASLocalRootBase
source $ATLAS_LOCAL_ROOT_BASE/user/atlasLocalSetup.sh --quiet
lsetup "views LCG_107a_ATLAS_2 x86_64-el9-gcc13-opt"

root -b -l << EOF
	${NTP_LOAD:-.L PythiaAnalysisClasses.h+}

	PythiaFullSimOverlayAnalysis py(FullSimSampleType::hijing);
	py.isTestSample            = false;   // FULL production: 4 isospin beams, e8599 nPDF AMI (ami_info_nPDF/)
	py.overlay_pbpb_year       = 24;
	py.overlay_config_set      = "${SET}";
	py.fullsim_only_kin        = ${KIN};
	py.fullsim_farm_via_xrootd = true;
	// QA run on a production still in progress: a (beam, slice) with nothing farmed yet is skipped.
	py.allow_missing_slices    = true;
	py.fill_kn_trees_fullsim   = true;
	py.nevents_max             = ${NEVENTS_MAX};
	${FLAGS}
	py.Run();
	.q;
EOF
