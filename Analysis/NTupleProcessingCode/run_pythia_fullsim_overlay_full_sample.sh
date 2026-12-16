#!/bin/bash
# Pythia8 HIJING overlay, Pb+Pb 2024 conditions, FULL production (e8599 nPDF, 4 isospin beams).
# docs/tracking/hijing_overlay_pbpb24_full_sample_ntp_qa.md
#
# INPUT IS DYNAMIC: the reader chains every dataset recorded in
#   ~/usatlasdata/pythia_fullsim_hijing_overlay_full_sample/merging-record.txt
# (farmed to LGD + entries verified by SkimCode/scripts/overlay_full_bookkeeping.py lgd) for the configs
# of the chosen CONFIG SET -- rerun this script to pick up whatever has been farmed since.
#   SET = b0to12 : 5 vertex z x b {0-5, 5-9, 9-12} fm
#   SET = b0to12p: 5 vertex z x b {0-5, 5-9, 9-12, > 12} fm (D25, uniform 1/4; production from the next frozen-record rerun)
#   SET = b12p   : 5 vertex z x b > 12 fm alone (QA; only the REGENERATED 12+ is read, b = 0 tids throw)
# Weight = sigma*eps(e8599) * r_iso * (1/n_b) / N(beam, slice, b) * w_z  (uniform b weights, n_b = b intervals of the
# set: 3 for b0to12, 4 for b0to12p (D25), 1 for b12p -- pbpb_overlay_full_efficiencies.md D1, 2026-11-12; w_z = Gaussian vertex-z weight per (beam, slice, b)).
# Reads the LGD farm over xrootd (needs a valid grid proxy).
#
# Usage: ./run_pythia_fullsim_overlay_full_sample.sh MODE SET [KIN]
#   MODE = pair | single_muon | mc_trig_single_muon_mupt4 | mc_trig_pair | reco_seeded
#          pair                      : truth-seeded pair trees (no data resonance cuts) + event_tree
#                                      (reco eff, bin migration, detector response: RDF overlay class)
#          single_muon               : truth-gated single-muon tree (reco efficiency)
#          mc_trig_single_muon_mupt4 : reco-gated single-muon MC-trigger tree, reco good-muon pT >= 4.0
#                                      (MC trig eff Step 1 from 4 GeV; mu4_fine_q_eta_no_dr_scale.md D15/D37)
#          mc_trig_pair              : truth-seeded pair trees WITH the MC trigger decisions (store_mc_trigger),
#                                      nominal 4.5 GeV reco threshold -- MC trig eff Steps 2-4 (D37/D39). Mirrors
#                                      the test-sample run_pythia_fullsim_overlay_mc_trig.sh and the pp24
#                                      run_pythia_fullsim_mc_trig_full_sample.sh (flags only, no new cut).
#          reco_seeded               : RECO-seeded pairs with per-muon provenance (store_reco_seeded_pairs) for
#                                      the template-fit category stacks (D39). Mirrors the test-sample
#                                      run_pythia_fullsim_overlay_reco_seeded.sh and the pp24
#                                      run_pythia_fullsim_full_sample_reco_seeded.sh (flags only).
#   Output stems (PythiaAlgCoreT OutputTreePathHook: cuts + trig + _cfgset_<SET> + _kin<k> + [_mupt4] + extra):
#     pair -> ..._no_data_resonance_cuts_cfgset_<SET>_kin<k>.root
#     single_muon -> ..._cfgset_<SET>_kin<k>_single_muon.root
#     mc_trig_single_muon_mupt4 -> ..._mc_trig_cfgset_<SET>_kin<k>_mupt4_single_muon.root
#     mc_trig_pair -> ..._mc_trig_cfgset_<SET>_kin<k>.root
#     reco_seeded -> ..._reco_seeded_cfgset_<SET>_kin<k>.root
#   Production chains read config set b0to12p (D25, since 2026-12-16) (FullSimOverlayProductionConfigSet), hadded over the six slices
#   by hadd_pythia_fullsim_overlay_full_sample.sh MODE SET.
#   KIN  = pT-hat slice index 0-5 (optional; output suffix _kin<k>, hadd the six afterwards)
# Env: OVERLAY_FARM_RECORD (farm record basename, default the live merging-record.txt; a frozen copy fixes the input),
#      NEVENTS_MAX (default -1 = all; smoke tests only -- truncated runs are NOT normalized correctly
#      for an absolute cross-section), OUT_SUFFIX (extra output suffix, default empty),
#      NTP_LOAD (ROOT load line; default ACLiC ".L PythiaAnalysisClasses.h+"; Condor jobs load the snapshot's
#      PREBUILT library instead -- concurrent ACLiC recompiles in parallel jobs corrupt the .so, 2026-11-09),
#      ALLOW_MISSING_SLICES (default FALSE = production: a missing (beam, slice) throws. true = the QA setting for a
#      production still in progress -- a (beam, slice) with nothing farmed is SKIPPED, which biases every sigma-weighted
#      sum/average; the output's meta_tree_out carries allow_missing_slices and the hadd script refuses such slices).
# AMI: expected_ami_dsids is deliberately NOT set -- the default (PythiaEvgenDsids(nPDF) = 802758-802781, e8599) is the
#      full production's evgen, derived from isTestSample=false; never copy the test sample's e8613 list here.

cd "$(dirname "$0")"
MODE="$1"; SET="$2"; KIN="${3:--1}"
NEVENTS_MAX="${NEVENTS_MAX:--1}"
OUT_SUFFIX="${OUT_SUFFIX:-}"
ALLOW_MISSING_SLICES="${ALLOW_MISSING_SLICES:-false}"
case "$ALLOW_MISSING_SLICES" in true|false) ;; *) echo "ALLOW_MISSING_SLICES must be true or false"; exit 1 ;; esac
case "$MODE" in
  pair)                      FLAGS="" ;;
  single_muon)               FLAGS="py.output_single_muon_tree = true; py.extra_output_suffix = \"_single_muon${OUT_SUFFIX}\";" ;;
  mc_trig_single_muon_mupt4) FLAGS="py.store_mc_trigger = true; py.output_single_muon_tree = true; py.fullsim_reco_mu_pt_min = 4.0; py.extra_output_suffix = \"_single_muon${OUT_SUFFIX}\";" ;;
  mc_trig_pair)              FLAGS="py.store_mc_trigger = true; py.extra_output_suffix = \"${OUT_SUFFIX}\";" ;;
  reco_seeded)               FLAGS="py.store_reco_seeded_pairs = true; py.extra_output_suffix = \"${OUT_SUFFIX}\";" ;;
  *) echo "usage: $0 pair|single_muon|mc_trig_single_muon_mupt4|mc_trig_pair|reco_seeded b0to12|b0to12p|b12p [kin]"; exit 1 ;;
esac
[ "$MODE" = pair ] && FLAGS="py.extra_output_suffix = \"${OUT_SUFFIX}\";"
case "$SET" in b0to12|b0to12p|b12p) ;; *) echo "SET must be b0to12, b0to12p or b12p"; exit 1 ;; esac

export ATLAS_LOCAL_ROOT_BASE=/cvmfs/atlas.cern.ch/repo/ATLASLocalRootBase
source $ATLAS_LOCAL_ROOT_BASE/user/atlasLocalSetup.sh --quiet
lsetup "views LCG_107a_ATLAS_2 x86_64-el9-gcc13-opt"

root -b -l << EOF
	${NTP_LOAD:-.L PythiaAnalysisClasses.h+}

	PythiaFullSimOverlayAnalysis py(FullSimSampleType::hijing);
	py.isTestSample            = false;   // FULL production: 4 isospin beams, e8599 nPDF AMI (ami_info_nPDF/)
	py.overlay_pbpb_year       = 24;
	py.overlay_config_set      = "${SET}";
	py.overlay_farm_record     = "${OVERLAY_FARM_RECORD:-merging-record.txt}";
	py.fullsim_only_kin        = ${KIN};
	py.fullsim_farm_via_xrootd = true;
	// false (default) = production; true = QA of an incomplete production (unfarmed (beam, slice) skipped; stamped, hadd refuses)
	py.allow_missing_slices    = ${ALLOW_MISSING_SLICES};
	py.fill_kn_trees_fullsim   = true;
	py.nevents_max             = ${NEVENTS_MAX};
	${FLAGS}
	py.Run();
	.q;
EOF
