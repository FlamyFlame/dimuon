#!/bin/bash

# Run Pythia fullsim HIJING overlay: RECO-SEEDED muon pairs with per-muon provenance
# (real_pythia / real_hijing / hadronic / fake; Muon.h RecoMuonProv) for the background-
# provenance stack (user decision 2026-10-15, D1). See PythiaAlgCoreT.h store_reco_seeded_pairs.
# Output: muon_pairs_pythia_fullsim_hijing_overlay_pbpb<yy>_no_data_resonance_cuts_reco_seeded.root
#         (muon_pair_tree_sign1 = SS, sign2 = OS, split by RECO sign; + per-slice kin trees).
# Usage: OVERLAY_YEAR=23 ./run_pythia_fullsim_overlay_reco_seeded.sh

cd "$(dirname "$0")"

export ATLAS_LOCAL_ROOT_BASE=/cvmfs/atlas.cern.ch/repo/ATLASLocalRootBase
source $ATLAS_LOCAL_ROOT_BASE/user/atlasLocalSetup.sh --quiet
lsetup "views LCG_107a_ATLAS_2 x86_64-el9-gcc13-opt"

: "${OVERLAY_YEAR:=24}"
# ALLOW_MISSING_SLICES=true: DIAGNOSTIC ONLY -- skip an absent pT-hat slice instead of throwing (every
# sigma-weighted sum/average is then BIASED). Default false. Used 2026-10-16 for the pbpb24 test sample
# while pTH40_70 was stuck on the grid (hijing_overlay_pbpb24_test_6slices.md D-urgent).
: "${ALLOW_MISSING_SLICES:=false}"

root -b -l << EOF
	.L PythiaAnalysisClasses.h+

	PythiaFullSimOverlayAnalysis py(FullSimSampleType::hijing);
	// TEST sample: reads the overlay test sample AND uses the pp beam only (only beam produced).
	// ONE switch -- it also selects the input dir. See FullSimSampleType.h.
	py.isTestSample = true;
	// HIJING-overlay conditions year: 24 (default) = pythia_fullsim_hijing_overlay_test_sample/
	// (pbpb24, r17913, 6 slices), 23 = ..._pbpb23/ (r17618). Env OVERLAY_YEAR; drives dir AND label.
	py.overlay_pbpb_year = ${OVERLAY_YEAR};
	py.allow_missing_slices = ${ALLOW_MISSING_SLICES};
	// AMI PROVENANCE: the overlay is built on the pp-beam evgen DSIDs. AMI files are keyed by
	// beam+slice only, so declare them; InitInputFullsim throws if another production is read.
	py.expected_ami_dsids = {802776, 802777, 802778, 802779, 802780, 802781};
	py.fill_kn_trees_fullsim = true;
	py.store_reco_seeded_pairs = true;   // -> "_reco_seeded" output suffix
	py.Run();

	.q;

EOF
