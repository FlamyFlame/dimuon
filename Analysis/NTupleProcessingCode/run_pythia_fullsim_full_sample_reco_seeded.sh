#!/bin/bash

# Pythia pp24-conditions fullsim FULL sample: RECO-SEEDED muon pairs with per-muon provenance
# (Muon.h RecoMuonProv + TruthMatchGen) -- the pp MC of the template-fit category / provenance
# stacks (template_fit_analysis_decisions.md TF1/TF4). Same three FULL-sample settings as
# run_pythia_fullsim_full_sample.sh (farm, "_pdf" DSIDs, "_full" suffix); see that script.
# Output: muon_pairs_pythia_fullsim_pp24_no_data_resonance_cuts_reco_seeded_full.root
#         (muon_pair_tree_sign1 = SS, sign2 = OS, split by RECO sign; + per-slice kin trees).
# Usage: ./run_pythia_fullsim_full_sample_reco_seeded.sh     (smoke: NEVENTS_MAX=2000 ...)

cd "$(dirname "$0")"

FARM_DIR="/usatlas/u/yuhanguo/usatlasdata/pythia_fullsim_full_sample/"
NEVENTS_MAX="${NEVENTS_MAX:--1}"
EXTRA_SUFFIX="${EXTRA_SUFFIX:-_full}"

if ! ls "${FARM_DIR}"Pythia_5p36TeV_pp_hQCD_DiMu_pTH*.FullSimPP24.NTUP.part*.root >/dev/null 2>&1; then
    echo "ERROR: no symlink farm in ${FARM_DIR}"; exit 1
fi

export ATLAS_LOCAL_ROOT_BASE=/cvmfs/atlas.cern.ch/repo/ATLASLocalRootBase
source $ATLAS_LOCAL_ROOT_BASE/user/atlasLocalSetup.sh --quiet
lsetup "views LCG_107a_ATLAS_2 x86_64-el9-gcc13-opt"

# xrootd reads need a grid proxy for the whole run (a mid-run expiry is now a fatal read error)
if ! openssl x509 -checkend 43200 -noout -in "${X509_USER_PROXY:-/tmp/x509up_u$(id -u)}" >/dev/null 2>&1; then
    echo "ERROR: no grid proxy valid for >= 12 h (voms-proxy-init -voms atlas -valid 96:00)"; exit 1
fi

root -b -l << EOF2
	.L PythiaAnalysisClasses.h+

	PythiaFullSimAnalysis py(0);
	py.fullsim_input_dir_override = "${FARM_DIR}";
	py.expected_ami_dsids         = {803015, 803016, 803017, 803018, 803019, 803020};
	py.extra_output_suffix        = "${EXTRA_SUFFIX}";
	py.fill_kn_trees_fullsim      = true;
	py.store_reco_seeded_pairs    = true;   // -> "_reco_seeded" output suffix
	py.fullsim_farm_via_xrootd     = true;   // NFS reads of LGD hang (18/75 farm files, 2026-10-15); needs a grid proxy
	py.nevents_max                = ${NEVENTS_MAX};
	// exceptions in an interactive heredoc are caught by TRint and the process would exit 0:
	// catch here and exit non-zero so a fatal guard (read error, AMI, HIJING-in-pp) fails the script
	try { py.Run(); } catch (const std::exception& e) { std::cerr << "FATAL: " << e.what() << std::endl; gSystem->Exit(1); }
	.q;
EOF2
