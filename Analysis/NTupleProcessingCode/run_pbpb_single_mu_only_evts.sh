#!/bin/bash
# Single-muon trees from SINGLE-MUON-ONLY Pb+Pb events (template_fit_analysis_decisions.md TF10 §4c):
# input of the data-driven mixed-event combinatoric template. Year-independent.
# Usage: run_pbpb_single_mu_only_evts.sh <run_year 23|24|25|26> <require_tight 0|1> <file_batch (1-based)>
# NOTE: no `set -e` -- atlasLocalSetup.sh returns non-zero and would abort the job (2026-11-13).
run_year=$1; tight=$2; file_batch=$3
case "$run_year" in 23|24|25|26) ;; *) echo "bad run_year '$run_year'" >&2; exit 2;; esac
case "$tight"    in 0|1) ;;         *) echo "bad require_tight '$tight'" >&2; exit 2;; esac
[[ "$file_batch" =~ ^[1-9][0-9]*$ ]] || { echo "bad file_batch '$file_batch'" >&2; exit 2; }
[ "$tight" = 1 ] && TIGHT=true || TIGHT=false

cd /usatlas/u/yuhanguo/workarea/dimuon_codes/Analysis/NTupleProcessingCode

export ATLAS_LOCAL_ROOT_BASE=/cvmfs/atlas.cern.ch/repo/ATLASLocalRootBase
source $ATLAS_LOCAL_ROOT_BASE/user/atlasLocalSetup.sh
lsetup "views LCG_107a_ATLAS_2 x86_64-el9-gcc13-opt"

root -b -l << EOF2
	.L DataAnalysisClasses.h

	PbPbAnalysis pbpb (${run_year}, ${file_batch});
	pbpb.output_single_muon_tree     = true;
	pbpb.pbpb_run3_mu4_force_nominal = true;
	pbpb.single_muon_only_events     = true;
	pbpb.requireTight                = ${TIGHT};
	pbpb.Run();

	.q;
EOF2
rc=$?
echo "root exit code: $rc"
exit $rc
