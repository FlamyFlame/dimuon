#!/bin/bash
# pp24 JET-TRIGGERED sample NTuple processing, one input part, one pass
# (docs/tracking/pp24_jettrig_mu4_dr_data_check.md D1). Called by pipelines/pipeline_pp_jettrig_trig_eff.sh.
#
# Usage: ./run_pp_24_jettrig.sh <part> <pass> [nevents_max]
#   pass = tp       pairs, trigger_mode 1 (mu4 tag-and-probe, method 2)   -> muon_pairs_pp_2024_jettrig_partN_single_mu4_...
#          pairs    pairs, trigger_mode 0 (no trigger requirement, eps_dR) -> muon_pairs_pp_2024_jettrig_partN_notrig_...
#          singles  single-muon tree, trigger_mode 0 (direct mu4, method 1) -> single_muon_trees_pp_2024_jettrig_partN_notrig_...
# Env JETTRIG_DIR (dev/stand-in tests only) is read by the C++ (Utilities/PPJetTrigConfig.h).
# The ROOT environment must already be set up (the pipeline sources ~/setup.sh).
set -euo pipefail
part="$1"; pass="$2"; nmax="${3:-0}"
case "$pass" in
  tp)      mode=1; single=false ;;
  pairs)   mode=0; single=false ;;
  singles) mode=0; single=true  ;;
  *) echo "run_pp_24_jettrig.sh: unknown pass '$pass' (tp | pairs | singles)" >&2; exit 2 ;;
esac
cd "$(dirname "${BASH_SOURCE[0]}")"
# `root -b -l` reading the heredoc (NOT -q: that quits before stdin). Exits 4 on a C++ exception; a compile error does NOT
# change the exit code, so the pipeline validates the OUTPUT files (fresh, required trees non-empty), never this rc alone.
root -b -l <<EOF
.L DataAnalysisClasses.h
PPAnalysis pp_24(24, ${part});
pp_24.jettrig_sample = true;
pp_24.trigger_mode = ${mode};
pp_24.output_single_muon_tree = ${single};
pp_24.nevents_max = ${nmax};
try { pp_24.Run(); } catch (const std::exception& e) { std::cerr << "FATAL: " << e.what() << std::endl; gSystem->Exit(4); }
gSystem->Exit(0);
EOF
