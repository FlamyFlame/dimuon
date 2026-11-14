#!/usr/bin/env bash
# TF10 Step 7 (template_fit_analysis_decisions.md §4c): Pb+Pb 2024 template-fit passes for the
# single-muon-only-event mixed-event combinatoric template + the data comparison, both WPs.
#   mode = data  -> data template pass (_no_res_cut input; output ..._template_fit[ _medium_wp ])
#   mode = mixed -> mixed pairs from ScrambGen::RunSingleMuOnly (output ..._template_fit_mixed_event_single_mu_only)
# Usage: run_template_fit_mixed_single_mu_only_pbpb24.sh <data|mixed> <tight|medium>
set -Eeuo pipefail
set +e; set +u
source ~/setup.sh
setup_status=$?
set -e; set -u
if [[ ${setup_status} -ne 0 ]]; then echo "Environment setup failed."; exit ${setup_status}; fi
MODE=${1:?mode data|mixed}; WP=${2:?wp tight|medium}
case "$MODE" in data) MIX=false;; mixed) MIX=true;; *) echo "bad mode $MODE" >&2; exit 2;; esac
case "$WP" in tight) TIGHT=true;; medium) TIGHT=false;; *) echo "bad wp $WP" >&2; exit 2;; esac
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "${SCRIPT_DIR}"
root -l -b <<ROOTEOF
.L RDFBasedHistFillingPbPb.cxx+
RDFBasedHistFillingPbPb pbpb(24);
pbpb.trigger_mode = 1;
pbpb.mu4_nominal_pbpb_NO_trig_calc = true;
pbpb.mindR_trig = 0.02;
pbpb.isTight = ${TIGHT};
pbpb.low_mass_template_calc = true;
pbpb.mixed_event_template = ${MIX};
pbpb.mixed_event_single_mu_only = ${MIX};
pbpb.output_generic_hists = false;
try { pbpb.Run(); } catch (std::exception& e) { std::cout << "FATAL " << e.what() << std::endl; gSystem->Exit(1); }
gSystem->Exit(0);
ROOTEOF
echo "[RUN] pbpb24 template pass mode=${MODE} wp=${WP} done"
