#!/usr/bin/env bash
# Fill crossx histograms for pp24 with trigger_mode=3 (2mu4), one process per pair-reco-efficiency version
# (docs/tracking/pp_crossx_propagation_202611.md): norw -> unsuffixed output (R_AA input, D2), rw_smooth / rw_interp / rw_pspline -> _<version>.
# Usage: ./run_crossx_hist_filling_pp24.sh [version ...]   (default: norw rw_smooth rw_interp rw_pspline)

set -Eeuo pipefail

set +e
set +u
source ~/setup.sh
setup_status=$?
set -e
set -u

if [[ ${setup_status} -ne 0 ]]; then
  echo "Environment setup failed (source ~/setup.sh)."
  exit ${setup_status}
fi

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
cd "${SCRIPT_DIR}"

VERSIONS=("$@"); [[ ${#VERSIONS[@]} -gt 0 ]] || VERSIONS=(norw rw_smooth rw_interp rw_pspline)
OUT_BASE=/usatlas/u/yuhanguo/usatlasdata/dimuon_data/pp_2024/histograms_real_pairs_pp_2024_2mu4_nominal

for v in "${VERSIONS[@]}"; do
  case "$v" in
    norw)                rw="" ;;
    rw_smooth|rw_interp|rw_pspline) rw="$v" ;;
    *) echo "unknown version '$v' (norw | rw_smooth | rw_interp | rw_pspline)" >&2; exit 2 ;;
  esac
  echo "[RUN] FillHistogramsCrossx pp24, trigger_mode=3 (2mu4), pair reco eff version ${v}"
  stamp="$(mktemp)"
  root -l -b <<EOF
.L RDFBasedHistFillingPP.cxx+
RDFBasedHistFillingPP pp(24);
pp.trigger_mode = 3;
pp.output_generic_hists = true;
pp.output_gapcut_hists = true;
pp.pair_reco_eff_rw = "${rw}";
pp.Run();
gSystem->Exit(0);
EOF
  out="${OUT_BASE}${rw:+_$rw}.root"
  # ROOT exits 0 even after a swallowed exception: require a fresh output
  [[ "$out" -nt "$stamp" ]] || { rm -f "$stamp"; echo "[ERROR] ${out} was not refreshed" >&2; exit 3; }
  rm -f "$stamp"
  # the output is RECREATEd before the inputs load: require the post-event-loop version stamp and a filled crossx histogram
  root -l -b >/dev/null 2>&1 <<EOF || { echo "[ERROR] ${out} is incomplete (the fill threw)" >&2; exit 4; }
TFile* f = TFile::Open("${out}", "READ");
if (!f || f->IsZombie()) gSystem->Exit(2);
TNamed* t = (TNamed*)f->Get("pair_reco_eff_version");
if (!t || TString(t->GetTitle()) != "${v}") gSystem->Exit(3);
TH1* h = (TH1*)f->Get("h2d_crossx_pair_pt_pair_eta_binned_w_signal_cuts");
if (!h || h->GetEntries() <= 0) gSystem->Exit(4);
gSystem->Exit(0);
EOF
  ls -lh "$out"
done
