#!/usr/bin/env bash
set -Eeuo pipefail
# =============================================================================================
# pp24 JET-TRIGGERED sample: trigger-efficiency DATA CHECK, end to end, one command
# (docs/tracking/pp24_jettrig_mu4_dr_data_check.md). No crossx: this sample is not used for the cross section.
#
#   Stage 1  NTuple processing, per input part, three passes (run in parallel, local):
#              tp      pairs, trigger_mode 1  -> mu4 tag-and-probe (method 2)
#              pairs   pairs, trigger_mode 0  -> eps_dR (no trigger requirement)
#              singles single-muon tree, mode 0 -> direct mu4 efficiency (method 1, prescale-weighted)
#   Stage 2  hadd the parts per pass
#   Stage 3  RDF: RDFBasedHistFillingPP(24), trigger_mode 1, jettrig_sample   (method 2 = the nominal procedure)
#   Stage 4  RDF: FillPPJetTrigEffHists.cxx                                    (method 1 + data Step-3 eps_dR inputs)
#   Stage 5  plots: plot_jettrig_mu4_compare.cxx (§3c), plot_jettrig_dr_data_vs_mc.cxx (§3e)
#
# Inputs : <JETTRIG_DIR>/data_pp24jet_part{1..JET_PARTS}.root  (skim, grid_monitor naming; doc placeholder P1)
#          + the NOMINAL pp24 mu4 fits / hist file and the pp24 MC Step-3 products + dR fits (read only)
# Outputs: <JETTRIG_DIR>/ only, and plots under plots/pp_trigger_efficiency/jettrig_check[_devtest]/
#          (Utilities/PPJetTrigConfig.h is the one definition; this script only VALIDATES the names)
#
# Usage:   ./pipeline_pp_jettrig_trig_eff.sh
# Env:     SKIP_NTP=1      reuse the hadded NTuple outputs (skip Stages 1-2)
#          SKIP_RDF=1      reuse the Stage-3/4 hist files (skip Stages 3-4); implies nothing about Stage 1-2
#          JET_PARTS=4     number of input parts (skim doc D5)
#          NEVENTS_MAX=0   per-part event cap for tests (0 = all)
#          JETTRIG_DIR=... DEV/stand-in tests only (under the data area, trailing '/'); default = pp_2024_jettrig/
#          RDF_NTHREADS=2  implicit-MT threads of Stage 3 (Stage 4 is single-threaded by design)
#          WP=tight        muon working point of Stages 3-5: tight (NOMINAL) | medium (WP-systematic variant;
#                          docs/muon_wp_registry.md). The NTuple stage is WP-independent (Medium pairs, flags stored).
#                          NOTE: WP=medium currently ENDS IN A STAGE-5 FAILURE (non-zero rc): the dR plot refuses the
#                          stale pp MC Medium eps_dR fits (tracking doc R3) until they are regenerated on the 9 GeV axis.
# Validation is by ARTEFACT (fresh + required objects non-empty), never by exit code alone: ROOT swallows exceptions
# thrown in an RDF loop and a cling compile error does not change `root`'s exit code.
# =============================================================================================
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
ANALYSIS_DIR="$(cd "${SCRIPT_DIR}/.." && pwd)"
NTP_DIR="${ANALYSIS_DIR}/NTupleProcessingCode"
RDF_DIR="${ANALYSIS_DIR}/RDFBasedHistFilling"
PLOT_DIR="${ANALYSIS_DIR}/plotting_codes/trig_effcy/jettrig"

DATA_AREA="/usatlas/u/yuhanguo/usatlasdata/dimuon_data/"
JDIR="${JETTRIG_DIR:-${DATA_AREA}pp_2024_jettrig/}"
[[ "$JDIR" == "$DATA_AREA"* && "$JDIR" == */ && "$JDIR" != "${DATA_AREA}pp_2024/" ]] \
  || { echo "JETTRIG_DIR must be under ${DATA_AREA}, end in '/', and not be pp_2024/: $JDIR" >&2; exit 1; }
[[ -n "${JETTRIG_DIR:-}" ]] && export JETTRIG_DIR
PLOT_OUT="${DATA_AREA}plots/pp_trigger_efficiency/jettrig_check${JETTRIG_DIR:+_devtest}/"

SKIP_NTP="${SKIP_NTP:-0}"
SKIP_RDF="${SKIP_RDF:-0}"
JET_PARTS="${JET_PARTS:-4}"
NEVENTS_MAX="${NEVENTS_MAX:-0}"
RDF_NTHREADS="${RDF_NTHREADS:-2}"
[[ "$JET_PARTS" =~ ^[1-9][0-9]*$ ]] || { echo "JET_PARTS must be a positive integer: $JET_PARTS" >&2; exit 1; }
WP="${WP:-tight}"
case "$WP" in
  tight)  IS_TIGHT=true;  WPSUF="";           WPNAME=tight ;;
  medium) IS_TIGHT=false; WPSUF="_medium_wp"; WPNAME=medium ;;
  *) echo "WP must be tight or medium, got '$WP'" >&2; exit 1 ;;
esac
PLOT_OUT="${PLOT_OUT%/}${WPSUF}/"
LOG_DIR="${JDIR}logs/"

now() { date '+%F %T'; }
log() { echo "[$(now)] $*"; }
fail() { echo "[$(now)] ERROR: $*" >&2; exit 1; }
on_error() { local rc=$?; echo "[$(now)] ERROR: command failed (exit=${rc}) at line ${BASH_LINENO[0]}: ${BASH_COMMAND}" >&2; }
trap on_error ERR

# the ERR trap is lifted while sourcing the environment: its internal probes (e.g. `grep alias`) fail by design
source_env_once() {
  trap - ERR; set +eu; source ~/setup.sh; local rc=$?; set -eu; trap on_error ERR
  [[ $rc -eq 0 ]] || fail "Failed to source ~/setup.sh"
}

# ROOT file holding every named object, each with > 0 entries if it is a TTree/TH1. A name prefixed with 'opt:' must only
# EXIST (may be empty). The file must be FRESH (newer than this run's stamp) unless REUSE=1 is set for the call (the
# SKIP_* reuse paths: integrity + objects are still checked, freshness cannot be).
# NO `-q` on the heredoc root call: `root -l -b -q` quits before reading stdin and exits 0 unconditionally.
STAMP=""
require_root_objects() {
  local f="$1"; shift
  [[ -s "$f" ]] || fail "missing/empty: $f"
  [[ "${REUSE:-0}" -eq 1 || "$f" -nt "$STAMP" ]] || fail "stale (not written by this run): $f"
  local checks="" n need
  for n in "$@"; do
    need=1; [[ "$n" == opt:* ]] && { need=0; n="${n#opt:}"; }
    checks+="{ TObject* o = fin->Get(\"${n}\"); if (!o) { std::cout << \"MISSING ${n}\" << std::endl; gSystem->Exit(4); }
      double ne = -1; if (auto* t = dynamic_cast<TTree*>(o)) ne = t->GetEntries(); else if (auto* h = dynamic_cast<TH1*>(o)) ne = h->GetEntries();
      if (${need} && ne == 0) { std::cout << \"EMPTY ${n}\" << std::endl; gSystem->Exit(5); } }"$'\n'
  done
  local out rc=0
  out="$(root -l -b <<EOF
TFile *fin = TFile::Open("$f", "READ");
if (!fin || fin->IsZombie()) { std::cout << "ZOMBIE" << std::endl; gSystem->Exit(2); }
${checks}
fin->Close();
gSystem->Exit(0);
EOF
)" || rc=$?
  [[ $rc -eq 0 ]] || fail "validation of $f failed (rc=$rc): $out"
  log "OK $f"
}

# names mirror Utilities/PPJetTrigConfig.h (NtpFile / EffHistFile / TagProbeHistFile)
ntp_part() { echo "${JDIR}$1_pp_2024_jettrig_part$2$3_mindR_0_02_res_cut_v2.root"; }   # kind part trig
ntp_comb() { echo "${JDIR}$1_pp_2024_jettrig$2_mindR_0_02_res_cut_v2.root"; }          # kind trig
EFF_FILE="${JDIR}jettrig_trig_eff_hists_${WPNAME}.root"
TP_FILE="${JDIR}histograms_real_pairs_pp_2024_jettrig_single_mu4_coarse_q_eta_bin_qeta_fid${WPSUF}.root"

# pass -> (kind, trig suffix, required trees)
pass_kind() { case "$1" in tp|pairs) echo muon_pairs ;; singles) echo single_muon_trees ;; esac; }
pass_trig() { case "$1" in tp) echo _single_mu4 ;; pairs|singles) echo _notrig ;; esac; }
pass_trees() { case "$1" in tp|pairs) echo "muon_pair_tree_sign2 opt:muon_pair_tree_sign1" ;; singles) echo "muon_tree" ;; esac; }
# (opposite-sign tree required non-empty; the same-sign tree is only required to EXIST -- a small part may have none)

# Tripwires (doc P3), read from the TNamed the Fill macro writes (not from its log): every count must be 0, and the
# three counts must all be present (a changed format fails instead of passing silently).
check_tripwires() {
  local f="$1" title nums
  title="$(root -l -b <<EOF 2>/dev/null | grep '^TRIPWIRES ' || true
TFile *fin = TFile::Open("$f", "READ");
TNamed *t = fin ? dynamic_cast<TNamed*>(fin->Get("jettrig_tripwires")) : nullptr;
if (t) std::cout << "TRIPWIRES " << t->GetTitle() << std::endl;
gSystem->Exit(0);
EOF
)"
  [[ -n "$title" ]] || fail "tripwires: no jettrig_tripwires TNamed in $f"
  log "$title"
  nums="$(echo "$title" | grep -oE ": [0-9]+" | grep -oE "[0-9]+" | tr '\n' ' ' || true)"
  [[ "$(echo $nums | wc -w)" -eq 3 ]] || fail "tripwires: expected 3 counts in '$title' (format changed?)"
  for n in $nums; do [[ "$n" -eq 0 ]] || fail "tripwire(s) non-zero (doc P3): $title"; done
}

log "pp24 jet-triggered trigger-efficiency check; WP=${WP}; JDIR=${JDIR}; plots -> ${PLOT_OUT}"
[[ -n "${JETTRIG_DIR:-}" ]] && log "WARNING: JETTRIG_DIR override set -- DEV/stand-in chain, not the real sample"
source_env_once
command -v root >/dev/null && command -v hadd >/dev/null || fail "root/hadd not found"
mkdir -p "$LOG_DIR"
STAMP="$(mktemp "${LOG_DIR}.stamp.XXXXXX")"
sleep 1   # filesystem mtime granularity: every output of this run is strictly newer than the stamp

# ------------------------------------------------------------------ Stages 1-2: NTuple + hadd
if [[ "$SKIP_NTP" -eq 1 ]]; then
  log "SKIP_NTP=1 -- reusing the hadded NTuple outputs"
else
  for (( p=1; p<=JET_PARTS; p++ )); do
    [[ -s "${JDIR}data_pp24jet_part${p}.root" ]] || fail "input part missing: ${JDIR}data_pp24jet_part${p}.root (JET_PARTS=${JET_PARTS}; doc P1)"
  done
  declare -a pids=() tags=()
  for (( p=1; p<=JET_PARTS; p++ )); do
    for pass in tp pairs singles; do
      "${NTP_DIR}/run_pp_24_jettrig.sh" "$p" "$pass" "$NEVENTS_MAX" > "${LOG_DIR}ntp_part${p}_${pass}.log" 2>&1 &
      pids+=( $! ); tags+=( "part${p}/${pass}" )
    done
  done
  bad=0
  for i in "${!pids[@]}"; do
    if ! wait "${pids[$i]}"; then echo "[$(now)] NTuple ${tags[$i]} exited non-zero (log ${LOG_DIR}ntp_${tags[$i]/\//_}.log)" >&2; bad=1; fi
  done
  [[ $bad -eq 0 ]] || fail "NTuple stage failed"
  for (( p=1; p<=JET_PARTS; p++ )); do
    for pass in tp pairs singles; do
      require_root_objects "$(ntp_part "$(pass_kind $pass)" "$p" "$(pass_trig $pass)")" $(pass_trees $pass)
    done
  done
  for pass in tp pairs singles; do
    k="$(pass_kind $pass)"; t="$(pass_trig $pass)"
    declare -a parts=()
    for (( p=1; p<=JET_PARTS; p++ )); do parts+=( "$(ntp_part "$k" "$p" "$t")" ); done
    hadd -f "$(ntp_comb "$k" "$t")" "${parts[@]}" > "${LOG_DIR}hadd_${pass}.log" 2>&1 || fail "hadd ${pass} failed"
    unset parts
  done
fi
for pass in tp pairs singles; do
  f="$(ntp_comb "$(pass_kind $pass)" "$(pass_trig $pass)")"
  if [[ "$SKIP_NTP" -eq 1 ]]; then REUSE=1 require_root_objects "$f" $(pass_trees $pass); else require_root_objects "$f" $(pass_trees $pass); fi
done

# ------------------------------------------------------------------ Stages 3-4: RDF
if [[ "$SKIP_RDF" -eq 1 ]]; then
  log "SKIP_RDF=1 -- reusing ${TP_FILE} and ${EFF_FILE}"
  REUSE=1 require_root_objects "$TP_FILE" h_pt2nd_vs_q_eta2nd_sign1_mu4_sepr h_pt2nd_vs_q_eta2nd_sign2_mu4_sepr \
                                          h_pt2nd_vs_q_eta2nd_sign1_2mu4_sepr h_pt2nd_vs_q_eta2nd_sign2_2mu4_sepr
  REUSE=1 require_root_objects "$EFF_FILE" h_m1_pt_vs_q_eta_den_sign1 h_m1_pt_vs_q_eta_den_sign2 \
                                           h_data_dr_os_zoom_vs_pt_eta_denom jettrig_tripwires
  check_tripwires "$EFF_FILE"
else
  log "Stage 3: RDFBasedHistFillingPP, jet-triggered mu4 tag-and-probe (method 2)"
  rc=0
  ( cd "$RDF_DIR" && root -l -b <<EOF ) > "${LOG_DIR}rdf_tagprobe.log" 2>&1 || rc=$?
ROOT::EnableImplicitMT(${RDF_NTHREADS});
.L RDFBasedHistFillingPP.cxx+
RDFBasedHistFillingPP pp(24);
pp.trigger_mode = 1;
pp.isTight = ${IS_TIGHT};
pp.jettrig_sample = true;
try { pp.Run(); } catch (const std::exception& e) { std::cerr << "FATAL: " << e.what() << std::endl; gSystem->Exit(4); }
gSystem->Exit(0);
EOF
  [[ $rc -eq 0 ]] || fail "Stage 3 failed (rc=$rc), see ${LOG_DIR}rdf_tagprobe.log"
  require_root_objects "$TP_FILE" h_pt2nd_vs_q_eta2nd_sign1_mu4_sepr h_pt2nd_vs_q_eta2nd_sign2_mu4_sepr \
                                  h_pt2nd_vs_q_eta2nd_sign1_2mu4_sepr h_pt2nd_vs_q_eta2nd_sign2_2mu4_sepr

  log "Stage 4: FillPPJetTrigEffHists (method 1 + data Step-3 eps_dR inputs)"
  rc=0
  ( cd "$RDF_DIR" && root -l -b -q "FillPPJetTrigEffHists.cxx+(${IS_TIGHT})" ) > "${LOG_DIR}fill_jettrig_eff.log" 2>&1 || rc=$?
  [[ $rc -eq 0 ]] || fail "Stage 4 failed (rc=$rc), see ${LOG_DIR}fill_jettrig_eff.log"
  require_root_objects "$EFF_FILE" h_m1_pt_vs_q_eta_den_sign1 h_m1_pt_vs_q_eta_den_sign2 \
                                   h_data_dr_os_zoom_vs_pt_eta_denom jettrig_tripwires
  grep -E "^\[method 1\]|^\[step 3\]" "${LOG_DIR}fill_jettrig_eff.log" || true
  check_tripwires "$EFF_FILE"
fi

# ------------------------------------------------------------------ Stage 5: plots
log "Stage 5: plots"
for m in plot_jettrig_mu4_compare plot_jettrig_dr_data_vs_mc; do
  rc=0
  ( cd "$PLOT_DIR" && root -l -b -q "${m}.cxx+(${IS_TIGHT})" ) > "${LOG_DIR}${m}.log" 2>&1 || rc=$?
  [[ $rc -eq 0 ]] || fail "${m} failed (rc=$rc), see ${LOG_DIR}${m}.log"
  grep -q "terminate called" "${LOG_DIR}${m}.log" && fail "${m} threw, see ${LOG_DIR}${m}.log"
done
[[ -d "${PLOT_OUT}mu4" && -d "${PLOT_OUT}dr" ]] || fail "plot output dir missing: ${PLOT_OUT}{mu4,dr}"
n_mu4="$(find "${PLOT_OUT}mu4" -name '*.png' -newer "$STAMP" | wc -l)"
n_dr="$(find "${PLOT_OUT}dr" -name '*.png' -newer "$STAMP" | wc -l)"
n_mu4_exp="$(grep -c "^WROTE " "${LOG_DIR}plot_jettrig_mu4_compare.log" || true)"   # Tight: 2 charges x 6 groups of 0.1 bins = 12
[[ "$n_mu4" -ge 2 && "$n_mu4" -eq "$n_mu4_exp" ]] || fail "fresh mu4 PNGs ${n_mu4} != written ${n_mu4_exp}"
[[ "$WP" != tight || "$n_mu4" -eq 12 ]] || fail "expected 12 fresh Tight mu4 PNGs (2 charges x 6 q*eta groups), found ${n_mu4}"
[[ "$n_dr" -eq 32 ]] || fail "expected 32 fresh dR PNGs (2 groupings x 2 signs x 8 pair-pT bins), found ${n_dr}"
log "plots: ${n_mu4} mu4 + ${n_dr} dR PNGs in ${PLOT_OUT}"
rm -f "$STAMP"
log "pp24 jet-triggered trigger-efficiency check DONE"
