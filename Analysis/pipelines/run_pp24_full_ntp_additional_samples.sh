#!/bin/bash
# Rerun the 6 pp24 fullsim FULL NTuple-processing modes with the additional samples (803336-803342): back up the current
# outputs, run the modes (2 in parallel), check every output. Tracking: docs/tracking/pp24_fullsim_additional_highpt_ss_samples.md
NTP=/usatlas/u/yuhanguo/workarea/dimuon_codes/Analysis/NTupleProcessingCode
D=/usatlas/u/yuhanguo/usatlasdata/pythia_fullsim_full_sample
LOGD=$D/logs/ntp_additional_20261124; BK=$D/backup/pre_additional_samples_20261124
mkdir -p "$LOGD" "$BK"; export X509_USER_PROXY=/tmp/x509up_u$(id -u)
source /usatlas/u/yuhanguo/setup.sh > "$LOGD/setup.log" 2>&1     # ALRB setup is not set -u clean
set -u
die() { echo "PREFLIGHT FAIL: $*"; exit 1; }
# ---- preflight BEFORE touching the canonical outputs ----
openssl x509 -checkend 43200 -noout -in "$X509_USER_PROXY" >/dev/null 2>&1 || die "grid proxy valid < 12 h"
for n in pTH24_40_SS_m10 pTH40_70_SS_m10_pT20 pTH70_125_m10_pT45 pTH70_125_SS_m10_pT20 pTH125_300_m10_pT45 pTH125_300_SS_m10_pT20 pTH125_300_SS_m10_pT50; do
  [[ $(grep -c "DiMu_${n}\.FullSimPP24.*additional sample" "$D/merging-record.txt") -eq 1 ]] || die "$n not farmed exactly once"
done
cd "$NTP"; root -l -b -q -e '.L PythiaAnalysisClasses.h+' > "$LOGD/compile.log" 2>&1 || die "compile rc"     # once, before the parallel jobs
grep -qE "error:|Error in <" "$LOGD/compile.log" && die "compile errors ($LOGD/compile.log)"
SO=$NTP/PythiaAnalysisClasses_h.so; [[ -f $SO ]] || die "no $SO"; MD5=$(md5sum < $SO)
STEM=pythia_fullsim_pp24_no_data_resonance_cuts; HSTEM=hists_pythia_ntuple_processing_fullsim_pp24_no_data_resonance_cuts
# mode-suffix  run-script
MODES=( "_full run_pythia_fullsim_full_sample.sh"
        "_mc_trig_full run_pythia_fullsim_mc_trig_full_sample.sh"
        "_single_muon_full run_pythia_fullsim_single_muon_full_sample.sh"
        "_mc_trig_single_muon_full run_pythia_fullsim_single_muon_mc_trig_full_sample.sh"
        "_mc_trig_mupt4_single_muon_full run_pythia_fullsim_single_muon_mc_trig_mupt4_full_sample.sh"
        "_reco_seeded_full run_pythia_fullsim_full_sample_reco_seeded.sh" )
for m in "${MODES[@]}"; do set -- $m      # mv = same filesystem; never overwrite a backup
  for f in "$D/muon_pairs_$STEM$1.root" "$D/$HSTEM$1.root"; do
    b="$BK/$(basename $f)"
    [[ -f "$f" && ! -f "$b" ]] && mv "$f" "$b"
  done
done
run_one() { cd "$NTP"; bash "./$2" > "$LOGD/ntp$1.log" 2>&1; local rc=$?
  if [[ $rc -ne 0 || ! -s "$D/muon_pairs_$STEM$1.root" ]] || grep -qE "FATAL|Error in <|creating shared library" "$LOGD/ntp$1.log"; then echo "FAIL $1 rc=$rc"; else echo "OK $1"; fi; }
# same code for every mode: the shared ACLiC .so must not change (another session editing the sources would make the
# pair rebuild it concurrently) -> checked after every pair; a rebuild inside a job is flagged as FAIL above
: > "$LOGD/status.txt"
i=0; for m in "${MODES[@]}"; do set -- $m; run_one $1 $2 >> "$LOGD/status.txt" & i=$((i+1))
  if (( i % 2 == 0 )); then wait; [[ "$(md5sum < $SO)" == "$MD5" ]] || { echo "FAIL: $SO changed during the run; remaining modes NOT run, their old outputs are in $BK" >> "$LOGD/status.txt"; break; }; fi
done; wait
cat "$LOGD/status.txt"; nfail=$(grep -c FAIL "$LOGD/status.txt")
echo "NTP ADDITIONAL DRIVER DONE ($nfail failed)"; [[ $nfail -eq 0 ]]
