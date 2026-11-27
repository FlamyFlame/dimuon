#!/bin/bash
# fullsim_pp24_additional_to_lgd.sh -- additional pp24 fullsim samples (803336-803342): wait for the skim task to be
# 'done' (EVERY input file), rucio rule -> BNL-OSG2_LOCALGROUPDISK, symlink farm in pythia_fullsim_full_sample/,
# entries verified over xrootd against the AOD, then recorded in merging-record.txt. Idempotent; needs a VOMS proxy.
# Tracking: Analysis/docs/tracking/pp24_fullsim_additional_highpt_ss_samples.md     Usage: ./...sh [--status]
set -o pipefail
FARM_DIR=/usatlas/u/yuhanguo/usatlasdata/pythia_fullsim_full_sample
LOG=$FARM_DIR/lgd_farm.log; RULE_FILE=$FARM_DIR/lgd_rules.txt; RECORD=$FARM_DIR/merging-record.txt
RSE=BNL-OSG2_LOCALGROUPDISK; SCOPE=user.yuhang; VER=FullNov2026.v2; XRD=root://dcgftp.usatlas.bnl.gov:1096/
export X509_USER_PROXY=/tmp/x509up_u$(id -u)
# jediTaskID  <slice>_<filter>  (v2 2026-11-25; v1 53815015.. killed: brokerage scratch-disk failure)  AOD events (rucio 2026-11-24)
TASKS=(
  "53839405 pTH70_125_SS_m10_pT20 170000"
  "53839408 pTH125_300_SS_m10_pT50 60000"
  "53839411 pTH125_300_m10_pT45 1000000"
  "53839417 pTH125_300_SS_m10_pT20 500000"
  "53839418 pTH40_70_SS_m10_pT20 130000"
  "53839423 pTH70_125_m10_pT45 990000"
  "53839426 pTH24_40_SS_m10 170000"
)
log() { echo "[$(date '+%F %T')] $*" | tee -a "$LOG"; }
export ATLAS_LOCAL_ROOT_BASE=/cvmfs/atlas.cern.ch/repo/ATLASLocalRootBase
source $ATLAS_LOCAL_ROOT_BASE/user/atlasLocalSetup.sh --quiet >/dev/null 2>&1; lsetup rucio panda >/dev/null 2>&1
task_status() { python3 -c "
from pandaclient import Client
r=Client.getTaskStatus($1)
st=r[1] if r[0]==0 else 'apierror'
if st in ('pending','ready','running'):   # 'pending' between job batches is progress, not a failure
    d=Client.getJediTaskDetails({'jediTaskID':$1},False,True)[1]
    if not d.get('PandaID'): st+='-nojobs'
print(st)" 2>/dev/null | tail -1; }
rule_ok() { rucio rule-info "$1" 2>/dev/null | grep -qE '^ *State: *OK'; }
entries() { ( source /usatlas/u/yuhanguo/setup.sh >/dev/null 2>&1
  root -l -b -q -e "TChain c(\"HeavyIonD3PD\"); std::ifstream f(\"$1\"); std::string s; while(std::getline(f,s)) c.Add(s.c_str()); printf(\"NENT %lld\n\", c.GetEntries());" 2>/dev/null | grep -oP 'NENT \K[0-9]+' | tail -1 ); }
if [[ "$1" == --status ]]; then for e in "${TASKS[@]}"; do set -- $e; echo "$1 $2 $(task_status $1)"; done; exit 0; fi
declare -A DONE
T0=$(date +%s); PENDING_MAX_H=${PENDING_MAX_H:-40}   # hours with NO job since the driver start
while true; do
  left=0; nbad=0; states=""
  for e in "${TASKS[@]}"; do
    set -- $e; tid=$1; name=$2; naod=$3
    [[ -n "${DONE[$name]}" ]] && continue
    grep -q "DiMu_${name}\.FullSimPP24.*additional" "$RECORD" && { DONE[$name]=1; continue; }
    st=$(task_status $tid); states+=" $name=$st"
    case "$st" in
      done) ;;
      finished|failed|broken|aborted|exhausted) log "ERROR task $tid ($name) terminal state '$st' -- needs manual attention"; nbad=$((nbad+1)); DONE[$name]=bad; continue ;;
      pending-nojobs|ready-nojobs|registered|defined|assigning)
         if (( $(date +%s) - T0 > PENDING_MAX_H*3600 )); then log "ERROR task $tid ($name) still '$st' after ${PENDING_MAX_H} h -- brokerage problem? (pandaclient get_task_details_json errorDialog)"; exit 2; fi
         left=1; continue ;;
      *) left=1; continue ;;
    esac
    did="$SCOPE.NTUP.Pythia_5p36TeV_pp_hQCD_DiMu_${name}.FullSimPP24.${VER}._EXT0"
    rid=$(grep -F "$did	" "$RULE_FILE" | cut -f2 | head -1)
    if [[ -z "$rid" ]]; then
      rid=$(rucio list-rules "$SCOPE:$did" 2>/dev/null | awk -v r=$RSE '$0 ~ r {print $1; exit}')
      [[ -z "$rid" ]] && rid=$(rucio add-rule "$SCOPE:$did" 1 $RSE 2>&1 | grep -oE '[0-9a-f]{32}' | head -1)
      [[ -z "$rid" ]] && { log "add-rule failed for $did"; left=1; continue; }
      printf '%s\t%s\n' "$did" "$rid" >> "$RULE_FILE"; log "rule $rid for $did"
    fi
    rule_ok "$rid" || { left=1; continue; }
    mapfile -t pfns < <(rucio list-file-replicas --rse $RSE --pfns "$SCOPE:$did" 2>/dev/null | grep -E '://' | sed -E 's#^[a-z0-9+.-]+://[^/]+/+#/#' | sort)
    nf=$(rucio list-files "$SCOPE:$did" 2>/dev/null | awk '/Total files/{print $NF}')
    [[ ${#pfns[@]} -gt 0 && ${#pfns[@]} -eq "$nf" ]] || { log "$name: ${#pfns[@]} replicas vs $nf files -- retry"; left=1; continue; }
    lst=$(mktemp); for p in "${pfns[@]}"; do echo "${XRD}${p}"; done > $lst
    n=""; for try in 1 2 3; do n=$(entries $lst); [[ -n "$n" && $((naod-n)) -le $((naod/50000+5)) ]] && break; sleep 120; done; rm -f $lst
    if [[ -z "$n" || "$n" -gt "$naod" || $((naod-n)) -gt $((naod/50000+5)) ]]; then log "ERROR $name: NTUP entries '$n' vs AOD $naod"; nbad=$((nbad+1)); DONE[$name]=bad; continue; fi
    i=0; for p in "${pfns[@]}"; do i=$((i+1)); ln -sfn "$p" "$(printf '%s/Pythia_5p36TeV_pp_hQCD_DiMu_%s.FullSimPP24.NTUP.part%02d.root' $FARM_DIR $name $i)"; done
    echo "Pythia_5p36TeV_pp_hQCD_DiMu_${name}.FullSimPP24.NTUP.part*.root | $RSE | $(date +%F) | $n entries (additional sample, $i parts, AOD $naod)" >> "$RECORD"
    log "FARMED $name: $i parts, $n entries (AOD $naod)"; DONE[$name]=1
  done
  [[ $left -eq 0 ]] && break
  log "waiting:$states"; sleep 600
done
bad=0; for e in "${TASKS[@]}"; do set -- $e; [[ "${DONE[$2]}" == bad ]] && { bad=$((bad+1)); log "BAD: $2"; }; done
log "ADDITIONAL-SAMPLES DRIVER DONE ($bad bad)"; [[ $bad -eq 0 ]]
