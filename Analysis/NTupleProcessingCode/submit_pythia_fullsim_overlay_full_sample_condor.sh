#!/bin/bash
# Condor submission of the HIJING-overlay Pb+Pb-2024 FULL-production ntuple processing, one job per
# (MODE, SET, pT-hat slice). docs/tracking/hijing_overlay_pbpb24_full_sample_ntp_qa.md
#
# The code is run from a FROZEN SNAPSHOT (rsync of Analysis/ sources, compiled once here), because other
# sessions edit this same checkout and ACLiC would recompile mid-run in every job.
# Inputs are read over xrootd -> the grid proxy is shipped with the jobs (use_x509userproxy).
# Outputs: <sample dir>/muon_pairs_..._cfgset_<SET>_kin<k>[...].root; hadd them per (MODE, SET) afterwards.
#
# Usage: ./submit_pythia_fullsim_overlay_full_sample_condor.sh "MODE:SET MODE:SET ..." [TAG]
#   default jobs = the PRODUCTION modes on config set b0to12 (D39: chains read b0to12 ONLY) + the b12p QA pair pass:
#     pair:b0to12 single_muon:b0to12 mc_trig_single_muon_mupt4:b0to12 mc_trig_pair:b0to12 reco_seeded:b0to12 pair:b12p
#   MODE list: run_pythia_fullsim_overlay_full_sample.sh. Env ALLOW_MISSING_SLICES (true|false, default FALSE = production; true only for QA of an incomplete production) is
#   forwarded to every job. Afterwards: ./hadd_pythia_fullsim_overlay_full_sample.sh MODE SET per (MODE, SET).
cd "$(dirname "$0")"
JOBS="${1:-pair:b0to12 single_muon:b0to12 mc_trig_single_muon_mupt4:b0to12 mc_trig_pair:b0to12 reco_seeded:b0to12 pair:b12p}"
ALLOW_MISSING_SLICES="${ALLOW_MISSING_SLICES:-false}"
OVERLAY_FARM_RECORD="${OVERLAY_FARM_RECORD:-merging-record.txt}"
case "$ALLOW_MISSING_SLICES" in true|false) ;; *) echo "ALLOW_MISSING_SLICES must be true or false"; exit 1 ;; esac
TAG="${2:-$(date +%Y%m%d_%H%M%S)}"
SAMPLE_DIR=/usatlas/u/yuhanguo/usatlasdata/pythia_fullsim_hijing_overlay_full_sample
[[ "${OVERLAY_FARM_RECORD}" != */* && -r "${SAMPLE_DIR}/${OVERLAY_FARM_RECORD}" ]] || { echo "ERROR: farm record must be a readable basename in ${SAMPLE_DIR}: ${OVERLAY_FARM_RECORD}"; exit 1; }
SNAP=${SAMPLE_DIR}/logs/ntp_code_snapshot_${TAG}
LOGDIR=${SAMPLE_DIR}/logs/ntp_${TAG}
mkdir -p ${SNAP} ${LOGDIR}

voms-proxy-info -exists -valid 24:00 >/dev/null 2>&1 || { echo "ERROR: grid proxy missing or < 24 h left"; exit 1; }
PROXY=$(voms-proxy-info -path)

rsync -a --prune-empty-dirs --include='*/' --include='*.h' --include='*.c' --include='*.cxx' --include='*.C' \
      --include='*.sh' --include='*.json' --exclude='*' \
      --exclude='logs/' --exclude='old/' --exclude='original_no_template_class/' --exclude='maybe_old_unsure_pbpb/' \
      ../ ${SNAP}/Analysis/
SNAP=$(readlink -f ${SNAP}); LOGDIR=$(readlink -f ${LOGDIR})   # one canonical path for compile AND jobs
( cd ${SNAP}/Analysis/NTupleProcessingCode && \
  source /usatlas/u/yuhanguo/setup.sh >/dev/null 2>&1 && \
  root -l -b -q -e '.L PythiaAnalysisClasses.h+' > ${LOGDIR}/compile.log 2>&1 )
ls ${SNAP}/Analysis/NTupleProcessingCode/PythiaAnalysisClasses_h.so >/dev/null 2>&1 || { echo "ERROR: snapshot compile failed, see ${LOGDIR}/compile.log"; exit 1; }
grep -q " error" ${LOGDIR}/compile.log && { echo "ERROR: compile errors, see ${LOGDIR}/compile.log"; exit 1; }

SUB=${LOGDIR}/ntp.sub
{
  echo "executable = ${SNAP}/Analysis/NTupleProcessingCode/run_pythia_fullsim_overlay_full_sample.sh"
  echo "arguments  = \$(mode) \$(set) \$(kin)"
  echo "output     = ${LOGDIR}/\$(mode)_\$(set)_kin\$(kin).out"
  echo "error      = ${LOGDIR}/\$(mode)_\$(set)_kin\$(kin).err"
  echo "log        = ${LOGDIR}/ntp.log"
  echo "use_x509userproxy = true"
  echo "x509userproxy = ${PROXY}"
  echo "getenv     = False"
  echo "environment = \"NTP_LOAD='.L ${SNAP}/Analysis/NTupleProcessingCode/PythiaAnalysisClasses_h.so' ALLOW_MISSING_SLICES=${ALLOW_MISSING_SLICES} OVERLAY_FARM_RECORD=${OVERLAY_FARM_RECORD:-merging-record.txt}\""
  echo "request_memory = 6GB"
  echo "queue mode, set, kin from ("
  for j in ${JOBS}; do for k in 0 1 2 3 4 5; do echo "  ${j%%:*}, ${j##*:}, ${k}"; done; done
  echo ")"
} > ${SUB}
condor_submit ${SUB} | tee ${LOGDIR}/submit.txt
echo "LOGDIR=${LOGDIR}"
