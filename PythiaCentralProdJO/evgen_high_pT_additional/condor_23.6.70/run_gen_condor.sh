#!/bin/bash
# Condor worker: one AthGeneration,23.6.70 Gen_tf job (maxEvents = the JO's evgenConfig.nEventsPerJob)
# for the release-migration production logs. The RequireSameCharge filter is in the release: no acm build.
# Args: <config dir under run/> <seed> <output dir> [maxEvents, default = nEventsPerJob]
cfg=$1; seed=$2; out=$3; N=$4
WD=/usatlas/u/yuhanguo/workarea/dimuon_codes/PythiaCentralProdJO/evgen_high_pT_additional
work=${_CONDOR_SCRATCH_DIR:-$(mktemp -d)}/gen; mkdir -p $work/jo $out; cd $work
cp $WD/run/$cfg/mc.*.py jo/; cp -L $WD/run/Py8Control_hQCD_dimu_pdf_dilepton_filters.py jo/
[ -z "$N" ] && N=$(sed -n 's/^evgenConfig.nEventsPerJob *= *\([0-9]*\).*/\1/p' jo/mc.*.py)
export ATLAS_LOCAL_ROOT_BASE=/cvmfs/atlas.cern.ch/repo/ATLASLocalRootBase
source $ATLAS_LOCAL_ROOT_BASE/user/atlasLocalSetup.sh > /dev/null
asetup AthGeneration,23.6.70 > /dev/null
echo "cfg=$cfg seed=$seed maxEvents=$N host=$(hostname) start=$(date)"
start=$(date +%s)
Gen_tf.py --ecmEnergy=5360. --randomSeed=$seed --firstEvent=1 --maxEvents=$N \
          --jobConfig=$work/jo --outputEVNTFile=EVNT.pool.root > gen_tf.out 2>&1
rc=$?
echo "Job completed in $(( $(date +%s)-start )) seconds, Gen_tf rc=$rc" | tee -a log.generate
cp -f log.generate gen_tf.out jobReport.json prmon.summary.generate.json $out/ 2>/dev/null
[ -f EVNT.pool.root ] && cp -f EVNT.pool.root $out/
echo "DONE rc=$rc $(date)" > $out/DONE
exit $rc
