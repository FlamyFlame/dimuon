#!/bin/bash
# Recovery of the 201 run-488534 AOD files whose v2.part3 job outputs JEDI never merged (orphaned, file status 'ready').
# NO --mergeOutput (that is what orphaned them). Same code (f15fb79), same run mode. Dedup + add to part3 locally.
pathena --trf "TRIGRATES_RUNMODE=pp2024jet athena.py TrigRates_CA.py --filesInput=%IN --evtMax=-1" \
        --inDsTxt InDstxt_PP2024jet_part3recov.txt \
        --inputFileList InputFileList_PP2024jet_part3recov.txt \
        --outDS user.yuhang.TrigRates.dimuon.pp2024jetdata.Dec2026.v2.part3recov. \
        --nGBPerJob MAX \
        --extFile physics_ppref2024_all_good.xml \
        --extOutFile myfile.root \
        --excludeFile=clean.sh \
        --excludeFile=vim_backup
