#!/usr/bin/env bash

# Pythia8 HardQCD pp -> DiMu Fullsim, HIJING overlay with **Pb+Pb 2024 conditions**
# (r17913 reco over r17855 HIJING merge; evgen e8613_e8586; sim s4684).
#   r17913 (2026-09-25): "clone r17864 with additional preExec parameters" -- the DIGITISATION
#            fix for the broken calorimeter of r17864 (tracking doc R1/R4/R7-R9).  HITtoRDO preExec
#            gains, on top of r17864's lone PU.BunchStructureConfig='...HeavyIon2022':
#              Digitization.PileUp=True; Digitization.DoXingByXingPileUp=True;
#              LAr.ROD.nSamples=4; LAr.ROD.NumberOfCollisions=0;
#              Digitization.HighGainFCal=True;
#              Digitization.PU.InitialBunchCrossing=0; PU.FinalBunchCrossing=0
#            The two BunchCrossing=0 flags collapse the out-of-time pile-up window to the in-time
#            crossing only, which is exactly the mechanism R9 localised (every bunch WITH
#            predecessors reconstructs low/negative, only the 2 isolated bunches were healthy);
#            NumberOfCollisions=0 + nSamples=4 set the LAr OFC/pedestal for zero pile-up and the
#            2024 HI 4-sample readout, HighGainFCal the FCal gain.
#   r17864: "2024 run conditions vtx(-.7,-.6,-71.2) for ATLHI-576, im_par=0-5
#            - bunch structure added to r17835" -- BROKEN CALORIMETER, do not use.
#   Both: preInclude Campaigns.MC23HeavyIons2024NoPileUp, postExec beam spot (-0.7,-0.6,-71.2) mm
#            sigma 0.01 mm, HIJING HITS mc23_5p36TeV.860250.Hijing_PbPb_UCC_Flow_JJFV6_ip0_5
#            (b = 0-5 fm), release Atlas-24.0.90, steering doRDO_TRIG + doTRIGtoALL (trigger
#            simulated, 2024 HI menu).  Same vertex + same b interval => the configuration tag,
#            and therefore the NTUP file name, is UNCHANGED between r17864 and r17913; the
#            productions are kept apart by VER_TAG / outDS and by the broken_calo_*/ archives.
# TEST production: 6 pT-hat slices, pp beam only (first: pTH125_300), 10 files / 10k events / 50.6 GB (r17864: 54.9 GB).
# The previous test sample (Pb+Pb 2023 conditions, r17618, 6 slices) is
# grid_sub_pbpb23_test_sample.sh; its NTUPs now live in
# ~/usatlasdata/pythia_fullsim_hijing_overlay_test_sample_pbpb23/.
#
# AMI weights are the PYTHIA EVGEN's (docs/ami_weights.md). USER RULING 2026-10-15: the Pythia
# events of this TEST sample were (re)generated under evgen tag e8613 (802776-802781
# *.evgen.EVNT.e8613, Pythia8 v312) -> weights from ami_info_e8613/ (registry table A2). The FULL
# overlay production is simulated from the e8599 nPDF evgen (NOT regenerated) -> table A weights.
#
# Output file name is driven by TRIGRATES_OUTPUT_FILE and matches --extOutFile:
#   Pythia_5p36TeV_<beam>_hQCD_DiMu_pTH<lo>_<hi>.<OUT_TAG>.NTUP.root
#
# NTUP NAMING (user decision 2026-09-17). OUT_TAG = FullSimHIJINGOverlayPbPb<yy>.<cfg> where
# <cfg> = vtxz<z>mm_b<lo>_<hi>fm names the production CONFIGURATION on top of the isospin
# beam and pT-hat slice already in the sample name: the pinned vertex z in mm ('.' -> '_',
# sign kept) and the HIJING impact-parameter interval (the HITS "ip" range, ip0_5 -> b0_5fm).
# Pb+Pb 2024 requests FIVE z points -71.2 / -28.5 / -4.8 / 18.9 / 61.6 mm (x = -0.7,
# y = -0.6 mm always) x FOUR b intervals 0-5 / 5-9 / 9-12 / 12+ fm (the open one takes its
# HITS token when it exists); each point is its own dataset and its own NTUP -> one
# _submit line per (beam, slice, z, b). The reader side is
# Analysis/MuonObjectsParamsAndHelpers/FullSimSampleType.h (FullSimSampleFileTag /
# FullSimOverlayConfigTag) -- keep the two in step.
# History: jediTaskID 52568863 (VER_TAG Sep2026.v1) was submitted with the legacy tag
# FullSimHIJINGOverlayPP24 ("PP24" was wrong -- the sample is Pb+Pb 2024); its downloaded
# NTUP was mv'd to the new name on 2026-09-17. The GRID dataset keeps the old name.
# v2 was never submitted (the naming change landed without a resubmission).
# v3 (2026-09-22): the production contact RE-RAN the slice after the broken-calorimeter
# finding (tracking doc R1/R4). The input dataset changed tid52480369_00 -> tid52629267_00
# under the SAME r-tag r17864 and the SAME production request 71862 (PanDA recon 52480366 ->
# 52629263); the old tid is unregistered from Rucio. Nothing in the AMI tag, the release
# (Atlas-24.0.90) or the task record differs, so the NTUP name is unchanged too -- the
# productions are distinguished by VER_TAG / outDS and by the archived
# broken_calo_tid52480369/ directory, NOT by the file name.
# v4 (2026-09-29): NEW R-TAG r17913 (see header) -- the first genuine re-configuration.
# Input tid52733789_00; r17864's v3 input tid52629267_00 turned out to be a BIT-IDENTICAL
# re-run of tid52480369 (R8), so v3 and v1 describe the same numbers. The r17864 products are
# archived under broken_calo_r17864/ before this download so the (unchanged) NTUP name is free.
#
# Run from: SkimCode/run_pythia_fullsim_HIJING_overlay
# Setup:    source ../setup_25.sh && lsetup panda
# Monitor:  ../scripts/grid_monitor.sh --mode overlay <taskid>
#           (writes flat into ~/usatlasdata/pythia_fullsim_hijing_overlay_test_sample/)

# _cfg_tag <vtx z in mm, e.g. -71.2> <HITS ip range, e.g. 0_5>  ->  vtxz-71_2mm_b0_5fm
_cfg_tag() { echo "vtxz${1//./_}mm_b${2}fm"; }

COND_YEAR=24
# VER_TAG = skim-code / submission version, bumped on EVERY resubmission of the same input (a
# new OUT_TAG alone would already give a distinct outDS, but the version keeps the history
# linear: v1 = the legacy-tag task above, v2 = first submission under the new naming).
VER_TAG=Oct2026.v2   # v1 = the 5-slice submission of 2026-10-15 (see below)

_submit() {
  local sample="$1"     # e.g. pp_hQCD_DiMu_pTH125_300
  local inDS="$2"       # rucio scope:container
  local vtxz="$3"       # pinned vertex z [mm], as in the r-tag description
  local ip="$4"         # HIJING HITS impact-parameter token, e.g. 0_5
  local extra="${5:-}"  # optional extra pathena options (e.g. --excludedSite=...)
  local out_tag="FullSimHIJINGOverlayPbPb${COND_YEAR}.$(_cfg_tag "$vtxz" "$ip")"
  local fname="Pythia_5p36TeV_${sample}.${out_tag}.NTUP.root"
  local outDS="user.yuhang.NTUP.Pythia_5p36TeV_${sample}.${out_tag}.${VER_TAG}."
  pathena --trf "TRIGRATES_RUNMODE=ppmcfullsim_hioverlay24 TRIGRATES_OUTPUT_FILE=${fname} athena.py TrigRates_CA.py --filesInput=%IN --evtMax=%MAXEVENTS" \
          --inDS "${inDS}" \
          --outDS "${outDS}" \
          --mergeOutput \
          --nFilesPerJob 2 \
          --extOutFile "${fname}" \
          ${extra} \
          --excludeFile="clean.sh,vim_backup,test_r17618,test_r17662,test_r17663,test_r17864,test_r17864_tid52629267,test_r17913,mc23_5p36TeV,\*.root,\*.log"
}

# v1 Oct2026 (2026-10-15): the 5 remaining slices of the r17913 test production. DONE -- do not resubmit:
# jediTaskIDs pTH70_125 53089976, pTH40_70 53089989, pTH24_40 53090007, pTH14_24 53090017, pTH8_14 53090027.
_R=e8613_e8586_s4684_r17913_r17855
# _submit pp_hQCD_DiMu_pTH70_125 mc23_5p36TeV:mc23_5p36TeV.802780.Py8EG_A14_pp_hQCD_DiMu_pTH70_125.merge.AOD.${_R}_tid52843322_00 -71.2 0_5
# _submit pp_hQCD_DiMu_pTH40_70  mc23_5p36TeV:mc23_5p36TeV.802779.Py8EG_A14_pp_hQCD_DiMu_pTH40_70.merge.AOD.${_R}_tid52843335_00 -71.2 0_5
# _submit pp_hQCD_DiMu_pTH24_40  mc23_5p36TeV:mc23_5p36TeV.802778.Py8EG_A14_pp_hQCD_DiMu_pTH24_40.merge.AOD.${_R}_tid52843354_00 -71.2 0_5
# _submit pp_hQCD_DiMu_pTH14_24  mc23_5p36TeV:mc23_5p36TeV.802777.Py8EG_A14_pp_hQCD_DiMu_pTH14_24.merge.AOD.${_R}_tid52843374_00 -71.2 0_5
# _submit pp_hQCD_DiMu_pTH8_14   mc23_5p36TeV:mc23_5p36TeV.802781.Py8EG_A14_pp_hQCD_DiMu_pTH8_14.merge.AOD.${_R}_tid52843392_00 -71.2 0_5

# v2 Oct2026 (2026-10-16): pTH40_70 ONLY. v1 task 53089989 had 1/4 jobs done and 3 jobs `activated` (never
# started) at UKI-LT2-QMUL for ~9 h; finish + retry was refused ("exhausted": the cancelled jobs count as
# failures). Resubmitted with QMUL excluded (user: "you may kill the current one and submit a new one").
_submit pp_hQCD_DiMu_pTH40_70  mc23_5p36TeV:mc23_5p36TeV.802779.Py8EG_A14_pp_hQCD_DiMu_pTH40_70.merge.AOD.${_R}_tid52843335_00 -71.2 0_5 --excludedSite=UKI-LT2-QMUL

# r17913 pTH125_300: skimmed with VER_TAG Sep2026.v4 (jediTaskID 52785715) -- do not resubmit.
# _submit pp_hQCD_DiMu_pTH125_300 mc23_5p36TeV:mc23_5p36TeV.802776.Py8EG_A14_pp_hQCD_DiMu_pTH125_300.merge.AOD.e8613_e8586_s4684_r17913_r17855_tid52733789_00 -71.2 0_5
