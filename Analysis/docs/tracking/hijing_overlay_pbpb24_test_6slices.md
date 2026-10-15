# HIJING overlay Pb+Pb-2024 TEST sample, all 6 pT-hat slices (r17913, e8613): skim, download, analyze

## Objective

The Pb+Pb-2024-conditions HIJING-overlay test production (r17913, pinned vtx z = −71.2 mm,
b = 0–5 fm, pp beam only) now has all six pT-hat slices. pTH125_300 was skimmed and validated in
`hijing_overlay_pbpb24_test_sample_skim.md` (R10–R13). This doc: skim + download (bookkeeping) the
5 new slices, then produce the AMI-weighted analysis plot set on the 6-slice sample.

## Autonomy Contract (ACTIVE — re-read on every compaction)
- Mandate: run autonomously to DONE; do NOT pause to confirm progress. Finishing a
  plan, a passing small test, or one pipeline stage is NOT a stopping point.
- Done = (1) 5 new slices skimmed on the grid, downloaded + hadd-ed into
  `~/usatlasdata/pythia_fullsim_hijing_overlay_test_sample/` under the configuration-keyed NTUP
  names, entry counts = AOD event counts, bookkeeping (rucio/AMI records, merging-record) saved;
  (2) e8613 AMI weights in `ami_info_e8613/` wired into the code (new `PythiaEvgen`), used for ALL
  6 test slices incl. pTH125_300; e8599-for-the-FULL-overlay recorded in this doc + `ami_weights.md`
  + `pythia_fullsim_overlay.md`; TEMPORARY `allow_missing_slices` for pbpb24 removed;
  (3) NTP + RDF chain rerun on the 6-slice sample; (4) AMI-weighted plots, one clear directory tree:
  single-muon mu4 trigger efficiency MC vs Pb+Pb data in 0–5 % (+5–10 % if statistics allow);
  reco efficiency (truth- and reco-binned); detector response with bin-by-bin efficiency + purity;
  pair-pT distributions per pT-hat slice overlaid + summed (THStack); vertex z, d0, z0 + other
  sanity distributions; analogs of `bkg_mc_provenance_20260624/plots_tight/{category_stack_vs_data,
  provenance_stack_xsec}.png` with LINEAR y; (5) result plots through /review-plot; docs, INDEX,
  commits.
- Stop-and-ask = ANY physics-results-bending ambiguity (no fixed list; use judgment;
  when unsure whether an ambiguity is blocking, treat it as blocking → AskUserQuestion).

## Physics Procedure

1. **Motivation.** Validate the 2024-conditions overlay recipe (r17913) over the full pT-hat range
   before the full 4-beam production, and produce the Pb+Pb efficiency/response inputs on it.
2. **Weights.** Per-event weight w_s = σ_s · ε_filt,s / N_s [nb] of the PYTHIA EVGEN of slice s.
   **USER RULING 2026-10-15:** the test sample's Pythia events were generated under evgen tag
   **e8613** (Pythia8 v312, `*.evgen.EVNT.e8613`, DSIDs 802776–802781) → the TEST sample uses the
   e8613 AMI weights, for all 6 slices including pTH125_300 (which previously carried e8599).
   The FULL-size overlay production will use the existing e8599 nPDF evgen (4 isospins, nuclear
   PDF) as input — NOT regenerated with e8613 — so it uses the e8599 weights (`ami_info_nPDF/`).
   Isospin weight 1 (pp beam only).
3. **Steps** — the standard overlay chain, unchanged: NTP (`PythiaAlgCoreT`/`PythiaFullSimAnalysis`,
   truth-seeded Pythia-only muons, prob>0.5 exclusive barcode matching) → RDF hist filling →
   plotters. MC trig eff = Step-1 single-muon mu4 (truth-seeded, Pythia-only) in the FCal
   centrality bin (2023 calibration — known limitation, see sibling doc R12/R13).
4. **Negative constraints.** Never e8599 weights for the TEST sample; never e8613 for the FULL
   one. No HIJING truth muons in efficiencies. Binnings from ParamsSet / CommonEffcyConfig only.

## Context

New AOD datasets (all `e8613_e8586_s4684_r17913_r17855`):

| slice | DSID | tid |
|---|---|---|
| pTH125_300 | 802776 | 52733789 (already skimmed, Sep2026.v4) |
| pTH70_125 | 802780 | 52843322 |
| pTH40_70 | 802779 | 52843335 |
| pTH24_40 | 802778 | 52843354 |
| pTH14_24 | 802777 | 52843374 |
| pTH8_14 | 802781 | 52843392 |

e8613 EVNT AMI (fetched 2026-10-15, `pythia_truth_full_sample/pythia_5p36TeV/ami_info_e8613/`,
`fetch_ami_info_e8613.sh`):

| slice | DSID | EVNT events | σ [nb] | ε_filt | σ·ε_filt [nb] | e8599 σ·ε_filt | ratio |
|---|---|---|---|---|---|---|---|
| pTH8_14 | 802781 | 9900 | 4.8162e6 | 4.992413e-06 | 24.0445 | 23.7847 | 1.011 |
| pTH14_24 | 802777 | 10000 | 726100 | 4.482349e-05 | 32.5463 | 31.8904 | 1.021 |
| pTH24_40 | 802778 | 10000 | 100200 | 1.9033e-04 | 19.0711 | 19.3375 | 0.986 |
| pTH40_70 | 802779 | 10000 | 13862 | 5.625407e-04 | 7.7980 | 7.7192 | 1.010 |
| pTH70_125 | 802780 | 10000 | 1296.5 | 1.291428e-03 | 1.6743 | 1.6600 | 1.009 |
| pTH125_300 | 802776 | 200000 | 89.541 | 2.342314e-03 | 0.20973 | 0.2097 | 1.000 |

## Implementation Plan
1. [x] grid skim of 5 slices (`grid_sub_pbpb24_test_sample.sh`, VER_TAG Oct2026.v1) + grid_monitor
2. [x] code: `PythiaEvgen::e8613` (+ dir, DSIDs, mapping); drop pbpb24 `allow_missing_slices`
3. [x] docs: ami_weights.md, pythia_fullsim_overlay.md, memory
4. [ ] NTP + RDF (pipeline_pythia_fullsim_overlay.sh hijing, OVERLAY_YEAR=24) + single-muon/mc_trig modes
5. [ ] plots (see Done (4)), /review-plot
6. [ ] commit, INDEX

## Progress Log

### 2026-10-15 steps 1-3
- AMI: `ami show dataset info …evgen.EVNT.e8613` for 802776-802781 → `ami_info_e8613/` (table in Context).
  e8613 pTH125_300 = σ 89.541 nb / ε 2.342314e-3 = exactly the 2026-09-15 "AOD record" numbers.
- rucio record: `~/usatlasdata/pythia_fullsim_hijing_overlay_test_sample/rucio_record_r17913_5slices_20261015.txt`
  (each ~49 GB, 5-10 files).
- Skim: `SkimCode/run_pythia_fullsim_HIJING_overlay/grid_sub_pbpb24_test_sample.sh` VER_TAG **Oct2026.v1**
  (must be run as `cd SkimCode; source setup_25.sh; cd run_pythia_fullsim_HIJING_overlay; lsetup panda; bash grid_sub…`
  — sourcing `../setup_25.sh` from the run dir fails its `cd build_25`). Skim source unchanged since the
  pTH125_300 Sep2026.v4 skim. jediTaskIDs: pTH70_125 **53089976**, pTH40_70 **53089989**, pTH24_40 **53090007**,
  pTH14_24 **53090017**, pTH8_14 **53090027**. Log `grid_sub_oct2026_v1.log`. `grid_monitor.sh --mode overlay -i 10`
  (harness background), stdout `grid_monitor_oct2026_v1.out`.
- Code: `FullSimSampleType.h` `PythiaEvgen::e8613` (+ `PythiaEvgenName/ETag`, dir `ami_info_e8613/`, DSIDs 802776-802781);
  `FullSimSampleEvgen(t, is_test, pbpb_year)` → e8613 iff hijing ∧ TEST ∧ year 24. `PythiaAlgCoreT.c`: passes
  `overlay_pbpb_year`; NEW e-tag guard (AMI `version` must equal `PythiaEvgenETag`, since e8599/e8613 share DSIDs).
  ACLiC unit test of the mapping OK. Deleted the TEMPORARY `allow_missing_slices = (year==24)` in the 5 overlay run
  scripts + Condor worker.
- Docs: `ami_weights.md` (rule paragraph + table A2 + table C full-sample note), `pythia_fullsim_overlay.md`, memory.

## Results & Observations

## Remaining Work

## Latest Stage
2026-10-15: step 1 — submitting the grid skim of the 5 new slices.
