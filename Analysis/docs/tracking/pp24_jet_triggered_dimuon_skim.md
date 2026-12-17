# pp24 jet-triggered dimuon skim (data cross-check of the MC ε_ΔR for 2mu4)

**Mode:** Implementation. **Created:** 2026-12-08.
**Related:** `pp24_dr_fit_plateau_reach_highpt.md` (MC ε_ΔR fits, high-pT tiers), `mc_trigger_efficiency.md`,
`pp24_trig_eff_hybrid_application.md`.

## Objective
USER 2026-12-07/08: the pp24 MC ε_ΔR for 2mu4 reaches ≈ 0.2 at small ΔR at high pair pT (×5 correction), and does not
cancel in R_AA (Pb+Pb uses mu4). Cross-check it with data. The nominal pp24 data skim is selected by muon triggers (biased
for 2mu4 studies), so skim pp24 `physics_Main` (there is no HardProbes stream in pp24) with the **OR of jet-only triggers**
and **≥ 2 reconstructed muons**, storing the 2mu4 decision and the per-muon / per-leg matching exactly as in the nominal skim.
Run a one-run test; if it looks good, run the full sample (no further permission needed).

## Autonomy Contract (DONE 2026-12-16 — items 1–6 met; further reviews skipped by USER for quota)
- Mandate: run autonomously to DONE; do NOT pause to confirm progress. Finishing a
  plan, a passing small test, or one pipeline stage is NOT a stopping point.
- Done = (1) `TrigRates` supports a jet-only event filter + min-muon cut, new run mode `pp2024jet`, local test passes;
  (2) one-run grid test skim (run 488589) finished, downloaded, merged, validated (non-empty tree, jet + 2mu4 decision
  branches, per-muon/per-leg matching branches, ≥2 muons in every event, every event passes ≥1 filter chain) and yield
  reported; (3) full-sample grid skim (all remaining pp24 runs) submitted, finished, downloaded, merged, validated, under
  `~/usatlasdata/dimuon_data/pp_2024_jettrig/` (never touching `pp_2024/`); (4) SkimCode README (run mode + provenance)
  and this doc updated, committed; (5) USER 2026-12-16: final 4 parts (part 3 incl. recovery) stored on
  BNL-OSG2_LOCALGROUPDISK (rucio rule OK) with the local path served from it; (6) USER 2026-12-16: the jet-sample analysis
  (`pipelines/pipeline_pp_jettrig_trig_eff.sh`, doc `pp24_jettrig_mu4_dr_data_check.md`) run in full on these files —
  NTuple processing → mu4 efficiencies → ΔR corrections to 2mu4 — outputs validated, its placeholders P1–P4 handled
  (/review-plot on the first real plot set).
- Stop-and-ask = ANY physics-results-bending ambiguity (no fixed list; use judgment;
  when unsure whether an ambiguity is blocking, treat it as blocking → AskUserQuestion).

## Physics Procedure (AUTHORITATIVE)
1. **Motivation.** Measure the 2mu4 pair efficiency in data in a sample whose selection is independent of the muon
   trigger, to compare with the MC ε1 ε2 ε_ΔR (or the MC pair efficiency) per (pair pT, η^pair, ΔR, sign) cell.
2. **Top-level.** ε^pair_data(cell) = N(pairs in cell, event passes 2mu4 [+ leg matching]) / N(pairs in cell), on events
   accepted by the jet-trigger OR. Prescales cancel in this ratio (prescaling is random, independent of the muons).
3. **Skim selection (this doc).**
   (a) Same GRL (`physics_ppref2024_all_good.xml`), cleaning, vertex cut, muon tools, calibrations and stored branches as the
       nominal `pp2024` mode; same `Muon_triggers` / `DiMuon_triggers` lists → identical decision + matching branches.
   (b) Event filter = OR (HLT isPassed) of the jet-only chains in `physics_Main` enabled in ≥ 1 good-GRL run
       (list in §Design D2). NOT the OR of all stored chains (that would admit muon-triggered events).
   (c) ≥ 2 reconstructed muons = entries in the `Muons` container (any author/quality, no pT cut), counted before any
       analysis selection; the analysis selection (Tight, pT, η, dp/p, …) stays downstream.
   (d) Jet-chain decisions are stored (`b_HLT_j…`, with L1 TBP/TAP/TAV) so the user can restrict to any subset later.
4. **Negative constraints.** No muon-containing chain (mu+jet, `HLT_mu4_j*`) in the filter. No b-tagging (`bgn260`,
   `boffperf`) chain in the filter (HLT GN2 inputs not verified muon-free) — their decisions are stored only. No
   calibration/PEB stream chains (LArCells, BeamSpot, CosmicCalo, EnhancedBias, L1Calo). Nominal `pp2024` mode output and the
   `pp_2024/` NTUPs must not change.

## Design Decisions
- D1 (agent) C++: two new `TrigRates` properties, both default OFF so every existing mode is byte-identical:
  `EventFilterChains` (string, "" = old behaviour) and `MinNumMuons` (int, 0 = off).
- D2 (agent, from the trigger-DB dump 2026-12-07, `~/usatlasdata/dimuon_data/trigger_menu/pp24_jet_chains/`) filter list:
  see the run mode `pp2024jet` in `SkimCode/scripts/TrigRates_CA.py`.
- D4 (USER 2026-12-08) Skim the FULL sample regardless of the test yield (no better unbiased sample exists); the offline
  MC/data comparison of the 2mu4 ε_ΔR is adapted to the available statistics. The test validates correctness, not yield.
- D5 (agent) Inputs = the nominal pp24 dataset list restricted to good-GRL runs; run 488239 uses f1529 ONLY: f1532 is a
  second Tier-0 processing of the SAME LBs 77–282 (both are in the nominal `InDstxt_PP2024_5p36TeV*.txt`, see R1).
  Parts: 1 = 488589 (test), 2 = 488474+488573, 3 = 488584+488534, 4 = 488456+488239+488210
  (`SkimCode/datasetnames/dec2026_jettrig_skim/`).
- D6 (USER 2026-12-09, relayed by the analysis-side session, `pp24_jettrig_mu4_dr_data_check.md`) pp2024jet also stores the
  per-event mu4 prescale: HLT_mu4_L1MU3V is prescaled in pp24 (total PS 1–25 in the good runs, 2588 in a few 488456 LBs), so
  the jet-sample single-muon mu4 efficiency weights each matched muon by the event's mu4 prescale (unbiased: prescaling is
  random and independent of the muon; a "not-prescaled" cut would be biased since the HLT prescale is only decided when L1
  fired). Implementation: TrigRates property `StorePrescaleChains` (default "" → nominal unchanged); pp2024jet =
  [HLT_mu4_L1MU3V, HLT_2mu4_L12MU3V] → `f_<chain>_prescale`, `b_<chain>_isPrescaled` (2mu4 = PS 1 reference).
  The full sample is submitted as **v2 for all parts incl. part 1** (the v1 part-1 test lacks the branch; validation only).
- D7 (agent, mirrors nominal `pp_2024/` → `user.yuhang:dimuon_rawskim_pp24`) LGD layout: rucio dataset
  `user.yuhang:dimuon_rawskim_pp24_jettrig` with files `data_pp24jet_part{1..4}.root`; upload to BNL-OSG2_SCRATCHDISK, rule
  to BNL-OSG2_LOCALGROUPDISK; then PER-FILE same-path swap inside `pp_2024_jettrig/` (each part → symlink to its
  /pnfs/.../LOCALGROUPDISK path; PFN prefix stripped generically `root://[^/]*/`, door port changed before); originals
  kept in `pp_2024_jettrig/backup_pre_lgd/` (deletion = USER). Whole-directory swap NOT used (the dir also holds the
  downloads and, later, the analysis outputs). Pre-flight 2026-12-16 all OK (proxy 81 h, /atlas/usatlas, LGD 16.9 TB free).
- D3 (agent) Output naming `pp2024jetdata` outDS → `pp_2024_jettrig/data_pp24jet_partN.root`; grid_monitor gets an explicit
  branch BEFORE the `*pp2024*` match (that glob would otherwise map to `pp_2024/` and clobber nominal parts).

## Implementation Plan
1. C++ properties + run mode + grid_monitor mapping. [DONE]
2. Local test on a few hundred events of one AOD. [DONE]
3. Grid test, run 488589. Validate, yield. [task 54052019 DONE 2026-12-09 01:00 UTC (~6 h); 846 709 events, 1.24 GB; VALIDATED 2026-12-10 (R4)]
4. Full sample. [DONE 2026-12-16 incl. part-3 recovery (task 54211899, merged); SUBMITTED 2026-12-10, v2, code f15fb79: 54071972 (p1 488589), 54071976 (p2 488474+488573), 54071979 (p3 488584+488534), 54071983 (p4 488456+488239 f1529+488210); 980 TB input]
5. Docs + commit. [ ]

## Progress Log
- 2026-12-08 step 1: `TrigRates.{h,cxx}`: properties `EventFilterChains` (replaces the keep decision by the OR of these
  chains; logs the resolved list; throws if none resolve) and `MinNumMuons` (Muons-container size, checked right after the
  trigger filter). `scripts/TrigRates_CA.py`: mode `pp2024jet` (env var only) = pp2024 + 39 filter chains + 10 b-jet chains
  stored only + MinNumMuons 2. `scripts/grid_monitor.sh`: `*pp2024jet*` → `pp_2024_jettrig/data_pp24jet_partN` before the
  `*pp2024*` branch. Compiled in build_25 (25.2.89). Submission: `run_24pp/grid_sub_jettrig.sh <part>`.

- 2026-12-08 step 2: local test, 3000 events of run 488589 lb0300 (streamed from INFN-NAPOLI): jet mode keeps 25 events
  (0.83 %), all 39 filter chains resolve (= intended list), every kept event passes the filter OR and has ≥ 2 muons.
  CLOSURE: same events with StoreAllEvents, filter off → offline (filter OR ∧ nμ ≥ 2) selects 25, identical eventNumbers;
  837 pass the jet OR alone; 562 muon-chain-only events correctly excluded. Nominal pp2024 mode on the same events: 1237 events,
  197 branches, all present in jet mode (jet mode adds only the jet decision branches, 393 total).
  /review-analysis-code APPROVED it.1 (log `.claude/logs/review-analysis-code-20261208-140826-pp24-jettrig-skim-filter.md`;
  INFO: validate grid output by the 39 "Event-filter Trigger" log lines / `b_HLT_j20_L1jJ20` branch, since a missing run-mode
  env var would silently run nominal). Committed f076cfc.
- 2026-12-08 step 3: grid test submitted, jediTaskID 54052019 (outDS user.yuhang.TrigRates.dimuon.pp2024jetdata.Dec2026.v1.part1.),
  task list `~/usatlasdata/dimuon_data/dec2026_jettrig_skim.txt`; `grid_monitor.sh -i 30` running (harness background).

- 2026-12-10 prescale branch (D6): local test in the nominal muon-triggered selection with StorePrescaleChains forced
  (LOCAL ONLY, 300 events): 48 mu4-passing events, all f_HLT_mu4_L1MU3V_prescale = 12 (DB total), none isPrescaled; 2mu4 PS = 1.
  /review-analysis-code APPROVED it.1 (`review-analysis-code-20261209-235036-pp24-jettrig-prescale-branch.md`). Commit f15fb79.
  USER 2026-12-10: no full-run re-test needed for an additive branch; run 488589 is resubmitted as part 1 of the full sample.
- 2026-12-10 full sample submitted (v2, 4 tasks above). Watcher: `/tmp/.../scratchpad/watch_tasks.sh` (pandaclient, 30 min,
  harness-owned, exits when all 4 are terminal), log `~/usatlasdata/dimuon_data/pp_2024_jettrig/watch_v2.log`.
  ETA from the test throughput (71 TB in ~6 h): ~1.5–3 days, tail-dominated by part 2 (427 TB).

- 2026-12-16 step 4: all 4 v2 tasks `done`, 101 556/101 556 files (finished Dec 14 12:00 – Dec 16 01:36 UTC). Downloaded +
  hadd → `pp_2024_jettrig/data_pp24jet_part{1..4}.root` (1.24/6.89/4.85/2.07 GB), entries 846 709 / 5 187 571 / 4 015 451 /
  1 666 900 = rucio event counts exactly. Validation (R6). Orphan check found 201 unmerged AODs (R7) → recovery task
  54211899 (`run_24pp/grid_sub_jettrig_recov.sh`, no --mergeOutput), watcher `watch_recov.sh` (harness background).

- 2026-12-16 recovery: task 54211899 done (201/201 AODs, 200 jobs, 200 outputs all in the dataset, input set = orphan list).
  24 774 events, all run 488534, 0 overlap with part 3; LBs 172–175/199–202 now ~2450 events each (neighbours alike) + 5
  partially lost LBs. Old part 3 → `pp_2024_jettrig/backup_pre_recov/`; new part 3 = hadd(old, recov) = 4 040 225 entries.
  Re-validation (valfull.C): all checks 0, run 488534 932/932 GRL LBs. FINAL SAMPLE: 846 709 / 5 187 571 / 4 040 225 /
  1 666 900 = 11 741 405 events. LGD upload started (`scratchpad/lgd_upload.sh`, dataset user.yuhang:dimuon_rawskim_pp24_jettrig).

- 2026-12-16 step 5 LGD: upload 4 parts → BNL-OSG2_SCRATCHDISK, dataset `user.yuhang:dimuon_rawskim_pp24_jettrig`, rule
  eaf62c6b3e124759bcd16aafb1703c68 → BNL-OSG2_LOCALGROUPDISK: REPLICATING 04:17 → OK 04:22. Local adler32 = rucio
  (597159ee / 73b2a939 / 8faf6629 / 73d368d2). Per-file swap (after the pipeline's NTuple stage finished): parts are now
  symlinks → /pnfs/usatlas.bnl.gov/LOCALGROUPDISK/rucio/user/yuhang/{3f/e6,00/47,0d/94,c4/2a}/data_pp24jet_partN.root;
  entries farm = backup (846 709 / 5 187 571 / 4 040 225 / 1 666 900). Originals in `pp_2024_jettrig/backup_pre_lgd/`
  (15 GB; deletion = USER); old part 3 in `backup_pre_recov/`; download dirs `dl_part*_v{1,2}/`, `dl_part3recov/`.
- 2026-12-16 step 6: analysis pipeline run (see `pp24_jettrig_mu4_dr_data_check.md` Progress Log 2026-12-16).

## Results & Observations
- R1 (2026-12-08, side finding, NOT this doc's scope → user) Run 488239 exists as two AOD datasets, f1529 and f1532, both
  LB 77–282 (145 LBs each); the nominal pp24 skim input lists contain BOTH. This would duplicate every 488239 event and is a
  candidate explanation of the 2.06× N_HLT_2mu4/L excess of 488239 (`data_per_run_signal_yield_qa.md` R2/R6/R7). Duplicate
  count in the nominal NTUPs (2026-12-08, `data_pp24_part3.root`, RunNumber 488239):
  1 682 478 entries, 841 239 unique eventNumbers → EVERY event duplicated exactly once, in all 139 LBs. This is exactly the
  2.06× N_HLT/L of 488239. Impact on pp24: +0.26 pb⁻¹-worth of events counted twice (≈ +0.07 % of the 395.8 pb⁻¹ sample) and
  the per-run QA outlier. NOT fixed here (nominal skim / NTupleProcessing is outside this doc) → reported to the user.

- R2 (2026-12-09) `f_HLT_mu4_L1MU3V_prescale` = getPrescale(TrigDefs::Physics) is the **TOTAL chain prescale (L1 × HLT)**:
  local test run 488589 LB 300 → 12.0 for all 25 events; trigger DB for that LB: HLT_mu4_L1MU3V HLT PS 3, L1_MU3V PS 4
  (HLT-only would read 3); `f_HLT_2mu4_L12MU3V_prescale` = 1 (DB: HLT 1, L1_2MU3V 1). DB total mu4 PS per good run
  (HLT × L1_MU3V over GRL LBs): 488210 {1}; 488239 {4}; 488456 {14.1 … 50, 2588}; 488474 {3.8 … 25}; 488534 {4.7 … 12};
  488573 {1 … 12}; 488584 {3.8 … 12}; 488589 {12}. Per-LB cross-check of the branch vs the DB on the full v2 output: pending.
- R3 (2026-12-09) The BigPanDA JSON API (`/task/<id>/?json`) now returns HTTP 401 → `grid_monitor.sh` reports every task
  "unknown" forever (affects every session using it). pandaclient `Client.getTaskStatus(<tid>)` works; download/hadd by hand.

- R4 (2026-12-10) v1 test output (task 54052019, run 488589, 140 files in `pp_2024_jettrig/dl_part1_v1/`; validation only,
  no prescale branch): 846 709 events, all pass the 39-chain OR, all nμ ≥ 2, 0 duplicate events, 388 LBs in [75, 465].
  GRL has 390 LBs; the 2 absent (140, 141) have NO files in the input AOD dataset (lb0139 → lb0142), so nothing was lost by the
  skim (nominal-normalization side note: those LBs are in the GRL). YIELD: 4224 events with ≥ 2 Tight muons
  (pT > 4.5 GeV, |η| < 2.4), 2041 of them pass 2mu4 (48 %). Highest-pT Tight pair per event, pair pT [GeV]:
  0–9: 1272, 9–27: 2449, 27–50: 419, 50–74: 61, 74–106: 20, 106–150: 2, > 150: 1 (all signs, no mass / quality / dp/p
  selection beyond Tight + pT + η). Run 488589 = 71 of 980 TB input (~7 %) → full sample ≈ ×14: ~850 / ~280 / ~30 events
  at 50–74 / 74–106 / 106–150 GeV before the analysis selection.

- Hand-off (2026-12-10, analysis-side session, `pp24_jettrig_mu4_dr_data_check.md` §Placeholders P1–P4): the analysis
  expects EXACTLY `pp_2024_jettrig/data_pp24jet_part{1..4}.root` (PPExtras.h kJetTrigFileBatchMax = 4) and the
  f_HLT_mu4_L1MU3V_prescale branch in EVERY part (it throws otherwise); `JetTrigCfg::kMu4PrescaleIsTotal = true` matches R2.
  Run 488456 total PS up to 2588 (P2b) — weight dominance check is the analysis side's; any LB exclusion = USER. Analysis
  pipeline `Analysis/pipelines/pipeline_pp_jettrig_trig_eff.sh` is NOT part of this doc's Done (skim only).

- R5 (2026-12-11) The 4 v2 tasks have been `throttled` since submission (0/101 556 files): the user's PanDA queue holds 253 active
  HIJING-overlay NTUP tasks (209 throttled, 37 scouting, 7 running; 50.8k files left, still being submitted by another
  session). USER 2026-12-11: WAIT, overlay first; do not suspend anything. Overlay drain rate ≈ 12.5k (Dec 10) / 19.3k
  (Dec 11) files/day → overlay backlog clears ≈ Dec 13–14 if no more is submitted; jet skim (101.6k AODs; test ran 7034 in
  ~6 h) then needs ~3–4 days → ETA ≈ Dec 16–18 (PanDA throttling is not strictly FIFO, so it may start earlier, interleaved).

- R6 (2026-12-16) Full-sample validation (`scratchpad/valfull.C`): every event passes the 39-chain OR and has nμ ≥ 2 (all
  parts); f_HLT_mu4_L1MU3V_prescale present in every part; 0 duplicate (run, event) across parts; 0 events outside GRL LBs;
  **f_HLT_mu4_L1MU3V_prescale = DB total (HLT × L1_MU3V) for the event's (run, LB) in EVERY event** (0 mismatches,
  rel. tol. 1e-3; 2mu4 = DB 1, 0 mismatches) → completes the R2 per-LB cross-check. GRL LBs without events: 30, of which
  16 have NO AOD file (488210 144/232, 488573 302–309/1434–1436, 488584 486/539/657, 488589 140/141), 4 have one AOD with
  36–315 events (488210 231/265/272, 488584 540: expected 0–3 kept events) and 8 are run 488534 172–175/199–202 with 20 AODs
  (~314k events) each → lost (R7).
- R7 (2026-12-16) JEDI --mergeOutput ORPHANS (memory reference_jedi_mergeoutput_orphans): job specs via pandaclient
  (`getJediTaskDetails` + `getFullJobStatus`; BigPanDA is 401): part 3 has 50 of 15 826 finished jobs whose EXT0 output stayed
  `ready` (never merged) = 201 of 34 303 AOD files (0.59 %), all run 488534; parts 1/2/4: 0 orphans. Files listed in
  `SkimCode/datasetnames/dec2026_jettrig_skim/InputFileList_PP2024jet_part3recov.txt`. The loss is random in events (whole
  AOD files), so it does not bias an efficiency; it is recovered anyway: re-skim → dedup on (run, event) vs part 3 → hadd into
  part 3 (local file; keeps the analysis' 4-part layout).
- R8 (2026-12-16) Full-sample YIELD (before recovery): 11 716 631 events; 58 738 with ≥ 2 Tight muons (pT > 4.5 GeV,
  |η| < 2.4), 28 572 of them pass 2mu4. Highest-pT Tight pair per event [GeV]: 0–9: 18 256, 9–27: 33 860, 27–50: 5 568,
  50–74: 786, 74–106: 204, 106–150: 33, > 150: 31 (all signs; no mass / dp/p / signal selection).

## Remaining Work
All steps.

## Latest Stage
DONE 2026-12-16: skim (11 741 405 events, validated), LGD storage (rule OK, symlinks), analysis pipeline run (results in pp24_jettrig_mu4_dr_data_check.md R4/R5). Open USER items: delete local backups `pp_2024_jettrig/backup_pre_lgd/` (15 GB) + `backup_pre_recov/` + `dl_*` dirs; nominal pp24 run-488239 duplication is fixed by another session (memory).
