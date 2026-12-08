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

## Autonomy Contract (ACTIVE — re-read on every compaction)
- Mandate: run autonomously to DONE; do NOT pause to confirm progress. Finishing a
  plan, a passing small test, or one pipeline stage is NOT a stopping point.
- Done = (1) `TrigRates` supports a jet-only event filter + min-muon cut, new run mode `pp2024jet`, local test passes;
  (2) one-run grid test skim (run 488589) finished, downloaded, merged, validated (non-empty tree, jet + 2mu4 decision
  branches, per-muon/per-leg matching branches, ≥2 muons in every event, every event passes ≥1 filter chain) and yield
  reported; (3) full-sample grid skim (all remaining pp24 runs) submitted, finished, downloaded, merged, validated, under
  `~/usatlasdata/dimuon_data/pp_2024_jettrig/` (never touching `pp_2024/`); (4) SkimCode README (run mode + provenance)
  and this doc updated, committed.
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
- D3 (agent) Output naming `pp2024jetdata` outDS → `pp_2024_jettrig/data_pp24jet_partN.root`; grid_monitor gets an explicit
  branch BEFORE the `*pp2024*` match (that glob would otherwise map to `pp_2024/` and clobber nominal parts).

## Implementation Plan
1. C++ properties + run mode + grid_monitor mapping. [DONE]
2. Local test on a few hundred events of one AOD. [DONE]
3. Grid test, run 488589. Validate, yield. [RUNNING — task 54052019]
4. Full sample. [ ]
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

## Results & Observations
- R1 (2026-12-08, side finding, NOT this doc's scope → user) Run 488239 exists as two AOD datasets, f1529 and f1532, both
  LB 77–282 (145 LBs each); the nominal pp24 skim input lists contain BOTH. This would duplicate every 488239 event and is a
  candidate explanation of the 2.06× N_HLT_2mu4/L excess of 488239 (`data_per_run_signal_yield_qa.md` R2/R6/R7). Duplicate
  count in the nominal NTUPs (2026-12-08, `data_pp24_part3.root`, RunNumber 488239):
  1 682 478 entries, 841 239 unique eventNumbers → EVERY event duplicated exactly once, in all 139 LBs. This is exactly the
  2.06× N_HLT/L of 488239. Impact on pp24: +0.26 pb⁻¹-worth of events counted twice (≈ +0.07 % of the 395.8 pb⁻¹ sample) and
  the per-run QA outlier. NOT fixed here (nominal skim / NTupleProcessing is outside this doc) → reported to the user.

## Remaining Work
All steps.

## Latest Stage
Step 3: waiting for grid test task 54052019 (grid_monitor downloads/merges into pp_2024_jettrig/). Then validate → submit parts 2–4.
