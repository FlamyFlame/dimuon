# HIJING-overlay FULL: full analysis rerun on the re-merged frozen record 2026-12-15 (b0to12p incl. b > 12 fm)

Mode: **IMPLEMENTATION**. Opened 2026-12-16 (session "hijing skim"). Parents: `hijing_overlay_pbpb24_full_sample_skim.md`
(record `merging-record_frozen_20261215.txt`), `hijing_overlay_pbpb24_full_sample_ntp_qa.md` (NTP, event-geometry weights D7–D18),
`pbpb_overlay_full_efficiencies.md` (trigger chain, D25 switch list), `pbpb_reco_eff_ntrk_binning.md` (N_trk-class reco eff).

## Objective
User 2026-12-16: "Now that the HIJING overlay sample scheme has finished, redo the entire HIJING overlay analysis with the new dataset.
make sure the ip12+ data are used in the analysis (also in the nTrk HITight weighting) & all results are synced. no code or plot review
needed for regenerating the same plots with updated data."
User answers 2026-12-16: (1) OVERLAY ONLY — no Pb+Pb crossx / R_AA rerun. (2) N_trk^{HI Tight} weight: the FULL-RANGE weight (D18
procedure) for ALL analysis-relevant results; the centrality-class reco chain is LEGACY → move its results to a "legacy" directory,
do NOT rerun it (never used now; may be revived later for systematics).

## Autonomy Contract (ACTIVE — re-read on every compaction)
- Mandate: run autonomously to DONE; do NOT pause to confirm progress. Finishing a
  plan, a passing small test, or one pipeline stage is NOT a stopping point.
- Done = (1) NTP of all 5 production modes (pair, single_muon, mc_trig pair, mc_trig_single_muon_mupt4, reco_seeded) on config set
  b0to12p from `merging-record_frozen_20261215.txt`, allow_missing_slices false, ip12+ guard 53867003 active, hadded, cfgset_counts ==
  record per config (minus dropped Pythia duplicates); (2) event-geometry weights re-derived with the 4 b components (D18 full-range
  procedure, D16), new tag used by EVERY analysis-relevant consumer (trigger chain, N_trk-class reco eff incl. SF products, QA);
  event-geometry plots regenerated; (3) every analysis-relevant overlay product + plot set regenerated on the new NTP/weights (the
  enumerated list in §Scope, cross-checked by two independent enumerations), outputs sanity-checked, before/after census of the key
  numbers; (4) legacy centrality-class reco results moved to legacy dirs (not rerun); (5) docs (this doc, parents, INDEX), commits.
  NOT: Pb+Pb crossx / R_AA; no code/plot reviews for same-plot regeneration (user).
- Stop-and-ask = ANY physics-results-bending ambiguity (no fixed list; use judgment;
  when unsure whether an ambiguity is blocking, treat it as blocking → AskUserQuestion).

## Physics Procedure
Unchanged procedures of the parent docs; only the input changes:
1. **Input.** `merging-record_frozen_20261215.txt` (500 datasets, 10 411 959 events: 499 re-merged ATLHI-668 + 1 old; skim doc
   2026-12-15). Config set **b0to12p** = 5 z × {0–5, 5–9, 9–12, > 12} fm (efficiencies doc D25): b intervals uniform weight **1/4**,
   normalized per (beam, slice, b); isospin completion; one copy per Pythia event (ntp_qa §9); b12pfm merge tid ≥ 53867003 enforced.
2. **Event weight** = NTP weight × OverlayEvGeo::Factor: vertex-z hat fractions of the Pb+Pb 2024 data, raked per (slice, b) (D7/D7b/D7c,
   re-derived on this record — dynamic) × N_trk^{HI Tight} weight (D14 sum-then-smooth KDE, now 4 b components) over the FULL range:
   MC no centrality cut vs data FCal 0–80 % (D18; D16 = D18 with the 4th b). One tag for every chain (user 2026-12-16).
3. **MC centrality** = occupancy-matched OccupancyCentrality(N_trk) (D13), map re-derived from data (unchanged data selection).
4. **Downstream** = the procedures of `pbpb_overlay_full_efficiencies.md` (trigger: mu4 Step 1 + fits, Steps 2–4, ΔR fits D15/D18/D20/
   D22/D27/D31, closure, D30 applied) and `pbpb_reco_eff_ntrk_binning.md` (10 N_trk classes, truth/reco-binned, closures, SF products).
5. **Negative constraints.** No crossx / R_AA. Legacy centrality-class reco chain not rerun. No binning / procedure change. b > 12 fm is
   now a VALID b interval (the "12+ = b 0" exclusions of 2026-11 refer to the obsolete production only).

## Scope
(filled from the two independent enumerations, step 0)

## Design Decisions
- DD1 (user 2026-12-16): overlay only; full-range N_trk weight everywhere; legacy centrality-class reco → legacy dir, not rerun.

## Implementation Plan
0. [ ] Enumerate every overlay-FULL product/plot set (2 independent subagents, cross-check) → §Scope.
1. [ ] Code switch b0to12 → b0to12p (D25 switch list) + record 20261215 + OverlayEvGeo Key b = 3 + tags; rebuild NTP library; smoke test.
2. [ ] NTP Condor, 5 modes; hadd; checks.
3. [ ] Event geometry: MC inputs, MC refill (data reused), derive full-range weights (4 b), plots.
4. [ ] Backups of in-place products; legacy move; tags → new.
5. [ ] Reruns: driver trig/drfit/closure, N_trk reco eff (+SF), out-of-driver plotters, QA, studies per §Scope.
6. [ ] Census before/after; docs; INDEX; commits.

## Progress Log
### 2026-12-16 step 0–2 (session "hijing skim")
- Step 0: doc enumeration done (scratch enum_docs.md, merged into §Scope at step 5); code enumeration running.
- Step 1 code: FullSimOverlayProductionConfigSet + shell twin → b0to12p; OverlayEvGeo::Key base-4 (b index 0..3); kTrigTag = kDefaultTag =
  PbPbRecoEffNtrk::kWeightsTag = `frozen20261215_sumkde_full` (one tag, user).
- Step 2: Condor cluster 7674 (30 jobs, snapshot `logs/ntp_code_snapshot_frozen20261215`, OVERLAY_FARM_RECORD=merging-record_frozen_20261215.txt,
  ALLOW_MISSING_SLICES=false). 8 jobs threw at the entry check ("chained N != recorded") on BNL xrootd `[3012] Internal timeout` opens (each job
  opens every farm file at init); the check worked as designed. Intermittent: tid53926625 part01 / tid53199247 parts failed then opened; tid53927513
  part02 (pp pTH8_14 z 18.9 b 9–12) failed > 1 h through the door while NFS reads of the same file work. Retry driver (scratch ntp_retry_driver.sh)
  resubmits failed (mode, kin) with the same snapshot (cluster 7675 = round 1).

## Results & Observations

## Remaining Work

## Latest Stage
2026-12-16: step 0 + step 1 starting.
