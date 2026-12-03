# R_AA with real Run-3 Pb+Pb efficiencies (overlay + data iso mu4) and the 12-01 pp efficiencies — PRELIMINARY

**Created:** 2026-12-03 · **Mode:** Implementation · Session "RAA update".
Parents: `pbpb_overlay_full_efficiencies.md` (D18–D26, R13), `pbpb_mu4_ctr_isotonic_fit.md` (split_sb_d03),
`pp_crossx_propagation_202611.md` (pp crossx/SF_2024 product), `pp24_mc_effs_rerun_additional_samples.md` (12-01 pp products),
`raa_from_rdf_crossx.md` (R_AA equation, RAA_plotting mode 6), `pp24_trig_eff_hybrid_application.md` (pp hybrid D1–D3).

## Objective
USER 2026-12-03: propagate the most recent pp and Pb+Pb efficiencies into R_AA (rough numbers + pT / centrality / η^pair dependence with
real Run-3 Pb+Pb efficiencies instead of the placeholder). Preliminary: the efficiency procedures are not final. Rerun the SAME plots
(no new plots → no /review-plot); /review-analysis-code for the wiring.

## Autonomy Contract (ACTIVE — re-read on every compaction) — status 2026-12-03 ~04:40: (b)(c)(d)(f) met; (a) BLOCKED (R2); (e) ESCALATED (R5/R6); stopped for the USER per the blocked-piece rule
- Mandate: run autonomously to DONE; do NOT pause to confirm progress. Finishing a
  plan, a passing small test, or one pipeline stage is NOT a stopping point.
- Done = (a) pp24 crossx norw refilled (12-01 fits from the pre_reach backup, SS own series, D12 cell) + census checked;
  (b) overlay ε^{reco,SF_2024} products for 6 classes (identity check passed); (c) Pb+Pb 23/24/25/26 nominal + ss_subtr refilled with
  the real efficiencies + survival N_evt correction, outputs fresh/filled, census checked; (d) replots: R_AA set (RAA_plotting),
  Pb+Pb crossx/T_AA yields (+ trig-corr sanity, per-year yield consistency), pp crossx stage 6–7, pp data/MC comparison (stage 8);
  (e) /review-analysis-code on the wiring APPROVED; (f) results (numbers: R_AA levels, pT / centrality / η^pair dependence,
  old→new ratios) in Results; docs, INDEX, commits; worktree merged or left on its branch with the reason stated.
  If a piece blocks (USER 2026-12-03): stop THAT piece, document it, finish everything not depending on it — no improvised physics choice.
- Stop-and-ask = ANY physics-results-bending ambiguity (no fixed list; use judgment;
  when unsure whether an ambiguity is blocking, treat it as blocking → AskUserQuestion).

## Physics Procedure (AUTHORITATIVE)
### 1. Motivation
The Pb+Pb crossx on disk (2026-10-13/20) uses per-year coarse-q·η mu4 fits, NO ε_ΔR, and the pp-anchored SF_2022 reco placeholder; the pp file
(2026-11-24) predates the 12-01 additional-sample efficiencies. R_AA mixes them.
### 2. Top-level equation
R_AA(X, c) = [1/(⟨T_AA⟩_c N_evt,c)] dn_AA/dX / dσ_pp/dX, both sides corrected per pair by w = w_trig · w_reco (raa_from_rdf_crossx.md §2).
- **pp** (unchanged procedure, 12-01 inputs): w_trig = 1/ε^pair_2mu4, region A (9–74.24 GeV) ε1 ε2 ε_ΔR(ΔR; pair pT, 9 signed η^pair cells,
  SIGN), region B (≥ 74.24 GeV) single-value ε^pair_MC(SIGN, signal window) × SF1 SF2; w_reco = 1/ε^{reco,SF_2024} norw.
- **Pb+Pb** (NEW wiring): w_trig = 1/min(ε^pair, 1),
  ε^pair = ε_ΔR^(4)(ΔR) (ε1 + ε2) − ε1 ε2 ε_ΔR^(3)(ΔR)   (union, overlay D10; the MC closure expression),
  ε_i = Pb+Pb DATA mu4 T&P fit of the pair's YEAR, centrality class, charge, 0.1 q·η: isotonic `split_sb_d03` (applied as every
  Mu4FineQEta fit: x clamped to [first measured point, TF1 xmax], min(ε, 1)); ε_ΔR^(3/4) = overlay FULL fits, 2 |η^pair| cells
  (barrel < 1.0 / endcap 1.0–2.2, `nocorr_2eta`), form polyu_enh_rp05; w_reco = 1/ε^{reco,SF_2024}_c(reco pT, η^pair, m) of the
  overlay FULL (D26 weights, occupancy centrality, fine pT + ln-pT interp, numerator R^all, NO reweighting), class c = the data pair's class.
### 3. Steps
(a) pp: SAME-SIGN pairs on their OWN numbers — region A SS ε_ΔR fits (expo → interp, no polynomial cells, user 2026-09-17), region B SS
    single value (`h_paireff_*_ss_sig`); replaces D2 (SS-on-OS). ΔR fits = the 12-01 products, read from
    `pythia_fullsim_full_sample/mc_trig_eff/backup/pre_reach_constraint_20261203/` (the nominal files were overwritten 2026-12-03 by the
    in-progress plateau-reach session; its work is NOT used). Refill norw only.
(b) Pb+Pb OS ε_ΔR cell sources (both steps from the SAME source; "accepted" = S3 AND S4 accepted = JOINT rejection):
    pair pT < 36.7 GeV, both cells: own class; 36.7–52.23 barrel: units 0–10 / 10–20 / 20–80 %; 36.7–52.23 endcap: 0–80 %;
    52.23–74.24 barrel: 0–80 %; 52.23–74.24 endcap: ε_ΔR = 1; ≥ 74.24 GeV both cells: ε_ΔR = 1 (USER 2026-12-03).
    Below 52.23 GeV a jointly-rejected unit takes the MEAN of its two neighbouring units (centrality order) when both are jointly
    accepted, else the fit of the single jointly-accepted neighbour (edge class, USER 2026-12-03), else ε_ΔR = 1 (census, loud).
    52.23–74.24 barrel rejected → ε_ΔR = 1.
(c) Pb+Pb SS ε_ΔR: the per-pT 0–80 % SS fits, barrel/endcap, joint S3/S4 rejection (overlay D20 (iv); preliminary), with the SAME
    high-pT restriction as OS (D10): applied below 52.23 GeV and in the 52.23–74.24 barrel only, ε_ΔR = 1 elsewhere.
(d) Pb+Pb ε^{reco,SF}: the pp SF-cells procedure on the overlay FULL migration population (same cuts / weights / centrality; identity
    check vs the migration file), SF_2024 MuonRecoSFMap at reco (pT, η, φ), pT < 5 GeV → [5,6) bin; builder with_sf per class.
(e) Refill: pp norw; Pb+Pb 23/24/25/26 nominal (+ ss_subtr pass). Rerun the existing plots: R_AA (RAA_plotting), Pb+Pb crossx
    (plot_single_b_crossx_pbpb), pp crossx stage plots.
### 4. Negative constraints
- No new binnings; no reweighting (pp or Pb+Pb); no change to fit files or to the overlay MC-only products; no plateau-reach pp fits.
- The 2024 overlay efficiencies (trigger ε_ΔR, reco) are applied to every Pb+Pb year (only one overlay sample) — a stated limitation.
- Never a silent fallback: every product is stamped and checked; uncovered cells are counted and printed.

## Design Decisions
- D1 (USER 2026-12-03) mu4: per-year split_sb_d03 (not the 24+25+26 combined fit).
- D2 (USER 2026-12-03) OS high pT: no ε_ΔR ≥ 74.24 GeV and in the 52–74 endcap; 52–74 barrel 0–80 % rp05 fit. Supersedes D21 (option B)
  for this propagation only.
- D3 (USER 2026-12-03) edge / one-sided backup = the single accepted neighbour.
- D4 (USER 2026-12-03) pp refill on the 12-01 products; pp SS own numbers (fits < 74, single value ≥ 74).
- D5 (USER 2026-12-03) Pb+Pb ΔR = 2 |η^pair| cells; pp ΔR = 9 η^pair cells.
- D6 (agent) ε^pair capped at 1 for data (as pp); counted.
- D8 (USER 2026-12-03) INCLUDE the Pb+Pb event-selection survival N_evt correction (crossx factor ÷ S_bin per year and class,
  `pbpb_pileup_survival_ctr_binned.md`; its uncommitted PbPbBaseClass.h hunk + Utilities/PbPbPileupSurvival.h + PbPbCentralityBins.h
  brought into the worktree, reviewed with this wiring). CSVs 2026-11-13 (after the last event-selection change).
- D9 (USER 2026-12-03, clarification) pp ΔR: SS uses its OWN fits below 74.24 GeV (SS cascade expo → interp, no polynomial cells);
  OS and SS both single value above 74.24 GeV, each its own sign's number.
- D10 (USER 2026-12-03) Pb+Pb SS follows the OS high-pT restriction (§3c).
- D11 (USER 2026-12-03) interior class with one neighbour also rejected → the one accepted neighbour (as edge classes).
- D12 (USER 2026-12-03) pp SS region-A cell [36.74, 52.23) × η^pair [2.0, 2.2) has NO accepted SS fit (expo rejected, interp C = 0.43
  unusable; 12-01 fits) → that ONE cell uses its OS ε_ΔR (old D2), counted and stated.
- D13 (USER 2026-12-03) replots: R_AA set, Pb+Pb crossx/T_AA yields (+ sanity), pp crossx stage 6–7, pp data/MC stage 8. If blocked:
  stop that piece, finish the rest.
- D7 (agent) code isolation: git worktree `dimuon_codes_wt_raa` (branch raa_update_202612) — the main checkout carries uncommitted sibling
  edits in the same evaluator headers.

## Implementation Plan
1. pp SS own + fit-dir override (§3a) → refill norw. /review-analysis-code
2. Overlay SF cells filler + builder with_sf (§3d) → 6 products. /review-analysis-code
3. Pb+Pb crossx wiring (§2, §3b, §3c): mu4 iso loader, PbPbPairTrigEffCrossxEvaluator, reco SF evaluator per class. /review-analysis-code
4. Refill Pb+Pb 4 years (+ss_subtr); rerun plots (§3e); numbers → Results.
5. Docs, INDEX, merge, commit.

## Progress Log
- 2026-12-03 step 1 code: worktree `/usatlas/u/yuhanguo/workarea/dimuon_codes_wt_raa` (branch raa_update_202612 at b87897c).
  DrCorrectionCrossxEvaluator::Load(+sign_in); PairTrigEffCrossxEvaluator per-sign series dr[2]/sv[2]/sv_fallback[2]/route_b[2]
  (LoadSign; SS pair → [1]); dr_correction_sample_cfg.h: DrCorrFitDir (env MCTRIGEFF_DRCORR_FIT_DIR, must lie inside the sample's
  mc_trig_eff/), DrCorrCrossxSignFor / PairTrigEffCrossxSignFor; RDFBasedHistFillingPP stamps trig_dr_fit_dir + trig_same_sign.
  pp backup: pp_2024/backup/histograms_real_pairs_pp_2024_2mu4_nominal_pre_raa202612_20261124.root. pp refill norw RUNNING
  (MCTRIGEFF_DRCORR_FIT_DIR=.../backup/pre_reach_constraint_20261203/dr_correction/).
- 2026-12-03 step 1: first pp refill THREW (SS region-A cell [36.74,52.23) × [2.0,2.2) no accepted SS curve) → nominal file restored
  from backup; D12 implemented (DrCorrectionCrossxEvaluator route kBorrowOS for the named SS cell; PairTrigEffCrossxEvaluator serves it
  with dr[0]); refill relaunched (log `<scratchpad>/pp_refill_norw_2.log`).
- 2026-12-03 INPUT DRIFT: session "pbpb dR fits" (D27 of pbpb_overlay_full_efficiencies.md, USER 2026-12-03: ε_ΔR capped at f(x₁)
  below the first fitted ΔR point; fitted parameters / acceptance unchanged) is rewriting EVERY overlay ΔR fit file in place since 03:30
  (no backup of the 12-02 D26 set). Plan: wait for its fit stage, FREEZE a snapshot copy in
  `pythia_fullsim_hijing_overlay_full_sample/mc_trig_eff/frozen_raa202612_dr_correction/`, read it via MCTRIGEFF_DRCORR_FIT_DIR
  (stamped `pbpb_dr_fit_dir`). The Pb+Pb ε_ΔR used here therefore INCLUDE the D27 low-ΔR cap. The census R1 was taken on a mix (test ran during the refit) → redo.
- 2026-12-03 step 4 DONE: Pb+Pb 23/24/25/26 nominal + OS−SS refilled (logs `<scratchpad>/pbpb_fill_YY.log`, `pbpb_ss_subtr_YY.log`); old
  files in `pbpb_20YY/backup/pre_raa202612/`. Census 2024: 232300 trig evaluations, 89009 SS (88 in D10-uncorrected cells), OS S3 sources
  own 141248 / mean 462 / single neighbour 1295 / unity 286, ε^pair capped at 1: 9049 (3.9 %); reco: 3D cell 99.998 %, m-clamped ~70 %
  (generic pairs outside the window; pp 74 % identical behaviour), ε>1 reco cells hit ≤ 8 evaluations per class per year.
  Replots: plot_single_b_crossx_pbpb (nominal + SS_subtr, + pt_120), plot_crossx_trig_corr_sanity(true), plot_crossx_reco_eff_stages(true),
  plot_pbpb_per_year_yield_consistency, RAA_plotting — 236 PNGs fresh, 0 errors. Old PNGs: plots/single_b_analysis/backup_pre_raa202612/
  (+ RAA/backup_pre_raa202612/). Stale labels fixed: RAA legend "reco-eff + T_AA: PLACEHOLDERS" → "T_AA: PLACEHOLDER"; reco-stage Pb+Pb
  "(Run 2 placeholder)" → "(overlay MC)" (both replotted). pp stage 6–8 NOT replotted (pp nominal unchanged → identical plots).
- 2026-12-03 step 6 (12:07-12:15, user: final pp dR rules D11 of pp24_dr_fit_plateau_reach_highpt.md, NO reviews, ASAP): R2 BLOCK RESOLVED by
  D11 (own fit 9-150 GeV, cascade own 9-eta -> own 3-|eta| -> other sign). Wiring fdaa703 checked against the rules by hand. My branch
  re-made as raa_merge_final (pp SS commit ade8fe3 DROPPED, superseded by D11; only the MCTRIGEFF_DRCORR_FIT_DIR helper kept) and merged
  into master (fbda506). pp refilled norw + rw_smooth + rw_interp (stages 5-8 run directly: pipeline stages 1-4 fail on 10 EMPTY
  per-batch hists_cut_acceptance_pp_2024_part*_2mu4_mindR_0_02.root files of 10-14, and their hadd would clobber the combined file).
  Cascade census: OS own-9eta 1001905, own-3|eta| 8; SS own-9eta 277776, own-3|eta| 2, other-sign 9-eta 1, other-sign 3-|eta| 1;
  NONE 0. Replots: pp24 crossx (+pt_120), sanity, MC/data (20 PNGs), R_AA (15). Snapshot of the fits used:
  pythia_fullsim_full_sample/mc_trig_eff/backup/used_raa202612_final_rules/; old pp outputs pp_2024/backup/pre_final_rules_20261203/.
  R_AA (9-150 GeV) 0-5 % 0.405, 5-10 0.440, 10-20 0.485, 20-30 0.521, 30-50 0.587, 50-80 0.744 (vs 11-24 pp: <=0.3 % below 74 GeV;
  high-pT bins move within their large errors). R5/R6 caveat unchanged.
- 2026-12-03 step 5: code committed on worktree branch `raa_update_202612` (ade8fe3 pp SS series + frozen-fit dir; a0144e5 overlay SF reco
  products; b238342 Pb+Pb real-efficiency wiring; e3e3c5d survival correction (other session's code, D8); 1f9004d stale figure labels).
  NOT merged into master: master gained 0a6b372c (plateau-reach session: SS dR fits in region A, region B still D2, region-B mode switch) —
  the SAME pp trigger files and a DIFFERENT pp SS procedure in region B → the merge resolution changes pp physics = USER decision; also
  PbPbBaseClass.h survival hunk + PbPbPileupSurvival.h / PbPbCentralityBins.h are still uncommitted/untracked in the main checkout (owner:
  pbpb_pileup_survival_ctr_binned.md session). The Pb+Pb outputs on disk were produced by this branch's code (stamped). Review log:
  .claude/logs/review-analysis-code-20261203-041500-raa-real-pbpb-effs-wiring-v2.md (the first log file was overwritten by a sibling via the
  shared active-session.txt). Worktree `/usatlas/u/yuhanguo/workarea/dimuon_codes_wt_raa` kept until the merge decision.
- 2026-12-03 step 3: D10 (SS restriction) in PbPbPairTrigEffCrossxEvaluator; filler compiles (ACLiC, private build dir); evaluator test OK (R1).
- 2026-12-03 step 2 DONE (subagent; scratch merged verbatim below, then deleted): overlay ε^{reco,SF_2024} products for 6 classes,
  identity vs migration files ≤ 1e-15; per-class Tight ε^{reco,SF} 0.341 / 0.365 / 0.390 / 0.418 / 0.430 / 0.436 (0–5 … 50–80 %),
  ⟨SF1SF2⟩ = 0.9486 in every class (pp SF map, no centrality dependence). Pre-existing cells with ε > 1 (up to 5.4, 20–30 % Tight).
<details><summary>_sub_overlay_sf_1.md (verbatim)</summary>

# _sub_overlay_sf_1 — overlay FULL SF_2024 reco-binned pair reco eff (per ctr class)
Worktree W=/usatlas/u/yuhanguo/workarea/dimuon_codes_wt_raa/Analysis (no git).

## Step 0 (done): reading
- Overlay NTP: /usatlas/u/yuhanguo/usatlasdata/pythia_fullsim_hijing_overlay_full_sample/muon_pairs_pythia_fullsim_hijing_overlay_pbpb24_no_data_resonance_cuts_cfgset_b0to12.root
  (mtime 2026-11-26; muon_pair_tree_sign2 N=3477499; m1/m2.{pt,eta,phi} Float_t present; weight Double_t; ntrk_HItight, avg_centrality Int_t)
- Migration files (D26, 2026-12-02 21:29-21:43) stamps: pair_pt_binning=pair_pt_reco_effcy_bins, reweight=none,
  centrality="Occupancy centrality 0-5 %: avg_centrality in [0, 5) on every leg (T, R, M)", overlay_event_geometry_weight=frozen20261125_sumkde
- MC-only reco-binned ctr0_5: eps_incl tight 0.359647, medium 0.392562
- ctr_bin 0..5 = 0-5,5-10,10-20,20-30,30-50,50-80 (pipeline run_pbpb_overlay_mc_efficiencies.sh CTR_BINS)

## Step 1 plan: code
- cfg.h: SFCellsFile(), RecoBinnedSFFile() helpers; comment update (SF for overlay FULL).
- fill_pp24_fullsim_pair_reco_sf_cells.C -> core FillPairRecoSFCells(S); pp entry unchanged behaviour.
  Overlay: ApplyPair(df, in_file) (nominal, no study arg) + avg_centrality in [lo,hi) filter exactly as migration filler;
  require migration stamp (RequireStamp) + centrality TNamed equal; write centrality + overlay_event_geometry_weight stamps.
  Refuse overlay_test and _ptcoarse.
- new fill_overlay_fullsim_pair_reco_sf_cells.C entry (year, ctr_bin).
- builder: lift guard for overlay FULL only; RequireStamp + write stamp for with_sf too.
- overlay builder entry: append with_sf arg (default false; pipeline call unchanged).

## Step 1 (done): code edits
- cfg.h: SFCellsFile(), RecoBinnedSFFile(), SFAllowed() (pp_full | overlay FULL fine axis); comment updated.
- fill_pp24_fullsim_pair_reco_sf_cells.C: core FillPairRecoSFCells(S) + CentralityStamp(S); overlay: ApplyPair + ctr filter, RequireStamp + centrality check on migration file, writes centrality + overlay_event_geometry_weight stamps (overlay only). pp entry = FillPairRecoSFCells(GetPairRecoEffSample("pp_full")); pp output keys/stamps unchanged.
- NEW fill_overlay_fullsim_pair_reco_sf_cells.C(year, ctr_bin).
- build_pp24...: guard -> SFAllowed(); RequireStamp + stamp write now also for with_sf; paths via helpers.
- build_overlay...: appended arg with_sf=false (pipeline call unchanged).

## Step 2 plan: run ctr0 fill + build, then 1..5 in background loop. Logs in scratchpad/logs/

## Step 2 results ctr0 (0-5 %)
- fill: <SF1SF2>_R tight 0.94883, medium 0.98213; identity max rel diff <= 5.4e-16 (T, R/TR/M tight+medium)
- build SF: closure T/TR vs RDF _ctr0_5 legs <= 5.9e-16; tight eps_SF incl 0.34124 +- 0.00288 (MC-only 0.359647 -> ratio 0.9488); medium 0.38555 (MC-only 0.392562); cells 525/540; evaluator readback OK
- outputs: reco_eff/pair_reco_sf_cells_hijing_overlay_pbpb24_full_ctr0_5.root, pair_reco_eff_reco_binned_sf_hijing_overlay_pbpb24_full_ctr0_5.root
- ctr 1-5 running in background (logs scratchpad/logs/{fill,build}_k.log)

## Step 3 results, all classes (tight; identity max rel diff over T,R,TR,M both WPs; builder closure T/TR vs RDF _ctr legs all <= 1.1e-15)
| class | <SF1SF2>_R T / M | eps MC-only T | eps SF T (+-) | SF/MC | cells meas. | identity max |
| 0-5   | 0.94883 / 0.98213 | 0.35965 | 0.34124 +- 0.00288 | 0.94883 | 525/540 | 5.4e-16 |
| 5-10  | 0.94864 / 0.98211 | 0.38429 | 0.36455 +- 0.00259 | 0.94864 | 528/540 | 6.1e-16 |
| 10-20 | 0.94886 / 0.98225 | 0.41121 | 0.39018 +- 0.00214 | 0.94886 | 528/540 | 6.2e-16 |
| 20-30 | 0.94866 / 0.98242 | 0.44112 | 0.41848 +- 0.00212 | 0.94866 | 532/540 | 6.1e-16 |
| 30-50 | 0.94854 / 0.98240 | 0.45334 | 0.43001 +- 0.00174 | 0.94854 | 535/540 | 8.0e-16 |
| 50-80 | 0.94859 / 0.98222 | 0.46008 | 0.43642 +- 0.00243 | 0.94859 | 529/540 | 9.9e-16 |
Medium eps SF: 0.38555, 0.41209, 0.43922, 0.46990, 0.48476, 0.49200.
Evaluator Load(path, true, true, "") OK for all 6 (scratchpad/evcheck.C); stamps overlay_event_geometry_weight=frozen20261125_sumkde + centrality present.
Migration + MC-only products untouched (mtimes 12-02). SFAllowed: pp_full 1, pp 0, overlay 1, overlay_test 0, overlay _ptcoarse 0. pp SF paths unchanged.
DONE.

</details>
- 2026-12-03 step 2 delegated (subagent, scratch `<scratchpad>/_sub_overlay_sf_1.md`): overlay SF cells + builder with_sf.
- 2026-12-03 step 3 code: Utilities/PbPbPairTrigEffCrossxEvaluator.h (NEW; §3b/§3c); RDFBasedHistFillingPbPb.cxx: OpenPbPbRealEfficiencies,
  PbPbPairTrigEff at all 4 effcy_pair sites, PbPbRecoEffPair → overlay SF product per class, OpenEffcyPtFitFile → per-year
  iso split_sb_d03 (stamp + count checks), provenance TNamed; RDFBasedHistFillingData.cxx s_mu4_eval_min (first measured point clamp).

## Results & Observations
### R4 R_AA with real Pb+Pb efficiencies (PRELIMINARY; pp = the 2026-11-24 norw file, see Remaining Work)
Macro `<scratchpad>/raa_numbers.C` = RAA_plotting mode-6 combination (years L-weighted, OS−SS both sides). new [old = 2026-10-13/20 Pb+Pb
files: placeholder reco, no-correlation trigger, no survival].
| class | 9–12.8 | 12.8–18.2 | 18.2–25.8 | 25.8–36.7 | 36.7–52.2 | 52.2–74.2 | 74.2–105.5 | 105.5–150 | 9–150 GeV |
|---|---|---|---|---|---|---|---|---|---|
| 0–5 % | 0.375 [0.252] | 0.402 [0.300] | 0.443 [0.337] | 0.498 [0.370] | 0.666 [0.462] | 0.673 [0.451] | 0.89±0.18 [0.53] | 0.9±0.7 | 0.404±0.003 [0.290] |
| 5–10 % | 0.394 [0.303] | 0.455 [0.355] | 0.495 [0.402] | 0.542 [0.441] | 0.609 [0.482] | 0.536 [0.456] | 0.96±0.19 [0.71] | 4±2 | 0.439±0.004 [0.344] |
| 10–20 % | 0.449 [0.325] | 0.496 [0.378] | 0.522 [0.407] | 0.567 [0.441] | 0.740 [0.552] | 0.751 [0.520] | 0.72±0.14 [0.53] | 1.7±0.8 | 0.485±0.003 [0.364] |
| 20–30 % | 0.483 [0.363] | 0.528 [0.415] | 0.568 [0.453] | 0.622 [0.484] | 0.723 [0.572] | 0.654 [0.514] | 0.66±0.16 [0.46] | 1.3±0.8 | 0.520±0.004 [0.402] |
| 30–50 % | 0.561 [0.419] | 0.591 [0.472] | 0.605 [0.485] | 0.692 [0.547] | 0.791 [0.628] | 0.642 [0.509] | 0.72±0.16 [0.57] | 2.3±1.7 | 0.587±0.004 [0.455] |
| 50–80 % | 0.702 [0.529] | 0.769 [0.595] | 0.770 [0.611] | 0.791 [0.602] | 1.02±0.08 [0.78] | 1.03±0.15 [0.76] | 0.98±0.37 [0.61] | — | 0.744±0.008 [0.571] |
Stat errors below 52 GeV: 0.004–0.03 (0.08–0.15 for 50–80 % above 36.7). Physics picture: R_AA rises with pair pT (0–5 %: 0.38 → 0.67 at
36–74 GeV), monotonic in centrality (9–150 GeV: 0.40 → 0.74), η^pair dependence mild (0–5 %: 0.35–0.45 over the 9 panels): 0.5 < |η^pair| < 1.0 highest in
every class, |η^pair| 1.5–2.0 among the lowest (W-like; same pattern in the old numbers). Overall +30–40 % vs old in every class.
### R5 Driver of the change: the Pb+Pb pair reco efficiency (overlay) is 0.6–0.8 × pp in every pT bin — OPEN → USER
ε^{reco,SF} per pair-pT bin (η, m summed; `<scratchpad>/reco_pp_vs_ov.C`): pp 0.424 0.489 0.528 … 0.651 0.625 (15 bins); overlay 0–5 % 0.220
0.284 0.326 … 0.385 0.335; 50–80 % 0.325 0.381 0.396 … 0.517 0.482. Even the most peripheral overlay class is ~20 % below pp at high pT
(0.48–0.53 vs 0.62–0.65). The old Pb+Pb placeholder was pp-anchored (C_Run2 × pp ε), so R_AA moves by ≈ ε_pp/ε_PbPb ≈ 1.3–1.9.
Whether this is real (HI reconstruction / occupancy / Tight in the overlay) or a pp-vs-overlay chain mismatch is NOT established here;
Run 2 expectation: a few-% centrality dependence (KB HF-muon note). Must be understood before quoting R_AA levels.
### R6 Diagnosis of R5 (code review it.2 C3 → bounded C4 diagnosis; macros `<scratchpad>/review2/decomp.C`, `<scratchpad>/muon_match_cmp.C`,
`muon_match_etaphi.C`, `phi_data_mc.C`) — the deficit is ENTIRELY in the truth→reco MATCH (prob>0.5 barcode), not in muon quality
- Stages on T (9–150 GeV): both legs matched pp 0.979 / overlay 50–80 % 0.763 / 0–5 % 0.616; Medium|matched 0.78 in all three; Tight 0.688 /
  0.536 / 0.433; + reco signal + gap 0.584 / 0.452 / 0.365.
- Per muon (truth pT 4–300, |η|<2.4): pp 0.99 flat; FULL 0–5 % 0.79–0.82, 30–50 % 0.86–0.87, 50–80 % 0.87–0.88 — FLAT in pT; the current
  pbpb24 TEST sample (r17913) 0–5 % 0.79–0.81 = FULL → the FULL production is consistent with its own test sample (the 0.959 of the closed
  hijing_overlay_reco_effcy_investigation.md was r17662 / Pb+Pb-2023 conditions, pT-DEPENDENT 0.86→0.96).
- LOCALIZED (FULL 50–80 %, truth pT > 10): η bins of 0.4: −2.4: 0.91, −2.0: 0.87, −1.6: 0.83, −1.2: 0.94, −0.8: 0.92, −0.4: 0.83, 0.0: 0.82,
  0.4: 0.90, 0.8: 0.94, 1.2: 0.83, 1.6: 0.84, 2.0: 0.90 (pp 0.98–0.996 uniform); φ (π/8 bins from −π): bin 13 0.79, bin 14 0.72, others
  0.85–0.94 (pp 0.991–0.994 uniform) → a pT-flat, (η, φ)-localized loss = detector-CONDITIONS-like (masked / dead regions in the overlay's
  Pb+Pb-2024 conditions), not occupancy.
- Data check (normalised leg-1 φ shape, Tight, pT > 10, 50–80 %): DATA PbPb24/pp24 bins 13–14 = 1.03 / 0.94; MC overlay/pp fullsim = 0.89 /
  0.83 → the DATA do not show the MC's deep φ hole (suggestive, not conclusive: the data ratio also carries pp-conditions features).
- Interpretation (NOT established): if the overlay conditions include losses absent from (part of) the 2024 data, ε^{reco}_PbPb is
  underestimated → Pb+Pb yields and R_AA overestimated (the +30–40 % R4 shift is mostly this). And the overlay is 2024-conditions only, applied to
  23/25/26 (§4) — a localized conditions loss does not transfer between years.
- NEXT (USER / experts; not done here — upstream overlay chain, matching procedure is a user decision of 2026-07-10): (i) audit the overlay
  conditions tag / disabled-module masks vs the 2024 data periods; (ii) data-vs-MC (η, φ) reco-muon occupancy maps per year; (iii) a
  data-driven (T&P) Pb+Pb reco-efficiency cross-check in the affected (η, φ) regions.
### R1 Pb+Pb OS ε_ΔR sources (rp05, D26 fits of 2026-12-02; standalone test `<scratchpad>/test_pbpb_trig.C`)
Own jointly-accepted unit everywhere corrected EXCEPT: 30–50 % 25.85–36.74 barrel → mean(20–30, 50–80); 50–80 % 12.79–18.18 endcap →
30–50 % (edge, single neighbour); 36.74–52.23 barrel unit 20–80 % jointly rejected → its one neighbour 10–20 % for classes 20–30 / 30–50 /
50–80 %. 0 cells without backup. 52.23–74.24 barrel 0–80 % jointly accepted.
SS 0–80 % (joint): applied in bins 1–6 except 9–12.79 endcap (S4 rejected); bins 7–8 not applied anyway (D10).
Sample values (0–5 %, ΔR 0.05, barrel): 12 GeV ε_ΔR^(3) 1.51 / ε_ΔR^(4) 1.17; 30 GeV 1.21 / 1.07; 60 GeV (0–80 %) 1.11 / 1.03.

## Remaining Work
- **USER (R5/R6, HEADLINE): the overlay reco-efficiency deficit drives the R_AA level.** Per-muon truth→reco match 0.80 (0–5 %) / 0.87
  (50–80 %) vs pp 0.99, pT-flat and (η, φ)-localized; the data do not show the MC's deepest φ hole. Do not quote R_AA LEVELS before this is
  understood; the pT / centrality / η^pair SHAPES are less affected (the loss is pT-flat; the centrality dependence 0.80 → 0.87 is in it).
- USER (review it.2 INFO #3, D6): data cap ε^pair at 1 (2.3–3.9 % of Pb+Pb evaluations capped); the MC closure does not cap — decide.
- **USER (R3): overlay ε^{reco,SF} cells with ε > 1** (inherited from the MC-only products; per class 2/2/4/2/3/5; max 5.41 at 20–30 %,
  pT 105.5–150 × η^pair [−2,−1.5) × m 2.45–2.9 → w_reco 0.18; others 2.60 / 3.19 / 2.88, all pT ≥ 52 GeV). NOT capped (evaluator counts
  n_above1). Decide cap / merge / keep before quoting high-pT Pb+Pb R_AA; data pairs in these cells in R4 after the fill.
- Notes from code review it.1: (#7) the survival N_evt correction enters only the T_AA-yield / R_AA path (crossx_factors_ctr_binned →
  weight_for_RAA), NOT the per-year dσ path (1/L) — USER: should dσ carry 1/S too?; (#10) MCTRIGEFF_DRCORR_FIT_DIR also redirects fit
  WRITES (fit_dr_corrections) — never export it in a fitting shell (the frozen Pb+Pb set is read-only); (#11) the pp SS series inherits the
  D1 ptmerge fallback with its own 1-cell budget (not exercised); (#12) D12 cell named with η literals 2.0/2.2.
- pp region-B single-value file provenance: the live `pair_eff/pair_trig_eff_pp24_full.root` was rewritten 2026-12-03 03:20 by the
  plateau-reach chain, with producer code + includes identical to HEAD and inputs ≤ 12-01 → the 12-01 product (deterministic); stamped
  `trig_single_value_file` in pp outputs.
- **BLOCKED → USER (pp nominal refill, R2):** SAME-SIGN region-B single value, cell [74.24, 105.53) × |η^pair| [2.0, 2.2) is NOT delivered
  (too few raw pairs) and its 'ptmerge' fallback cell is not delivered either → the SS-own pp procedure (D4/D9) throws. Per the user's
  blocked-piece rule the NOMINAL pp file stays the 2026-11-24 one (restored; R_AA uses it). A NON-nominal comparison file
  `pp_2024/histograms_real_pairs_pp_2024_2mu4_nominal_ssregb_osfallback.root` was filled with that SS cell on the OS number (env
  PP_SS_REGB_UNDELIVERED_USE_OS; D12 cell on OS ε_ΔR) — user decides (e.g. adopt it as nominal = OS number for that cell).

## Latest Stage
2026-12-03 ~04:30: Steps 2–4 DONE (Pb+Pb refilled with real efficiencies, replots); pp nominal BLOCKED (R2 item; nominal = 11-24 file);
code review it.2: no code issue left; CRITICAL PHYSICS-RESULTS item = R5/R6 (upstream overlay reco match) → ESCALATED to the user.
Code committed on worktree branch raa_update_202612 (not merged: see Progress Log).
