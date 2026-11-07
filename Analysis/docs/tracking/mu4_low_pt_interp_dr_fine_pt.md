# pp24 mu4 ε: low-pT interpolation + ΔR correction on the fine low-pT pair-pT axis

Mode: **IMPLEMENTATION**. Opened 2026-10-31 (session "trig efficiency finer low pT bins"). Sibling:
`pair_reco_eff_fine_low_pt_interp.md` (reco eff on the same fine axis, ACTIVE). Parents: `mc_trigger_efficiency.md`
(Step 3), `pp24_trig_eff_hybrid_application.md` (the crossx hybrid weight, Physics Procedure §2–3),
`mc_trig_eff_closure.md` (closure procedure).

> **2026-11-06:** superseded for the binning and for ε_ΔR by `mu4_fine_q_eta_no_dr_scale.md`; the stitch itself is unchanged and is one of the four chains there. Results below are coarse q·η.

## Objective
User 2026-10-31:
1. Single-muon mu4 ε(pT, q·η) — data T&P ε^nc AND MC direct ε_MC, pp24 — use INTERPOLATION of the measured fine-bin points
   below 6 GeV instead of the fitted turn-on (the fit over/undershoots where the slope is largest), wherever applied: Step-3
   inverse weights, the data ε in the crossx, the region-B data/MC SFs, the MC closure. Plots of the APPLIED ε
   (points + stitched line, data and MC in separate figures).
2. Step-3 ΔR fit on the reco-eff fine low-pT pair-pT axis (`ParamsSet::pair_pt_reco_effcy_bins`), crossx procedure only
   (no plateau correction, 3 |η^pair| groups, OS, expo + poly), separate output tree; coarse rerun too (new mu4 ε).
3. Closure (reco-binned, crossx hybrid weight): (1) original (fit everywhere, coarse) vs (2) new mu4 + coarse vs (3) new mu4 + fine.
NOT in scope: propagation to the crossx (fine vs coarse undecided); truth-binned chain; Pb+Pb; Medium WP.

**Done** = (a) stitched ε in every pp consumer, legacy reproducible by switch; (b) applied-ε plots data + MC (reviewed);
(c) coarse Step-3 chain rerun with new ε (hists, plateau, fits expo/polyu/interp × os/ss nocorr, plots, pair-eff, closure);
(d) fine Step-3 chain (OS, nocorr, expo/polyu/interp) in `_ptfine` products + `mc_based_ptfine/` plots; (e) closures (1)(2)(3)
+ a comparison figure; (f) docs (this, INDEX, placeholders Pb+Pb item, overview), commit.

## Physics Procedure
### 1. Motivation
The mu4 turn-on is steepest at 4.5–6 GeV, where the fine axis already resolves it (`ParamsSet::pT_bins_8`: 2 log bins 4.0→4.5
(data probes only) + 18 log bins 4.5→8 GeV; 6 GeV = edge index 11). The erf+log fit does not follow the points there: MC q·η∈[1.0,1.5) fit 4.6 % low at 5.7 GeV
(16σ), MC q·η∈[−2.4,−2.0) points at plateau 0.91 at 4.7 GeV vs fit 0.65; data within 1–2σ (max pull 3.6). Above ~7 GeV fit
and points agree (≤0.8 % at 8 GeV).
### 2. Top-level equation
For each (charge, q·η cell) and each source (data ε^nc, MC ε_MC), with F(pT) = the existing TF1 (each consumer's existing
evaluation convention — MC: pT clamped into [4.5, 60]; crossx data: exact pT) and I(pT) = linear interpolation in pT between
the measured points (x_k, y_k) of THE graph that TF1 was fitted to (constant beyond the first/last point):
```
ε(pT) = I(pT)                         pT < 6 GeV
      = (1−w) I(pT) + w F(pT)         6 ≤ pT < 8 GeV,   w = ln(pT/6) / ln(8/6)     (user 2026-10-31: blend 6→8)
      = F(pT)                         pT ≥ 8 GeV
```
then the consumer's existing guards (cap 1, floor). 8 GeV = upper edge of `pT_bins_8` (end of the fine points).
### 3. Steps
(a) Stitch helper (one definition) + switch; data fitter also writes its fitted graphs into the fit file.
(b) Consumers (pp only): FillMCTrigEffHists Step-3 ε_MC (pp samples); SingleMuEffEvaluator (closure ε_MC + ε^nc diagnostic,
    pair-eff, hybrid SF numerator source in closure = ε_MC, SF denominator ε_MC); crossx data ε (RDFBasedHistFillingPP) —
    code only, NOT rerun.
(c) Fine axis = `pair_pt_reco_effcy_bins` (15 bins; ⊃ coarse edges) via an opt-in suffixed switch (`_ptfine`), Step 3 fill →
    plateau → fits nocorr OS expo / polyu_fixedRp / interp (interp = the hybrid fallback) → fit figures.
(d) Region A on the fine axis = fine bins below the coarse split edge (74.24 GeV, 13 bins); region B unchanged (single-value
    pair eff on coarse bins 7–8 × SF). Poly-primary cells for the fine closure = fine bins whose PARENT coarse bin is a
    poly-primary coarse bin (2,3,4) × last |η| group (user 2026-10-31: inherit for the closure; final form choice by user).
(e) Closure = existing FillMCTrigEffClosure `crossx_hybrid` series (MC-only, ε_MC applied), (1)(2)(3) as in Objective.
### 4. Negative constraints
- `pair_pt_coarse_bins` NOT changed; the crossx binning guard stays on the coarse axis; fine only through the explicit switch.
- Pb+Pb (data 23–26 fermi+log, overlay MC) keeps the pure fit (placeholders.md entry). Corrected-MC study keeps the pure fit.
- No refit of the singles turn-ons (TF1s unchanged); no new binning of the singles.
- Truth-binned chain untouched.

## Design Decisions
- D1 (user) blend 6→8 GeV linear in ln pT (options: hard switch 6 / hard switch 8 / offset-matched fit).
- D2 (user) pp only now; record Pb+Pb follow-up in placeholders.md (after the pp procedure is final AND the HIJING overlay
  production is done or half done).
- D3 (user) closure (3) = fine; fine-cell form for the closure inherited from the parent coarse cell; user reviews both fits.
- D4 interpolation nodes = the stored BayesDivide graph points (x = bin centre), linear in pT; constant outside the nodes
  (MC: 4.5–4.57 GeV below the first node).
- D5 legacy switch `MCTRIGEFF_MU4_FIT_ONLY=1` (env) reproduces the old fit-everywhere ε and suffixes closure outputs
  `_mu4fitonly`, so closure (1) is regenerated with today's code instead of trusting a 10-15 file.
  Since the coarse refill (2026-10-31 17:31) the nominal Step-3/fit products are stamped stitched, so regenerating (1) needs the
  fit-only products of `mc_trig_eff/backup/mu4_fit_only_20261031/` swapped in (the closure refuses a form mismatch).
- D6 (user 2026-10-31) fine closure: a fine region-A cell with neither its primary nor `interp` accepted takes its PARENT coarse
  cell's delivered ε_ΔR (route kParent; closure only — the coarse/crossx grid still throws). Trigger: [9, 9.83) GeV × |η^pair|
  [2, 2.2) (ΔR knots 19 % rel. stat. error; expo f(0) = −0.18, interp f(0) = 0), parent [9, 12.79) × [2, 2.2) expo f(0) = 0.94.
  Options declined: forward group stays coarse; raw bins for the cell; stop.
- D7 (review it.1) provenance chain: Step-3/4 hists → fit files carry TNamed `mu4_eff_form`; the crossx-procedure evaluator refuses
  a dR fit whose form ≠ the applied one (absent = fit_only). Consequence: the MEDIUM crossx (fits not refit) throws until Medium
  Step 3 is refit with the stitch — loud, by design. pp24 Step 4 (validation only) refilled with the same form.

## Implementation Plan
| # | Step | § | Review | Status |
|---|---|---|---|---|
| 1 | Stitch helper + all pp consumers + legacy switch; data fitter writes graphs | §2, §3a–b | /review-analysis-code (§2–4) | DONE; APPROVED it.2 (`.claude/logs/review-analysis-code-20261031-170655-mu4-stitch-ptfine.md`) |
| 2 | Fine pair-pT switch (`_ptfine`) + crossx evaluators on fine grid (closure only) | §3c–d | /review-analysis-code | DONE; APPROVED it.2 (same log) |
| 3 | Rerun pp data fitter (graphs); legacy closure (1) | §3e | — | DONE |
| 4 | Coarse chain rerun (new ε) + closure (2) | §3b,e | — | DONE (rerun after review it.1 for stamps + Step 4) |
| 5 | Fine chain + closure (3) | §3c–e | — | DONE (D6 parent fallback) |
| 6 | Applied-ε plots (data, MC) | §2 | /review-plot | DONE; APPROVED it.1 (`.claude/logs/review-plot-*-mu4-applied-eff.md`) |
| 7 | Closure comparison figure (diagnosis) + docs + commit | — | — | DONE 2026-11-01 |

## Progress Log
- Step 0 (2026-10-31): diagnostic `scratchpad/diag.C` (fit vs points 4.5–6 GeV, interp-vs-fit gap at 6 GeV): data gap
  ≤ +1.8 % (q·η [1,1.5) μ+), MC up to +4.2 % (q·η [1,1.5) μ−, 14σ); MC [−2.4,−2.0) χ² 47k over 9 points.

- Step 1–2 (2026-10-31). Code: NEW `Utilities/Mu4EffLowPtStitch.h` (constants 6/8 GeV, `Interp`, `FitWeight`, `Combine`,
  `CheckAxis` = 8 is the top and 6 an edge of `pT_bins_8`, `CheckGraph`, `FormToken` "interp_lt6_blend_6_8_fit"/"fit_only",
  legacy env `MCTRIGEFF_MU4_FIT_ONLY`, `ClosureFileSuffix` "_mu4fitonly"). Consumers: `SingleMuEffEvaluator::Load(src, file,
  want_low_pt_interp, ctr)` (explicit at every call: closure ε_MC + ε^nc diagnostic, FillMCTrigEffPairEff, PairTrigEffCrossxEvaluator
  SF denominator; all `!IsTruth()`); `FillMCTrigEffHists` MCEffEvaluator (`mu4_stitch = !is_overlay && !corrected_mc && !truth`;
  corrected-study `mc_eval_nom` fit-only; Step-3/4 fill THROWS under the legacy env; output stamped TNamed `mu4_eff_form`);
  `RDFBasedHistFillingData::EvaluateSingleMuonEffcyPtFitted` (static graph map + flag set only by `RDFBasedHistFillingPP::OpenEffcyPtFitFile`;
  Pb+Pb untouched); `SingleMuEffcyPtTurnOnFitter` writes `g_<rest>` beside each `f_<rest>`. Closure: refuses a Step-3 file whose
  `mu4_eff_form` differs from the applied ε_MC form (absent = fit_only), stamps its output, legacy suffix. Fine variant:
  `MCTrigEffPairPtBinning.h` `MCTRIGEFF_PAIRPT_FINE` → `pair_pt_reco_effcy_bins`, `_ptfine`, `ptfine/` (exclusive with 4BIN);
  `DrCorrectionCrossxEvaluator::Load(cfg, wp, fine_low_pt=false)` (must match the env; guard on the fine edges; region A = bins
  below the coarse split edge; poly cells by PARENT coarse bin), `PairTrigEffCrossxEvaluator::Load(..., fine_low_pt=false)` (closure
  passes `UseFineLowPt()`, crossx never); `run_dr_correction_fits.sh` knows `_ptfine`. New driver `pipelines/run_mc_trigeff_mu4_stitch.sh`
  (PTVAR=coarse|fine). All compile (FillMCTrigEff{Hists,PairEff,Closure}, RDFBasedHistFillingPP).
  Test `scratchpad/test_stitch.C` (MC + data, q·η [1,1.5) μ+): ε = node values below 6 GeV (|Δ| < 1e-7), continuous at 6 and 8
  (0.76252/0.76252, 0.92850 = fit(8)), identical to the fit above 8; legacy env → fit_only.
- Step 3 (2026-10-31). pp24 data fitter rerun (Tight + Medium; originals in
  `pp_2024/trg_effcy_pT_fitting_to_erf_plus_log/backup_pre_mu4_stitch_20261031/`): 40/40 TF1s bit-identical, 40/40 graphs stored.
  Coarse fit-only products backed up to `pythia_fullsim_full_sample/mc_trig_eff/backup/mu4_fit_only_20261031/` (Step-3/4 hists,
  plateau, 6 nocorr fits, pair-eff, closure). Closure (1) = `MCTRIGEFF_MU4_FIT_ONLY=1 FillMCTrigEffClosure(pp_full, true, nocorr)` →
  `closure/mc_trig_eff_closure_pp24_full_nocorr_mu4fitonly.root`: bit-identical to the 2026-10-15 nominal (35 TH2D, max rel diff 0)
  → the legacy path is exact and today's code reproduces the old procedure.

- Step 4 (2026-10-31). `PTVAR=coarse run_mc_trigeff_mu4_stitch.sh` (5 min): Step-3/4 refilled (stamped), plateau, fits expo/polyu/
  interp × os/ss nocorr, fit figures, pair-eff, closure (2) `closure/mc_trig_eff_closure_pp24_full_nocorr.root`. Routing unchanged:
  18 region-A cells — 15 expo, 3 polyu, 0 interp. Cascade closure: all-OS 0.9959, signal 0.9916.
- Step 5 (2026-10-31). Fine chain: 15 × 3 cells; first closure attempt threw at [9, 9.83) × [2, 2.2) (D6). Other forward fine cells
  accepted ([10.73, 11.72) × [2, 2.2) expo flat, A at limit 0 → ε_ΔR = 1; its interp would deliver 1.70 but is not routed).
- Review it.1 (FAIL, 5 WARNING): fixes in D7 + noovl excluded from the stitch, legacy env refused by crossx PP and pair-eff,
  WP switch on both new plot macros, comparison-figure offsets.

- Step 5 cont. (2026-11-01). Fine chain rerun with D6 + stamps: 39 region-A cells = 31 expo, 7 polyu (fine cells of the parent
  poly cells), 0 interp, 1 kParent; 136 / 332 540 region-A evaluations (0.041 %) on kParent; delivered ε_ΔR ∈ [0.284, 1].
  Closure (3) `closure/mc_trig_eff_closure_pp24_full_ptfine_nocorr.root`. Comparison figures (diagnosis, 4 PNGs):
  `plots/pp_trigger_efficiency/mc_based/closure/mu4_stitch_ptfine_comparison/`. Fine fit figures: `plots/pp_trigger_efficiency/mc_based_ptfine/step3_dr_fit/no_plateau_correction/{expo,polyu_fixedRp,interp}/`.
- Step 6b (2026-11-02, user). data_pp24 applied-ε figures also draw the PURE fit (thin blue, same evaluator with the stitch off)
  over the applied curve (wide red) for direct comparison; MC figures unchanged. /review-plot PASS it.1.
- Step 6c (2026-11-03, user). Applied-ε line widths red 3 / blue 2. Closure η/mass views (`plot_mc_trig_eff_closure_eta_mass.cxx`,
  mc_based + mc_based_ptfine, cascade + crossx_hybrid): ratio y-range shared panel-by-panel between the all-OS and signal η figures,
  and common across all panels except the 2 highest pair-pT ones (those keep it if they fit, else own range). /review-plot PASS it.1.
  REVISED same day (user): range GROUPS of coarse pair-pT bins {1–3} (+ the integrated panel), {4–7}, {8}; /review-plot PASS it.1.
  FINAL (user, same day): cross-panel sharing UNDONE — each panel keeps its own ratio range; only the all-OS and signal-region
  η figures share it panel by panel. /review-plot PASS it.1.
- Step 6d (2026-11-03, user). Closure plot layout: crossx hybrid = default (`closure_pair_pt_*.png`, `eta_mass_views/`), booked for
  all-OS too (D3); dR-fit-only cascade → `dR_fit_only/`; `eta_mass_views_crossx_hybrid/` retired; headers compose the poly-cell text
  (`DrCorrCrossxPolyCellsText`, dr_correction_apply.h). Closures refilled (signal hybrid unchanged 0.99281). All-OS hybrid >74 GeV = 1.33
  (D3 limitation, recorded in pp24_trig_eff_hybrid_application.md).
- Step 8 (2026-11-03, user; diagnosis plots, no /review-plot). `plot_dr_correction_fits.cxx` new opt-in last arg `barrel_first8`
  (needs `MCTRIGEFF_PAIRPT_FINE=1` + folded nocorr mode, else throws): only the 0 < |η^pair| < 1 panel, first 8 fine pair-pT bins
  (9.0–9.8 … 16.7–18.2 GeV), SS+OS overlay, one 900×700 single-panel PNG per bin; y range from these 8 cells only; no refit.
  Output `plots/pp_trigger_efficiency/mc_based_ptfine/step3_dr_fit/no_plateau_correction/{polyu_fixedRp,expo}/barrel_first8_ptbins/`
  (8 PNG each). Run: `MCTRIGEFF_PAIRPT_FINE=1 root -l -b -q 'plot_dr_correction_fits.cxx+("pp_full",true,3,"<m>","nocorr","dr0_1",24,true)'`.
- Step 6 (2026-10-31). Applied-ε plots `plots/pp_trigger_efficiency/mu4/applied_eff_low_pt_interp/{data_pp24,mc_pp24_full}/eff_pt_in_q_eta_bins_{muplus,muminus}{,_zoom}.png`.

## Results & Observations
### R1 — closure of the crossx hybrid weight (signal region, ε_MC applied, Tight), η^pair-summed, conditional stat. error
| pair pT [GeV] | (1) fit, coarse | (2) stitch, coarse | (3) stitch, fine |
|---|---|---|---|
| 9.00–10.73 | 0.9743(43) | 0.9780(44) | **0.9914(45)** |
| 10.73–12.79 | 1.0014(25) | 0.9970(25) | 0.9923(25) |
| 12.79–15.25 | 0.9995(23) | 0.9968(23) | 1.0020(23) |
| 15.25–18.18 | 1.0019(25) | 1.0001(25) | 1.0008(25) |
| 18.18–21.68 | 0.9944(30) | 0.9930(30) | 0.9923(30) |
| 21.68–25.85 | 0.9931(39) | 0.9918(39) | 1.0024(39) |
| 25.85–74.24 (6 bins) | 0.903–0.993 | (1) − ≤ 0.001 | = (2) |
| 74.24–150 (region B) | identical in all three | | |
| inclusive | 0.99452 | 0.99281 | 0.99543 |
- The mu4 stitch alone moves the low-pT bins by ≤ 0.45 % (≤ 1.8σ); it changes ε_ΔR through the Step-3 inverse weights and the
  applied ε_MC consistently, so the closure stays ≤ 1 % away from 1 below 30 GeV either way.
- The fine ΔR cells remove the −2.2 % deficit of the lowest crossx bin (0.978 → 0.991) and the 21.68–25.85 GeV −0.8 % (→ +0.2 %);
  they are identical to coarse where fine = coarse (≥ 25.85 GeV). The 30–74 GeV deficit (−3 to −10 %) is untouched by both
  changes (pre-existing; `mc_trig_eff_closure.md`).
- Per-η panels: 2.0 > η^pair > −2.2 forward cells show fine-vs-coarse differences up to ~+10 % in single bins (e.g.
  −2.2 < η^pair < −2.0, 21.7–25.8 GeV: 1.10 vs 1.00) — statistics of the forward fine cells.

- Plot review it.1 PASS (INFO): above 8 GeV the EXISTING fit drifts from the points in MC q·η [−2.4,−2.0) (fit → cap 1.000 at 60 GeV
  vs points 0.93–0.95; ~0.02 low at 9–12 GeV) and data q·η [2.0,2.2) (cap 1.000 at 60 GeV) — fit quality, not the stitch; no refit
  in scope (§4). Docs: `docs/placeholder.md` item 14 (Pb+Pb follow-up), `docs/analysis_overview.md` §4 ε_trig bullet.

## Remaining Work
- USER: choose coarse vs fine ΔR cells for the crossx (R1; fine fits + figures in `mc_based_ptfine/`, both expo and polyu); fine
  forward cell [9, 9.83) × [2, 2.2) has no accepted fit (D6 parent fallback is closure-only).
- Then: propagate to the crossx (rerun pp24 crossx/R_AA; the crossx code already applies the stitched data ε and checks the dR-fit
  form). Medium WP: refit Step 3 with the stitch before any Medium crossx (it throws now, D7).
- Optional (user): refit the turn-ons where the fit drifts above 8 GeV (plot review INFO).
- Pb+Pb: placeholder item 14.

## Latest Stage
2026-11-03: Step 8 DONE (barrel_first8 plots for polyu_fixedRp + expo). Steps 1–7 DONE 2026-11-01; waiting on the user decision coarse vs fine (Remaining Work).
