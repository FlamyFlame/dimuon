# pp24 ε_ΔR fits: plateau-reach constraint (all cells) + high-pT (> 74 GeV) fit procedure; SS own ΔR fits

**Mode:** Implementation. **Created:** 2026-12-03.
**Parents:** `pp24_mc_effs_rerun_additional_samples.md` (R3/R5: > 74 GeV free-baseline fits fail, SS now viable),
`mu4_fine_q_eta_no_dr_scale.md` (trigger procedure D43–D51, ε_ΔR = f), `pp24_trig_eff_hybrid_application.md` (hybrid weight, D1–D3),
`mc_trigeff_single_value_pair_eff.md` (region-B single-value ε^pair), `mc_trig_eff_closure.md` (closure).

## Objective
USER 2026-12-03:
1. Pair pT > 74.24 GeV (both signs): alternative ΔR (expo) fit procedure — (1) fit ΔR 0–0.5 only; (2) if the baseline C is still not
   pinned / the fit fails, fix C = 1 and fit the rest; (3) where still difficult, force the expo to reach its baseline (fitted C or 1)
   at ΔR ≈ 0.25 (0.2–0.3). Plot; back up the previous ΔR fits and overwrite the main `step3_dr_fit` results. Compare the closure
   (> 74 GeV only) of this procedure with the single-value pair-ε procedure.
2. All ΔR fits (9 and 3 η^pair groupings): the fitted curve must reach its plateau (slope ≤ 1e-3) at ΔR < T, T = 0.5 for the
   |η^pair| 2–2.2 cells, 0.4 otherwise. Fixes the flagged unphysical fits (slow rise to large ΔR) and low-ΔR mismodelling.
3. SS gets its OWN ΔR fits below 74 GeV (replaces D2 there). If the new > 74 GeV ΔR procedure beats the single-value one, SS and
   OS both use the ΔR fit above 74 GeV too.

## Physics Procedure (AUTHORITATIVE)
1. **Motivation.** ε_ΔR corrects the 2mu4 pair efficiency for the close-by correlation of the two legs: below ΔR ~ 0.2–0.3 the two
   muons share an L1 RoI / MS sector and the pair efficiency drops; well separated legs decorrelate, so the correction must be
   FLAT (= its baseline C) beyond some ΔR of order 0.3. A free expo fit over 0–1 lets starved large-ΔR points (few heavy-weight
   events, underestimated errors) drag the baseline and stretch the rise to unphysically large ΔR, which then mis-describes the
   ΔR ≲ 0.2 region that carries the correction. Above 74 GeV the m < 10 GeV samples populate only ΔR < 0.2 (2m/pT kinematics,
   rerun doc R5), so the baseline is unconstrained by data there; the user's fallbacks (C = 1, reach at 0.2–0.3) are physics priors.
2. **Top-level (FINAL, USER 2026-12-03, D11).** ε_trig^pair = ε1 ε2 ε_ΔR(ΔR; pT^pair, η^pair cell, sign) over the WHOLE pair-pT
   range 9–150 GeV (region A AND region B), BOTH signs, each sign its own fits. The single-value ε^pair_MC × SF1 SF2 procedure is
   OBSOLETE (no longer on the crossx path). ε_ΔR = f(ΔR) for ΔR < 1, f(1) above (unchanged). Which fit serves a cell: § 3f.
3. **Steps.**
   (a) **Plateau-reach constraint (all pp Step-3 fits, both signs, both groupings, all pT).** expo f = C + A exp[-(ΔR/λ)^p] (A ≤ 0,
       p ≥ 1 as before) is re-parametrized by its REACH RADIUS R: the ΔR beyond which f'(ΔR) ≤ ε_s = 1e-3 (f' decreases monotonically
       beyond its maximum for p ≥ 1, so "slope ≤ ε_s for all ΔR ≥ R" ⇔ f'(R) = ε_s on the falling side). With τ = (R/λ)^p:
       |A| p τ e^{-τ} / R = ε_s, τ > 1 branch ⇒ λ = R / τ^{1/p}. Fit parameters (A, R, p, C), box limit R ∈ [0.02, T(cell)].
       T = 0.5 for cells inside |η^pair| ≥ 2.0 (the outer group of `DrEtaAbsMergeInteriorBoundaries()`), 0.4 otherwise. The stored
       TF1 is the SAME TFormula expo [A, λ, p, C] (consumers unchanged); R is persisted per cell. polyu_fixedRp: R_p = T(cell)
       (the quartic reaches C with zero slope at R_p by construction). interp: unchanged (not a fit).
   (b) Region A fit range ΔR [0, 1] (unchanged).
   (c) **High-pT tiers (pair-pT coarse bins above the split edge N-2, i.e. 74.24–150 GeV), expo, both signs, both groupings:**
       H1 range [0, 0.5], C free, R ≤ T. Accept if the fit converged, is physical, C is PINNED (§ D3) and GoF p ≥ 1e-3.
       H2 if C not pinned: C ≡ 1, range [0, 0.5], R ≤ T. Accept if converged, physical, p ≥ 1e-3.
       H3 otherwise ("still difficult"): R ∈ [0.2, 0.3], range [0, 0.5]; baseline = free C if H1 pinned it, else C ≡ 1. Delivered if
       converged and physical (GoF reported, not gating — last resort).
   (d) Acceptance downstream (DrCorrectionEvaluator): unchanged for region A; region-B cells delivered by the tiers are NOT screened
       against the measured ΔR 2–3.5 plateau (unpopulated there, rerun doc R2/R5; D4).
   (e) **Closure comparison, > 74 GeV only**, MC self-closure with ε_MC singles (closure D4), OS and SS, all-pairs and signal
       versions, η^pair cells × the crossx pair-pT bins above 74.24 GeV: region B single-value vs region B ΔR-fit (H tiers), same
       region A. Figure of merit: closure ratio per cell and χ² vs 1 over the > 74 GeV cells.
   (f) **APPLICATION RULES (FINAL, USER 2026-12-03 — D11; supersede the region-A "expo → interp" cascade and the region-B mode
       choice).** Per pair sign s ∈ {OS, SS}, coarse pair-pT bin (all 8, 9–150 GeV) and 9 signed η^pair cell:
       - FIT FORM per (sign, cell): OS = polyu_fixedRp in the current D47 cells (|η^pair| 2.0–2.2 × pair-pT bins 1–4, |η^pair| 0–1 ×
         bins 1–2; 9-η cells inherit their |η^pair| group), expo elsewhere (incl. region B, H1/H2/H3 tiers); SS = expo EVERYWHERE.
         A fallback to another grouping / sign uses THAT series' form for the cell.
       - "FAILS" = the fit is not accepted by the existing acceptance (producer `h_step3_fit_ok`, the DrCorrectionEvaluator screens
         incl. the D4 region-B skip, the high-pT tier criteria) → `HasCurve() == false`. The interpolation is NOT a fit and is no
         longer a fallback anywhere on the crossx path.
       - CASCADE: (1) own sign, 9-η cell → (2) own sign, 3-|η^pair| PARENT group (e.g. η^pair 2.0–2.2 → |η^pair| 2.0–2.2) →
         (3) OTHER sign, 9-η cell → (4) OTHER sign, 3-|η^pair| parent → (5) none of them: ε_ΔR ≡ 1 and a load-time WARNING
         (requires human attention; no such cell on the 2026-12-03 fits).
       - Consequence: the 3-|η^pair| fits ("nocorr", both signs) are a LIVE crossx input and must always be produced with the
         latest Step-3 procedure (same fit stage, same constraints, same tiers as the 9-η ones).
4. **Negative constraints.** No change to binnings (pair_pt_coarse_bins, pair_eta_proj_ranges_coarse_incl_gap, ΔR zoom axis), Step-3
   histograms, single-muon fits, single-value pair ε, the region split, Pb+Pb/overlay fits (expo_enh/polyu_enh untouched — pp
   only). Region A keeps its [0,1] range and its screens (DrCorrPlateauUsable, C/plateau + D49). No GoF gate added in region A
   (R16 open). Never overwrite a backup. Crossx/R_AA not refilled without the user (blast radius stated).

## Design Decisions
- D1 (agent, from the request) Slope reading: user wrote "slope tends to 1"; read as "slope → 0, up to ε_s = 1e-3" (absolute,
  per unit ΔR). Implemented EXACTLY via the reach-radius parametrization (box limit), not as a penalty.
- D2 (agent) polyu: R_p = T(cell) (0.4 / 0.5) — exact reach at T with zero slope; was R_p = 0.5 everywhere (so |η|≥2 unchanged).
- D3 (agent, thresholds of a USER "try", reported for review) "C pinned" = fit valid ∧ C not at its limit ∧ σ_C ≤ 0.10 ∧ |C − 1| ≤ 0.30;
  "difficult" = not valid ∨ unphysical ∨ p < 1e-3 (= kDrCorrFitMinPValue).
- D4 (agent; rationale CORRECTED after code review it.2) Region-B tier cells skip the C / measured-plateau consistency screen: the
  m < 10 GeV samples never reach the ΔR 2–3.5 window and most region-B plateaus have N_eff ≈ 7 with underestimated errors (rerun doc
  R2/R5), and C ≡ 1 is the user's prior. NOT universally unmeasured: two H2 (C ≡ 1) cells have precise, low plateaus —
  OS [105.5,150)×(1,1.5) 0.552 ± 0.058, SS [105.5,150)×(−0.5,0.5) 0.658 ± 0.052 (SS ΔR-fit closure at [125.8,150) 1.190 ± 0.042) → USER.
- D5 (agent) Multi-seed expo fits (prototype: the single-seed production fit of SS [36.7,52.2)×(−2,−1.5) sat in a worse local minimum,
  χ² larger than the multi-seed free fit).
- D6 (USER 2026-12-03, AskUserQuestion) POINT GATE: ΔR points whose DENOMINATOR Kish N_eff = (Σw)²/Σw² < 5 are excluded from every
  pp Step-3 fit / interp knot set (persisted per cell as `gexcl_*`, drawn as excluded points). Reason (R1): ~1-event points have
  meaningless sample-estimated errors (conditional AND delta-method errors both tiny: e.g. 1.12 ± 0.0002 at N_eff 1.6) and dominated χ².
- D7 (agent, from the request wording) Tier order: H2 (C ≡ 1) whenever H1 is not [C pinned ∧ good]; H3 only if H2 is not good; H3's
  baseline = free C if H1 pinned it, else 1. High-pT expo cells need ≥ 5 fitted points (C ≡ 1 tiers: 3 free parameters).
- D9 (agent, code review 2026-12-03, REPORTED to the user) tier sanity: "C pinned" also needs ≥ 2 fitted points at ΔR ≥ R (else C is an
  extrapolation at ndf ~ 1: OS [105.5,150)×(0.5,1) C 0.830 from one point beyond R); every delivered tier needs f(0) ≥ 0.5·f(first
  fitted ΔR) (SS [105.5,150)×(−2,−1.5) H1 had f(0) = 0.019 next to a 0.54 point).
- D10 (agent, mirrors the region-A cascade; USER to confirm, plot review 2026-12-03) region-B "dr_fit" route per cell: expo (H1/H2/H3)
  → interp knots → single-value number (cell with no ΔR curve). Fallback cells are drawn OPEN in the region-B comparison (9-η: SS
  [105.5,150)×(1.5,2) interp; OS [105.5,150)×(2,2.2), SS [105.5,150)×(±2.2,±2.0) single value).
- D11 (USER 2026-12-03, FINAL — "these rules are final; the legacy single-valued procedure is obsolete") = § 3f: ΔR fits for both
  signs over 9–150 GeV; 9-η default; cascade own-9 → own-3 → other-9 → other-3 → none (ε_ΔR = 1 + warning). Resolves Remaining
  Work (a) (region B = ΔR fits) and D10 (no interp / single-value route). Agent readings stated to the user: "fails" = not
  accepted by the existing acceptance; interp dropped (not a fit); pairs outside [9,150) GeV keep ε1 ε2 only (unchanged).
  Census on the 2026-12-03 fits (Tight): every region-A cell of both signs is served by its own 9-η fit; region B [105.5,150):
  OS η^pair 2.0–2.2 → OS 3-η [2.0,2.2); SS 1.5–2.0 → SS 3-η [1,2) (was interp); SS −2.2…−2.0 → OS 9-η (SS 3-η fails);
  SS 2.0–2.2 → OS 3-η [2.0,2.2) (SS 3-η and OS 9-η fail). No cell reaches (5).
- D8 (agent) polyu keeps the [0,1] range above 74 GeV (the high-pT tiers are an expo procedure; polyu is not on the crossx path there).

## Implementation Plan
1. Backups (fits + step3_dr_fit plots + closures) tag `pre_reach_constraint_20261203`. [review: none]
2. fit_dr_corrections.cxx: §3a/§3c (+ D2, D5); persist R, T, tier. [/review-analysis-code, §3a–c]
3. plot_dr_correction_fits.cxx: tier / R / fit-range annotation. [/review-plot]
4. Evaluators: SS own region A; region-B mode {single_value, dr_fit}; DrCorrectionEvaluator D4. [/review-analysis-code, §2, §3d]
5. FillMCTrigEffClosure: sign argument (SS closure), both region-B series; > 74 GeV comparison macro. [/review-analysis-code + /review-plot, §3e]
6. Run fits (12 files), plots, closures OS+SS × 2 groupings, comparison; truth-binned chain. Decide region B per §2 rule → report.
7. (D11) Crossx wiring of § 3f: DrCorrectionCrossxEvaluator strict mode (no interp, no throw → "no fit" route);
   PairTrigEffCrossxEvaluator mode "dr_fit_cascade" (default) with own/other sign × 9/3-η resolution table, no single-value
   load; config + consumer comments. [/review-analysis-code, §2, §3f]
8. (D11) Regenerate the applied-ε_ΔR plots (step3_dr_fit/compr_3_vs_9_paireta_bin/) with the § 3f routing, both signs, all 8
   pair-pT bins. [/review-plot, §3f]. pp crossx refill = RAA rerun agent (user), NOT here.

## Progress Log
- 2026-12-03 step 1 DONE: backups tag `pre_reach_constraint_20261203`: $TE/backup/<tag>/{dr_correction,closure}/ (TE =
  pythia_fullsim_full_sample/mc_trig_eff), plots/pp_trigger_efficiency/backup_<tag>/{mc_based,mc_based_truth_binned}/.
- 2026-12-03 step 2 DONE (code): `plotting_codes/trig_effcy/mc_based/dr_correction_reach.h` (NEW: reach-radius math, T(cell), region split
  from ParamsSet, FitExpoReach multi-seed, tier criteria, D6 CellDenNeff/PointGateApplies); fit_dr_corrections.cxx: expo fitted via the
  reach path (stored TF1 unchanged in form), H1/H2/H3 above the split (all attempted tiers persisted as f_..._H<k>), polyu R_p = T(cell),
  D6 gate (gexcl_*), maps h_step3_{reach_R,reach_T,fit_hi,hipt_tier}, TNamed reach_constraint / point_gate, report sections.
  12 fit files rerun (expo/polyu/interp × os/ss × nocorr_9eta/nocorr), all rc 0. D6 excluded 254 (SS) / 231 (OS) points in the 9-η expo files.
- 2026-12-03 step 4 DONE (code): dr_correction_sample_cfg.h DrCorrCrossxSignFor (SS own region A) + PairTrigEffCrossxRegionBMode()
  ("single_value" kept until the user decides); DrCorrectionCrossxEvaluator(sign, serve_region_b; kRegionBNone + HasRegionBCurve);
  PairTrigEffCrossxEvaluator routes by q1·q2 (SS → dr_ss in region A) and region-B mode; DrCorrectionEvaluator D4 (tier cells skip the
  C/plateau screen, counted). FillMCTrigEffClosure(sample, wp, mode, sign): SS closure (`_ss` file), series crossx_hybrid_regB_{single_value,
  dr_fit} beside crossx_hybrid. 4 closures rerun (os/ss × 9/3), rc 0.
- 2026-12-03 step 5: NEW plot_mc_trig_eff_closure_regionB_compare.cxx → closure/{9,3}_paireta_bin/regionB_dr_fit_vs_single_value/ (4 PNG
  + table each).
- 2026-12-03 prototype (scratch `proto.C`, on stored g_step3 graphs): reach-radius expo works; [0,0.5] + R ≤ T fixes SS [36.7,52.2)×(−2,−1.5)
  (χ² 6.4/6, f(0) 0.29 vs first point 0.46±0.06 — free [0,1] fit 100/16) and SS [18.2,25.8)×(2,2.2) on [0,0.5] (7.7/6). OS [105.5,150)×(0.5,1)
  and SS [105.5,150)×(−1,−0.5) contain DEGENERATE-ERROR points (0.0136 ± 0.0135, 0.099 ± 0.041, 1.23 ± 0.0135: few heavy events, conditional
  binomial variance estimated from the fired events only) that dominate any χ² fit → see R1.

## Results & Observations
### R2 Region-B closure (> 74.24 GeV), integrated and χ² vs 1 over 36 cells (conditional errors), 9 η^pair cells [3 |η| cells], after D9
| sample | single value | ΔR fit (H tiers) |
|---|---|---|
| OS all pairs | 1.290, χ² 664 | 1.014, χ² 142 [1.003] |
| OS signal region | 1.000 (BY CONSTRUCTION: measured on these pairs), χ² 274 | 1.039, χ² 339 [1.015] |
| SS all pairs (single value = OS numbers, D2) | 2.608, χ² 1735 | 1.056, χ² 487 [1.061] |
| SS signal region | 1.229, χ² 88 | 0.965, χ² 49 [0.972] |
- The single-value signal closure is a self-closure (same pairs, same window); its per-panel χ² comes from its coarser |η^pair| cells.
- D9 cost: OS signal ΔR-fit χ² 251 → 339 (pre-D9 1.032), OS all 103 → 142; SS unchanged within noise. Tier census 9-η: OS 6 H1 / 7 H2 /
  4 H3 (+1 cell no points); SS 6 H1 / 7 H2 / 2 H3 / 1 none. Poor-GoF H3 cells delivered (last resort, §3c): OS [105.5,150)×(1.5,2)
  χ² 54/4 (H1 had C = 1.117 ± 0.019 but only 1 point beyond R → D9 forced C = 1), [74.2,105.5)×(−1.5,−1) 52/5, ×(2,2.2) 28/4.
- Routing (dr_fit mode): OS 73437 region-B pairs on ΔR fits, 192 on the single-value fallback; SS 11982 / 15.
### R4 Cost of the reach limit in region A (plot review 2026-12-03) → USER
- OS central cells: the fit wants a slower approach than R ≤ 0.4 allows (R on the limit); χ²/ndf OS 9-η (−0.5,0.5) by pair-pT bin
  backup → now: 5.47 → 10.89, 2.89 → 5.45, 1.38 → 3.19, 1.82 → 2.91, 1.66 → 2.71 (9 → 52 GeV); 36/54 region-A cells worse, mean OS
  χ²/ndf 1.82 → 2.13; SS improves 5.13 → 1.41. At 12.8–18.2 GeV the ΔR 0.30–0.40 points sit 3–4 % below the curve (data plateau ≈ 0.45).
  Integrated region-A closure unaffected at the per-mille level (R3). Options: accept, or T ≈ 0.5 for OS |η^pair| < 2 cells.
### R3 Region-A closure (9–74.24 GeV, 9 η^pair, crossx hybrid), before → after the constraint + D6
- OS all 0.9993 → 1.0013 (χ² 75 → 78 / 108), OS signal 0.9968 → 0.9937 (χ² 60 → 55). SS own fits (new): all 1.0078, signal 0.9894.
- Inclusive (cascade, all pT) OS 9-η: all-OS 1.0019, signal 0.9899 (11-24/12-01: 0.99946 / 0.99525).
### R1 Degenerate-error points (pre-existing, root cause of the worst fits)
- `SetConditionalRatioErrors` estimates Var(N) = Σ a_i² p_i(1−p_i) from the FIRED events; a heavy event that did not fire contributes 0,
  so a bin dominated by 1–2 heavy events gets an error ~ R/n or ~0. Such points carry most of the χ² in the starved cells. Not changed here
  (procedure change → USER).

- 2026-12-03 step 3 DONE (code): plot_dr_correction_fits.cxx per-cell fitted range, D6 excluded points open, R / tier annotations, equation
  line with T; 12 plot sets regenerated (rc 0, read-back 0 persistence failures).
- 2026-12-03 step 6 (partial): stitch driver stages 7–8 + truth-binned chain (FIRST_STAGE=5) relaunched; /review-analysis-code it.1 FAIL
  (polyu map zeros in plots, D9 tier sanity, doc) → amending.
- 2026-12-03 03:00–03:45 D9 amendment (dr_correction_reach.h CPinned/ShapeSane; reach maps expo-only; plotter fallbacks; closure provenance)
  + FULL rerun: run_mc_trigeff_mu4_stitch.sh FIRST_STAGE=3 (12 fits, fit plots, pair eff, closures os/ss × 9/3, closure plots, region-B
  comparison) rc 0; truth-binned chain FIRST_STAGE=5 rc 0. Numbers in R2/R3 (region A unchanged by D9). /review-analysis-code it.2: 0 CRITICAL.

- 2026-12-03 step 7 DONE (code, D11): DrCorrectionCrossxEvaluator `fits_only` (kNoFit, HasFit/FormAt); PairTrigEffCrossxEvaluator mode
  "dr_fit_cascade" = DEFAULT (PairTrigEffCrossxRegionBMode), loads os/ss × nocorr_9eta/nocorr fits-only, ResolveCascade at load (prints
  every off-default cell, WARNING for none), no single-value / MC-singles load; FillMCTrigEffClosure fine grid keeps legacy single_value;
  consumer comments marked LEGACY. Standalone test (scratchpad t_casc.C, Tight): cascade resolves exactly the D11 census (OS 1, SS 3 cells
  off own 9-eta, 0 none); 16 Eval spot checks = candidate fit × ε1ε2. /review-analysis-code STOPPED BY USER (time) — code UNREVIEWED.
  Downstream NOT recompiled/rerun (user: RAA rerun agent owns the pp crossx regeneration).
- 2026-12-03 step 8 DONE: plot_dr_fit_compr_3_vs_9_paireta.cxx now draws the D11 APPLIED curve (PairTrigEffCrossxEvaluator cascade; legend
  names the source + form) vs the own-sign 3-|η^pair| fit, BOTH signs, ALL 8 pair-pT bins → step3_dr_fit/compr_3_vs_9_paireta_bin/
  {opposite_sign,same_sign}/ (16 PNG); old OS region-A PNGs moved to backup_pre_d11_20261203/. /review-plot NOT run (user time rush).
  Visible (pre-existing fits, not D11): some region-B SS 9-η curves plateau above 1 (e.g. [105.5,150)×(−1.5,−1) ≈ 1.11).

## Remaining Work
- D11 follow-ups: /review-analysis-code of step 7 (stopped by user); /review-plot of step 8 (not run);
  MC closure crossx_hybrid series stale vs D11 (rerun run_mc_trigeff_closure / stitch stage 7–8 when wanted).
- Reviews DONE: /review-analysis-code APPROVED it.3, /review-plot APPROVED it.2 (logs .claude/logs/review-{analysis-code,plot}-20261203-*).
- USER decisions: (a) region-B procedure (R2: dr_fit closes far better for all-pairs and SS; OS signal 1.039 vs the self-closing
  single value) → PairTrigEffCrossxRegionBMode(); (b) D3/D9 thresholds (C pinned, f(0) sanity) and D10 route; (c) R4 reach cost in
  OS central region-A cells (accept or T ≈ 0.5); (d) D4 cells with precise low plateaus; (e) R1 error model (N_eff ≥ 5 points with
  tiny conditional errors, e.g. SS [18.2,25.8)×(2,2.2) ΔR 0.975: 1.23 ± 0.0135 vs ± 0.073 delta-method); (f) crossx refill.
- Stale downstream: pp crossx (all 3 versions; SS region A changed + refits), data/MC comparison, reco-eff η^pair reweight target
  (uses the crossx trigger weight), R_AA input. Medium-WP dR fits predate the constraint (stale since 2026-09 anyway).
- INFO left: fit_report header still prints "flat onset Rp = 0.5"; SS closure files keep the "all_os" histogram key names.

## Latest Stage
2026-12-03: D11 wiring (step 7) DONE + committed, unreviewed (user stopped review); crossx refill handed to the RAA rerun agent; step 8
(applied plots) DONE, unreviewed.
