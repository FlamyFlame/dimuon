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
   |η^pair| 2–2.2 cells, 0.4 otherwise [SUPERSEDED 2026-12-07 by D12: T = 0.5 for every cell]. Fixes the flagged unphysical fits (slow rise to large ΔR) and low-ΔR mismodelling.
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
       T = 0.5 for cells inside |η^pair| ≥ 2.0 (the outer group of `DrEtaAbsMergeInteriorBoundaries()`) AND, since D12 (USER 2026-12-07), for every other cell too (was 0.4). The stored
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
- D2 (agent) polyu: R_p = T(cell) (0.4 / 0.5 until D12; 0.5 everywhere since 2026-12-07) — exact reach at T with zero slope; was R_p = 0.5 everywhere (so |η|≥2 unchanged).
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
- D12 (USER 2026-12-07; resolves R4 / Remaining Work (c)) T = 0.5 for EVERY cell (kTOther 0.4 → 0.5; |η^pair| ≥ 2 already 0.5):
  the R ≤ 0.4 limit nearly doubled χ²/ndf in the low-pT central OS cells. Agent reading: T is ONE threshold, so the polyu
  R_p = T (D2) also returns to 0.5 everywhere, and the > 74 GeV H1/H2 tiers (R ≤ T) follow; H3 [0.2, 0.3] unchanged. Backup
  of the T = 0.4 fits: mc_trig_eff/backup/pre_T05_20261207/, plots: plots/pp_trigger_efficiency/backup_pre_T05_20261207/.
  Before/after C and χ²/ndf per cell → R5.
- D13 (USER 2026-12-07) The inclusive (all pT, all η^pair) cell is no longer fitted or drawn (fit_dr_corrections.cxx,
  plot_dr_correction_fits.cxx): ε_ΔR is only ever applied per cell. Verified: refit with T = 0.4 into a scratch dir reproduces all
  576 per-cell (TF1 params, χ²/ndf, fit_ok) of the 12 pp files bit-for-bit.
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
- 2026-12-10 PROPAGATED (crossx_raa_propagation_20261210.md): pp crossx (12-10 02:00, pinned dr_correction_fitrange_window_add0p4/) replotted (stage 6, stage 8) and in R_AA; closure made while nominal == window set snapshotted to mc_trig_eff/backup/closure_window_add0p4_20261210/. pp integrated ×1.0023 vs the 12-03 file.

## Results & Observations
- Closure after T = 0.5 (stitch stages 4–8 rerun 2026-12-07, inclusive, cascade, 9-η, all pT): OS all-pairs 1.0019 → 1.0005, OS signal
  0.9899 → 0.9946; SS all 1.0069, SS signal 0.9921.
### R8 Stage 3: fit range ΔR ≤ clamp(q + 0.4, 0.5, 1) (study, 2026-12-10)
- x_hi per pair-pT bin: 0.976, 0.833, 0.726, 0.655, 0.601, 0.566, 0.522, 0.500. Fits: mc_trig_eff/dr_correction_fitrange_window_add0p4/
  (12 files, stamp `fit_range_rule`); nominal untouched (env-unset refit = 576/576 cells identical). Table (all cells):
  plots/.../step3_dr_fit/fit_range_window_compr/nominal_vs_window_plateau_chi2_table.txt; overlays (applied curves, both signs,
  D11 cascade) in the same dir: plot_dr_fit_applied.cxx+("pp_full", true, <variant dir>, "fit range #DeltaR #leq max(0.5, q + 0.4)", "fit_range_window_compr").
- expo (the applied form almost everywhere): the far-ΔR-pulled baselines go away — SS [18.2,25.8)×(2,2.2) C 1.148 → 0.972, χ²/ndf
  10.03 → 2.18; OS [18.2,25.8)×(−2.2,−2) 1.107 → 0.995; OS 3-|η| [25.8,36.7)×[2,2.2) 1.124 → 1.010. No expo fit lost/gained; mean
  χ²/ndf OS 9-η 2.190 → 2.279, SS 1.356 → 1.143. Cells whose far points are already D6-gated are unchanged (e.g. 52–74 GeV forward).
- polyu (R_p = 0.5 FIXED): applied OS D47 cells move little except OS 9-η [18.2,25.8)×(−2.2,−2) C 1.117 → 1.034 and [25.8,36.7)×(2,2.2)
  1.146 → 1.064; ≥ 36.7 GeV polyu plateaus become poorly pinned (x_hi 0.52–0.60 leaves ≤ 2 points beyond R_p) and drop (e.g. OS
  [52.2,74.2)×(−0.5,0.5) 0.938 → 0.808) — all OFF the crossx path (OS polyu only in D47 cells ≤ 36.7 GeV; SS = expo everywhere).
  In the top pT bin x_hi = 0.5 = T = polyu R_p: no point beyond the reach, C is extrapolated (e.g. polyu OS 3-|η| [105.5,150)×[0,1)
  C 0.487 → 0.263, fit_ok 1) — off the crossx path, but a caveat of the rule's 0.5 floor. Upper end inclusive (ΔR ≤ x_hi).
### R6 Stage 2 S1: signal-region ΔR window (data, 2026-12-07)
pp24 data 2mu4 Tight crossx signal region (OS 509919 / SS 37508 pairs = the crossx counts exactly). One-sided 2.5σ upper-tail
quantile q (P(ΔR > q) = 6.2e-3), OS η-integrated per coarse pT bin: 0.576, 0.433, 0.326, 0.255, 0.201, 0.166, 0.122, 0.070
(crossx-weighted 0.584 … 0.079; SS 0.581, 0.436, 0.330, 0.254, 0.214, then N = 18/2/2). Lower 0.6 % quantile 0.18 → 0.02.
Kinematic (ΔR_max ≈ m/√(pT_min(pT − pT_min)) at the window's top mass); NO sign dependence, NO η^pair dependence beyond
statistics (ΔR is longitudinally boost-invariant) → reference = OS η-integrated, one line. Consequence: from 18 GeV up the
signal never reaches ΔR > 0.33, i.e. only the turn-on (and the approach to C) matters; the far-ΔR plateau points only enter
through C. Plots/table: plots/pp_trigger_efficiency/mc_based/step3_dr_fit/signal_region_dr_window/; product
pp_2024/dr_signal_region_quantiles_pp_2024_2mu4_tight.root; macro plot_dr_signal_region_quantiles.cxx.
### R7 Stage 2 S2/S3: N_eff gate (2026-12-07; fits = T 0.4 production)
- S2: the D6 gate already applies > 74 GeV (same point graph feeds the H tiers): 147 OS / 151 SS 9-η points excluded in pT bins 7–8.
- S3 (subagent, diag_dr_neff_pulled_baseline.cxx; plots + full table step3_dr_fit/diagnosis_neff_gate/): 140 accepted 9-η expo
  cells, 10 with |C − 1| > 0.10, 16 with 0.05–0.10, 29 with a pull² > 9 point. SS [18.2,25.8)×(2,2.2) C 1.148: pulling ΔR 0.925
  (N_eff 9.9) and 0.975 (8.8); gate 10 → C 0.985 ± 0.019, χ²/ndf 10 → 2.1 (17/20 points). But OS [18.2,25.8)×(−2.2,−2) pulling point
  has N_eff 14.4 (needs gate 20), OS [25.8,36.7)×(2,2.2) is pulled by a HEALTHY ΔR 0.025 point (N_eff 268, shape misfit); the
  leverage plateau points have N_eff 6–31, so gate ≥ 20 removes the plateau in 8/10 primary cells and guts > 74 GeV (≤ 5 points).
  Discriminant that works: q = (σ/y)√N_eff (median 0.62, 10–90 % 0.35–1.06); the two ΔR 0.975 pullers have q = 0.03 / 0.05 (errors
  20–30× below their own Poisson floor = R1 degenerate conditional error). → a stricter N_eff gate is NOT a clean fix; an
  error-model floor / q-gate is (USER decision; fraction of points with q < 0.2 not yet counted).
### R5 T = 0.4 → 0.5 (D12), 2026-12-07 — plateau C and χ²/ndf before/after (full table: scratch cmpT_table.txt, summary here)
- Only cells whose R sat at the 0.4 limit move; |η^pair| ≥ 2 cells bit-identical. No accepted fit lost/gained in any expo file.
- expo mean χ²/ndf (cells ok in both): OS 9-η 2.451 → 2.190, SS 9-η 1.391 → 1.356, OS 3-|η| 2.872 → 2.258, SS 3-|η| 1.838 → 1.817.
  OS 9-η (−0.5,0.5): 10.89 → 5.47 (9–12.8), 5.45 → 2.95 (12.8–18.2), 3.19 → 1.53 (18.2–25.8), 2.91 → 1.96 (25.8–36.7),
  2.71 → 1.88 (36.7–52.2). Plateaus move UP by +0.004…+0.024 (toward/above 1), e.g. OS (−0.5,0.5) 0.996 → 1.008, 0.969 → 0.986,
  0.948 → 0.972. NO expo cell (either sign, either grouping) has C further from 1 by > 0.05, |ΔC| > 0.05 or χ² ×1.5. Several OS
  central cells still sit at R = 0.5 (limit).
- polyu (R_p = T is FIXED, not a bound): mean χ²/ndf WORSE, OS 9-η 1.817 → 1.963, SS 1.505 → 1.592, OS 3-|η| 2.040 → 2.311.
  Applied polyu cells (OS D47: |η^pair| < 1 × 9–18.2 GeV; the 2.0–2.2 ones unchanged): χ²/ndf 1.70 → 0.82, 1.91 → 1.38, 1.20 → 1.12,
  0.76 → 0.61, 2.30 → 2.35, 1.72 → 1.57; C shifts ≤ +0.011 → fine. Worse cells are all OFF the crossx path (SS polyu, OS polyu
  > 52 GeV, polyu 3-|η|): e.g. OS polyu [105.5,150)×(−1,−0.5) C 0.712 → 0.230, SS polyu 3-|η| [9,12.8) and [12.8,18.2) × [0,1) and
  SS 9-η [12.8,18.2)×(−1,−0.5) lose fit_ok.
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

- 2026-12-07 Stage 2 DONE: S1 plot_dr_signal_region_quantiles.cxx (R6); S2 gate check (R7); S3 diag_dr_neff_pulled_baseline.cxx
  (subagent, R7); D12 T = 0.5 (backups pre_T05_20261207; 12 fits refitted; R5; stitch FIRST_STAGE=4 rerun 19:51–20:10 rc 0: fit
  plots, pair eff, closures os/ss × 9/3, closure plots, comparisons, applied); D13 inclusive removal (fitter + plotter; 576-cell
  bit-identity check; 24 live pp inclusive PNGs deleted, backups untouched); S4 plot_dr_fit_applied.cxx → step3_dr_fit/applied/
  (8 PNG, stitch stage 8). /review-analysis-code APPROVED it.2 (log .claude/logs/review-analysis-code-20261207-195123-pp-dr-fit-stage2.md).

- 2026-12-10 Stage 3 DONE (study): WindowFitRange (dr_correction_reach.h) + cell_xhi in fit_dr_corrections.cxx; variant fits
  dr_correction_fitrange_window_add0p4/; comparison mode of plot_dr_fit_applied.cxx (+ legend-style bug fix in the nominal applied
  figures); /review-analysis-code APPROVED it.2 (log review-analysis-code-20261210-011431-pp-dr-fit-window-range.md). R8.

## Remaining Work
- (2026-12-10) USER: adopt the D16 capped expected-variance error model (R9)? If yes: kDefaultErrModel = "expected", refit, install,
  stitch 4–8 + truth-binned chain (closure rule), pp crossx refill. pp crossx itself NOT refilled after D15 (other agent / user).
- [DONE 2026-12-10, D15] USER: adopt the data-window fit range (R8) as nominal? If yes: default the rule on (or make the env the pipeline
  default), refit, rerun stitch stages 4–8 (closures!) and hand the crossx refill over; decide polyu behaviour at x_hi = 0.5.
- (2026-12-07) IntNote: replace Fig. fig:eff:trig:epsdr (trigeff_epsdr_fit_inclusive.png, trigger_efficiency.tex ~409, "χ²/ndf = 7.9"
  — no longer producible after D13) by the step3_dr_fit/applied/ figures + the signal-region ΔR window (R6). FUTURE TO-DO (user).
  USER 2026-12-09: the applied sets are THE note figures and must always follow the live crossx ΔR procedure (never legacy) — rule
  recorded in academic_writing_workflow.md G4 (with the Pb+Pb twin, pbpb_overlay_full_efficiencies.md D30).
- (2026-12-07) USER decisions: error-model fix for degenerate-error points (R7: q-gate / σ floor) vs stricter N_eff gate; optional
  per-pT fit range tied to the data ΔR window (R6: ≥ 18 GeV the signal never exceeds ΔR 0.33, yet far-ΔR points set C).
- (2026-12-07) Stale after D12: pp crossx (all versions) + R_AA input + reco-eff η^pair reweight target; truth-binned chain fits
  (dr_correction_fits_pp24_full_truthbin_*, T = 0.4); Pb+Pb untouched. Quantile product is not regenerated by the stitch pipeline
  (rerun plot_dr_signal_region_quantiles.cxx if the data NTuples or the crossx selection change).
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

## Stage 2 (USER 2026-12-07, session "pp dR fit") — signal-relevant ΔR window, N_eff gate, applied plots, inclusive removal
Request: (1) per coarse pair-pT bin, the ΔR range populated by signal-region pairs: ΔR distribution with the signal selection + a
vertical line at the one-sided 2.5σ upper-tail quantile q = Q(1 − p), p = 1 − Φ(2.5) = 6.21e-3 (distribution-free, no Gaussian
assumption); compare OS vs SS and the 9 signed η^pair cells / 5 |η^pair| bins (0–0.5–1–1.5–2–2.2) in pair-pT subplots (diagnosis).
(2) Is the D6 N_eff ≥ 5 gate applied > 74 GeV? if not apply + refit. (3) N_eff vs ΔR in cells with a pulled baseline (|C − 1| > 10 %,
also listed > 5 %; e.g. SS [18.2,25.8)×(2,2.2) C = 1.15 from ΔR 0.975: 1.23 ± 0.0135) — can a stricter N_eff gate remove the
pulling points? (diagnosis). (4) step3_dr_fit/applied/: the APPLIED ε_ΔR (D11 cascade, exactly the crossx evaluator) in the 9-η fit-plot
layout + the 2.5σ lines; synced with the crossx code; IntNote update = future to-do. (5) Remove the inclusive (all pT, all η) ΔR fit
plots AND code (fits are only ever applied per (pT, η^pair) cell).
Agent readings: sample for (1) = pp24 DATA, 2mu4, Tight, crossx signal_cuts (ParamsSet SignalMinv/SignalPairPt/FiducialGap/
PairFiducialEta), from the ntuple-processing output muon_pairs_pp_2024_2mu4_mindR_0_02.root (sign1 = SS, sign2 = OS) — the pairs the
correction multiplies; unweighted counts, cross-checked (OS) against the crossx-weighted h3d_crossx_dr_vs_pair_eta_vs_pair_pt_w_signal_cuts.
Plan: S1 macro plot_dr_signal_region_quantiles.cxx (diagnosis; ROOT product with q per sign × pT × η for S4); S2 code check + gexcl
count in > 74 GeV cells; S3 diagnosis macro (N_eff vs ΔR, candidate thresholds); S4 plot_dr_fit_applied.cxx [/review-plot, §3f] wired
into run_mc_trigeff_mu4_stitch.sh; S5 drop the inclusive cell from fit_dr_corrections.cxx + plot_dr_correction_fits.cxx, verify the
per-cell fits unchanged, delete inclusive PNGs [/review-analysis-code].

## Stage 3 (USER 2026-12-10) — fit range tied to the data ΔR window (STUDY; nominal untouched)
Request: restrict each pp Step-3 fit to ΔR ≤ x_hi with x_hi = clamp(g(q), 0.5, 1), q = the R6 data signal-region quantile of the cell's
pair-pT bin (OS, η-integrated), g = q + const or q × const — not too tight, so points beyond the turn-on still pin the plateau. D6
gate unchanged. Plot nominal vs tightened fits, SS + OS, overlaid. Error model: explain only, do not touch.
Plan (agent): g = q + 0.4 (D14 below); opt-in env MCTRIGEFF_DRFIT_RANGE=window_add:0.4 (also window_mul:<k>) in fit_dr_corrections.cxx
→ cell fit_hi used by the expo region-A fit, the > 74 GeV tiers (replaces their fixed 0.5) and polyu (TF1 range during the fit only);
interp untouched (not a fit); written with MCTRIGEFF_DRCORR_FIT_DIR = mc_trig_eff/dr_correction_fitrange_window_add0p4/ (12 files);
comparison = plot_dr_fit_applied.cxx STUDY mode (optional args cmp_fit_dir, cmp_label, out_sub): APPLIED curves (D11 cascade)
nominal vs variant, both signs → step3_dr_fit/fit_range_window_compr/ (implemented that way instead of a new macro: one code path). [/review-analysis-code + /review-plot]
- D14 (agent, from the request's two options) g = q + 0.4, not q × k: with T = 0.5 a plateau needs points beyond R ≤ 0.5. q + 0.4 gives
  x_hi = 0.98/0.83/0.73/0.66/0.60/0.57 (9–74 GeV) → ≥ 2–9 points (0.05 bins) beyond 0.5 everywhere in region A, and 0.52/0.50 above 74
  GeV (= the tiers' current [0, 0.5]). q × 2 gives 1.0/0.87/0.65/0.51/0.50/0.50 → no plateau point beyond 0.5 from 25.8 GeV up.

## Stage 4 (USER 2026-12-10) — adopt the data-window fit range; fix the ε_ΔR point-error model
Request: (1) use the ΔR ≤ max(0.5, q + 0.4) range (NOMINAL now); x_hi line on the plots in a lighter colour. (2) fix the error
function and compare directly with the current one, both with the window range.
- D15 (USER) window rule NOMINAL for pp Step-3 expo/polyu (incl. > 74 GeV tiers): MCTRIGEFF_DRFIT_RANGE unset = window_add:0.4;
  "none" = the old [0,1] / [0,0.5].
- D16 (agent; USER asked for "fix") ERROR MODEL. Old ("fired"): Var(N) = A − R·B = Σ_FIRED a_i²(1 − p_i), p_i = ε1ε2·R — a plug-in
  estimate built from the pairs that happened to fire; for a bin carried by 1–2 heavy events it is itself very noisy and can come out
  ~0 by cancellation (R1/R7: 1.23 ± 0.0135 at N_eff 8.8). New ("expected"): the SAME binomial model, but its expectation evaluated
  over ALL pairs of the bin: Var(N) = Σ_ALL a_i² p_i(1 − p_i) = R·Σ_all a_i² ε_n,i − R²·Σ_all a_i² ε_n,i² (errC, errD: new Step-3
  histograms on the DENOMINATOR node; nominal SF = 1 ⇒ errC = Σ w²/(ε1ε2), errD = Σ w²) [AMENDED: p capped at ε1ε2·min(R,1), see R9]. It does
  not depend on which heavy events fired → no degenerate errors. Same boundary fallback (var ≈ 0 → max(R,1)/N_eff). pp only
  (DrReach::Applies); Pb+Pb untouched. Env MCTRIGEFF_DR_ERR_MODEL = expected | fired; code default kDefaultErrModel = "fired"
  (= the installed crossx files) until USER adoption — a default ahead of the installed files would switch the crossx on any stage-3 rerun.
- 2026-12-10 (USER, mid-task: "update the root file for applying to crossx") D15 INSTALLED: the 12 nominal pp fit files in
  mc_trig_eff/dr_correction/ replaced (atomic cp+mv) by the window_add:0.4 fits (byte-identical to dr_correction_fitrange_window_add0p4/,
  i.e. window range + the OLD fired-only errors; error model D16 not yet validated). Crossx evaluator load: D11 cascade 144 cells, OS 1 /
  SS 3 off own 9-η, 0 none (unchanged). Pre-switch fits: backup/pre_window_experr_20261210/. Stitch stages 4–8 re-sync launched (closure
  rule). pp crossx refill = the other agent (pp MC/data comparison) / user.
- 2026-12-10 02:08 stitch 4–8 re-sync on the D15 fits DONE (rc 0, log scratchpad stitch_window.log): closure 9-η crossx_hybrid
  OS all-pairs 1.00039, signal 0.99654 (12-09: 1.0001 / 0.9966); region A 1711366 evaluations own 9-η (75.2 % expo, 24.8 % polyu),
  192 own 3-|η|. Applied plots now show the fit-range upper end as a light (kViolet−9) dotted line with its value in the legend.
Plan: back up fits/plots/hists (tag pre_window_experr_20261210); filler errC/errD (Step 3); ratio helper optional (errC, errD);
fitter + fit plotter pass them for pp; refill Step 3 (verify old histograms bit-identical); fits: nominal (window + expected) and
comparison (window + fired → dr_correction_window_fired_err/); error-ratio diagnosis + applied comparison plots; stitch 3–8 +
truth-binned chain (closure rule 2026-12-09); /review-analysis-code (+ /review-plot for the applied figures).

### R9 Stage 4: ratio-error model — fired (round 7) vs expected (D16), both with the D15 window range (2026-12-10)
- Implementation: FillMCTrigEffHists.cxx books errC/errD on the Step-3 DENOMINATOR node (also for Pb+Pb refills — unused there,
  Applies() false); refill 02:11: all 69 pre-existing objects content-identical to backup/pre_window_experr_20261210/hists/, +24 new.
  Ratio helper DrCellRatioMultiRange/DrGroupCellRatio optional (errC, errD) → SetExpectedRatioErrors; fitter switch
  DrReach::UseExpectedErrors (env MCTRIGEFF_DR_ERR_MODEL; code default kDefaultErrModel = "fired" = installed files; pp only);
  fit files stamp `ratio_error_model` (missing stamp = fired); plot_dr_correction_fits draws points with the stamped model.
- D16 AMENDED (review it.1, 2026-12-10): with p_i = ε1ε2·R the expected bracket R·C − R²·Dq = R·C(1 − ⟨p⟩) ALSO cancels when R > 1
  (536/1372 OS, 559/1350 SS 9-η bins; one heavy fired pair gives R = 1/ε, ⟨p⟩ = 1 exactly) — the first version's headline examples
  were the 1/n fallback, not the variance. Fix: p_i = ε1ε2·min(R, 1) (physical boundary) ⇒ ⟨p⟩ ≤ max ε < 1, Var > 0. Fallback
  now only reached for R = 0 in practice (19 bins, none fitted); 0 fitted points use it (fired form: 2). Cap bias (review it.2): for a
  true R > 1 the errors over-cover; for an upward fluctuation of a true R < 1 they under-cover mildly (~16 % at R_true 0.9, ⟨ε⟩ 0.85).
  Variant files carry the pre-amendment stamp text (prefix "expected" is what the plotter reads). Installed expo_os_nocorr_9eta was
  rewritten 02:22 by a default-path check refit — content-identical (+ fired stamp).
- Refits: mc_trig_eff/dr_correction_window_fired_err/ = content-identical to the installed crossx files (12/12; stamp key only)
  → the code change is a no-op on the current path; mc_trig_eff/dr_correction_window_expected_err/ = the capped D16 variant.
- Point errors (diag_dr_ratio_error_model.cxx, 1799 fitted points, step3_dr_fit/error_model_compr/): σ_fired/σ_expected median
  0.96–1.00 per pT bin and sign; 33 points < 0.5 (OS 27, SS 6), concentrated ≥ 36.7 GeV opposite sign. Examples: OS [105.5,150) cell 8 ΔR 0.275
  1.128 ± 0.018 → ± 0.114 (N_eff 9.8); OS [74.2,105.5) central ΔR 0.025 ± 0.0035 → ± 0.0165 (N_eff 785: the fired plug-in misses the
  a²-weight of heavy pairs that did not fire); R1 example SS [18.2,25.8)×(2,2.2) ΔR 0.975 (outside the window range now):
  1.231 ± 0.0135 → ± 0.149.
- Fits (table fired_vs_expected_err_plateau_chi2_table.txt): mean χ²/ndf expo OS 9-η 2.28 → 1.46, SS 1.14 → 0.92; polyu OS 9-η 2.21 →
  1.66 (χ² not like-for-like). fit_ok: 2 polyu fits gained, none lost. expo 9-η |ΔC| > 0.05 in 11 cells (all ≥ 25.8 GeV forward or
  ≥ 52 GeV, plus SS 9–12.8 GeV (2,2.2)): 7 move toward 1 (e.g. OS [52.2,74.2)×(−0.5,0.5) 0.894 → 0.957; SS [74.2,105.5)×(−1,−0.5)
  0.840 → 0.966; OS [36.7,52.2)×(−2,−1.5) 1.048 → 0.990), 4 further (OS [52.2,74.2)×(2,2.2) 1.024 → 0.951; SS [52.2,74.2)×(−2.2,−2)
  1.055 → 0.909; and two leaving the fixed C ≡ 1 tier for 0.944/0.947: OS (−1,−0.5), SS (0.5,1) at 74–105 GeV).
  Applied overlay: step3_dr_fit/error_model_compr/dr_fit_applied_*.png (points drawn with the nominal = fired errors).
- Crossx files NOT switched to D16 (awaiting USER).

## Latest Stage
2026-12-10: Stage 4 DONE — D15 window fit range NOMINAL (crossx fit files installed, closure re-synced, applied plots /review-plot APPROVED it.1); D16 capped expected-variance error model implemented OPT-IN + compared (R9, /review-analysis-code APPROVED it.2); awaiting USER: adopt D16? (then default kDefaultErrModel = expected, refit stage 3, stitch 4–8, truth chain, crossx refill). Stage 3 (study) superseded by D15. 2026-12-07: Stage 2 S1–S5 + D12 DONE; reviews APPROVED (/review-analysis-code it.2, /review-plot it.2 — log review-plot-20261207-201835-pp-applied-dr-fit.md). Open: USER decisions in Remaining Work (error model, fit range vs data window); IntNote figure swap (future). Previous: 2026-12-03: D11 wiring (step 7) DONE + committed, unreviewed (user stopped review); crossx refill handed to the RAA rerun agent; step 8
(applied plots) DONE, unreviewed.
