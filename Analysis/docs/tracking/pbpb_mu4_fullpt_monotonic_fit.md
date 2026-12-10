# Pb+Pb mu4 efficiency: full-pT joint centrality fit, monotonic over the full pT range, asymptotically flat high-pT form

Mode: **IMPLEMENTATION**. Opened 2026-12-07. Successor of `pbpb_mu4_ctr_isotonic_fit.md` (split_sb_d03 = blend of the per-class
low-pT fit L_c into an ordered high-pT H_c over 8–13.24 GeV). Parent T&P definition: `pbpb_overlay_full_efficiencies.md` §3b + D11.

## Objective (USER 2026-12-07)
Problems with split_inv / split_sb: (1) the L_c → H_c blend over 8–13.24 GeV produces visible kinks = unphysical pT dependence;
(2) P_c[1 + b_c(10/pT)] keeps a considerable slope up to 60 GeV — unphysical: as pT grows the track curvature → 0 and the efficiency
must asymptote to a constant; monotonicity alone does not constrain this (50–80 % can run to the cap); the shared slope b "fixes" it
but forbids real per-class shape differences. Low-pT data already show the monotonic centrality ordering (occupancy: peripheral
turns on earlier and is more efficient, at low AND high pT). New procedure: ONE full-pT-range joint fit of the 6 centrality classes
per unit, approximate monotonicity imposed over the FULL pT range, with a function that captures the pT dependence but asymptotes
to a constant. Candidate requested: Fermi × {1 + b [pT/(pT + c)]^a}, a, b, c fitted, c constrained (bound to be found by tests).
Try other strong candidates; recommend the best and most physical one, judged on DATA. Then fit MC with it for an MC/data comparison.

## Physics Procedure (AUTHORITATIVE)
1. **Motivation.** mu4 T&P efficiency ε_c(pT) per 0.1 q·η, charge, centrality class c (6 crossx classes). Occupancy can only cost
   efficiency → ε_peripheral ≥ ε_central (within a tolerance δ) at every pT. Above the turn-on the residual pT dependence comes from
   the momentum-dependent part of the trigger/reconstruction (multiple scattering, sagitta resolution vs. the threshold), which
   vanishes as 1/pT → 0 → ε_c(pT) → const as pT → ∞, and must be essentially flat well above the turn-on.
2. **Top-level.** Per sample s ∈ {2023, 2024, 2025, 2026, 2024+25+26} (data) and the overlay MC, per (charge, 0.1 q·η) unit:
     Φ = Σ_c χ²_c(ε_c) + Σ_{i<j} Σ_{p∈G} [max(0, ε̂_i(p) − ε̂_j(p) − δ)/τ]²
   ε_c(pT) = F_c(pT) · S_c(pT), F = A/[1 + exp((x0 − pT)/w)] (Fermi, limits of the default form: A ∈ [0.3, 1.2], x0 ∈ [0, 10],
   w ∈ [0.2, 10]); S → const for pT → ∞ (candidate forms §3). ε̂ = min(ε, 1) (as applied). i < j: i more central; ALL pairs.
   G = 0.05 GeV steps over [4.5, 8) GeV + 30 log points over [8, 80] GeV (4.5 = analysis single-muon threshold; the efficiency is
   never applied below it); ε̂_c on G = the APPLIED curve min(ε_c(clamp(pT, max(4, first point_c), 60)), 1) (D3).
   δ = 0.03 nominal (inherited, USER 2026-12-02), τ continuation 1e-2 → 3e-3 → 1e-3 (as the isotonic study).
   χ²_c on the class's T&P points in Mu4FineQEta::PtEdges(data) (data) — the O grouping, no new binning; σ = point error on the
   side of the curve (floor 1e-4). Applied as every Mu4FineQEta fit: from the first measured point, TF1 range [4, 60] GeV held
   above 60, capped at 1.
3. **Candidate S forms** (b ∈ [−1, 1] in all; tail = the leading large-pT deviation from the asymptote):
   U (user)  S = 1 + b [pT/(pT + c)]^a              tail ∝ b·a·c / pT
   H (Hill)  S = 1 + b pT^n / (pT^n + c^n)          tail ∝ b·(c/pT)^n   (n ≥ 1: faster than 1/pT)
   E (expo)  S = 1 + b [1 − exp(−(pT − 4)/λ)]       tail ∝ exp(−pT/λ)   (= the default form with d = 0)
   D (default form, Fermi × [1 + b u + d u²], u = exp(−(pT−4)/λ), λ ≤ 15): reference (= the old `full` method's model).
   The bound on the scale (c or λ) is SCANNED (§3a) and fixed from the data: Σχ² vs bound, high-pT flatness, cap runaways.
   3a. Physicality metrics (per class curve as applied): relative slope s60 = d ln ε / d ln pT at 60 GeV and Δ(30→60) = ε(60) −
       ε(30); fraction of curves with |Δ(30→60)| > 0.02; curves capped at 1 at 20 / 60 GeV.
   3b. Shape sharing variants: per-class (a, b, c) [default] vs shared scale (c and a/n common to the 6 classes, b_c per class).
4. **Comparison (data, per sample)**: Σχ² (all points, < 8 GeV, 8–20 GeV, ≥ 20 GeV) vs O (per-class default form, free) and the
   current split_sb_d03 and the old full_d03; ordering (max inversion over [4.5, 60] GeV, fraction of units > 3 %); 6-class spread
   at 60 GeV; physicality metrics 3a; kink check: max |d²ε/d(ln pT)²| over 8–14 GeV vs neighbouring ranges (split blend kinks).
   Centrality-shape plots of the chosen candidate(s) via `plot_pbpb_mu4_centrality_shapes.cxx` variant `iso_<method>`.
5. **MC.** The chosen form + constraint fitted to the overlay FULL MC (production per-class graphs g_mc_pt_vs_q_eta_<charge>_<q·η>
   of `singles_fits/single_mu_effcy_pT_fit_mc_hijing_overlay_pbpb24_full_ctr*.root`; forward exclusion already applied there;
   MC fit low edge 4 GeV = MCStep1MinPt), same Φ; MC vs data comparison plots per class.
6. **Negative constraints.** Nothing propagated to crossx / R_AA (the R_AA input stays split_sb_d03 until the USER decides); existing
   fit files untouched (new files `single_mu_effcy_pT_fit_iso_<tag>.root` only); no new pT/q·η binning; no interpolation (D45);
   classes = GetDrCorrCtrBin crossx classes; same T&P definition (num 2mu4 / den mu4, BayesDivide, x = den mean pT).

## Design Decisions
- D1 (2026-12-07) penalty grid starts at 4.5 GeV (analysis threshold), not 10 GeV: USER requires ordering over the full pT range.
- D2 (2026-12-07) fit points = PtEdges(data) (O grouping) — the only canonical full-range grouping; H grouping is high-pT only.
- D3 (2026-12-07, code review it.1) penalty on the APPLIED curve (held below the first point and above 60 GeV) on a grid dense in the
  turn-on. Old: raw formula on 24 (then 48) log points 4.5–80. Problems: (a) MC forward-excluded bins (first point 5.2–6.3 GeV) were
  constrained on unmeasured extrapolation (≈ 31 of the MC Δχ² 54); (b) inversions up to 0.039 at 4.6–5.2 GeV between grid points.
  Physics reason: the ordering is a statement about the efficiency as applied; it must hold wherever it is applied (pT ≥ 4.5 GeV).

## Implementation Plan
1. `fit_pbpb_mu4_ctr_fullpt_mono.cxx`: forms U/H/E/D, bound variants, free + δ = 0.03 (+ strict), per-class free fits as starts,
   joint τ-continuation (reuse PbPbIso minimiser pattern). Outputs `iso_<tag>` files compatible with the plotter/compare. (§2, §3)
   /review-analysis-code (§2, §3, §6).
2. Bound scan on data24 + data24_25_26 (§3, 3a) → fix the constraint per form. 
3. All 5 data samples for the finalists; comparison macro (§4) + centrality-shape plots. /review-plot.
4. MC fit (§5) + MC vs data plots. /review-plot.
5. Results → USER.
6. [DONE 2026-12-10] (USER 2026-12-10) overlay MC ΔR chain on fp_D_l8_w2_d03 MC singles: Step-3/4 hists (inverse weights) → merged units → ΔR fits
   (both forms, OS + SS as nominal driver) → closure, in a SEPARATE product tree; closure plots fp_D vs original. (§5, overlay doc §2)
   Mechanism: opt-in env MCTRIGEFF_MU4_SINGLES_VARIANT=fp_D_l8_w2_d03 (overlay FULL only, throws elsewhere) moves EVERY chain product
   (singles_fits, hists, dr_correction, closure) to <overlay FULL>/mu4_singles_variants/<v>/mc_trig_eff/ and plot_root to
   plots/pbpb_trigger_efficiency/mu4_singles_<v>/; per-class singles files = nominal files with only the f_mc_* TF1 replaced by the
   fp_D class curve (same formula string, range [4,60], same graphs — verified). NOMINAL PATHS UNTOUCHED (an R_AA agent reads them;
   USER: promote fp_D + back up original only after the closure supports it, not now). Code in git worktree. /review-analysis-code.

## Progress Log
- 2026-12-07 step 1: `fit_pbpb_mu4_ctr_fullpt_mono.cxx` (forms U/H/E/D + curvature-Fermi KE/KD; per-class multi-start free fits → joint
  τ-continuation + Simplex/Migrad polish, as PbPbIso) and `compare_pbpb_mu4_fullpt_mono.cxx` (§4 metrics). Machinery check: fp_D_l15_free
  2024 Σχ² 2826.1 vs the isotonic full_free 2836.4 (same model, same 5660 points; slightly better minimum).
- 2026-12-07 step 2 (free fits, 2024, Σχ² on 5660 aligned D points; χ²/N <8 | 8–20 | ≥20 GeV; f|Δ| = fraction of curves |ε(60)−ε(30)| > 0.02;
  kink = median max|d²ε/d(ln pT)²| over 8–14 GeV / that over 14–30 GeV):
    O 3084.5 (0.592|0.356|0.573, kink 3.7) · split_sb_d03 3426.0 (0.592|0.521|0.757, kink 27.1) · full_d03 3065.9
    D λ≤15 2826.1 (0.544|0.299|0.551, f|Δ| 0.22) · E λ≤15 3325.4 · H c≤20 2993.2 (0.583|0.300|0.575, f|Δ| 0.06)
    U c≤3 / 10 / 40 / c∈[10,60]: 3776.4 / 3692.1 / 3671.9 / 3756.2 (U c≤10: 0.710|0.483|0.614, f|Δ| 0.46, cap60 140/528).
  → the split blend kink is real (27× vs 3–4 for any single-form curve). U is poor for EVERY c bound (+850…+950 vs D for the same
    6 parameters/class): [pT/(pT+c)]^a cannot shape the region just above threshold, and its 1/pT tail (∝ b·a·c/pT) keeps a slope to 60 GeV.
    E (= D without u²) +500: the post-threshold shape needs two terms.

- 2026-12-07 step 2 cont. (2024 free): D λ≤15/8/5/3 2826.1/2872.2/2929.7/3042.2; H c≤5/10/20/40 3502.4/3175.2/2993.2/2921.3;
  curvature-Fermi KE λ≤5/15 3521.1/3411.0, KD λ≤5/15 3047.3/2941.0 (worse than the pT Fermi → dropped);
  R (= D's two-term series in the rational variable v = c/(pT−4+c), 1/pT tail, user-inspired) c≤1/2/5/10 3257.2/3176.1/3093.4/3063.7
  → the data prefer an EXPONENTIAL approach to the plateau over any 1/pT tail. Free D parameters (λ≤8): w median 0.50 GeV,
  28/528 curves w > 2 GeV (slow Fermi rise to 60 GeV); b, d often at ±1 cancelling (bumps) — the ordering fixes most bumps.
- 2026-12-07 step 2 (2024 CONSTRAINED δ = 0.03, grid 4.5–80 GeV; same 5660 points):
    method          Σχ²     <8     8–20   ≥20   | f|Δ30→60|>0.02  kink  cap20 cap60 spread60
    O (unordered)   3084.5  0.592  0.356  0.573 | 0.22            3.7   29    60    0.220
    split_sb_d03    3426.0  0.592  0.521  0.757 | 0.13            27.1  23    30    0.077
    full_d03 (old)  3065.9  0.541  0.424  0.679 | 0.09            4.7   38    56    0.111
    D λ≤15          3101.4  0.562  0.403  0.659 | 0.12            4.4   32    56    0.128
    D λ≤8           3106.9  0.555  0.412  0.685 | 0.01            4.8   30    40    0.101
    D λ≤5           3129.6  0.550  0.419  0.718 | 0.00            6.4   25    28    0.092
    D λ≤8, w≤2      3110.9  0.554  0.415  0.687 | 0.01            5.1   29    37    0.095
    D λ≤8, w≤1      3112.5                      | 0.01            5.2   31    38    0.101
    D λ≤5, w≤2      3132.5  0.550  0.422  0.720 | 0.00            6.6   22    25    0.090
    H c≤20          3273.6  0.601  0.401  0.694 | 0.02            8.7   24    36    0.095
  Constraint active in 83–85/88 units; Δχ² vs free per unit median ≈ 2–3. Ordering holds to δ (+1e-3 between grid points).
  Plots `centrality_dependence_fullpt_mono/fp_D_l8_{free,d03}/data24/`: no blend kink; remaining: the one-sided ordering lets
  a low-statistics peripheral class rise to the cap at 15–20 GeV (2024 μ+ q·η [−0.2, −0.1) 50–80 %, data 1.0 ± large).
  Finalists D λ≤8 (w≤10 / w≤2), D λ≤5 w≤2 → all samples; U c≤10 / c∈[10,60] constrained on 2024 for the record.

- 2026-12-07 step 3 (all samples, grid 24 points; Σχ² on the aligned D points; ≥20 = χ²/N of points ≥ 20 GeV; f>3.5 = fraction of units
  with an inversion > 3.5 % on a 40-point check grid 4.5–60 GeV, of which ≥ 10 GeV in brackets):
    sample  O(unordered)  split_sb_d03        full_d03     D λ≤8 free  D λ≤8 d03                    D λ≤8 w≤2 d03  D λ≤5 w≤2 d03
    2023    3137.3        3500.9 kink 30.6    3119.1       2892.0      3119.5 f 0.09(0.00) cap60 24  3132.4         3177.9
    2024    3084.5        3426.0 kink 27.1    3065.9       2872.2      3106.9 f 0.17(0.00) cap60 40  3110.9         3132.5
    2025    3422.7        3717.0 kink 28.1    3115.8       3000.3      3119.3 f 0.07(0.00) cap60 12  3122.9         3166.6
    2026    3336.5        3623.0 kink 28.4    3057.1       2992.6      3087.2 f 0.02(0.00) cap60 10  3102.9         3140.4
    comb    3014.5        3499.9 kink 24.4    3146.8       3092.1      3150.2 f 0.03(0.00) cap60  5  3161.7         3232.6
  D λ≤8 d03: χ²/N ≥ 20 GeV 0.685–0.853 (split_sb_d03 0.757–0.937, O 0.573–0.725); curves with |ε(60)−ε(30)| > 0.02: 0–2 % (O 16–23 %);
  kink 4.2–4.9 (O 3.0–4.3, split_sb 24–31); 6-class spread at 60 GeV 0.080–0.136 (split_sb 0.064–0.096, O 0.13–0.23).
  The residual f>3.5 is all < 10 GeV: inversions between penalty-grid points in the steep turn-on → grid densified to 48 points.
  User's U form CONSTRAINED (2024): c≤10 3955.9, c∈[10,60] 4020.9 (vs D λ≤8 3106.9) — rejected.

- 2026-12-07 code review it.1 FAIL (3 WARNING: penalty on unapplied extrapolation in MC forward-excluded bins; inversions up to 0.039
  between grid points at 4.6–5.2 GeV; metrics file appended) → D3 (applied-curve penalty, 0.05 GeV grid 4.5–8 + 30 log 8–80 GeV),
  compare truncates + stamps the grid, MC input via DrCorrSinglesFitFile + CheckStamp. Log `.claude/logs/review-analysis-code-20261207-193712-pbpb-mu4-fullpt-mono.md`.
- 2026-12-07 FINAL rerun (D3 grid) → R1/R2. Plots: `centrality_dependence_fullpt_mono/{fp_D_l8_d03,fp_D_l8_w2_d03}/<sample>/` (data 23/24/25/26/24+25+26
  + mc, 12 PNGs each) and `fp_D_l8_w2_d03/mc_vs_{data24,data24_25_26}/ctr<lo>_<hi>/`; metrics `procedure_comparison_fullpt_mono/<sample>_metrics.txt`.
  Plot fixes: equation box shows the w bound (centrality shapes) and the D form + limits + ordering (MC vs data; was the default-form text).

- 2026-12-08 (USER question: why U fails) DIAGNOSIS plot `diag_pbpb_mu4_fullpt_form_u_vs_d.cxx` (free fits, data24, same points):
  `procedure_comparison_fullpt_mono/diag_form_u_vs_d/data24_{summary,worst,typical}.png`. Mean χ²/point U vs D: 4.5–8 GeV 0.6–0.9 vs
  0.3–0.8, 8–20 GeV 0.3–0.5 vs 0.2–0.4, ≥ 30 GeV U slightly lower (0.64–0.68 vs 0.71: it buys it with a slope); |ε(60) − ε(30)| > 0.02:
  U c≤10 245/528, U c∈[10,60] 310/528, D λ≤8 32/528. Worst units: U rises to the cap by 40–60 GeV and misses the turn-on knee.

- 2026-12-10 (USER: MC centrality plots for the original fit + which MC fit to use) MC ORIGINAL-fit centrality shapes regenerated:
  `plot_pbpb_mu4_centrality_shapes.cxx+("mc")` → `mu4_fine_q_eta/centrality_dependence_ctr_binned_original/mc/` (12 PNGs; production
  free per-class default form λ ≤ 15). Production singles were rewritten 2026-12-10 02:11–02:28 (D31 run); graphs + TF1 verified
  identical to backup_pre_d31_20261210 (100 graphs / 88 TF1 per class, max diff 0) → the Dec-7 fp_D_l8_* MC fits are on current inputs.
  Recommendation given to USER: MC uses the same procedure as data (fp_D_l8_w2_d03); decision pending.

- 2026-12-10 step 6 (in progress; worktree `../dimuon_codes_wt_mu4fpd`, branch `mu4_singles_fpd`): opt-in env MCTRIGEFF_MU4_SINGLES_VARIANT
  (dr_correction_sample_cfg.h: DrCorrSample::products_dir + DrCorrMu4SinglesVariant whitelist {fp_D_l8_w2_d03}, overlay FULL only;
  products → `<overlay FULL>/mu4_singles_variants/fp_D_l8_w2_d03/mc_trig_eff/`, plots → `plots/pbpb_trigger_efficiency/mu4_singles_fp_D_l8_w2_d03/`;
  env unset = nominal paths, tested). NEW `pbpb_mu4/make_mc_mu4_singles_variant_files.cxx` wrote the 6 variant singles files (88 TF1 swapped
  per class, graphs/stamps = nominal; guards: identical points, formula, range). Applied-curve Δ vs original: mean |Δε| 0.26–0.49 %,
  max 0.085–0.166 (forward |q·η| > 2 units), 15–24/88 units > 0.02 per class. Driver variant mode (skips Step 1/2 + singles refit,
  Stage-1 plots, D30 applied figure; refuses recoeff). Compare modes: presentation plotter (`presentation_vs_original/`, original solid,
  fp_D dashed lighter) and closure-vs-centrality (`closure_vs_centrality_vs_original/`, no-dR + nominal-form for both chains).
  Variant run STAGES="trig drfit closure" started 03:00; /review-analysis-code it.1 running.
- 2026-12-10 PROPAGATED (USER 2026-12-10, crossx_raa_propagation_20261210.md): fp_D_l8_w2_d03 is the Pb+Pb crossx / R_AA data mu4 (RDFBasedHistFillingPbPb.cxx kPbPbMu4IsoMethod), replacing split_sb_d03; effect on the Pb+Pb yield ≤ 0.05 % except 50–80 % −0.45 %. /review-plot of the fullpt plot sets still not run.

- 2026-12-10 step 6 RESULT (detached run 03:07–03:30, log worktree pipelines/logs_pbpb_overlay_eff/20261210_030705_overlay24, all ok; compare
  plots re-run 03:3x after two cosmetic fixes). Nominal products/plots untouched (nothing newer than 03:00). Variant closure provenance confirms
  the variant singles were read. ΔR fits (polyu_enh_rp05 OS, all units): Step 3 121 TF1 mean |Δε_ΔR| 0.0014, max 0.022 (20–30 % pt7 endcap),
  7 cells > 0.01; Step 4 131 TF1 mean 0.0011, max 0.062 (30–50 % pt8 barrel, a cell not applied by D20), 3 cells > 0.01; χ²/ndf and C
  identical to ≲ 0.002 in the presentation panels. CLOSURE original → fp_D (signal region, 9–74.24 GeV, ΔR-corrected nominal form):
  0–5 % 1.0046 → 1.0046, 5–10 % 1.0050 → 1.0050, 10–20 % 1.0005 → 1.0005, 20–30 % 1.0027 → 1.0028, 30–50 % 1.0027 → 1.0027,
  50–80 % 1.0084 → 1.0084; no-ΔR 0.9881–0.9951 → identical within 0.0003; 52.2–150 GeV moves ≤ 0.0009 (stat ±0.007–0.017).
  → the MC mu4 fit choice is immaterial for the MC ΔR correction and its closure (the ΔR fits absorb the per-leg change, which is
  0.3–0.5 % on average). Plots: plots/pbpb_trigger_efficiency/mu4_singles_fp_D_l8_w2_d03/mc_based/opposite_sign/{presentation_vs_original,
  closure/closure_vs_centrality_vs_original, closure/ctr*/ , closure/closure_vs_centrality}. /review-analysis-code it.1 (re-run) pending.

- 2026-12-10 step 6 CLOSED: /review-analysis-code APPROVED it.4 (log `.claude/logs/review-analysis-code-20261210-030320-mu4-singles-fpd-chain.md`;
  it.1–3 added guards: crossx evaluator + FitMCSinglesEffcy + 7 fixed-path macros throw under the env, driver singles-stamp check, closure
  provenance names the variant, shared RAII DrCorrMu4VariantEnvGuard). Closure stage + compare plots re-run on the final code (numbers unchanged).
  Merged into master 47ffc15 (a359bef infra+guards, 4f9188d compare modes). Driver per-stage logs (worktree 20261210_030705 / 034146) were removed
  with the worktree; run record = /usatlas/u/yuhanguo/usatlasdata/dimuon_data/logs_mu4_singles_fpd/{chain.log,compare_*.log}.
  USER: adopt fp_D for MC? (closure-neutral, see above); if yes: promote the variant products to nominal + back up the original (not done).

## Results & Observations
- R1 FORM CHOICE (data, 2024 free + constrained, all samples for finalists; Σχ² on the same aligned D points):
  * The requested U = Fermi × {1 + b[pT/(pT+c)]^a} fails for every c bound (free 3672–3776, constrained 3956 (c≤10) / 4021 (c∈[10,60])
    vs D λ≤8 2872 / 3107 at 2024): (i) no freedom just above threshold (the turn-on is not a pure Fermi: D's u² term alone is worth
    ≈ 500 χ², E vs D); (ii) its tail b·a·c/pT keeps a slope to 60 GeV (46 % of curves change > 0.02 between 30 and 60 GeV at c ≤ 10).
    A lower bound c > 10 makes the 1/pT tail LONGER (worse). Any 1/pT-tail form (U, R = two-term rational) loses to the exponential
    approach; Hill (H, tail (c/pT)^n) is between; a curvature (1/pT) Fermi is worse than the pT Fermi.
  * RECOMMENDED: D = A/[1 + exp((x0 − pT)/w)] × [1 + b u + d u²], u = exp(−(pT − 4)/λ), λ ≤ 8 GeV, w ≤ 2 GeV, joint 6-class fit with
    ε̂_j ≥ ε̂_i − 0.03 over 4.5–80 GeV (tag fp_D_l8_w2_d03). = the existing default form with the two physical bounds: λ ≤ 8 makes every
    curve flat above ~30 GeV (u(30) = 0.04); w ≤ 2 removes the slow-Fermi channel to a high-pT slope. Cost vs λ ≤ 15: Δχ² ≈ +5…+15/sample
    constrained. λ ≤ 5 is flatter still but costs +20…+80 and raises curvature in 8–14 GeV.
- R2 FINAL (grid D3), fp_D_l8_d03 / fp_D_l8_w2_d03 Σχ²: 2023 3125.7/3135.7 (5715 pts); 2024 3115.5/3117.7 (5660); 2025 3126.4/3130.1 (5766);
  2026 3083.1/3099.1 (5755); 24+25+26 3150.3/3160.4 (5793); MC 3595.0/3603.0 (6480; free 3562.4). Constraint active 62–87/88 units (data),
  39–40 (MC). Comparison (w2 variant; O = per-class free fits, split_sb_d03 = current R_AA input):
    sample  Σχ² O / split_sb / D-w2   χ²/N ≥20 GeV O / sb / D   units with inversion > 3.5 %  O / sb / D   kink O / sb / D   |Δ30→60|>0.02  O / sb / D
    2023    3137 / 3501 / 3136        0.62 / 0.81 / 0.76        0.98 / 0.67 / 0.00             3.0 / 30.6 / 4.3   0.23 / 0.12 / 0.03
    2024    3085 / 3426 / 3118        0.57 / 0.76 / 0.69        0.97 / 0.82 / 0.00             3.7 / 27.1 / 4.9   0.22 / 0.13 / 0.01
    2025    3423 / 3717 / 3130        0.65 / 0.82 / 0.77        0.86 / 0.38 / 0.00             3.8 / 28.1 / 4.8   0.18 / 0.05 / 0.01
    2026    3337 / 3623 / 3099        0.69 / 0.88 / 0.80        0.91 / 0.36 / 0.00             3.7 / 28.4 / 4.8   0.21 / 0.05 / 0.01
    comb    3015 / 3500 / 3160        0.73 / 0.94 / 0.86        0.76 / 0.08 / 0.00             4.3 / 24.4 / 4.9   0.16 / 0.03 / 0.01
  → D-w2 fits the data far better than split_sb_d03 (Δχ² −290…−590), as well as or better than the UNORDERED O in 4/5 samples, is ordered
    over the full pT range in every unit, has no blend kink (curvature ratio ≈ O's), and is flat at high pT. 6-class spread at 60 GeV
    0.080–0.134 (sb 0.064–0.096, O 0.13–0.23). Curves at the cap at 60 GeV: 5–42 of 528 (sb 5–30, O 17–60).
  Residuals: (a) the ordering is one-sided: a low-statistics peripheral class may still rise to the cap at 15–20 GeV when its own
  points allow it (2024 μ+ q·η [−0.2, −0.1) 50–80 %); (b) the two-term S allows a dip-then-rise (up to ≈ 0.15 between 7 and 30 GeV, review it.2) in some low-statistics
  50–80 % units (e.g. 24+25+26 μ+ [−0.5, −0.4): 0.69 → 0.65 at 7 GeV → 0.80 at 30). Possible further constraints (NOT applied; user):
  ε non-decreasing in pT above the turn-on, or a two-sided centrality band.
- R3 MC (overlay FULL, same form/constraint, production graphs): Σχ² 3603.0 vs MC production O 3473.9 (O = λ ≤ 15 default form free);
  MC ordering cost small (Δχ² +40 vs free; active in 39/88 units: MC already ~ordered); flat at high pT. MC vs 24+25+26 data per class
  (mc_vs_data24_25_26/): MC/data ≈ 1.1–1.3, roughly pT-independent above ~6 GeV (different definitions: data P(2mu4 | mu4, ΔR > 0.8)
  vs MC P(mu4 | reco μ)), the turn-on shapes agree.

## Remaining Work
(Exploratory scan files `single_mu_effcy_pT_fit_iso_fp_*` other than fp_D_l8_{free,d03,w2_d03} were made with the 24-point raw-formula grid (pre-D3): study record only.)
1. Code review it.2 (in progress), /review-plot of the fullpt plot sets. 2. USER: adopt fp_D_l8_w2_d03 (vs split_sb_d03 / B)? propagate to R_AA? optional pT-monotonicity / two-sided band.

## Latest Stage
2026-12-10 step 6 DONE (review approved, merged 47ffc15); awaiting USER: adopt fp_D for MC (promote variant → nominal, back up original)?
SUPERSEDED resume note (kept for the record): 2026-12-10 step 6 (plan above): fp_D MC singles through the overlay ΔR chain, separate output tree; nominal untouched.
  RESUME (chat closed 03:07): the chain + compare plots run DETACHED (setsid nohup) via
  /usatlas/u/yuhanguo/usatlasdata/dimuon_data/logs_mu4_singles_fpd/run_fpd_chain_and_compare.sh, log chain.log there (ends "ALL_DONE" or
  "*_FAILED"; driver per-stage logs in the worktree pipelines/logs_pbpb_overlay_eff/20261210_0307*). Next: check outputs + compare PNGs,
  /review-analysis-code (it.1 was interrupted, never returned), /review-plot of the compare sets, results → USER (adopt fp_D for MC?),
  merge branch mu4_singles_fpd into master by hunk. Nominal products untouched; promotion only on USER approval.
2026-12-07 steps 1–4 DONE (R1–R3); code review it.2 running; then /review-plot; then USER decision.
