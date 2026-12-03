# Pb+Pb data mu4 efficiency: joint centrality fit with an (approximate) monotonic high-pT ordering ("relaxed isotonic")

Mode: **IMPLEMENTATION**. Opened 2026-12-02. Alternative to the low/high-pT stitch (`pbpb_mu4_highpt_coarse_ctr_stitch.md`,
procedure B = C¹ blend into s_c·H_C). The user will compare the best method here with B and pick the final one.
Parent procedure: `pbpb_overlay_full_efficiencies.md` §3b (T&P definition) + D11 (centrality-binned fits, all parameters free).

## Objective (USER 2026-12-02)
The stitch (A/B) has intrinsic drawbacks: (1) class offsets at 10 GeV carried to all high pT (A); (2) a fine class inherits the
high-pT SHAPE of its coarse parent (0–10 / 10–80 %), which may differ from its own; (3) an unphysical coarse high-pT shape ×
class offsets can give a large spread / unphysical centrality dependence that biases R_AA; (4) real centrality dependence finer
than the two coarse classes is lost. Alternative: keep the fine-centrality-binned fit over the full pT range, but fit all 6
classes of one (sample, charge, 0.1 q·η) unit JOINTLY, with a regularisation that imposes an approximately monotonic
centrality ordering at high pT (relaxed isotonic regression). Preserve the low-pT (turn-on) behaviour. Compare candidate
methods quantitatively with the current nominals (O = per-class fits, B = smoothed stitch).

## Physics Procedure (AUTHORITATIVE)
1. **Motivation.** Low pT: a clear monotonic centrality dependence (peripheral turns on at lower pT, higher ε at fixed pT) —
   occupancy. At high pT the same physics (occupancy can only cost efficiency) predicts ε_peripheral ≥ ε_central, but the
   per-class statistics cannot resolve it, and free per-class fits produce unphysical crossings / spreads (doc stitch R2, O spread
   at 60 GeV median 0.13–0.23). Data check (2026-12-02, procedure-B levels at 60 GeV, median over 88 units, relative to 10–20 %):
   0–5 % −2.4…−5.0 %, 5–10 % −2.1…+0.4 %, 20–30 % +0.3…+2.0 %, 30–50 % +1.2…+2.0 %, 50–80 % −0.8…+2.8 % → the ordering
   direction holds in every sample; the real adjacent-class effect is ~1–2 %, i.e. BELOW the 3 % tolerance.
2. **Top-level.** Per sample s ∈ {2023, 2024, 2025, 2026, 2024+25+26}, charge, 0.1 q·η bin (Mu4FineQEta::Ranges), the 6 curves
   ε_c(pT), c = 0–5, 5–10, 10–20, 20–30, 30–50, 50–80 % (index i = 0…5, central → peripheral) minimise
     Φ = Σ_c χ²_c(ε_c) + Σ_{i<j} Σ_{p∈G} [ max(0, ε̂_i(p) − ε̂_j(p) − δ) / τ ]²
   χ²_c = Σ_points (ε̂_c(x) − y)²/σ², σ = the point's error on the side of the curve (floor 1e-4), ε̂ = min(ε, 1) (as applied);
   G = 16 log-spaced points in [10, 80] GeV; δ = tolerance (nominal 0.03 USER; variants 0.05 and 0 = strict); τ = 1e-3 (the penalty
   is effectively a hard constraint ε̂_j ≥ ε̂_i − δ for every more-peripheral j; reached by continuation τ = 1e-2 → 3e-3 → 1e-3).
   ALL pairs i < j (not only adjacent): adjacent-only would let a chain of 5 × δ accumulate between 0–5 and 50–80 %.
   Applied as every Mu4FineQEta fit: min(ε, 1), evaluated from the first measured point, TF1 range ends at 60 GeV (held above).
   The 60–80 GeV part of G constrains the FUNCTIONAL shape only (USER: "won't cross again up to 80 GeV").
3. **Methods** (curve models; minimiser Minuit2/Migrad on Φ, several starts incl. the unconstrained solution, best Φ kept):
   (a) SPLIT (low pT untouched by construction): ε_c = [1 − t] L_c + t H_c, the procedure-B blend t = smoothstep in ln pT over
       [8, 13.24] GeV; L_c = the EXISTING per-class default-form fit (the same L_c as B, NOT refitted); H_c = a per-FINE-class high-pT
       form fitted to that class's T&P points in the H grouping (every 3rd pT_bins_60 edge from 9.79 GeV, as A/B), aligned hists.
       χ²_c uses H_c on the H points (as B's s_c fit); the penalty acts on the CAPPED H_c (D5; was: on the applied blended
       curves) — the applied curve equals H_c above 13.24 GeV, so the applied ordering is guaranteed there; inside the blend window
       [8, 13.24] the applied curve inherits the fixed L_c (unconstrained, as at low pT).
       H forms: `inv`   H_c = P_c [1 + b_c (10 GeV/pT)]           (2/class; linear in 1/pT → two curves cross at most once)
                `sb`    H_c = P_c [1 + b (10 GeV/pT)], b common to the 6 classes of the unit (7/unit; curves proportional → the
                        order is the order of P_c: no crossing at all)
                `const` H_c = P_c                                   (1/class; most rigid)
       Limits P ∈ [0.3, 1.2], b ∈ [−1, 1] (as A/B).
   (b) FULL: ε_c = the default form (fermi_expu_wmin0p2_lmax15, Mu4FineQEta::DefaultFormula, limits of MakeDefaultTF1) over the
       full range, fitted to the class's points in Mu4FineQEta::PtEdges(data) (the grouping of O), aligned hists; all 36 parameters
       of the unit joint. The penalty can move low-pT parameters → low-pT preservation is MEASURED (§3d), not guaranteed.
   (c) Variants run: split_inv δ = 0.03 / 0.05 / 0, split_sb δ = 0.03, split_const δ = 0.03, full δ = 0.03 / 0; unconstrained
       references split_inv_free and full_free (= per-class fits under the same χ²).
   (d) Comparison (per sample; O and B read from their files; all curves applied):
       (i) χ² on the D7 raw points (data grouping, all pT and x ≥ 10 GeV) and on the H-grouping points ≥ 9.79 GeV, per class and
           summed; nominal free-parameter counts quoted (constraints make the effective count smaller).
       (ii) per (unit, class) outliers: high-pT χ² with p < 0.01 (dof = number of points, conservative).
       (iii) per-unit Δχ² (method − O) summed over the 6 classes, quantiles over the 88 units.
       (iv) ordering: per unit, max over i < j and pT ∈ [10, 60] of (ε̂_i − ε̂_j) = largest inversion; fraction > 0.03, > 0.05.
       (v) 6-class spread at 30 / 60 GeV (as D7).
       (vi) low-pT preservation: max |ε̂ − ε̂_O| for pT < 8 GeV per (unit, class) (exactly 0 for split by construction) and χ² of
           the points below 8 GeV.
   (e) Consistency of the ordering hypothesis (added 2026-12-02): D = Σ_units [χ²(constrained) − χ²(free)] per sample; under
       H0 "truth satisfies the constraint" D is χ̄²-distributed (depends on the distance of the truth to the boundary) → parametric
       bootstrap: truth = the constrained fit (H_c, capped), num ~ Binomial(den, truth(x̄)) per H-grouping pT group with the REAL den
       counts (hists are unweighted counts, checked) and den mean pT, BayesDivide, both fits redone with the same FitUnit; p = fraction of
       toys with D_toy ≥ D_data. Split methods only (`toy_pbpb_mu4_iso_lrt.cxx`).
   (f) MC METHOD CLOSURE (USER 2026-12-03: "run MC method closure; MC lacks the data's high-pT statistics shortage, still worth doing").
       A method fitted to full-statistics MC and scored on the same points is only a fit-quality test, so the closure uses TOYS FROM A
       KNOWN SMOOTH TRUTH, with the statistics of the MC or of a data sample:
       - Truths per (class, charge, 0.1 q·η): T1 = the overlay-MC production per-class default-form fits (`singles_fits/
         single_mu_effcy_pT_fit_mc_hijing_overlay_pbpb24_full_ctr*.root`, f_mc_pt_vs_q_eta_<charge>_<q·η>; MC Step 1 = truth-seeded
         Pythia muons, Tight, mu4-matched; event-geometry-weighted hists of 2026-12-02) — realistic, NOT forced ordered;
         T2 = the closest ORDERED shared-shape version of T1: (1 − t) T1_c + t H_c^sb, H^sb = split_sb_d03 fitted (FitUnit) to the Asimov
         points of T1 in the H grouping with the MC errors. Each truth favours its own model class → a robust method closes under both.
       - Pseudo-data on the NATIVE (q·η, pT) binning (MC and data axes identical, checked): den = the data T&P den counts of the chosen
         statistics sample (2024 = smallest year; 24+25+26 = combined) or the MC effective counts round(Σw²/Σw²_err) ("MC statistics"),
         per class/charge; num ~ Binomial(den, min(T(p_T bin centre), 1)). The toy num/den TH2s then go through the SAME code as data:
         MakeGraph groupings, O = FitBestDefault per class, B = coarse H_C (FitH) + s_c + blend, split_inv_d03 / split_sb_d03 / full_d03 =
         FitUnit (L_c = the toy's O fit).
       - Metrics per method, truth, statistics: Δε = ε_applied − T at p_T = 5, 7, 10, 15, 20, 30, 45, 60 GeV per (unit, class); bias =
         mean Δε (over toys, per class and overall), RMS; mean |Δε| over 13.24–60 GeV and over 4–8 GeV; fraction of (unit, class) with
         |mean Δε(60)| > 0.03. 20 toys per (truth, statistics). Nothing written into the analysis fit files (closure products in a separate
         `mc_closure/` subdir of the combined data sample dir + plots in `procedure_comparison_isotonic/mc_closure/`).
4. **Negative constraints.** Nothing propagated to crossx / R_AA; existing fit files untouched (new files `*_iso_<method>.root`
   only); no new binning (only Mu4FineQEta::Ranges / PtEdges(data) and the A/B H grouping, read from ParamsSet); no interpolation
   (D45); the centrality classes are the crossx classes (GetDrCorrCtrBin) — never coarse classes here; the constraint is NEVER
   applied below 10 GeV (low-pT turn-on is free); same T&P definition (num 2mu4 / den mu4, BayesDivide, x = den mean pT).

## Design Decisions
- D1 ordering direction ε_peripheral ≥ ε_central − δ (USER remark; data-confirmed, §1).
- D2 all pairs, not adjacent (§2). D3 penalty on CAPPED applied curves (two curves both ≥ 1 are equal as applied).
- D5 (2026-12-02, plot review it.1, PHYSICS-RESULTS): split penalty moved from the APPLIED blended curve to H_c. Old: penalty on
  (1−t) L_c + t H_c on the 10–80 GeV grid. Problem: at 10 GeV t ≈ 0.41, and the fixed, unordered L_c (e.g. the 30–50 % bump 0.88 at
  12 GeV in 2024 μ+ q·η [0, 0.1)) could only be "ordered" by pushing a more peripheral H_c ≈ 2.4× further → H_c ran to the cap over the
  whole high-pT range against the data (2024 μ+ [0, 0.1) 50–80 %: ε(20) 0.44 free → 1.00 sb_d03 / 0.915 inv_d03; data ≤ 0.62 ± 0.15).
  New: penalty on min(H_c, 1). Physics reason: the ordering is a statement about the high-pT efficiency level/shape, which H_c models;
  the blend window is a numerical transition whose L_c part is per-class by construction (user: do not touch low pT). Confirmed:
  same unit, sb_d03 ε(20) 30–50 / 50–80 % = 0.795 / 0.767 (was 0.827 / 1.000); 2024 sb Σχ² constrained 1783.3 (was 1861.0).
  v1 outputs kept: `<sample dir>/iso_v1_penalty_on_blend/`, `mu4_fine_q_eta/iso_v1_penalty_on_blend/`. Full method unchanged.
- D4 split L_c = the existing per-class fits (same as B, so B vs split isolates the high-pT treatment). Consequence: the per-year
  30–50 / 50–80 % L_c still carry the R1 q·η misalignment (baseline doc, OPEN user item); the full method refits on aligned hists.

## Implementation Plan
1. `plotting_codes/trig_effcy/pbpb_mu4/fit_pbpb_mu4_ctr_isotonic.cxx` (§2, §3a–c), 5 samples × all variants →
   `<sample dir>/single_mu_effcy_pT_fit_iso_<method>.root` + `iso_<method>_summary.txt`. /review-analysis-code (§2, §3, §4).
2. `compare_pbpb_mu4_iso_methods.cxx` (§3d) → table + PNGs in `mu4_fine_q_eta/procedure_comparison_isotonic/`. /review-plot.
3. Centrality-shape plots of the best candidate(s): `plot_pbpb_mu4_centrality_shapes.cxx` variant `iso_<method>` →
   `mu4_fine_q_eta/centrality_dependence_isotonic/<method>/<sample>/`. /review-plot.
4. Results → user (choice vs B).
5. (§3f, USER 2026-12-03) `closure_pbpb_mu4_iso_mc.cxx`: MC method closure, truths T1/T2 × statistics MC / 2024 / 24+25+26, 20 toys each,
   methods O, B, split_inv_d03, split_sb_d03, full_d03 → table + PNGs `procedure_comparison_isotonic/mc_closure/`. /review-analysis-code, /review-plot.

## Progress Log
- 2026-12-03 (USER request) split_sb_d05 / split_sb_d00 added to Methods() (only δ differs from split_sb_d03); fitted for 5 samples, plotted (12 PNG x 5 samples each) in `centrality_dependence_isotonic/split_sb_d0{5,0}/`. Σχ² (free → d05 / d03 / d00): 2023 2042.3 → 2070.3 / – / 2220.3; 2024 1686.3 → 1742.2 / 1783.3 / 1915.4; 2025 2227.1 → 2231.3 / – / 2355.7; 2026 2110.6 → 2120.5 / – / 2258.1; comb 2400.8 → 2401.3 / – / 2498.1. Constraint active (units of 88) d05 37/56/20/17/4, d00 83/84/81/82/79 (23/24/25/26/comb). Max inversion 2024 d05 = +0.050 (= δ). Formal reviews not rerun (plot code unchanged; only a 1-line Methods() addition).
- 2026-12-03 §3f DONE: 24 toy jobs (2 truths × 3 statistics × 20 toys), summary + 3 PNGs; /review-analysis-code and /review-plot APPROVED it.3
  (logs `.claude/logs/review-{analysis-code,plot}-20261203-034001-pbpb-mu4-iso-mc-closure.md`; it.1: metrics moved to one RMS norm with a
  noise-subtracted bias, labels derived, R7 statements corrected). Results R7.
- 2026-12-03 step 5 (§3f MC method closure): `closure_pbpb_mu4_iso_mc.cxx` (toys; one TTree per (truth, statistics, seed) job in
  `pbpb_2024_2025_2026/trig_eff_fit_form_study_0p1_q_eta/mc_closure/`) + `summarize_pbpb_mu4_iso_mc_closure.cxx` (table + 3 PNGs). Checks
  in code: MC and data (q·η, pT) axes identical, q·η aligned, T1 = default form, x points stamped. One-toy test (T2, 2024 statistics): all
  528 (unit, class) ok for every method; mean |Δε| at 60 GeV O 0.061, B 0.044, inv 0.047, sb 0.034, full 0.038; below 8 GeV split = O
  (0.017). ~5.5 min/toy. Production: 2 truths × 3 statistics × 4 seeds × 5 toys (20 toys/config), 24 jobs.
- 2026-12-02 reviews: /review-analysis-code APPROVED it.4 (log `.claude/logs/review-analysis-code-20261202-201711-pbpb-mu4-isotonic-fit.md`;
  doc wording + cap metric + χ²_D(≥10) column added). /review-plot it.1 FAIL (CRITICAL constraint-induced cap in split v1) → D5, full
  split regeneration; it.2 APPROVED (log `.claude/logs/review-plot-20261202-213932-pbpb-mu4-isotonic-plots.md`).
- 2026-12-02 step 1 code: `fit_pbpb_mu4_ctr_isotonic.cxx` (9 methods). Minimiser: Minuit2 Migrad, τ continuation, then Simplex→Migrad
  polish iterated to a fixed point (ΔΦ < 0.01, ≤ 5 rounds) — single Migrad passes were NOT converged on the kinked Φ (2024 split_inv_d03
  total χ² 1678.0 → 1671.1 with the polish, unchanged with more rounds); Migrad status ≠ 0 stays common (cap/hinge kinks) and is not
  used as a failure flag; the fixed point is. Starts: free solution, its PAVA-levelled version (level scaled to the isotonic projection of
  ε̂(60)), and (split) pooled = 10–20 % class for all. TF1 = internal model checked at 5 points (throws). Runtime ~1 min/method/sample.
  2024 first look: free per-class fits invert by median 0.245 (split_inv_free) / 0.187 (full_free) — max over the 15 pairs, 84 % of
  units at the high-pT end; constraint active in 87/88 (split) and 83/88 (full) units; Δχ² vs free per unit median 3.1 (split_inv_d03,
  ~31 H points, 12 params) / 2.3 (full_d03, ~64 points).
- 2026-12-02 step 1 DONE: 9 methods × 5 samples → `<sample dir>/single_mu_effcy_pT_fit_iso_<method>.root` + `iso_<method>_summary.txt`
  (stdout digest `<scratchpad>/iso_<sample>.log`, numbers in R1). Plotter variant `iso_<method>` added to `plot_pbpb_mu4_centrality_shapes.cxx`
  (equation lines from the file incl. the ordering constraint) → `mu4_fine_q_eta/centrality_dependence_isotonic/<method>/<sample>/`.

## Results & Observations
All split-method numbers below are v2 (D5: penalty on H_c). The v1 record (penalty on the blended curve) is kept at the end.
- R1 (fit digest; Σχ² on each method's OWN fit points: H grouping for split, PtEdges(data) for full; free = same model, no penalty).
  split_inv Σχ² free → δ = 3 % / 5 % / strict: 2023 1611.9 → 1910.6 / 1833.4 / 2100.1; 2024 1313.1 → 1636.3 / 1560.9 / 1827.8;
  2025 1763.1 → 1997.5 / 1920.4 / 2219.3; 2026 1728.4 → 1902.8 / 1838.4 / 2114.5; comb 1910.1 → 2054.5 / 1987.5 / 2307.1 (N 2701–3096).
  full (unchanged by D5): 2023 2839.7 → 3119.1 (3 %) / 3347.3 (strict); 2024 2836.4 → 3065.9 / 3292.1; 2025 2962.4 → 3115.8 / 3344.3;
  2026 2933.3 → 3057.1 / 3298.1; comb 3014.5 → 3146.8 / 3384.2 (N 5660–5793).
  Free per-class fits cross far more than any physical centrality effect: max inversion per unit median/90 % split_inv_free 0.20/0.43 (2023),
  0.25/0.41, 0.14/0.28, 0.12/0.24, 0.09/0.18 (comb); full_free 0.18/0.36 … 0.07/0.20 (penalty-grid values, 10–80 GeV).
  SHARED SHAPE (sb: per-class A_c, one β per unit): free inversions only 0.05/0.11 (2023), 0.07/0.15, 0.03/0.07, 0.03/0.06, 0.015/0.04;
  Σχ²(sb free) − Σχ²(inv free) = 430 / 373 / 464 / 382 / 491 for 440 fewer parameters (23/24/25/26/comb) → one high-pT shape over 0–80 %
  is CONSISTENT with the data (cf. stitch doc R8). δ = 3 % then costs 58.6 / 97.0 / 19.7 / 27.9 / 5.7 (active in 58 / 68 / 31 / 34 / 15 units).
  CONST (A_c only): Σχ²(const free) − Σχ²(sb free) = 190 / 150 / 286 / 230 / 533 for 88 fewer parameters → slope needed, const REJECTED.
- R2 (centrality-shape plots `centrality_dependence_isotonic/<method>/<sample>/`, split v2 + full_d03):
  * split methods: above 13.24 GeV ordered parallel curves (sb); inside the blend window [8, 13.24] the applied curve inherits the fixed L_c
    (e.g. 2024 μ+ q·η [0, 0.1): 30–50 % bump 0.88 near 12 GeV), unordered as in O and B — by design (D5, user: keep low pT).
  * The v1 constraint artefact is gone: 2024 μ+ [0, 0.1) 50–80 % sb ε(20) 1.00 (v1) → 0.767 (30–50 %: 0.795).
  * Remaining large constraint lifts (plot review it.2 scan, ε(20) vs split_inv_free, > 0.2): sb 3 classes (2024 only), inv 3 (2024) + 1
    (2023); all 50–80 % classes with 2–3 high-pT points of large error lifted to within δ of precisely measured more central classes
    (e.g. 2024 μ− [−2.2, −2.1): sb 0.934 vs points 0.50 ± 0.20, 0.50 ± 0.25, ≈ 2σ each) — the one-sided ordering at work, not a runaway
    against the data; largest lift at 24+25+26 statistics 0.106.
  * full_d03: smooth, but (a) the one-sided penalty does not stop low-statistics classes running UP to the cap (also true for split_inv, R5),
    and (b) LOW-pT DAMAGE: 2023 μ+ q·η [−2.4, −2.3) 50–80 % pushed to 1.0 over the whole range incl. 4–8 GeV (points ≈ 0.8; Δχ² 64).
- R3 refactor check: FitUnit (shared with the toy macro) reproduced the fitter (v1 2024 split_sb_d03 D = 174.8 = 1861.0 − 1686.3); after D5
  the toys' D_data equal the new digests (2024 sb 97.0 = 1783.3 − 1686.3).
- R4 ordering-hypothesis toys (§3e, 30 toys/sample, seed 1, `<sample dir>/iso_<method>_toys_seed1.txt`), D_data vs toy mean ± rms (n toys ≥ data):
    split_sb_d03:  2023 58.6 vs 97.0 ± 16.8 (30/30); 2024 97.0 vs 112.8 ± 18.7 (22/30); 2025 19.6 vs 50.2 ± 8.7 (30/30);
                   2026 27.8 vs 59.8 ± 13.7 (30/30); comb 5.7 vs 28.0 ± 9.3 (30/30)
    split_inv_d03: 2023 298.7 vs 310.2 ± 25.0 (20/30); 2024 323.2 vs 322.2 ± 29.7 (16/30); 2025 234.5 vs 259.3 ± 18.4 (29/30);
                   2026 174.3 vs 268.7 ± 23.8 (30/30); comb 144.4 vs 197.1 ± 25.8 (30/30)
  → EVERY sample is consistent with an ordered (within 3 %) truth; data mostly BELOW the toy mean (the toy truth sits on the boundary,
  the data's truth inside the ordered region). The v1 2024 (~3σ) / 2023 tension was an ARTEFACT of the v1 penalty on the blended curve.
- R5 §3d comparison (`procedure_comparison_isotonic/iso_comparison.txt`, `summary_metrics.png`, `chi2_high_pt_per_centrality.png`;
  χ²_H on the H points ≥ 9.79 GeV — split and B fitted these points, O/full fitted the coarser D points → read with the parameter counts:
  high-pT parameters per unit split_inv 12, B 6 s_c + shared coarse H, split_sb 7, const 6; O/full 36 over the full range).
  sample:            2023   2024   2025   2026   comb
  χ²_H/N   O         0.739  0.681  0.786  0.748  0.781
           B         0.703  0.612  0.721  0.697  0.751
           inv_d03   0.686  0.615  0.680  0.652  0.675   (best ordered method at δ ≤ 3 %; below O everywhere, below B except 2024 0.615 vs 0.612)
           sb_d03    0.749  0.666  0.757  0.728  0.782   (≈ O)
           full_d03  0.780  0.730  0.790  0.747  0.813
           const_d03 0.809  0.719  0.848  0.798  0.942   (rejected, R1)
  per-class χ²_H/N max over classes and samples: inv_d03 0.80 (2025), sb 0.90 (comb), full 0.92 (comb) — no class far above its errors;
  outliers (unit, class) with p < 0.01 of 528: O 2–7, B 0–4, inv_d03 1–4, sb 1–5, full 2–9.
  ORDERING (applied curves, per unit max over i < j of ε_i − ε_j; fraction of units > 3 %):
    13.24–60 GeV (above the blend window): O 0.76–0.93, B 0.38–0.83, inv_d03 0.01–0.08 (max 0.034, between grid points), sb 0.00
    (max 0.030), full 0.01–0.08 (max 0.038).
    10–60 GeV (incl. the blend window, where split inherits L_c): O max 0.30–0.64, B 0.12–0.34, inv/sb 90 % 0.03–0.055, max ≤ 0.109.
  Class curves CAPPED at 1 at 60 GeV (20 GeV), of 528:
    sample   O        B        inv_d03  sb_d03   full_d03
    2023     45 (23)  22 (12)  47 (22)  20 (11)  32 (23)
    2024     60 (29)  29 (19)  62 (35)  30 (23)  56 (38)
    2025     19 (12)  15 (3)   22 (11)  10 (2)   13 (14)
    2026     22 (8)   10 (4)   25 (13)  12 (4)   21 (8)
    comb     17 (3)   5 (1)    15 (3)   5 (1)    12 (4)
  → per-class high-pT shapes (O, inv, full) run up to the cap; the shared shape (sb) does so as rarely as B.
  6-class spread at 60 GeV, median: O 0.13–0.23, B 0.06–0.14, inv_d03 0.08–0.16, sb 0.064–0.096 (smallest; comb tied with B 0.063),
  full 0.08–0.14. χ²_D(x ≥ 10)/N 2024 (O fitted these points): O 0.51, B 0.65, inv 0.63, sb 0.70, full 0.61.
  Low pT (< 8 GeV) vs O, max |Δε|: split EXACTLY 0; full_d03 90 % 0.002–0.035, max 0.19 (2023) / 0.13 (2024) → fails low-pT preservation.
- R6 VERDICT (for the user): FULL REJECTED (low-pT damage, R2/R5). CONST rejected (R1).
  split_sb_d03 — RECOMMENDED: low pT untouched; one high-pT shape per unit with ordered per-class levels → NO inversion above 13.24 GeV in
    any sample, smallest 6-class spread, capped curves as rare as B, χ²_H ≈ O; shared shape and ordering both consistent with the data
    (R1, R4: all samples). Remaining structure: inside the blend window the per-class L_c (as in O/B).
  split_inv_d03 — best χ²_H of any ordered method at δ ≤ 3 %, ordered above 13.24 GeV, but per-class β_c lets low-statistics classes
    run up to the cap at least as often as O → fixes the crossings, not the runaway (user's drawback 3).
  δ: 5 % barely regularises (89–98 % of inv units still invert by > 3 % above 13.24 GeV); strict costs Σχ² +190…+250 per sample vs
    3 % (inv). 3 % is the sensible choice; the real adjacent-class effect (~1–2 %, §1) is smaller than δ.
- R7 MC METHOD CLOSURE (§3f; 20 toys per truth × statistics; `procedure_comparison_isotonic/mc_closure/{mc_closure_summary.txt,
  closure_total_error_vs_pt.png, closure_bias_vs_pt.png, closure_high_pt_per_centrality.png}`). d = ε_applied − min(T, 1) per (toy, unit,
  class). Total error R = RMS of d; systematic bias B = noise-subtracted RMS over (unit, class) of the toy-mean d (√mean[m² − s²/N], so
  R² ≈ B² + noise², same norm — plot review it.1; the table also lists mean|d| and the raw, noise-including bias). Toy procedures verified
  identical to the data procedures (code review it.1: O = AltForms::FitBestTwist(ExpUWL) ≡ Mu4FineQEta::FitBestDefault; B, split, full
  as in their macros). All 528 (unit, class) converged for every method except B: 3–10 of 10560 entries dropped (s_c or coarse-H fit
  status ≠ 0; data B would apply them anyway — negligible). Truth T1 itself is NOT ordered: inversion > 3 % above 13.24 GeV in 51 % of
  units (median 0.033, 90 % 0.14, max 0.24), 6-class spread at 60 GeV median 0.12 — comparable to O on the combined data, i.e. plausibly
  MC fit noise of the per-class MC fits (not provable). Under T2 the region below 13.24 GeV is (1−t)T1 + t H with the SAME blend window
  and a shared β, so B and sb are both EXACT models there (T2 favours them; T1 favours O/full) — T2's comparison of B vs sb is pure variance.
  Per-year inherited L_c misalignment (D4) is not probed (toys use aligned hists).
  * Low pT (5, 7 GeV): identical for O and split (by construction); full within 2e-4; B differs only through its excluded failed fits.
  * Total error R at 60 GeV (O / B / inv_d03 / sb_d03 / full_d03):
      T1 MC stat.   0.033 / 0.040 / 0.037 / 0.042 / 0.034      T2 MC stat.   0.030 / 0.018 / 0.023 / 0.014 / 0.026
      T1 2024 stat. 0.091 / 0.074 / 0.073 / 0.064 / 0.065      T2 2024 stat. 0.086 / 0.063 / 0.063 / 0.048 / 0.055
      T1 24+25+26   0.051 / 0.048 / 0.047 / 0.048 / 0.044      T2 24+25+26   0.046 / 0.026 / 0.032 / 0.020 / 0.034
  * Systematic bias B at 60 GeV (30 GeV in brackets), same order:
      T1 MC stat.   0.011 / 0.035 / 0.030 / 0.040 / 0.024      T2 MC stat.   0.008 / 0.004 / 0.005 / 0.004 / 0.008
      T1 2024 stat. 0.033 (0.018) / 0.040 (0.022) / 0.040 (0.024) / 0.043 (0.025) / 0.041 (0.025)
      T2 2024 stat. 0.020 (0.012) / 0.007 (0.005) / 0.015 (0.013) / 0.009 (0.007) / 0.020 (0.015)
      T1 24+25+26   0.018 / 0.040 / 0.035 / 0.044 / 0.030      T2 24+25+26   0.013 / 0.004 / 0.008 / 0.006 / 0.013
    fraction of (unit, class) with |toy-mean d(60)| > 3 % (includes noise): T1 MC O 0.04 / B 0.23 / inv 0.16 / sb 0.25 / full 0.11;
    T1 24+25+26 0.12 / 0.27 / 0.22 / 0.30 / 0.17; T2 ≤ 0.06 for B and sb at every statistics, O 0.26 at 2024 statistics.
  * Signed mean error at 60 GeV: sb −0.002…+0.009, B −0.001…+0.007, O −0.012…+0.002 → no large global offset; sb/B mostly slightly
    HIGH (one-sided lift of low-statistics classes), O slightly LOW at data statistics.
  * Per class (mean |d| over 13.24–60 GeV): O's 50–80 % class is the worst cell at data statistics (0.065 T1 / 0.062 T2 at 2024
    statistics, 0.035 / 0.033 combined). sb is the best or tied in 0–5 % … 30–50 % only under T2 (all statistics) and, within ≈ 0.001,
    under T1 at 2024 statistics; under T1 at combined statistics full_d03 is best in 0–5 % … 30–50 % (sb 0.001–0.004 worse; O also beats
    sb in 0–5 % and 20–30 %) while in 50–80 % sb is best (0.025 vs full 0.028, O 0.035); under T1 at MC statistics sb is among the worst
    in every class.
  * The T2 bias of O and full has a spike at 10 GeV (0.0056 vs ~0.0035 around): T2 contains the blend (1−t)T1 + tH over 8–13.24 GeV,
    which a single-form fit cannot follow — expected, not a bug.
  READING: (i) With MC statistics (the user's caveat: no high-pT shortage) a flexible per-class fit (O) closes best IF the truth has
  per-class high-pT shapes (T1); every shape-restricted method (B, sb, inv) then carries a shape bias of 0.03–0.04 at 60 GeV. (ii) At
  DATA statistics noise dominates the total error: at 2024 statistics sb has the smallest total error under BOTH truths (T1: 0.064 vs O
  0.091, B 0.074; T2: 0.048 vs 0.086, 0.063); at combined statistics under T1 full is best (0.044), sb ≈ B (0.048), O 0.051; under T2 sb
  is best (0.020). (iii) sb vs B: sb has the smaller total error in every configuration except T1 at MC statistics (0.042 vs 0.040) and T1
  combined (0.048 vs 0.048); its bias is larger by 0.003–0.005 under T1 and by ≤ 0.002 under T2. (iv) The price of the shape
  restriction: a bias up to ≈ 0.04 at 60 GeV IF the real efficiency has per-class high-pT shapes like T1's; T1's own crossings suggest
  those are largely MC fit noise, and the data (R1 sb-vs-inv Δχ², stitch doc R8) do not resolve per-class shapes. O is least biased
  under T1 but has the largest total error at data statistics (noise), worst in 50–80 %.

### v1 record (penalty on the applied blended curve; SUPERSEDED by D5 — numbers kept for the record, do not use)
- R1 (fit digest; Σχ² on each method's OWN fit points: H grouping for split, PtEdges(data) for full; free = same model, no penalty).
  Σχ² free → δ=3 % / 5 % / strict, split_inv: 2023 1611.9 → 1939.4 / 1837.2 / 2373.1; 2024 1313.1 → 1671.1 / 1561.2 / 2085.1;
  2025 1763.1 → 1996.8 / 1910.7 / 2406.8; 2026 1728.4 → 1908.4 / 1831.1 / 2335.9; comb 1910.1 → 2041.8 / 1978.8 / 2417.0 (N 2701–3096).
  full: 2023 2839.7 → 3119.1 (3 %) / 3347.3 (strict); 2024 2836.4 → 3065.9 / 3292.1; 2025 2962.4 → 3115.8 / 3344.3; 2026 2933.3 → 3057.1 / 3298.1;
  comb 3014.5 → 3146.8 / 3384.2 (N 5660–5793). Constraint active (free inversion > δ) in 80–87 / 88 units (split_inv), 67–83 (full).
  Free max inversion per unit (median/90 %; fitter digest = on the penalty grid 10–80 GeV incl. the functional 60–80 GeV part, so it
  differs slightly from the applied 10–60 GeV scan of R5): split_inv 2023 0.20/0.43, 2024 0.25/0.41, 2025 0.14/0.28, 2026 0.12/0.24, comb 0.09/0.18;
  full 0.18/0.36, 0.19/0.35, 0.10/0.23, 0.09/0.23, 0.07/0.20 → per-class free fits cross by far more than any physical centrality effect.
  SHARED SHAPE (sb, per-class P_c, one b per unit): free inversions only 0.05/0.11 (2023), 0.07/0.15, 0.03/0.07, 0.03/0.06, 0.015/0.04;
  Σχ²(sb free) − Σχ²(inv free) = 430 / 373 / 464 / 382 / 491 for 440 fewer parameters (23/24/25/26/comb) → a common high-pT shape over
  0–80 % is CONSISTENT with the data (cf. stitch doc R8); δ=3 % then costs only 122 / 175 / 52 / 50 / 6 (active in 60 / 71 / 35 / 39 / 15 units).
  CONST (P_c only): Σχ²(const free) − Σχ²(sb free) = 190 / 150 / 286 / 230 / 533 for 88 fewer parameters → slope needed, const REJECTED.
  Outlier unit: 2023 μ+ q·η [−2.4,−2.3) full: free inversion 0.43, δ=3 % costs Δχ² 64 (to be inspected in the plots).
- R2 (centrality-shape plots, `centrality_dependence_isotonic/{split_inv_d03,split_sb_d03,full_d03}/<sample>/`, 12 PNGs each):
  * split_sb_d03: high-pT curves parallel and ordered as intended; BUT the 8–13.24 GeV blend inherits the old L_c's own behaviour there,
    e.g. 2024 μ+ q·η [0, 0.1): 30–50 % peaks at 0.89 near 12 GeV then falls to ≈ 0.77 (H_c); same bump structure as procedure B.
  * full_d03: smooth everywhere, but the ordering penalty is ONE-SIDED: nothing stops a low-statistics peripheral class running UP —
    e.g. 2024 μ+ [−0.2, −0.1): 30–50 / 50–80 % rise to 1.0 by 25–40 GeV; [−0.4, −0.3) 50–80 % → 1.0. Ordering ≠ shape regularisation.
    CORRECTED (code review it.1): this is NOT specific to full — split_inv has the same upward runaways (per-class free b_c; R5 cap counts;
    in 2024 11 split_inv_d03 class fits sit at P = 1.2 (|P − 1.2| < 1e-4), some CREATED by the constraint, e.g. 10–20 % μ+ [−2.1, −2.0): ε(20) 0.965 free →
    1.073 constrained, capped from ≈ 13 GeV). Only the shared-shape sb (and const) suppress it.
  * full_d03 LOW-pT DAMAGE: 2023 μ+ q·η [−2.4, −2.3): 50–80 % pushed to 1.0 over the WHOLE range incl. 4–8 GeV where the points are
    ≈ 0.8 (the Δχ² = 64 unit of R1) — the joint full-range fit trades low-pT χ² for the high-pT constraint (shared parameters).
- R3 refactor check: FitUnit (shared with the toy macro) reproduces the fitter: 2024 split_sb_d03 D = 174.8 vs 1861.0 − 1686.3.
- R4 ordering-hypothesis toys (§3e, 30 toys/sample, seed 1, files `<sample dir>/iso_<method>_toys_seed1.txt`): D_data vs toy mean ± rms (n toys ≥ data):
    split_sb_d03:  2023 122.4 vs 99.3 ± 16.6 (3/30); 2024 174.8 vs 112.8 ± 19.3 (0/30); 2025 51.7 vs 52.3 ± 8.8 (14/30);
                   2026 50.0 vs 62.0 ± 13.9 (22/30); comb 6.4 vs 27.3 ± 9.2 (30/30)
    split_inv_d03: 2023 327.5 vs 277.3 ± 25.9 (0/30); 2024 358.0 vs 288.5 ± 28.0 (0/30); 2025 233.7 vs 228.5 ± 19.0 (10/30);
                   2026 180.0 vs 237.0 ± 22.5 (30/30); comb 131.7 vs 170.0 ± 23.7 (30/30)
  → 2025, 2026, 24+25+26: fully consistent with an ordered (within 3 %) truth. 2024 ≈ 3σ (sb) / 2.5σ (inv) and 2023 ≈ 1.4σ / 1.9σ: more
  inversion beyond 3 % than ordered-truth fluctuations give. Drivers (2024 sb, top Δχ² 16, 15, 11, 10, 8 …): μ+ [0, 0.1), μ− [0.8, 0.9),
  μ+ [0.8, 0.9), μ− [0.4, 0.5), μ− [−2.2, −2.1) — scattered over q·η and charge, no single region → unit-by-unit extra scatter (or genuine
  local non-monotonic structure), not a coherent anti-ordering. With 30 toys p < 0.03 is the resolution limit.
- R5 §3d comparison (`procedure_comparison_isotonic/iso_comparison.txt`, `summary_metrics.png`, `chi2_high_pt_per_centrality.png`;
  χ²_H on the H points ≥ 9.79 GeV — split and B fitted these points, O/full fitted the coarser D points → read with the parameter counts:
  high-pT parameters per unit split_inv 12, B 6 s_c + shared coarse H, split_sb 7, const 6; O/full 36 over the full range).
  sample:            2023   2024   2025   2026   comb
  χ²_H/N   O         0.739  0.681  0.786  0.748  0.781
           B         0.703  0.612  0.721  0.697  0.751
           inv_d03   0.689  0.619  0.676  0.652  0.671   (best ordered method at δ ≤ 3 % (inv_d05 is lower still); below O in every sample, below B except 2024: 0.619 vs 0.612)
           sb_d03    0.764  0.687  0.764  0.733  0.782
           full_d03  0.780  0.730  0.790  0.747  0.813
           const_d03 0.825  0.740  0.855  0.804  0.942   (rejected, R1)
  per-class χ²_H/N max over classes: inv_d03 0.79 (2025 5–10 %), sb 0.90, full 0.92 — no class far above its errors; outlier
  (unit, class) with p < 0.01 of 528: O 2–7, B 0–4, inv_d03 1–4, sb 2–5, full 2–9.
  units with an inversion > 3 % (10–60 GeV, applied): O 0.76–0.94, B 0.38–0.86 (B is NOT ordered: median max inversion 0.025–0.079),
  inv_d03 0.11–0.40 (all ≤ 0.036: on the 16-point grid ≤ 0.030; the residual sits at 10.5–12.5 GeV BETWEEN grid points inside the blend
  window, where the fixed L_c structure leaks through — finite τ contributes only ~2e-4), sb/const/full ≤ 0.13; strict 0.
  Class curves CAPPED at 1 at 60 GeV (of 528; at 20 GeV in brackets) — added after code review it.1:
    sample   O        B        inv_free  inv_d03  sb_d03   const    full_d03
    2023     45 (23)  22 (12)  66 (37)   52 (27)  22 (12)  10 (10)  32 (23)
    2024     60 (29)  29 (19)  89 (54)   62 (42)  34 (28)  15 (15)  56 (38)
    2025     19 (12)  15 (3)   41 (18)   30 (17)  11 (3)   1 (1)    13 (14)
    2026     22 (8)   10 (4)   38 (19)   27 (17)  12 (4)   1 (1)    21 (8)
    comb     17 (3)   5 (1)    20 (4)    19 (5)   5 (1)    0 (0)    12 (4)
  → per-class high-pT shapes run up to the cap more often than the shared shape (sb ≈ B): cap60 ratio to sb: O 1.7–3.4×, inv_d03
  1.8–3.8×, full_d03 1.2–2.4×. χ² on the D points ≥ 10 GeV
  (column chi2D(>=10)/N; O fitted these points, the split methods/B did not): 2024 O 0.51, B 0.65, inv_d03 0.64, sb 0.71, full_d03 0.61.
  6-class spread at 60 GeV median: O 0.13–0.23, B 0.06–0.14, inv_d03 0.09–0.14, sb 0.06–0.10 (smallest), full 0.08–0.14.
  low pT (< 8 GeV) vs O, max |Δε|: split EXACTLY 0 (by construction); full_d03 90 % 0.002–0.035, max 0.19 (2023) / 0.13 (2024) → fails
  the low-pT preservation requirement; full_free also differs from O per year (90 % 0.02–0.03; comb 0) because of the aligned-hist refit + capped χ².
  per-unit Δχ²_H vs O (6 classes) median: inv_d03 −1.3 … −3.2, sb −1.1 … +0.9, full 0 … +1.2.
- R6 VERDICT (for the user): FULL REJECTED for its low-pT damage (R2, R5). CONST rejected (R1). Top candidates:
  split_sb_d03 — RECOMMENDED: one high-pT shape per unit with ordered per-class levels → no crossings by construction, smallest spread (comb: tied with B, 0.064 vs 0.063),
    fewest capped curves among the candidates (≈ B; the rejected const has fewer), χ²_H ≈ O; the shared shape is consistent with the data (R1); ordering consistent except 2024 (R4).
  split_inv_d03 — best χ²_H of any ordered method at δ ≤ 3 %, but its per-class b_c lets low-statistics classes run up to the cap at least as often as O (cap60 above O in every sample)
    (R5), sometimes pushed there by the constraint (R2) → it fixes the crossings but not the runaway (user's drawback 3).
  δ: 5 % barely regularises (82–98 % of units at the 5 % bound for inv; 89–99 % still invert by > 3 %), strict costs Δχ² +2…+4 per unit vs δ = 3 % → 3 % is the sensible
  choice; the real adjacent-class effect (~1–2 %, §1) is smaller than δ, so δ = 3 % does not force structure the data do not show.

## Remaining Work
1. Reviews DONE: /review-analysis-code APPROVED it.4 (before D5; D5 is a 1-line GridVals change, verified by the plot review's rerun
   checks and the toys reproducing the digests); /review-plot APPROVED it.2 (after D5). 2. USER: choose between split_inv_d03 / split_sb_d03 / B. 3. Inherited: per-year
   L_c of 30–80 % carry R1 (split methods and B alike). 4. Not propagated anywhere.

## Latest Stage
2026-12-03 (USER request, DONE — see Progress Log) PLAN: add split_sb_d05 and split_sb_d00 to Methods() (per §3c variants; same model/penalty as split_sb_d03, only δ changes — consistent with §2/§3a); run the fitter for the 5 samples with `only` = each tag (new files `*_iso_split_sb_d0{5,0}.root`, nominal d03 untouched); centrality-shape plots via plotter variant iso_<method>. Reviews: /review-analysis-code (Methods() edit), /review-plot (plots). Nothing propagated.
2026-12-03 DONE incl. the MC method closure (R7); awaiting USER: split_sb_d03 vs procedure B (vs full_d03 / O).
