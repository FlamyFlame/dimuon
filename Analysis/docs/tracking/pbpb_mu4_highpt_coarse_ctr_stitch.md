# Pb+Pb data mu4 efficiency: per-year low-pT fine-centrality fit stitched at 10 GeV to a coarse-centrality high-pT fit

Mode: **IMPLEMENTATION**. Opened 2026-11-30. Alternative to `pbpb_mu4_year_combined_baseline.md` (24+25+26 baseline + year
correction). Parent procedure: `pbpb_overlay_full_efficiencies.md` §3b (T&P definition, D11 centrality-binned fits).

## Objective (USER 2026-11-30)
The 24+25+26 baseline cures the unphysical high-pT ends of the per-year, per-centrality 0.1 q·η fits only partly
(`centrality_dependence/data24_25_26`), and it needs a year correction. Alternative, per year (no baseline):
keep the current per-class fits below ~10 GeV (genuine centrality dependence, good statistics), and above ~10 GeV use a
dedicated fit in two COARSE centrality classes 0–10 % / 10–80 %, stitched at 10 GeV (where the classes agree best).
Do it per year (2023, 2024, 2025, 2026) AND for 24+25+26 combined (comparison benchmark for the per-year procedure).

## Physics Procedure (AUTHORITATIVE)
1. Motivation: above. Physics premise: the centrality dependence of the mu4 efficiency is a low-pT (turn-on / occupancy)
   effect; above ~10 GeV the per-class statistics cannot resolve a pT shape, so the shape is taken from coarse classes.
2. Top-level: for fine class c ∈ {0–5, 5–10, 10–20, 20–30, 30–50, 50–80 %} inside coarse class C(c) ∈ {0–10, 10–80 %},
   per sample (year or 24+25+26), charge, 0.1 q·η bin:
     ε_c(pT) = L_c(pT)                                   pT < p_s
             = L_c(p_s) · H_C(pT) / H_C(p_s)              pT ≥ p_s,   p_s = 10 GeV
   applied as min(ε_c, 1) from the first measured point (as every Mu4FineQEta fit). L_c = the EXISTING default-form
   (fermi_expu_wmin0p2_lmax15, D43) per-class fit; H_C = new high-pT fit. Anchor factor k_c = L_c(p_s)/H_C(p_s)
   (USER 2026-11-30: anchor stitch, continuous, normalisation from the fine class, shape from the coarse class).
3. Steps:
   (a) H_C input: T&P num (2mu4) / den (mu4) 2D hists, raw counts SUMMED over the fine classes of C (and over years for
       24+25+26), from the `_qeta_fid_unrebinned_q_eta` files (q·η axis aligned with the 0.1 bins, R1 of the baseline doc).
       Graph = Mu4FineQEta::MakeGraph (BayesDivide, x = den mean pT), 0.1 q·η bins = Mu4FineQEta::Ranges.
       pT grouping (USER 2026-11-30): every 3rd edge of ParamsSet::pT_bins_60 from its 9.786 GeV edge (6 points to 60 GeV;
       edges read from ParamsSet in code, never retyped).
   (b) H_C form — USER: fit BOTH, compare which behaves better (no Fermi turn-on; constant when no pT dependence):
       hi_invpt1:  H = P [1 + b (p_s/pT)]                      P ∈ [0.3, 1.2], b ∈ [−1, 1]
       hi_expu1:   H = P [1 + b exp(−(pT − p_s)/λ)]            + λ ∈ [0.2, 15] GeV (as D43's λ ≤ 15)
       Fit range [9.79, 60] GeV, option EX0 (Mu4FineQEta::FitOption), multi-start, judged as applied.
   (c) Stitch per fine class as in 2; persisted as one TF1 (formula, k_c a fixed parameter).
   (d) Diagnostics: H fit quality (χ², points |F/y−1| > 1 % & > 2.5σ, parameters at limit), k_c distribution,
       spread of ε_c over the 6 classes at 30/60 GeV (compare with baseline doc R2), per-year H vs 24+25+26 H.
4. Negative constraints: the low-pT fits are NOT refitted (USER: use current); nothing is propagated to crossx/R_AA;
   existing fit files untouched (new files only); no new binning beyond 3a; no interpolation (D45).

## Design Decisions
- D1 stitch = anchor at 10 GeV (USER). D2 pT grouping stride 3 from 9.79 (USER). D3 both forms (USER).
- D4 2023 included as a per-year sample (the per-year procedure must cover every year; 2023 was excluded only from the baseline).
- D5 coarse-class H uses the R1-aligned `_unrebinned_q_eta` hists for every year; the per-year L_c of 30–50/50–80 % still
  come from the existing fits that carry R1 (OPEN user item of the baseline doc) — flagged, not changed (USER: use current fits).

## Implementation Plan
1. `plotting_codes/trig_effcy/pbpb_mu4/fit_pbpb_mu4_highpt_stitch.cxx`: §3a–d, both forms, 5 samples; summary txt. /review-analysis-code (§2, §3).
2. Plots (/review-plot, §2–3): (i) H fits per sample/class/charge (both forms + points + fit/points);
   (ii) stitched centrality shapes (`plot_pbpb_mu4_centrality_shapes.cxx` stitched variant);
   (iii) per-year H vs 24+25+26 H.
3. Numbers → Results; user picks the form.

## Progress Log
- 2026-11-30 step 1 DONE: `fit_pbpb_mu4_highpt_stitch.cxx` run for data23/24/25/26/24_25_26 → `<sample dir>/trig_eff_fit_form_study_0p1_q_eta/`
  `single_mu_effcy_pT_fit_stitch10_{hi_invpt1,hi_expu1}.root` + `stitch10_<form>_summary.txt`. 176 H units per sample/form, all converged.
  Stitch continuity asserted in code (|L_c(10) − k_c H_C(10)| and TF1-vs-pieces checks throw).
- 2026-11-30 step 2 (USER mid-task): the original centrality-shape plot dir `mu4_fine_q_eta/centrality_dependence/` (mc, data23–26,
  data24_25_26) MOVED to `mu4_fine_q_eta/centrality_dependence_ctr_binned_original/` (plotter default output repointed);
  `centrality_dependence/<sample>/` now = STITCHED procedure (hi_invpt1), `plot_pbpb_mu4_centrality_shapes.cxx(sample, "stitch10_hi_invpt1")`,
  data samples only; + `centrality_dependence/<sample>/high_pt_coarse_ctr_fit/` = H fits (both forms + 24+25+26 benchmark),
  `plot_pbpb_mu4_highpt_fits.cxx`.
- 2026-11-30 reviews: /review-analysis-code APPROVED it.2 (it.1: doc §3a retyped edges wrong → now "every 3rd ParamsSet edge";
  too-few-points throw; NaN-safe k_c/continuity guard). /review-plot APPROVED it.2 (it.1: slope corner → R5; R1 corrected; "*" =
  expu1 cliff either direction; footnote → legend; L_c bounds in the equation). All numbers independently reproduced.

- 2026-11-30 (USER) hi_expu1 REMOVED from the high-pT fit plots (`plot_pbpb_mu4_highpt_fits.cxx`: no dashed curve, no "*" cliff mark;
  ratio pad "ratio to blue fit"); the fitter still writes its file (rejected form, R1). All 120 PNGs redrawn; view only, numbers unchanged.

## Results & Observations
- R1 form choice (both fitted, USER D3): **hi_expu1 is UNSTABLE with the 10 GeV anchor**: in 21–30 / 176 units per sample b → −1 with
  λ ≈ 0.3–0.5 GeV, i.e. a cliff between p_s = 10 GeV and the first point (x ≈ 11 GeV, den mean pT of [9.79, 13.24)) that no data constrain;
  H(10) → 0 and k_c up to 10^5–10^9 (90 % quantile of |k_c − 1| 20–100). Mirror failure: b > 0.05 with λ < 1 GeV in another 18–31 units/sample (H rises
  steeply into 10 GeV, capped at 1). (Units with a parameter at a limit, 69–79, are mostly the
  harmless λ = 15 GeV flat fits; plot mark "*" = dashed fit changes by > 5 % between the first point and 10 GeV.) **hi_invpt1 behaves**:
  0 parameters at a limit, χ²/ndf 1.115 / 0.875 / 0.925 / 1.030 / 1.000 (23/24/25/26/comb, ndf 670–704), units with a > 2.5σ, > 1 %
  point 5/0/5/5/1 of 176. Caveat: a few units with all-efficiency-1 points (zero upper error) get χ² ≈ 0 (fit above 1, capped as
  applied), so the summed ndf slightly overcounts. Plots use hi_invpt1.
- R2 hi_invpt1 numbers (median / 90 % / max): |k_c − 1|: 2023 0.028/0.085/0.386, 2024 0.029/0.087/0.287, 2025 0.020/0.057/0.236,
  2026 0.018/0.054/0.208, comb 0.015/0.038/0.177. |H(60)/H(10) − 1|: 0.074/0.201/0.859, 0.076/0.229/0.467, 0.051/0.136/0.388,
  0.052/0.150/0.264, 0.040/0.118/0.309. Max − min of ε_c over the 6 classes at 60 GeV, stitched vs low-pT fit alone:
  2023 0.132/0.282/0.374 vs 0.233/0.397/0.520; 2024 0.113/0.255/0.452 vs 0.220/0.377/0.638; 2025 0.092/0.167/0.259 vs 0.142/0.268/0.432;
  2026 0.083/0.158/0.233 vs 0.158/0.301/0.477; comb 0.065/0.128/0.180 vs 0.129/0.214/0.436 (at 30 GeV similar, smaller).
  → the stitch roughly halves the high-pT class spread per year; per-year stitched spreads are comparable to or smaller than
  the UNSTITCHED 24+25+26 baseline (0.129/0.214/0.436).
- R3 slope significance (|b| > 2σ_b, 88 units per coarse class): 0–10 % / 10–80 %: 2023 6/12, 2024 7/6, 2025 10/11, 2026 11/11,
  comb 15/16 (chance ≈ 4). Most per-year units are compatible with a constant, but the free b still carries statistical slope into the
  curve: e.g. 2024 μ+ 0–10 % q·η [−0.4,−0.3), [0,0.1): H falls ~25 % from 10 to 60 GeV while the 24+25+26 fit is flat.
- R4 residual stitched spread above 10 GeV within 10–80 % = the spread of the k_c (L_c(10) of the fine classes), constant in pT;
  e.g. 2024 μ+ [−0.5,−0.4): 50–80 % vs 10–20 % ≈ ×1.18. Part of it is the low-pT fits' own high-pT behaviour pulling L_c(10).

- R5 (plot review 2026-11-30) the anchor stitch matches VALUES at 10 GeV (all 2640 TF1 continuous to < 1e-4) but NOT SLOPES:
  |Δ(dε/d ln pT)| at 10 GeV median / 90 % / max: 2023 0.071/0.214/0.482, 2024 0.078/0.237/0.699, 2025 0.049/0.152/0.421,
  2026 0.055/0.146/0.352, comb 0.039/0.118/0.342 → visible corners at the dotted 10 GeV line (e.g. 2024 μ− q·η [−0.5,−0.4), [0,0.1)).

## Remaining Work
1. USER: form (hi_invpt1 recommended; hi_expu1 would need λ bounded below ≳ a bin width). 2. USER: whether statistically insignificant
   slopes should be dropped (e.g. constant unless the slope is significant / F-test), cf. R3. 3. USER: k_c spread (R4) — accept, or anchor
   to a smoothed L_c near 10 GeV. 3b. USER: slope corner at 10 GeV (R5) — accept, or blend over a window / match slopes. 4. R1 bug in the per-year L_c of 30–50/50–80 % (baseline doc) still inherited.

## Latest Stage
2026-11-30 steps 1–2 DONE, both reviews APPROVED. Awaiting USER decisions (Remaining Work 1–4: form, slope significance, k_c spread, slope corner).
