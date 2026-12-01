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

- D6 (USER 2026-11-30: "suggest how to smooth class offsets + slope corner; keep the current results; compare") — procedure B
  ("smooth", files `*_smooth10_hi_invpt1*`), A (= the D1 anchor stitch, `stitch10_hi_invpt1`) kept untouched:
    ε_c^B(pT) = [1 − t(pT)] L_c(pT) + t(pT) s_c H_C(pT),   t = 3u² − 2u³,  u = clamp(ln(pT/p_a)/ln(p_b/p_a), 0, 1)
  (a) class offset: s_c = ONE free normalisation per fine class, fitted to that class's own T&P points ≥ 9.79 GeV (same aligned
      hists and H pT grouping as §3a) with the shape fixed to H_C — replaces k_c = L_c(10)/H_C(10), which takes the high-pT level from
      one value of the low-pT fit (pulled by its own high-pT end, R4). Real centrality dependence of the high-pT LEVEL is kept
      (s_c free per class); only the high-pT SHAPE is coarse.
  (b) slope corner: C¹ smoothstep blend in ln pT over [p_a, p_b] = [8, 13.24] GeV (last pT_bins_8 edge, first pT_bins_60 stride-3
      edge above 9.79; geometric centre 10.3 GeV ≈ p_s): value AND slope continuous at both ends.
- D7 comparison (USER): procedures O (original per-class L_c), A, B evaluated against the SAME raw points = per fine class T&P
  points in the Mu4FineQEta::PtEdges(data) grouping built from the R1-aligned hists (also fixes the 30–80 % per-year R1 axis for
  the evaluation): per sample × centrality class, summed over charge, 0.1 q·η and pT bins: χ² = Σ (ε_applied − y)²/σ²
  (σ = point error on the side of the curve), for all pT and for points with x ≥ 10 GeV, with N points; + the 6-class spread
  (max − min) at 30/60 GeV. Reading: a procedure that misses real centrality dependence shows χ²/N ≫ 1 in some class at high pT;
  O fits these points with 6 free parameters per cell (its χ² is low by construction), A has none per class above 10 GeV, B one.

- D8 (reviews 2026-12-01: χ²/N vs 1 ignores fitted parameters; replaces the R7 reading). Per sample, on the s_c points (H grouping
  ≥ 9.79 GeV, aligned hists), curves CAPPED at 1 as applied, σ on the side of the curve; r = the coarse H fits' χ²/ndf (error-scale
  reference). (i) LEVEL test per fine class: A = k_c H_C (ndf N) vs B = ŝ_c H_C (ndf N − units): Δχ²(A−B) vs dof = units (approx.:
  k_c and H_C use overlapping data, which only lowers the null → conservative). (ii) SHAPE HOMOGENEITY per COARSE class (the user's
  "missed centrality dependence" question): per coarse unit, joint fit with per-class level P_c and ONE common b vs per-class (P_c, b_c),
  Minuit2 on the same capped χ², nested starts; Δχ² ~ χ²(dof), dof = Σ_units (n_classes − 1) (88 for 0–10 %, 264 for 10–80 %).
  (A per-fine-class B−F test against 88 dof was used briefly and is WRONG: H_C's b is fitted to the same points → null mean < 88.)
  (iii) coherence: sign/median of b(0–5 %) − b(5–10 %) over the 88 units. s_c limits [0.3, 2] (none railed). In [8, 9.79) GeV the
  blend evaluates H_C below its fit range with weight t ≤ 0.35.

## Implementation Plan
1. `plotting_codes/trig_effcy/pbpb_mu4/fit_pbpb_mu4_highpt_stitch.cxx`: §3a–d, both forms, 5 samples; summary txt. /review-analysis-code (§2, §3).
2. Plots (/review-plot, §2–3): (i) H fits per sample/class/charge (both forms + points + fit/points);
   (ii) stitched centrality shapes (`plot_pbpb_mu4_centrality_shapes.cxx` stitched variant);
   (iii) per-year H vs 24+25+26 H.
3. Numbers → Results; user picks the form.
4. (D6) `fit_pbpb_mu4_highpt_stitch_smooth.cxx` procedure B, 5 samples; plotter variant `smooth10_hi_invpt1` → plots in
   `mu4_fine_q_eta/centrality_dependence_smooth/<sample>/`. /review-analysis-code.
5. (D7) `compare_pbpb_mu4_ctr_procedures.cxx`: table per sample × class (txt in data area) → Results. /review-plot for the B plots.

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

- 2026-11-30 steps 4–5 (D6/D7): `fit_pbpb_mu4_highpt_stitch_smooth.cxx` → `<sample dir>/single_mu_effcy_pT_fit_smooth10_hi_invpt1.root`
  + `smooth10_hi_invpt1_summary.txt` (A untouched); C¹ checked in code at both window ends. Plots `mu4_fine_q_eta/centrality_dependence_smooth/<sample>/`
  (plotter variant `smooth10_hi_invpt1`, dotted lines at 8 / 13.24 GeV). `compare_pbpb_mu4_ctr_procedures.cxx` →
  `mu4_fine_q_eta/procedure_comparison/chi2_per_centrality.txt` (the first χ²/N PNGs were removed after review → D8 outputs
  `high_pt_nested_chi2_ndf_per_centrality.png`, `spread_6class_60gev.png`). Reviews: code it.1/it.2 FAIL, plot it.1/it.2 FAIL, all on
  the statistical reading → D8 rebuilt (joint homogeneity test, drivers, coherence); escalated to USER (R8).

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

- R6 procedure B (D6): s_c = one free normalisation per (fine class, charge, 0.1 q·η) unit, 528 per sample; all converged except one
  2023 unit (50–80 %, μ+, q·η [−2.3,−2.2): all high-pT points = 1, χ² = 0, s_c H > 1 capped at 1 → applied 1). s_c-fit χ²/ndf
  0.858 / 0.749 / 0.865 / 0.841 / 0.899 (23/24/25/26/comb). |s_c − 1| median/90 %/max 2023 0.022/0.071/0.317, 2024 0.023/0.070/0.319,
  2025 0.015/0.045/0.313, 2026 0.016/0.041/0.344, comb 0.012/0.029/0.252; |s_c/k_c − 1| (B level vs A level) median 0.013–0.031,
  max 0.135–0.398 → A's L_c(10)-anchored level differs from the class's own high-pT data by up to 20–40 % in some units.
- R7 D7 three-way comparison (all procedures applied, against the same aligned raw points; table
  `procedure_comparison/chi2_per_centrality.txt`). χ²/N for points with x ≥ 10 GeV (N ≈ 200–264 per class), range over the 6 classes:
    O (per-class fit)  2023 0.52–0.65, 2024 0.44–0.55, 2025 0.53–0.68, 2026 0.49–0.75, comb 0.45–0.79
    A (anchor stitch)  2023 0.80–1.09, 2024 0.79–0.91, 2025 0.88–1.14, 2026 0.82–1.20, comb 0.79–1.34
    B (smoothed)       2023 0.63–0.79, 2024 0.61–0.71, 2025 0.62–0.84, 2026 0.63–0.92, comb 0.65–1.00
  6-class spread at 60 GeV median/90 %/max: O / A / B = 2023 0.233/0.397/0.520, 0.132/0.282/0.374, 0.140/0.260/0.430; 2024 0.220/0.377/0.638,
  0.113/0.255/0.452, 0.138/0.226/0.325; 2025 0.142/0.268/0.432, 0.092/0.167/0.259, 0.086/0.147/0.217; 2026 0.158/0.301/0.477,
  0.083/0.158/0.233, 0.086/0.146/0.216; comb 0.129/0.214/0.436, 0.065/0.128/0.180, 0.063/0.116/0.185.
  The raw χ²/N above counts NO fitted parameters (O: 6 per unit fitted to these events; B: one s_c per unit ≈ 88 per class) and is
  therefore NOT a test → superseded by R8 (both reviews 2026-12-01; the earlier reading "B ≤ 1 → no missed dependence, A worse than B
  everywhere" was overstated and is withdrawn).
- R8 (D8; `procedure_comparison/chi2_per_centrality.txt` lower blocks, `high_pt_nested_chi2_ndf_per_centrality.png`;
  r = 1.115 / 0.875 / 0.925 / 1.030 / 1.000 for 23/24/25/26/comb):
  * LEVEL (A vs B), z_r of Δχ²(A−B) vs 88 per fine class 0–5/5–10/10–20/20–30/30–50/50–80 %: 2023 +5.2/+3.8/+3.2/−0.5/+0.7/−1.0;
    2024 +7.6/+5.0/+5.7/+2.1/+5.5/+2.6; 2025 +4.1/+5.2/+7.8/+6.0/+8.8/+4.6; 2026 +4.2/+3.5/−0.3/−0.5/+2.5/+1.0;
    comb +8.9/+7.0/+7.4/+3.4/+6.6/−0.8 → A's L_c(10)-anchored level is significantly off in most classes; the per-class level ŝ_c
    from the class's own high-pT data is needed (B). B's χ²/ndf is ≤ r except 2025 5–10 % (1.006 vs 0.925).
  * SHAPE HOMOGENEITY within the coarse class, z_r (Δχ² / dof): 0–10 %: 2023 −1.9 (70.4/88), 2024 +1.5 (93.9/88), 2025 +1.9 (105.1/88),
    2026 +0.6 (98.8/88), **comb +3.1 (128.7/88)**; 10–80 %: 2023 −1.2 (264.3/264), 2024 −1.4 (202.4/264), 2025 +0.3 (251.1/264),
    2026 −2.8 (206.3/264), comb −0.6 (250.0/264). Independently confirmed by the plot reviewer's binomial toys (final: comb 0–10 % observed
    134.5 vs null 96.2 ± 13.3, 0/117 toys above; comb 10–80 % 262.8 vs 300.4 ± 25.6; 2024 0–10 % 99.8 vs 97.0 ± 13.3;
    2025 0–10 % 111.4 vs 100.8 ± 16.6) and the code reviewer's joint fit (128.7/88).
    → PER YEAR: no resolved centrality dependence of the high-pT shape within 0–10 % or 10–80 %. COMBINED 24+25+26, 0–10 %: ~3σ excess
    of shape scatter between 0–5 % and 5–10 %.
  * COHERENCE of that excess: b(0–5 %) − b(5–10 %) > 0 in 43/88 units, median −0.000, Δχ²-weighted mean −0.006 (per year 36–49/88,
    medians −0.04…+0.03); no single driver (top units Δχ² 5–7 spread over q·η and both charges). → not a systematic "0–5 % falls/rises
    faster" effect; extra unit-by-unit scatter. Untested hypotheses: the hi_invpt1 form too rigid at the combined statistics; mixing
    three years with year-dependent efficiency (baseline doc R3/R4) in the combined sample. Irrelevant for the per-year procedure,
    where it is not resolved.
  * Caveat: sensitivity is limited by the per-class high-pT statistics; the binomial BayesDivide points are only approximately χ²-
    distributed (toys and the analytic dof agree for comb 0–10 %).
  * Spread at 60 GeV (`spread_6class_60gev.png`): B ≈ A, both about half of O.

## Remaining Work
1. USER: form (hi_invpt1 recommended; hi_expu1 would need λ bounded below ≳ a bin width). 2. USER: whether statistically insignificant
   slopes should be dropped (e.g. constant unless the slope is significant / F-test), cf. R3. 3. USER: k_c spread (R4) — accept, or anchor
   to a smoothed L_c near 10 GeV. 3b. USER: slope corner at 10 GeV (R5) — accept, or blend over a window / match slopes.
   → 2026-12-01 procedure B (D6) addresses 3 and 3b; R8: A's level significantly off (B needed); per year no resolved per-class high-pT
   shape; combined 0–10 % ~3σ incoherent shape scatter. USER: adopt B for the per-year procedure? 4. R1 bug in the per-year L_c of 30–50/50–80 % (baseline doc) still inherited.

## Latest Stage
2026-12-01 steps 4–5 done (D6 procedure B, D7/D8 comparison); reviews escalated to USER on the R8 shape question. Awaiting USER: adopt B?
