# Pb+Pb data mu4 efficiency: 2024+25+26 combined baseline and per-year ratio

Mode: **IMPLEMENTATION**. Opened 2026-11-24 (session "pbpb trigger effcy year dependence").
Parent: `pbpb_overlay_full_efficiencies.md` (D11 centrality-binned per-year fits; §3b T&P definition, fit form, binning).

## Objective (USER 2026-11-24)
The per-year, per-centrality, 0.1 q·η data fits have unphysical high-pT ends (lack of high-pT statistics), which would bend R_AA (values,
centrality and pair-pT dependence), but the centrality shape differences at low pT are genuine → keep the centrality binning, combine years.
1. Fit the mu4 efficiency per 0.1 q·η × centrality × charge on Pb+Pb 2024+2025+2026 COMBINED = baseline (2023 excluded: different conditions).
2. Plot the per-year / baseline ratio in 2D (pT, q·η): one PNG with 4 subplots (years); and vs q·η in pT bins (one PNG, 4 × 2–3 subplots).
   Judge q·η vs pT dependence. NOT yet: smoothing / applying the correction (user decides after the plots).

## Physics Procedure (AUTHORITATIVE)
1. Motivation: above.
2. Intended (after user decision): ε_year(pT, q·η, ch, ctr) = ε_base^fit(pT, q·η, ch, ctr) × r_year(q·η[, pT]).
3. Steps:
   (a) Baseline: T&P num (2mu4) / den (mu4) 2D histograms of 2024, 2025, 2026 SUMMED (raw counts; weight = pair statistics) per centrality
       and charge, then exactly the per-year procedure: Mu4FineQEta graph, default form, EX0, [4, 60] GeV, all parameters free.
       Sample key `data24_25_26`; products `dimuon_data/pbpb_2024_2025_2026/trig_eff_fit_form_study_0p1_q_eta/`.
   (b) r_year = ε_year^raw / ε_base^raw per 2D bin, ε^raw = Σnum/Σden in the same Mu4FineQEta::PtEdges(data) × Mu4FineQEta::Ranges bins,
       summed over the 6 classes 0–80 % and both charges (one subplot per year). Raw, no fit. Uncertainty: the year is part of the baseline
       for 24/25/26 → correlation accounted for (f = den share of the year; r = ε_Y / [f ε_Y + (1−f) ε_rest]).
   (c) Assumption checks (numbers): charge dependence of r; centrality-mix effect = raw r vs r_std = N_num^Y / Σ_c den_c^Y ε_base,c.
4. Negative constraints: 2023 not in the baseline. No smoothing, no correction applied, no propagation; existing per-year products untouched.
   Binnings only from Mu4FineQEta / GetDrCorrCtrBin.

## Implementation Plan
1. `fit_pbpb_mu4_forms.cxx`: sample `data24_25_26` (§3a), `/review-analysis-code`. 2. `plot_pbpb_mu4_centrality_shapes.cxx`: accept that sample.
3. New `plot_pbpb_mu4_year_ratio.cxx` (§3b,c), `/review-plot`.

## Progress Log
- 2026-11-24 steps 1–3 DONE. Review it.1 FAIL (R1 + plot warnings) → fixed, refilled, refit, replotted.
- 2026-11-26 (USER) step 4 (review-plot it.1 FAIL: coarse-plot legend over data → moved to top margin; it.2 PASS): views only, numbers unchanged (ratio_to_24_25_26.csv / summary byte-identical in all 3 charge modes before/after).
  (1) step1 centrality-shape plots moved → `mu4_fine_q_eta/centrality_dependence/<sample>/` (dir + `plot_pbpb_mu4_centrality_shapes.cxx` kOutRoot).
  (2) `year_dependence/[ch/]ratio_to_24_25_26_vs_pt_coarse_q_eta.png` (+ `_coarse_q_eta.csv`): r vs pT in the 9 η^pair cells on q·η, first cell [−2.4, −2.0).
  (3) vs-q·η plot 2 × 4: rows 4–6 GeV | 6–8 GeV + ONE merged 8–60 GeV bin (summed counts). (4) `ratio_to_24_25_26_vs_q_eta_by_charge_20YY.png`.
  (5) USER follow-up: `year_dependence/[ch/]centrality/ratio_to_24_25_26_vs_q_eta_ctr_pt<lo>_<hi>.png` (one per pT bin of (3), 2 × 2 years,
  6 classes overlaid; r_{Y,c} = ε_{Y,c}/ε_{base,c}, same-class baseline) + `ratio_to_24_25_26_ctr.csv`. Results → R6.
  (7) USER 2026-11-27: `..._vs_q_eta_by_charge_20YY.png` re-laid out 3 × 2: rows μ⁺ / μ⁻ / flat R(μ⁺)/R(μ⁻) (R = year/baseline of that charge, errors in quadrature, disjoint charge samples), columns = pT 4–6 | 6–8 + merged ≥ 8 GeV. View only, numbers unchanged; /review-plot NOT yet run.
  (8) USER 2026-11-27: `centrality/ratio_to_24_25_26_vs_q_eta_ctr_pt*.png` now drawn as r_c / r_{10-20 %} (r_{Y,c} = ε_{Y,c}/ε_{base,c}; 5 classes, errors in quadrature, disjoint classes); CSV still holds the raw per-class r. View only; /review-plot not yet run.
  (6) USER: `year_dependence/[ch/]centrality/ratio_to_24_25_26_2d_ctr_20YY.png` — 2D (fine pT × 0.1 q·η) ratio per year, 3 × 2 subplots = classes.

- 2026-11-30 (USER) `centrality_dependence/<sample>/step1_eff_pt_*.png` (all samples: mc, data23–26, data24_25_26): measured points now drawn for ALL 6 centrality classes with their fits (was 0–5 / 10–20 / 50–80 % only); `kPtsCtr` in `plot_pbpb_mu4_centrality_shapes.cxx`. View only, fits/numbers unchanged; /review-plot not yet run.

- 2026-11-30 (USER, other doc): the centrality-shape plots of THIS doc moved `mu4_fine_q_eta/centrality_dependence/` →
  `mu4_fine_q_eta/centrality_dependence_ctr_binned_original/` (same files); `centrality_dependence/` now holds the 10 GeV stitch
  procedure of `pbpb_mu4_highpt_coarse_ctr_stitch.md`.

## Results & Observations
- R1 (pre-existing bug) misaligned T&P q·η axes of 30–50 / 50–80 %: see Progress Log. The baseline and the ratios use the refill (totals = nominal
  in every class/year; 0–30 % bin-identical; nominal files sha1-unchanged). `Mu4FineQEta::RequireAlignedQEta` guards the ratio macro and the combined-sample fit (per-year keys unguarded: they still read the default files). The existing
  per-year fits (`pbpb_20YY/trig_eff_fit_form_study_0p1_q_eta/`) of 30–50 / 50–80 % still carry the bug → OPEN, USER. The current crossx coarse-q·η fits
  (SingleMuEffcyPtTurnOnFitter) use the same axes but bin_number() snaps to the nearest edge: no double count, the −1.0 and +0.5 edges move by
  0.02, ε biased by up to 2 % with OPPOSITE sign in 30–50 vs 50–80 % (distorts the centrality dependence) → OPEN, USER.
- R2 baseline: 528 units, 0 not converged, 0 with ≥ 3 abnormal points, χ²/ndf 1.148. Fit spread over the 6 classes at 60 GeV, median / 90 % / max:
  baseline 0.129 / 0.214 / 0.436 (2023 0.232/0.397/0.520, 2024 0.220/0.377/0.638, 2025 0.142/0.268/0.432, 2026 0.158/0.301/0.477).
  (per-year values from the existing fits incl. the R1 bug in 30–80 %; not strictly like for like.) Adjacent-class |Δε(60 GeV)| > 0.1: 70/440 (2023–26: 185, 178, 94, 108). At 30 GeV: 25/440 (142, 129, 50, 57). Residual unphysical ends remain
  (e.g. μ+ 0 < q·η < 0.1: ≈ 0.57 in 30–50 % to 1.0 in 50–80 % at 60 GeV).
- R3 year / baseline ratio (0–80 %, both charges): pT > 6 GeV at fixed q·η flat in pT, χ²/ndf 1.17 / 0.97 / 1.05 (2024/25/26), 2023 2.71;
  4.5–60 GeV: 12.4 / 12.5 / 3.1 / 2.9 (2023–26). The pT dependence of 2024–26 sits in |q·η| ≳ 1.9 below ≈ 6 GeV (2024 down to ≈ 0.45 at
  4–4.5 GeV; 2025/26 up to +10 %), also 2024 −1.6..−1.3 μ−. 2023: also q·η 1.2–2.2 below 6 GeV, hole at −1.5..−1.3 (≈ 0.4).
- R4 charge dependence of r (pT > 6 GeV, per (q·η, pT) cell, |q·η centre| < 1.05 = barrel, cells with a mirror partner, χ²/ndf μ+ vs μ−): barrel same q·η 4.3 / 5.1 / 11.4 / 13.0, same η 1.9 / 1.1 / 1.9 / 1.9; endcap same q·η 1.0–1.2.
  → barrel r follows η (fixed detector region), endcap q·η; a charge-summed r(q·η) washes out ±10 % opposite effects → r must be per charge.
- R5 centrality composition (raw vs centrality-standardized): mean ≤ 0.0012, max 0.0064 (cells with > 1000 muons) → negligible.
- R6 centrality dependence of r (2026-11-26; χ² of the 6 class ratios about their weighted mean per (year, pT, 0.1 q·η) cell, summed;
  μ+ + μ−, pT < 6 / ≥ 6 GeV): 2023 1.77 / 1.60, 2024 1.08 / 1.11, 2025 0.98 / 0.99, 2026 0.89 / 1.00 (ndf 880 each; per charge 2023 1.25–1.45,
  2024–26 0.92–1.10) → for 2024–26 r is centrality-independent within stat.; 2023 mildly centrality-dependent (not in the baseline).
  Coarse-cell view: 2024–26 deviations from 1 sit below ≈ 6–8 GeV in the outer cells (2024 [−2.4,−2.0) down to 0.56 at 4–4.5 GeV and
  [2.0, 2.2) to 0.70; 2025/26 up to +8 %), flat above 8 GeV; central cells: pT-flat offsets of ±2–4 %.
  2023 centrality structure (pT 8–60 GeV): q·η −1.8..−1.5 and 1.3..1.7 → 0–10 % ≈ 0.84–0.88 vs 30–80 % ≈ 0.97. 2025: ±5 % barrel q·η
  oscillation above 6 GeV, coherent across all classes and both charges (detector-region effect, cf. R4).
- Outputs: plots/pbpb_trigger_efficiency/mu4_fine_q_eta/year_dependence/{.,muplus,muminus}/, mu4_fine_q_eta/data_pbpb24_25_26/,
  mu4_fine_q_eta/centrality_dependence/data24_25_26/ (was mc_based/pbpb24_full_centrality_dependence/step1_single_mu4/ until 2026-11-26).

## Remaining Work (USER)
1. Form of the correction (per charge; 2D or q·η-only above 6 GeV; smoothing vs raw; 2024 forward low pT). 2. Residual high-pT ends of the baseline.
3. Whether the R1 refill becomes nominal (refit 4 per-year data sets + downstream).

## Latest Stage
2026-11-26 step 4 DONE (/review-plot APPROVED it.2). Awaiting user decisions (Remaining Work; now incl. whether r needs a centrality dimension — R6 says no for 2024–26).
