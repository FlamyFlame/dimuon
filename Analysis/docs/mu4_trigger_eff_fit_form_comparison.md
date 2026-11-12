# pp24 single-muon mu4 efficiency — turn-on fit-form comparison

Stable record of WHICH fit form describes ε_mu4(p_T) in the pp24 0.1-q·η bins and WHY (decisions D21–D35 of
`docs/tracking/mu4_fine_q_eta_no_dr_scale.md`; detailed per-slice numbers live in its R8–R12 and in the tables
below). Status 2026-11-12.

## Decision (user 2026-11-12, tracking doc D43–D45; supersedes D34/D35/D36)
- **Default form (D43):** `fermi_expu_wmin0p2_lmax15`
  ε(p_T) = P / [1 + exp((x₀ − p_T)/w)] × [1 + b u + d u²], u = exp(−(p_T − p₀)/λ), p₀ = 4 GeV (fit low edge),
  P [0.3, 1.2], x₀ [0, 10], w [0.2, 10] GeV, b, d [−1, 1], λ [0.2, 15] GeV. pp data and MC, Tight and Medium.
  One code definition: `Utilities/Mu4FineQEta.h` (`DefaultFormula`, `MakeDefaultTF1`, `FitBestDefault`); data fits in
  `pp_2024/trg_effcy_pT_fitting_to_fermi_expu_wmin0p2_lmax15/`. Why: the only form with 0 (charge, q·η) units with
  ≥ 3 abnormal points in BOTH MC and data AND passing the D42 slope-continuity audit (R14/R15 below).
  Pb+Pb: to be tested by another agent; Pb+Pb keeps Fermi × [1 + c ln] until then.
- **Systematic alternative (D44):** `fermi_invpt2_shift_pow`, u = [(p₀ + C)/(p_T + C)]^a, C [−3.5, 50], a [0.1, 5]
  (second best: 0 problem units). Caveat (R15 audit): as fitted (w ≥ 0.01) it has 8 data turn-on steps and 19 data
  slope-at-60-GeV kinks; not retested with w ≥ 0.2. Produced by `plotting_codes/trig_effcy/alt_fit_study/fit_plot_mu4_alt_forms.cxx`
  (twists started from the frozen D34 fits).
- **Fit only, no interpolation anywhere (D45):** data and MC, pp and Pb+Pb, every q·η bin, the full p_T range
  (`Mu4FineQEta::InterpUnits()` is empty).
- History: D34 (2026-11-11) default Fermi × [1 + b u + d u²], u = p₀/p_T, + 7 MC interpolation units (D36); D35 syst.
  Fermi × [1 + c₁ L + c₂ L²]. Removed: every erf-based form (D32), the monotonic quad(L).

## Method (identical for every form)
Same num/den 2D histograms, 0.1 q·η bins and p_T grouping (`Mu4FineQEta::PtEdges`), fit range [4, 60] GeV
(MC since D33), option EX0 (D5), multi-start (lowest χ² among converged), fit compared **as applied** (held below the
first point, clamped, capped at 1). MC points below the D28 bounds (forward q·η < −1.8, MC mis-simulation) are not fitted.
Judged by (i) χ²/ndf per slice, (ii) **abnormal points** = |F/y − 1| > 1 % AND > 3σ (type 1) or 2.5–3σ (type 2),
σ = the point's error on the side of the fit, (iii) impact metrics b (signed bias) and r² (spread above the statistical
floor), signal-muon weighted and high-p_T equal-weighted (D24).

## Results (MC from 4 GeV, 2026-11-11; 44 slices per charge)
Abnormal points, type 1 / type 2 (μ+ | μ−):

| form | MC | data |
|---|---|---|
| **Fermi × [1+bu+du²] (default)** | **18/10 \| 17/6** | **0/0 \| 0/3** |
| Fermi × [1+c₁L+c₂L²] (syst. alternative) | 42/12 \| 30/17 | 0/0 \| 1/2 |
| Fermi × [1+cL] | 77/17 \| 73/33 | 1/7 \| 4/4 |
| Fermi × monotone quad(L) | 60/12 \| 50/22 | 2/3 \| 2/4 |
| erf × [1+cL] (applied until 2026-11-11) | 103/24 \| 103/25 | 3/9 \| 4/7 |

Signal-weighted Σ|b| over 44 slices [%], MC μ+ / μ−: default 2.6 / 3.4; Fermi-quad 4.2 / 4.7; Fermi-lin 8.0 / 7.5;
monotone quad 6.5 / 6.3; erf-lin 9.2 / 8.1. Data at high p_T is statistics-dominated for every form (cannot discriminate).

erf vs Fermi with the SAME plateau term (D30, MC from 4.5 GeV, type-1 points both charges): [1+cL] 116 → 74;
[1+bu+du²] 20 → 13 (χ² tie: MC median 1.36 vs 1.46); monotone quad(L) 80 → 51. Hence D32.

Remaining default-form problems (MC): the barrel–endcap transition slices q·η ∈ [0.9, 1.2) (both charges) and μ−
[−1.4, −1.3), where the moving L1 edge makes the shape non-turn-on-like (doc R4) → the D36 interpolation units
(temporary, under discussion). Two fits do not converge from any start (lowest χ² kept): data μ+ (0.3, 0.4),
MC μ+ (−2.0, −1.9) (8 points after the D28 exclusion).

## D40/D41 (2026-11-11): never mix interpolation and fit; twists of the default
Collaborators' decision (D40): the applied ε is ONE fit in every unit, no interpolated units (supersedes D36; not yet
implemented downstream). Twists of the default with more freedom in u (study, tracking-doc R14): MC units with ≥ 3 abnormal
points (> 1 %, > 2.5σ): default 7, shift u=(4+C)/(p_T+C) 4, power (4/p_T)^a 4, cubic in 4/p_T 3, shift+power 0,
**exponential u = exp(−(p_T−4)/λ) 0** (6 parameters, best median χ²/ndf MC 1.34, data 0.85). Shift+power converges to the
exponential limit (C/a ≈ λ ≈ 7–9 GeV in the transition slices). Data: 0 units for every form.
Unconstrained, the exponential collapses the DATA turn-on to a step (w ≈ 0.01–0.04 GeV; only 2 data points below 5 GeV) and
makes low-p_T spikes; with **w ≥ 0.2 GeV and λ ≤ 15 GeV** (`fermi_expu_wmin0p2_lmax15`) the spikes are gone, F is flat by
60 GeV, and still 0 problem units (tracking-doc R15). User rule D42: function AND slope continuous everywhere.

## Products / plots
Fits: data `pp_2024/trg_effcy_pT_fitting_to_fermi_expu_wmin0p2_lmax15/single_mu_effcy_pT_fit{,_medium_wp}.root`
(`Mu4FineQEta::PPDataFitFile`; D34 fits kept in `..._to_fermi_invpt2/`), MC `pythia_fullsim_full_sample/mc_trig_eff/singles_fits/single_mu_effcy_pT_fit_mc_pp24_full*.root`;
study forms `..._fermi_{linlog,poly2log,logquad_monotone}.root`. Plots: `plots/pp_trigger_efficiency/mu4/pT_fitting/`
(default), `mu4/alt_fit_*` (alternatives), `mu4/fit_form_impact_metrics/` (χ²/ndf, b, r²);
tables `pp_2024/trig_eff_alt_fit_study/fit_impact_metrics_*.txt`.
