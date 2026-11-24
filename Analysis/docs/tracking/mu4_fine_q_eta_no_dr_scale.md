# pp24 mu4 ε in 0.1 q·η bins, ΔR fit without the 1/C scaling, fit/data ratio plots

Mode: **IMPLEMENTATION**. Opened 2026-11-06 (session "trg effcy fine q eta bin"). Parents: `mu4_low_pt_interp_dr_fine_pt.md`
(stitch + `_ptfine`), `mc_trigger_efficiency.md` (§3.1, §3.3), `mc_trig_eff_closure.md`, `mc_trigeff_truth_binned.md`,
`pp24_trig_eff_hybrid_application.md`.

## Objective
User 2026-11-06 (update the efficiencies; do NOT propagate to physics results):
1. mu4 single-muon ε: fit/data ratio plots (discrete markers), full range + zoom 4–10 GeV, dashed vertical line at 4.5 GeV;
   the low-pT-interp + fit-only overlays become ratio plots too (discrete ratio to the data points), `_zoom` = 4–10 GeV.
2. Remove the post-fit plateau scaling of the ΔR fit (ε_ΔR = f/C → f). Step-3 dirs: `no_plateau_correction_9_paireta_bin` → `9_paireta_bin`,
   `no_plateau_correction` → `3_paireta_bin`.
3. Redo the single-muon mu4 ε in q·η bins of width 0.1, with coarser pT bins chosen on DATA statistics. Back up old results
   (`mc_based` → `mc_based_coarse_q_eta_bin_obsolete`, ...). Fit/data ratios for the new binning. Propagate {fit only, low-pT interp} ×
   {coarse, fine pair-pT axis} to ΔR fit and closure, one 2×2 closure comparison. Truth-binned: fine q·η is the default, fit only + coarse only.

## Autonomy Contract (DONE 2026-11-06)
- Mandate: run autonomously to DONE; do NOT pause to confirm progress. Finishing a
  plan, a passing small test, or one pipeline stage is NOT a stopping point.
- Done = (a) old plots + ROOT products backed up under `*_coarse_q_eta_bin_obsolete`; (b) item-1 ratio plots on the old coarse results
  (from the backup inputs) and on the new binning, data + MC; (c) pp24 Tight data T&P + MC fits in 0.1 q·η, new pT grouping;
  (d) ε_ΔR = f, flat f(1) for ΔR ≥ 1, in all evaluators; step-3 dir renames; (e) 4 chains (fit/interp × coarse/fine pair pT): Step-3
  fill, fits, fit plots, closure, in clearly grouped dirs + one 2×2 closure comparison; (f) truth-binned chain (fit only, coarse)
  + truth-vs-reco overlays; (g) crossx code reads the new products (compiles, NOT rerun); Pb+Pb/overlay unchanged; (h) reviews, docs, INDEX, commit; (i) final summary carries a table of the fitted plateau values C (not post-fit corrected) in (pair pT, |η^pair|) bins (user 2026-11-06).
- Stop-and-ask = ANY physics-results-bending ambiguity (no fixed list; use judgment;
  when unsure whether an ambiguity is blocking, treat it as blocking → AskUserQuestion).

## Physics Procedure (AUTHORITATIVE)
### 1. Motivation
(i) Interpolated low-pT ε wiggles = it carries the sample's statistical noise; a fit avoids that but can mismodel. fit/data shows the size
and pattern of mismodelling vs (pT, q·η). (ii) The fitted baseline C is the ΔR < 1 level of the measured ratio. Dividing f by C when
C ≠ 1 under-corrects every ΔR < 1 and biases the closure (C = 1.126 at 25.85–36.74 GeV × |η^pair| 2–2.2). (iii) C ≠ 1 itself signals the
single-muon ε cannot follow the q·η structure: η^pair mixes muons from different coarse q·η bins, and two close muons straddling a coarse
edge get different ε. That drives the plateaus, the closure failures and the η^pair W.
### 2. Top-level equations
ε_trig^pair = ε(pT₁, q·η₁) ε(pT₂, q·η₂) ε_ΔR(ΔR; cell)
ε(pT, q·η) per charge and per 0.1 q·η bin: F(pT) (erf+log fit, form `fit_only`) or the stitch of `mu4_low_pt_interp_dr_fine_pt.md` §2 (form `interp`).
  In the stitched form, in the 0.1 bins of `Mu4FineQEta::InterpAllPtRanges(sample)` (ONE LIST PER SAMPLE, data and MC, D18; MC 15 bins, data none as of
  2026-11-08) ε = I(pT), the linear interpolation of the measured points, at ALL pT (constant outside the first/last point); the fit is still made and plotted.
  Consequence: the region-B SF = ε_data/ε_MC mixes forms in those bins (data fit / MC interpolation) — accepted by the user with D18.
ε_ΔR(ΔR; cell) = f_cell(ΔR) for ΔR < 1, = f_cell(1) for ΔR ≥ 1 (user 2026-11-06). NO division by C or by any plateau.
### 3. Steps
(a) q·η axis: width 0.1 over [−2.4, 2.2), bins lying fully inside a gap window are not bins (no muons), derived from
    `ParamsSet::single_mu_fiducial_gap_cuts`, never typed. Partly gapped bins are measured on their surviving part.
(b) pT axis: groups of the filled `pT_bins_single_muon` edges chosen on data statistics (see Design Decisions); no refill of data/MC Step 1.
(c) Graphs from the same num/den 2D hists, BayesDivide as before; fit form and ranges unchanged (data [4,60], MC [4.5,60]); fit option EX0 (D5), x = weighted mean pT (D6).
(d) ΔR: same fits, same screens on C (kept as fit-sanity screens), delivered curve changes only.
(e) Four chains; closure with ε_MC of the matching form.
### 4. Negative constraints
- Pb+Pb, overlay, noovl stay on coarse q·η and on their current code path. Medium: reachable, not run.
- Crossx/R_AA/physics plots NOT rerun. `pair_pt_coarse_bins`, pair-η and pair-pT axes unchanged.
- Step 4 `corr` mode (single-leg, defined as a ratio to the plateau) unchanged.
- No interpolation of ε between q·η bins (not requested).

## Design Decisions
- D1 (user 2026-11-06) ΔR ≥ 1: hold f(1) flat (continuous), not 1.
- D2 (user) coarse/fine = pair-pT axis (`pair_pt_coarse_bins` vs `pair_pt_reco_effcy_bins`).
- D3 (user) pp24, Tight run; crossx code ready, not rerun; Pb+Pb/overlay coarse.
- D4 (agent, data-driven, delegated by the user; REVISED after review it.1) single-muon pT axis, subsets of the filled edges (no refill).
  Data: [4, 4.5) + 6 log bins 4.5→8 (every 3rd `pT_bins_8` edge, 6 GeV stays an edge) + 2 log bins 8→60 (edges 21.9). MC: the same with the first group
  [4.5, 4.95) kept as its 3 filled bins. First proposal had 4 high bins: data probes above 36 GeV were 1–28 per cell (median 12) and data mean |fit/point − 1| above
  20 GeV 8–10 %; with 2 bins 5–6 %. The 3 MC low bins remove false steps under the first point (F(x1) − F(4.5) > 0.1: 4 → 0 cells per charge; review it.1 measured
  +7 % bias of the hold in rising cells with one bin).
- D5 (agent, FLAGGED TO USER) turn-on fits use option `EX0` (x errors ignored) in the new procedure. ROOT's graph fit otherwise uses
  the effective variance ey² + (f'·ex)²: a steep step inside a bin's x width costs nothing, so plateau-at-4.5-GeV MC cells fit a false step
  (q·η [−2.4,−2.3) μ+: fit 58 % below the first point, 170σ, with χ²/ndf 2.5). Same binning and start grid, without → with EX0: worst MC deviation over 4.5–10 GeV 54 % → 10.8 %, mean 1.30 % → 1.06 %; data 1.55 % → 1.46 %. Wider pT bins make this worse, so it cannot be left. This is also the likely origin of the "fit undershoots at low pT"
  that motivated the stitch. χ²/ndf rises (MC median ~0.4 → ~4) because it stops being hidden and MC errors are tiny.
- D7 (agent, FLAGGED TO USER) in a stamped (0.1 q·η) file the fit is held at its value at the first measured point below that point
  (`Mu4FineQEta::FitEvalMin`). Nothing constrains F below it. With one first MC bin (point at 4.72 GeV) several flat cells had a sharp turn-on under it (ε ≈ 0.5 at 4.5 GeV in a cell flat at 0.9),
  seen on the overlay figures. With D4's three MC bins the first point is at 4.573 GeV, so the hold covers only 4.5–4.57 GeV. No effect on data (first point ~4.2 GeV).
- D8 (agent; REVISED after review it.1) `FitBest`: grid of 48 (plateau, mean, sigma) starts, lowest χ² among converged. The first version varied only (mean, sigma)
  and landed q·η (−1.1, −1.0) on mean 0, sigma 50 with status 0: F 0.95 vs points ~0.6 at 44 GeV (data +116 %). Now 0/88 unconverged in data and MC.
- D12 (agent) crossx data ε clamped to the fit range for 0.1 q·η files (c < 0 makes extrapolation above 60 GeV unsafe; matches the region-B SF denominator). Code only.
- D10 (agent) ε_ΔR = f applies wherever the ΔR evaluators are used, so a future overlay / Medium closure gets it too (it is the procedure). Pb+Pb crossx does not use them.
  §4 means their SINGLES stay coarse. The corrected-MC study throws for pp_full until ported to 0.1 bins.
- D11 (user 2026-11-06) log slope c ∈ [−0.3, 0.1] in all 0.1 bins (was [0, 0.1]). In q·η (1.0, 1.1) ε FALLS with pT in both charges, data and MC (0.94 → 0.71–0.77 from 10 to 44 GeV).
  Cause: the low-ε edge near |η| ≈ 1 moves with pT, because stiffer muons bend less (MC 0.02 scan: edge at q·η ≈ 0.96 at 6–8 GeV, ≈ 1.04 at 22–60 GeV, ε 0.60 → 0.99 across it).
- D9 (agent) step-3 rename applied through `DrCorrPlateauModeDir`, so `closure/` uses `3_paireta_bin/` too. Output tree: `mc_based/step1_singles_data_mc/`,
  `mc_based/mu4_{low_pt_interp,fit_only}_pair_pt_{coarse,fine}/`, `mc_based/closure_comparison_2x2/`. C screens kept as fit-sanity tests.
- D13 (USER 2026-11-08, supersedes the high-pT half of D4) 4 log pT bins 8 -> 60 GeV (every 5th `pT_bins_60` edge: 8, 13.24, 21.91, 36.26, 60), data AND MC.
  Why: with 2 points above 8 GeV the 4-parameter fit is unconstrained at high pT and hides non-monotonic structure (R4: L1 edges move as kappa/pT through the
  0.1 bins). Cost: data 36-60 GeV has a median of 12 probes per 0.1 bin (min 1-3), carried by the errors. Scratch test R5: summed chi2 on the 4 points MC 2300 -> 1667, data 509 -> 397.
- D14 (USER 2026-11-08; LIST, CRITERION, TOKEN AND "ONE LIST" RULE SUPERSEDED BY D18 -- kept as history) in the "problematic" 0.1 bins the applied (stitched) eps is the linear interpolation of the measured points at ALL pT (constant beyond the
  first/last point); the fit is still made and still drawn in the Step-1 plots ("to visualize why the fit is bad"). Propagated to Step 3 (dR fit) and the closure.
  Bin list = `Mu4FineQEta::HighPtInterpRanges()` (14 of 44): (-2.2,-2.1) (-1.1,-1.0) (0.3,0.4) (0.4,0.5) (0.6,0.7) (0.8,0.9) (0.9,1.0) (1.0,1.1) (1.2,1.3) (1.3,1.4)
  (1.4,1.5) (1.5,1.6) (2.0,2.1) (2.1,2.2). Criterion (agent, reported to the user): on the 4-bin fits, some point above 8 GeV in data OR MC, either charge, with
  |F/p - 1| > 3 % AND > 3 sigma (`plotting_codes/trig_effcy/list_mu4_high_pt_interp_bins.C`). ONE list for data and MC and both charges (the region-B SF
  eps_data/eps_MC keeps one form; the detector effect is charge-symmetric in q*eta). Fit-only chain unchanged (pure fit = the reference). Form token
  `interp_lt6_blend_6_8_fit_hiptinterp14_913a3ba4` (count + FNV-1a membership checksum; consumers refuse older stitched products). CheckGraph throws if a
  flagged-bin graph has no point above 8 GeV. DATA CONSEQUENCE, CONFIRMED BY THE USER 2026-11-08 ("same list for data"): in flagged bins data eps above the last
  T&P point (~40-46 GeV) is that point held flat, often low-statistics (8 data graphs end at 1.000 +0/-0.06..0.17; (2.0,2.1) mu+ ends 0.667 +0.15/-0.18), which
  enters the crossx data/MC SF in pair-pT bins 7-8; only (0.3,0.4) and (0.9,1.0) were flagged by data. Entry point `Mu4Stitch::Apply` at all three stitch sites
  (FillMCTrigEffHists MCEffEvaluator, SingleMuEffEvaluator, RDFBasedHistFillingData crossx lookup).
- D15 (USER 2026-11-08) MC singles stay at [4.5, 60] (D9/D11 of mu_pt45_gap125_pairpt9_adoption.md) FOR NOW. Not physics-driven: reversing it needs a 4.0 GeV MC
  NTuple mode + refill of every MC trig-eff chain. Lower-priority future to-do (Remaining Work).
- D16 (USER 2026-11-08) EVERY single-muon mu4 efficiency plot with the 44 fine-q*eta subplots also gets a split version in a `split/` subdirectory next to it:
  4 PNGs per charge (q*eta [-2.4,-1), [-1,0), [0,1), [1,2.2]), y zoomed per panel. Covers: data pT turn-on fits (mu4/pT_fitting/pp24/), fit/data ratios and
  applied eps (mu4/{fit_over_data,applied_eff_low_pt_interp}/<sample>/), Step 1 (MC+fit, MC vs data), truth vs reco (old `split_no_fit/` -> `split/`).
- D17 (USER 2026-11-08) fine-q*eta Step-1 layout: MC-data comparison is secondary while the fit is poor in many slices. `<mc_based*>/step1_singles/` =
  MC points + MC fit (as applied) with a fit/MC ratio pad (+ split/); the MC vs data plots move to `step1_singles/mc_vs_data/` (+ split/). Coarse/Medium/Pb+Pb unchanged.
- D14 SELECTION TO BE RE-DERIVED (USER 2026-11-08): the fit can mismodel a slice over the WHOLE pT range (MC q*eta < -2: the low-pT shape; elsewhere the
  precise low-pT points pull the fit), so the interpolate-everywhere bins must be chosen on all points, by a systematic criterion (chi2 threshold, or >= N points
  with |fit/points - 1| > t), calibrated on clearly problematic slices; "at least for MC". PENDING the new Step-1 plots + a criterion study -> user choice.
- D18 (USER 2026-11-08) interpolate-at-all-pT bins: ONE LIST PER SAMPLE (data, MC), same criterion: >= 3 points (all pT) with |F/p - 1| > 1 % AND > 3 sigma in
  either charge (F = fit as applied). Chosen by the user from a scan calibrated on the named problematic MC slices (q*eta < -2 x4, (-1.1,-1.0), (0.9,1.0), (1.0,1.1)) vs
  12 clean slices: only this criterion and chi2/ndf > 9 flag all of them and none of the clean ones. MC: 15 bins (-2.4..-2.0 x4, (-1.1,-1.0), (0.6,0.7),
  (0.9..1.5) x6, (1.9..2.2) x3); data: none (data chi2/ndf <= 6). Reason for separate lists (user): a fit failure can be a real detector effect (both samples) or
  MC mis-simulation (MC only). The user may revisit the data criterion after checking the plots. `Mu4FineQEta::InterpAllPtRanges(Sample)`, token
  `..._allpt_mc15_ef457a60_data0_811c9dc5`. FINAL fit/interp assignment STILL PENDING the user's check (dR fit + closure PAUSED, user 2026-11-08).
- D19 (USER 2026-11-08) ALTERNATIVE single-muon mu4 eps plots (fit, data + MC, full + split, new subdirectory, no plot review): pT axis = pT_bins_8 below
  8 GeV + 4 LOG BINS 8 -> 80 GeV (8, 14.23, 25.30, 44.99, 80) -- the user confirmed this reading and the refill it needs (filled axes stop at 60 GeV).
  Opt-in, suffixed, nominal untouched: data = plotting_codes/trig_effcy/pt80_study/fill_pp24_tp_pt80.C (RDFBasedHistFillingPP subclass, nominal T&P
  selection verbatim, + nominal-axis copy as a reproduction check) -> pp_2024/trig_eff_pt80_study/tp_pp24_single_mu4_pt80.root; MC = FillMCTrigEffHists Step 1
  with MCTRIGEFF_SINGLES_PT80=1 -> mc_trig_eff_hists_pp24_full_singles_pt80.root. Fits: same TF1 form/limits/FitBest, range extended to 80 GeV.
- D20 (USER 2026-11-08, supersedes the D16 grouping) split views = 6 PNGs per charge: consecutive chunks of 8 of the 44 0.1 q*eta bins drawn as 2 rows x 4
  columns (5 PNGs) + the last 4 bins as 1 row x 4 columns; legend / fit equation + parameters in an extra side column. ONE definition:
  `Mu4FineQEta::SplitGroups()`. Applies to every split producer (plot_mu4_singles_qeta_split.cxx, plot_pp24_mu4_applied_eff.cxx, pt80_study/fit_plot_mu4_pt80.cxx).
  Diagnosis: the two-window 2D maps (barrel-endcap transitions) are restored next to the full-range ones, for data and MC.
- D21 (USER 2026-11-08) ALTERNATIVE fit form study: eps = P / [1 + exp((x0 - pT)/w)] x [1 + c1 L + c2 L^2], L = ln(1 + (pT - p0)/p0) (Fermi turn-on, 2nd-order
  polynomial in the nominal log variable), data + MC, nominal inputs / binning / range / pivot / EX0 / multi-start; limits (agent) P [0.3,1.2], x0 [0,10],
  w [0.01,10], c1, c2 [-0.5,0.5]. Plots full + 6-PNG split in `plots/pp_trigger_efficiency/mu4/alt_fit_fermi_poly2log/`; macro
  `plotting_codes/trig_effcy/alt_fit_study/fit_plot_mu4_fermi_poly2log.cxx` (shared drawer generalised: `Split::FitForm`, erf default). Study only: no consumer reads it.
- D22 (USER 2026-11-09, after R8: "2nd-order polynomial looks really bad; linear in log pT insufficient") two more alternative forms, own subdirectories:
  (1) erf x [1 + b u + d u^2], u = p0/pT (plateau saturates to P as pT -> inf; motivated by the kappa/pT edge shift, R4) -> mu4/alt_fit_erf_invpt2/;
  (2) erf x [1 + a (L - L_v)^2], L = ln(1+(pT-p0)/p0), vertex L_v constrained OUTSIDE [0, L(60 GeV)] (monotonic over the range; fitted with L_v below and
  above the range, best chi2 kept) -> mu4/alt_fit_erf_logquad_monotone/. Same inputs / binning / range / pivot / EX0 / multi-start as nominal; data + MC;
  full + 6-PNG split; summary vs nominal. Macro plotting_codes/trig_effcy/alt_fit_study/fit_plot_mu4_alt_forms.cxx.
- D23 (USER 2026-11-09, supersedes the side column of D20) split PNGs must survive a crop to the panels (presentations): NO side column, NO per-bin
  parameter / chi2 table; every panel label names the charge; a minimal legend sits in the LAST panel of each PNG (marker(s), curve(s), fitted form,
  "efficiency = min(eps(pT), 1)"), white-filled, with that panel's y maximum raised so the points stay below it. Split panels of
  plot_pp24_mu4_applied_eff.cxx are 560 px wide (was 420 + side column). The headline (sample / Tight / charge) is gone: sample = the marker label, charge = panel label.
  Full 44-panel figures unchanged (they keep their parameter pads).
- D24 (USER 2026-11-10) fit-form IMPACT metrics per (charge, 0.1 q*eta slice), replacing chi2/ndf as the judge (chi2 = significance, not size):
  d_i = F/y_i - 1 (F as applied), b = sum w_i d_i (signed bias), r^2 = sum w_i [d_i^2 - (sigma_i/y_i)^2] (spread above the statistical floor),
  sigma_b = sqrt(sum w_i^2 (sigma_i/y_i)^2). Two weightings: (a) w_i = signal-muon pT spectrum (pT-integrated impact; low-pT dominated);
  (b) USER-requested high-pT view: only the 4 points above 8 GeV, w_i = 1/4 (the high-pT SHAPE feeds the pair-pT dependence of crossx / R_AA).
  Weights from a NEW opt-in fill: FillMCTrigEffClosure with MCTRIGEFF_CLOSURE_LEG_SPECTRA=1 -> closure/mc_trig_eff_closure_pp24_full_signal_leg_spectra.root
  (per-leg (pT, q*eta) of the closure SIGNAL denominator: same pairs, selection and MC weight as h_closure_signal_den, no trigger; returns early,
  skips the Step-3 form guard because it applies no efficiency). Same w_i for data and MC. Macro alt_fit_study/plot_mu4_fit_impact_metrics.cxx(high_pt).
- D25 (USER 2026-11-10) PROBLEMATIC POINTS, sigma = the point's error on the side of the fit (as list_mu4_high_pt_interp_bins.C): type A |F/y - 1| > 1 % and
  > 3 sigma; type B |F/y - 1| > 5 % and > 2 sigma (A takes precedence). Split fit plots (Split::DrawSet, FitOverPts: nominal MC C reco + truth, data F,
  pt80, alt forms) draw ordinary points black, the fit blue, A points red filled, B-only points red open, in the main and the ratio pad
  (Split::ProblemType). chi^2/ndf vs q*eta for the 4 forms (overlay + per-form, one y range) in mu4/fit_form_impact_metrics/chi2_ndf/.
- D26 (USER 2026-11-10) fit plots (Split::DrawSet, full + split): the bare fit function min(F, 1) is drawn DASHED from 3.8 GeV up to the first measured
  point (where the analysis holds the value), x axis from 3.7 GeV; flagged points are no longer also drawn black underneath; open (type B) markers
  have line width 2 (ROOT styles 53-56); NEW type C = |F/y - 1| > 7 % regardless of significance, magenta filled, precedence C > A > B.
- D27 (USER 2026-11-10) fit-form COMPARISON reference = Fermi x [1 + c L] (eps = P/[1+exp((x0-pT)/w)] [1 + c ln(1+(pT-p0)/p0)], new study fit,
  P [0.3,1.2], x0 [0,10], w [0.01,10], c [-0.3,0.1], same inputs/range/EX0/multi-start; fit_plot_mu4_alt_forms.cxx("fermi_linlog") -> pp_2024/trig_eff_alt_fit_study/
  single_mu_effcy_pT_fit_fermi_linlog.root + mc_trig_eff/singles_fits/..._fermi_linlog.root). Its plots are in the REFERENCE dirs (data mu4/pT_fitting/pp24/,
  MC mc_based/step1_singles/, full + split, reference file names); erf x [1 + c L] plots moved to mu4/alt_fit_erf_linlog/{data_pp24,mc_pp24_full}/ (alt. 1).
  Comparison order: nominal Fermi-lin, alt.1 erf-lin, alt.2 Fermi-quad, alt.3 erf invpt2, alt.4 erf monotone quad. ANALYSIS UNCHANGED (user: "do not
  change analysis yet, we still need to determine a nominal fit form"): fitters / evaluators / every applied product are still erf x [1 + c L].
  CAVEAT: a rerun of SingleMuEffcyPtTurnOnFitter (pp) or plot_mc_trig_eff.cxx Step 1 rewrites the reference-dir full plots with erf.
  HISTORY (user asked 2026-11-10 "since when is erf nominal"; git): the fitter has had both forms since fe39d5bc (2025-10-28); the pp entry point
  single_muon_trig_effcy_pT_fitting() always set erf_plus_log, the Pb+Pb one fermi_plus_log (ccee2b3f, 2025-12-12; still so). The pp CONSUMER
  (crossx fill) read trg_effcy_pT_fitting_to_fermi_plus_log/ (a 2025-10-29 Fermi fit) from ec6cf5f3 (2025-11-05) until c38f9cee (2026-06-11), which
  switched it to erf_plus_log without saying so in its message (pp_pipeline_implementation.md item 5 only records "PbPb fermi_plus_log, PP erf_plus_log").
  So: Pb+Pb = Fermi + log throughout; pp = Fermi + log until 2026-06-11, erf + log since.
- D28 (USER 2026-11-10, thresholds by agent from the user's criterion) MC LOW-pT FORWARD EXCLUSION ("MC mis-simulation"), pp24 0.1 q*eta products
  only: MC points/muons below a per-bin pT bound enter NO efficiency evaluation (no mu4 fit of any form, no interpolation, not Step 2/3/4, not the
  closure, not the single-value pair eff); plotted as blue open markers, legend "excluded: MC mis-simulation (not fitted)". One definition
  `Mu4FineQEta::MCExclusions()` (bound = pT_bins_8[i0 + n], i0 = the 4.5 GeV edge, so a 4.0 GeV MC axis excludes its 4-4.5 GeV points too):
  [-2.4,-2.1) pT < 6.00 (n = 9); [-2.1,-1.9) pT < 5.45 (n = 6); [-1.9,-1.8) pT < 4.95 (n = 3, the 3 lowest MC bins, user). Both charges.
  Criterion (user): walking DOWN from the [8, 13.2) point, a turn-on must fall ever faster; first point where the CHARGE-AVERAGED slope
  d eps / d ln pT changes sign or drops, each by > 2 sigma (point errors), is the first excluded point (scratch walk2.C). Slopes per step
  (7.6, 6.9, 6.3, 5.7, 5.2 GeV): -2.4 +0.110 +0.205 +0.056 -0.096 -0.263; -2.3 +0.085 +0.183 +0.132 -0.054; -2.2 +0.061 +0.170 +0.222 +0.068 -0.113;
  -2.1 +0.052 +0.112 +0.109 +0.071 -0.042; -2.0 +0.008 +0.029 +0.085 +0.095 +0.010; -1.9 +0.012 .. +0.090 (no significant break; the user's 3 bins);
  mirror (2.0,2.1) +0.07 +0.24 +0.41 +0.55 +1.07 (healthy). Point-estimate-only reading would move -2.4 and -2.3 to 6.60 (first slow-down at 6.29,
  1.4-2.0 sigma). Data T&P in the same bins keeps rising (e.g. -2.4: 0.34 at 4.2 -> 0.83 at 6.9 GeV) where MC is flat at 0.83-0.90.
  Implementation: FitMCSinglesEffcy + every MC study fitter call `SplitMCExcluded` right after MakeGraph (fitted graph loses the points; they are
  written as `<g>_excluded`), so every consumer of the graph (FitEvalMin, Mu4Stitch interpolation, plots, D18 list macro) drops them; the
  Step-3 / closure / pair-eff population uses `MCTrigEffPairSel::ForwardLowPtExclusionPair(fine)` (replaces pT > 7 || q*eta > -2 for 0.1-bin products;
  `Step3PairSelection(gap, fine)` has no default; fine = the loaded singles file's stamp, FillMCTrigEffHists checks it against
  `Mu4FineQEta::UsedForMC`); Steps 2/4 legs likewise. Coarse (overlay/Medium/corrected) keep the round-7 veto. `Mu4Stitch::CheckGraph` accepts
  no point below 6 GeV in a bin whose bound is >= 6 GeV (eps held at the first kept point, those muons are out of Step 3 / closure anyway).
  CLOSURE CHECK (user's question): the closure ALREADY applied the forward veto (Step3PairSelection), so these muons never entered it; now it
  drops exactly the excluded region. The crossx SF region B evaluates eps_MC there (held at the first kept point); not changed.
- D29 (USER 2026-11-10, replaces D25/D26 types) problematic points = type 1 |F/y - 1| > 1 % and > 3 sigma (red filled) and type 2 = > 1 % and
  2.5 < n_sigma <= 3 (red open: what a 2.5 sigma threshold adds); old B (> 5 %, > 2 sigma) and C (> 7 %) removed. Excluded MC points are not typed.
- D30 (USER 2026-11-10) Fermi versions of alt. 3 / alt. 4: Fermi x [1 + b u + d u^2] (`fermi_invpt2`) and Fermi x monotone quad(L)
  (`fermi_logquad_monotone`), Fermi limits as D27, plateau-term limits as their erf versions, same multi-start. Pairwise erf vs Fermi:
  `mu4/fit_form_impact_metrics/chi2_ndf/pairwise_erf_vs_fermi_<chg>.png` + counts in fit_impact_metrics_problem_points.txt. User rule: if Fermi
  wins for these too, remove ALL erf-based alternatives.
- D31 (USER 2026-11-11) D28 bounds stay on the 2-sigma slope-break rule (6.00 / 5.45 / 4.95 GeV), not the point-estimate 6.6.
- D32 (USER 2026-11-11) erf-based STUDY alternatives removed after D30 (Fermi has fewer type-1 points in all three plateau-term families;
  chi2 a tie only for 1/pT): erf x [1+bu+du^2] and erf x monotone quad(L) code paths deleted from fit_plot_mu4_alt_forms.cxx and from the
  comparison; their plot dirs + fit files moved to *_erf_alts_obsolete. erf x [1+cL] STAYS: it is the form the analysis still APPLIES
  (nominal form still to be chosen by the user).
- D33 (USER 2026-11-11) 4 GeV MC singles: MC pT axis gets ONE [4, 4.5) bin (same as data; above 4.5 unchanged), MC fit range [4, 60]
  and log pivot p0 = 4.0 (identical fit definition to data).
- D40 (USER 2026-11-11, decision of the collaborators) NEVER MIX INTERPOLATION AND FIT: the applied mu4 eps of a sample is ONE fitted
  function in every (charge, 0.1 q*eta) unit, no unit interpolated. SUPERSEDES the temporary D36 (7 MC interpolation units). NOT YET
  IMPLEMENTED downstream (user: "do not touch anything downstream yet"): the D36 code, the Step-3 dR fits and the closure stay as they are
  (not deleted, not rerun). Consequence: the 7 D36 units (MC (0.9..1.2) x both charges except mu- (1.1,1.2) below 8 GeV, mu- (-1.4,-1.3))
  need a better fit -> D41.
- D41 (USER 2026-11-11) STUDY: twists of the default Fermi x [1 + b u + d u^2] with more freedom in u, as ALTERNATIVES (nothing applied):
  (1) shift u = p0/(pT + C); (2) shift + power u = [p0/(pT + C)]^a; (3) agent suggestions. Compare with the default on the D36 criterion
  (abnormal point = |F/y - 1| > 1 % and > 2.5 sigma; "multiple" = >= 3 in one (charge, slice) unit), chi2/ndf, parameters at limits.
- D40 (USER 2026-11-11) ONE dR-correction / closure version: the applied eps (default-form fit everywhere + the 7 D36 interpolation
  units) on the canonical COARSE pair-pT cells only. No fit-only chain (the old interpolate-vs-fit comparison belonged to the obsolete
  coarse-q*eta stitch), no fine pair-pT cells: the fine cells below 25.85 GeV are 0.8-1.5 GeV (then 3.5-4.2 GeV) wide, while the legs of
  such pairs sit mostly above 8 GeV where the single-muon pT bins are 5.2 / 8.7 GeV wide (below 8 GeV 0.5-0.7 GeV) -- far finer than twice
  the muon-pT granularity of the eps they divide by. Archived: products mc_trig_eff/backup/single_version_obsolete_20261111/ (39 files),
  plots plots/pp_trigger_efficiency/single_version_obsolete_20261111/ (fit-only coarse+fine, interp fine, 2x2 comparison). Driver
  run_mc_trigeff_mu4_stitch.sh defaults to interp/coarse and refuses the others without ALLOW_ALT_CHAIN=1. This round is a FIRST CHECK of
  the fine-q*eta impact; per a decision recorded in another session (never mix interpolation and fit, also not in the 7 MC slices; an
  extended 1/pT form is being developed there), the dR corrections + closure will be rerun by that work -- not part of this doc's scope.
- D42 (USER 2026-11-11) SMOOTHNESS RULE: not only the applied efficiency function but also its SLOPE (derivative) must be continuous
  everywhere, in every bin. Audit (R15): the APPLICATION conventions violate it for every form, incl. the default -- (i) hold below
  the first point (D7): slope jump at x1 ~ 4.24 GeV in ~all fits (x1 < 4.5 = muon cut, so not evaluated by pairs/crossx; BUT in the
  D28 MC-excluded forward bins the hold covers 4.5 to 4.95/5.45/6 GeV, which the crossx region-B SF evaluates); (ii) min(F, 1) cap
  where F > 1; (iii) hold of F(60) above 60 GeV (D12) when F'(60) != 0. Fixes are downstream changes -> USER (not done).
- D43 (USER 2026-11-12) DEFAULT pp mu4 single-muon turn-on = `fermi_expu_wmin0p2_lmax15` (supersedes D34's Fermi x [1 + b u + d u^2]):
  eps = P / [1 + exp((x0 - pT)/w)] x [1 + b u + d u^2], u = exp(-(pT - p0)/lambda), p0 = 4 GeV; P [0.3, 1.2], x0 [0, 10], w [0.2, 10],
  b, d [-1, 1], lambda [0.2, 15]; data AND MC, Tight AND Medium (R14/R15: 0 units with >= 3 abnormal points in MC and data; the only form
  passing the D42 slope audit). Pb+Pb: whether it performs there is to be tested by ANOTHER agent (Pb+Pb keeps Fermi x [1 + c ln] until then).
- D44 (USER 2026-11-12) trigger-efficiency SYSTEMATIC alternative form = `fermi_invpt2_shift_pow` (second best; supersedes D35's
  Fermi x [1 + c1 L + c2 L^2]): u = [(p0 + C)/(pT + C)]^a, C [-3.5, 50], a [0.1, 5]. NOTE for the user (R15 audit): with w >= 0.01 it has
  8 data turn-on steps (w < 0.05) and 19 data fits with |dlnF/dlnpT|(60) > 0.05, i.e. it violates D42 as fitted today; not retested with w >= 0.2.
- D45 (USER 2026-11-12) FIT ONLY, NO INTERPOLATION ANYWHERE: data AND MC, pp AND Pb+Pb, every q*eta bin, the full pT range. Implements D40
  (the 7 D36 MC interpolation units removed). Pb+Pb / overlay evaluators already apply the fit only (the interpolation hook acts on 0.1-q*eta
  stamped files only).
- D46 (USER 2026-11-12) Step-3 dR fit ALSO in 9 signed eta^pair bins (`nocorr_9eta`) with the current procedure (0.1 q*eta, D43 form, fit only,
  eps_dR = f, no post-fit plateau correction); compare 3-|eta^pair| vs 9-eta^pair dR fits and their closures.
- D47 (USER 2026-11-12) crossx POLYNOMIAL-PRIMARY Step-3 cells, opposite sign (was D7 of pp24_trig_eff_hybrid_application.md, = its D8: pair-pT
  bins 2-4 = [12.8, 36.7) GeV x |eta^pair| 2.0-2.2): (a) |eta^pair| 2.0-2.2: pair-pT bins 1-4 = [9, 36.7) GeV (bin 1 added); (b) NEW
  |eta^pair| 0-1: pair-pT bins 1-2 = [9, 18.2) GeV. Same rule in the 9-eta^pair variant (cells (-2.2,-2.0), (2.0,2.2) for (a); (-1,-0.5),
  (-0.5,0.5), (0.5,1) for (b)). Same sign unchanged (expo -> interp). Expo primary elsewhere, interp the only fallback. Changes the
  delivered crossx correction (crossx NOT rerun; closure crossx_hybrid series refilled). The 3-vs-9 dR comparison plots show the APPLIED
  values (crossx evaluator routing, region A = pair pT < 74.24 GeV only).
- D48 (USER 2026-11-15) pp Step 4 (eps_single(dR) = P(leg passes mu4 | another offline muon at dR)) REMOVED for pp: the pp
  trigger is 2mu4 (pair level, Step 3); the single-leg correction is only needed for Pb+Pb (HLT_mu4). pp code refuses Step 4
  (filler + fitter throw for pp keys, plotter/drivers skip it); overlay / overlay_test / noovl keep it. Old pp Step-4 plots +
  products moved to *_step4_obsolete_20261115/.
- D49 (USER 2026-11-15) runaway-baseline screen DrCorrBaselineConsistent (C / measured plateau in [2/3, 1.5]) is SKIPPED when the
  measured large-dR plateau is itself poorly measured: relative error sigma_plat / plat > kDrCorrPlateauMaxRelErrForScreen = 0.15.
  Physics: the screen tests C against the plateau; a 20 % plateau cannot discriminate a runaway C, and the fitted C is then the
  better-measured baseline. SCOPE pp ONLY (USER 2026-11-15, DrCorrBaselineImpreciseSkip(key)): in the HIJING overlay the rule
  would re-admit ~10-20 cells per centrality bin (ctr 0-5 scanned), some clearly runaway (C 5.75 vs plateau 0.66, C 0.17 vs 0.85).
  Threshold 15 % (USER 2026-11-15): the scan of all OS Step-3 cells (3 and 9 eta^pair groupings) has
  every pair-pT < 74.24 GeV cell at <= 9.5 % EXCEPT 9-bin [52.2,74.2) x (2.0,2.2) at 21.6 %; any value in (0.095, 0.216) gives the
  same routing below 74 GeV. Effect: that cell goes from the raw-bin placeholder to its expo fit (C 1.143 +- 0.012). Above 74 GeV
  (region B, not applied) it also re-admits nothing (the two cells with rel. err 0.51 / 0.71 have fit_ok = 0 for expo).
- D50 (USER 2026-11-15) the pp data application (crossx, region A < 74.24 GeV) uses the 9 SIGNED eta^pair Step-3 grouping
  (`nocorr_9eta`) instead of the 3-|eta^pair| fold (better MC closure, R16 + 2026-11-13 region-A comparison). Region B (single-value
  pair eff x SF1 SF2) unchanged; D47 polynomial cells keep their fold-group rule. pp only; crossx NOT rerun. Pb+Pb 3 vs 9: TO-DO.
- D51 (USER 2026-11-15) "tag-and-probe" / "tag and probe" removed from every plot label (pp + Pb+Pb, data and MC-vs-data): the
  procedure is not a resonance tag-and-probe. Label = "P(2mu4 | mu4, #DeltaR > 0.8)" (pp AND Pb+Pb: both measure the probe via the
  2mu4 / mu4 _sepr pair, dR > 0.8 = passSeparated). Old diagnosis-only plots not regenerated.
- D6 (agent) graph x = denominator-weighted mean pT of the group, not the bin centre (wide bins on a falling spectrum).

## Implementation Plan
| # | Step | § | Review | Status |
|---|---|---|---|---|
| 0 | pT grouping from data statistics, small test fits | §3a–c | — | DONE (D4, D5) |
| 1 | Backups of old plots + products | Done (a) | —  DONE |
| 2 | Item-1 ratio plot macro, run on old coarse results | §1 | /review-plot  DONE |
| 3 | Binning helper + fitters + evaluators + stamps | §3a–c | /review-analysis-code  DONE |
| 4 | ε_ΔR = f, flat above 1; dir renames | §2, §3d | /review-analysis-code  DONE |
| 5 | Fit-only products through Step 3 + grouped output tree + driver | §3e | /review-pipeline  DONE |
| 6 | Run 4 chains, 2×2 closure comparison, ratio plots | §3e | /review-plot  DONE |
| 7 | Truth-binned chain | §3e | —  DONE |
| 8 | Docs, INDEX, commit | | | DONE |

## Progress Log
- Step 0 (2026-11-06): baselines C of the old expo OS fits up to 1.126 (forward cells); `ptgroup.C` results in D4/D5. EX0 leaves 6–8 of 44 MC fits with status ≠ 0: to handle in step 3.

- Step 1 (2026-11-06): plots moved to `{mc_based,mc_based_ptfine,mc_based_truth_binned}_coarse_q_eta_bin_obsolete/` (550/306/63 files); copied:
  `mu4_coarse_q_eta_bin_obsolete/`, `<sample>/mc_trig_eff_coarse_q_eta_bin_obsolete/` (diff identical), `trg_effcy_pT_fitting_to_erf_plus_log/backup_coarse_q_eta_bin_obsolete/`.
- Steps 2–4 code: NEW `Utilities/Mu4FineQEta.h`. Fitters, evaluators (stamp decides the bins), crossx lookup, truth `EvalDomain` holes, `dr_correction_apply.h` (ε_ΔR = f, flat above 1,
  raw tier undivided), `_mu4fitonly` via `MCTrigEffPairPt::FileSuffix`, Step-1 7×7 panels, `plot_pp24_mu4_applied_eff.cxx` rewritten (ratio pads + fit_over_data), `plot_mc_trig_eff_closure_2x2_compare.cxx`.
- Singles fits (final): MC mean |fit/point − 1| 1.06 %, data 1.46 % (4.5–10 GeV); worst MC (1.0, 1.1) 10.8 %, data (1.1, 1.2) 9.1 %.
- Step 5–7: chains `MU4FORM={interp,fit} PTVAR={coarse,fine} run_mc_trigeff_mu4_stitch.sh`, truth `run_mc_trigeff_truth_binned.sh`, 2×2 `plot_mc_trig_eff_closure_2x2_compare.cxx`, `nocorr_9eta` fits for the two coarse chains. Review code it.1 FAIL (fit minima), it.2 FAIL (data ε clamp, FitBest stored function, docs); plot it.1 FAIL (empty Step-1 ratio pads, missing equation/parameters, headlines, zoom log x).

- FitBest fix refit (19:05): max |ΔF| = 0 over 264 TF1 (MC, truth, data), so the closures of 17:47–18:13 stay valid although older than the singles files. `SKIP_FILL=1 run_mc_trigeff_closure.sh` would trip its freshness check (loud, numbers unchanged).
- Reviews: code it.3 only stale text + doc numbers, fixed; plot it.2 cosmetic, fixed. Final iterations in `.claude/logs/review-{analysis-code,plot}-*-mu4-fine-q-eta.md`.

- F5 (2026-11-07): `plots/pp_trigger_efficiency/{mc_based,mc_based_ptfine,mc_based_truth_binned,mu4}_coarse_q_eta_bin_obsolete/` moved to
  `plots/pp_trigger_efficiency/coarse_q_eta_bin_obsolete/{mc_based,mc_based_ptfine,mc_based_truth_binned,mu4}/` (980 files). No code referenced them.
  ROOT-product backups (`<sample>/mc_trig_eff_coarse_q_eta_bin_obsolete/`, `backup_coarse_q_eta_bin_obsolete/`) are not plots and stay where they are.
- F2 (2026-11-07) diagnosis macro `plotting_codes/trig_effcy/plot_mu4_qeta_edge_vs_pt_diagnosis.cxx` -> `plots/pp_trigger_efficiency/mu4/diagnosis_q_eta_edge_vs_pt/`:
  `{data_pp24,mc_pp24_full}_{muplus,muminus}.png` (eps vs q*eta at the filled granularity, pT 8-13.2-21.9-36.3-60 = stride 5 of pT_bins_60; MC adds the
  L1 MU3V eps; bottom row the probe q*eta density), `eff_map_q_eta_vs_pt_mc_pp24_full_<chg>.png`, `feature_position_vs_inv_pt.{png,txt}`. See R4.
- F1/F3 test (2026-11-07, scratchpad `hipt_bins_test.C`, writes nothing): stride 10 vs 5 above 8 GeV, log vs 1/pT plateau term. See R5.
- F4 (2026-11-07, subagent, scratch `_sub_mu4_split_plots_1.md` merged here): `plotting_codes/trig_effcy/mc_based/plot_mu4_singles_qeta_split.cxx` (reads the
  existing singles fit files only, writes PNGs only) -> `mc_based_truth_binned/step1_singles/split_no_fit/step1_eff_pt_<chg>_q_eta_<lo>_<hi>.png` (truth vs reco,
  no fit, truth/reco ratio) and `mc_based/step1_singles_data_mc/split/...` (data vs MC, MC fit as applied, MC/data ratio, parameter pad). Groups [-2.4,-1) 13 bins,
  [-1,0) 9, [0,1) 10, [1,2.2] 12 (the axis stops at 2.2; holes (-1.2,-1.1), (-0.1,0)). y zoomed per panel. I fixed the clipped ratio-pad x titles.
  Truth/reco agrees within ~1-2 % everywhere (low-pT scatter of 1-2 sigma in (-2.4,-2.3), (-1.8,-1.7)).

## Results & Observations
### R1 — fitted plateaus C (expo, OS, not post-fit corrected), old coarse q·η → new (interp, coarse pair pT)
Forward group |η^pair| 2–2.2 is UNCHANGED where it was worst: 25.85–36.74 GeV 1.126 → 1.129, 36.74–52.23 1.102 → 1.103, 52.23–74.24 1.059 → 1.057, so coarse q·η does not explain those
plateaus. Changes: 9–12.79 GeV × |η| 1–2 0.982 → 0.995; 74.24–105.53 × |η| 1–2 1.129 → 1.083 and × 2–2.2 1.102 → 1.059; 105.53–150 × |η| 1–2 1.175 → 1.111.
### R2 — closure, crossx hybrid weight, signal region (ε_MC applied)
Inclusive: old 0.9928 (fine pair pT 0.9954) → fit coarse 0.9961, fit fine 0.9971, interp coarse 0.9962, interp fine 0.9972; all-OS 0.9965 → 1.0004/1.0002/1.0002/1.0001.
η^pair (9 bins, pT-summed, interp coarse): old 0.991 1.000 0.971 0.978 1.013 0.990 0.969 0.997 1.038 → new 0.967 1.003 0.986 1.002 0.984 1.007 0.996 1.003 1.006.
Pair pT, first 6 coarse bins (region A; bins 7–8 unchanged, 1.000 and 0.998): 0.990 0.998 0.993 0.985 0.968 0.934 → 0.997 0.997 0.996 0.992 0.972 0.939 (36.74–74.24 GeV deficit remains). The four chains agree to ≤ 0.12 % fit vs interp, ≤ 0.3 % coarse vs fine.
η^pair signal, interp coarse, conditional errors: (−2.2,−2) 0.967±0.008; (−1.5,−1) 0.986±0.005; (−0.5,0.5) 0.984±0.002 (was +1.3 %); (2,2.2) 1.006±0.008. Mean |C − 1| over η^pair 1.7 % → 1.0 %.
The crossx uses the polynomial in the 3 named cells, so the delivered level at 25.85–36.74 × |η^pair| 2–2.2 is C = 1.101, not expo 1.129.
### R3 — remaining fit mismodelling (D11 does not remove it)
Above 10 GeV: 7/176 MC and 4/176 data points off by > 5 % and > 3σ. Near 29 GeV: (1.0,1.1) MC +6–8 %, data +12–13 %; (0.9,1.0) MC −7–8 %, data μ− −21 %. Cells above q·η 0.95 mostly sit above the last point (data +4.3 %, MC +2.1 %). MC (−1.1,−1.0) is flat at ~0.63 from 11 to 60 GeV while F falls to 0.445 at 60 (μ+ plateau at its 1.2 limit; μ− 0.715, F(60) 0.473). A too-high ε has the sign of the 36.7–74 GeV closure deficit, untested. Both forms use F above 8 GeV.
Truth-binned (fit, coarse): inclusive signal 0.9959, all-OS 1.0002.

### R4 — the q*eta structures move with pT (F2), and it is an L1 effect
- MC eps(L1 MU3V) vs q*eta reproduces eps(mu4) feature by feature: the dips and edges are L1 (RPC/TGC) acceptance, not HLT.
- Each feature's position x0 follows x0(pT) = X - kappa/pT (MC, pT > 6 GeV, both charges agree): transition rising edge at q*eta ~ +1.0 kappa = 0.74 +- 0.05 (mu+)
  and 0.93 +- 0.14 GeV (mu-), X = 1.07-1.08; transition edge at ~ -0.96 kappa = 0.22-0.25 GeV; mid-barrel dips ~ -0.76 kappa = 0.19-0.22 and ~ +0.77 kappa = 0.33-0.36 GeV.
  All kappa > 0: a feature appears at LOWER IP q*eta for softer muons, i.e. q*eta at the chambers ~ q*eta_IP + kappa/pT. Toroid bending changes |eta| with sign
  q*sign(eta), so q*eta is the variable in which the shift has one sign. The size depends on the field integral before the trigger layer and is largest at the
  barrel-endcap transition (0.08 in q*eta between 6 and 50 GeV). Data agrees where it has statistics (+0.77 dip: kappa 0.33-0.38; +1.0 edge: 0.43 / 0.82); the
  negative-side data fits are statistics-limited (2 of 4 have the opposite sign with chi2/ndf 17-21/4-6). Data probes 36-60 GeV: ~530-590 per charge in all of q*eta.
- Consequence for the 0.1 bins: (1.0,1.1) falls monotonically (MC mu-: 0.961, 0.899, 0.829, 0.769 at 8-13, 13-22, 22-36, 36-60 GeV) because the moving edge enters
  the bin; (0.9,1.0) goes down then up (0.760, 0.737, 0.786, 0.773) because the dip passes through and out of it. Neither shape is an erf plateau with a log slope.
### R5 — high-pT binning and plateau term (F1, F3), scratch test
Reference = the 4 stride-5 points above 8 GeV. Sum chi2 over 88 cells: MC A (live: stride 10, log) 2300, B (stride 5, log) 1667, C (stride 5, 1/pT term
`1 + d(1 - p/pT)`, d in [-0.5,0.5]) 1386; cells with chi2 > 12 on 4 points 45 / 40 / 32; mean max |F/p - 1| 3.3 / 3.1 / 2.5 %. Data 509 / 397 / 385 (11 / 7 / 7 cells).
Doubling helps but does not fix the transition cells: (1.0,1.1) mu- chi2 220 / 46 / 90, (0.9,1.0) mu- 120 / 113 / 93. Data probes per 0.1 bin at 21.9-36.3 GeV:
median ~97 (min 25); at 36.3-60 GeV median 12 (min 1-3).

### R6 — per-bin fit quality on the 4-bin singles (all pT; failing point = |F/p - 1| > 1 % and > 3 sigma), basis for the fit / interp assignment
The stitched form already interpolates below 6 GeV, so per bin the choice only changes 6-8 GeV (blend vs interpolation) and >= 8 GeV (fit vs interpolation).
- MC, all 15 flagged bins have failing points INSIDE 6-8 GeV (and most below 6 GeV): the fit shape is wrong over the turn-on/plateau junction, so "interpolate
  beyond 8 GeV only" would keep a mismodelled 6-8 GeV blend -> suggested category "interpolate at all pT" for all 15.
- MC bins failing ONLY at high pT (single point, below the >=3 rule): (0.4,0.5) mu- 44 GeV +6 %; (1.5,1.6) mu- 44 GeV +4 % (its other fail is < 6 GeV, already interpolated)
  -> candidates for "interpolate beyond 8 GeV" (needs a continuous hand-over at 8 GeV, e.g. blend fit -> interpolation up to the first high-pT point).
- Data: no bin reaches 3 failing points. Single/double failures: (0.3,0.4) mu- 10 GeV -4 %; (0.9,1.0) mu- 26 GeV -19 % (high-pT only -> "beyond 8 GeV" candidates);
  (1.1,1.2) mu+ 6 GeV +6 %; (1.2,1.3) mu+ 6-7 GeV +5/+4 %; (1.9,2.0) mu- 7-8 GeV +4/-3 % (6-8 GeV only).

### R7 — D19 alternative (4 log bins 8-80 GeV) and a data-input provenance finding
- Outputs: plots `plots/pp_trigger_efficiency/mu4/alt_pt80_4logbins_8_80/{data_pp24,mc_pp24_full}/eff_pt_in_q_eta_bins_<chg>.png` + `split/`; fits
  `pp_2024/trig_eff_pt80_study/single_mu_effcy_pT_fit_pt80.root`, `mc_trig_eff/singles_fits/single_mu_effcy_pT_fit_mc_pp24_full_pt80.root` (stamped, 176 fits,
  0 unconverged). Macro `plotting_codes/trig_effcy/pt80_study/fit_plot_mu4_pt80.cxx`. MC weight above 45 GeV: 0.05 % of the denominator, above 80 GeV: 0.
- MC provenance: the alternative Step-1 equals the nominal one bin by bin below 8 GeV and in its total incl. overflow (exact).
- DATA PROVENANCE FINDING (open, reported to the user): the nominal data T&P histograms
  `pp_2024/histograms_real_pairs_pp_2024_single_mu4_coarse_q_eta_bin_qeta_fid.root` (2026-09-09) PREDATE the current input ntuple
  `muon_pairs_pp_2024_single_mu4_mindR_0_02_res_cut_v2.root` (2026-10-13). The nominal-selection copy filled today from the current ntuple has +0.09 % probes
  (mu+ den 484090 vs 483665, num 342059 vs 341765; mu- den 484925 vs 484555, num 340308 vs 340056); ~95 % of differing bins GAIN entries. The 10-12 GRL change
  (pp24_grl_v144_lumi_lb_exclusion.md) only REMOVES run 488456 LB 84-220, so it alone does not explain the gain: cause not identified. Every nominal data mu4 eps
  (incl. this doc's fits) is therefore on the 09-09 ntuple population. The alternative uses the current ntuple.

### R8 — D21 Fermi x [1 + c1 L + c2 L^2] vs nominal erf x [1 + c L] (same points)
176 fits, 0 unconverged. MC: median chi2/ndf 3.60 -> 1.96, the new form better in 66/88 fits; D18-flagged bins (>= 3 points off by > 1 % and > 3 sigma) 15 -> 7:
(-2.4..-2.0) x4, (-1.4,-1.3) [new], (0.9,1.0), (1.0,1.1); worst new chi2/ndf (-2.3,-2.2) 41, (-2.4,-2.3) 36, (-2.2,-2.1) 26. Data: median 1.38 -> 1.04, better in 65/88,
no bin flagged by either form. Caveat: the c2 term is unconstrained beyond the last point (~43 GeV): in (0.9,1.0) MC mu+ the curve rises to ~0.97 by 60 GeV,
in (0.4,0.5)/(0.6,0.7) it bends down. Per-bin table: pp_2024/trig_eff_alt_fit_study/fermi_poly2log_vs_nominal_summary.txt.

### R9 — D22 forms vs nominal and vs D21 (same points; flagged = D18 test, >= 3 failing points in either charge)
| form | MC median chi2/ndf (sum) | MC flagged bins | data median chi2/ndf (sum) | data flagged |
|---|---|---|---|---|
| nominal erf x [1 + c L] | 3.60 (716) | 15 | 1.38 (152) | 0 |
| D21 Fermi x [1 + c1 L + c2 L^2] | 1.96 (431) | 7 | 1.04 (107) | 0 |
| D22 erf x [1 + b u + d u^2], u = p0/pT | 1.58 (218) | 1: (1.0,1.1) | 0.98 (109) | 0 |
| D22 erf x monotonic quadratic in L | 3.25 (601) | 13 | 1.50 (155) | 0 |
invpt2 is the best by far in MC (better than nominal in 73/88 fits). CAVEAT (plots): in the forward MC bins with a low-pT dip (q*eta < -2.1) the dip is reproduced by a
wide erf (s ~ 4-5 GeV) against the u terms with d at its +1 limit (4 bins), leaving a wave between ~10 and 30 GeV the points do not support (e.g. a bump near 12 GeV in
(-2.3,-2.2), (-2.0,-1.9)). Barrel / transition bins are smooth (e.g. 0.2-1.0). The monotonic log-quadratic cannot follow the low-pT dips or the falling transition bins.
Summaries: pp_2024/trig_eff_alt_fit_study/{invpt2,logquad_monotone}_vs_nominal_summary.txt.

### R10 -- D24 impact metrics, 4 fit forms (88 slices = 44 x 2 charges per sample)
Plots plots/pp_trigger_efficiency/mu4/fit_form_impact_metrics/{signal_weighted_all_pt,high_pt_gt8_equal_weight}/{overlay_<chg>.png, per_form/<b|r2>_<data|mc>_<chg>.png};
tables pp_2024/trig_eff_alt_fit_study/fit_impact_metrics_{signal_weighted_all_pt,high_pt_gt8_equal_weight}.txt. y range = [5th, 95th] percentile over forms and
charges (0 in view), outliers as arrows with value. Forms f0 nominal, f1 Fermi x poly2(L), f2 erf x [1+bu+du^2], f3 erf x monotone quad(L).
| view | sample | rms b f0/f1/f2/f3 [%] | slices |b| > 2 sigma_b f0/f1/f2/f3 |
|---|---|---|---|
| signal-weighted | MC | 0.35 / 0.18 / 0.09 / 0.22 | 8 / 5 / 0 / 5 |
| signal-weighted | data | 0.47 / 0.33 / 0.31 / 0.42 | 0 / 0 / 0 / 0 |
| pT > 8, equal w | MC | 1.44 / 0.73 / 0.65 / 1.01 | 28 / 7 / 5 / 20 |
| pT > 8, equal w | data | 4.27 / 2.97 / 4.83 / 3.98 | 2 / 1 / 3 / 2 |
- MC: f2 is best in both views; the nominal form has a coherent high-pT bias of +1-1.7 % for q*eta > 1.2 (mu-), i.e. pair-pT-dependent, and the
  transition slices (-1.1,-1.0), (0.9,1.1) at -2.5..-7 %. Signal-weighted, every form is < 0.1 % in most barrel slices; the forward q*eta < -2 and
  the transition slices carry it.
- Data: above 8 GeV the deviations are statistics-dominated (1-3 of 88 slices beyond 2 sigma_b for every form; rms b 3-5 % = noise), so data cannot
  discriminate between the forms at high pT. Signal-weighted data |b| <= ~1 % except a few slices; f1/f2 best.

### R11 -- D25 problematic-point counts (slices of 44 per charge with >= 1 A or B point, mu+ / mu-; total A, B points both charges)
| form | data slices | data points A / B | MC slices | MC points A / B |
|---|---|---|---|---|
| nominal erf x [1 + c L] | 9 / 10 | 7 / 22 | 22 / 23 | 168 / 11 |
| Fermi x poly2(L) | 2 / 4 | 1 / 5 | 13 / 9 | 73 / 3 |
| erf x [1 + b u + d u^2] | 4 / 4 | 3 / 9 | 10 / 5 | 25 / 2 |
| erf x monotone quad(L) | 8 / 7 | 4 / 16 | 19 / 18 | 118 / 10 |
Per-slice (nA, nB) table: pp_2024/trig_eff_alt_fit_study/fit_impact_metrics_problem_points.txt. Data problems are mostly type B (large, low significance);
MC mostly type A (significant). chi^2/ndf: MC nominal up to ~37 (q*eta < -2, transition, > 1.9); invpt2 <= ~6 except (1.0,1.1) mu- 20.5.

### R12 -- D28/D29/D30 (2026-11-10)
- D28 refit (MC reco + truth, 88 fits each, 0 failed): (-2.4,-2.3) mu+ chi2/ndf ~36 -> 3.7/3, mu- 12.9/3; excluded graphs N = 5 / 4 / 3 points.
  Signal-leg spectra (closure signal denominator) 508570 -> 507974 pairs with the new exclusion. Step 3 / dR fit / closure NOT rerun (paused).
  D18 criterion rerun on the refit (list_mu4_high_pt_interp_bins.C): MC 11 bins flagged ((-1.1,-1.0), (0.6,0.7), (0.9..1.5) x6, (1.9..2.2) x3) vs the
  live 15: the four q*eta < -2 bins drop out (their fits are now good). Live list NOT changed (user decision, D18 pending).
- D29 counts (type 1 > 3 sigma / added type 2 2.5-3 sigma, points; all > 1 %), fit_impact_metrics_problem_points.txt:
  | form | data mu+ | data mu- | MC mu+ | MC mu- |
  |---|---|---|---|---|
  | Fermi x [1+cL] (reference) | 1 / +7 | 4 / +4 | 38 / +22 | 36 / +23 |
  | erf x [1+cL] (applied) | 3 / +9 | 4 / +7 | 60 / +9 | 56 / +18 |
- D30 pairwise erf -> Fermi (both charges; type-1 points, slices; chi2/ndf median; Fermi lower chi2/ndf in N/88 slices):
  [1+cL]: data 7->5, MC 116 (31 sl.) -> 74 (26 sl.), median MC 2.62->2.50, Fermi lower in 55/88 MC, 69/88 data.
  [1+bu+du^2]: data 3->0, MC 20 (11) -> 13 (6), median MC 1.36->1.46, Fermi lower in 46/88 MC, 48/88 data (chi2 a tie; 2 Fermi fits unconverged:
  data sign1 (0.3,0.4), MC mu+ (-2.0,-1.9), lowest chi2 kept).
  monotone quad(L): data 4->4, MC 80 (27) -> 51 (20), median MC 2.45->2.15, Fermi lower in 55/88 MC, 66/88 data.
- Plots: excluded points blue open (kBlue+1, 53/54) in every MC single-muon turn-on producer (plot_mu4_singles_qeta_split.cxx; subagent S5:
  plot_pp24_mu4_applied_eff.cxx, plot_mc_trig_eff.cxx Step 1 (MCTRIGEFF_STEP1_ONLY, fixed 0.5-2.6 ratio pad -> off-scale arrows),
  plot_mc_trig_eff_truth_vs_reco.cxx PlotStep1 (reco circle / truth square, header strip +125 px when present)); legend only in PNGs with excluded points.
  Pairwise figure mu4/fit_form_impact_metrics/chi2_ndf/pairwise_erf_vs_fermi_<chg>.png.

### R13 -- default-form fits at a parameter limit (|par - limit| < 1e-4; plot review 2026-11-11; marked "*" on the split panels)
DATA (13/88): mu+ (-1.6,-1.5) d=+1 [F(60)=1.009 -> capped]; mu+ (-1.1,-1.0) x0=0 & b=+1; mu+ (0.9,1.0) d=+1; mu+ (1.0,1.1) b=+1; mu+ (1.1,1.2),
(1.2,1.3), (1.5,1.6), (2.0,2.1) d=-1; mu- (-2.4,-2.3) d=+1 [F(60)=1.049: eps capped at 1 from ~30 GeV, where the data point is 0.96+-0.02 at 26 GeV];
mu- (0.0,0.1) b=+1; mu- (0.9,1.0) d=+1; mu- (1.0,1.1) b=+1; mu- (2.1,2.2) d=-1. MC (7/88): mu+ (-2.3,-2.2) d=+1; mu+ (-2.1,-2.0) x0=0; mu+ (0.9,1.0)
d=+1; mu+ (1.0,1.1) d=-1; mu- (-1.4,-1.3) d=+1; mu- (0.9,1.0) d=+1; mu- (1.0,1.1) d=-1 (the last five are D36 interpolation units). OPEN (user):
accept the min(eps,1) cap for data mu- (-2.4,-2.3) above ~30 GeV, or widen b/d limits.

### R14 -- D41 twists of the default Fermi x [1 + b u + d u^2] (2026-11-11; study only, nothing applied)
u normalised to 1 at the pivot (b, d keep [-1, 1]); every twist except expu contains the default and is also started from its fitted
parameters. Abnormal = |F/y - 1| > 1 % and > 2.5 sigma (D36 criterion); "units" = (charge, 0.1 slice) with >= 3 abnormal points.
| form (extra par.) | npar | MC units | MC abn pts (>3 sigma) | MC median chi2/ndf (sum chi2) | data units | data abn pts | data median chi2/ndf (sum) |
|---|---|---|---|---|---|---|---|
| default u = 4/pT | 5 | 7 | 51 (35) | 1.57 (1873) | 0 | 3 | 0.96 (607) |
| shift u = (4+C)/(pT+C), C in [-3.5, 50] | 6 | 4 | 30 (22) | 1.53 (1374) | 0 | 2 | 1.00 (518) |
| shift+power u = [(4+C)/(pT+C)]^a, a in [0.1, 5] | 7 | **0** | 8 (6) | 1.50 (907) | 0 | 2 | 1.13 (460) |
| shift+power, wide C in [-3.5, 500], a in [0.1, 100] | 7 | **0** | 8 (3) | 1.36 (819) | 0 | 2 | 1.07 (441) |
| power u = (4/pT)^a (agent) | 6 | 4 | 30 (23) | 1.47 (1381) | 0 | 3 | 0.99 (519) |
| cubic [1 + bu + du^2 + eu^3], u = 4/pT (agent) | 6 | 3 | 22 (12) | 1.49 (1180) | 0 | 3 | 1.05 (536) |
| **exponential u = exp(-(pT-4)/lambda) (agent)** | 6 | **0** | 10 (5) | **1.34** (933) | 0 | 2 | **0.85** (448) |
MC units remaining: shift = mu+/mu- (0.9,1.0), (1.0,1.1); power = same 4; cubic = mu+ (0.9,1.0), (1.0,1.1), mu- (0.9,1.0).
KEY: in the transition slices shift+power rails at a = 5; with wide limits it runs to C ~ 500, a ~ 60-76, i.e. C/a = 6.6-8.6 GeV =
the exponential limit ([(4+C)/(pT+C)]^a -> exp(-(pT-4)/lambda), C, a -> inf at C/a = lambda): expu fits lambda = 6.7-8.7 GeV there.
So the transition slices want a plateau term decaying EXPONENTIALLY in pT (scale ~7-9 GeV), not as a power of 1/pT; expu gets it with
one parameter fewer. CAVEATS: (i) b, d sit at their +-1 limits far more often in every twist (MC d at limit: default 6, expu 22,
shift+power 26 fits; data 9 / 31 / 35) -- the [-1, 1] box now constrains; (ii) a few nested fits end with chi2 above the default
(converged-only selection; up to +8 in chi2 for pow / invpt3, +5 for shift+power), i.e. the multi-start is not yet airtight;
(iii) unconverged: invpt3 2 data + 6 MC, others 0. Per-unit tables: pp_2024/trig_eff_alt_fit_study/<form>_vs_nominal_summary.txt;
fits ..._fermi_<form>.root (data: that dir; MC: mc_trig_eff/singles_fits/); plots mu4/alt_fit_fermi_<form>/{data_pp24,mc_pp24_full}/.

### R15 -- exponential twist: data low-pT spikes, w / lambda limits, slope continuity (2026-11-11; study only)
- Spikes in DATA expu fits (user: mu- (-0.6,-0.5), (0.3,0.4), (0.4,0.5), (-0.9,-0.8), (-1.1,-1.0), mu+ (-1.8,-1.7)): the Fermi turn-on
  collapses to a step (w = 0.01-0.04 GeV at x0 ~ 4.22) just under the single data point below 4.5 GeV (x1 = 4.24); the exp term with
  lambda 0.4-1.3 GeV then takes over the rise and makes the bump. Data has 2 points below 5 GeV vs MC 4: 9/88 data fits have w < 0.05,
  MC 1/88. A lambda floor is wrong (MC uses lambda < 2 GeV in 31/88 fits without spikes); MC-like data pT grouping does not help (scratch).
- Fix: w >= 0.2 GeV (MC, whose turn-on is resolved, has w >= 0.2 in 84/88 fits unconstrained) -> spikes gone, chi2 data 448 -> 447.
  + lambda <= 15 GeV: data lambda otherwise rails at 100 (plateau term ~ linear in pT, e.g. (-0.7,-0.6) rising to 0.9 at 60 on one
  44 GeV point): |dlnF/dlnpT|(60) > 0.05 in 19 -> 4 data fits (max 0.36 -> 0.09), cap at 1 bites 1 -> 0; data chi2 447 -> 454, MC 938 -> 925.
- fermi_expu_wmin0p2_lmax15: units >= 3 abnormal: MC 0, data 0; abnormal points MC 8, data 2; median chi2/ndf MC 1.34, data 0.87.
  Residual kinks: hold at x1 (all fits, all forms); MC cap at 1 in (-2.1,-2.0) both charges. Scratch: wtest.C, kinks.C (scratchpad).
- Three-variant comparison (user 2026-11-11; scratch cmpexp.C): applied curve vs unconstrained expu, max |dF/F| over [4.5, 60] mean / max:
  w-floor data 0.58 % / 6.5 % (only (-0.6,-0.5) mu-, the spike), MC 0.04 % / 1.9 %; + lambda cap data 2.3 % / 17 %, MC 0.27 % / 5.7 %.
  The lambda cap moves 18 data fits by 3-10 % INSIDE the measured points (largest at 20-45 GeV) and 8-17 % beyond the last point;
  several jump to another minimum (e.g. mu+ (0.6,0.7) lambda 21.7 -> 0.7) at a total cost of only +7 in chi2 -> the data high-pT
  shape is not constrained at the 5-10 % level by the form (cf. R10: data high-pT deviations statistics-dominated).
- USER 2026-11-11: variants with slope discontinuities must not be used -> fermi_expu and fermi_expu_wmin0p2 REMOVED from the
  study macro (only fermi_expu_wmin0p2_lmax15 kept). Their output files (fit files data + MC, summaries, plot dirs alt_fit_fermi_expu{,_wmin0p2}/)
  were DELETED 2026-11-12 (user request). Same audit (scratch kinks2.C) on ALL forms:
  data step turn-on (w < 0.05) / F > 1 (cap kink) / |dlnF/dlnpT|(60) > 0.05: default 8/2/5, shift 9/5/27, shift_pow 8/2/19,
  shift_pow_wide 9/1/20, pow 8/2/11, invpt3 15/2/5, expu_w0.2_l15 0/0/4 (max 0.09), linlog 3/15/27, poly2log (D35 syst.) 4/6/76,
  logquad 3/1/15; MC default 3/0/2, expu_w0.2_l15 0/2/0. Every form except expu_w0.2_l15 (incl. the APPLIED default) has the same
  kinds of kinks -> USER to decide which to remove.

### R16 -- D43 default form propagated; 3 vs 9 eta^pair dR grouping (2026-11-12)
- Fits: nominal (data Tight 88, MC reco 88 / truth 88) == the study fermi_expu_wmin0p2_lmax15 fits, max|dF| = 0. Medium coarse (data, MC 20)
  refitted with the D43 form: 22 data at-limit lines (d at +-1, lambda at 15). Tight: lambda at 15 in 12/88 data, 11/88 MC fits; F > 1 (capped)
  in 2 MC reco + 3 truth fits; max |dlnF/dlnpT|(60) data 0.086.
- Live chain (3 |eta^pair| bins, coarse pair pT, OS, eps_dR = f): products stamped mu4_eff_form = fermi_expu_wmin0p2_lmax15_fit_only. Inclusive
  closure (cascade) signal 0.9949 / all-OS 1.0002 (D34 + 7 interp units: 0.9950 / 1.0001); per eta^pair (9-74.24 GeV) within 0.16 % of the
  frozen D34 closure in every bin -> the form change (and dropping the 7 interpolation units) does not move the closure. Truth-binned chain:
  0.9949 / 1.0001. Legacy comparison (hybrid weight): current signal 0.9957 / all-OS 1.0003 vs previous production 0.9945 / 0.9983.
- 9 signed eta^pair bins (nocorr_9eta), same everything else: inclusive closure signal 0.9952 / all-OS 0.9995. chi2/ndof of the closure over
  the 9 eta^pair panels, summed over pair pT: signal 1.93 (9-bin) vs 3.15 (3-bin), all-OS 1.66 vs 2.59; the gain is at 13-37 GeV (per-pT
  chi2/ndof ~2-3 vs 4.5-5.4). Per eta^pair (9-74.24 GeV), signal [3-bin | 9-bin]: -2.2..-2.0 0.944|0.955, -2..-1.5 1.002|1.001,
  -1.5..-1 0.988|0.995, -1..-0.5 1.003|0.997, |eta|<0.5 0.983|0.994, 0.5..1 1.008|0.998, 1..1.5 0.998|0.999, 1.5..2 1.002|0.999,
  2..2.2 0.972|0.960; all-OS all within 0.3 % for 9-bin (3-bin up to 1.25 % at 2..2.2). CAVEAT: a self-closure on the same MC -- finer cells
  absorb part of the statistical fluctuation by construction.
- 9-bin cascade routing (OS): 67 expo, 0 polyu, 2 interp, 3 raw measured bins (every tier rejected; 2 of them are 106-150 GeV |eta|>2 cells
  with NO MC -> eps_dR = 1); 3-bin: 23 expo, 1 interp. PLOT REVIEW (2026-11-12, it.1) found the 9-bin expo fit of 52.2-74.2 GeV x
  1.0<eta^pair<1.5 accepted but wrong in shape (chi2/ndf 5.4, pulled by low large-weight points; f(0) 0.65 flat to dR 0.3, plateau 1.16) and
  the 52.2-74.2 x 2.0-2.2 cell on the raw-bin staircase. Cause: h_step3_fit_ok = converged + physical shape, NO goodness-of-fit/outlier test;
  9-bin cells above ~52 GeV are statistics-limited. chi2/ndf alone does not discriminate (3-bin forward cells 3-7 from real structure; 14
  accepted 9-bin cells > 2.5). Changing acceptance also changes the delivered 3-bin crossx correction -> USER decision (not applied).
- Signal closure at the eta^pair edges (|eta^pair| > 2) is 4-9 % low at 9-37 GeV in BOTH groupings while all-OS closes (pre-existing, = D34):
  the all-OS eps_dR does not transfer to the signal region at forward eta^pair; finer eta^pair cells do not fix it. OPEN for the user.
- Plots: mc_based/step3_dr_fit/{3,9}_paireta_bin/, compr_3_vs_9_paireta_bin/ (new macro plot_dr_fit_compr_3_vs_9_paireta.cxx),
  closure/{3,9}_paireta_bin/, closure/approach_comparison/, closure/3_paireta_bin/compr_coarse_qeta_postfit_plateau_corr/; mu4/pT_fitting,
  applied_eff, fit_over_data regenerated. Producer fixes: plot_dr_correction_fits per-PNG y range + larger parameter text; closure
  headline size; approach-comparison ratio pads [0.8, 1.2], compact definitions; truth chain stage 8 reads the live (fit-only) reco chain.

### R17 -- D48-D51 (2026-11-15): pp Step 4 removed, imprecise-plateau screen skip (pp), 9-eta^pair crossx, label
- Screen scan, all OS Step-3 cells, pair pT < 74.24 GeV (scratch scan of fit files 2026-11-12): the ONLY cell with every tier rejected
  = 9-bin [52.2,74.2) x (2.0,2.2) (plateau 0.546 +- 0.118, rel. 21.6 %; expo C 1.143, polyu C 1.143, interp 1.295 -> C/plateau 2.09-2.37).
  Every other region-A cell: rel. plateau error <= 9.5 % (max 9-bin [52.2,74.2) x (-2.2,-2.0) 0.845 +- 0.081; 3-bin [52.2,74.2) x
  [2.0,2.2) 0.853 +- 0.081). Other OS rejections below 74 GeV are NOT on the applied tier: 9-bin [36.7,52.2) x (2.0,2.2) interp
  (C 0.535 / plateau 1.014; expo primary accepted), 9-bin [52.2,74.2) x (-2.2,-2.0) interp fit_ok = 0 (expo accepted). 3-bin: none.
  => answer to the user (item 2c): no other OS cell below 74 GeV has its applied fit rejected, in either grouping.
- D49 effect, pp: only that cell changes (+ a region-B polyu cell, still rejected by DrCorrPlateauUsable, C = 0.284). Pb+Pb overlay
  (ctr 0-5 scanned): the same rule would re-admit ~10-20 cells per centrality bin incl. runaway C (5.75 vs plateau 0.66) -> pp only.
- Routing after D49 (OS): 9-bin cascade 68 expo / 0 polyu / 2 interp / 2 raw (both raw = 105-150 GeV |eta^pair| > 2 cells with no MC;
  was 67 / 3 raw); 9-bin crossx region A 40 expo / 14 polyu / 0 interp / 0 raw (was 39 / 14 / 1 raw). 3-bin crossx 12 / 6 / 0 / 0 (unchanged).
- Closure (Tight, coarse, 0.1 q*eta, fit only; FillMCTrigEffClosure 2026-11-15): inclusive cascade 9-bin all-OS 0.9995 / signal 0.9952,
  3-bin 1.0002 / 0.9949. Region A (applied, 9-74.24 GeV) [3-bin | 9-bin]: all-OS 0.9999 | 0.9993; signal 0.9966 | 0.9967; signal per
  eta^pair -2.2..-2.0 0.966|0.978, -2..-1.5 1.002|1.001, -1.5..-1 0.988|0.995, -1..-0.5 1.004|0.996, |eta|<0.5 0.985|0.996, 0.5..1
  1.009|0.998, 1..1.5 0.998|0.999, 1.5..2 1.002|0.999, 2..2.2 0.995|0.983 -- the D49 cell (52-74 GeV only) leaves the eta^pair-integrated
  numbers unchanged vs 2026-11-13 at the quoted precision.
- Still accepted but poor in shape (R16, unchanged): 9-bin [52.2,74.2) x (1.0,1.5) expo (f(0) ~ 0.65 flat to dR 0.3, plateau 1.16).
- Plot layout: closure/9_paireta_bin/ now has the crossx hybrid at the top level and the cascade in dR_fit_only/ (like 3_paireta_bin/).
  plot_dr_correction_fits.cxx applies the evaluator's baseline screens to its "accepted" flag (the 9-bin figures called the D49 cell's
  fit accepted while the evaluator rejected it); plot_dr_correction_applied_demo.cxx pinned to the 3-group fold (its panel layout),
  output applied_demo_3_paireta_bin/.
- D51 labels regenerated: pp Tight Step 1-3 (chain stage 2), pp Medium Step-1 panels (MCTRIGEFF_STEP1_ONLY), pp Medium data turn-on PNGs
  (refit, fit_results_medium_wp.txt byte-identical), plot_mu4_singles_qeta_split (60), plot_pp24_mu4_applied_eff (96), impact metrics (16).
  Pb+Pb (subagent, scratch doc merged): overlay Step-1 MC-vs-data (MCTRIGEFF_STEP1_ONLY, ctr bins 0-5, 18 PNGs, no ROOT write);
  fit_pbpb_mu4_forms data23/24/25/26 + overlay x {fermi_invpt2_pow, fermi_expu_wmin0p2_lmax15} (720 PNGs; every summary txt byte-identical
  to its backup -> fits unchanged); plot_pbpb_mu4_mc_vs_data ctr 0-5 (72 PNGs) after dropping its stale D11 shared-shape guard
  (Mu4FineQEta::SharedShapeKey no longer exists; the variant was removed, d26c9b5) -- the macro did not compile before.
  NOT regenerated: plot_mu4_qeta_edge_vs_pt_diagnosis + tag_gap_study (diagnosis, user exemption).

## Remaining Work
- OPEN (2026-11-12, R16): Step-3 fit ACCEPTANCE has no goodness-of-fit/outlier criterion (bad accepted 9-bin fit 52-74 GeV x 1.0-1.5) --
  USER: acceptance policy. (9-bin vs 3-bin RESOLVED 2026-11-15: 9-bin applied for pp, D50.)
- D50 pp crossx rerun DONE 2026-11-24 (`pp_crossx_propagation_202611.md`); R_AA plots wait for Pb+Pb. Pb+Pb 3 vs 9 grouping (user: to-do). Medium crossx needs the
  Medium Step-3 fits refilled on the 9 GeV axis in BOTH groupings (Sep-8 files are 8 GeV -> the Medium hybrid throws; pre-existing).
- OPEN (R16): signal closure 4-9 % low at |eta^pair| > 2, 9-37 GeV, both groupings -- USER: investigation or systematic.
- OPEN (D42): application kinks (hold below x1, min(F,1) cap in 2 MC + 3 truth fits, hold above 60) unchanged. D44 syst form not retested
  with w >= 0.2 and violates D42 as fitted. Crossx NOT rerun with the D43 form. Medium chain (Step 3 / dR / closure) not rerun.
- OPEN (pre-existing, plot review 2026-11-11 W2): the signal-region closure of the crossx-hybrid weight falls steadily from 30.8 to
  74.2 GeV (0.980, 0.973, 0.966, 0.953, 0.908; ~4 sigma trend), identical in all four chains, not introduced by D33-D38 (R2/R3,
  mu4_low_pt_interp_dr_fine_pt.md, mc_trig_eff_closure.md). USER: a C4 investigation, or a closure systematic.
- Stale files under live names: `*_nocorr_9eta` closures (coarse q·η, 10-15), `closure/..._nocorr_mu4fitonly.root` (10-31), Step-4 fits (10-15). `plots/.../mu4/{no_corr,tag_gap_study}` are coarse-era and also in `mu4_coarse_q_eta_bin_obsolete/`: USER to decide on removal.
- OPEN (2026-11-08, R7): nominal data T&P histograms (09-09) are older than the input ntuple (10-13); +0.09 % probes, cause unidentified -> user to decide
  on an investigation / refill of the nominal data T&P (blast radius: data fits -> crossx).
- IN PROGRESS (user 2026-11-10, reverses D15): MC mu4 singles down to 4 GeV. Findings (subagent lookup): the 4.0 GeV NTP mode is GENERIC
  (`PythiaAlgCoreT.h:374` fullsim_reco_mu_pt_min, auto suffix `_mupt4`, guard PythiaAlgCoreT.c:75-78: single-muon MC-trigger tree only); the cut
  sits in PassMuonMediumCuts (PythiaFullSimExtras.c:246) = only the pass_* flags move, the tree already keeps reco pT > 3. The overlay uses it
  (run_pythia_fullsim_overlay_full_sample.sh mode mc_trig_single_muon_mupt4) but ONLY for QA (plot_overlay_full_qa_efficiencies.C): the production
  FillMCTrigEffHists has no _mupt4 path and hardcodes 4.5 (truth fid :727, sel_single :804) -> overlay MC Step 1 still starts at 4.5.
  pp24: NEW NTupleProcessingCode/run_pythia_fullsim_single_muon_mc_trig_mupt4_full_sample.sh LAUNCHED 2026-11-10 ~21:40 (local, ~1.3 h by the
  07-20 logs: mc_trig single 1h15); output ..._mc_trig_mupt4_single_muon_full.root. Then: FillMCTrigEffHists Step-1 switch (singles file, sel_single
  pt > 4, truth fid 4 for Step 1 only; pairs stay 4.5), FitMCSinglesEffcy range [4, 60] + MC axis with [4, 4.5), rerun singles fits (all forms),
  Step 3 / dR fit / closure chains (~5-15 min each), plots. Provenance check: the 4.5+ part of the new Step 1 must equal the nominal Step 1.
- **FUTURE, NOT NOW (user 2026-11-06): the pp24 Medium WP and the Pb+Pb HIJING overlay results must be rerun with the fine q·η binning.
  For Pb+Pb also re-evaluate the statistics in the (pT, q·η) bins first.** (User wrote "PP24 median", read as Medium WP.)

## Latest Stage
2026-11-07 (follow-up session, user requests F1-F5). Plan:
- F1 high-pT single-muon bins: today 2 log bins 8 -> 60 (edges 8, 21.91, 60; `kPtStrideHigh` = 10 of `pT_bins_60`). User proposes doubling
  (stride 5: 8, 13.24, 21.91, 36.26, 60, = the first D4 proposal). Test in the scratchpad (data + MC fits, probe counts, fit/point) BEFORE any
  change; changing the live axis is a user decision (it moves every chain).
- F2 diagnosis plots (exempt from /review-plot): eps vs q*eta at the filled granularity (0.02 in 0.2 < |q*eta| < 1.4, 0.01 in |q*eta| < 0.2,
  0.1 forward), 4 log pT bins over 8-60 GeV (the stride-5 edges), data T&P + MC, per charge; plus the probe q*eta distribution. Inputs = the
  num/den 2D hists the fitters read (provenance unchanged). Output `plots/pp_trigger_efficiency/mu4/diagnosis_q_eta_edge_vs_pt/`.
- F3 fit-form suggestions, from F2.
- F4 split Step-1 plots (4 PNGs per charge: q*eta [-2.4,-1) 13 bins, [-1,0) 9, [0,1) 10, [1,2.2) 12; the axis ends at 2.2 and holes
  (-1.2,-1.1), (-0.1,0) are not bins), zoomed y: (a) truth- vs reco-binned MC, no fit; (b) data vs MC. New standalone macro, reads the
  existing fit files, writes nothing but PNGs. /review-plot.
- F5 move the 4 `*_coarse_q_eta_bin_obsolete` plot dirs into `plots/pp_trigger_efficiency/coarse_q_eta_bin_obsolete/`; fix path references.
Status: F2, F5 done; F4 done, /review-plot APPROVED it.2 (`.claude/logs/review-plot-20261107-231349-mu4-qeta-split-plots.md`; found a pre-existing bug in plot_mc_trig_eff.cxx ~L955: gmc keeps its stored TF1, so the 44-panel original also draws the uncapped full-range fit, not fixed); F1 (live pT axis change) and F3 (fit form) AWAITING USER on R4/R5 evidence.
2026-11-08 F1 ADOPTED (D13). Plan: (1) back up the 2-bin products/plots as `*_hipt2bin_obsolete` (singles fit files data + MC reco + truth; plot trees
mc_based, mc_based_truth_binned, mu4/{fit_over_data,applied_eff_low_pt_interp,pT_fitting}); (2) `Mu4FineQEta::kPtStrideHigh` 10 -> 5; (3) rerun: data fitter,
FitMCSinglesEffcy reco, the 4 chains (interp/coarse first), truth-binned chain, plot_pp24_mu4_applied_eff, 2x2 closure comparison, split plots. Crossx NOT rerun.
Reviews: /review-analysis-code (one constant + comments), /review-plot on the regenerated sets.
2026-11-08 (cont.): user added D14 (interp at all pT in problematic bins) and D15 (MC stays 4.5 for now). Done: 4-bin singles refits (data, MC reco, MC truth;
20:23), D14 code + compile + functional test (flagged bin: applied = interp(points) at all pT; unflagged: unchanged). Next: /review-analysis-code it.2 on D13+D14,
then the 4 chains + truth chain + plots (scratchpad rerun driver), then /review-plot.
2026-11-08 21:3x: user requests D16/D17 + diagnosis 3 pT lines + re-derived D14 selection. Chains STOPPED (first chain interp/coarse had finished on the
>8 GeV list: superseded). Code-review it.3 WARNING fixed (CheckGraph tests the bare graph name; verified throws for decorated MC + data names).
Plan: subagent S1 = plot_pp24_mu4_applied_eff.cxx split versions; S2 = plot_mu4_singles_qeta_split.cxx (MC+fit/MC primary step1 full+split, reco + truth space;
mc_vs_data split relocation; truth-vs-reco split -> split/; data pT-fit split); me = plot_mc_trig_eff.cxx step1 dir (fine only), plot_mc_singles_2d_effcy dir,
diagnosis 3 lines, criterion study -> ask user; then chains + truth chain + plots, /review-plot.
2026-11-08 ~22:00: D16/D17 plots made (S1: plot_pp24_mu4_applied_eff.cxx splits, 64 PNGs; S2: plot_mu4_singles_qeta_split.cxx C/B/A/F, 44 PNGs); Step-1-only
reruns via new opt-in MCTRIGEFF_STEP1_ONLY in plot_mc_trig_eff.cxx (reco -> step1_singles/mc_vs_data/; truth-vs-reco 44-panel via TvR::PlotStep1). INCIDENT: the
first truth-space MCTRIGEFF_STEP1_ONLY run did not stop (Steps 1/2 are reco-only, the return sat inside that block) and rewrote
dr_correction_plateaus_pp24_full_truthbin.root + truth step-3 plots from the UNCHANGED 11-06 truth Step-3 hists (content equivalent; truth chain to be rerun
anyway); fixed (truth space returns at once). Removed a truth-space MC-vs-data split that S2 made on my brief: it violates the recorded rule that a truth-binned MC
eps has no data analogue. Superseded layout dirs moved to plots/pp_trigger_efficiency/hipt_2bin_obsolete/superseded_layout_20261108/. Diagnosis: 3 pT lines
(top two merged). R6 table -> user. dR fit + closure PAUSED until the user finalizes the per-bin fit / interpolation assignment.
Merged subagent scratch docs (deleted): S1 = split grid N = bins + 1 (info pad counted), groups by bin centre with a size-sum throw, split y zoom, left margin
0.21 in splits, labels/markers follow IsInterpAllPt(suffix, sample of the source); S2 = shared DrawSet() for C (MC + fit, fit/MC), B (MC vs data, reco only),
F (data + fit, fit/data); full C plot 7x7 with 4 parameter pads; truth-space legend "MC, P(mu4 | reconstructed mu), binned in truth pT, q.eta, charge".
2026-11-08 ~23:00: D19 alternative 8-80 GeV plots in progress (fill data + MC, then fit + plot macro). dR fit / closure still PAUSED.
2026-11-08 ~23:30: D19 done (R7). Diagnosis: data-driven 2D maps added (eff_map_q_eta_vs_pt_data_pp24_<chg>.png; data cells with < 10 probes left empty;
z range per sample from its lowest cell). Data provenance finding R7 reported. dR fit / closure still PAUSED.
2026-11-08 23:30 (user): the 2D diagnosis maps are now ONE wide panel over the full filled q*eta axis [-2.4, 2.4] at its native granularity (4800x1000 px),
dotted lines at the 0.1 analysis bin edges; MC and data, both charges.
2026-11-08 23:5x: D20 done. Split PNGs regenerated in the 6-group layout (tags m2.4_m1.6, m1.6_m0.7, m0.7_0.2, 0.2_1.0, 1.0_1.8, 1.8_2.2; 2x4 / 1x4 panels
+ side column with headline, legend, equation, parameter rows of that PNG): subagent S3 = plot_mu4_singles_qeta_split.cxx + pt80_study/fit_plot_mu4_pt80.cxx
(7 split dirs x 12 PNGs; DrawSet split flag; old kGroups removed); S4 = plot_pp24_mu4_applied_eff.cxx (4 split dirs x 24 PNGs; DrawSide); old 4-group PNGs
deleted. Full 44-panel layouts unchanged. Diagnosis: two-window maps restored (eff_map_q_eta_vs_pt_<sample>_<chg>.png, same map as the long view
..._full_q_eta.png, palette rebuilt per pad), data + MC. Scratch docs _sub_mu4_split6_s{3,4}.md merged here and deleted. No plot review (diagnosis / user).
2026-11-09 00:1x: D21 done (R8). Study only; dR fit / closure still PAUSED pending the user's fit / interpolation assignment.
2026-11-09: D22 done (R9). dR fit / closure still PAUSED pending the user's fit-form / interpolation choice.
2026-11-09 (user): split plots (6-PNG, D20) for presentations -- the right-hand side column cannot survive a crop to the panels. Plan (D23): drop the side
column and the per-bin parameter / chi2 table; minimal legend INSIDE the last panel of each PNG (marker(s), curve(s), the fitted form, "efficiency = min(eps(pT), 1)");
y range of that panel extended so the legend sits above the points; charge moved into every panel label. Producers: mc_based/plot_mu4_singles_qeta_split.cxx
(DrawSet split + PlotA; used by pt80_study/fit_plot_mu4_pt80.cxx and alt_fit_study/*), plot_pp24_mu4_applied_eff.cxx (DrawSide). Full 44-panel layouts unchanged.
Regenerate every split dir; no physics change (drawing only).
2026-11-09 D23 DONE: plot_mu4_singles_qeta_split.cxx (DrawSet split + PlotA; SetStyle::charge, required in split mode; #splitline entries -> 2 legend rows),
plot_pp24_mu4_applied_eff.cxx (DrawSide removed; in-panel legend in DrawOverlay / DrawFitOverData), charge set in pt80_study/fit_plot_mu4_pt80.cxx and both
alt_fit_study macros. Rerun all five producers: 64 + 112 + 28 + 56 + 28 PNGs; no split PNG outside *_obsolete is older than the rerun. The study macros refit
on the way: the three alt-form summaries are byte-identical to the pre-rerun copies. Drawing only, no physics change. dR fit / closure still PAUSED.
2026-11-09 (user) D24 PLAN: the full-q*eta 2D diagnosis maps (`mu4/diagnosis_q_eta_edge_vs_pt/eff_map_q_eta_vs_pt_{mc_pp24_full,data_pp24}_mu{plus,minus}_full_q_eta.png`)
must use UNIFORM 0.02 q*eta bins everywhere. The nominal filled axis is 0.01 for |q*eta|<0.2, 0.02 in 0.2-1.4, 0.1 for 1.4<|q*eta|<2.2 (and -2.4..-1.4), so the
forward 0.1 cells cannot be split from the existing hists -> refill with an opt-in, suffixed 0.02 axis (nominal untouched; diagnosis only): data =
`plotting_codes/trig_effcy/qeta002_study/fill_pp24_tp_qeta002.C` (copy of fill_pp24_tp_pt80.C, nominal pT axis, 240 uniform q*eta bins) ->
pp_2024/trig_eff_qeta002_study/tp_pp24_single_mu4_qeta002.root; MC = FillMCTrigEffHists Step 1 with MCTRIGEFF_SINGLES_QETA002=1 ->
mc_trig_eff_hists_pp24_full_singles_qeta002.root (Step-1-only guard like PT80). Then the map macro reads these two files for the `_full_q_eta` PNGs only
(the two-window maps keep the nominal axis; dotted 0.1 edges stay). Drawing/diagnosis only, no physics change; no /review-plot (diagnosis).
2026-11-09 (user) D24b: gray dotted 0.1 q*eta edge lines in ALL 2D maps (full-range + two-window) get SetLineWidth(2) (were width 1, hard to see). Drawing only.
2026-11-09 D24 DONE: refills finished (data qeta002 file: 240 bins, probes 484090 vs nominal 483665 = +0.09 %, the known ntuple offset; MC Step-1 denom integral
49.7177 = nominal, identical). Macro rerun: the 4 `*_full_q_eta.png` (data + MC, mu+/-) are now uniform 0.02 q*eta (BuildMap on the qeta002 files); the 4 two-window
maps keep the nominal axis; all gray dotted 0.1-edge lines SetLineWidth(2) (D24b). Code: FillMCTrigEffHists.cxx (MCTRIGEFF_SINGLES_QETA002, Step-1 only, suffix
_singles_qeta002), qeta002_study/fill_pp24_tp_qeta002.C, plot_mu4_qeta_edge_vs_pt_diagnosis.cxx. Diagnosis only; /review-analysis-code on the filler flag NOT yet run.
2026-11-10 D24 DONE (R10): opt-in signal-leg spectra fill (508570 signal pairs), impact-metric macro, both views. First y range (3 IQR) produced too many
arrows when most slices sit at ~0 -> [5th, 95th] percentile. Diagnosis plots (no /review-plot). dR fit / closure still PAUSED.
2026-11-10 D25 DONE (R11): ProblemType marking in the split drawer, all 4 split producers rerun (64/56/28/28 PNGs; alt-form summaries byte-identical),
chi^2/ndf plots + counts. Diagnosis plots. dR fit / closure still PAUSED.
2026-11-10 D26 DONE: all fit plots regenerated (64/56/28/28 PNGs, refit summaries byte-identical); counts with type C in
fit_impact_metrics_problem_points.txt: data slices with a C point 24-30 of 44 per charge for every form (mostly the 36-60 GeV points, 1-28 probes),
MC C slices nominal 9/8, Fermi 4/4, invpt2 0/1, logquad 6/7 (mu+/mu-).
2026-11-10 D27 DONE: Fermi x [1+cL] fitted (176 fits, 0 unconverged); reference/alt plot dirs rearranged; 5-form impact metrics, chi2, problem counts
regenerated. MC problem slices (any type, mu+/mu-): Fermi-lin 18/21, erf-lin 22/23, Fermi-quad 14/10, invpt2 10/5, logquad 19/18. Analysis unchanged.
2026-11-10 (session "Fine q*eta bin mu4 trigger efficiencies", user requests G1-G4). Plan:
- G1 problematic points: drop types B and C; keep A (|F/y-1| > 1 % and > 3 sigma, red filled); NEW A' = > 1 % and 2.5-3 sigma (red open). Count A'.
- G2 Fermi versions of alt.3 (erf x [1+bu+du^2]) and alt.4 (erf x monotone quad in L); pairwise erf vs Fermi: chi2/ndf vs q*eta + problem counts.
  If Fermi wins for both (as for linlog, D27): remove all erf-based alternatives (study plots/code only; the analysis' erf x [1+cL] is not a study alternative -> ask).
- G3 MC low-pT forward exclusion ("MC mis-simulation"): today = Steps 2/3/4 veto pT < 7 && q*eta < -2 (FillMCTrigEffHists kVetoFwdLowPt,
  MCTrigEffBinning::ForwardLowPtVetoPair); Step-1 fit includes those points. New: per 0.1 bin threshold for (-2.4..-1.9) x5 from the slope
  criterion (high -> low pT, find where the decrease stops / slows), (-1.9,-1.8) = 3 lowest MC pT bins (user); both charges. Excluded points:
  not in ANY MC fit form (nominal + study), not in the interpolation, not in Step 3, not in the closure (check whether they enter today);
  drawn as blue open markers, legend "excluded (MC mis-simulation)". One definition in Mu4FineQEta.h. pp24 fine only (coarse/overlay unchanged).
- G4 MC singles from 4.0 GeV: overlay `fullsim_reco_mu_pt_min` mode is generic (PythiaAlgCoreT.h:374) but its production Step 1 does NOT read
  it (QA only). pp24: new run_pythia_fullsim_single_muon_mc_trig_mupt4_full_sample.sh LAUNCHED 2026-11-10 (~1.3 h, local); then Step-1 switch in
  FillMCTrigEffHists (singles file, sel_single pt > 4, truth fid 4 for singles), MC fit range [4, 60], refit everything.
2026-11-10/11 G1-G3 DONE (R12; /review-analysis-code APPROVED it.3, .claude/logs/review-analysis-code-20261110-222414-mu4-mc-fwd-exclusion.md;
commits a72f05f..ca9c7f6). User answers 2026-11-11 -> D31 (keep 2-sigma bounds), D32 (erf study alts removed, moved to *_erf_alts_obsolete),
D33 (MC from 4 GeV: one [4,4.5) bin, fit [4,60], pivot 4.0).
G4 INCIDENT: the first 4 GeV NTP run (22:04) hung 2h20 in D state on NFS reads of the LGD farm (17 s CPU; the known LGD/NFS hang) -> killed;
script now sets py.fullsim_farm_via_xrootd = true (as the overlay); relaunched 2026-11-11 00:3x, running (log ..._xrootd.log).
D33 code (compiled, not yet run): Mu4FineQEta::kMCMinPt = 4.0 + MCSingleMinPtKey; PtEdges MC axis starts [4, 4.5); FillMCTrigEffHists Step 1
(UsedForMC products) reads the _mupt4 singles file, reco + truth pT > 4.0, writes the threshold TNamed; FitMCSinglesEffcy fit [kMCMinPt, 60] +
throws if the Step-1 file threshold differs; study fitters MC p0 = kMCMinPt.
PLAN after the NTP: validate output; back up Step-1 hists; refill Step 1 reco + truth (+ pt80 study); provenance check (reco pT >= 4.5 AND
truth pT > 4.5 part == old Step 1 bin by bin -- the truth threshold moved to 4.0, so without it migration enters the first bins above 4.5);
refit nominal + Fermi study forms; RE-DERIVE the D18 list (list_mu4_high_pt_interp_bins.C) -> MATCH, or STOP AND ASK before editing it;
impact metrics; all plot producers; then Step 3 / dR fit / closure chains (4 chains + truth). Pipelines (pipeline_pythia_fullsim_pp.sh
Stage 3, run_pp_fullsim_trigeff_fullsample.sh [2b]) now run + validate the _mupt4 NTP. do_sanity / MCTRIGEFF_NO_GAPCUT pp_full Tight passes
now read the 4 GeV file (outputs not comparable with older 4.5 ones).
2026-11-11 01:46 _mupt4 NTP DONE (xrootd, 3910 s CPU, EXIT 0; benign cut-acceptance message as in the nominal pass). Provenance: vs the nominal
mc_trig single-muon file, entries 19563129 identical, pass_tight & pT > 4.5: 11802793 muons / sum w 111.326 / mu4 9747027 IDENTICAL; + 2330505
tight muons in 4-4.5 GeV. Step 1 refilled (reco, truth, pt80; old in hists/backup_pre_mupt4_20261111/). Step-1 2D hists vs old, summed over q*eta:
reco [4.50,4.65) num/den x1.33 (eps -0.4 %), [4.65,4.80) x1.03, [4.80,4.95) x1.003, 1.0000 from 5.3 GeV = migration of truth 4.0-4.5 muons over
the reco 4.5 edge (truth threshold 4.5 -> 4.0, D33), as expected; truth space similar. Step-2 pair hists changed ONLY via D28 (legs at q*eta <
-1.8 and their close-by partners; totals -0.06 % / -0.27 %). Nominal refit reco + truth 88 + 88 fits, 0 failed.
D18 re-derivation on the 4 GeV erf x [1+cL] fits: MC 19 bins flagged (the new ~4.3 GeV point is missed by the erf turn-on in many slices) vs
the live 15 -> MISMATCH -> STOP-AND-ASK (live list unchanged; interp chains not run until the user decides).
2026-11-11 02:46 G4 propagated (fit-only = no dependence on the pending D18 list): pair eff refilled (D28 token), chains MU4FORM=fit
PTVAR=coarse/fine + truth-binned (FIRST_STAGE=3) DONE, all rc=0; all plot producers + study refits regenerated (4 GeV MC points).
Inclusive closure (corrected/all, cascade, nocorr): fit coarse all-OS 0.9999 / signal 0.9953 (was 1.0004 / 0.9961 on 11-06);
fit fine 0.9994 / 0.9960 (1.0002 / 0.9971); truth 0.9998 / 0.9952 (1.0002 / 0.9959). eta^pair signal (fit coarse): -2.2..-2.0 0.994,
-2.0..-1.5 1.002, -1.5..-1.0 0.996, -1.0..-0.5 1.002, |.|<0.5 0.997, 0.5..1 1.002, 1..1.5 0.997, 1.5..2 1.003, 2..2.2 1.012.
Problem points (4 GeV fits; type 1 / type 2, mu+ | mu-): MC Fermi-lin 77/17 | 73/33, erf-lin (applied) 103/24 | 103/25, Fermi-poly2 42/12 |
30/17, Fermi-invpt2 18/10 | 17/6, Fermi-logquad 60/12 | 50/22; data unchanged. Interp chains NOT run: D18 MC list re-derived = 19 bins
(live 15) -> user. Nominal fit form also still open (analysis applies erf x [1+cL]).

2026-11-11 (user requests H1-H6 + answers) PLAN:
- H2 answer only: the two unconverged Fermi x [1+bu+du^2] fits = data mu+ (sign1) q*eta (0.3,0.4) and MC mu+ (-2.0,-1.9) (lowest chi2 kept).
- D34 (USER) DEFAULT pp24 mu4 fit form = Fermi x [1 + b u + d u^2], u = p0/pT (data + MC, Tight AND Medium); Pb+Pb data / overlay keep
  Fermi x [1 + c ln] -- TO-DO (another agent): once the Pb+Pb QA + basic sanity checks are done, decide the Pb+Pb trigger-efficiency procedure.
- D35 (USER) systematics alternative form = Fermi x [1 + c1 L + c2 L^2] (non-monotonic quad in log pT; second best) unless clear bin-specific
  mismodelling; recorded in analysis_overview.md + a dedicated fit-form comparison doc.
- D36 (USER, TEMPORARY, final decision after discussion with collaborators -- TO DECIDE: interpolating some slices and not others may introduce
  non-uniformity): DATA = pure fit everywhere (fine 0.1 bins: no statistics to support interpolation; no data slice has >= 3 abnormal points).
  MC = pure fit except (charge, slice) units with >= 3 points |F/y-1| > 1 % and > 2.5 sigma (Fermi x [1+bu+du^2], 4 GeV fits): range = < 8 GeV if
  all such points are below 8, > 8 GeV if all above, else full. Today: mu+/mu- (0.9,1.0), (1.0,1.1), (1.1,1.2) full; mu- (-1.4,-1.3) full; mu- (1.1,1.2)
  < 8 GeV only (hard switch at 8 GeV: step I/F - 1 = +0.19 %). The OLD stitch (interpolation < 6, ln-pT blend 6-8, fit >= 8, data AND MC; and the
  D14/D18 interpolate-at-all-pT lists) is OBSOLETE: it was decided on the coarse q*eta bins (far more statistics per bin); with 0.1 bins the data
  cannot support interpolation.
- D37 (USER) HIJING overlay: MC trig eff Step 1 from 4 GeV, pairs (Steps 2-4, closure) truth AND reco > 4.5, as pp; ALL production overlay chains
  read the FULL overlay sample (test sample = legacy alternative mode). CODE ONLY, no overlay rerun (TO-DO another agent).
- D38 (USER) plots: no non-split 44-panel versions (deleted; producers stop writing them); split PNGs move up one level (no split/ dirs).
  mu4/pT_fitting/ = the DEFAULT form, subdirs data_pp24, mc_pp24_full (symlinks to mc_based/step1_singles), data_pp24_medium_wp; old pT_fitting
  (Fermi x [1+cL]) -> mu4/alt_fit_fermi_linlog/.
Order: (A) form switch pp24 data+MC fitters + consumers; (B) interpolation scheme replaces Mu4Stitch; (C) overlay full-sample + 4 GeV code
(investigation subagent, read-only, in parallel); (D) plot layout; (E) docs; reviews; rerun pp24 chains (fit + interp, coarse + fine, truth) + plots.
- D39 (USER 2026-11-11) HIJING overlay FULL sample = the Pb+Pb PRODUCTION sample: (a) ALL Pb+Pb efficiencies (MC trig eff included) must be
  binned in centrality over 0-80 % (as everywhere in the Pb+Pb analysis; the test samples were 0-5 % only because they were one 0-5 fm
  slice); 50-80 % may be skipped until the "12+ fm" (b=0, BAD_CONFIG) slices are regenerated -- implementation/setup = TO-DO for the
  future agent; (b) read config set A (b0to12) ONLY, never the BAD_CONFIG set B; (c) ALL production overlay chains switch to the FULL sample
  (MC trig eff incl. a new full-sample mc_trig PAIR NTP mode, reco eff, bin migration, detector response, AND the template fit, incl. a
  reco-seeded full-sample NTP mode) -- CODE ONLY, test sample kept as a legacy key. Investigation: _sub_overlay_full_chain_1.md (merged below).

2026-11-11 PROGRESS (H1-H6):
- pp24 (A/B, commit ad27d94 + 8bc986e): default form Fermi x [1+bu+du^2] (D34) in SingleMuEffcyPtTurnOnFitter (mode fermi_invpt2, dir
  pp_2024/trg_effcy_pT_fitting_to_fermi_invpt2/ = Mu4FineQEta::PPDataFitFile) and FitMCSinglesEffcy (pp_full Tight+Medium); D36 units in
  Mu4EffLowPtStitch.h (rewritten) + all evaluators; MC Step 1 from 4 GeV for pp_full both WPs (Mu4FineQEta::MCStep1MinPt). Refits: data Tight
  (88; unconverged data mu+ (0.3,0.4)) + Medium (coarse), MC reco (88; status-1 MC mu+ (-2.0,-1.9)) / truth (88) / Medium (20; Medium Step 1
  refilled from 4 GeV). Nominal fits BIT-IDENTICAL to the D30 study fits (max |dF| = 0). list_mu4_high_pt_interp_bins.C (D36 criterion) -> the
  7 live units, MATCH. Chains rerun (first pass failed at stage 2: plot_mc_trig_eff's form recognizer; fixed): inclusive closure corrected/all,
  signal | all-OS: interp coarse 0.9950 | 1.0001; interp fine 0.9958 | 0.9998; fit coarse 0.9950 | 1.0001; fit fine 0.9958 | 0.9997; truth (fit,
  coarse) 0.9949 | 1.0000. eta^pair signal (interp coarse): 0.995 1.002 0.996 1.002 0.998 1.001 0.997 1.004 1.012. Interpolating the 7 units
  moves the closure by < 0.01 % (relevant for the D36 uniformity discussion). Step-3 token fermi_invpt2_interp_n7_5c11e0aa. Old stitch chain plot
  dirs -> plots/pp_trigger_efficiency/low_pt_stitch_obsolete/.
- Overlay (C, worktree branch 0f88d0b, merged 230d0af; code only, compiled; pp closure regression after merge identical 0.99496): "overlay" =
  FULL production (2024, set b0to12, label hijing_overlay_pbpb24_full, plot leaf pbpb24_full/), "overlay_test" = legacy test sample (names
  byte-identical to the old "overlay"); helpers FullSimOverlay* (FullSimSampleType.h), DrCorrIsOverlay (dr_correction_sample_cfg.h); MC trig eff
  Step 1 reads the full _mc_trig_cfgset_b0to12_mupt4_single_muon.root, pairs the full mc_trig pair file; reco eff / migration / detector
  response / RDF overlay class / template fit reader switched; NTP modes mc_trig_pair + reco_seeded (run_pythia_fullsim_overlay_full_sample.sh +
  condor default list); NEW NTupleProcessingCode/hadd_pythia_fullsim_overlay_full_sample.sh (refuses on a missing slice); shell twin + pipelines.
  OPEN for the future overlay agent (TO-DO): (1) template-fit normalization: the overlay weight is normalized over the whole config set, so a
  centrality-selected MC carries the bin's sample fraction (comment at mc_scale) -- user decision; (2) ALLOW_MISSING_SLICES defaults to true (QA):
  final results need false; (3) corrected-MC study has no 4.5 GeV single-muon input for the full overlay (throws): port to 4 GeV or add a mode;
  (4) fit_dr_corrections now checks (reports) the full overlay's plateau cells; (5) overlay Medium Step 1 also from 4 GeV; (6) centrality binning
  0-80 % (D39a) TODO comments at run_mc_trigeff_round7.sh, run_dr_correction_fits.sh, the sample table, FillMCTrigEffHists, reco-eff builders,
  template fit; (7) docs mc_trigger_efficiency.md / README / overlay QA doc to update when run. Needs: mc_trig_pair + reco_seeded NTP runs, hadd.
- Review notes (2026-11-11): Medium coarse data fits (1.0,1.5) sign1 + sign2 have d at its -1 limit (b ~ 0.73-0.78): constrained, flagged on
  the plot -- relevant for the WP systematic. The corrected-MC study's data reference now reads the default-form data file (a rerun of that
  study changes its numbers). pp24 crossx data eps is clamped to the fit range for every default-form file (Tight and Medium) since 2026-11-11.
- D38 plots DONE (subagent, scratch _sub_d38_plots_1.md merged here): split-only PNGs (no split/ dirs) from plot_mu4_singles_qeta_split.cxx,
  plot_pp24_mu4_applied_eff.cxx (dirs applied_eff/ + fit_over_data/; interpolated units labelled, 8 GeV line only in mu- (1.1,1.2)),
  plot_mc_trig_eff.cxx (0.1-bin Step-1 44-panel skipped; Medium coarse unchanged), plot_mc_trig_eff_truth_vs_reco.cxx, alt_fit_study/*
  (FermiInvPt2 removed = nominal; Fermi-lin -> mu4/alt_fit_fermi_linlog/, logquad -> alt_fit_fermi_logquad_monotone/, poly2log ->
  alt_fit_fermi_poly2log/; impact metrics forms = nominal, linlog, poly2log, logquad; erf removed, alt_fit_erf_linlog -> mu4/erf_alts_obsolete/),
  pt80 study now default form. mu4/pT_fitting/{data_pp24, data_pp24_medium_wp, mc_pp24_full (12 symlinks -> mc_based/step1_singles/)}.
  Superseded files -> plots/pp_trigger_efficiency/pre_d38_obsolete/ (same relative paths). Remaining 44-panel PNGs: chain dirs
  step1_sanity_check/ + step2_dr_binned_singles/ (Step 2 + sanity of plot_mc_trig_eff.cxx, no split version) -- USER to decide.
  Problem points nominal MC 18/10 | 17/6, data 0/0 | 0/3.
- Overlay review it.1 amendments (2026-11-11): ALLOW_MISSING_SLICES default FALSE (run + submit scripts; QA must set true explicitly);
  NTP stamps meta_tree_out UserInfo "allow_missing_slices"; hadd refuses slices stamped true/absent unless ALLOW_QA_MERGE=1 (the EXISTING
  QA merges/slices on disk carry no stamp -> a production hadd refuses them: the future agent reruns the NTP); hadd NEWER_THAN freshness check
  (pipeline passes its submission stamp); template-fit stacks on the FULL overlay throw unless TEMPLATE_FIT_OVERLAY_FULL_NORM_ACK=1 (normalization
  OPEN). Further open items for the future overlay agent: a missing np/pn/nn beam is silently skipped even with allow_missing_slices=false
  (pre-existing, PythiaAlgCoreT.c ~770-783); the e8613 DSIDs are a subset of the nPDF list (AMI guard cannot tell e8613 from e8599 -- the
  directory derives from isTestSample=false); legacy QA macros (overlay_validation/, overlay_rtag_checks/, plot_muon_truth_q_eta_spectrum,
  plot_pythia_fullsim_overlay_kn_pt_crossx) still read the TEST sample.
- Code review (/review-analysis-code, .claude/logs/review-analysis-code-*-mu4-default-form-interp-overlay.md) APPROVED it.2. Notes: the pp24
  Medium MC trig-eff chain (Step 3/4, dR fits, closure) was NOT rerun -> its dR fits carry no form token and the Medium crossx/closure throw
  until it is rerun (expected); the crossx clamp change moves only the Medium data eps above 60 GeV (held at eps(60)); the overlay submit
  default list still holds the QA job pair:b12p, which now throws on an unfarmed (beam, slice) unless ALLOW_MISSING_SLICES=true; PbPb template
  fit throws without overlay_test_sample=true or TEMPLATE_FIT_OVERLAY_FULL_NORM_ACK=1.

2026-11-11 (session "mu4 efficiencies 1/pT twists", user D40/D41) PLAN: study only, in
plotting_codes/trig_effcy/alt_fit_study/fit_plot_mu4_alt_forms.cxx (new Kinds; nominal fitters/evaluators/products untouched; Step 3,
dR fits, closure NOT touched). Normalise u at the pivot, u = [(p0 + C)/(pT + C)]^a (u(p0) = 1 for every C, a: b, d keep their meaning and
[-1, 1] limits; same family as p0/(pT + C) up to a rescale of b, d). Forms: invpt2_shift (C), invpt2_shift_pow (C, a), agent: invpt2_pow (a only),
invpt3 (cubic in u = p0/pT). Same inputs / grouping / range [4, 60] / EX0 / D28 exclusion / multi-start (+ C, a starts). Outputs: fit files
..._fermi_<form>.root (study dirs), split plots mu4/alt_fit_fermi_<form>/, summary vs default per unit + counts table. Then docs + commit.

- D40 layout (user 2026-11-11): the live chain's plots live directly in plots/pp_trigger_efficiency/mc_based/{step1_sanity_check,
  step2_dr_binned_singles, step3_dr_correction, step3_dr_fit, step4_dr_correction_singles, closure} next to step1_singles/ (the
  mu4_interp_units_pair_pt_coarse/ level removed); DrCorrSample::out_base, run_dr_correction_fits.sh and run_mc_trigeff_closure.sh follow;
  archived alternatives would still write into their own subdirectory.
- FROZEN BACKUP for comparison with the finalized version (user 2026-11-11; extended fit form + fit only in every q*eta bin = other
  session's work): plots plots/pp_trigger_efficiency/backup_fermi_invpt2_7interp_coarse_20261111/ (mc_based/ + mu4/{pT_fitting,
  applied_eff, fit_over_data, fit_form_impact_metrics}; 344 PNGs, symlinks intact, README.txt); ROOT products
  pythia_fullsim_full_sample/mc_trig_eff/backup/fermi_invpt2_7interp_coarse_20261111/ (singles fits Tight/truth/Medium, Step-1/3/4 hists,
  dR fits + plateaus, closure, pair eff) and pp_2024/trg_effcy_pT_fitting_to_fermi_invpt2/backup_fermi_invpt2_7interp_coarse_20261111/
  (data fits + summaries). Copies, not moves: the live files stay in place until the finalized version overwrites them.
2026-11-11 D41 DONE (R14): 6 twist variants fitted (data + MC, 88 + 88 fits each), split plots + per-unit summaries; macro
alt_fit_study/fit_plot_mu4_alt_forms.cxx (Kinds Shift, ShiftPow, ShiftPowWide, Pow, Cubic, ExpU). Downstream untouched (D36 code,
Step 3, dR fits, closure as they were). No /review-plot (study plots, existing drawer). Awaiting USER: choice of form for D40.

2026-11-11 23:3x (user): closure COMPARISON current (0.1 q*eta, default form + 7 interp units, eps_dR = f) vs the PREVIOUS PRODUCTION (coarse q*eta,
erf x [1 + c ln(pT/4.5)] fit everywhere, eps_dR = f/C below dR = 1 and 1 above = what the 2026-10-13 pp24 crossx used; the low-pT stitch of
mu4_low_pt_interp_dr_fine_pt.md was never in production). Both with the crossx hybrid weight (single-value pair eff above 74.24 GeV), both samples,
pT + eta^pair + mass views, overlaid in top and ratio pads -> plots/.../mc_based/closure/3_paireta_bin/compr_coarse_qeta_postfit_plateau_corr/.
Old input: the production closure lacked the all-OS hybrid series (booked from 11-03) -> regenerated with commit 4383355b in a scratch worktree
(MCTRIGEFF_MU4_FIT_ONLY=1) on the archived inputs (backup/mu4_fit_only_20261031 dR fits + Step-3/4 + pair eff, coarse singles 09-10, coarse data
fit backup), product mc_trig_eff_coarse_q_eta_bin_obsolete/fit_only_prod_rerun_20261111/closure/mc_trig_eff_closure_pp24_full_nocorr_mu4fitonly.root:
all 35 shared histograms BIT-IDENTICAL to the 10-31 production closure, + the 3 all-OS hybrid hists. Selections differ by the MC forward exclusion
(old: q*eta < -2.0 & pT < 7; new D28) -> no-trigger denominators differ (new/old: outer eta^pair bins +19 %, next -4 %, 9-10.7 GeV -5 %; inclusive
signal 0.9975, all-OS 1.0005), so each closure ratio is to its OWN no-trigger reference and both references are drawn. Inclusive hybrid closure
signal new 0.9958 / old 0.9945; all-OS new 1.0002 / old 0.9983. New macro plot_mc_trig_eff_closure_compr_coarse_qeta.cxx; /review-plot.
Result (2026-11-11, /review-plot APPROVED it.1, .claude/logs/review-plot-20261111-233727-closure-compr-coarse-qeta.md): 7 PNGs in
mc_based/closure/3_paireta_bin/compr_coarse_qeta_postfit_plateau_corr/ (pT full + below-74.24 zoom, eta^pair, mass). Live closure product refilled with the
current code (38 hists identical to the frozen backup; only the stale "divided by C" provenance line corrected). Closure over 9-74.24 GeV per eta^pair
[current | previous], signal: -2.2..-2.0 0.961|0.995, -2..-1.5 1.001|1.001, -1.5..-1 0.988|0.974, -1..-0.5 1.002|0.979, |eta|<0.5 0.983|1.014,
0.5..1 1.008|0.991, 1..1.5 0.999|0.973, 1.5..2 1.001|0.999, 2..2.2 0.990|1.042; all-OS: 0.993|1.013, 1.002|1.003, 0.996|0.982, 1.002|0.983,
0.998|1.022, 1.001|0.987, 0.997|0.975, 1.004|1.002, 1.011|1.038. The eta^pair W of the previous procedure (+-4 %) is gone; open: signal -2.2..-2.0
at 0.961 (5 % low over 10-45 GeV). Above 74.24 GeV both identical (same eps^pair); all-OS 1.3-1.55 there = known D3 (hybrid doc).
2026-11-11 (user follow-up): data expu low-pT spikes diagnosed + fixed in study variants fermi_expu_wmin0p2 and
fermi_expu_wmin0p2_lmax15 (R15); D42 smoothness rule recorded; application-convention kinks listed for the user. Downstream untouched.

2026-11-12 (session "mu4 expu default + 9-eta dR", user tasks T1-T3) PLAN:
- T1 record D43-D46 (done above); fit-form comparison doc + analysis_overview + memory.
- T2 code: Mu4FineQEta.h default form -> expu (6 par, limits as D43; FitBestDefault = the study's ExpUWL start grid so the nominal
  refit is bit-identical to the study fit), DefaultFormName/PPDataFitDir follow (new data dir trg_effcy_pT_fitting_to_fermi_expu_wmin0p2_lmax15/,
  invpt2 dir kept); InterpUnits() empty (D45) and FormToken -> fit_only when the list is empty; form-text consumers (data fitter plots,
  plot_mc_trig_eff, split drawer, applied-eff plot); study macro twists start from a frozen copy of the invpt2 fits (alt form file
  ..._fermi_invpt2.root) so the D44 systematic stays reproducible. /review-analysis-code.
  Run: data fits Tight (0.1) + Medium (coarse); MC FitMCSinglesEffcy reco Tight + truth + Medium; check max|dF| vs study fits = 0;
  live chain run_mc_trigeff_mu4_stitch.sh (coarse, nocorr 3 |eta^pair|): Step 3/4, plateau, dR fits, pair eff, closure, plots;
  truth-binned chain; plots pT_fitting/applied_eff/fit_over_data; legacy comparison plot_mc_trig_eff_closure_compr_coarse_qeta.cxx.
- T3 nocorr_9eta: fit_dr_corrections (expo/polyu/interp x os/ss) + plot_dr_correction_fits + FillMCTrigEffClosure nocorr_9eta + closure
  plots; comparison 3 vs 9 (dR fits + closure, plot_mc_trig_eff_closure_compare.cxx or a new macro). /review-plot on result plots.
- Crossx NOT rerun (compiles against the new data fit file). Old products: frozen backup fermi_invpt2_7interp_coarse_20261111 covers them.

2026-11-12 T2 progress: code switched (Mu4FineQEta.h default form expu 6 par + FitBestDefault = study ExpUWL grid; InterpUnits EMPTY; FormToken
-> <form>_fit_only; data fitter mode pp_default -> pp_2024/trg_effcy_pT_fitting_to_fermi_expu_wmin0p2_lmax15/ (D34 dir kept); plot text;
study macro twists start from the frozen D34 fits (data D34 dir, MC backup/fermi_invpt2_7interp_coarse_20261111/)). Refits: data Tight 88 + Medium
coarse, MC reco 88 / truth 88 / Medium 20, all converged; nominal == study fit max|dF| = 0 (data and MC). At-limit: data Tight 76 lines, Medium 22
(d at +-1, lambda at 15 in 12/88 data and 11/88 MC); F > 1 (capped) in 2 MC reco + 3 truth fits; max |dlnF/dlnpT|(60) data 0.086.
/review-analysis-code APPROVED it.2 (.claude/logs/review-analysis-code-20261112-153302-mu4-expu-default-form.md). New macro
plotting_codes/trig_effcy/mc_based/plot_dr_fit_compr_3_vs_9_paireta.cxx (T3). Live chain run_mc_trigeff_mu4_stitch.sh started 15:33.
2026-11-12 T2/T3 DONE (R16): live 3-|eta^pair| chain rerun with the D43 form (fit only), nocorr_9eta dR fits + closure, truth-binned chain
(stage 8 now reads the live fit-only reco chain), legacy coarse-q*eta comparison, 3-vs-9 dR comparison (new macro), approach-comparison
closure plots, mu4 singles plots. /review-plot APPROVED it.4 (.claude/logs/review-plot-20261112-163846-mu4-expu-3v9-eta-dr.md); producer fixes
listed in R16. OPEN for the USER (Remaining Work): Step-3 fit acceptance (no goodness-of-fit test), 3-bin vs 9-bin grouping, forward signal
non-closure. Crossx NOT rerun.

2026-11-12 (user, D47) PLAN: (1) dr_correction_sample_cfg.h: DrCorrCrossxPolyPtBins(sign) -> DrCorrCrossxPolyCells(sign) = list of
(|eta^pair| group index on the 3-group fold, coarse pair-pT bins); os {3: 1-4, 1: 1-2}, ss {} -- indices, never retyped edges;
(2) DrCorrectionCrossxEvaluator: poly-primary test per (pT bin, fold group of the cell), mode argument (default DrCorrCrossxMode(); the
nocorr_9eta study maps each signed cell to its fold group; a 9-bin cell with neither primary nor interp -> labelled raw placeholder for the
STUDY only, crossx still throws); DrCorrCrossxPolyCellsText + applied demo follow; (3) plot_dr_fit_compr_3_vs_9_paireta.cxx -> crossx
evaluator for both modes, region-A PNGs only; (4) rerun 3-bin closure (crossx_hybrid series) + closure plots + legacy compr; /review-analysis-code,
/review-plot.
2026-11-12 D47 DONE: code (sample_cfg, DrCorrectionCrossxEvaluator, apply.h text, applied demo), 3-vs-9 dR comparison now the APPLIED
values (crossx evaluator, region A, 6 PNGs; region-B PNGs removed), 3-bin MC closure refilled (crossx_hybrid signal 0.9957 -> 0.9966,
all-OS 1.0003 -> 1.0001), closure / legacy / approach-comparison plots regenerated. Census 3-bin 12 expo / 6 poly / 0 interp; 9-bin
39 / 14 / 0 + 1 raw (study). The 9-bin closure (approach comparison) still uses the cascade (expo -> polyu -> interp -> raw), not the D47 routing.

2026-11-12 D47 plots: /review-plot APPROVED it.2 (.claude/logs/review-plot-*-d47-applied-dr-compr.md): plot A gets a header strip (sample, Tight,
opposite sign, pT range, eps_dR definition, both fit forms); crossx closure headers list the polynomial cells on their own line (no clipping);
legacy comparison states the 0.1-q*eta f routing. Code review APPROVED it.4 (review-analysis-code-*-crossx-poly-cells-d47.md).
2026-11-13 (user: "where are the below-74 GeV pair-pT and the pair-eta 3/9-bin comparisons?") -- they did not exist (approach_comparison/
had only full-range pT with the cascade + chi2). Done: PairTrigEffCrossxEvaluator::Load(..., dr_mode) (default = crossx grouping);
FillMCTrigEffClosure books the crossx_hybrid series also in nocorr_9eta (region A = the 9-bin APPLIED eps_dR, region B identical);
9-bin closure refilled; NEW plot_mc_trig_eff_closure_compr_3_vs_9_paireta.cxx -> plots/.../mc_based/closure/compr_3_vs_9_paireta_bin/
(pT < 74.24 GeV in 9 eta^pair panels; eta^pair and m views for 9-74.24 GeV + the 6 region-A cells; one shared no-trigger reference).
Region-A closure (applied, D47) [3-bin | 9-bin]: all-OS 0.9999 | 0.9993; signal 0.9966 | 0.9967; signal per eta^pair -2.2..-2.0 0.966|0.978,
-2..-1.5 1.002|1.001, -1.5..-1 0.988|0.995, -1..-0.5 1.004|0.996, |eta|<0.5 0.985|0.996, 0.5..1 1.009|0.998, 1..1.5 0.998|0.999, 1.5..2 1.002|0.999,
2..2.2 0.995|0.983. NOTE: D47's polynomial cells improved the 3-bin signal edge closure (-2.2..-2.0 0.944 -> 0.966, 2.0..2.2 0.972 -> 0.995,
cascade vs applied). Reviews pending.
2026-11-13 reviews: /review-analysis-code APPROVED it.2 (9-eta hybrid booked for Tight canonical cells only; closure plotters keep the
cascade at top level outside the crossx grouping; macro WP switch + registry); /review-plot APPROVED it.2. Self-closure caveat: per-cell
pulls (trigger-binomial errors only) chi2/n 259/108 (3-bin) vs 131/108 (9-bin); 3-bin |eta^pair| < 0.5 signal 0.9845 +- 0.0021; the 9-bin
edge (2.0,2.2) is worse (0.983 +- 0.008); finer cells absorb fluctuations of the same sample (not an independent preference).
The older approach_comparison/ (cascade routing, full pT range) coexists; USER: keep / move / delete.
2026-11-13 (user): the older cascade-based 3-vs-9 closure plots (plot_mc_trig_eff_closure_compare.cxx) moved from closure/approach_comparison/
(removed) to closure/compr_3_vs_9_paireta_bin/ with the applied-routing comparison (pipeline Stage-4 path follows); ratio y ranges are now
per panel per PNG in both macros (all-OS no longer shares the signal range; full-range macro: from points with ratio error < 0.05, clamp
[0.8,1.2], off-range count on the canvas). /review-plot APPROVED it.2.
2026-11-13 (user) the one region-A cell not on its intended form: 9-bin [52.2,74.2) x (2.0,2.2) -> raw measured bins (NOT interp).
Expo fit converged fine (chi2/ndf 9.4/12; A -0.358, lambda 0.141, p 8 at limit, C 1.143 +- 0.012) and is fit_ok = 1 at the fit stage;
the EVALUATOR rejects it by the runaway-baseline screen DrCorrBaselineConsistent (2026-09-10): C / measured plateau must be in [2/3, 1.5],
plateau = weighted mean of eps_dR at dR in [2.0, 3.5] (MCTrigEffPlateauWindow.h) = 0.546 +- 0.118 -> 2.09. Interp flat level 1.295 (= the
single-pair point at dR 0.475, 1.295 +- 1.295) -> 2.37, rejected too. Refit without the y = 0 point (dR 0.775, 0 +- 1): C 1.144, identical,
still rejected. The screen, not the fit, fails; the measured large-dR plateau (high-mass pairs at 52-74 GeV) is ~5 sigma below C.
Diagnosis plot: plots/.../mc_based/step3_dr_fit/compr_3_vs_9_paireta_bin/diagnosis/failed_fit_nocorr_9eta_pt6_eta9.png (macro
plotting_codes/trig_effcy/mc_based/diag_dr_cell_failed_fit.cxx). Study grouping only (the crossx 3-bin cells all pass).

2026-11-15 (session "pp step4 removal + 9-bin crossx", user items 1-4) PLAN:
1. D48: FillMCTrigEffHists + fit_dr_corrections throw on Step 4 for pp keys; plot_mc_trig_eff skips Step 4 for pp; drivers
   (run_mc_trigeff_mu4_stitch.sh, run_dr_correction_fits.sh, run_mc_trigeff_round7.sh, run_mc_trigeff_corrected.sh) drop pp Step 4;
   move pp Step-4 plots/products to *_step4_obsolete_20261115/.
2. D49: dr_correction_sample_cfg.h DrCorrBaselineConsistent(C, plat, plat_err) skip rule, all callers (dr_correction_apply.h fit +
   interp tiers, diag macro). Rerun: 9-bin dR fit plots, 3-vs-9 dR comparison, 9-bin closure (FillMCTrigEffClosure nocorr_9eta)
   + closure plots + 3-vs-9 closure comparison. 3-bin products unchanged (no cell's routing changes) -- verify by census.
   List other rejected OS cells < 74 GeV (scan: none in 3-bin; 9-bin only interp-tier rejections where expo is primary + accepted).
   No plot review (user).
3. D50: DrCorrCrossxMode() -> "nocorr_9eta" for pp, keep 3-bin reachable as the comparison; fix consumers that assumed crossx ==
   3-bin; live driver runs both groupings. Crossx compiles, NOT rerun. /review-analysis-code.
4. D51: label strings (plot_mc_trig_eff, plot_mc_trig_eff_corrected, plot_mu4_singles_qeta_split, plot_pp24_mu4_applied_eff,
   SingleMuEffcyPtTurnOnFitter, pbpb_mu4/{fit_pbpb_mu4_forms,plot_pbpb_mu4_mc_vs_data}, alt_fit_study impact metrics, diagnosis edge
   macro text) -> regenerate the result plots carrying them.
2026-11-15 DONE (D48-D51): code + reviews (/review-analysis-code APPROVED it.2, .claude/logs/review-analysis-code-20261115-230754-pp-step4-9eta-crossx.md:
it.1 CRITICAL applied-demo grouping, WARNINGs closure-driver layout + silent D49 bypass -> fixed). pp Step-4 products (20) + plots moved to
mc_trig_eff/backup/step4_obsolete_20261115/ and plots/pp_trigger_efficiency/step4_obsolete_20261115/. Live chain FIRST_STAGE=2
run_mc_trigeff_mu4_stitch.sh (both groupings + stage-8 comparisons) 23:0x-23:25, all artefacts validated. Results R17. Crossx NOT rerun.
Pb+Pb label regeneration done (810 PNGs, R17).
2026-11-23 (diagnosis, user; NO procedure change): why the OS Step-3 dR-fit baseline C >~ 1.1 at pair pT 25.8-74.2 GeV (coarse cells 3-5)
x |eta^pair| 2.0-2.2 (3-bin C 1.146/1.131/1.098; 9-bin (2.0,2.2) 1.147/1.306/1.143, (-2.2,-2.0) 1.091/1.093/1.097). Hypothesis (user): a
0.2-wide |eta^pair| cell with dR > 0.4 forces large |dphi| -> phi modularity of MS/toroid. Plan: new diagnosis macro
plotting_codes/trig_effcy/mc_based/diag_pair_eta_fwd_plateau.cxx (includes FillMCTrigEffHists.cxx: same selection, eps_MC evaluator,
weights, errors; self-check vs the live step3 OS 3D, throws on mismatch), pp_full Tight OS, dR < 1 (fit range): |deta| vs |dphi|,
|eta^pair| vs phi^pair, |dphi| vs dR + profile, eps_pair/(eps1 eps2) vs |deta| and vs |dphi|. Output
plots/pp_trigger_efficiency/mc_based/step3_dr_fit/pair_eta_2_2.2_plateau_diagnosis/ (diagnosis: no /review-plot).
2026-11-23 DONE (diagnosis). diag_pair_eta_fwd_plateau.cxx run (pp_full Tight OS, eps form fermi_expu_wmin0p2_lmax15_fit_only, 0 floor
firings); self-check vs mc_trig_eff_hists_pp24_full_step3.root OS zoom 3D: max rel diff 1.4e-15 (exact reproduction of Step 3). 4 PNGs +
diag_hists.root in .../step3_dr_fit/pair_eta_2_2.2_plateau_diagnosis/. Observations: (1) the ratio rises from ~0.75-0.8 to ~1.1-1.17 vs
|deta| AND vs |dphi| alike (threshold ~0.2-0.3 in both); not specific to large |dphi|. (2) |deta| reaches 0.8 in the cell; <|dphi|>(dR) ~
0.8-0.85 dR, so dphi dominates on average but does not exclusively make the large-dR pairs. (3) above 36.7 GeV the dR > 0.4 region holds
only a few dozen weighted entries; at 52-74 GeV the ratio is already ~1.1 from |dphi| ~ 0.17. (4) no phi^pair structure visible at this
statistics. Phi-modularity hypothesis neither confirmed nor excluded; a direct test = ratio vs single-muon phi folded on the MS sector
period (not made, offered to the user).
