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

## Remaining Work
- Stale files under live names: `*_nocorr_9eta` closures (coarse q·η, 10-15), `closure/..._nocorr_mu4fitonly.root` (10-31), Step-4 fits (10-15). `plots/.../mu4/{no_corr,tag_gap_study}` are coarse-era and also in `mu4_coarse_q_eta_bin_obsolete/`: USER to decide on removal.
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
