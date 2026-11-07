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

## Remaining Work
- Stale files under live names: `*_nocorr_9eta` closures (coarse q·η, 10-15), `closure/..._nocorr_mu4fitonly.root` (10-31), Step-4 fits (10-15). `plots/.../mu4/{no_corr,tag_gap_study}` are coarse-era and also in `mu4_coarse_q_eta_bin_obsolete/`: USER to decide on removal.
- **FUTURE, NOT NOW (user 2026-11-06): the pp24 Medium WP and the Pb+Pb HIJING overlay results must be rerun with the fine q·η binning.
  For Pb+Pb also re-evaluate the statistics in the (pT, q·η) bins first.** (User wrote "PP24 median", read as Medium WP.)

## Latest Stage
2026-11-06: all deliverables done, reviews closed (`.claude/logs/review-{analysis-code,plot}-*-mu4-fine-q-eta.md`). Awaiting the user: choice of chain, R3 mismodelling, forward plateaus, stale-file list. Crossx not rerun.
