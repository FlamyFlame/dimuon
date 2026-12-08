# Plot Review Log
**Task**: Review the D29 regenerated HIJING overlay FULL TRIGGER-efficiency plot set (weight tag frozen20261125_sumkde_full; reco chain not updated). See pbpb_overlay_full_efficiencies.md R15.
**Log file**: review-plot-20261207-204402-d29-overlay-trig-replot.md
**Started**: 2026-12-07T20:44:02-05:00
**Status**: ESCALATED at iteration 1 (items need user judgment)
**Iterations completed**: 1
**Max iterations**: 5

## Iteration 1
**Reviewer verdict**: FAIL
**Issues found**: 9 (1 CRITICAL, 2 WARNING, 6 INFO)
**Details** (condensed from the reviewer's report):
1. CRITICAL [PROVENANCE] `pbpb24_full_centrality_dependence/` (32 PNG): plot_pbpb_dr_fit_centrality_shapes.cxx (mode "nocorr") reads the RETIRED 3-|η| `_os_nocorr` fits (2026-11-16), not the applied D18 `_nocorr_2eta`. Fresh timestamps, stale content. Already a pending user question (pbpb_overlay_full_efficiencies.md Remaining Work, D27 item 4). Fix: user decision to switch to nocorr_2eta, or retire the set.
2. WARNING [PHYSICS-RESULTS C2] Step-4 polyu_enh_rp05 20–80 % barrel 36.7–52.2 GeV cell (f_step4_pt5_eta1): rejected before D29 (χ²/ndf 9.5 → ε_ΔR = 1). Accepted after D29 (A = 0.118, C = 0.899, χ²/ndf 3.86); the plateau rests on the single ΔR = 0.4 point. The ΔR 0.6/0.85 points sit 2.4–2.7σ above. Barrel closure in that pT bin, optA_nom: 1.030–1.037 for 20–80 %. The overshoot was pre-existing and is smaller after D29 (proxy 1.064 → 1.037). → user: fit-acceptance rule.
3. WARNING [LABEL] step1_single_mu4/mc_vs_data/step1_eff_pt.png: the charge (μ±) was clipped off the overlay headline.
4–9. INFO: pre-existing cropped Step-3 header; MC-vs-Run 2 / MC-vs-data centrality gap (pre-existing, documented); D21 header text (user convention); invpt2 form-file rewrite (deterministic); parameters at limit (D43/D46 open); 0–50 % closure moves ≤ 8e-4 through the merged ΔR units (expected, R15).
**Numerical verification**: all executor numbers MATCH (10 closure values for k = 5, k = 0 / k = 3 old → new, form-study counts incl. shift_pow 36 = status −99 with npts 7).

### Amendment (iteration 1)
- #3 FIXED: plot_mc_trig_eff.cxx Step-1 pT headline is wrapped onto 2 lines (DrawHeadlineWrapped, 0.036) when it exceeds the 0.030-floor width. Reran plot_mc_trig_eff("overlay", true, 24, k) for k = 0..5 (rc 0). Checked 50–80 % visually: μ+ / μ− are now visible.
- #1, #2 NOT changed: both are user decisions (retire/switch the centrality-shape set; fit-acceptance rule for one-point-baseline cells). Escalated.

**Unresolved issues**:
- #1: centrality-shape set reads the retired 3-|η| fits. Pending user decision (D27 item 4).
- #2: one-point-plateau ΔR cell accepted in 20–80 % barrel 36.7–52.2 GeV Step 4 rp05, with a +3 % barrel closure overshoot (pre-existing, reduced by D29).
**Recommended action**: user decides #1 (switch to nocorr_2eta + rerun, or retire) and #2 (a minimum-precision / large-ΔR consistency rule for C, or reject the cell).
