# pp24 reco efficiency: data-driven truth η^pair reweighting of the MC (procedure design)

**Created:** 2026-11-23 · **Mode:** Implementation · Session "reweight pp reco effcy".
Parents: `pair_eta_w_shape_reco_eff_closure.md` (F4/F8: split closure, data-like prior), `pair_reco_eff_bin_by_bin_reco_binned.md` (§3c–d),
`pair_reco_eff_fine_low_pt_interp.md` (current ε pT axis), `mu4_fine_q_eta_no_dr_scale.md` (current pp trigger procedure, D43–D51).

## Objective
User 2026-11-23: the split closure with the data-like prior (F4/F8) shows that the data and Pythia have different η^pair shapes
inside each coarse η^pair cell, so an ε^reco built from coarse η^pair cells with the MC prior is biased when applied to data.
Decision: reweight the MC **while deriving** ε^reco (num and den), not only in the closure. THIS DOC = finalize the reweighting
procedure on pp24 (data target with the CURRENT trigger correction, min-statistics rule, smoothing, plots before/after
smoothing with the weight in the ratio panel). **Do NOT re-derive pp ε^reco until the user approves the procedure.** Pb+Pb: future.

## Physics Procedure (AUTHORITATIVE)
### 1. Motivation
ε^reco_j = N[R_j]/N[T_j] in a cell j averages ε(η^pair) over the cell with the MC truth η^pair shape inside it. Inside the gap cells ε
changes by ×2 (F8), so a data/MC shape difference inside a cell biases ε_j by up to ~6 % (F4/F8). Reweighting the MC truth η^pair
shape to the data shape makes the within-cell average the data one.
### 2. Top-level equation
ε^reco_j = Σ_{R_j} w(pT^t, η^t) · weight · SF1SF2 / Σ_{T_j} w(pT^t, η^t) · weight        (both sums in TRUTH coords of w)
w(pT^t, η^t) = N_g · S_g(|η^t|), where g = coarse truth pair-pT group of pT^t, S_g = the SMOOTHED data/MC ratio of the reco-level
η^pair distributions, N_g = normalization with Σ_{T∈g} w·weight = Σ_{T∈g} weight (the pT spectrum is not changed).
### 3. Steps
(a) **Data target** D_g(η): pp24 2mu4 data, crossx selection (OS, Tight, signal window, pair pT, gap cuts on both muons,
    |η^pair| < 2.2), weight × lumi × **w_trig** = the crossx's own `AddPairEfficiencyWeightColumns` hybrid weight with the CURRENT
    pp procedure (region A: ε_1 ε_2 ε_ΔR, 0.1 q·η single-muon fits, D43 form, fit only D45, ε_ΔR = f (no 1/C), 9 signed η^pair
    cells D50, D49 screen skip, D47 polynomial cells; region B ≥ 74.24 GeV: single-value pair ε × SF1SF2). Reco η^pair on the 0.1
    axis `pair_eta_measured_bins`. No reco-efficiency weight.
(b) **MC reference** M_g(η): pp24 Pythia fullsim FULL, the RECO-SEEDED ntuple-processing output (`..._reco_seeded_full.root`,
    `muon_pair_tree_sign2` = reco OS), ALL reco OS pairs passing the SAME crossx reco selection (= template-fit `reco_sel`), incl.
    unmatched / out-of-T pairs (USER 2026-11-23: like-for-like with data), weight × SF1SF2 with **SF_2024** (`Utilities/MuonRecoSFMap.h`,
    USER 2026-11-23; working assumption F15). No trigger (data is trigger-corrected).
(c) **pT groups**: canonical `pair_pt_coarse_bins`, bins ≥ index 4 merged (> 36.7 GeV one group, user), RECO pair pT for (a)/(b),
    TRUTH pair pT when w is applied.
(d) **Shapes**: D_g and M_g each normalized to unit area per group; r_g(η) = D_g/M_g; σ_r/r = sqrt(1/N_eff^D + 1/N_eff^M),
    N_eff = (Σw)²/Σw².
(e) **Min statistics** and (f) **smoothing**: see Design Decisions (PROPOSALS, awaiting the user).
(g) **Application** (after approval, not now): w evaluated per pair at the pair's truth pT group and truth η^pair, in num AND den.
### 4. Negative constraints
- Do NOT rerun ε^reco / crossx / R_AA in this doc's current stage. Pb+Pb untouched.
- The MC reference is RECO level (compared to reco-level data); w is applied in TRUTH coordinates. Never compare data to MC truth.
- No reco-efficiency weight in the data target (it is what is being re-derived).
- Never set w = 1 in a low-statistics bin (creates a step); never re-invent the pT/η^pair axes (read from ParamsSet / CommonEffcyConfig).

## Design Decisions
- D1 (USER 2026-11-23) MC reference carries SF1SF2 with SF_2024 (otherwise the SF η-shape leaks into w and is double-counted with ε^{reco,SF}).
  Consequence: the re-derived ε^{reco,SF} should also use SF_2024 (crossx still uses stored SF_2022 — to align at re-derivation).
- D2 (USER 2026-11-23) MC reference = all reco OS pairs passing the crossx reco selection (reco-seeded ntuple), not the D7 numerator.
- D3 (agent) data target refilled into a NEW file (`pair_eta_reweight/`), the 10-13 smoothness file stays for F4/F8 provenance.
- D4 (PROPOSAL, agent 2026-11-23, awaiting user) MIN STATISTICS: fold ±η^pair (pp symmetry), then merge adjacent folded 0.1 bins
  from |η^pair| = 0 outward until σ_r/r ≤ 5 % (≈ N_eff^data ≥ 400); edge remainder merged into the last group; never drop / never w = 1.
  Why 5 %: below 36.7 GeV it merges almost nothing (22/22, 22/22, 21/22, 19/22 points) and the smoothed w moves ≤ 0.6 % for 3–20 %;
  above 36.7 GeV 5 % gives 8 points for 3 parameters; 3 % leaves too few (S changes by 23 %), 10–20 % differ by ≤ 3 %.
- D5 (PROPOSAL, agent 2026-11-23, awaiting user) SMOOTHING: ln w = a0 + a1 η² + a2 η⁴ (EVEN in η^pair = pp symmetry), χ² fit (EX0) to the
  merged folded points, SAME order (η⁴) in every pT group; w applied as a continuous function of |truth η^pair| (no fine-bin lookup).
  Rejected: per-group F-test order (χ²/ndf 3–9 from narrow detector-scale structure breaks the F-test; picks η² / η⁴ alternately in pT);
  η⁶ (unstable at the edge: w(2.2) = 0.58 above 36.7 GeV).

## Implementation Plan
1. Data target filler `plotting_codes/reco_effcy/reco_binned/fill_pp24_data_pair_eta_reweight_target.C` (subclass of
   RDFBasedHistFillingPP, crossx selection + w_trig exactly; per §3a). Review: /review-analysis-code (§3a, §4).
2. MC reference filler `fill_pp24_fullsim_pair_eta_reweight_ref.C` (reco-seeded, §3b; + truth T fine η per truth pT group from the
   truth-seeded ntuple for N_g). Variants booked for diagnosis: SF_2024 (nominal), stored SF_2022, no SF. Review: /review-analysis-code.
3. Weight builder + plots `build_pp24_pair_eta_reweight.cxx`: §3c–f, min-stat + smoothing study, 2 ratio-plot PNGs (before / after
   smoothing), weights ROOT file. Plots = inputs to a correction → /review-plot.
4. Report the proposal to the user; STOP (no ε re-derivation).

- D6 (USER 2026-11-23, round 2) SUPERSEDES D4/D5: (i) the narrow data/MC structures at η^pair ≈ 0, ±1 (detector gaps) are
  PHYSICAL and must be PRESERVED → the even η⁴ fit is rejected; (ii) merging outward from |η| = 0 must not wash out the η = 0
  structure; (iii) no ±η fold — measured: data mirror χ²/ndf 57/22 (9–12.8 GeV), 35/22 (12.8–18.2), MC reco 19/22, 26/22 → data
  NOT mirror-symmetric at low pT.
- D7 (PROPOSAL v2, agent 2026-11-23, awaiting user) signed η^pair; bins classified by the MC acceptance shape A = M/T (reco ref
  over truth T per fine bin, ÷ its 75th percentile): GAP if A < 0.8 (crack, barrel/endcap transition, forward edge bin), else
  PLATEAU; contiguous bins of one class = a region. Min-stat: σ_r/r ≤ 10 %, merging only INSIDE a region (worst bin with its
  lower-stat neighbour). GAP regions: w = merged raw ratio (NOT smoothed). PLATEAU regions: pol0 or pol1 in η^pair (lowest order
  with fit p > 0.05; capped at pol1 — pol2/3 chased single points above 25.8 GeV). Discontinuities at region edges allowed.
  w stored per fine bin (h_weight_g<k>) + TF1 per plateau.

- D8 (USER 2026-11-23, round 3) plateau BREAKPOINTS: adjacent merged plateau points with |Δr| > 2.5σ (σ = quadrature sum) are
  real structure → the plateau is split there and each piece smoothed separately (pol0/pol1; a 1-point piece = its ratio).

## Progress Log
(append-only)
- 2026-11-23 step 1 DONE: `fill_pp24_data_pair_eta_reweight_target.C` → `dimuon_data/pp_2024/pair_eta_reweight/pair_eta_reweight_target_pp24_2mu4.root`
  (509 919 pairs; evaluator census: region A 99.97 %, B 157 pairs; ε_ΔR nocorr_9eta 40 expo / 14 polyu cells; D49 1 cell; singles
  fermi_expu_wmin0p2_lmax15_fit_only). Gap cut in ParamsSet today: q·η windows [−1.25,−1.05], [−0.10,0.06], [2.2,2.4].
- 2026-11-23 step 2 DONE: `fill_pp24_fullsim_pair_eta_reweight_ref.C` → `pythia_fullsim_full_sample/reco_eff/pair_eta_reweight/
  pair_eta_reweight_ref_pp24_full_tightWP.root` (547 444 reco-seeded OS pairs; 883 482 truth-seeded inT pairs).
- 2026-11-23 step 3 DONE (proposal): `build_pp24_pair_eta_reweight.cxx(tight, order=2)` → `.../reco_eff/pair_eta_reweight/
  pair_eta_reweight_weights_pp24_full_tightWP.root` (TF1 f_weight_g<k>(|η|), h_raw_weight_g<k>), plots + report
  `pythia_fullsim_full_sample/plots/pp24_reco_effcy_plots/tight/signal_region/all_os/reco_binned/pair_eta_reweight/
  pair_eta_reweight_{before,after}_smoothing_tightWP.png`, `pair_eta_reweight_report_tightWP.txt`; F-test comparison `_ftest`.
  ε impact = scratch diagnostic `eps_impact.C` (session scratchpad; not a product). Reviews (/review-analysis-code, /review-plot)
  DEFERRED until the user fixes the procedure (the plots will change with the decisions).
## Results & Observations
- R6 (D8, 2.5σ breakpoints) 3 / 2 / 3 / 3 / 0 breakpoints per pT group (11 total; ≈110 adjacent plateau pairs, expected false
  ≈ 1.4 at p = 0.0124). Captured: 9–12.8 GeV η ≈ −0.5 step (0.937 → 1.010, 2.6σ), +0.3/+0.4 and +0.7 steps; 25.8–36.7 GeV
  [−2.2,−2.1) 0.797 vs 1.040 (2.8σ) and [−1.0,−0.9) 0.928 vs 1.126 (2.6σ), +0.2 bin 1.171. NOT captured: 12.8–18.2 GeV η ≈ −0.55
  single low point 0.918 (2.2σ / 1.8σ to its neighbours; plateau [−0.9,−0.3) pol1 still χ²/ndf 12.8/4); 25.8–36.7 GeV [−2.0,−1.9)
  0.840 vs 1.040 at 2.50σ (just below). No adjacent plateau pair exceeds 3σ.
- R4 (v2, D7) classification A/A_75%: plateaus 0.82–1.09; gap bins 0.03–0.67 (crack, transition), forward edge bin 2.1–2.2
  0.72–0.85 (gap at every pT group except 25.8–36.7 GeV, where it is plateau). Merged points 44/44, 44, 44, 40, 29 per group.
  Plateau linear fits at 9–18 GeV in the barrel plateaus are poor (χ²/ndf 15.8/4, 12.8/4, 15.6/4): ±4–6 % bin-to-bin scatter at
  2 % errors, i.e. residual fine structure also inside the plateaus (not kept by pol≤1). Gap region at 36.7–150 GeV central
  [−0.2,0.1) merged to one point (σ 9 %); [−2.2,−2.1) fails min-stat as a whole (σ 12 %, kept).
- R5 (v2) ε IMPACT (diagnostic scratch `eps_impact_v2.C`, m-integrated coarse cells, ε_w/ε_1): central cell [−0.5,0.5] 0.983 /
  0.966 / 0.962 (9–12.8 / 12.8–18.2 / 18.2–25.8 GeV), ≈1.00 above; [±1.5,±1] 0.979–0.996; edge cells +0.3…+1.4 % (to +4 % at
  105–150 GeV); others ≤ 0.2 %. Same size as the F4/F8 data-like-prior effect — the gap structure is what drives ε.
- R1 RAW data/MC ratio (σ_r/r ≤ 5 % merged) is dominated by NARROW, SYMMETRIC, detector-located structure, not a broad shape:
  |η^pair| < 0.1: 1.17/1.18 (9–18 GeV); 1.0–1.1: 1.13/1.14; 1.2–1.3: 0.94; 2.1–2.2: 0.87/0.86/0.88 (9–26 GeV), 0.84 at 1.8–2.2
  (> 36.7 GeV). χ²/ndf vs any smooth even function 162/19, 150/19, 60/18, 46/16 (≤ 36.7 GeV), 3.3/5 above. The forward deficit
  matches the known 4–9 % low MC trigger closure at |η^pair| > 2, 9–37 GeV (`mu4_fine_q_eta_no_dr_scale.md` R16, OPEN) → likely
  trigger, not truth shape. Odd part (r(+η) vs r(−η)): χ²/ndf 34/22, 25/22, 15/21, 14/19, 12/8 — symmetric within ~stat.
- R2 SMOOTH w (η⁴, all groups) at |η^pair| = 0 / 0.5 / 1 / 1.5 / 2 / 2.2: 9–12.8: 0.998 1.004 1.015 1.011 0.959 0.917;
  12.8–18.2: 0.978 0.991 1.021 1.030 0.959 0.895; 18.2–25.8: 0.983 0.995 1.021 1.026 0.954 0.891; 25.8–36.7: 1.004 1.011 1.022 1.007
  0.918 0.854; 36.7–150: 1.004 1.018 1.041 1.010 0.840 0.726. N_g = 0.996–1.002.
- R3 ε IMPACT (diagnostic, m-integrated coarse cells, D7 num, ε_w/ε_1): smooth η⁴: |Δ| ≤ 0.4 % below 36.7 GeV, ≤ 1.5 % at 36.7–74 GeV
  (edge cells), ≤ 3 % at 105–150 GeV. RAW merged w: up to 3.1 % (central cell 12.8–18 GeV 0.969; [−1.5,−1] 25.8–36.7 GeV 0.973).
  ⇒ the narrow structures, not a smooth shape difference, carry most of a raw-weight effect on ε. NOTE vs F4/F8 (old prior: no SF,
  D7 MC population, old trigger, raw fine weights): central cell up to 5.8 % there.
## Remaining Work
- User approval of D4/D5. Then: /review-analysis-code (3 macros) + /review-plot; then (after user approval): re-derive pp ε^reco with w (num + den), SF_2024; closure; crossx.

## Latest Stage
2026-11-23 round 3: D8 (2.5σ breakpoints) implemented, plots regenerated (R6); AWAITING user.
2026-11-23 round 2: v2 (D6/D7) built, plots regenerated (same paths), R4/R5; AWAITING user. v1 (fold + η⁴) superseded (in git 4b2be45).
2026-11-23: steps 1–3 DONE (proposal D4/D5, R1–R3); step 4 = reported to the user, AWAITING approval / decisions (forward-edge
treatment vs R16 trigger non-closure; order; pT dependence). No ε re-derivation.
