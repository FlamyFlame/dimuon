# pp24 reco efficiency: data-driven truth η^pair reweighting of the MC (procedure design)

**Created:** 2026-11-23 · **Mode:** Implementation · Session "reweight pp reco effcy".
Parents: `pair_eta_w_shape_reco_eff_closure.md` (F4/F8: split closure, data-like prior), `pair_reco_eff_bin_by_bin_reco_binned.md` (§3c–d),
`pair_reco_eff_fine_low_pt_interp.md` (current ε pT axis), `mu4_fine_q_eta_no_dr_scale.md` (current pp trigger procedure, D43–D51).

## Decision 2026-12-16 (USER, final): NO η^pair reweighting of the reco efficiency
We do not reweight the η^pair distribution for the reconstruction efficiencies, neither for pp nor for Pb+Pb.
- Data and MC η^pair distributions do differ systematically in the gap areas, but muons in these areas are already cut
  away, so the difference does not affect the analysis.
- Outside the gap areas (the η^pair regions we study) there is no systematic difference, only statistical
  fluctuations. A reweighting factor derived from them would carry the fluctuations into the analysis.

Consequences: the unsuffixed (no-reweighting) ε^{reco,SF} and crossx are nominal for good; this supersedes
`pp_crossx_propagation_202611.md` D2's "will likely change to a reweighted version". `rw_smooth` / `rw_interp` /
`rw_pspline` stay as studies; no code or output changes. The Physics Procedure below describes those studies, not the
nominal. D11 (migration-in in the numerator) is unaffected. Open items on choosing / refining a weight (R7b, R9, R10)
are moot. **KEPT (user 2026-12-16):** the within-cell η^pair shape systematic (`pair_reco_eff_bin_by_bin_reco_binned.md`
§3d, also in the IntNote); its reweighting only estimates the uncertainty and does not correct the nominal.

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
### 2. Top-level equation (approved 2026-11-23, D6–D13)
ε^reco_j = Σ_{R_j} w · weight / Σ_{T_j} w · weight, with
- T_j = truth OS pair in the truth signal region, TRUTH (pT, η^pair, m) in cell j;
- R_j = both muons reco-matched + WP + reco signal selection incl. gap cuts, RECO kinematics in cell j, truth ANYWHERE
  (incl. out-of-T migration-in; D11 reverts D7 — the 1/ε weight corrects the migration-in);
- w = w(pT^t, η^t) = N_g · S_g(η^t), g = truth pair-pT group (pair_pt_coarse_bins, bins ≥ 4 merged), η^t = SIGNED truth η^pair
  (no ±η fold, D6), N_g from Σ_{T∈g} w·weight = Σ_{T∈g} weight; truth outside the grid clamped to the nearest group / edge (D10).
- pT axis pair_pt_reco_effcy_bins + ln-pT interpolation (nodes = R-weighted mean ln reco pT, R = the D11 population).
### 3. Steps
(a) **Data target** D_g(η): pp24 2mu4 data, crossx selection, weight × lumi × w_trig (the crossx's own hybrid trigger weight, current
    procedure D43–D51), reco η^pair on the 0.1 axis `pair_eta_measured_bins`, no reco-efficiency weight.
(b) **MC reference** M_g(η): reco-seeded ntuple-processing output, all reco OS pairs passing the same reco selection, weight × SF1SF2
    (SF_2024, D1/D2). No trigger.
(c) **Ratio** r_g = D_g/M_g (unit area each), σ_r/r = sqrt(1/N_eff^D + 1/N_eff^M).
(d) **Classes**: MC acceptance A = M_g/T_g per 0.1 bin ÷ its 75th percentile; GAP bin if A < 0.8, else PLATEAU; contiguous = region.
(e) **Min statistics**: merge inside a region only, until σ_r/r ≤ 10 % (never across a region boundary, never w = 1).
(f) **Weight versions**: rw_smooth — gap bins = merged raw ratio (unsmoothed, the narrow structure is physical, D6); plateaus split at
    adjacent merged points > 2σ apart (D8/D9), each piece pol0/pol1 (lowest order with p > 0.05). rw_interp — groups with upper
    edge ≤ 25.85 GeV: linear interpolation of the raw merged points in η^pair (constant beyond the end points); above: rw_smooth (D10).
    Stored in the `Utilities/PairEtaReweightEvaluator.h` format; the Tight-derived weight is used for both WPs (no Medium weight).
(g) **Application**: w at the pair's truth pT group and truth η^pair, in EVERY leg (T, R, TR, M, nodes) of the ε derivation.
(h) **Closures** (D13): strict (ε and closure on the same full sample) and split (ε from half 0, closure on half 1); prior nom = no
    weights anywhere, prior rw = the version's w in ε numerator, denominator and the closure sample.
### 4. Negative constraints
- The SF-corrected crossx product ε^{reco,SF} is NOT rebuilt here (D12): crossx propagation step.
- Pb+Pb: D11 in code only, no rerun; no Pb+Pb reweighting until its trigger-efficiency procedure is final.
- Never compare data to MC truth; never set w = 1 in a low-statistics bin; never fold ±η^pair; never re-invent the pT / η^pair axes.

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

- D9 (USER 2026-11-23, round 4) breakpoint threshold 2.5σ → 2.0σ; before-smoothing plot dropped (the after plot carries the raw points).
- D10 (USER 2026-11-23) procedure APPROVED for the pp ε^reco re-derivation, in TWO weight versions: `rw_smooth` = the D7/D8/D9 weight
  (gap bins raw, plateaus pol≤1 with 2σ breakpoints) in every pT group; `rw_interp` = 9–25.8 GeV: LINEAR INTERPOLATION in η^pair of
  the raw (min-stat merged) data/MC points between their centres (constant beyond the outermost centres), > 25.8 GeV: rw_smooth.
  Weight at the pair's TRUTH pT group / truth η^pair; truth outside the grid (pT < 9 / > 150, |η| > 2.2) CLAMPED to the nearest group /
  edge (user). No-reweighting results BACKED UP (not overwritten) for the comparison.
- D11 (USER 2026-11-23) **D7 REVERTED** (pp AND Pb+Pb full overlay, coarse AND fine+interp procedures): ε^reco numerator =
  N[R^all_j] = reco cell j ∧ reco signal selection ∧ truth-matched, truth ANYWHERE (incl. out-of-T feed-in) — the 1/ε weight
  corrects the migration-in. Reason (user): migration-in pairs have a signal-like shape, a template fit cannot separate them.
  Pb+Pb: code + docs only, NO rerun (its reweighting waits for the Pb+Pb trigger-efficiency procedure).
- D12 (USER 2026-11-23) ε^{reco,SF} (crossx) product NOT rebuilt now: moved to fine pT / reweighting / migration-in, and its SF period
  chosen, at the crossx propagation.
- D13 (USER 2026-11-23) closures = STRICT (full sample, reweighted) + SPLIT (half A ε, half B, both reweighted) only; the old
  split-nominal / split-reweighted / comparison / procedures closure sets retired (cleanup).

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
- 2026-11-23 round 4 DONE (steps 1–6 of the plan):
  (1) `build_pp24_pair_eta_reweight.cxx`: 2σ breakpoints (5/4/4/7/1 per group), before-plot dropped, writes BOTH versions in the
      format of NEW `Utilities/PairEtaReweightEvaluator.h` (`reco_eff/pair_eta_reweight/pair_eta_reweight_weights_pp24_full_tightWP_{rw_smooth,rw_interp}.root`;
      per group "bin_linear" p0/p1 per fine bin or "graph" points; N_g included); plots read back through the evaluator
      `.../reco_binned/pair_eta_reweight/pair_eta_reweight_tightWP_{rw_smooth,rw_interp}.png`. N_g smooth 0.9919/0.9891/0.9897/0.9973/1.0086.
  (2) Backup: `reco_eff/backup/norw_d7_20261123/` (migration, MC-only product, 4 closure ROOT files) + plots
      `plots/pp24_reco_effcy_plots/backup_norw_d7_20261123/{tight,medium}/signal_region/all_os/{reco_binned,bin_migration}/`.
  (3) D11 code: `reco_binned_cells.h` (N[R] = R^all, N[F] = info), evaluator Value() marker, builder (nodes h_cell_minv_Rlnpt,
      reweight TNamed check, RDF re-closure only unweighted), migration filler (w_ana, Rlnpt, reweight TNamed), sample cfg (env
      PAIR_RECO_EFF_RW, pp_full only: product suffix + plots all_os/<version>/), overlay closure filler inR, plotter texts.
  (4)/(5) pp reruns (Tight + Medium plots): no-rw D11 `pair_reco_eff_reco_binned_pp24_full.root` (overwrites the D7 one), `_rw_smooth`,
      `_rw_interp` (+ migration files). Inclusive Tight ε: D7 0.58410 → D11 0.59194 (out-of-T 1.325 % of R) → rw_smooth 0.58647 /
      rw_interp 0.58650. RDF-leg closure exact (no-rw). Clamped truth: pT 242, |η| 65 of 890 603 evaluations.
  (6) Closures (`fill_pp24_fullsim_reco_eff_split_closure.C`, now prior nom = no weights anywhere, prior rw = weights in ε num/den
      AND the closure sample; arg rw_version): `reco_eff/closure/..._ptfine_{rw_smooth,rw_interp}.root` (split) and
      `..._strict_same_sample_ptfine_*` ; plots `.../reco_binned/closure/{rw_smooth,rw_interp,norw}/{strict,split}/(procedures/)`.
      Old closure plot sets + 4 old ROOT files deleted after backup (user: cleanup).
  Reviews: pending at the time of writing (see Latest Stage).

- 2026-12-09 KDE STUDY K1–K3 DONE (study only; applied weights / ε untouched):
  (K1) opt-in `kde_tree` arg in `fill_pp24_data_pair_eta_reweight_target.C` / `fill_pp24_fullsim_pair_eta_reweight_ref.C` → per-pair
      TTree `kde_pairs` (pair_eta, pair_pt, w) in DISTINCT files `dimuon_data/pp_2024/pair_eta_reweight/pair_eta_reweight_target_pp24_2mu4_kde.root`
      (509 919 pairs) and `.../reco_eff/pair_eta_reweight/pair_eta_reweight_ref_pp24_full_tightWP_kde.root` (1 152 142 pairs);
      tree sums = histogram sums per group (checked in the macro, 1e-6). Refill vs the 12-01 nominal inputs: MC identical (≤ 2e-15);
      data trigger-corrected target ≤ 1.3 % per 0.1 bin below 74 GeV, but 74–106 / 106–150 GeV integrals +4.4 % / +10.3 % (12-03 D11
      final pp ε_ΔR cascade) ⇒ the APPLIED 12-01 weights of the 36.7–150 GeV group are on a stale target (Remaining Work).
  (K2) `plotting_codes/reco_effcy/reco_binned/study_pp24_pair_eta_reweight_kde.cxx(tight, bw, adaptive)` (includes the builder; rebuilds
      rw_smooth / rw_interp from the same refill). Plots + reports: /usatlas/u/yuhanguo/usatlasdata/pythia_fullsim_full_sample/plots/pp24_reco_effcy_plots/tight/signal_region/all_os/reco_binned/pair_eta_reweight/
      `pair_eta_reweight_kde_compare_tightWP_lscv_minstat.png` (NOMINAL KDE) and `..._silverman.png` (reference), each + `_report.txt`.
      (A "region-restricted" KDE variant was tried and dropped: still dilutes the crack, 1.16 → 1.10.)
  Reviews (/review-analysis-code fillers + macro, /review-plot) DEFERRED as for the 11-23 proposal plots: until the user decides
  whether KDE enters the procedure.
- 2026-12-10 P-SPLINE STUDY P1–P2 DONE (study only): `study_pp24_pair_eta_reweight_pspline.cxx(tight, bin_average)` → NEW
  `.../reco_binned/pair_eta_reweight/pair_eta_reweight_pspline_compare_tightWP.png` + `_report.txt` (legend "piecewise smooth" /
  "interpolation" / "P-spline"). Design iterations: (i) MC-weighted bin-average model REJECTED (w < 0 in the crack: f unconstrained
  where the reco MC density vanishes inside a gap bin, but applied at truth η there) → uniform bin average; (ii) boundary knots ±2.2
  always fully penalised (forward edge bin is a gap: σ_w/w was 6.9); (iii) gap penalty factor ρ AIC-scanned with λ (2D) instead of
  fixed 1e-4 — AIC prefers ρ ≤ 1e-2 in every group (gap structure supported by the data); (iv) point model f(centre) = r_i gives
  the same curves (w range 0.71–1.37 vs 0.70–1.42) → the crack swing at 18–26 GeV is the raw gap points (1.34±0.13 next to
  1.08±0.10), not spline ringing; comparison PNG deleted. KDE study plots relabelled in place (P2; report numbers identical).
- 2026-12-10 rw_pspline as a third APPLIED-FORMAT version (USER: propagate to the pp MC/data comparison; pp_crossx_propagation_202611.md D4):
  fit moved to shared `plotting_codes/reco_effcy/reco_binned/pair_eta_reweight_pspline.h` (study macro refactored on it, report identical);
  builder writes `reco_eff/pair_eta_reweight/pair_eta_reweight_weights_pp24_full_tightWP_rw_pspline.root` ("graph" form, 0.002 sampling, N_g
  included, TNamed pspline_g<k>) from the SAME 12-01 data target / MC ref as rw_smooth / rw_interp (those two files bit-identical after the
  rebuild); builder plot `.../pair_eta_reweight/pair_eta_reweight_tightWP_rw_pspline.png`. Fits on the 12-01 inputs: λ/ρ/EDF/χ² g0 3.16e3/1e-4/
  20.8/35.3, g1 178/1e-3/28.8/26.2, g2 1/1e-4/39.1/7.0, g3 5.62/1e-3/31.1/16.9, g4 56.2/1e-3/19.6/25.4; N_g 0.9923/0.9890/0.9903/0.9884/1.0392.
  Version whitelists: PairEtaReweightEvaluator, pair_reco_eff_sample_cfg.h (PAIR_RECO_EFF_RW). Chain R4–R7 for rw_pspline (migration, MC-only and
  SF products: inclusive ε^{reco,SF} 0.556538 vs rw_smooth 0.55612). /review-analysis-code APPROVED it.2 (log review-analysis-code-20261210-015302).
## Results & Observations
- R10 (2026-12-10) P-SPLINE (continuous w; cubic B-splines, knots every 0.1, 2nd-difference penalty λ, ×ρ at gap knots,
  (λ, ρ) by min AIC = χ² + 2 EDF, uniform bin-average model on the RAW unmerged 0.1 ratios, sandwich stat band):
  per group 9–12.8 / 12.8–18.2 / 18.2–25.8 / 25.8–36.7 / 36.7–150 GeV: λ 3.2e3 / 178 / 1 / 5.6 / 100, ρ 1e-4 / 1e-3 / 1e-4 / 1e-3 /
  1e-3, EDF 20.8 / 28.8 / 39.1 / 31.1 / 17.8 of 44, χ²(raw) 34.9 / 25.7 / 7.1 / 16.9 / 29.0 (piecewise smooth 17.1 / 18.3 / 24.0 /
  36.6 / 65.0 on the same raw bins); N_g 0.9926 / 0.9892 / 0.9905 / 0.9885 / 1.0378 (piecewise 0.9922 / 0.9893 / 0.9895 / 0.9974 /
  1.0165); max σ_w/w 4 % / 5 % / 15 % (η edge) / 22 % (crack) / 76 % (crack); max bin-avg |Δ| vs piecewise smooth 6 / 5 / 15 / 19 /
  39 % (crack at ≥ 18 GeV: piecewise smooth merges / fits the crack, P-spline follows the raw gap bins; 36.7–150 GeV crack 0.54 ± 0.18
  vs 0.90). Low pT: continuous and ≈ piecewise smooth. CAVEAT: AIC is FLAT in λ (ΔAIC ≲ 2–4 over 1–1e4), so λ is poorly determined
  (18–26 GeV picks λ = 1, near-interpolating, EDF 39/44). OPEN → USER: λ criterion (AIC vs BIC / fixed EDF), whether gaps should be
  allowed below raw-point resolution, 2D (η, ln pT) extension (R7b). NOTE (code review 2026-12-10): ρ sits at the LOWER grid edge
  (1e-4) in g0 and g2 — the gap knots are effectively unpenalised there.
- R9 (2026-12-09) KDE STUDY (Tight; 5 pT groups 9–12.8 / 12.8–18.2 / 18.2–25.8 / 25.8–36.7 / 36.7–150 GeV; 44 raw 0.1 bins):
  w_KDE = N_g·(KDE_D/S_D)/(KDE_M/S_M) with ONE kernel for D and M = a Nadaraya–Watson kernel average of r weighted by the MC density,
  i.e. it is still a smoothing of the RATIO with bandwidth h — not a way around smoothing the weight.
  (a) Bandwidth: Silverman h = 0.105 / 0.101 / 0.116 / 0.143 / 0.180 (Gaussian-reference rule, driven by the broad σ_η ≈ 1.2) vs
      LSCV (density-optimal, leave-one-pair-out) h = 0.018 / 0.016 / 0.022 / 0.025 / 0.035 — LSCV follows the SHARP acceptance dips
      present in BOTH D and M (incl. the sub-0.1 double dip of the single-muon gap cuts at η^pair ≈ ±0.08), which cancel in the ratio.
  (b) Σ((r_raw − ⟨w⟩_bin)/σ_r)² over 44 bins: rw_smooth 17.1 / 18.3 / 24.0 / 36.6 / 65.0; rw_interp 11.7 / 11.6 / 15.7 / = smooth;
      KDE-Silverman 73.5 / 72.1 / 68.0 / 57.7 / 50.7 (washes out the D6 physical structure: crack 1.16–1.20 → 1.06–1.10, η = −1.05
      1.15 → 1.09, edge 0.84 → 0.90); KDE-LSCV+min-stat 4.5 / 4.6 / 6.2 / 7.6 / 15.2 (follows raw within its statistics — smooths
      NOTHING at the 0.1 scale, adds sub-bin structure; at 36.7–150 GeV ±20 % plateau oscillations at the 10 % stat level).
  (c) min-stat (σ_w/w ≤ 10 %) as a LOCAL bandwidth floor: no effect below 18.2 GeV (max σ_w/w 6–7 %), h widened on 1.7 / 10.9 /
      25.9 % of η^pair in groups 2–4 (max h 0.025 / 0.061 / 0.096, crack and forward edge).
  (d) KDE-LSCV vs rw_smooth (bin-averaged shape): max |Δ| 3.8 / 4.3 / 8.5 / 10.9 / 21.4 %; N_g 0.9937 / 0.9886 / 0.9885 / 0.9909 /
      1.0020 vs rw_smooth 0.9922 / 0.9893 / 0.9895 / 0.9974 / 1.0165.
  (e) MC statistics: N_eff^M = 164k / 177k / 88k / 33k / 18k vs N_eff^D = 174k / 182k / 75k / 22k / 5.3k → the MC is NOT the
      limiting sample (≈ data below 26 GeV, 1.5–3.4× above); smoothing only the data, or D and M with different h, would create
      fake ratio structure at the acceptance dips.
  Conclusion → USER: a global-bandwidth KDE cannot satisfy both D6 (keep the ~0.1-wide gap structure) and smoothing of the
  plateau noise; density-optimal h ≈ rw_interp without binning (noisier at high pT), Silverman h ≈ oversmoothed. A viable
  nonparametric option would be kernel regression of r INSIDE plateau regions only (gap bins raw, as D6), with h chosen by
  cross-validation of the ratio — not implemented.
- R7 (2026-11-23) ε^reco ratios (Tight, m-integrated (pT_fine, coarse η^pair) cells, cols η^pair −2.2…2.2):
  D11/D7: +0.7…+4.3 % (largest at 9–9.83 GeV and the |η^pair| > 1.5 cells; up to +12 % in sparse 105–150 GeV cells).
  rw_smooth/norw: central cell 0.988 (9–12.8 GeV) → 0.972–0.965 (12.8–18.2) → 0.964–0.963 (18.2–25.8), ≈1.00 above; [−1.5,−1]
  0.990–0.994 (0.966 at 25.85–36.74), [1,1.5] 0.993–0.997 (+1.8–2.5 % above 36.7 GeV); edge cells +0.4…+1.6 %; others ≤ 0.4 %.
  rw_interp/norw = rw_smooth within ≤ 0.4 % (identical above 25.85 GeV by construction).
- R7b (reviewer 2026-11-23, iteration 1) STEP at the 25.85 GeV pT-GROUP boundary: central η^pair cell rw/norw 0.963 (21.68–25.85)
  → 0.999 (25.85–36.74); rw ε 0.5447 → 0.5959 (+9.4 % vs +5.4 % unweighted, ~8× the cell stat error); smaller steps in [−1.5,−1]
  (0.991 → 0.966 → 0.986) and [1,1.5] at 36.74 GeV. Cause: w is piecewise constant in truth pT groups and the crack weight changes
  between groups — w(η = −0.05) = 1.150 / 1.147 / 1.325 (groups 0–2; raw points 1.16–1.34 ± 0.04–0.12) vs 0.997 in group 3 (merged
  [−0.1,0.2) 1.000 ± 0.058; + single [0.2,0.3) bin 1.171): ~2.4σ of the weight's own statistics, not propagated into ε.
  OPEN → USER: continuity of w across pT groups (e.g. ln-pT interpolation between groups) and/or a weight-statistics systematic
  (bootstrap of D and M → w → ε).
- R8 closures (Tight): strict — cell-wise procedures exactly 1 in cell-aligned views, interpolated ≤ ~1 % below 74 GeV (as before);
  split — eta | pT within ~2 % below 37 GeV except 25.85–36.74 GeV central cell +5 % (same as before reweighting, all procedures).
- [SUPERSEDED by D9–D11 — history] R6 (D8, 2.5σ breakpoints) 3 / 2 / 3 / 3 / 0 breakpoints per pT group (11 total; ≈110 adjacent plateau pairs, expected false
  ≈ 1.4 at p = 0.0124). Captured: 9–12.8 GeV η ≈ −0.5 step (0.937 → 1.010, 2.6σ), +0.3/+0.4 and +0.7 steps; 25.8–36.7 GeV
  [−2.2,−2.1) 0.797 vs 1.040 (2.8σ) and [−1.0,−0.9) 0.928 vs 1.126 (2.6σ), +0.2 bin 1.171. NOT captured: 12.8–18.2 GeV η ≈ −0.55
  single low point 0.918 (2.2σ / 1.8σ to its neighbours; plateau [−0.9,−0.3) pol1 still χ²/ndf 12.8/4); 25.8–36.7 GeV [−2.0,−1.9)
  0.840 vs 1.040 at 2.50σ (just below). No adjacent plateau pair exceeds 3σ.
- [SUPERSEDED by D9–D11 — history] R4 (v2, D7) classification A/A_75%: plateaus 0.82–1.09; gap bins 0.03–0.67 (crack, transition), forward edge bin 2.1–2.2
  0.72–0.85 (gap at every pT group except 25.8–36.7 GeV, where it is plateau). Merged points 44/44, 44, 44, 40, 29 per group.
  Plateau linear fits at 9–18 GeV in the barrel plateaus are poor (χ²/ndf 15.8/4, 12.8/4, 15.6/4): ±4–6 % bin-to-bin scatter at
  2 % errors, i.e. residual fine structure also inside the plateaus (not kept by pol≤1). Gap region at 36.7–150 GeV central
  [−0.2,0.1) merged to one point (σ 9 %); [−2.2,−2.1) fails min-stat as a whole (σ 12 %, kept).
- [SUPERSEDED by D9–D11 — history] R5 (v2) ε IMPACT (diagnostic scratch `eps_impact_v2.C`, m-integrated coarse cells, ε_w/ε_1): central cell [−0.5,0.5] 0.983 /
  0.966 / 0.962 (9–12.8 / 12.8–18.2 / 18.2–25.8 GeV), ≈1.00 above; [±1.5,±1] 0.979–0.996; edge cells +0.3…+1.4 % (to +4 % at
  105–150 GeV); others ≤ 0.2 %. Same size as the F4/F8 data-like-prior effect — the gap structure is what drives ε.
- [SUPERSEDED by D9–D11 — history] R1 RAW data/MC ratio (σ_r/r ≤ 5 % merged) is dominated by NARROW, SYMMETRIC, detector-located structure, not a broad shape:
  |η^pair| < 0.1: 1.17/1.18 (9–18 GeV); 1.0–1.1: 1.13/1.14; 1.2–1.3: 0.94; 2.1–2.2: 0.87/0.86/0.88 (9–26 GeV), 0.84 at 1.8–2.2
  (> 36.7 GeV). χ²/ndf vs any smooth even function 162/19, 150/19, 60/18, 46/16 (≤ 36.7 GeV), 3.3/5 above. The forward deficit
  matches the known 4–9 % low MC trigger closure at |η^pair| > 2, 9–37 GeV (`mu4_fine_q_eta_no_dr_scale.md` R16, OPEN) → likely
  trigger, not truth shape. Odd part (r(+η) vs r(−η)): χ²/ndf 34/22, 25/22, 15/21, 14/19, 12/8 — symmetric within ~stat.
- [SUPERSEDED by D9–D11 — history] R2 SMOOTH w (η⁴, all groups) at |η^pair| = 0 / 0.5 / 1 / 1.5 / 2 / 2.2: 9–12.8: 0.998 1.004 1.015 1.011 0.959 0.917;
  12.8–18.2: 0.978 0.991 1.021 1.030 0.959 0.895; 18.2–25.8: 0.983 0.995 1.021 1.026 0.954 0.891; 25.8–36.7: 1.004 1.011 1.022 1.007
  0.918 0.854; 36.7–150: 1.004 1.018 1.041 1.010 0.840 0.726. N_g = 0.996–1.002.
- [SUPERSEDED by D9–D11 — history] R3 ε IMPACT (diagnostic, m-integrated coarse cells, D7 num, ε_w/ε_1): smooth η⁴: |Δ| ≤ 0.4 % below 36.7 GeV, ≤ 1.5 % at 36.7–74 GeV
  (edge cells), ≤ 3 % at 105–150 GeV. RAW merged w: up to 3.1 % (central cell 12.8–18 GeV 0.969; [−1.5,−1] 25.8–36.7 GeV 0.973).
  ⇒ the narrow structures, not a smooth shape difference, carry most of a raw-weight effect on ε. NOTE vs F4/F8 (old prior: no SF,
  D7 MC population, old trigger, raw fine weights): central cell up to 5.8 % there.
## Remaining Work
- OPEN (USER, 2026-12-10): P-spline R10 — adopt as a third version? λ criterion?
- OPEN (USER, 2026-12-09): KDE study R9 — adopt? (recommendation: no global-h KDE; optional plateau-only kernel regression); stale
  36.7–150 GeV data target of the applied weights (R9 / K1) — rebuild the weights on the current trigger procedure?
- OPEN (USER): R7b pT-group boundary step — w continuous in pT? weight-statistics systematic?
- /review-plot on the regenerated reco-eff result plots (rw_smooth, rw_interp, norw).
- DONE 2026-11-24 (`pp_crossx_propagation_202611.md`; SF_2024; unsuffixed crossx = norw for now, USER: will likely move to a reweighted version, pp and Pb+Pb together). Was: crossx propagation (D12): ε^{reco,SF} on the fine axis with reweighting + D11 + chosen SF period; pp crossx + data/MC comparison of
  the three versions (norw, rw_smooth, rw_interp) — user-driven next step.
- Pb+Pb: overlay migration refill + rebuild with D11 once its reweighting (trigger procedure) is ready.

## Latest Stage
2026-12-16: CLOSED by the user decision above (no reweighting).
2026-12-10: rw_pspline propagated to the pp crossx / MC-data version comparison (pp_crossx_propagation_202611.md D4, R6). P-SPLINE STUDY: P1–P2 DONE (R10), AWAITING USER. Was PLAN (USER: "add rw_pspline as a new png, do not overwrite existing plots; in all plots rw_interp ->
"interpolation", rw_smooth -> "piecewise smooth""; motivation: rw_smooth is discontinuous). PLAN (study only, applied weights untouched):
(P1) `study_pp24_pair_eta_reweight_pspline.cxx`: per pT group, cubic B-splines on uniform knots every 0.1 (= the canonical eta^pair
     edges), fitted to the RAW unmerged 0.1-bin ratios r_i (weights 1/sigma_i^2) with the MC-weighted bin average of the spline as the
     model (r_i = <f>_M,i, sub-bin MC density from the _kde MC tree); second-difference penalty lambda_j = lambda * s_j, s = 1 plateau,
     1e-4 gap, 0.5 at a gap/plateau knot; lambda per group by min AIC = chi2 + 2 EDF (known errors); stat band from the sandwich
     covariance; N_g as the other versions. NEW png `pair_eta_reweight_pspline_compare_tightWP.png` (+ report); piecewise smooth /
     interpolation rebuilt from the same _kde refill.
(P2) relabel the KDE study plots (only plots with literal rw_* labels; regenerated in place, same content).
2026-12-09 KDE STUDY: K1–K3 DONE (R9), AWAITING USER. Was PLAN — can a Gaussian KDE of the data (and MC) reco eta^pair
distributions replace the two smoothing schemes applied to w (rw_smooth fit / rw_interp interpolation)? Steps:
(K1) opt-in unbinned output in both fillers (data target: per-pair eta^pair, pT, weight*lumi*w_trig; MC ref: eta^pair, pT,
     weight*SF1SF2_2024; reco sel / trigger weight identical to §3a/§3b), DISTINCT output `*_kde.root` (nominal files untouched);
(K2) study macro `study_pp24_pair_eta_reweight_kde.cxx`: per pT group (same groups as §3c), weighted Gaussian KDE of D and M with
     ONE common bandwidth per group (Silverman with Kish N_eff, the larger of D/M) so a constant r is reproduced exactly;
     w_KDE = N_g * KDE_D / KDE_M (unit area each), local stat error from the kernel-weighted N_eff; rw_smooth / rw_interp REBUILT
     from the same refill (builder functions) for an apples-to-apples comparison; check the refill vs the 12-01 target (trigger
     procedure changed 12-03);
(K3) two-panel plot per pT group (top: D, M raw + KDE; bottom: raw r + rw_smooth, rw_interp, KDE) -> /review-plot; filler change
     -> /review-analysis-code. NO change to the applied weights / eps^reco (study only).
2026-11-23 round 4: steps 1–6 DONE; NEXT = /review-analysis-code (code) + /review-plot (reco-eff result plots), commit; then the user's crossx propagation (D12 SF product).
2026-11-23 round 4 PLAN: (1) builder: 2σ, drop before-plot, write the rw_interp weight (raw-point linear interp, 9–25.8 GeV);
(2) back up current MC-only reco-eff products/plots (no-rw, D7) to reco_eff/backup/norw_d7_20261123/ + plot backup; (3) D11 in
reco_binned_cells.h (numerator R^all) + evaluator/marker + closure filler inR; overlay builder/filler follow the shared header;
(4) migration filler: optional reweight (weights file + version, clamped) with distinct output suffix; (5) rerun pp: migration +
product for {norw, rw_smooth, rw_interp} on the fine axis (+ coarse for comparison), plots; (6) closures strict + split for the
rw versions, cleanup of old closure dirs; (7) /review-analysis-code + /review-plot; docs (this doc, fine-pT doc, reco-binned doc
D7 superseded, Pb+Pb overlay doc, INDEX); commit.
2026-11-23 round 3: D8 (2.5σ breakpoints) implemented, plots regenerated (R6); AWAITING user.
2026-11-23 round 2: v2 (D6/D7) built, plots regenerated (same paths), R4/R5; AWAITING user. v1 (fold + η⁴) superseded (in git 4b2be45).
2026-11-23: steps 1–3 DONE (proposal D4/D5, R1–R3); step 4 = reported to the user, AWAITING approval / decisions (forward-edge
treatment vs R16 trigger non-closure; order; pT dependence). No ε re-derivation.
