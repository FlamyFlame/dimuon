# pp24 jet-triggered sample: data check of the mu4 efficiency and of the MC 2mu4 ε_ΔR

**Mode:** Implementation. **Created:** 2026-12-09. **Owner of the RUN:** the skimming agent (session
"skim jet trigger >=2 muon HP", doc `pp24_jet_triggered_dimuon_skim.md`), once the skim has finished.
This doc is the reference for WHY the code is the way it is.
**Related:** `pp24_jet_triggered_dimuon_skim.md` (the skim), `mu4_fine_q_eta_no_dr_scale.md` (nominal pp24 mu4 ε, 0.1 q·η,
D43 form, D50 9-η^pair ε_ΔR), `pp24_dr_fit_plateau_reach_highpt.md` (MC ε_ΔR fits, D11 crossx cascade, applied plots),
`mc_trigger_efficiency.md` (§3.3 Step 3 inverse-weight procedure).

## Objective
USER 2026-12-09. The pp24 jet-triggered `physics_Main` skim (OR of jet-only chains, ≥ 2 reco muons) is not selected
by any muon trigger. Use it to check, with DATA, (i) the pp24 mu4 single-muon efficiency, and (ii) the MC-derived
2mu4 ΔR correction ε_ΔR. The dimuon / 2mu4 statistics are expected to be small, so **no ΔR fit is done on data**. Only
RAW values are formed and compared with MC.
Deliverable of THIS doc: all code (NTuple mode, RDF/hist filling, plots, one-command pipeline) implemented, tested on a
stand-in input, reviewed and documented, ready to run when the skim lands. Running it on the real sample is the
skimming agent's job (§Placeholders / to-do at skim completion).

## Physics Procedure (AUTHORITATIVE)

### 1. Motivation
- The nominal pp24 data sample is selected by muon triggers. A per-muon mu4 efficiency is therefore measurable there only
  by tag-and-probe: ε^nc = P(2mu4 | mu4 tag, ΔR > 0.8). The pair-level ΔR correlation ε_ΔR cannot be measured there at
  all, because the denominator (all pairs) is itself trigger-biased. ε_ΔR comes from MC only (Step 3, pp24 fullsim).
- At high pair pT the MC ε_ΔR reaches ≈ 0.2 at small ΔR (a ×5 correction). It does not cancel in R_AA, because Pb+Pb
  uses mu4. A data cross-check needs a sample whose selection does not involve muon triggers. The jet-triggered sample
  is one.
- Before ε_ΔR can be formed in the jet sample, it must be shown that the mu4 efficiency used in its inverse weights
  (the NOMINAL-sample fit) also describes the jet sample: no sample bias and no procedure bias (§3).

### 2. Top-level quantities
- ε_mu4(pT, q·η; charge): single-muon mu4 efficiency in the 0.1 q·η bins (Mu4FineQEta::Ranges) and the data pT
  grouping (Mu4FineQEta::PtEdges(true)), per charge.
- ε_ΔR(ΔR; pair pT, η^pair, sign) = N(ΔR) / D(ΔR), where
  D = Σ_{all selected pairs} 1 and N = Σ_{selected pairs passing 2mu4} 1/(ε1 ε2).
  ε1 and ε2 are the NOMINAL-sample data mu4 fits (Mu4FineQEta::PPDataFitFile(""), default form D43), evaluated per leg at the
  leg's (pT, q·η, charge). They are the same ε the pp24 crossx applies (SingleMuEffEvaluator kDataTagAndProbe: clamp to
  the fit range, cap 1, floor 0.02). This is the MC Step-3 estimator (mc_trigger_efficiency.md §3.3) with MC weight → 1
  and ε_MC → ε_data.
- Prescales: the jet-trigger prescales act on the EVENT, before and independently of the muons. They cancel in every
  ratio above, so no luminosity or prescale weight enters the jet-chain side. The mu4 prescale is a separate issue
  (§3a).

### 3. Step-by-step method
**(a) mu4 efficiency, method 1: direct.** ε = P[mu4 fired and matched | offline muon]. This is unbiased in this sample
because no muon trigger selected the events.
- Denominator: every muon of the jet-sample single-muon tree. These are muons of pairs passing the NTuple pair selection
  in no-trigger-requirement mode (trigger_mode = 0, trig-eff conventions: muon pT ≥ 4.0, |η| < 2.4, Δp/p < 0.12
  one-sided, Medium + IDCuts + MuonCuts, same-vertex d0/z0, resonance veto v2). On top: the muon itself is TIGHT
  (quality & 16), plus the probe fiducial gap cut (ParamsSet::FiducialGapCutExpr), exactly as the nominal probe.
- Numerator: denominator muons with passmu4 (per-muon HLT_mu4_L1MU3V match, dR 0.02), WEIGHTED by the event's total
  mu4 prescale PS = PS_L1(L1_MU3V) × PS_HLT.
  - WHY (user decision 2026-12-09): HLT_mu4_L1MU3V is prescaled in pp24. In the nominal NTUPs, L1_MU3V TAP/TBP ≈ 0.25 in
    2mu4 events, and HLT mu4 is passed in only ≈ 8 % of 2mu4-passing events (≈ 5 % in run 488467). The prescale is ≈ 12
    in those events, and run- and LB-dependent (total L1 × HLT per LB ≈ 1–50, up to 2588 in run 488456; skim doc R2). An unweighted ratio would measure ε/PS.
  - The prescale decision is random and independent of the muon, so E[PS · 1_matched] = ε for each muon.
  - A "not prescaled" event cut would be BIASED: the HLT prescale is only decided when the L1 seed fired, i.e. it
    depends on the muon. So the weighted form is used, never a cut.
- Known approximation (review it.1): the prescale coin is per EVENT. Two muons of one event in the same (q·η, pT) cell
  therefore have correlated numerator terms, and the error below is slightly too small for such cells. The point
  estimate is unbiased.
- Error (D12, USER 2026-12-16): binomial with per-muon weights a_i = PS_i and p_i = min(R,1)/PS_i, its variance evaluated
  as the EXPECTATION over ALL denominator muons (not over the matched ones): Var(N) = Σ_all a_i² p_i(1 − p_i) = R_p·C − R_p²·Dq,
  R_p = min(R, 1), C = Σ_all PS_i, Dq = n (SetExpectedRatioErrors, dr_correction_ratio.h; = the D16 form of
  pp24_dr_fit_plateau_reach_highpt.md). The former fired-only plug-in A − R·B (A = Σ_matched PS², B = Σ_matched PS) is
  REPLACED: it under-covers downward fluctuations and its k = 0 fallback 1/n ignores PS (review-plot it.1, 2026-12-16).
- x position = the denominator's mean pT in the pT group, as Mu4FineQEta::MakeGraph.

**(b) mu4 efficiency, method 2: tag-and-probe.** P(2mu4 | mu4, ΔR > 0.8), IDENTICAL to the nominal pp24 procedure:
- NTuple trigger_mode = 1: one muon is mu4-matched and HLT_mu4 is passed.
- RDF RDFBasedHistFillingPP::FillHistogramsDimuTrigGivenMu4: Tight pair, probe fiducial gap cut, passSeparated, per
  probe charge. Numerator = pass2mu4.
- 0.1 q·η graphs via Mu4FineQEta::MakeGraph (BayesDivide), as SingleMuEffcyPtTurnOnFitter builds them for the nominal fit.
- The prescaled mu4 enters only the TAG selection, which is random → no bias, only fewer tags.

**(c) mu4 comparison plot.** Per charge and 0.1 q·η bin, overlay:
- the nominal raw points and the nominal fit, drawn min(f, 1) as applied;
- jet method 1 (raw);
- jet method 2 (raw).
Legend per bin: χ² = Σ_{pT points} (ε_i − f_nom(pT_i))² / σ_i² against the NOMINAL fit (user 2026-12-09), for each of the
three point sets, printed with the number of points. σ_i = the point's error on the side facing the curve. The goal is
to establish (i) jet ≈ nominal within errors (no sample bias) and (ii) method 1 ≈ method 2 (no procedure bias), so the
nominal fit may be used in (d).

**(d) ε_ΔR from data.** A mirror of MC Step 3 (FillMCTrigEffHists.cxx (C)) on the jet-sample pair tree in trigger_mode = 0:
- Selection = MCTrigEffPairSel::Step3PairSelection(gap cut on, 0.1 q·η on) VERBATIM:
  - Tight pair (pair_pass_tight = same-vertex Tight pair);
  - both muons reco pT > 4.5 and |η| < 2.4;
  - the forward low-pT exclusion MCExclusionKeepExpr (user 2026-12-09: mirror MC, so the data and MC cells hold the
    same population);
  - fiducial gap cuts on both muons and |η^pair| < 2.2;
  - the evaluation domain.
  The MC-only truth fiducial is satisfied trivially: data aliases its truth columns to reco, which makes that cut
  identical to the reco pT/|η| cut.
- Trigger condition = pass2mu4 (per-pair 2mu4 match, mindR 0.02), as in MC and in the nominal tag-and-probe.
- Histograms = the MC Step-3 set: ΔR (zoom 20 × [0,1], full 23 × [0,5.75]) × pair_pt_coarse (MCTrigEffPairPt::Edges =
  ParamsSet::pair_pt_coarse_bins) × pair_eta_coarse (CommonEffcyConfig::pair_eta_proj_ranges_coarse_incl_gap). Booked
  for denom / num (1/(ε1ε2)) / numraw (unweighted) / errA / errB, per sign (ss = sign1, os = sign2).
  Ratios and errors via the SAME dr_correction_ratio.h / dr_correction_cell_groups.h code as MC. Errors (D12): the
  expected-variance form for BOTH the data and the MC raw points (errC = Σ_all a²·ε1ε2, errD = Σ_all a²·(ε1ε2)², a = w/(ε1ε2);
  data w = 1), booked on the denominator node; the MC Step-3 file has carried errC/errD since 2026-12-10 (D16).
- NO fit.

**(e) ε_ΔR plots.** Per sign, per coarse pair-pT bin:
- 9 η^pair panels: data raw, MC raw (own 9-η^pair Step-3 points of the fit files), and the MC APPLIED curve =
  PairTrigEffCrossxEvaluator's D11 cascade, the exact crossx call (as plot_dr_fit_applied.cxx).
- 3 |η^pair| panels (fold MakeDrEtaGroups "nocorr"): data raw folded, MC raw (3-|η| Step-3 points), and the MC 3-|η|
  "applied" fit = the cascade's own-sign 3-|η| source (Candidate(ss, 1)). This is the expo or polynomial form that
  serves that (pair pT, |η^pair|) cell in the crossx.
  The 3-|η| version exists in case the 9-cell data statistics are too thin.

### 4. Negative constraints
- NEVER write into, or read nominal-sample products from, `pp_2024/` except the nominal mu4 fit file and the nominal
  RDF hist file (read-only). Jet outputs live ONLY in `pp_2024_jettrig/` and `plots/pp_trigger_efficiency/jettrig_check/`.
- No crossx, no R_AA, no fit of the data ε_ΔR, no new mu4 fit on the jet sample.
- Method 1 must NOT cut on "mu4 not prescaled" (biased, §3a). It must not run without a prescale branch (throws).
- The jet NTuple mode must not change any nominal output: all new behaviour is gated by `jettrig_sample`.
- The ε_ΔR inverse weight uses the NOMINAL data fits, never MC fits and never a fit to the jet sample.
- No muon-chain-triggered events: guaranteed by the skim filter (skim doc §3b), not re-checked here.

## Design Decisions
- D1 (agent) NTuple: one public switch `jettrig_sample` on DimuonDataAlgCoreT (pp 24 only, trigger_mode 0 or 1):
  - input `pp_2024_jettrig/data_pp24jet_partN.root`, output dir = the same;
  - run suffix `_pp_2024_jettrig`; trigger_mode 0 suffix `_notrig` instead of `_min_bias` (no MB trigger here);
  - three passes per part: (pairs, mode 1) = method 2; (pairs, mode 0) = ε_ΔR; (single-muon tree, mode 0) = method 1.
  - Extra event-level output branches (jet mode only): `ev_pass_HLT_mu4`, `ev_pass_HLT_2mu4`, `ev_mu4_prescale`
    (from the skim branch f_HLT_mu4_L1MU3V_prescale; −1 if absent in pair mode; single-muon mode THROWS if absent).
  - The per-pair/per-muon match flags are used as in nominal. The event flags are tripwires (match without event
    decision must not occur).
- D2 (agent) Method 2 reuses RDFBasedHistFillingPP itself (`jettrig_sample = true`, trigger_mode 1): the nominal
  procedure byte for byte, with only I/O paths switched.
- D3 (agent) Method 1 and the ε_ΔR hists live in ONE new RDF macro, `RDFBasedHistFilling/FillPPJetTrigEffHists.cxx`.
  It mirrors the MC side, where the singles (Step 1) and Step 3 are also a standalone RDF macro (FillMCTrigEffHists.cxx).
  Its binning is built from the same sources. The plot stage THROWS if its axes differ from the MC Step-3 / nominal axes.
- D4 (user 2026-12-09) Method 1 is prescale-weighted (§3a). The skim stores the mu4 prescale; request sent to the skim
  agent 2026-12-09.
- D5 (user 2026-12-09) The data ε_ΔR selection includes the MC forward low-pT exclusion (mirror MC).
- D6 (user 2026-12-09) χ² in the mu4 legend is against the nominal fit, for all 3 point sets.
- D7 (agent) Both pair signs are produced, one PNG set per sign (os/, ss/). Data is drawn against the same-sign MC series.
- D9 (USER 2026-12-10, after review it.1, which flagged a possible close-by bias) Method 1 keeps ALL Tight muons: there
  is NO ΔR isolation from the other muon, unlike the ε^nc probe (ΔR > 0.8). Reasons:
  (1) The MC direct P[mu4 | reco muon (+ truth match)] that feeds the MC 2mu4 ε_ΔR has no isolation either. Method 1 is
      its data twin, and it is the ε_ΔR chain we compare with.
  (2) The Pb+Pb single-leg ΔR study (Step 4) shows that a nearby muon ENHANCES the mu4 efficiency (a shared L1 RoI
      helps), not lowers it.
  So a method-1 vs method-2 difference at small ΔR is read as this effect, not as a procedure bias.
- D10 (review it.1, WP rule) A Medium/Tight switch everywhere, default Tight (registered in docs/muon_wp_registry.md
  §3b). The pipeline takes `WP=tight|medium`.
- D11 (review it.2) The data Step-3 forward low-pT exclusion follows MC's rule at each WP:
  `Mu4FineQEta::UsedForMC("pp_full", wp)` gives the D28 0.1-bin exclusion for Tight and the round-7 veto for Medium. The
  token is written to the data hist file (`Mu4FineQEta::WriteExclusion`), and the ΔR plot THROWS unless it equals the
  MC Step-3 file's token. For Medium, the nominal points in the mu4 figure are the nominal num/den REGROUPED on
  PtEdges(true) (the fitter used the RDF's finer pT graphs); the header says so.
- D12 (USER 2026-12-16, after /review-plot it.1) ERROR MODEL for method 1 and for the data and MC raw ε_ΔR points of the
  plots = expected variance (§3a, §3d). Reason: a real flaw of the fired-only plug-in, not a fit-driven tuning — its variance
  is built from the entries that happened to fire, so it is correlated with the fluctuation it should describe (downward
  fluctuations get small errors; k = 0 → 1/n ignoring the weights; k = n → ≈ 0). Seen: all 22 method-1 points with |pull| > 3
  vs the nominal fit are negative; μ⁺ −2.4 ≤ qη < −2.3 at 46.9 GeV: 0 ± 0.067 from n = 15 muons, ⟨PS⟩ ≈ 6 (honest ≈ ±0.5).
  Unaffected: method 2 and the nominal T&P / mu4 fit (unweighted BayesDivide). The MC crossx ε_ΔR fits still use the fired
  form (D16 adoption pending in pp24_dr_fit_plateau_reach_highpt.md); the plots here use the expected form for data AND MC.
- D13 (USER 2026-12-16) Ratio pads on both figure types: point / nominal fit (mu4) and data / MC applied fit (ε_ΔR), line
  at 1; χ² stays in the legend (computed with the D12 errors).
- D14 (USER 2026-12-16) Data ε_ΔR below the MC fit in the turn-on (pair pT 9–37 GeV, central |η^pair|, both signs; review
  it.1 item 3): re-quote with D12 errors, then INVESTIGATE before any data/MC correction factor — the aim is to rule out a
  bias of the jet-sample measurement (it may simply be MC mismodelling, which a data/MC factor would then correct).
- D8 (agent) Resonance convention = trig-eff mode (`_res_cut_v2`), as the nominal T&P input. MC Step 3 has no data
  resonance veto. v1 = v2 after the signal selection, and the cells are not signal-region cells, so this is an
  explicit, documented difference. It is visible only if J/ψ-like pairs matter in a cell.

## Implementation Plan
1. NTuple jet mode (D1): DimuonDataAlgCoreT + PPExtras, run script. Review: /review-analysis-code (§3a, §3b, §3d, §4). [DONE]
2. RDFBasedHistFillingPP jet I/O switch (D2). Review: same. [DONE]
3. FillPPJetTrigEffHists.cxx (method 1 + data Step 3). Review: same (§3a, §3d). [DONE]
4. Plots: plot_jettrig_mu4_compare.cxx (§3c), plot_jettrig_dr_data_vs_mc.cxx (§3e). /review-plot on the first real
   output (stand-in plots are not physics). [code DONE; /review-plot = P4]
5. Pipeline `pipelines/pipeline_pp_jettrig_trig_eff.sh` (one command; SKIP_NTP, SKIP_RDF, WP). Review: /review-pipeline. [code DONE]
6. End-to-end test on a STAND-IN input: a nominal pp24 part subset with a fake constant prescale branch, in a dev dir in
   the data area. Plumbing only. [DONE]
7. Docs (pp_pipelines.md, data_analysis.md, muon_wp_registry.md, INDEX) + commit. [docs DONE]

## Placeholders / to-do at skim completion (for the skimming agent)
- P1 Number of input parts: `PPExtras` jet `file_batch_max` = 4 (skim doc D5 parts 1–4) and the pipeline's `JET_PARTS`.
  Check against the files grid_monitor actually wrote in `pp_2024_jettrig/` (`data_pp24jet_partN.root`).
- P2 mu4 prescale branch. RESOLVED 2026-12-09 by the skim agent (skim doc R2): `f_HLT_mu4_L1MU3V_prescale` =
  getPrescale(TrigDefs::Physics) is the TOTAL L1 × HLT prescale. Evidence: run 488589 LB 300 gives 12 = L1 4 × HLT 3
  (trigger DB), and the 2mu4 reference gives 1. `JetTrigCfg::kMu4PrescaleIsTotal = true` is therefore correct.
  STILL TO DO: confirm the branch is present in every v2 part (the single-muon pass throws otherwise). The per-LB
  branch-vs-DB cross-check is pending on the skim side.
- P2b The DB total mu4 prescale spans 1 … 50 in most runs, but reaches 2588 in some LBs of run 488456 (skim doc R2).
  Method 1 is unbiased with any PS, but one matched muon with PS ≈ 2600 can dominate a cell. If a method-1 point looks
  erratic, check its PS composition first (sum of PS² in errA). Any exclusion of such LBs is a USER decision.
- P3 Tripwires printed by FillPPJetTrigEffHists (match without event decision; prescale ≤ 0) must be 0.
- P4 /review-plot on the first real plot set.
- P5 Run 488239: the skim uses f1529 only (skim doc D5), so no duplication. Nothing to do.

## Progress Log
- 2026-12-09 user decisions D4/D5/D6 (AskUserQuestion). Prescale request sent to the skim agent, which acked: TrigRates
  `StorePrescaleChains` (pp2024jet = HLT_mu4_L1MU3V + HLT_2mu4_L12MU3V as a PS = 1 reference). The full sample will be
  re-submitted as v2 for ALL parts incl. part 1. The total-vs-HLT-only check against the trigger-DB dump is pending (P2).
- 2026-12-09 steps 1-5 implemented (code, not run on the real sample):
  - NTuple: `DimuonDataAlgCoreT.{h,c}` (`jettrig_sample`; pp-24 / mode guards; data_dir = JetTrigCfg::Dir(); `_notrig`;
    run suffix `_pp_2024_jettrig`; the single-muon pass writes `hists_cut_acceptance_single_muon_trees_*` because both
    mode-0 passes would otherwise write ONE hist file, which raced in the parallel pipeline: bug found in the stand-in test).
  - `PPExtras.{h,c}`: parts `data_pp24jet_partN` (kJetTrigFileBatchMax = 4, P1); f_HLT_mu4_L1MU3V_prescale binding
    (single-muon mode throws if absent); event branches ev_pass_HLT_mu4 / ev_pass_HLT_2mu4 / ev_mu4_prescale.
  - `NTupleProcessingCode/run_pp_24_jettrig.sh <part> <tp|pairs|singles> [nmax]`.
  - `Utilities/PPJetTrigConfig.h` = the ONE place for the paths and the P2 switch. Env JETTRIG_DIR = dev override, read by
    every stage; dev plots go to `jettrig_check_devtest/`.
  - RDF: `RDFBasedHistFillingPP::jettrig_sample` (I/O only; refuses any non-nominal option).
  - `RDFBasedHistFilling/FillPPJetTrigEffHists.cxx` (method 1 + data Step 3). The data `weight` branch exists in the
    pair tree; the macro uses its own `w_pair = 1`.
  - Plots: `plotting_codes/trig_effcy/jettrig/plot_jettrig_mu4_compare.cxx` (12 PNGs) and
    `plot_jettrig_dr_data_vs_mc.cxx` (32 PNGs). MC raw points are recomputed from the MC Step-3 hists with the SAME
    DrGroupCellRatio as the data, so there are no D6-gated open points. The MC applied curve asks HasFit() first, since
    the fits-only routing has cells without a fit (SS 105-150 GeV, |eta^pair| 2-2.2).
  - Pipeline `pipelines/pipeline_pp_jettrig_trig_eff.sh` (SKIP_NTP, SKIP_RDF, JET_PARTS, NEVENTS_MAX, JETTRIG_DIR).
- 2026-12-09 step 6 STAND-IN test. Dev dir `pp_2024_jettrig_devtest/`: the first 400k events of the NOMINAL
  `data_pp24_part1.root` plus a constant fake f_HLT_mu4_L1MU3V_prescale = 12. Plumbing only: these events are
  muon-triggered, so the physics numbers are meaningless.
  - NTuple: 5729 pairs (mode 0), 569 (mode 1), 11284 single muons. All tripwires 0.
  - FillPPJetTrigEffHists: 2294 Step-3 pairs; 3392 eps evaluations, 0 floored or capped.
  - Plots: 12 + 32 PNGs. Layout fixes: legend shortened and definitions moved to a header strip; the 3-panel |eta| set
    is one row (subplot rule); the y frame includes every point up to 3 (points above 1.6 used to be clipped);
    error bars are 2 px wide (1 px rendered grey).

- 2026-12-10 Reviews.
  - /review-analysis-code APPROVED at iteration 3 (`.claude/logs/review-analysis-code-20261210-000118-pp24-jettrig-mu4-dr.md`).
    - it.1: D9 (user: no isolation), D10 (WP switch), throw on a match without decision, NominalTagProbeHistFile, Dir() guard.
    - it.2: D11 (data Step-3 exclusion follows MC's per-WP rule, token stamped + checked), Medium "regrouped" label, 0.02
      floor.
    - it.3: comments/text only.
  - /review-pipeline APPROVED at iteration 3 (`.claude/logs/review-pipeline-20261210-003858-pp24-jettrig-pipeline.md`).
    - it.1: doc options/verify section, tripwires from the TNamed, reuse-path integrity checks, SS-tree existence.
    - it.2 CRITICAL: the DEFAULT (production) path aborted under `set -e` at the PLOT_OUT assignment. It was never
      exercised, because every test set JETTRIG_DIR. Fixed (`${JETTRIG_DIR:+_devtest}`). Tested with JETTRIG_DIR unset: the
      run stops cleanly at the P1 missing-input check.
  - Stand-in final state: WP=tight full chain rc 0 (583 SS / 1711 OS Step-3 pairs, 11284 method-1 muons, tripwires 0,
    12 + 32 PNGs). WP=medium: Stages 3–4 OK (646 / 1911 pairs, round-7 veto); Stage 5 refuses the ΔR plot (R3).

- 2026-12-16 PRODUCTION RUN (skimming agent; USER 2026-12-16: run the full chain after LGD storage). Input = final skim
  (11 741 405 events, part 3 incl. the orphan recovery; skim doc R6–R8). `pipeline_pp_jettrig_trig_eff.sh`, WP=tight,
  JETTRIG_DIR unset, git 039f3e7, 04:15:55 → 04:22:22, rc 0. Run log
  `.claude/logs/pipeline-runs/pp-jettrig-trig-eff-20261216-041548.log`.
  - P1: 4 parts OK. P2: prescale branch in every part, = DB total per (run, LB) in every event (skim doc R6).
  - NTuple part 1: 6069 SS / 10929 OS pairs (mode 0), 485 / 837 (mode 1), 32 896 single muons.
  - Stage 4: method-1 single muons 463 052; Step-3 selected pairs 42 586 SS / 87 925 OS. P3 tripwires all 0.
  - P2b: matched muons 40 830, none with PS > 100 (max 50: the PS-2588 LBs of 488456 contribute no matched muon);
    N_eff/k < 0.5 in 7 / 5 of 1301 / 1266 fine cells with ≥ 5 matched muons (worst 0.43 / 0.44) → no PS domination,
    no LB exclusion needed.
  - Plots: 12 mu4 + 32 dR PNGs in `plots/pp_trigger_efficiency/jettrig_check/`. P4 /review-plot running.
  - First reading: OS, |η^pair| < 1, smallest ΔR bin: data ≈ 0.30 / 0.25 / 0.2 at pair pT 52–74 / 74–106 / 106–150 GeV,
    each close to the MC applied fit (≈ 0.28 / 0.22 / 0.2) → the MC small-ΔR suppression is CONFIRMED by data where the
    correction is large (to be quantified after review).

## Results & Observations
- R1 (stand-in) With few pairs per cell, the conditional-binomial error of a data eps_dR point can come out SMALL by
  accident. Example: 2 passing pairs with different 1/(eps1 eps2) give Var = A - R B ≈ 0, but above the fallback
  threshold. A data point at 1.14 ± 0.01 was seen. MC uses the same estimator but has large N. When reading the real
  plots, treat data points from ≲ 5 pairs as indicative. If the statistics are as thin as on the stand-in, a coarser
  dR binning for data is a USER decision (binning rule).
- R3 (2026-12-10) WP=medium: method 1/2 and the mu4 figure run. The Medium ε_ΔR figure is REFUSED, correctly, by
  DrCorrectionCrossxEvaluator, because the pp MC Medium ε_ΔR fit files are stale: pair-pT edge 8 GeV vs the canonical
  9 GeV (pre 2026-09-08). Regenerating the Medium MC ε_ΔR fits (run_dr_correction_fits.sh WPS=medium) is needed only if
  the Medium view is wanted. That is outside this doc.
- R2 (stand-in) Method-1 χ² is huge on the stand-in, as expected: muon-triggered events and a fake PS. No physics
  conclusion.

- 2026-12-10 Skim agent confirmation.
  - P1: the v2 output will be exactly `pp_2024_jettrig/data_pp24jet_part{1..4}.root`, one merged file per task, so it
    matches kJetTrigFileBatchMax = 4 and JET_PARTS = 4.
  - P2: every part carries `f_HLT_mu4_L1MU3V_prescale`.
  - Tasks 54071972/76/79/83 (code f15fb79), ETA ~2026-12-11/12. Part 4 = runs 488456, 488239 (f1529 only, so not
    duplicated) and 488210.
  - v1 test, run 488589: 846 709 events, 4224 with ≥ 2 Tight muons (pT > 4.5, |η| < 2.4), 2041 of which pass 2mu4.
  - The skim agent will report when all 4 parts are merged and validated. It considers RUNNING the pipeline outside its
    scope unless the user asks, which contradicts the original assignment that the skimming agent runs it. Who runs
    it is OPEN, for the user to decide.

- R4 (2026-12-16, D12 errors) mu4: Σ over the 24 0.1-q·η panels × charges, χ² vs the NOMINAL fit: nominal points 452/968,
  jet method 1 443/968 (was 1490/968 with the fired-only errors), jet method 2 977/956 → both jet methods agree with the
  nominal fit: NO sample bias and NO procedure bias (§3c goal met); the nominal fit may be used in (d). Worst m1 panels
  χ² 15–20/11. Method-1 k = 0 cells: error = C/n² = ⟨PS⟩/n (zero-observation scale, `plot_jettrig_mu4_compare.cxx`).
- R5 (2026-12-16, D12 errors) data ε_ΔR vs the MC applied fit (3-|η^pair| view; full table
  `plots/pp_trigger_efficiency/jettrig_check/dr/data_vs_mc_fit_pulls_tight.txt`, lines `PULLS`):
  - pair pT > 37 GeV (the large-correction region, ε_ΔR down to ≈ 0.2): AGREEMENT in every cell, χ²/ndf ≈ 1, mean pulls
    within ±0.6 (e.g. OS |η| < 1: 52–74 GeV 12.4/10, 74–106 GeV 16.4/10, 106–150 GeV 11.4/9 for ΔR < 0.5). The huge χ² of
    review it.1 (5023/10, 1927/10, 1443/8) were the fired-only error artefact.
  - DEVIATION: |η^pair| < 1, pair pT 9–37 GeV, ΔR < 0.5, data BELOW MC, both signs: OS χ² 24.1/9, 65.8/9, 19.7/10,
    23.0/10 (mean pull −1.35, −2.06, −1.21, −1.10); SS 51.4/10, 33.9/10, 19.2/10, 16.8/10 (−1.96, −1.52, −1.10, −0.98);
    weaker at 1 ≤ |η| < 2 (25.85–36.74 OS −0.99, SS −0.84; SS 18–26 −0.77). ΔR 0.5–1 plateau agrees (mean pulls ±0.6).
    Data/MC-fit ratio ≈ 0.85–0.9 in ΔR 0.15–0.45 (e.g. OS 12.8–18.2 GeV |η| < 1). → D14 investigation.
- D12 implementation: FillPPJetTrigEffHists books errC/errD (method 1: ΣPS, n; Step 3: Σ1/(ε1ε2), n on ALL pairs);
  plots use SetExpectedRatioErrors (data AND MC raw points); ratio pads (D13); legend headroom (frame 2.4); header-spacing
  fix. Reviews after it.1 SKIPPED by USER (2026-12-16, quota).

## Remaining Work
- At skim completion: P1, P2 (branch present in every v2 part), P2b, P3, P4 (skimming agent).
- Optional (only if the Medium ε_ΔR view is wanted): regenerate the pp MC Medium ε_ΔR fits (R3).

## Latest Stage
Production run + D12/D13 DONE 2026-12-16 (plots regenerated). OPEN: D14 investigation of the data < MC turn-on deficit (R5) — not started; plan proposed to the user.
