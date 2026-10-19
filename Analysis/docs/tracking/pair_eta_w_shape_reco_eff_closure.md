# η^pair W-shape in pp MC/data and R_AA: reco-eff coarse-η averaging, closure test

**Created:** 2026-10-14 · **Mode:** Investigation · Related: `crossx_raa_reco_binned_propagation_20261013.md` (R4),
`pair_reco_eff_bin_by_bin_reco_binned.md` (R2–R4)

## Objective
User 2026-10-14: the pp MC/data ratio (signal family, OS) and R_AA (OS−SS) show a W-shape vs η^pair (R_AA 10–20 %:
<0.3 → ~0.45). Both should be flat. Is averaging the 3D reco efficiency over the coarse η^pair cells valid?
Sanity checks (S1: MC partner has no gap cuts? S2: R_AA uses the pp24-anchored Pb+Pb placeholder?), then
Task 1: MC closure (truth-in-T ∧ reco-matched ∧ reco fiducial, corrected by bin-by-bin ε^reco, vs truth T; no trigger)
in pair pT | η^pair, η^pair | pT, m | pT; Task 2 (only if W in the closure): finer η^pair (0.2–0.25), 3D and m-integrated 2D.

## Context
- ε^reco_j = N[R_j]/N[T_j] on (pair_pt_coarse_bins × pair_eta_proj_ranges_coarse_incl_gap × SignalMinvRecoEffcyBins);
  crossx applies ε^{reco,SF} (SF product, pre-D7).
- Existing closure (reco-binned doc step 6): per coarse cell corrected-R = T to ≤ 5.8e-15 — exact BY CONSTRUCTION when the
  closure sample = the ε sample and plotted bins are unions of ε cells. Within-cell (fine 0.1 η) sculpting R2.

## Sub-steps
1. S1/S2 sanity checks — DONE.
2. Task 1 closure — DONE (F4). split + nominal AND split + data-like reweighted (user 2026-10-14). Plan:
   - Split: event-level hash of (pTHat, QHard, mHat) (no event-number leaf in the pair tree; same-event pairs → same half).
     Half A → ε_A on the canonical coarse 3D cells (D7 numerator), evaluated like `PairRecoEffRecoBinnedEvaluator::Eval`
     (3D → m-integrated 2D → inclusive fallback, floor kMinEff). Half B = closure sample.
   - Selection/definitions VERBATIM from `fill_pp24_fullsim_pair_eta_smoothness_closure.C` (= migration filler; ntuple-processing
     output `muon_pairs_pythia_fullsim_pp24_no_data_resonance_cuts_full.root`, tree sign2, `weight`). No trigger, no SF.
   - Truth = Σ_{T∈B} w·weight (truth coords); corrected = Σ_{R∈B} w·weight/ε_A(reco cell) (reco coords).
     Variant nominal: w = 1. Variant reweighted: w = w_k(truth coarse-pT group, truth fine η^pair 0.1) ∝ D_k/R_{B,k},
     D_k = pp24 data trigger-corrected fine η^pair (`pair_eta_smoothness_pp24_2mu4.root` h_pair_eta_fine_trig_pt*), groups as §3d
     (pT bins ≥ index 4 merged); w = 1 where N_eff(R_{B,k}) < 20 or D_k ≤ 0; normalised so each coarse (pT group, η) cell keeps
     Σ w T = Σ T (pure within-cell shape change).
   - Views: pair pT (ParamsSet::pT_bins_150) | coarse η^pair; coarse η^pair | coarse pT; m (SignalMinvRecoEffcyBins) | coarse pT.
   - Errors: 50 Poisson(1) bootstrap replicas (event-seeded; ε_A rebuilt per replica) → RMS of each ratio and of reweighted/nominal.
   - Outputs: ROOT `pythia_fullsim_full_sample/reco_eff/closure/pair_reco_eff_split_closure_pp24_full_tightWP.root`; plots
     `pythia_fullsim_full_sample/plots/pp24_reco_effcy_plots/tight/signal_region/all_os/reco_binned/closure/{split_nominal,split_reweighted,comparison}/`.
     Diagnosis plots (investigation) → /review-plot exempt; code → /review-analysis-code (provenance).

## Accumulated Findings
- **F1 (S1 = YES, MC correct).** MC partner `_single_b/_op_pass_signal_truth_nogap` = `pass_signal_truth` (truth mass window +
  truth pair pT, `RDFBasedHistFillingPythiaFullsim.cxx:320-321`) ∧ |truth η^pair| < 2.2 (`:339-340`); no gap windows. Plotters
  `plot_mc_data_compr_signal.cxx`, `plot_mc_data_pair_pt_in_eta.cxx` read `_nogap`. `pair_eta_mc_data_compr.png` (10-13 14:09)
  shows OS MC/data W: ≈1.28/1.17/1.25/1.38/1.32/1.37/1.22/1.17/1.31 (single-b, read off the plot); SS MC/data has NO W
  (0.84/0.70/0.66/0.68/0.60/0.67/0.67/0.67/0.82).
- **F2 (S2 = YES).** `RDFBasedHistFillingPbPb.cxx:1013,1103` → `PbPbRecoEffPair` (C_Run2 × ε^{reco,SF}, D4). R_AA PNGs 10-13 20:50
  (after all Pb+Pb hist refills: 23 at 20:29 new part6 NTuple, 24/25/26 at 13:01–13:03). R_AA vs η^pair W in every centrality.
  Known cause (R4 of the propagation doc): Pb+Pb data η^pair reco/selection shape ≠ pp (same-trigger test ×1.33), D4 copies the
  pp η shape into Pb+Pb; ε^reco itself cancels in R_AA (AA/pp ⟨w_reco⟩ flat in η).
- **F3 (lead, pp).** SF product ⟨SF1SF2⟩ per coarse η^pair cell (Tight, all pT, `pair_reco_sf_cells_pp24_full.root`):
  0.895/0.861/0.911/0.948/0.949/0.948/0.900/0.855/0.918. ε_noSF 0.650/0.804/0.456/0.663/0.480/0.663/0.453/0.801/0.646.
  MC/data ÷ (1/SF) — i.e. the MC/data without the SF factor — ≈ 1.43/1.36/1.37/1.46/1.39/1.45/1.36/1.37/1.43: the
  η-dependence of the SFs accounts for most of the pp W (contrast 1.18 → ≈1.07). MC-only closure (no SF) cannot see it.

- **F4 (Task 1, split closure, Tight, no trigger, no SF).** `fill_pp24_fullsim_reco_eff_split_closure.C` +
  `plot_pp24_fullsim_reco_eff_split_closure.cxx` → `reco_eff/closure/pair_reco_eff_split_closure_pp24_full_tightWP.root`, plots
  `pythia_fullsim_full_sample/plots/pp24_reco_effcy_plots/tight/signal_region/all_os/reco_binned/closure/{split_nominal,split_reweighted,comparison}/` (plot dir from `PairRecoEffSample::PlotDir`; first run wrote to a stray `dimuon_data/plots/` tree, fixed + removed 2026-10-15).
  Split by hash(m1.ev_num, weight) (pair-level pTHat/QHard/mHat are 0 in this ntuple): 2 024 047 / 2 026 101 pairs; ε_A inclusive
  0.584089 (full 0.58410); 8/288 3D cells fall back; 5/220 fine reweight bins at w = 1.
  - η^pair | pT, MC prior: flat within bootstrap stat in every pT bin (≤ 37 GeV: |r−1| ≲ 1–2 % at 0.7–2 % stat; > 52 GeV stat-dominated). **NO W.**
  - Data-like within-cell prior / MC prior: only the gap cells move. Central [−0.5,0.5]: 0.972 / 0.950 / 0.975 (pT bins 0–2), ≈1.00 above;
    [±1.5,±1]: +0.05 … +3 % (to +6–8 % > 25 GeV, stat); edges +0.5–1.5 %; [±1,±0.5], [±2,±1.5]: ≤ 0.5 %. Consistent with §3d of the
    reco-binned doc (central +4.5 %). A central-cell dip ≤ 5 %, NOT the W (data W peaks at [±1,±0.5], dips at [1,2]).
  - m | pT: flat, MC prior; data-like prior shifts by ≤ 1 % (uniform in m).
  - pT (pT_bins_150) | η, MC prior: first fine bin 0.90–0.94, second 1.02–1.08 in EVERY η panel, ≈1 above → the coarse pT cell
    9–12.79 GeV averages a steep ε(pT) turn-on (reco pT > 9 threshold / migration); prior-independent, η-independent. Affects the
    crossx pT_bins_150 view of the lowest pT cell (−8 % / +5 %); not the η^pair W.
  - ⇒ Task 2 (finer η^pair ε) criterion "W in the closure" is NOT met.

- **F5 (R_AA W vs pair pT, 2026-10-15).** New `RAA_plotting.cxx` mode 5 (`PlotPairEtaInPtPanels`) →
  `plots/single_b_analysis/RAA/raa_pair_eta_in_pair_pt_subplots_pbpb23_24_25_26_combined_pp24_2mu4.png` (8 coarse pair-pT
  panels × 6 centrality series, coarse η^pair panels, per-panel y range ≥ 1.2). The W (maxima at |η^pair| ∈ [0.5,1], minima
  at [1,2] and in the central cell) is present with similar relative amplitude in EVERY pT bin 9–36.7 GeV and every
  centrality (e.g. 0–5 %, 9–12.8 GeV: ≈0.21/0.20/0.28/0.29/0.21/0.27/0.26/0.18/0.24 read off the plot); 36.7–52.2 GeV still
  shows the [1,2] dip; above 52 GeV stat-dominated. ⇒ the R_AA W is NOT a pT-localized effect (consistent with an
  η-only factor such as the D4 placeholder η shape, R4).

- **F5b (2026-10-19, user):** mode 5 re-laid-out — ONE PNG PER CENTRALITY
  (`raa_pair_eta_in_pair_pt_subplots_ctr<lo>_<hi>_pbpb23_24_25_26_combined_pp24_2mu4.png`, 6 files), fixed R_AA range 0–1.5 in every
  panel, off-scale points as edge arrows; the combined 6-series PNG of F5 removed (superseded). Same content/conclusion as F5.
- **F6 (MC 2mu4 trigger closure vs η^pair and m, 2026-10-15).** `FillMCTrigEffClosure.cxx` now also books
  (pT_bins_150 × SignalMinvRecoEffcyBins) TH2Ds `h_closure_signal_minv_*` (signal version; integrals = the (pT,η) books to
  1e-15); new `plot_mc_trig_eff_closure_eta_mass.cxx` (pipeline Stage 3b) → `plots/pp_trigger_efficiency/mc_based/closure/
  {no_plateau_correction,no_plateau_correction_9_paireta_bin}/eta_mass_views/closure_{pair_eta_all_opposite_sign,
  pair_eta_single_b_signal_cuts,minv_single_b_signal_cuts}.png` (panel 0 = 9–150 GeV, panels 1–8 = coarse pT bins).
  Tight, delivered cascade, `nocorr` (default 3-|η| fold), pT-integrated C per coarse η^pair cell:
  signal 0.963/1.001/0.974/0.979/1.014/0.991/0.973/0.999/1.008 (±0.002–0.008); all-OS 1.002/1.003/0.982/0.983/1.022/0.987/
  0.975/1.002/1.027. `nocorr_9eta` signal 0.979/1.007/0.984/0.973/1.031/0.978/0.968/1.004/0.999. vs m (signal):
  0.989/0.994/0.994/0.997. Per-pT panels ≤ 37 GeV within ~±3 %; > 52 GeV stat-dominated. ⇒ trigger non-closure is a
  ≤ 3 % structure (gap cells [±1.5,±1] low, central cell high) — NOT the ~10–15 % W of MC/data or R_AA, and flat in mass.
  Medium WP NOT produced: its Step-3 fit files predate the 9 GeV pair-pT edge (cascade evaluator throws "pair-pT edge 0 is
  8 ... stale fit file") — needs the Medium Step-3 refit upstream.

- **F7 (closure with the cross-section's hybrid trigger weight, 2026-10-15).** Series `crossx_hybrid` (plan 2026-10-15 (b)),
  Tight, signal version → `.../closure/no_plateau_correction/eta_mass_views_crossx_hybrid/closure_{pair_eta,minv}_single_b_signal_cuts.png`.
  Evaluator census: region A 332 540 pairs, region B 782 (1 on the D1 ptmerge fallback cell), 0 outside, 0 capped; polyu primary in
  the 3 forward OS cells (pT bins 2–4 × |η| [2.0,2.2)); region-B ε^pair 0.22/0.55/0.44 ([74,106) × |η| groups), 0.23/0.43/0.44 (D1).
  pT-integrated C per coarse η^pair cell: 0.995/1.001/0.974/0.979/1.014/0.991/0.973/0.999/1.042 (±0.002–0.008) — vs the cascade
  series only the two |η^pair| > 2 cells move (0.963→0.995, 1.008→1.042: the forward polynomial cells), the rest identical to 1e-3.
  vs m: 0.990/0.995/0.995/0.998. Region-B panels: per signed η cell 0.8–1.15 (74–106) and 0.4–2.3 (106–150, ≤ 100 raw pairs per
  cell), stat-dominated; ε^pair is measured on this same MC per |η| group, so only the within-group η/m shape is tested there.
  ⇒ same conclusion as F6: the trigger weight is not the W source.

## Ruled Out
- Coarse η^pair averaging of ε^reco as the W source (F4): no W in the split closure with either prior; prior effect ≤ 5 %, confined
  to the gap cells.
- (S1) gap cuts on the MC partner of the pp MC/data comparison.
- (S2) stale Pb+Pb reco placeholder in R_AA.

## Latest Stage
- **2026-10-15 — W-shape debug plot set (user request). PLAN (before work):**
  (P1) MC 2mu4 trigger-eff closure (`mc_trig_eff_closure.md` procedure, unchanged weights/selection): add closure
  C vs η^pair (9 coarse panels `pair_eta_proj_ranges_coarse_incl_gap`) and C vs m_μμ, each pair-pT-integrated and in the
  8 coarse pair-pT bins (`pair_pt_coarse_bins`; = 2:1 groups of the existing pT_bins_150 axis). η views = projections of the
  existing (pT_bins_150 × η) closure TH2Ds (no new filling). Mass: NEW (pT_bins_150 × SignalMinvRecoEffcyBins) TH2Ds in
  `FillMCTrigEffClosure.cxx`, signal version (B) only (user 2026-10-15; all-OS version has no mass window).
  Blocked until session "MC trigger efficiency plots cleanup" finishes its closure refactor (same files).
  (P2) R_AA vs η^pair (coarse panels) in the 8 coarse pair-pT bins: new `RAA_plotting.cxx` mode 5, one PNG, 8 subplots,
  6 centrality series each (user 2026-10-15 layout). Diagnosis plots → /review-plot exempt; code is a plotting-only change.
  DONE 2026-10-15 (F5, F6): R_AA W is pT-independent up to ~37 GeV; trigger closure ≤ 3 % in η^pair, flat in m → trigger
  correction is not the W source. Open: Medium-WP closure (stale Medium Step-3 fits).
- **2026-10-15 (b) — PLAN: closure with the CROSS-SECTION's hybrid weight (user request).** New series `crossx_hybrid` in
  `FillMCTrigEffClosure.cxx` = `PairTrigEffCrossxEvaluator::Eval` (the crossx object itself) with the single-muon inputs
  = ε_MC (closure D4: self-contained) → region A [9,74.24) = ε_MC1 ε_MC2 ε_ΔR^crossx (expo; polyu primary in the 3 forward OS
  cells; interp fallback), region B [74.24,150) = ε^pair_MC (sig window, nomerge; D1 ptmerge fallback for the refused cell) ×
  SF1SF2 ≡ 1 (ε_MC/ε_MC), cap 1. Booked only in the crossx mode file (`nocorr`), signal version (pair eff is a signal-window
  quantity, kPairEffVersion), on (pT, η^pair) and (pT, m). Plots → `.../closure/no_plateau_correction/eta_mass_views_crossx_hybrid/`.
  DONE (F7).
2026-10-14: S1/S2 done (both YES → the W's are real). Task 1 as specified (same MC sample, coarse cell-aligned bins) closes
EXACTLY by construction (algebraic identity) → asked the user how to make the closure non-trivial before running.
 - 2026-10-14: user approved running BOTH split+nominal and split+reweighted (separate subdirs). DONE (F4): no W → Task 2 not
  triggered; next (user decision): W investigation — pp lead F3 (SF η-dependence), R_AA known R4 (D4 placeholder η shape);
  side finding: lowest coarse pT cell vs pT_bins_150 (F4).
- 2026-10-14: user chose "split + reweighted if needed" and asked why and how to reweight (prior dependence of the
  bin-by-bin factor); explanation given, awaiting go-ahead. Note: §3d of the reco-binned doc already estimated the
  data-shape effect per coarse cell (central +4.5 %, others ≤ 1.2 %, all pT).
