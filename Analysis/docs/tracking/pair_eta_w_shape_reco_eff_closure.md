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
     `plots/pp24_reco_effcy_plots/tight/signal_region/all_os/reco_binned/closure/{split_nominal,split_reweighted,comparison}/`.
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
  `plots/pp24_reco_effcy_plots/tight/signal_region/all_os/reco_binned/closure/{split_nominal,split_reweighted,comparison}/`.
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

## Ruled Out
- Coarse η^pair averaging of ε^reco as the W source (F4): no W in the split closure with either prior; prior effect ≤ 5 %, confined
  to the gap cells.
- (S1) gap cuts on the MC partner of the pp MC/data comparison.
- (S2) stale Pb+Pb reco placeholder in R_AA.

## Latest Stage
2026-10-14: S1/S2 done (both YES → the W's are real). Task 1 as specified (same MC sample, coarse cell-aligned bins) closes
EXACTLY by construction (algebraic identity) → asked the user how to make the closure non-trivial before running.
 - 2026-10-14: user approved running BOTH split+nominal and split+reweighted (separate subdirs). DONE (F4): no W → Task 2 not
  triggered; next (user decision): W investigation — pp lead F3 (SF η-dependence), R_AA known R4 (D4 placeholder η shape);
  side finding: lowest coarse pT cell vs pT_bins_150 (F4).
- 2026-10-14: user chose "split + reweighted if needed" and asked why and how to reweight (prior dependence of the
  bin-by-bin factor); explanation given, awaiting go-ahead. Note: §3d of the reco-binned doc already estimated the
  data-shape effect per coarse cell (central +4.5 %, others ≤ 1.2 %, all pT).
