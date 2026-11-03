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

3. Task 2' (user 2026-10-19, replaces Task 2's "only if W" gate): closure of THREE alternative eps^reco procedures vs the
   nominal, same split / priors / bootstrap / views as step 2 (one filler, all procedures on the SAME half A/B):
   - P0 `coarse3D_m`  = nominal (coarse pT x coarse eta^pair x m) -- reference line.
   - P1 `fine3D_m`    = coarse pT x FINE eta^pair x m.
   - P2 `fine2D`      = coarse pT x FINE eta^pair (m-integrated).
   - P3 `coarse3D_dR` = coarse pT x coarse eta^pair x dR (`CommonEffcyConfig::dr_bins_edges_for_reco_effcy` {0,.2,.4,.6,1.0};
     truth `truth_dr` / reco `dr`).
   - FINE eta^pair = each canonical coarse cell split into equal sub-bins of width <= 0.25, DERIVED from
     `pair_eta_proj_ranges_coarse_incl_gap` (not retyped): [2,2.2] -> 0.2, all other cells -> 0.25; 18 bins; every coarse edge
     is a fine edge. (User wrote "fine q*eta binning ... as requested above" = Task 2's finer eta^pair 0.2-0.25; a pair has no
     q*eta axis -- interpretation stated to the user.)
   - Every procedure: eps = N[R_cell]/N[T_cell], same T / R (D7) definitions, Eval-like fallback 3D -> (pT, eta of that
     procedure) 2D -> inclusive, floor kMinEff. Truth denominators: inT unchanged for all procedures.
   - Views: the 3 of step 2 + fine eta^pair | coarse pT + dR | coarse pT. Plots: truth + 4 corrected (top), 4 corr/truth (ratio)
     for MC prior and data-like prior: `.../reco_binned/closure/procedures/{split_nominal,split_reweighted}/`.
   - Diagnosis plots -> no /review-plot; code -> /review-analysis-code.

## Postponed: SF lead (user 2026-10-19 "wait on SF")
Why the SFs can matter although the MC closure cannot see them: the MC closure is MC-only (no SF, no trigger) and tests only
the eps^reco_MC procedure. The MC/data ratio is MC truth / [N_data / (eps_trig * eps^reco_MC * <SF1 SF2>)]; any eta^pair shape
in a DATA-ONLY factor (SF, eps_trig) or a real data-vs-Pythia shape difference shows up there and not in the closure. F3: the
SF product is lowest (0.86) exactly where MC/data dips ([+-2,+-1.5]); removing it shrinks the W 1.18 -> ~1.07 (eyeballed).
This does NOT by itself mean the SFs are wrong: (a) correct SFs -> a genuine data/Pythia difference remains (unlikely to follow
detector structure); (b) SFs mis-applied: wrong map / WP, muon-eta convention, or double counting with the 2mu4 hybrid trigger
weight (SF1 SF2 used in pT bins 7-8). Next steps when resumed:
1. Exact numbers (not eyeballed): corrected pp data vs eta^pair per coarse pT bin with/without the SF factor and with/without
   the trigger factor, MC/data for each.
2. Audit the SF application vs the SF source: map file + WP, eta variable (muon eta vs q*eta vs pair), binning, the hybrid
   trigger weight overlap.
3. R_AA: the SFs cancel (Pb+Pb placeholder carries the pp eps^{reco,SF}) -> the R_AA W stays the R4/D4 question.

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

- **F8 (Sub-step 3, 4 eps procedures, split closure, Tight, no trigger/SF, 2026-10-19).** Same halves as F4 (2 024 047 /
  2 026 101; every procedure inclusive eps_A 0.584089). FINE eta^pair edges -2.2,-2,-1.75,...,2,2.2 (18 bins). Empty cells
  (fallback): coarse3D_m 8/288, fine3D_m 12/576, fine2D 2/144, coarse3D_dR 146/288 (high-dR x high-pT cells, kinematically
  empty: dR <~ 2m/pT); inT pairs outside any procedure's cells 0, inR 2 (all). Refactor check: coarse3D_m plots byte-size
  identical to F4. Plots `.../reco_binned/closure/procedures/{split_nominal,split_reweighted}/closure_<view>_tightWP.png`,
  views pt_in_eta, eta_in_pt, m_in_pt, etafine_in_pt, dr_in_pt. Values corrected/truth (bootstrap RMS):
  - **coarse eta^pair | pT, MC prior: all 4 procedures identical within stat** (e.g. 12.8-18 GeV central cell 0.991/0.994/
    0.994/0.991). No W in any procedure.
  - **coarse eta^pair | pT, data-like prior:** the coarse-eta procedures (m or dR third axis — identical) keep the F4 gap-cell
    prior dependence; FINE eta^pair removes most of it: central cell 9-12.8 GeV 0.980 -> 1.012, 12.8-18 GeV 0.942 -> 0.973,
    18-26 GeV 0.982 -> 0.997; [1,1.5] at 18-26 GeV 1.039 -> 1.023, at 26-37 GeV 1.059 -> 1.004; [-1.5,-1] 26-37 GeV 1.038 -> 0.983.
    fine3D_m = fine2D within 0.3 % everywhere -> the m axis adds nothing once eta^pair is fine.
  - **FINE eta^pair | pT (within-cell):** coarse-eta procedures are badly non-closing inside the gap cells, the same in both
    priors: 9-12.8 GeV [-1.25,-1] 1.19, [-1,-0.75] 0.80; central [-0.25,0]/[0,0.25] 0.61/0.61 vs outer quarters 1.40/1.42;
    up to 0.57-0.63 / 1.41-1.44 at 12.8-26 GeV. = the gap-acceptance structure inside the coarse cells (eps changes by ~x2
    within [-0.5,0.5]). It averages out in coarse cells only because MC-prior shape = MC. Fine procedures close to <= 2-5 %
    (stat) in every fine bin.
  - **dR | pT:** coarse3D_dR closes (<= 1 %); the m-based procedures fail in the kinematic-edge dR bin (0.4-0.6 at 12.8-18
    GeV: 0.90-0.91; 0.6-1.0 at 9-12.8 GeV: 0.63 +- 0.07; 0.2-0.4 at 26-37 GeV: 0.93) — low-population edges.
  - **m | pT:** all within ~2 % ; coarse3D_dR lowest m bin at 9-12.8 GeV 0.973 (0.963 rw), fine2D highest m bin 12.8-18 GeV 0.974.
  - ⇒ No procedure produces or removes a W in coarse eta^pair; the coarse-eta^pair eps carries a within-cell (gap) shape
    dependence of up to ~6 % in the gap cells under a data-like prior, cut to <= ~2-3 % by a 0.25 eta^pair binning; dR as the
    third axis behaves like m in eta^pair and closes the dR edges.

- **F9 (SF lead step 1, exact decomposition, Tight, 2026-10-19; amended after review iter 1).** New
  `fill_pp24_data_sf_decomposition.C` (subclass of RDFBasedHistFillingPP, == smoothness-filler mechanism: crossx selection /
  WP / w_trig / w_reco / lumi exactly) books every stage in ONE run on the crossx axes: raw, reco(SF), trig, trig+reco(SF),
  trig+reco(noSF), reco(noSF), with w_reco_noSF = w_reco x <SF1SF2>_cell (R_sf/R of `pair_reco_sf_cells_pp24_full.root`,
  same pre-D7 numerator as the crossx eps^{reco,SF} -> eps^{reco,SF}/eps^{reco} = R_sf/R exactly (reviewer: max diff 0);
  Eval fallback) -> `dimuon_data/pp_2024/pair_eta_smoothness/pair_eta_sf_decomposition_pp24_2mu4.root`; table
  `table_pp24_sf_decomposition.cxx` (Pythia truth `_nogap` x 1e3 / data per coarse eta^pair cell, 9-150 GeV + 8 coarse pT bins).
  - vs the crossx deliverable (`histograms_real_pairs_pp_2024_2mu4_nominal.root`, 10-13 13:01, OLD-GRL frozen NTuples):
    current NTuple (10-13 00:41) drops run 488456 LB 84-220 (509 919 vs 516 646 pairs; lumi 395.836 vs 400.412 pb^-1), and
    the bin-level differences already exist at the RAW stage (weight x lumi, no efficiency): raw 57 / trig 54 / trig+reco 53
    of 596 bins differ by > 1.2 % (max |r-1| 100 % in sparse high-pT bins). Raw: 49 of the 57 go DOWN = removing run 488456
    LB 84-220 from sparse bins (6738 pairs lost in the bin-level sum vs a total difference of 6727 = 516 646 - 509 919; the run-488456 pair count itself was not counted independently); 8 bins gain ONE pair each (e.g. pT 62-74,
    eta^pair [-1,-0.9]: 4 -> 5, +26 %) = kinematic migration in the 10-13 reprocessing; the data weight is 1 (integer counts),
    so no per-pair weight change; integrals 0.99838/0.99837/0.99836 = (509 919/516 646) x (400.412/395.836) = 0.998388
    (removal + lumi) -- the trigger-efficiency inputs are not involved (reviewer iter 3). Per coarse eta^pair cell (9-150 GeV) this run / deliverable = 0.99864/0.99861/0.99947/0.99843/0.99821/
    0.99787/0.99755/0.99845/0.99893 (spread 0.19 %) -> irrelevant for the W. All table rows below are from the ONE new run.
  - MC/data, 9-150 GeV, cells [-2.2,-2]...[2,2.2] (max/min):
    trig+recoSF 1.274/1.170/1.245/1.383/1.320/1.366/1.217/1.162/1.315 (1.190) -- = F1 within 0.25 %;
    trig+recoNoSF 1.427/1.360/1.367/1.460/1.392/1.442/1.354/1.361/1.435 (1.078);
    data-weighted <SF1SF2> 0.896/0.861/0.911/0.948/0.949/0.948/0.899/0.855/0.919 (= MC F3 values).
  - max/min with SF -> without SF per pT bin: 9-12.8 1.225 -> 1.152; 12.8-18 1.189 -> 1.103; 18-26 1.151 -> 1.101;
    26-37 1.153 -> 1.114; 37-52 1.181 -> 1.155; above: stat-dominated. Share of (max/min - 1) removed by the SF:
    32/46/33/25/14 % per pT bin, 59 % pT-integrated.
  - ⇒ the eta dependence of the SF product explains ~1/4-1/2 of the W per pT bin <= 37 GeV (14 % at 37-52 GeV; ~60 %
    pT-integrated). Residual WITHOUT
    SFs, robust part: mean MC/data of the |eta^pair| < 1 cells over the 1 < |eta^pair| < 2 cells = 1.049/1.064/1.041/1.021
    in the pT bins 9-12.8/12.8-18/18-26/26-37 GeV (with SF 1.135/1.137/1.112/1.092; pT-integrated 1.052 vs 1.132): the
    central cells stay 2-6 % high in every pT bin <= 37 GeV (26-37 GeV only ~2 sigma). The edge-cell rise (edge/forward 1.123 at 9-12.8 GeV, 1.052
    pT-integrated; 1.005/0.984/0.948 at 12.8-37 GeV) and hence the full W shape is seen only pT-integrated and at 9-12.8 GeV.
    Amplitude without SFs: max/min 1.152/1.103/1.101/1.114 per pT bin <= 37 GeV (+-5-7 %), 1.078 (+-4 %) pT-integrated.
    F3's eyeballed numbers confirmed. (Ratios: table_pp24_sf_decomposition.cxx output, cells grouped as stated.)

- **F11 (SF lead step 2, SF-source audit, 2026-10-19; subagent scratch `_sub_sf_source_audit_1.md` merged here).**
  - Config: skim `SkimCode/run_pythia_fullsim_full_sample/TrigRates_CA.py:241-252` (AthAnalysis 25.2.89),
    `CP::MuonEfficiencyScaleFactors` Medium + Tight, `CalibrationRelease = 250418_Preliminary_r24run3`, RECO SF only (no
    iso/TTVA), calibrated `Muons`; SF evaluated in `SkimCode/source/HFtrigValidation/src/TrigRates.cxx:1318-1340` only if
    quality <= WP; `pass_tight` uses the same quality bit -> WP consistent.
  - **MISCONFIGURATION (proven): the MC carries the 2022-period SFs.** No PileupReweightingTool / RandomRunNumber in the
    skim -> tool uses run 999999 (`MuonEfficiencyScaleFactors.cxx:247-259`, warning says "most recent period") -> no period
    matches -> `CollectionContainer::retrieve` (`EffiCollection.cxx:453-457`) returns the FIRST period of a list sorted by
    ascending firstRun (`:436-438`) = **2022** [423433,440613] (periods in the files: 2022, 2023, 2024 [472344,486894]).
    Log evidence `SkimCode/run_pythia_fullsim_HIJING_overlay/test_r17662/athena_r17662.log:180-191` (499 warnings).
    Independent check (orchestrator): 145 612 / 145 612 Tight muons with 5 < pT < 10 GeV in
    `muon_pairs_pythia_fullsim_pp24_no_data_resonance_cuts_mc_trig_full.root` have eff_sf_tight == SF_2022 of
    `GroupData/MuonEfficiencyCorrections/250418_Preliminary_r24run3/Reco_Tight_JPsi.root` (|diff| < 1e-5), 0 == SF_2024.
  - Physics: 2022 = NSW commissioning (KB `physics/detector/atlas_run3_muon_performance.md:93-97`: endcap data/MC < 1 in
    2022, recovered from 2023). Tight SF 1.3 < |eta| < 2.0, 2022 vs 2024 (J/psi file, pT 5-6/6-7.5/7.5-10, >= 10 Z file):
    0.906/0.927/0.929/~0.947 vs 0.963/0.985/0.996/~0.966; barrel unchanged (~0.97/0.98). J/psi map pT 5-6 GeV, other
    regions (2022 -> 2024): -2 < eta < -1.3 0.918 -> 0.956; -2.5 < eta < -2 0.906 -> 1.000; 2 < eta < 2.5 0.944 -> 1.012
    (edge cells); 1.05 < eta < 1.3 moves the OTHER way 0.977 -> 0.939. Per-muon 2022 SF < 0.95 exactly in 1.3 < |eta| < 2.0
    -> pair product 0.86-0.89 in the eta^pair [+-2,+-1.5] cells.
  - Per eta^pair cell <SF1SF2> 2024/2022 with the FULL reco signal selection (reviewer re-evaluation; its 2022 lookup
    reproduces the data-weighted <SF1SF2> to <= 0.001; pT < 5 -> [5,6) bin, pT >= 10 -> Z map):
    1.111/1.096/1.032/0.995/0.997/0.999/1.044/1.115/1.078 (the subagent's approximate-selection values were within 1.6 %).
    Estimated MC/data with 2024 SFs (nominal x ratio): 1.414/1.280/1.284/1.374/1.313/1.361/1.267/1.295/1.416 (max/min 1.117
    vs 1.19) -> the SF-induced part of the W goes; the residual of F9 (central |eta^pair| < 1 cells
    2-6 % above 1 < |eta^pair| < 2 in every pT bin <= 37 GeV; full W incl. edge rise only pT-integrated / 9-12.8 GeV) stays.
  - (F9 exactness caveat: w_reco_noSF = w_reco x <SF1SF2> is exact except for pairs floored at kMinEff or where the
    fallback level differs (R > 0 vs eps > 0); negligible -- trig+recoSF reproduces the deliverable to <= 0.25 % per cell.)
  - Other: J/psi SF file starts at 5 GeV (HistHandler.cxx:210-214 -> OutOfValidityRange below; not our setting); run3
    releases switch J/psi -> Z at 10 GeV (`MuonEfficiencyScaleFactors.cxx:168-173`); NTP stores 1 for unfilled SF at
    `PythiaFullSimExtras.c:384-394` (the `fill_pp24_fullsim_pair_reco_sf_cells.C` header cites stale lines 358-361); the
    tool's eta binning is used directly (only pT < 5 muons re-binned in 0.1 eta). pp-ref runs (~488xxx) are AFTER the 2024
    period LastRun 486894 -> no period formally covers pp-ref; SFs are 13.6 TeV high-mu, release "Preliminary".
  - No double counting: the region-B SF in `PairTrigEffCrossxEvaluator.h:208-210` is a TRIGGER SF (data T&P single-mu
    trigger eff / MC trigger eff, on offline-reconstructed probes); eff_sf_* enters the data correction only via eps^{reco,SF}.
  - Fix options (USER DECISION, not applied): (a) set RandomRunNumber (a 2024 run / PRW config) in the skim and re-skim;
    (b) recompute SFs offline from stored muon pT/eta/phi with the SF_2024 histograms (same lookup as the tool: JPsi
    (pT, eta) for 5 <= pT < 10, Z (phi, eta) for pT >= 10) -> no re-skim. Ask MCP which period for 2024 pp-ref.
    Blast radius: eps^{reco,SF} -> pp24 crossx, MC/data comparison, Pb+Pb placeholder (anchored to pp24 eps^{reco,SF})
    -> Pb+Pb crossx and R_AA (cancels in R_AA to first order). Same tool config in the overlay skims (r17662 log).

- **F10 (tag-side gap cut in the data T&P mu4 efficiency, Tight, 2026-10-19).** `plotting_codes/trig_effcy/tag_gap_study/
  fill_pp24_tp_tag_gap_variants.C` (subclass of RDFBasedHistFillingPP, FillHistogramsDimuTrigGivenMu4 selection verbatim + tag
  gap cut) → `dimuon_data/pp_2024/trig_eff_tag_gap_study/tp_tag_gap_variants_pp24_single_mu4.root`; plots
  `plots/pp_trigger_efficiency/mu4/tag_gap_study/tp_eff_vs_qeta_{pt_integrated,in_pt_bins}_tag_gap_variants.png` (q*eta =
  `eta_bins_trig_effcy`, pT = `single_mu_pt_coarse_bins`). Reproduction: probe-only variant vs nominal T&P file (09-09) den/num
  ×1.0008 (input ntuple reprocessed 10-13; ≤3 % per fine bin). Tag gap cut removes 5.7 % of T&P pairs; ε changes by ≤ 0.2 %
  in every coarse pT bin (0.7275→0.7273, 0.8227→0.8229, 0.8156→0.8162, 0.8042→0.8026) and is flat in q*eta within stat in every
  fine bin. ⇒ the tag's gap location does not bias ε^nc; NOT the W source. Side observation: inside the barrel the fine-q*eta ε
  varies 0.5–0.85 within each 0.5-wide coarse turn-on bin (the coarse q*eta fits average this structure).
  **Conclusion (user, 2026-10-20): the nominal procedure (gap cut on the PROBE only) is GOOD — a tag-side gap cut is
  unnecessary.** ε^nc is a per-probe-muon efficiency and the tag only has to fire mu4; with the passSeparated (ΔR > 0.8)
  requirement of the T&P measurement the tag's trigger RoI is decoupled from the probe, so the tag's detector location
  cannot bias the probe efficiency — confirmed by the flat tag+probe/probe ratio. Keep the nominal, no change.

- **F12 (2026-10-20, T1: SF DIRECTION AUDIT — CORRECT).** Chain: skim `TrigRates.cxx:1318-1340`
  `getEfficiencyScaleFactor` (= ε_data/ε_MC, per reco muon; zeroed on a non-Ok code) → NTP `PythiaFullSimExtras.c:391-394`
  (≤0 → 1) → `fill_pp24_fullsim_pair_reco_sf_cells.C` fills the R (numerator) leg with w·SF1·SF2 (T unweighted) →
  `build_pp24_fullsim_pair_reco_eff_reco_binned.C(true)` → ε^{reco,SF} = Σ_R w SF1SF2 / N[T] = ε_MC·⟨SF1SF2⟩ →
  `RDFBasedHistFillingPP.cxx:421-426` w_reco = 1/ε^{reco,SF} on data. I.e. the MC efficiency is MULTIPLIED by the SF
  (correct; dividing would be the wrong way). Numeric (Tight, `pair_reco_sf_cells_pp24_full.root`): ⟨SF1SF2⟩ over R =
  R_sf/R = 0.9148 (over R∧T 0.9150); ε^{reco,SF} = 0.541527 vs the D7 ε^reco 0.584097 → ratio 0.927 = 0.9148 × 1.0134, the
  1.0134 = R/(R∧T) out-of-T feed-in of the PRE-D7 numerator ε^{reco,SF} still uses (Context line 15; reviewer-corrected).
  SF < 1 → smaller ε → larger data correction. Only the period (2022 instead of 2024, F11) is wrong.
- **F13 (2026-10-20, T2: SF kinematics + q·η plot).** SF variables (tool): per reco muon, SIGNED η × pT (J/ψ map,
  5 ≤ pT < 10 GeV) or η × φ (Z map, pT ≥ 10 GeV); pT < 5 GeV → our nearest-valid [5,6) GeV SF at η (D5). NO charge, NO
  pair variable; pair-pT dependence enters only through the muon pT. New diagnosis macro
  `plotting_codes/reco_effcy/reco_binned/plot_pp24_fullsim_muon_reco_sf_vs_qeta.C` (R-leg muons of the SF-cells filler,
  applied SF incl. substitution, x = q·η on `makeEtaTrigEffcyBinning(1)`, μ+/μ−) →
  `pythia_fullsim_full_sample/plots/pp24_reco_effcy_plots/tight/signal_region/all_os/reco_binned/sf_diagnosis/
  sf_vs_qeta_in_{pair_pt,mu_pt}_tightWP.png`. Read off: barrel |qη| < 1.05 ≈ 0.97–0.98; endcap 1.3 < |qη| < 2.0
  0.91–0.93 at pT^pair < 18 GeV rising to ≈ 0.94 above 26 GeV (muon pT 4.5–8: 0.915, 14–25: 0.945); 2.0–2.4 0.93–0.98;
  [1.05,1.3] 0.98–0.99. (Panels: muons with pT^μ ≥ 100 GeV / pairs with pT^pair ≥ 150 GeV fall outside the axis.) μ+ vs μ− differ only where the map is η-asymmetric (e.g. qη ∈ [1.05,1.3], [−2.4,−2]) — mirror
  of SF(η), not a charge dependence.
- **F14 (2026-10-20, T3: STRICT same-sample closure).** `fill_pp24_fullsim_reco_eff_split_closure.C(true,true)` +
  `plot_..._split_closure.cxx(true,true)` (new `strict_same_sample` switch: ε and closure on the SAME full sample, MC prior,
  nominal coarse3D_m) → `reco_eff/closure/pair_reco_eff_split_closure_pp24_full_tightWP_strict_same_sample.root`, plots
  `.../reco_binned/closure/strict_same_sample/closure_{eta_in_pt,m_in_pt,pt_in_eta}_tightWP.png`. 4 050 148 pairs, inclusive
  ε 0.584097 (= production product). η^pair | pT: corrected/truth = 1 to ≲ 1e-13 in every cell of pT bins 1–7 (m | pT
  likewise; MT summation order) — FLAT. Only exception 105.5–150 GeV: η^pair cells [−2.2,−2] / [2,2.2] = 0.4 / 0.5 and m bins 0 / 2 = 0.991 /
  0.988, all from 3 (pT,η,m) cells with 1–2 truth pairs and ZERO reco pairs (ε = 0 → truth unrecoverable; negligible).
  pT_bins_150 view (2 sub-bins per coarse cell, not cell-aligned): lowest coarse cell 0.90–0.94 / 1.04–1.07 (the within-cell
  pT turn-on of F4), higher sub-bins 0.94–1.05, low-stat high-pT edge sub-bins 0–1.85; coarse-cell sums close to 9e-15
  except the zero-reco cells. Bootstrap RMS ~0 below 74 GeV; 0.8 % at 74–105.5 GeV × [−2.2,−2]; at 105.5–150 GeV 2.6–5.3 % in the closing 1 < |η^pair| < 2 cells (~0 for |η^pair| < 1),
  22 % / 40 % in the two zero-reco cells, ≤ 1.2 % in m (each replica rebuilds its own ε → low-stat 3D cells fall back; plotter convention: replica with truth 0 → r = 0).
- **F15 (2026-10-27, SF_2024 working assumption + SF diagnosis with gap-window muons).** No release covers the pp-ref runs
  488210–488589 (every Run-3 reco release's 2024 period ends at 486894; open-ended periods exist only in Run 2 / early-2022
  releases); newest reco release `251211_Preliminary_r24run3` = 250418 for Reco_{Tight,Medium}_{JPsi,Z} (md5). User: SF_2024 =
  working assumption, offline (roadmap Q2.7, REVISIT with MCP). NEW `Utilities/MuonRecoSFMap.h` (J/ψ map pT < 10 GeV with pT < 5
  clamped into [5,6); Z map (φ, η) ≥ 10 GeV): with period 2022 it reproduces the stored `eff_sf_tight` in all pT ≥ 5 GeV muons
  (4.87M Tight / 5.30M Medium, both legs, max |Δ| = 0) — no re-skim needed. `plot_pp24_fullsim_muon_reco_sf_vs_qeta.C(tight, period)` now keeps the q·η
  gap-window muons (selection = `sig_reco_nogap`, |η^pair| < 2.2 kept; the 2022 plots of F13 had excluded them) → `.../reco_binned/sf_diagnosis/
  {2022,2024}/sf_vs_qeta_in_{pair_pt,mu_pt}_tightWP.png` (old top-level F13 PNGs deleted). Map values (Tight; η edges −2.5,−2,
  −1.3,−1.05,−0.1,0.1,1.05,1.3,2,2.5): J/ψ [5,6) 2022: 0.906 0.918 1.003 0.975 0.984 0.971 0.977 0.906 0.944 → 2024: 1.000 0.956
  0.966 0.966 0.975 0.969 0.939 0.963 1.012; Z φ-avg 2022: 0.969 0.945 0.982 0.986 0.974 0.984 0.984 0.947 0.970 → 2024: 0.984
  0.972 0.987 0.982 0.980 0.982 0.988 0.966 0.981. Reading: every step in SF(q·η) sits on a map η edge (the maps are 9-bin
  piecewise constant in η), i.e. at or next to the gap windows. 2024 removes the big 2022 features — the 1.3<|η|<2 endcap dip
  (2022 J/ψ 0.906–0.918 / Z 0.945, ~6–7 % below barrel → 2024 0.956–0.963 / 0.966–0.972, 1–2 %) and the 2022 crack bin
  |η|<0.1 (J/ψ 1.034 at 6–7.5 GeV) — but keeps smaller steps: |η| > 2 is ABOVE the barrel in 2024 for the J/ψ map (0.990–1.035 vs barrel
  0.964–0.983, up to +6 %; Z ≈ barrel), and the J/ψ 1.05<η<1.3 bin is 0.939 at 5–6 GeV (−3 %, η > 0 only). 2022 J/ψ also jumps by up to 10 % between
  adjacent pT columns (e.g. −2.5<η<−2: 0.906 → 0.997); 2024 ≤ 3.5 %.

## Ruled Out
- Tag-side detector-gap location in the data T&P single-muon ε (F10): ≤ 0.2 % effect.
- Choice of eps^reco procedure (fine eta^pair 3D/2D, dR instead of m) as the W source (F8): all close identically in coarse eta^pair.
- Coarse η^pair averaging of ε^reco as the W source (F4): no W in the split closure with either prior; prior effect ≤ 5 %, confined
  to the gap cells.
- (S1) gap cuts on the MC partner of the pp MC/data comparison.
- (S2) stale Pb+Pb reco placeholder in R_AA.

**2026-11-03 PLOT LAYOUT CHANGE (user; `mu4_low_pt_interp_dr_fine_pt.md`):** in `closure/no_plateau_correction/` the cross-section's own hybrid weight is now the DEFAULT figure (`closure_pair_pt_*.png`, `eta_mass_views/`), booked for BOTH versions (all-OS + signal); the dR-fit-only cascade moved to `closure/no_plateau_correction/dR_fit_only/` (same filenames, + `eta_mass_views/`). `eta_mass_views_crossx_hybrid/` is RETIRED — every reference to it below is superseded. Same layout in `mc_based_ptfine/`.

## Latest Stage
- **2026-10-27 (b) — PLAN (user): SF-motivated q·η binning for the SF diagnosis plots.** The F15 plots used the T&P trigger
  axis `makeEtaTrigEffcyBinning(1)` (not SF-motivated). The SF is piecewise constant in signed η on the MCP maps' 9 η bins
  (edges ±2.5, ±2, ±1.3, ±1.05, ±0.1; identical for J/ψ and Z maps; symmetric, so the same edges in q·η = ±η): it can only
  change at those edges. New axis = the map's own η edges, read from the histogram via `MuonRecoSFMap::EtaEdges()` (throws if
  J/ψ and Z edges differ; never retyped); drawn as step histograms (μ+ solid, μ− dashed); gap windows still shaded. Both
  periods rerun. Code → /review-analysis-code; diagnosis → no /review-plot.
  **DONE 2026-10-27 (/review-analysis-code PASS iter 1; reviewer reproduced the 4.5–8 GeV panel from the map × pT mix to
  ~0.001).** Same PNG paths (`sf_diagnosis/{2022,2024}/`). 2022: one clean endcap step 1.3<|qη|<2 (0.91–0.95). 2024: dip gone;
  |qη| > 2 above barrel and a −3 % [1.05,1.3] bin (μ+ at +qη, μ− at −qη; η > 0 only) at low pT, both fading by pT^pair ≈ 18 GeV.
- **2026-10-27 — PLAN (user): SF_2024 = WORKING ASSUMPTION; replot the SF diagnosis first (NOT yet crossx / R_AA).**
  Facts (checked 2026-10-27): newest reco-SF release `251211_Preliminary_r24run3` (Reco_{Tight,Medium}_{JPsi,Z} md5-identical
  to the skim's `250418_Preliminary_r24run3`); periods 2022 [423433,440613], 2023 [448996,461002], 2024 [472344,486894];
  pp-ref runs 488210–488589 lie in NO period (tool would again fall back to 2022) → no release covers pp-ref; SF_2024 adopted
  offline as the working assumption (user), to be revisited with MCP (roadmap Q2.7). No re-skim: the offline map lookup
  with the stored m.pt/eta/phi reproduced the stored eff_sf_tight in 400k/400k muons (2022 maps; switch at 10 GeV).
  Steps: (1) NEW `Utilities/MuonRecoSFMap.h` — loads SF_<period> of Reco_<WP>_{JPsi,Z}.root (one release/period constant),
  Eval(pT, η, φ): pT < 10 → J/ψ map (η, pT), pT < 5 clamped into [5,6) (= D5 substitution); pT ≥ 10 → Z map (φ, η); throws
  outside the map. (2) `plot_pp24_fullsim_muon_reco_sf_vs_qeta.C`: period switch 2022 (= stored eff_sf + sf_lookup, as
  applied now) / 2024 (map); output suffix `_sf2022` / `_sf2024`; **selection = the SF-cells no-gap R leg `sig_reco_nogap`** (user: include
  the q·η gap-window muons, otherwise the discontinuity check is misleading; |η^pair| < 2.2 KEPT — reviewer iter 1: the user
  asked only for the gap windows); gap windows shaded from
  `ParamsSet::single_mu_fiducial_gap_cuts`. (3) Compare 2022 vs 2024 at the map edges / gap windows. Diagnosis plots → no
  /review-plot; code → /review-analysis-code. (4) Roadmap Q2.7 + status ledger: SF_2024 working assumption, REVISIT.
  **DONE 2026-10-27 (F15; /review-analysis-code APPROVED iter 2).** NEXT: propagate SF_2024 to ε^{reco,SF} → pp crossx → R_AA
  (user go-ahead pending).
- **2026-10-20 — PLAN (user, 3 tasks; 2022→2024 SF fix stays a later TO-DO):**
  (T1) audit the DIRECTION of the reco-SF application: SF = ε_data/ε_MC must MULTIPLY the MC efficiency
  (ε^{reco,SF} = Σ_R w·SF1SF2 / Σ_T w; data weight 1/ε^{reco,SF}) — trace the SF from the NTP branch
  (eff_sf_tight) through `fill_pp24_fullsim_pair_reco_sf_cells.C` / the evaluator into the crossx weight.
  (T2) state the SF kinematic variables (tool: per-muon signed η, pT (J/ψ map 5–10 GeV) / φ (Z map ≥ 10 GeV); no
  charge, no pair variable) and plot the APPLIED per-muon SF (eff_sf_tight, = SF_2022) vs q·η on the fine T&P axis
  `eta_bins_trig_effcy`, panels = coarse pair-pT bins (`pair_pt_coarse_bins`) + pT-integrated, series μ+/μ−; reco
  signal-selected Tight muons of the pp24 fullsim full-sample pair ntuple (ntuple-processing output), MC weight.
  (T3) strict closure: ε^reco from the FULL sample, closure on the SAME full sample, MC prior (no reweight), nominal
  coarse3D_m procedure; view η^pair | coarse pT (+ pT | η^pair). Expected exactly 1 (algebraic identity) — diagnosis plot.
  Diagnosis plots → no /review-plot; code changes → /review-analysis-code.
  **DONE 2026-10-20 (F12–F14; /review-analysis-code APPROVED iter 4).** T1: SF applied the CORRECT way (multiplies ε_MC);
  T3: strict closure flat to ≲1e-13 in every pT bin except zero-reco cells at 105–150 GeV. NEXT (user TO-DO): 2022→2024 SF fix.
- 2026-10-19: SF lead RESUMED and DONE (F9, F11; /review-investigation APPROVED iter 5). Conclusion: the MC reco SFs are the
  2022-period SFs (skim sets no RandomRunNumber) -> endcap 1.3<|eta|<2 SFs too low -> ~1/4-1/2 of the pp MC/data W; a
  residual (central cells 2-6 % high vs 1<|eta^pair|<2) remains without SFs. NEXT = USER DECISION: SF fix (re-skim with a
  2024 RandomRunNumber, or offline 2024-SF recomputation; ask MCP which period covers pp-ref) and the residual-W follow-up.
- **2026-10-19 (c) — DONE (F10). PLAN was: data T&P single-muon mu4 efficiency with the gap cut on TAG AND PROBE (user request).**
  Nominal (round 8) = probe-only gap cut (`RDFBasedHistFillingPP::FillHistogramsDimuTrigGivenMu4`, `apply_fiducial_gap_cut`).
  Variant = also reject pairs whose TAG (the mu4-passing muon) has q*eta in `ParamsSet::single_mu_fiducial_gap_cuts`.
  Diagnosis filler `plotting_codes/trig_effcy/tag_gap_study/fill_pp24_tp_tag_gap_variants.C` = subclass of
  RDFBasedHistFillingPP (trigger_mode 1, Tight; same df_ss/df_op, tight filter, tag/probe assignment both orderings, probe
  defs, probe gap cut, `passSeparated`, den = tag passes mu4, num = + pass2mu4) — both variants in ONE event loop on the
  current ntuple `muon_pairs_pp_2024_single_mu4_mindR_0_02_res_cut_v2.root` (10-13, new GRL; nominal file is 09-09 old-GRL
  → reproduction check of the probe-only variant vs `histograms_real_pairs_pp_2024_single_mu4_coarse_q_eta_bin_qeta_fid.root`,
  differences must be GRL-sized). Axes: q*eta = `eta_bins_trig_effcy` (the T&P fine axis), pT = `ParamsSet::single_mu_pt_coarse_bins`
  {4.5,8,14,25,100} (4 log-like bins; canonical, not re-invented). Charges summed (q*eta folds them), SS+OS summed as nominal.
  Plots (diagnosis, no /review-plot): ε vs q*eta pT-integrated (1 PNG) and per pT bin (1 PNG, 4 subplots), both variants overlaid,
  → `dimuon_data/plots/pp_trigger_efficiency/mu4/tag_gap_study/`. "pair eta dependence" in the request read as q*eta (single-muon ε).
- 2026-10-19: user: RESUME the SF lead ("Postponed: SF lead" steps 1-2). PLAN: (a) locate where <SF1 SF2> enters the pp
  crossx correction (reco weight ε^{reco,SF}, and the 2mu4 hybrid trigger weight) and the SF source map/WP/eta variable;
  (b) exact per-coarse-cell (η^pair, coarse pT) corrected pp data with/without the SF factor and with/without the trigger
  factor vs MC truth (no eyeballing); (c) audit SF application. Via /review-investigation. IN PROGRESS.
- 2026-10-19: user: postpone SF (written above); run Task 2' (Sub-step 3: P1 fine3D_m, P2 fine2D, P3 coarse3D_dR closures).
  Files: `fill_pp24_fullsim_reco_eff_split_closure.C` (generalised to procedures P0-P3, same output file),
  `plot_pp24_fullsim_reco_eff_split_closure.cxx` (+ procedures/ plots). DONE (F8); /review-analysis-code PASS iter 1 (INFO only). Note: TWO fine eta^pair axes coexist by design — 0.1
  (`PairEtaFineSmoothnessBins`, data-like reweight weights only) and the <= 0.25 procedure/view axis (derived from the coarse
  cells); never mix them. Next: user decision (SF lead postponed; see "Postponed: SF lead").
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
