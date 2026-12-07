# Pb+Pb pair reco efficiency binned in N_trk^{HI Tight} (replaces occupancy-centrality classes)

Mode: **IMPLEMENTATION**. Opened 2026-12-07 (session "pbpb reco effcy nTrk binned"). Parent:
`pbpb_overlay_full_efficiencies.md` (reco-eff chain §2 "Pair reco", §3e, D17, D26, D29); weights:
`hijing_overlay_pbpb24_full_sample_ntp_qa.md` D18 (full-range N_trk weight, tag `frozen20261125_sumkde_full`).

## Objective
User 2026-12-07: the Pb+Pb pair reconstruction efficiency is driven by the inner-detector occupancy, and HIJING's
N_trk^{HI Tight}–FCal ΣE_T correlation differs from data → bin the Pb+Pb reco efficiency in N_trk^{HI Tight} VALUE intervals
(not centrality percentiles). Trigger efficiencies keep the centrality binning (L1 = MS only; mu4 data-driven). Every plot uses
the D18 full-range N_trk weight (data FCal 0–80 %, MC no centrality cut).
1. HIJING-overlay N_trk^{HI Tight} distribution per Pythia-truth-matched Tight reco pair in the reco fiducial (statistics aid).
2. N_trk dependence of the reco efficiency, truth- and reco-binned (one subdirectory each), subplots in pair-pT bins and in η^pair
   bins (2 × 2 PNGs).
3. Propose an N_trk binning (~10 bins, ≥ 8): enough statistics per (N_trk bin × 3D (pT, η^pair, m) cell), fine enough for the
   physical N_trk dependence; non-uniform allowed (coarser at low N_trk).
4. **WAIT for user approval of the binning**; then back up the old results, re-derive the reco efficiencies (truth + reco binned)
   and the reco-eff closure in the N_trk bins, with the D18 weight.

## Physics Procedure
1. **Motivation.** Muon reconstruction (ID track + MS, combined) loses efficiency through ID occupancy; the event-level occupancy
   proxy is N_trk^{HI Tight} (pair-level `ntrk_HItight`, = trk_numqual[3]). FCal ΣE_T (3.1 < |η| < 4.9) does not enter muon
   reconstruction (ntp_qa D15). Binning in N_trk VALUES makes the efficiency a function of the quantity that drives it, so a data
   event is assigned the efficiency of its own occupancy irrespective of the HIJING FCal–N_trk mismatch.
2. **Efficiency.** Per N_trk bin k (ε evaluated on MC pairs with ntrk_HItight ∈ [N_k, N_{k+1})):
   truth-binned ε_k(pT, η^pair, ΔR) = N[T ∧ R]/N[T] (truth cell); reco-binned ε_k,j = N[R_j]/N[T_j] per reco 3D cell
   j = (pT, η^pair, m) (D11 numerator = all R pairs reco-binned in j, truth anywhere) — the existing definitions
   (pbpb_overlay_full_efficiencies.md §2), only the event class changes from occupancy centrality to an N_trk interval.
   T = truth signal region with truth (pT, η^pair, m) in the axes; R = pair_pass_tight && reco signal selection incl. gap cuts.
   Axes: pT = ParamsSet::pair_pt_reco_effcy_bins (reco-binned) / pair_pt_coarse_bins (truth-binned), η^pair =
   CommonEffcyConfig::pair_eta_proj_ranges_coarse_incl_gap, m = ParamsSet::SignalMinvRecoEffcyBins(), ΔR = dr_bins_edges_for_reco_effcy.
3. **Weight.** w = NTP weight × OverlayEvGeo::Factor with tag `frozen20261125_sumkde_full` (vertex-z D7c × N_trk D18). Within one
   N_trk bin the N_trk weight reshapes the MC N_trk distribution to data's, so the bin-averaged ε matches the data population.
4. **Application (data).** A data pair takes the ε of the N_trk bin of its event's N_trk^{HI Tight}. The N_trk binning is ONE
   canonical vector (single source, to be added to ParamsSet / the overlay config after approval); never retyped.
5. **Negative constraints.** Trigger efficiencies stay centrality-binned (user). No propagation to crossx / R_AA in this doc unless
   requested. No HIJING muons (truth-seeded Pythia pairs only). Never re-invent pT / η^pair / m axes. Binning change only after
   user approval (step 4 gate).

## Autonomy Contract
None (step 4 is gated on user approval).

## Design Decisions
- DD1: steps 1–3 use a STUDY filler (`plotting_codes/reco_effcy_ntrk_binning/`, outside the driver's ACLiC dirs because session
  "nTrk full-range weight" runs run_pbpb_overlay_mc_efficiencies.sh now) that reuses the migration core's cut expressions
  (ParamsSet::SignalMinvCutExpr / SignalPairPtCutExpr, RecoGapCutExpr) and OverlayEvGeo::ApplyPair on the NTP pair tree
  `muon_pair_tree_sign2` — ntuple-processing output, no raw NTUP. It fills (N_trk fine axis) × (3D cell) sums of w and w² for
  T (truth cell), TR (truth cell) and R (reco cell), so any candidate binning can be scored offline.
- DD2: steps 1–2 plots = DIAGNOSIS (made to choose a binning; not applied) → no /review-plot; step-4 products → reviews.

## Implementation Plan
1. Study filler + plotters (steps 1–2), D18 weight. — DONE 2026-12-07
2. Binning proposal (step 3) from the cell-statistics census + ε(N_trk) shape. — DONE, → USER (R2)
3. (after approval) chain code: N_trk-binned migration / truth-binned / reco-binned / closure; /review-analysis-code; backup; rerun;
   /review-plot.

## Progress Log
### 2026-12-07 steps 1–3 (study; diagnosis plots, DD2)
- Code: `plotting_codes/reco_effcy_ntrk_binning/fill_overlay_reco_eff_ntrk_study.C` (OVERLAY_EVGEO_WEIGHT=frozen20261125_sumkde_full,
  throws for another tag; 85 s) → `/usatlas/u/yuhanguo/usatlasdata/pythia_fullsim_hijing_overlay_full_sample/reco_eff/ntrk_binning_study/reco_eff_ntrk_study_hists.root`
  (h2_{T,R}_minv: N_trk 10-track bins × reco-binned 3D cell (15 × 9 × 4 = 540); h2_{T,TR}_dr: × truth-binned (8 coarse pT × 9 η × 4 ΔR = 288);
  h_ntrk_R; stamp + axes); 0 R pairs outside N_trk [0, 4000). `plot_overlay_reco_eff_ntrk_study.cxx(nexpl, edges_csv, plots, subdir)`:
  step-1/2 PNGs + `census.txt` (per N_trk bin: total Kish N_eff(T), inclusive ε, per-cell Kish N_eff min / median / #<100, T-yield
  fraction in cells with N_eff < 100, min N_eff per fine pT bin).
- Plots (/usatlas/u/yuhanguo/usatlasdata/pythia_fullsim_hijing_overlay_full_sample/plots/reco_eff_pair_ntrk_binning_study/): `ntrk_distribution_tight_reco_pairs.png` (step 1); `{truth,reco}_binned/eff_vs_ntrk_in_pair_{pt,eta}_bins.png`
  (step 2, 20 exploratory equal-T-population bins, NOT a proposal); `proposal_10bins/{truth,reco}_binned/...` (same on the proposed axis).
  Error bars: binomial-like with weights (exact for TR ⊂ T; approximate for the reco-binned R/T ratio).

## Results & Observations
### R1 — ε_reco(N_trk) shape (step 2)
- PLATEAU for N_trk ≲ 900 (inclusive ε 0.455–0.465 over 0–870 in the 20 exploratory bins), then a near-LINEAR decrease to 0.353 at
  N_trk 2540–3500: slope ≈ −0.006 / 100 tracks absolute (≈ −1.3 % / 100 tracks relative), same pattern in every pair-pT and η^pair
  panel, truth- and reco-binned (steepest in the barrel |η^pair| < 1). The occupancy 50 % edge sits at N 315, 30 % at 851 → the
  plateau = occupancy 30–80 %; all the dependence lives in 0–30 % (N 851–3500).
- Statistics (step 1): the weighted (data-like) distribution peaks at N 1700–2300, but the Kish N_eff per 50 tracks peaks at N 250–500
  (MC over-produces peripheral events, weights < 1 there) and falls to ~3.5k / 50 trk at 2400 and ~1k at 3000 → the central end is
  the statistics-limiting region.
### R2 — binning proposal (step 3) → USER
- Census (`census.txt`), per-cell Kish N_eff of the reco-binned 3D cells (540): CURRENT 6 occupancy classes: median cell N_eff
  53 (50–80 %) / 132 / 90 / 89 / 64 / 50 (0–5 %); T-yield fraction in cells with N_eff < 100: 0.46 / 0.09 / 0.17 / 0.17 / 0.42 / 0.63.
  Any ~10-bin split therefore puts every bin near the statistics of today's 0–5 % class (the worst one); the fine-pT 3D reco cells
  are already statistics-limited now.
- Rule used: (i) the plateau N < 900 (flat within ≈ 0.01) gets 2 bins; (ii) above 900 equal statistics (sum of per-cell N_eff
  partitioned equally), rounded to 50 tracks; (iii) last bin open up to the MC support (N ≤ 3500).
- **Proposal A (10 bins): 0, 450, 900, 1100, 1300, 1550, 1800, 2000, 2250, 2550, ∞.** Median cell N_eff 103 / 109 / 44 / 38 / 37 /
  35 / 34 / 42 / 31 / 24; total Kish N_eff(T) 61.7k / 61.3k / 26.3k / 21.0k / 20.9k / 19.5k / 17.4k / 21.1k / 15.6k / 12.0k (current
  0–5 %: 25.6k). Bin-to-bin step in inclusive ε ≈ 0.010–0.02 above 900 (≈ 3σ_stat of the inclusive ε per bin).
- Proposal B (9 bins, more statistics at the central end): 0, 450, 900, 1100, 1350, 1650, 1950, 2150, 2500, ∞. Median cell N_eff
  103 / 109 / 44 / 44 / 42 / 49 / 35 / 41 / 28.
- Within a bin ε varies linearly by ≲ 0.015 (250 tracks × slope); the bin value is the average over the MC N_trk distribution,
  which the D18 weight makes data-like, so no first-order bias from the bin width.

## Remaining Work

## Latest Stage
2026-12-07: steps 1–3 DONE (R1, R2). WAITING FOR THE USER: approve an N_trk binning (proposal A 10 bins / B 9 bins / other).
Step 4 then: single-source N_trk edges; migration / truth-binned (RDF overlay class legs) / reco-binned / closure per N_trk bin;
reco chain on tag frozen20261125_sumkde_full (supersedes D29's "reco stays on c050" for the reco chain); backup old products.
