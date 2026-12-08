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
4. **Binning (USER 2026-12-07, proposal A):** N_trk^{HI Tight} edges 0, 450, 900, 1100, 1300, 1550, 1800, 2000, 2250, 2550, ∞
   (10 bins, [lo, hi)). Single source: `MuonObjectsParamsAndHelpers/PbPbRecoEffNtrkBins.h` (`PbPbRecoEffNtrkEdges()`); never retyped.
   Product / plot tag `_ntrk<lo>_<hi>` (last `_ntrk2550_inf`). No centrality cut on the MC (the N_trk axis replaces it; MC support
   N ≤ 3500 → the last bin is effectively [2550, 3500)).
5. **Application (data, later — not in this doc).** A data pair takes the ε of the N_trk bin of its event's N_trk^{HI Tight}.
6. **Closure.** Same strict / split (MC prior, data-like η^pair rw) closures as before, per N_trk bin; the rw target = Pb+Pb data
   23–26 summed in the SAME N_trk bin (crossx selection incl. its FCal 0–80 % acceptance, weight·w_trig).
   The MC class has no centrality cut, so MC [0, 450) contains FCal > 80 % events that the data target lacks; by construction
   (the D18 weight matches the MC N_trk to data 0–80 %; the target only shapes η^pair inside cells).
7. **Negative constraints.** Trigger efficiencies stay centrality-binned (user). No propagation to crossx / R_AA in this doc unless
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
- DD3 (step 4): new sample key `overlay_ntrk` (FULL overlay, bin index = N_trk bin) in `pair_reco_eff_sample_cfg.h`; the key
  `overlay` (occupancy-centrality classes) is KEPT unchanged and frozen: the current Pb+Pb crossx reads its `_sf_..._ctr*` products
  (RDFBasedHistFillingPbPb.cxx), as do the D17 study / pt-binning comparison. Overlay entry points get `binning = "ntrk"` (default)
  | "ctr"; the driver's recoeff stage loops over the 10 N_trk bins. Reason: replace without breaking the crossx consumers before
  propagation (a separate user decision).
- DD4: the TRUTH-binned legs for N_trk bins (TH3D `h_truth_{dr,minv}_effcy_vs_truth_pair_eta_coarse_vs_truth_pair_pt_coarse_op_ntrk*`,
  identical filters / axes to RDFBasedHistFillingPythiaFullsimOverlay) are filled by the migration filler into the migration file
  (axes verified against the RDF file's centrality legs), not by the RDF overlay class. Reason: the RDF overlay hist file is shared
  by other consumers stamped on the c050 tag; refilling it on the full tag would break them. The migration-vs-legs closure is then
  same-filler; independent check = Σ_bins of the migration T / R cells vs the study filler (DD1).
- DD5: weights tag for the reco chain = `frozen20261125_sumkde_full` (user), exported by the driver for the recoeff stage.
- DD6: backup = COPY of every overlay FULL reco-eff ROOT product (`reco_eff/*hijing_overlay_pbpb24_full_ctr*`, closure/) to
  `reco_eff/backup_ctr_occupancy_20261207/` (originals stay: crossx reads them) and MOVE of the plot dirs
  `plots/reco_eff_pair/tight/ctr*` to `plots/reco_eff_pair/backup_ctr_occupancy_20261207/`.

## Implementation Plan
1. Study filler + plotters (steps 1–2), D18 weight. — DONE 2026-12-07
2. Binning proposal (step 3) from the cell-statistics census + ε(N_trk) shape. — DONE, → USER (R2)
3. (approved 2026-12-07, A) step 4 (§4–§6): (a) PbPbRecoEffNtrkBins.h + sample key overlay_ntrk + class-generic provenance in
   cfg/builders/plotters; migration filler N_trk filter + truth legs (DD4); split/strict closure filter; data rw target per N_trk bin
   (fill_pbpb_data_pair_eta_smoothness.C, 4 years + combine); driver recoeff stage (DD3, DD5); /review-analysis-code (§2–§6).
   (b) backup (DD6); (c) run: data target, driver STAGES=recoeff; independent check vs study; (d) N_trk-vs-centrality comparison
   plot; /review-plot; (e) docs + commit.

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

### 2026-12-07 step 4a–b (code + tests + backup)
- Code (uncommitted until review): PbPbRecoEffNtrkBins.h (new); pair_reco_eff_sample_cfg.h key `overlay_ntrk`, event-class fields
  (class_kind/col/lo/hi/key/text/prov, ClassFilter, OverlayRecoEffKey, rdf_hist_path); migration core ClassFilter + DD4 truth TH3D legs
  (+ definition marker); entry points `binning` arg (default "ntrk"); provenance generalized in builders / plotters / SF cells (legacy
  strings unchanged); split closure filler/plotter binning arg; data rw target filler books the 10 N_trk classes (+ ntrk_bins TNamed,
  combine check).
- Tests (scratch `/tmp/claude-101379/s/965181130209/scratchpad/ntrk_test/`, full tag): bin 9 (≥ 2550) full chain rc 0; TH3D legs vs
  cell sums ≤ 6e-16; inclusive ε tight truth-binned 0.344204, reco-binned 0.35089 ± 0.00440 (518/540 cells). Legacy `overlay` ctr0_5
  migration (default tag) == production to 1.3e-15, TNamed identical. Data 2024 target: counts/raw ctr hists identical to 11-12
  production, `trig` differs ≤ 22 % (crossx trigger weight changed since 11-12); Σ N_trk-class counts = Σ ctr counts (30454).
- Data: every year has `ntrk_HItight` (Int_t). ⟨N_trk⟩ in FCal 0–5 %: 2023 2651, 2024 2534, 2025 2462, 2026 2492 (2023 +4.6 %
  vs 2024) → the N_trk binning assigns each year's events by their own occupancy (an argument FOR value binning).
- Backup (DD6): 55 ROOT products → `reco_eff/backup_ctr_occupancy_20261207/` (copies; originals kept), 24 closure files →
  `.../closure/`; 336 PNGs (ctr*) MOVED to `plots/reco_eff_pair/backup_ctr_occupancy_20261207/tight/`; data rw targets copied to
  `/usatlas/u/yuhanguo/usatlasdata/dimuon_data/pbpb_combined_reco_eff_rw/backup_pre_ntrk_20261207/`.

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
2026-12-07: USER approved proposal A → step 4 (plan item 3). Waiting for session "nTrk HITight data/MC matching centrality range"
to commit its uncommitted D29 edits (OverlayEventGeometryWeight.h, run_pbpb_overlay_mc_efficiencies.sh) before touching them;
meanwhile code in plotting_codes/reco_effcy/ + the new header.
2026-12-07: steps 1–3 DONE (R1, R2). WAITING FOR THE USER: approve an N_trk binning (proposal A 10 bins / B 9 bins / other).
Step 4 then: single-source N_trk edges; migration / truth-binned (RDF overlay class legs) / reco-binned / closure per N_trk bin;
reco chain on tag frozen20261125_sumkde_full (supersedes D29's "reco stays on c050" for the reco chain); backup old products.
