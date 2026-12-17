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

8. **MAIN PROCEDURE = 2+1D (USER 2026-12-16, D-2p1, Pb+Pb only; pp unaffected).** Given the large statistical fluctuations of the
   overlay-derived 3+1D cells and the negligible m_μμ dependence (R8), the Pb+Pb reco efficiency is m-INTEGRATED: ε_k(pT, η^pair)
   = Σ_m N[R]/Σ_m N[T] (D11 numerator) per N_trk class, ln-pT interpolated. The m-binned 3+1D becomes a SYSTEMATIC variation.
   (crossx still reads the 3+1D `_sf_` products until a propagation is requested.)
9. **N_trk-SMOOTHED 2+1D (study, 2026-12-16, "smooth"; to be compared with plain 2+1D by closure).** Factorized because the
   (pT, η^pair, N_trk-class) cells lack the statistics for a smoothing in N_trk per (pT, η^pair) cell:
   (a) η^pair-integrated, per fine reco pT bin i (pair_pt_reco_effcy_bins): ε(i, N) = N[R]/N[T] in 100-track N_trk bins over the
       full class range; SMOOTH HINGE (softplus, DD12) fit ε_s(i, N) = a_i − b_i · s · ln(1 + exp((N − N0)/s)) (→ a_i plateau for
       N ≪ N0, linear a_i − b_i (N − N0) for N ≫ N0, transition width s; s → 0 = the former hard hinge), N0 AND s SHARED by all
       pT bins (one joint weighted-LS fit: scan (N0, s), (a_i, b_i) linear LS at each grid point; USER 2026-12-16), GoF per pT bin.
   (b) η^pair shape per (pT bin i, N_trk class k), NOT smoothed: r(η | i, k) = ε_k(i, η)/ε_k(i), ε_k(i) = Σ_η N[R]/Σ_η N[T] of the
       SAME class → Σ_η N[T](i,η,k) ε_k(i,η)/Σ_η N[T](i,η,k) = ε_k(i): r is a pure shape, normalization from (a). (Exact up to cells with T > 0, R = 0 or T = 0, R > 0 (D11 migration-in), where r := 1;
       negligible at the current statistics.)
   (c) node value ε_n(i, η, N, k) = ε_s(i, N) · r(η | i, k); per pair: N = its OWN ntrk_HItight (continuous), k = its class;
       ln-pT interpolation between the same N[R]-weighted ln-pT nodes as plain 2+1D (only the node values differ), fallback
       r := 1 for an empty (i, η, k) cell, floor kMinEff, cap 1.
   Normalization check: per (i, k), Σ_T ε_n / Σ_T 1 = ⟨ε_s(i, N)⟩_k, which equals ε_k(i) up to the smoothing residual
   (= what the strict closure measures).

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

- DD7 (USER 2026-12-16): Pb+Pb reco eff MAIN = 2+1D m-integrated (§8); 3+1D m-binned = systematic. pp unaffected. Reason: overlay
  3+1D cells statistics-limited (R4/R8 Jensen excess up to +10 %), m dependence ≲ 4.5 % (≤ 8 % top class, R8).
- DD8 (USER 2026-12-16): N_trk smoothing = hinge with ONE shared break N0 (fit to 100-track bins, not to the 10 class points);
  smoothed part evaluated at the pair's own N_trk; η^pair shape from the 10 canonical classes (§9).
- DD9 (2026-12-16): the smoothed-vs-plain closure needs all classes at once (the fit spans N_trk) → NEW all-class filler
  `fill_overlay_reco_eff_ntrk_smooth_closure.C` (does not touch the per-class closure filler the rerun session runs); nom prior only;
  views on the canonical coarse pT (pair_pt_coarse_bins) × coarse η^pair × N_trk class.
- DD10 (USER 2026-12-16): per-N_trk-class plot subdirectories move from `reco_eff_pair/<wp>/ntrk<lo>_<hi>/` to
  `reco_eff_pair/<wp>/ntrk_binned/ntrk<lo>_<hi>/` (PairRecoEffSample::PlotDir, class_kind ntrk); ntrk_dependence_pt_eta η^pair lines
  regrouped barrel |η^pair| < 1 / endcap 1–2.2 (signed coarse cells kept, from pair_eta_proj_ranges_coarse_incl_gap).
- DD12 (USER 2026-12-16): the hard hinge (plateau + line, kink at N0) → SMOOTH HINGE (softplus) a_i − b_i s ln(1 + e^{(N−N0)/s}),
  (N0, s) shared, grid N0 100–2500 step 5, s 25–1000 step 25 (refit per bootstrap replica). Old: hinge = s → 0 limit. Reason (user):
  no sharp edge at N0; physics: the occupancy loss sets in gradually, and the test fit points prefer s ≈ 250–400 (Δχ² ≈ −5 vs the kink,
  old inputs) — the kink forced ε flat up to N0 although ε already falls below it (the ±1 % class-level strict residual).
- DD11 (USER 2026-12-16): ntrk_dependence_pt_eta NOMINAL = ε/⟨ε⟩ (⟨ε⟩ = inclusive ΣN[R]/ΣN[T] of the (pT, η^pair) bin over N_trk
  classes; errors σ_ε/⟨ε⟩), plain ε moved to `unnormalized/`; new `ntrk_dependence_pt/` (η^pair-integrated over the 9 cells, same
  normalization, 2×2 subplots of 4 pT bins).

## Implementation Plan
1. Study filler + plotters (steps 1–2), D18 weight. — DONE 2026-12-07
2. Binning proposal (step 3) from the cell-statistics census + ε(N_trk) shape. — DONE, → USER (R2)
3. (approved 2026-12-07, A) step 4 (§4–§6): (a) PbPbRecoEffNtrkBins.h + sample key overlay_ntrk + class-generic provenance in
   cfg/builders/plotters; migration filler N_trk filter + truth legs (DD4); split/strict closure filter; data rw target per N_trk bin
   (fill_pbpb_data_pair_eta_smoothness.C, 4 years + combine); driver recoeff stage (DD3, DD5); /review-analysis-code (§2–§6).
   (b) backup (DD6); (c) run: data target, driver STAGES=recoeff; independent check vs study; (d) N_trk-vs-centrality comparison
   plot; /review-plot; (e) docs + commit.

5. (2026-12-16, user) (a) record DD7; (b) ntrk_dependence_pt_eta barrel/endcap grouping + PlotDir ntrk_binned (DD10);
   (c) new-skim status of the N_trk-dependence plots (rerun doc `hijing_overlay_full_rerun_20261215.md` regenerates them);
   (d) §9 smoothed 2+1D: filler (split + strict, bootstrap) + plotter (closure smooth vs plain 2+1D; N_trk dependence in pT
   subplots, in η^pair subplots, per-pT-bin subdirs) → /review-analysis-code (§8, §9), /review-plot; stat-uncertainty report.
   Final numbers on the NEW skim/weights (frozen20261215_sumkde_full) once the rerun session delivers them; dev/test on the old.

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

### 2026-12-07 step 4a review + 4c launch
- /review-analysis-code APPROVED it.2 (`.claude/logs/review-analysis-code-20261207-201803-pbpb-reco-eff-ntrk.md`; it.1: legacy
  truth-builder suffix, missing weights-tag guard → `PbPbRecoEffNtrk::kWeightsTag` + throw in GetPairRecoEffSample("overlay_ntrk"),
  TEST default binning → "" (= ntrk FULL / ctr TEST); it.2 INFO IsZombie added). Legacy ctr0_5 truth + migration products rebuilt
  from the new code == production (TNamed identical, hist diff ≤ 1.3e-15). Committed.
- Driver NOT edited (session "nTrk HITight data/MC matching centrality range" holds uncommitted edits; message held/expired
  undelivered). Its recoeff stage now fails loudly (tag guard) instead of mis-weighting. Production via the standalone runner
  `pipelines/run_pbpb_overlay_ntrk_recoeff_interim.sh` (= driver recoeff commands per N_trk class, driver lock, tag
  from kWeightsTag; data rw target 23–26 + combine first), logs `pipelines/logs_pbpb_overlay_eff/<ts>_ntrk_recoeff/`.

### 2026-12-07 step 4c–d (production + checks)
- Runner log `pipelines/logs_pbpb_overlay_eff/20261207_203259_ntrk_recoeff/` (113 steps ok, 18 min): data rw target 2023–26 refilled
  (432 histograms per year = 6 ctr + 10 N_trk classes × (1 + 8 pT panels) × 3 weights) + combined; per class migration / truth /
  reco-binned / plots / strict + split closures. Products `reco_eff/{pair_bin_migration,pair_reco_eff,pair_reco_eff_reco_binned}_hijing_overlay_pbpb24_full_ntrk<lo>_<hi>.root`,
  `reco_eff/closure/pair_reco_eff_split_closure_..._ntrk*_tightWP[_strict_same_sample].root`; 530 PNGs in `plots/reco_eff_pair/tight/ntrk*/`.
- Independent check (scratch indep.C): Σ over the 10 classes of the migration T / R_tight cells == the study filler's (N_trk × cell)
  maps, max rel diff 9e-16 (two independent fillers, same NTP + weights).
- Comparison plots `plots/reco_eff_pair/ntrk_vs_centrality_comparison/` (plot_reco_eff_ntrk_vs_ctr_compare.cxx).

### 2026-12-08 vertex-z split (user request; DIAGNOSIS, DD2)
- Filler `fill_overlay_reco_eff_ntrk_study.C(out, split_vtxz = true)` (opt-in; default output unchanged) → per-z maps `_vz<i>` +
  `h3_T_comp_vz` + `vtxz_mm` in `/usatlas/u/yuhanguo/usatlasdata/pythia_fullsim_hijing_overlay_full_sample/reco_eff/ntrk_binning_study/reco_eff_ntrk_vtxz_study_hists.root`
  (102 s). Checks: Σ_z of every per-z map == the all-z map (max rel 6.7e-16); 0 pairs with ev_cfg_vtxz outside [0, 5); T entries per z
  182k/194k/190k/181k/171k. Missing (slice, beam, b) production groups (present at another z): z −71.2: 7 (b 0–5 fm, slices 0–2), −28.5: 0,
  −4.8: 1, +18.9: 2, +61.6: 6.
- Plotter NEW `plot_overlay_reco_eff_ntrk_vtxz.cxx` → 40 PNGs `/usatlas/u/yuhanguo/usatlasdata/pythia_fullsim_hijing_overlay_full_sample/plots/reco_eff_pair_vtxz_split/ntrk<lo>_<hi>/{reco,truth}_binned/eff_vs_pair_{pt_in_pair_eta,eta_in_pair_pt}_bins.png`
  + `summary.txt` (inclusive ε per z, z-consistency χ²). Points need Kish N_eff(T) ≥ 10.
- Null test (scratch, not kept): same filler/plotter with the split variable `rdfentry_ % 5` (random 5-way partition, all z mixed).

### 2026-12-08 study plots: adopted N_trk classes drawn (user request; DIAGNOSIS, DD2)
- `plot_overlay_reco_eff_ntrk_study.cxx` (edges read from `PbPbRecoEffNtrkBins.h`, never retyped): step-1
  `ntrk_distribution_tight_reco_pairs.png` keeps the gray occupancy-centrality lines and adds the distribution averaged over the 10
  N_trk classes (red histogram; last open class closed at the MC support) + red class edges in the Kish-N_eff pad; step-2 alternatives
  `{truth,reco}_binned/eff_vs_ntrk_in_pair_{pt,eta}_bins_ntrk_edges.png` = same 20 exploratory points with red N_trk class edges in
  place of the occupancy edges. Originals unchanged; `census.txt` restored after the rerun (the plotter appends to it).
- Reco-binned pT panels also on the canonical 8 coarse pair-pT bins (pt_coarse_edges = pair_pt_coarse_bins; the 15 fine
  reco-binned pT cells nest inside them, summed per coarse bin; 3 × 3 layout for presentation): `reco_binned/eff_vs_ntrk_in_pair_pt_coarse_bins[_ntrk_edges].png`
  and `proposal_10bins/reco_binned/eff_vs_ntrk_in_pair_pt_coarse_bins.png` (edges from PbPbRecoEffNtrkBins.h, open class closed at
  4000 as before). Truth-binned pT panels were already on the 8 coarse bins. Panels ≥ 25.85 GeV (1:1 fine = coarse) identical to the 15-panel plots.

- 2026-12-10 PROPAGATED (USER 2026-12-10, crossx_raa_propagation_20261210.md): SF_2024 products per N_trk class built and read by the Pb+Pb crossx (lookup by the event's ntrk_HItight). Builder fix DD6: write_nodes now includes overlay_ntrk (the 12-07 products were CELL-WISE; SF products rebuilt interpolated; MC-only ntrk products still cell-wise until the next production). R4 excess not corrected (USER: later, offline). Effect on the Pb+Pb yield: +1.2 % (0–5 %) … −0.5 % (50–80 %).

### 2026-12-15 denominator statistics CSV + 2+1D (m-integrated) procedure vs 3+1D (user request)
- CSV `table_overlay_reco_eff_ntrk_denominator_stats.C` → `/usatlas/u/yuhanguo/usatlasdata/pythia_fullsim_hijing_overlay_full_sample/reco_eff/ntrk_binning_study/reco_eff_ntrk_denominator_stats.csv`
  (columns = 10 N_trk classes, rows raw_count / N_effective of T; Σw == ∫h_NT of every reco-binned product, built-in check).
- Closure filler `fill_overlay_fullsim_reco_eff_split_closure.C` opt-in `with_minv_integrated` (header (7)) → procedure `ptfine2D_interp`,
  outputs `reco_eff/closure/pair_reco_eff_split_closure_hijing_overlay_pbpb24_full_ntrk*_tightWP[_strict_same_sample]_with2D.root`
  (10 classes × strict/split; production files without `_with2D` untouched; the 3+1D histograms in `_with2D` == production to 2e-16).
- Plotter NEW `plot_overlay_fullsim_reco_eff_2d_vs_3d_closure.cxx` → 92 PNGs + `summary_tightWP.txt` in
  `/usatlas/u/yuhanguo/usatlasdata/pythia_fullsim_hijing_overlay_full_sample/plots/reco_eff_pair/tight/ntrk_2d_vs_3d_closure/`
  ({split_nominal,strict_same_sample}/closure_{pt_in_eta,ptfine_in_eta,eta_in_pt,m_in_pt}_ntrk*.png, closure_vs_ntrk_class, eps/).
- /review-analysis-code APPROVED it.2 (`.claude/logs/review-analysis-code-20261215-113638-ntrk-2d-vs-3d-reco-eff.md`; it.1 WARNING: unchecked
  ofstream → fixed; INFO: table throws if OVERLAY_EVGEO_STUDY set). Results → R8.
- /review-plot APPROVED it.2 (`.claude/logs/review-plot-20261215-114700-ntrk-2d-vs-3d-closure.md`; it.1 WARNING: ε > 1 cells hidden by the
  fixed 0–1 y range → y max 1.2 + off-scale arrows; m labels %.4g).

### 2026-12-15 (b) merged N_trk study classes (user request)
- Filler `fill_overlay_fullsim_reco_eff_split_closure.C` opt-in `ctr_bin_last` (header (8)): merged class [Lo(ctr_bin), Hi(ctr_bin_last)),
  tag `_ntrk1800_2250` / `_ntrk2250_inf`, D_k = Σ member data histograms, per-member closure views `_member_ntrk<lo>_<hi>`; runs (6,7) and (8,9)
  × strict/split with `with_minv_integrated` → `reco_eff/closure/pair_reco_eff_split_closure_hijing_overlay_pbpb24_full_ntrk{1800_2250,2250_inf}_tightWP[_strict_same_sample]_with2D.root`
  (pairs 562358 / 449321; subset test: member integrals sum exactly to the merged ones).
- NEW plotter `plot_overlay_fullsim_reco_eff_ntrk_merged_closure.cxx` → 50 PNGs + `summary_tightWP.txt` in
  `<overlay FULL>/plots/reco_eff_pair/tight/ntrk_merged_closure/{split_nominal,strict_same_sample}/` (closure_summary, closure_<view>_<pop>).
- Cosmetic: TGraphErrors line width 2 in this plotter and in `plot_overlay_fullsim_reco_eff_2d_vs_3d_closure.cxx` (width-1 vertical error bars
  render partly black in the batch PNG; reproduced in a scratch test); ntrk_2d_vs_3d_closure/ re-rendered, summary txt byte-identical.
- /review-analysis-code APPROVED it.1 (`.claude/logs/review-analysis-code-20261215-131959-ntrk-merged-class-closure.md`; INFO applied after: edge
  self-check of the requested ranges, plain-text txt labels — numbers unchanged). /review-plot APPROVED it.1
  (`.claude/logs/review-plot-20261215-131959-ntrk-merged-class-closure.md`, INFO only). Results → R9.

### 2026-12-16 Implementation Plan 5 (session "hijing overlay reco eff smoothing")
- (a) DD7 recorded (§8). (b) DD10: `pair_reco_eff_sample_cfg.h` PlotDir → `<wp>/ntrk_binned/ntrk<lo>_<hi>/` for class_kind ntrk; the 10
  existing class dirs MOVED to `plots/reco_eff_pair/tight/ntrk_binned/`; `plot_reco_eff_ntrk_in_pt_eta_bins.cxx` rows = barrel
  (|η^pair| < 1, 3 cells) / endcap (6 cells), edge 1 checked against the canonical axis; re-rendered on the CURRENT (old-skim) products.
- (c) New-skim status (2026-12-16 ~17:00): NOT updated — the rerun (`hijing_overlay_full_rerun_20261215.md`) is at its NTP step (3 Condor
  jobs left), weights tag frozen20261215_sumkde_full not derived yet; its step 5 reruns plot_reco_eff_ntrk_in_pt_eta_bins + the study
  plots (pair-pT bins) on the new inputs.
- (d) NEW `fill_overlay_reco_eff_ntrk_smooth_closure.C` (all classes, 100 s) + `plot_overlay_reco_eff_ntrk_smooth_closure.cxx`. TEST on the
  OLD inputs (b0to12 NTP, frozen20261125): plain2D == the per-class ptfine2D_interp `_with2D` closure per cell to 7.5e-15 (all 10 classes).
  Hinge fit (full sample) N0 = 765 ± 71 (bootstrap), χ²/ndf 24.6/31 … 53.6/27 over the 15 pT bins; split half N0 = 810.
  Integrated closure split plain 1.0046 / smooth 1.0074; strict 1.0001 / 1.0019; per class strict smooth 0.990–1.012 (hinge residual).
  ε relative bootstrap rms (full sample, median over (pT fine, η) cells) plain → smooth: 0.056 → 0.055 ([0,450)) … 0.141 → 0.136 (> 2549);
  η-integrated level 0.016–0.047 → 0.008–0.021. → the unsmoothed η shape (step 2) keeps the cell-level statistical uncertainty
  essentially unchanged (−3…−6 %); step 3 (interpolation) does not change it (same nodes).
- /review-analysis-code APPROVED it.2 (`.claude/logs/review-analysis-code-20261216-174127-ntrk-smooth-2p1-closure.md`). it.1 WARNINGs:
  fit-point σ ignored the D11 migration-in (R\T) term → σ² = Σ_{R∩T} w²(1−e)² + Σ_{T\R} w²e² + Σ_{R\T} w²: Σχ² 557/446 → 452/446,
  per pT bin 17.8/28 … 45.5/29 (the hinge describes ε(N) in 100-track bins); clipped endcap titles fixed. Rerun (old inputs): N0 = 765 ± 77
  (full), 815 (split half); integrated split plain 1.0046 / smooth 1.0107, strict 1.0001 / 1.0039.
- 2026-12-16 (user request): smoothing presentation PNGs `smoothing_fit/eps_vs_ntrk_class_raw_vs_smoothed_pt01_08.png` / `_pt09_15.png`
  (2 × 4, fine pT bins; raw η-integrated ε of the 10 classes at the class ⟨N_trk⟩ ± bootstrap rms, hinge ± bootstrap band); test-rendered on old inputs.
  The test set (39 PNGs + summary, headers "frozen20261125_sumkde_full, TEST RUN") is COPIED to `<overlay FULL>/plots/reco_eff_pair/tight/ntrk_smooth_closure/`
  (user 2026-12-16); the production run on the new skim overwrites it.
- 2026-12-17 (user): `eps_vs_ntrk_class_raw_vs_smoothed_pt*` now draw the raw fit points (η-integrated ε in 100-track N_trk bins, `h_fitpts_eps`/`h_fitpts_x`),
  NOT the 10 class values (supersedes the description above); curve + band over the fit points' range. Plotter change only; re-rendered from the
  same test inputs (summary identical) and overwritten in the data area.
- → USER (reviewer it.1 #1, model not code): strict smooth per class 1.0076 ± 0.0038 [0,450), 0.9897 ± 0.0038 [450,900), 1.0133 [1550,1800),
  1.0118 [2250,2550) (plain ≤ 0.2 %): ±1 % class-level residual of the shared-N0 hinge (ε already falls below N0 ≈ 765; hard kink too rigid).
- 2026-12-16 DD12 (user: no sharp edge at N0): softplus smooth hinge, shared (N0, s), grid N0 100–2500 / 5, s 25–2000 / 25. TEST (old inputs):
  strict N0 = 795 ± 113, s = 250 ± 147 (bootstrap rms about replica 0); split N0 = 885, s = 400; global χ²/ndf strict 447.0/444 (hard hinge 452.3/445).
  No replica at the N0 edges or at s = 2000 (s = 1000 was hit by 5/51 split replicas → grid widened); s = 25 (≈ hard hinge) 1 strict / 3 split.
  Strict smooth closure per class (hinge → softplus): 1.0076 → 1.0039, 0.9897 → 0.9964, 1.0052 → 1.0071, 1.0034 → 1.0007, 1.0023 → 0.9979,
  1.0133 → 1.0092, 0.9992 → 0.9966, 0.9988 → 0.9981, 1.0118 → 1.0139, 1.0049 → 1.0105 (rms dev 0.74 % → 0.70 %; the kink region fixed, the
  top two classes +1.1–1.4 % ≈ 1σ remain); integrated strict 1.0040, split plain 1.0046 / smooth 1.0108 (unchanged). Cell-level ε rms unchanged.
  Plot fixes from review: weights tag → summary only (header "event-geometry reweighted"); fit-plot y range covers every point ± error;
  closure-panel y clamp removed (every point ± error in frame). Test set (plots + summary) re-copied over `<overlay FULL>/plots/reco_eff_pair/tight/ntrk_smooth_closure/`. Reviews (APPROVED it.4): `.claude/logs/review-{analysis-code,plot}-20261216-213003-ntrk-softplus-hinge.md`.

### 2026-12-16 DD11 normalized N_trk-dependence plots
- `plot_reco_eff_ntrk_in_pt_eta_bins.cxx` rerun on the 2026-12-10 products (old skim); /review-plot PASS it.2, ε/⟨ε⟩ recomputed
  independently (match). OPEN: 9 < pT^pair < 9.83 GeV, N_trk 2250–2550: ε/⟨ε⟩ = 0.738±0.054 (neighbours 1.065, 0.903), barrel only,
  numerator-side, present in the input products → re-check on the regenerated (frozen20261215) products.

## Results & Observations
### R9 — MERGED N_trk study classes [1800, 2250) and [2250, ∞), 3+1D and 2+1D, vs the current classes (2026-12-15 (b)) → USER
Same pairs in every comparison (truth histograms identical to 1e-9, checked per replica). "current" = each pair's own current-class ε;
"merged" = ε of the merged class. Integrated closure, replica 0 ± bootstrap rms (`ntrk_merged_closure/summary_tightWP.txt`):
| population | split cur 3+1D | cur 2+1D | mrg 3+1D | mrg 2+1D | strict cur 3+1D | cur 2+1D | mrg 3+1D | mrg 2+1D |
|---|---|---|---|---|---|---|---|---|
| 1800–2249 (merged pop.) | 1.070±0.057 | 1.022±0.023 | 1.038±0.035 | 1.015±0.018 | 0.997 | 1.000 | 0.999 | 1.000 |
| 1800–1999 | 1.087±0.066 | 1.041±0.033 | 1.069±0.036 | 1.045±0.021 | 0.997 | 1.000 | 1.023±0.007 | 1.022±0.007 |
| 2000–2249 | 1.057±0.056 | 1.007±0.024 | 1.014±0.037 | 0.993±0.020 | 0.996 | 0.999 | 0.981±0.006 | 0.984±0.005 |
| ≥ 2250 (merged pop.) | 1.072±0.077 | 0.995±0.026 | 1.029±0.046 | 0.985±0.017 | 0.994 | 1.000 | 0.998 | 1.001 |
| 2250–2549 | 1.048±0.079 | 0.982±0.031 | 1.050±0.049 | 1.000±0.021 | 0.996 | 1.002 | 1.023±0.008 | 1.024±0.007 |
| ≥ 2550 | 1.105±0.088 | 1.014±0.036 | 1.001±0.047 | 0.966±0.021 | 0.991 | 0.997 | 0.964±0.010 | 0.969±0.010 |
- Merging reduces the bootstrap spread by ≈ 40 % and lowers the 3+1D split excess (Jensen, R4) on the merged population
  (1.070 → 1.038, 1.072 → 1.029); for the 2+1D it changes little (already ≈ 1).
- COST of merging (strict, merged ε on each member): +2.3 % / −1.9 % (1800–1999 / 2000–2249) and +2.3 % / −3.6 % (2250–2549 / ≥ 2550),
  3–4σ, opposite signs as expected from ε falling with N_trk (the merged ε is too low for the lower member, too high for the upper one).
  It cancels on the merged population but not for a data subsample whose N_trk mix differs from the weighted MC.
- Strict per-m: merged 2+1D carries the 2+1D m residual (R8) plus the N_trk one, worst ≥ 2550 2.445–2.9 GeV: 0.904 ± 0.028 (cur 2+1D 0.923).
- Within the split-closure precision (±0.02–0.05) the four procedures are mutually compatible in every population; the strict N_trk
  merging bias (≤ 3.6 %) is of the same size as the 2+1D per-m residual (≤ 4.5 %, ≤ 8 % top class).
### R8 — 2+1D (m integrated) vs 3+1D reco efficiency per N_trk class (2026-12-15) → USER
- Denominator T per class (raw / Kish N_eff): 198628/61690, 188714/61345, 72728/26251, 60309/21043, 60527/20941, 63496/19493, 67218/17385,
  84157/21110, 63406/15580, 58096/11975 (N_eff = the R2 census). Per 3D cell (540) median N_eff 24–109 (R2), per 2D cell (135) ≈ 4× more.
- SPLIT closure, integrated (3+1D → 2+1D): 1.030→1.022, 1.018→1.008, 1.027→0.999, 1.063→1.028, 1.007→0.981, 1.034→0.994, 1.087→1.041,
  1.057→1.007, 1.048→0.982, 1.105→1.014 (bootstrap rms 3+1D 0.016–0.088, 2+1D 0.009–0.036): the R4 low-statistics 1/ε̂ excess (mean 1.048)
  drops to mean 1.008, bootstrap spread halves; 2+1D compatible with 1 within ≤ 1.3σ in every class except [0,450) (1.022 ± 0.010, 2.2σ).
- STRICT closure per m bin (tests the 2+1D assumption itself; 3+1D = 1 by construction): 2+1D within ±1 % for N_trk < 900, ≤ ±4.5 % in
  900–2550, and in ≥ 2550: 1.053 / 0.980 / 1.019 / 0.923 (± 0.024; χ² ≈ 16 / 3 dof) — a non-monotonic m pattern of ≲ 8 %, i.e. the m
  dependence is negligible at low N_trk and marginal (statistically visible) only in the top class. Integrated over m the strict 2+1D = 1.000 ± 0.003.
- Trade-off: 2+1D removes the dominant split-closure bias (up to +10 %) at the cost of a per-m-bin residual of ≲ 4.5 % (≤ 8 % top class);
  user decision whether to adopt (no product / crossx change made).
### R1 — ε_reco(N_trk) shape (step 2)
- PLATEAU for N_trk ≲ 900 (inclusive ε 0.455–0.465 over 0–870 in the 20 exploratory bins), then a near-LINEAR decrease to 0.353 at
  N_trk 2540–3500: slope ≈ −0.006 / 100 tracks absolute (≈ −1.3 % / 100 tracks relative), same pattern in every pair-pT and η^pair
  panel, truth- and reco-binned (steepest in the barrel |η^pair| < 1). The occupancy 50 % edge sits at N 315, 30 % at 851 → the
  plateau = occupancy 30–80 %; all the dependence lives in 0–30 % (N 851–3500).
- Statistics (step 1): the weighted (data-like) distribution peaks at N 1700–2300, but the Kish N_eff per 50 tracks peaks at N 250–500
  (MC over-produces peripheral events, weights < 1 there) and falls to ~3.5k / 50 trk at 2400 and ~1k at 3000 → the central end is
  the statistics-limiting region.
### R3 — N_trk-binned reco efficiency (step 4, Tight, weights frozen20261125_sumkde_full)
| class | truth-binned ε incl. | reco-binned ε incl. (D11) | reco cells measured | migration-in |
|---|---|---|---|---|
| [0, 450) | 0.4540 | 0.4602 ± 0.0020 | 534/540 | 1.33 % |
| [450, 900) | 0.4460 | 0.4511 ± 0.0020 | 533 | 1.13 % |
| [900, 1100) | 0.4400 | 0.4466 ± 0.0031 | 523 | 1.47 % |
| [1100, 1300) | 0.4263 | 0.4336 ± 0.0035 | 521 | 1.70 % |
| [1300, 1550) | 0.4132 | 0.4204 ± 0.0035 | 521 | 1.72 % |
| [1550, 1800) | 0.4048 | 0.4109 ± 0.0036 | 519 | 1.49 % |
| [1800, 2000) | 0.3864 | 0.3925 ± 0.0037 | 514 | 1.55 % |
| [2000, 2250) | 0.3720 | 0.3792 ± 0.0034 | 527 | 1.90 % |
| [2250, 2550) | 0.3640 | 0.3704 ± 0.0039 | 517 | 1.72 % |
| [2550, ∞) | 0.3442 | 0.3509 ± 0.0044 | 518 | 1.91 % |
- Monotonic decrease with N_trk (−24 % relative from the lowest to the highest class); reco-binned values = the step-3 census exactly.
- The backed-up occupancy-centrality classes (c050 weight) lie ON the N_trk curve when placed at their class ⟨N_trk⟩ (inclusive and in
  every pT / η^pair panel): the centrality-binned efficiency was already an occupancy average; the N_trk classes resolve it finer at
  high occupancy (5 classes above N 1550 vs 3) and make the data assignment independent of the HIJING FCal–N_trk mismatch.

### R5 — vertex-z dependence of the N_trk-binned reco efficiency (2026-12-08, diagnosis)
Coherent per-z offset, ⟨ε_z/ε_all − 1⟩ over the 10 N_trk classes (stat-weighted), Tight:
| split | −71.2 mm | −28.5 mm | −4.8 mm | +18.9 mm | +61.6 mm | inclusive χ² (5 parts × 10 classes) |
|---|---|---|---|---|---|---|
| vertex z, truth-binned | −2.51 ± 0.50 % | +1.68 ± 0.47 % | +0.37 ± 0.47 % | −0.00 ± 0.48 % | +0.28 ± 0.53 % | 71.2/40 |
| vertex z, reco-binned | −2.58 ± 0.49 % | +1.69 ± 0.46 % | +0.33 ± 0.47 % | +0.04 ± 0.48 % | +0.29 ± 0.52 % | 74.1/40 |
| random 5-way (null), truth-binned | +0.35 | +0.51 | −0.89 | −0.11 | +0.05 (± 0.5 %) | 54.1/40 |
- Point level (pT × η^pair, third axis integrated): χ²/ndf of the 5 z around their mean = 1.2–2.1 (truth-binned), 1.6–2.2 (reco-binned);
  the RANDOM split gives 0.9–1.4 (truth) and 1.3–2.2 (reco) → the per-point errors are underestimated (reco-binned D11 ratio error is
  approximate; sparse weighted cells non-Gaussian), so point-level differences of 10–20 % between z are mostly statistical. The z split
  exceeds the null mainly at LOW N_trk (truth χ²/ndf 2.09/1.96 vs 1.37/1.13 in the two lowest classes).
- The only significant effect is a coherent offset of two z points: −71.2 mm low by 2.5 % (≈ 5σ; ≈ 4σ with the null-test error inflation
  √(54/40)), −28.5 mm high by 1.7 %; −4.8/+18.9/+61.6 consistent with the mean. NOT symmetric in |z| (+61.6 shows nothing) → not a plain
  detector-acceptance-vs-z effect; candidates (untested): the per-(z, b) HIJING pools (~500 distinct events each, ntp_qa 2026-11-24),
  the −71.2 production composition (7 missing b 0–5 fm groups at low pT-hat), or a production difference of the −71.2 datasets.
- Link to D17 (old Gaussian f_z vs data hat F_z: inclusive ε −0.2…−0.9 %): the hat weight raises −71.2 from 0.08 to 0.187 and lowers
  −4.8 from 0.38 to 0.192 → expected shift Σ ΔF_z·r_z ≈ 0.107·(−2.5 %) − 0.188·(+0.35 %) + 0.099·(+0.28 %) ≈ −0.3 %, consistent with D17's inclusive
  −0.2…−0.9 %; D17's up-to-20 % point-level ratios are the same statistical scatter as here.

### R7 — mu4 trigger efficiency vs vertex z (2026-12-08, user request; diagnosis, subagent)
Opt-in env `MCTRIGEFF_VTXZ_SPLIT=1` in `RDFBasedHistFilling/FillMCTrigEffHists.cxx` (overlay FULL, nominal Step 1 only, throws with any other
mode; books h_mc_pt_vs_q_eta_{denom,num}_<chg>_vtxz<i>; Step 2 skipped; output `<sample>/mc_trig_eff/vtxz_split_study/mc_trig_eff_hists_hijing_overlay_pbpb24_full_ctr<lo>_<hi>_vtxz_split.root`,
TNamed overlay_vtxz_split; unset = nominal), run with the driver's s12 arguments and the trigger tag frozen20261125_sumkde_full (kTrigTag),
6 occupancy-centrality classes. Plotter NEW `plotting_codes/overlay_full_sample_qa/plot_mu4_vtxz_split.cxx` → 6 PNGs
`<sample>/plots/mu4_vtxz_split/mu4_raw_eff_vtxz_split_ctr<lo>_<hi>.png` (10 coarse q·η panels, ε vs pT on Mu4FineQEta::PtEdges, μ⁺ and μ⁻
summed in q·η, ratio to all z) + `summary.txt`. Checks: Σ_z per-z maps == all-z (0 difference); all-z == nominal Step-1 product (0);
raw per-charge ε == nominal fit-file graphs (0 over 6864 points).
- Plateau (pT > 6 GeV, all q·η) coherent offset over the 6 classes: −71.2 −0.02 ± 0.06 %, −28.5 +0.16 ± 0.06 %, −4.8 −0.08, +18.9 −0.13,
  +61.6 +0.09 (± 0.06–0.07 %); χ² 36.5/24 → NO z effect at the level of the reco-eff offset (MS trigger has no ID/occupancy pattern).
- Turn-on (pT ≲ 6 GeV, mostly 0.5 < q·η < 2.2): visual z ordering (negative z higher), within the statistical scatter, not quantified.

### R6 — root cause of the R5 vertex-z offset (2026-12-08 investigation; scratch macros, diagnosis; review it.1–it.5 amended, loop ESCALATED at max iterations — it.5 fixes unreviewed)
Scratch `/tmp/claude-101379/-gpfs-mnt-atlasgpfs01-usatlas-workarea-yuhanguo-dimuon-codes-Analysis/9efed373-a7da-4a68-a0c0-d3e1a78d8d41/scratchpad/inv/`
(diag.C → diag.root + ana.C / mu.C: same T / R as the study filler, nominal weight, tag frozen20261125_sumkde_full; detb.C → detb{0,1,2}.root +
etareg.C and rscan.C → rscan.root + prof.C: per-muon, UNWEIGHTED, T = truth signal region only (no axis / N_trk requirement) — diagnosis of the
relative η pattern, the match being pT-flat; ami/*.txt). O/E = composition-standardized: E = Σ_cells T_g × ε_all z (N_trk class × truth pT_c, η^pair, ΔR).
- H2 (composition) RULED OUT: −71.2 O/E per b: 0–5 −3.30 ± 1.20 %, 5–9 −2.78 ± 0.82 %, 9–12 −2.08 ± 0.82 % — b 5–9 and 9–12 have NO missing
  groups at −71.2 and are still low. −28.5: +1.98 / +0.35 / +1.92 %.
- Open features the mechanism must explain (−71.2 RELATIVE to the other four z in the same group: slices as the DIFFERENCE of (O/E − 1) to their mean, beams as the RATIO of O/E
  to their mean; the two forms differ by ≤ 0.1 % absolute): pT-hat slice 1 −4.9 %,
  2 −3.4 %, 3 −1.7 %, 4 +0.3 %, 5 −0.5 ± 0.6 % (deficit shrinks with pT-hat; slices 4–5 ≈ 3σ above (smaller deficit than) a uniform −2.5 %); beam pp −0.99 %
  vs pn −3.99, np −3.08, nn −5.11 % (≈ 2.5σ tension; raw O/E of −71.2: pp −0.70 ± 0.88, pn/np/nn −3.32 / −3.02 / −3.96 %). Plausible but untested: harder muons are more central/straighter, so the η
  distribution — and hence the overlap with fixed detector losses — differs between slices.
- H3 (production) RULED OUT: AMI s4683–s4687 identical except beamcond.posZ; r17913, r18090–r18112 (15 valid configs) identical in
  conditionsTag (OFLCOND-MC23-SDR-RUN3-09) / geometry / preInclude / preExec / postInclude / steering / cache, differing only in postExec
  posZ and inputCavernHitsFile (HIJING HITS per (z, b), its s-tag z = posZ). r17913 (−71.2, b 0–5) is not special.
- H1 (HIJING pools) RULED OUT for the coherent offset: the three b intervals are distinct HIJING EVNT (860250/1/2), yet the per-muon match
  pattern vs truth η at each z repeats (−71.2 vs mean(−4.8, +18.9, +61.6), b 0–5 / 5–9 / 9–12; stat 0.2–0.8 %):
  | truth η | [−2.4,−1.3] | [−1.3,−1.05] | [−1.05,−0.1] | [−0.1,0.1] | [0.1,1.05] | [1.05,1.3] | [1.3,2.4] | all |
  |---|---|---|---|---|---|---|---|---|
  | b 0–5 | −0.64 | +1.92 | +5.40 | +9.24 | −6.76 | −6.95 | −2.73 | −0.83 % |
  | b 5–9 | −0.57 | +1.38 | +5.04 | +10.25 | −5.35 | −7.25 | −2.91 | −0.46 % |
  | b 9–12 | −0.18 | +2.51 | +4.99 | +10.32 | −5.39 | −5.59 | −3.10 | −0.29 % |
  (same sign and size in every pool; spreads up to 1.4 % = ~3σ in [0.1, 1.05], so "repeats within ~1–2 %"). Not separately excluded: a
  per-z Pythia-HITS artefact; the detector-coordinate result below favours geometry.
- LOCALIZED, DETECTOR-FIXED LOSSES (CONFIRMED) — all 15 configs share one conditions tag, and the per-muon match has narrow dips that sit at
  fixed detector positions, so the vertex shift moves them in truth η: (i) the MS central crack stays at truth |η| < 0.03 for every vertex
  (fixed at large R; it acts on the z dependence only through its overlap with other features); (ii) a barrel ID feature at R ≈ 125 mm,
  z_det ≈ −20 mm (pixel layer 2 is at R = 122.5 mm) — dips at −71.2 η ≈ +0.40, +61.6 η ≈ −0.61, predicted and seen at +18.9 ≈ −0.3, −4.8
  ≈ −0.12 (the last two overlap the crack); a second −71.2 dip at η ≈ +0.73–0.78 (z_det ≈ +30 mm at 123 mm); further localized dips in the
  endcaps (e.g. −71.2 η ≈ −1.75: 0.523). Profiles: prof.C at R = 123 mm (−71.2: 0.649 in [−75, −60) = crack; 0.76–0.78 in [−30, 0) and
  0.750 / 0.777 in [15, 45) vs 0.83–0.89 at |z_det| > 100 mm).
- BUT the barrel features do NOT produce the net −71.2 deficit (review it.2 decomposition, weighted, contribution = (f_z − f_ref) × share,
  ref = mean of the other four z; net per-muon match −0.72 %): |η| < 1.1 nets +0.08 % ([−1.1, −0.1] +0.81, [−0.1, 0.1] +0.25, [0.1, 1.1]
  −0.97 %) — the R ≈ 0.12 m feature only moves loss from −η to +η; the net sits at η > +1.1: [1.1, 1.3] −0.37 %, [1.3, 2.4] −0.41 %
  ([−2.4, −1.3] −0.13, [−1.3, −1.1] +0.12 %); unweighted the same (barrel +0.35 %, |η| > 1.05 −0.70 %). The +η transition / endcap cannot
  reach the R ≈ 0.12 m feature (z_det > 84 mm). Per-muon |η| < 1.2 match by vertex: 0.8199 / 0.8087 / 0.8088 / 0.8185 / 0.8319 — −28.5 is
  barrel-lowest yet has the pair-level excess. ORIGIN of the +η transition/endcap loss at −71.2 is OPEN (region [1.1, 1.3] weighted f = 0.757 vs ref 0.838;
  unweighted 0.1-η bins: −71.2 0.704 / 0.699 at η 1.25 / 1.35 vs 0.73–0.84 (mean ≈ 0.80) at the other vertices. In 0.05-η bins the +η transition dip of the
  other four vertices moves MONOTONICALLY with the vertex, as a fixed detector feature would: +61.6 at η 1.23–1.27 (0.754 / 0.746), +18.9 at
  1.27–1.43 (0.717–0.769), −4.8 at 1.38–1.53 (0.764–0.807), −28.5 shallow at ≈ 1.48–1.57 (0.783–0.815); −71.2 BREAKS this trend: a broad dip
  at 1.23–1.43 (0.69–0.73), where +61.6 / +18.9 dip, instead of beyond 1.55, plus a low 1.02–1.08 (0.81–0.82 vs 0.88–0.92) — so the
  region that carries the net −71.2 deficit is NOT explained as a vertex-shifted fixed feature); untested idea: fixed-z endcap transform R_d = (z_d − z_v)/sinh η, or a factorized ε(η) × g(z_det) fit.
- Chain decomposition (weighted, not standardized; vs mean of −4.8/+18.9/+61.6): −71.2 both-match −2.1 %, Tight|both-match −1.1 %,
  selection|Tight −0.4 % → H4 PARTLY CONFIRMED: match ≈ 60 %, Tight ≈ 30 % of the deficit; all RELATIVE vs the mean of the other FOUR z: per-muon
  match −0.89 % η-standardized (absolute −0.72 points) / −0.87 % raw → ≈ −1.75…−1.8 % for independent legs vs pair both-match −2.02 %
  (difference ≈ 0.25 % < ~0.5 % stat → no significant leg correlation in the match step); Tight|match per muon −0.17 % standardized /
  −0.25 % raw → −0.3…−0.5 % for independent legs vs pair −1.32 % → a LEG CORRELATION in the Tight step,
  the Tight share is OPEN (per muon: match 0.8017 vs 0.8071–0.8099, Tight|match 0.8354 vs
  0.8362–0.8394). −28.5: both-match −0.3 %, Tight|both-match +0.7 %, selection|Tight +0.3 %; per-muon unweighted match +0.49 / −0.42 / −0.01 %
  (b 0–5 / 5–9 / 9–12) → the −28.5 EXCESS is NOT in the match and is UNEXPLAINED (open). Reco PV fine at every z (reco − truth vertex z rms
  0.05 mm, 0 events with |Δz| > 1 mm).
- Side observation (not z): O/E of pT-hat slice 5 (125–300 GeV) is −8.7 … −9.9 % at every z (± 0.6 %): at fixed truth (pT, η^pair, ΔR,
  N_trk class) the highest-pT-hat events reconstruct ~9 % worse; slices 0–2 are above (+0…+4 %) except at −71.2.
- Consequence: ESTABLISHED — the −71.2 deficit is not composition (H2), production configuration (H3) or HIJING pool (H1); it is a property
  of this MC's detector response, and localized barrel losses (ID feature R ≈ 125 mm, MS crack) are confirmed to move with the vertex (but
  net ≈ 0). NOT ESTABLISHED / OPEN — what makes the net deficit: it sits in the +η transition / endcap (η > 1.1), where −71.2 does NOT follow
  the vertex-shift trend of the other four z (so a −71.2-specific effect, e.g. per-z Pythia-HITS simulation, is NOT excluded there); the
  Tight|match share; the −28.5 excess.
  The D7 data-z averaging is the right treatment IF data share these losses. OPEN: a
  (z_det, φ) map (the pair tree has no φ; needs the single-muon tree or an NTP field) and whether the ID feature is in the MC conditions
  (disabled modules) or the overlay — the same question as the open overlay match deficit (per-muon 0.80 vs pp 0.99).

### R4 — split closure vs N_trk class: low-statistics 1/ε̂ bias (plot review 2026-12-07) → USER
Integrated split closure Σ corr / Σ truth (half B, ε from half A; replica 0 ± bootstrap rms ≈ 0.01–0.05), Tight, MC prior:
| procedure | N_trk classes [0,450) … [2550,∞) | old centrality 50–80 … 0–5 % |
|---|---|---|
| coarse3D_m (coarse pT) | 1.024 1.010 1.010 1.038 0.997 0.996 1.054 1.027 0.995 1.051 (mean 1.020) | 1.011 1.012 1.014 0.991 1.024 1.003 |
| ptfine3D_m | 1.036 1.026 1.054 1.093 1.037 1.073 1.137 1.102 1.106 1.166 | 1.032 1.026 1.029 1.008 1.057 1.068 |
| ptfine3D_m_interp (nominal) | 1.030 1.018 1.027 1.063 1.007 1.034 1.087 1.057 1.048 1.105 | 1.020 1.020 1.021 0.999 1.038 1.035 |
Strict same-sample closure = 1.000 in every class for the cell-wise procedures (the interpolated one is not a same-cell inversion:
0.991 in > 2549, 1.000 in 0–449). The bootstrap-replica mean exceeds replica 0 (ptfine3D_m in > 2549: 1.316 vs 1.166) — the
Poisson replicas add variance to ε̂ and bias 1/ε̂ further, as Jensen predicts. The excess is ordered by cell granularity (fine > interp > coarse) in BOTH binnings
and grows where the per-class statistics are smallest (central N_trk classes: median cell N_eff 24–44 vs 50–132 before) → Jensen bias
of Σ w/ε̂ with ε̂ from a half sample (E[1/ε̂] > 1/ε), not an N_trk effect and not a bookkeeping error. With the full-sample ε applied
to data the bias is ~½ of the split value (∝ 1/N_eff). USER decision: accept as a closure systematic, or reduce it (coarser pT cells
inside the N_trk classes, fewer classes at high N_trk, or a minimum-N_eff cell rule with fallback).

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
2026-12-16 DD12 DONE on old inputs (reviews APPROVED it.4); production on the new skim pending (waiter on the merged b0to12p NTP + frozen20261215 weights).
→ USER: top two N_trk classes strict +1.1–1.4 % remain (linear tail, ≈ 1σ); option: curved high-N tail if they persist on the new skim.
(was) SMOOTH the N_trk fit (DD12): softplus hinge, shared (N0, s). Plan: filler FitHinge → FitSoftHinge (2D grid, h_fit gets
s as last bin), plotter curves/band/header/summary use the softplus; rerun test (old inputs) split + strict into the scratch, compare with the
hinge numbers (closure per class), copy the test set over `ntrk_smooth_closure/`; /review-analysis-code (§9), /review-plot; commit.
Prototype on the stored test fit points (scratch smooth/soft/scan.C): χ² min at s ≈ 300 (strict 447.1 vs hinge 452.3 / 444), split s ≈ 400.
2026-12-16 (session "hijing overlay reco eff smoothing"): Implementation Plan 5 (DD7–DD10, §8–§9). Files: NEW
`plotting_codes/reco_effcy/reco_binned/fill_overlay_reco_eff_ntrk_smooth_closure.C`, NEW `plot_overlay_reco_eff_ntrk_smooth_closure.cxx`;
edit `plot_reco_eff_ntrk_in_pt_eta_bins.cxx`, `pair_reco_eff_sample_cfg.h` (PlotDir). Inputs: NTP pair tree + OverlayEvGeo (D18);
new skim pending (rerun session at NTP stage, 2026-12-16 ~08:00).
2026-12-15 (b) DONE (R9; code + plot reviews APPROVED) → USER: keep 10 classes or merge (nothing propagated). MERGED N_trk CLASSES (user: "combine 1800-2000 with 2000-2250, and 2250-2550 with 2550-inf; one 3+1D
with m bins, one 2+1D m integrated; compare the closure against the current 2+1D and 3+1D in the relevant N_trk bins"). STUDY variant
(binning rule 4: opt-in + suffixed; the canonical PbPbRecoEffNtrkBins.h edges are NOT changed). Plan: (1) closure filler new trailing
arg `ctr_bin_last` (ntrk only): event class = [Lo(ctr_bin), Hi(ctr_bin_last)), tag `_ntrk1800_2250` / `_ntrk2250_inf` (no product has
these tags → no clobber), D_k rw target = Σ of the member classes' data histograms (additive); in addition every closure view is filled
per MEMBER class (`_member_ntrk<lo>_<hi>`) with the merged ε → the N_trk bias of merging. Run with_minv_integrated (both procedures),
strict + split, 2 merged classes = 4 runs. (2) NEW plotter `plot_overlay_fullsim_reco_eff_ntrk_merged_closure.cxx`: (a) merged
population: merged 3+1D / 2+1D vs current 3+1D / 2+1D (= Σ of the two member `_with2D` files' corr and truth, per replica: same
pairs, same half split since the event hash is class-independent); (b) per member class: merged-ε vs own-class-ε (3+1D, 2+1D);
integrated + per-m summary txt. Output `<plots>/reco_eff_pair/tight/ntrk_merged_closure/`. Reviews: /review-analysis-code (§2, §4, §6),
/review-plot.
2026-12-15 DONE (R8; code + plot reviews APPROVED) → USER: adopt 2+1D or keep 3+1D (nothing propagated). Plan was: (1) CSV of the reco-eff DENOMINATOR statistics per N_trk class: 10 numeric
columns (classes from PbPbRecoEffNtrkBins.h), 2 rows: raw count and Kish N_eff = (Σw)²/Σw² of T (inT, truth in the reco-binned
axes = the denominator N[T_j] summed over cells; same population as the truth-binned denominator — checked). Macro
`plotting_codes/reco_effcy/reco_binned/table_overlay_reco_eff_ntrk_denominator_stats.C` (NTP pair tree + OverlayEvGeo::ApplyPair +
S.ClassFilter + the migration-filler inT block verbatim); cross-check Σw == ∫h_NT of each `pair_reco_eff_reco_binned_..._ntrk*.root`.
Output `<overlay FULL>/reco_eff/ntrk_binning_study/reco_eff_ntrk_denominator_stats_tightWP.csv` (T has no WP; name for consistency → drop WP).
(2) 2+1D procedure (D_2p1, §2 with m integrated: ε_k(pT_fine, η^pair) = Σ_m N[R]/Σ_m N[T], ln-pT interpolation between
N[R]-weighted ln pT nodes, fallback 2D → inclusive, floor kMinEff — = the evaluator's existing m-integrated level) vs nominal 3+1D
`ptfine3D_m_interp`: opt-in procedure `ptfine2D_interp` in `fill_overlay_fullsim_reco_eff_split_closure.C` (new trailing arg,
output suffix `_with2D` so the production closure files stay untouched), strict + split per class; NEW plotter
`plot_overlay_fullsim_reco_eff_2d_vs_3d_closure.cxx` (per class: closure ratio both procedures in views pt_in_eta / eta_in_pt /
m_in_pt / ptfine_in_eta; cross-class summary of integrated + per-m closure; summary txt) → `<plots>/reco_eff_pair/tight/
ntrk_2d_vs_3d_closure/`. Reviews: /review-analysis-code (filler + table, §2, §6), /review-plot (closure comparison = result-validation).
2026-12-08 (INVESTIGATION ESCALATED after 5 review iterations — findings in R6, mu4 z split in R7; user "Yes, investigate"; /review-investigation log `.claude/logs/review-investigation-20261208-131536-vtxz-m71-reco-eff-offset.md`):
ROOT CAUSE of the R5 z offset (−71.2 mm −2.5 %, −28.5 mm +1.7 %). Hypotheses: H1 per-(z, b) HIJING pools; H2 production composition;
H3 production difference (note: −71.2/b 0–5 = r17913 = the TEST-sample r-tag, every other config r18090–r18113, skim doc table);
H4 per-muon component. Plan: scratch diagnosis macro on the NTP pair tree (same T/R definitions + nominal weight): (a) composition-
standardized O/E per (z, b) and per (z, pT-hat slice) with E from the all-z ε in the same (N_trk class × truth cell) → H2 vs H1/H3;
(b) chain decomposition per z: both reco_match → both pass_tight | matched → reco signal sel | tight; (c) per-muon match / Tight vs truth
η per z (η-localized?), reco-PV z vs truth vertex z (z0 cut) → H4. Parallel (subagent): mu4 ε z-split plots (user), outputs
`plots/mu4_vtxz_split/`, code under plotting_codes/overlay_full_sample_qa/ only.
2026-12-08 (DONE → R5, diagnosis; /review-analysis-code on the opt-in filler switch NOT run — offered to the user): VERTEX-Z SPLIT of the N_trk-binned reco efficiency. User: the reco eff with the old
(Gaussian f_z) vs new (data hat F_z) vertex-z weight differs by up to 20 % point-by-point (ntp_qa D17 ratio plots) → suspected
z_vtx dependence. Plan: (1) study filler `fill_overlay_reco_eff_ntrk_study.C` gets opt-in `split_vtxz` → per-z copies (`_vz<i>`,
i = index into OverlayPbPb24VtxZmm() = m1.ev_cfg_vtxz) of the T/R (reco-binned) and T/TR (truth-binned) (N_trk × cell) maps, same
cuts/axes/weight (tag frozen20261125_sumkde_full, nominal Factor incl. D7c w_z — constant within a (slice, beam, b, z) group) +
unweighted per-z (pT-hat slice × beam × b) T census for composition; output `reco_eff/ntrk_binning_study/reco_eff_ntrk_vtxz_study_hists.root`.
(2) NEW plotter `plot_overlay_reco_eff_ntrk_vtxz.cxx`: per N_trk class (PbPbRecoEffNtrk::Edges()), truth- and reco-binned (m-integrated),
ε vs pair pT in η^pair subplots and ε vs η^pair in pair-pT subplots, 5 z overlaid; summary.txt (inclusive ε per z, χ² of z-consistency
per class). DIAGNOSIS plots (DD2) → no /review-plot. Plots `<sample>/plots/reco_eff_pair_vtxz_split/`.
2026-12-07: step 4 DONE (R3, R4). /review-analysis-code APPROVED it.2; /review-plot APPROVED it.2
(`.claude/logs/review-plot-20261207-205415-pbpb-reco-eff-ntrk-plots.md`; it.1: class-label rendering → plain "450-899 HI-Tight
tracks", bin-migration header, "(D11)" removed; closure finding → R4). WAITING FOR THE USER: R4 (split-closure low-statistics
bias). OPEN: driver `run_pbpb_overlay_mc_efficiencies.sh` recoeff stage still on the centrality loop (it now fails loudly via the
weights-tag guard) — to be switched to the N_trk loop + kWeightsTag once session "nTrk HITight data/MC matching centrality range"
commits its uncommitted edits to it; no propagation to Pb+Pb crossx / R_AA (separate user decision; crossx still reads the frozen
centrality `_sf_` products; N_trk SF products not built yet).
2026-12-07: steps 1–3 DONE (R1, R2). WAITING FOR THE USER: approve an N_trk binning (proposal A 10 bins / B 9 bins / other).
Step 4 then: single-source N_trk edges; migration / truth-binned (RDF overlay class legs) / reco-binned / closure per N_trk bin;
reco chain on tag frozen20261125_sumkde_full (supersedes D29's "reco stays on c050" for the reco chain); backup old products.
