# pp24 3D pair reco efficiency: finer low-pT bins + pair-pT interpolation

Mode: **IMPLEMENTATION**. Opened 2026-10-30. Builds on `pair_reco_eff_bin_by_bin_reco_binned.md` (product, D7) and
`pair_eta_w_shape_reco_eff_closure.md` (F4 split closure, F14 strict closure).

## Objective
User 2026-10-30: the strict closure in the pT_bins_150 view (16 bins) over-corrects the lowest crossx bin (ratio < 1)
and under-corrects the second (> 1), with non-statistical non-closure also at higher pT → the 8 coarse pair-pT bins of
the 3D ε^reco do not resolve ε(pT). Remedy:
1. finer low-pT bins for the 3D ε (truth- and reco-binned), chosen by statistics (each new bin comparable to one of
   coarse bins 3–5 = 18.2–52.2 GeV; no alarming 3D cell); finalize before anything else;
2. ε interpolated in pair pT within each (η^pair, m) slice, in every APPLICATION (closures; crossx later). ε plots unchanged.
Then: rebuild truth- and reco-binned results, replot the migration-ratio plots, redo the split closure (MC prior +
data-like reweighted) and the strict closure.

## Physics Procedure
### 1. Motivation
ε^reco(pT) rises steeply at low pair pT (reco pT > 9 GeV threshold, migration across it). A bin-by-bin factor averaged
over a wide pT cell is exact only for the MC pT shape inside the cell and only for cell-aligned observables; in finer
observables (pT_bins_150) it mis-corrects the two halves (F4/F14: 0.90–0.94 / 1.04–1.07 in 9–12.79 GeV).
### 2. Top-level equation
N^T_j = Σ_{pairs in reco cell j} w_trig / ε^reco(pT_reco; η-cell, m-cell), with ε^reco_j = N[R_j]/N[T_j] (D7 definition,
unchanged) on the axes `ParamsSet::pair_pt_reco_effcy_bins` × `pair_eta_proj_ranges_coarse_incl_gap` × `SignalMinvRecoEffcyBins`,
and ε^reco(pT; η, m) = linear interpolation in ln pT between the nodes (u_i, ε_i) of the pT bins i of that (η, m) slice:
- u_i = N[R]-weighted mean of ln(reco pair pT) over the cell's numerator population R_i (reco-binned; for the truth-binned
  ε the node would be the T-weighted mean ln truth pT — not applied anywhere yet);
- ε_i = the cell value with the existing fallback chain (3D → m-integrated 2D → inclusive), node = that level's mean
  (2D cell mean; geometric bin centre for the inclusive fallback);
- constant beyond the first / last node (no extrapolation); floor kMinEff after interpolating; no cap at 1.
### 3. Step-by-step
(a) **Binning** (DONE, user-approved 2026-10-30): coarse cells 9–12.79, 12.79–18.18 split ×4, 18.18–25.85 ×2 (equal log),
    15 bins: 9, 9.83, 10.73, 11.72, 12.79, 13.97, 15.25, 16.65, 18.18, 21.68, 25.85, 36.74, 52.23, 74.24, 105.5, 150.
(b) Migration filler on the new axis (pp_full) + node sums Σ w ln pT_reco per reco cell (R∧T); closure vs the RDF-class
    coarse 3D legs by summing the new cells onto the coarse ones (new edges ⊃ coarse edges).
(c) Reco-binned product on the new axis + node hists + marker; evaluator interpolates iff the product carries them.
(d) ε plots + migration-ratio plots (truth-binned = TR/T, reco-binned = R/T; no interpolation in plots).
(e) Closures (MC-only, no trigger, no SF): split (MC prior, data-like reweighted) and strict same-sample, with the
    procedures {coarse pT no interp (old reference), new pT no interp, new pT + interp = NEW NOMINAL}.
### 4. Negative constraints
1. `pair_pt_coarse_bins` is NOT changed; the SF product, the Pb+Pb placeholder, the crossx/R_AA and the HIJING overlay stay
   on the coarse axis (user 2026-10-30: MC-only now).
2. The reweighting of the split closure keeps its coarse-pT groups and the data input (coarse panels) unchanged.
3. ε plots show cell values (no interpolation). No ΔR in the correction.

## Design Decisions
- D1 (user 2026-10-30) 4+4+2 split; separate suffixed vector `pair_pt_reco_effcy_bins` (derived, not retyped).
- D2 (user) nodes = population-weighted mean ln pT, linear in ln pT, constant outside the outermost nodes.
- D3 (user) scope MC-only: products, plots, closures. Crossx gets it at the D7 propagation (product-driven: the evaluator
  interpolates only for a product carrying node hists, so the existing SF product is unaffected).
- D4 (user) pp24 only; truth-binned = (pT, η^pair, m) TR/T from the migration file; the legacy RDF-class ε(pT, η, ΔR)
  stays coarse. **Recorded for later (user):** (i) if ΔR ever replaces m as the third axis, 8 coarse pT bins are likely
  not enough and the low-pT binning must be re-derived from the statistics in the ΔR cells; (ii) once the full HIJING-
  overlay production (~10 M events) exists, move the overlay reco eff to the fine pT bins (likely the same binning as pp
  for consistency, unless the low-pT statistics really suffer) — also in `placeholders.md`.

- D5 (USER 2026-11-23, `pp_reco_eff_pair_eta_reweighting.md` D10/D11/D13): numerator → R^all (D7 reverted, node population =
  all reco pairs, `h_cell_minv_Rlnpt_<wp>`); products also in truth η^pair-reweighted versions `_rw_smooth`, `_rw_interp`
  (env PAIR_RECO_EFF_RW); closures = strict + split per version (`closure/<version>/{strict,split}/`), the old split-nominal /
  split-reweighted / comparison / pt_fine_interp sets retired (backed up).
## Implementation Plan
| # | Step | § | Review | Status |
|---|---|---|---|---|
| 1 | Stats study + binning | §3a | — | DONE (user-approved) |
| 2 | ParamsSet vector, sample cfg axis, migration filler, builder, evaluator interp | §2, §3b–c | /review-analysis-code (§2–4) | DONE; APPROVED it.3 (`.claude/logs/review-analysis-code-20261031-000928-reco-eff-fine-pt-interp.md`) |
| 3 | Refill migration, rebuild product, replot ε + migration ratio + migration study | §3d | /review-plot | DONE; APPROVED it.2 (`.claude/logs/review-plot-20261031-003644-reco-eff-fine-pt-plots.md`) |
| 4 | Closure filler/plotter procedures + rerun split (nom, rw) and strict | §3e | /review-analysis-code (diagnosis plots exempt) | DONE (code in the step-2 review) |
| 5 | Docs (INDEX, placeholders, overview), commit | — | — | DONE 2026-10-31 |

## Progress Log
- **Step 1 (2026-10-30).** Scratch stats (pp24 FULL, all OS, Tight, migration-filler selection; N_eff = Kish of T):
  reference coarse 18.2–25.8 / 25.8–36.7 / 36.7–52.2 GeV: N_eff 132.7k / 48.7k / 14.9k, smallest 3D cell 728 / 246 / 52.
  ×4 of 9–12.79: 36.5k, 72.1k, 87.1k, 89.8k (min 3D cell 249, 474, 548, 576); ×4 of 12.79–18.18: 85.1k, 76.3k, 66.1k,
  55.4k (526, 438, 391, 287); ×2 of 18.18–25.85: 81.7k, 51.3k (458, 268). ×8 rejected: 9–9.40 GeV N_eff 12k, 3 cells < 100.
  `ParamsSet::pair_pt_reco_effcy_bins` added (edges verified).

- **Step 2 (2026-10-30/31).** Code: `ParamsSet::pair_pt_reco_effcy_bins` (+ `RECO_EFFCY_PAIR_PT_SPLIT = {4,4,2}`);
  `pair_reco_eff_sample_cfg.h` `pt_edges`/`pt_binning_name` (pp_full → reco-effcy axis, pp TEST + overlay → coarse) +
  `CompareCellsSummedToTH3` (fine cells summed onto the RDF-class coarse 3D legs); migration filler: sample axis, new
  `h_cell_minv_TRlnpt_<wp>` (Σ w ln reco pT over R∧T per reco cell), TNamed `pair_pt_binning`; builder: sample axis, checks
  the cell file's binning, writes `h_lnpt_node_<wp>{,_minv_integrated}` + TNamed `pair_pt_binning` + interpolation marker
  (pp_full only); evaluator `PairRecoEffRecoBinnedEvaluator`: pT axis from the product's `pair_pt_binning` (absent = coarse),
  interpolation iff `InterpKey` marker (static `InterpLnPt` shared with the closure filler; nodes must lie in their bin);
  reco-binned + bin-migration plotters on the sample axis. SF chain (`fill_pp24_fullsim_pair_reco_sf_cells.C`, ValueSF) and
  the smoothness MC closure still assume coarse migration cells → they now THROW against the new migration file (loud, not
  silent) until moved at the crossx propagation. Review it.1 (WARNINGs): the η^pair-smoothness chain
  (`fill_pp24_data_pair_eta_smoothness.C`, `fill_pp24_fullsim_pair_eta_smoothness_closure.C`, `plot_pp24_pair_eta_smoothness.cxx`;
  §3c–d of the reco-binned doc) read the MC-only product and would silently switch to fine pT + interpolation (data filler)
  or index fine cells with coarse indices (plotter) / clobber its output before throwing (MC filler) → all three now call
  `RequireCoarseCellWiseProduct` (pair_eta_smoothness_common.h) BEFORE any output and refuse a non-coarse or interpolated
  product (tested: throws, MC smoothness file untouched). Evaluator: a measured cell with a node outside its bin (incl. a
  missing node = 0) now throws. Review it.2: the plotter's guard sat AFTER its ofstreams, so the it.1 throw test truncated
  `.../pair_eta_smoothness/tight/smoothness_values_tightWP.txt` → guard moved to the top (new optional arg `product_path`);
  table restored by rerunning the plotter (fine-η mode) on the coarse backup product (20239 B; the 3 regenerated PNGs have
  the 10-13 byte sizes); `fill_pp24_fullsim_pair_reco_sf_cells.C` now refuses a non-coarse migration file before RECREATE.
  Retested: refusals leave all outputs untouched.
- **Step 3 (2026-10-31).** Old coarse products backed up to `reco_eff/backup/coarse_pt_20261030/`. Migration refill: fine
  cells summed onto the coarse RDF legs close to max |rel diff| 0 (T, TR tight/medium, minv and ΔR cells). Product: 534/540
  cells measured (6 empty, all 105.5–150 GeV |η| > 2), 3 cells ε > 1, inclusive **0.58410 ± 0.00057 Tight / 0.63513 Medium**
  (identical to the coarse product, as it must be); out-of-T feed-in 1.325 % / 1.316 %. Readback η 0, m 1.5 (interpolated):
  9.0/9.5/10/11/12/13/16/20/30/45 GeV → 0.347/0.347/0.379/0.418/0.449/0.477/0.522/0.563/0.607/0.614 (constant below the first
  node, 9.54 GeV at η 0, m 1.5). Plots regenerated (Tight + Medium): `vs_{pair_eta,pair_pt,minv}/`, `migration_ratio/` (incl. y0p8_1p2),
  `bin_migration/` — 15 pT panels in the in-pT-bins figures. Migration ratio below 52 GeV: within ±2 % for |η^pair| < 2, up to
  ±4 % (≤ 2.2σ) in the |η^pair| > 2 cells; lowest bin 9–9.83 GeV +3–7 % at the η^pair edges (reco-pT migration across the 9 GeV
  threshold). The 3 cells with ε > 1 are all 105.5–150 GeV (η^pair [−2,−1.5], [−1,−0.5], [1,1.5]; N_eff ≤ 30). Bin-by-bin
  efficiency / purity (bin_migration/pair_pt/eff_purity) step 0.85 → 0.92 → 0.95 at 18.18 / 25.85 GeV = the ×4/×2/×1 bin-width
  boundaries (purity is bin-width dependent; ε and C_j smooth). /review-plot it.1: response-matrix cell text de-cluttered for
  n > 12 (".2f", < 0.005 blank) and bin_migration range labels %.4g (= reco_binned labels).

- **Step 4 (2026-10-31).** `fill_pp24_fullsim_reco_eff_split_closure.C(true,{false,true},true)` (pT-study mode: procedures
  coarse3D_m / ptfine3D_m / ptfine3D_m_interp, + view ptfine_in_eta; the reweighting, views and coarse reference are
  unchanged — coarse3D_m reproduces F4: halves 2 024 047 / 2 026 101, ε_A 0.584089, 8/288 empty) →
  `reco_eff/closure/pair_reco_eff_split_closure_pp24_full_tightWP{,_strict_same_sample}_ptfine.root`; plots
  `.../reco_binned/closure/pt_fine_interp/{split_nominal,split_reweighted,comparison,procedures/{split_nominal,split_reweighted,strict_same_sample}}/`
  (old coarse closure plots/files untouched as the reference). Results in R1–R2.

## Results & Observations
### R1 — pT_bins_150 view, η^pair-summed corrected/truth (Tight; bootstrap RMS)
| pT [GeV] | strict coarse | strict fine | strict fine+interp | split MC prior coarse | fine | fine+interp | split data-like coarse | fine+interp |
|---|---|---|---|---|---|---|---|---|
| 9.00–10.73 | 0.915 | 1 (exact) | 1.001 | 0.921(5) | 1.013(7) | 1.013(6) | 0.914(5) | 1.006(6) |
| 10.73–12.79 | 1.059 | 1 | 1.003 | 1.056(5) | 0.995(5) | 0.998(5) | 1.047(5) | 0.990(5) |
| 12.79–15.25 | 0.983 | 1 | 1.001 | 0.983(4) | 1.001(5) | 1.001(4) | 0.973(4) | 0.991(4) |
| 15.25–18.18 | 1.025 | 1 | 1.000 | 1.021(5) | 0.996(7) | 0.996(7) | 1.010(6) | 0.986(7) |
| 18.18–21.68 | 0.991 | 1 | 1.000 | 0.997(5) | 1.006(6) | 1.005(5) | 0.995(5) | 1.003(5) |
| 21.68–25.85 | 1.015 | 1 | 1.001 | 1.020(5) | 1.006(7) | 1.007(6) | 1.019(6) | 1.007(6) |
| 25.85–30.82 | 0.995(2) | = coarse | 1.000(3) | 1.010(10) | = coarse | 1.014(8) | 1.018(10) | 1.022(8) |
| 30.82–36.74 | 1.010(5) | = coarse | 1.006(6) | 1.023(12) | = coarse | 1.015(12) | 1.034(13) | 1.025(12) |
| 36.74–74.24 (4 bins) | 0.996–1.002 | = coarse | 0.997–1.006 | 0.98–1.03 (≤2 %) | = coarse | 0.99–1.02 | | |
| 74.24–150 (4 bins) | 0.96–1.05 (stat 1.5–9 %) | = coarse | 0.97–1.05 | 1.03–1.43 (stat 11–28 %) | = coarse | 1.01–1.33 (stat 7–27 %) | | |
- The coarse-cell saw-tooth (−8.5 / +5.9 / −1.7 / +2.5 / −0.9 / +1.5 % in the six lowest crossx bins) is the within-cell ε(pT)
  slope; the finer axis removes it (by construction in the strict test, where these crossx bins are unions of new cells; in the
  split test to ≤ 1.3 % = 1–2 σ). Interpolation costs ≤ 0.3 % here and reduces the 25.85–36.74 GeV residual (strict 0.995/1.010 →
  1.000/1.006); above 37 GeV all procedures agree within stat (the split-test excess > 74 GeV is statistical: half-sample ε with
  N_eff ≲ 100 per cell; interpolation shrinks its bootstrap RMS by ~40 %).
### R2 — coarse η^pair and m views (cell-aligned for cell-wise ε)
- Strict: cell-wise procedures exact (0) below 105 GeV (105–150 GeV: 0.60 in the zero-reco fallback cells, as before); fine+interp
  max |r−1| per coarse pT panel 0.3 / 0.3 / 0.4 / 0.8 / 1.8 / 3.3 / 4.1 % (up to 105 GeV; η^pair,
  pull ≤ 2.5 except 4.2 at 9–12.79 GeV for 0.3 %) and ≤ 0.5 % below 52 GeV in m — the price of a non-cell-mean-preserving
  interpolation (ε(ln pT) concave at low pT → interpolated ε below the cell mean on average).
- Split: max |r−1| per panel identical between the three procedures within ≤ 0.5 % below 37 GeV (e.g. MC prior η 25.85–36.74 GeV
  5.0 % pull 3.8 in all three; data-like prior 12.79–18.18 GeV −5.7 % pull −7.5 in all three = the known gap-cell / central-cell
  within-cell η prior dependence, `pair_eta_w_shape_reco_eff_closure.md` F4) → the pT change neither creates nor removes them.

## Remaining Work
- Crossx propagation DONE for pp 2026-11-24 (`pp_crossx_propagation_202611.md`). Was: move `fill_pp24_fullsim_pair_reco_sf_cells.C` + the SF product to
  the fine pT axis with nodes (the builder writes nodes for pp_full, so the SF product then interpolates too); rerun crossx/R_AA.
- η^pair smoothness test + §3d within-cell systematic: port to the fine/interpolated product if still needed (macros refuse it now).

## Latest Stage
2026-10-31: Steps 1–5 DONE (code /review-analysis-code APPROVED it.3; result plots /review-plot APPROVED it.2; closure plots =
diagnosis). Open = Remaining Work (crossx propagation with D7; smoothness/§3d port; overlay after the full production).
