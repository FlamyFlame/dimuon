# pp24 MC trigger efficiency — TRUTH-BINNED variant (vs the reco-binned nominal)

**Mode:** Implementation. **Created:** 2026-10-27. **Session:** "trigger efficiency W-shape followup".
**Parents:** `mc_trigger_efficiency.md` (Steps 1/3), `mc_trigeff_single_value_pair_eff.md`,
`mc_trig_eff_closure.md`, `pp24_trig_eff_hybrid_application.md`. Nothing here changes the nominal
(reco-binned) procedure or any of its outputs.

> **2026-11-06:** rerun with 0.1 q·η singles, fit only, coarse pair pT, ε_ΔR = f (`mu4_fine_q_eta_no_dr_scale.md`). Truth q·η in a hole of the fine list is dropped by `EvalDomain`. Older numbers below are coarse q·η.

## Objective

Re-run the full pp24 MC-based 2mu4 trigger-efficiency procedure — single-muon ε_MC(pT, q·η), the
Step-3 ΔR correction ε_ΔR, the single-value pair efficiency ε^pair in the top 3 pair-pT bins, and
the closure (pair pT in pair-η bins; η^pair and m views) — with every efficiency BINNED and
EVALUATED in TRUTH quantities (numerator and denominator alike), and overlay truth-binned vs
reco-binned in every plot. Purpose: compare truth- vs reco-binned trigger efficiency (resolution /
migration effects), NOT MC–data.

## Autonomy Contract (DONE 2026-10-27 — every Done item met; kept for the record)
- Mandate: run autonomously to DONE; do NOT pause to confirm progress. Finishing a
  plan, a passing small test, or one pipeline stage is NOT a stopping point.
- Done = (1) code: one switch selects reco- or truth-binned for the WHOLE chain (fill → fits →
  plateau → ΔR fits → pair eff → closure), separate output names, stamped files, consumers throw on
  a mixed input; the data crossx refuses truth-binned products; (2) truth-binned products produced
  for pp_full Tight (Step 1 + singles fits, Step 3 + plateau + expo/polyu_fixedRp/interp fits for
  both signs in `nocorr`, single-value pair eff, closure `nocorr` incl. η/m views and crossx_hybrid);
  (3) overlay PNGs truth vs reco under
  `/usatlas/u/yuhanguo/usatlasdata/dimuon_data/plots/pp_trigger_efficiency/mc_based_truth_binned/`:
  Step-1 ε vs pT in q·η bins (μ+, μ−; markers + fits, no data), Step-3 fits per pair-pT bin as 2×3
  (OS top / SS bottom) for expo and polyu, single-value ε^pair, closure pair-pT-in-η (all OS +
  signal), closure η^pair and m views; (4) nominal reco outputs byte-unchanged (no overwrite);
  (5) doc + INDEX updated, committed. No /review-plot or /review-analysis-code loop (user: urgent).
- Stop-and-ask = ANY physics-results-bending ambiguity (no fixed list; use judgment;
  when unsure whether an ambiguity is blocking, treat it as blocking → AskUserQuestion).

## Physics Procedure (AUTHORITATIVE)

### 1. Motivation
The nominal MC trigger efficiencies are reco-level conditional probabilities binned in reco
quantities. Binning instead in truth quantities removes resolution/migration from the binning
variable (pT, q·η, ΔR, pair pT, η^pair); comparing the two shows how much the reco-binned
efficiencies, the ΔR correction and its closure depend on the binning space.

### 2. Top-level equations (same as nominal; only the binning/evaluation variables change)
ε_MC(x) = Σ_{sel, mu4-matched} w / Σ_{sel} w, x = (pT, q·η) of the muon;
ε_ΔR(ΔR; cell) = [Σ_{sel, 2mu4} w/(ε_MC(x₁)ε_MC(x₂))] / Σ_{sel} w in ΔR bins of a (pair pT, |η^pair|) cell, fitted, /C;
ε^pair(cell) = Σ_{sel, m-window, 2mu4} w / Σ_{sel, m-window} w;
closure C = Σ_{sel, 2mu4} w/ε_trig^pair / Σ_{sel} w.
**Reco-binned:** x, ΔR, pair pT, η^pair, (closure axes incl. m) = reco. **Truth-binned:** all of these
= truth (`truth_pt`, `truth_charge·truth_eta`, `truth_dr`, `truth_pair_pt`, `truth_pair_eta`,
`truth_minv`).

### 3. Sample selections (truth-binned; user-approved plan 2026-10-27)
pp24 fullsim FULL, Tight; truth-seeded reco-matched Pythia muons (unchanged).
| | Step 1 single μ | Step 3 ΔR | single value (top 3 pT bins) |
|---|---|---|---|
| WP | per-muon Tight | pair-level Tight (same vertex) | = Step 3 |
| reco kinematics | pT>4.5, \|η\|<2.4 | both legs | both legs |
| truth fiducial truth pT>4.5, \|truth η\|<2.4 | yes | both legs | both legs |
| gap cut (reco q·η windows) | yes | both legs | both legs |
| \|reco η^pair\| < 2.2 | — | yes | yes |
| forward low-pT veto | none | **truth** pT<7 ∧ **truth** q·η<−2 rejects a leg | = Step 3 |
| mass window | — | — | **reco** 1.08<m<2.9 (`sig`) |
| numerator | muon mu4-matched | pair fires 2mu4 | pair fires 2mu4 |
| binning | truth pT × truth q·η, truth charge | truth ΔR in truth (pair pT × \|η^pair\|) | truth cells |
Closure: same pair selection (+ reco signal cuts for the signal version); weights evaluated at
truth; spectra binned in truth pair pT / η^pair / m (default accepted by user, Q1).

### 4. Negative constraints
- Selections stay RECO (except the two named above). Truth-binned ≠ truth-selected.
- NEVER mix: a truth-binned ε must never be evaluated at reco quantities or applied to data; the
  crossx (data) refuses truth-binned mode.
- No binning change: same ParamsSet / CommonEffcyConfig axes as the reco-binned chain.
- Migration: a pair passing the reco cuts whose truth pair pT / |η^pair| falls outside the cell
  grid is NOT counted (reported).

## Design Decisions
- D2 (2026-10-27) ONE switch `MCTRIGEFF_BINNING` = reco (unset, default) | truth, resolved in
  `Utilities/MCTrigEffBinningSpace.h` (same pattern as `MCTRIGEFF_PAIRPT_4BIN`). Fill macros read the
  binning variables ONLY through neutral columns (`bin_*` singles; `b1_*`,`b2_*`,`b_pair_pt`,
  `b_pair_eta`,`b_dr`,`b_minv` pairs); product names carry `_truthbin` (after the WP token) via the
  shared path helpers (`dr_correction_sample_cfg.h`, `PairTrigEff::FileName`); plot tree
  `mc_based_truth_binned/truth_binned_only/` for single-space outputs; every product stamped
  (`TNamed mctrigeff_binning_space`), every loader checks it (no stamp = reco); the pp crossx calls
  `RequireReco`. Physics: a truth-binned ε has no data analogue, so it must be impossible to apply it
  to data or to evaluate it at reco quantities.
- D3 (2026-10-27) Evaluation domain: `MCTrigEffPairSel::EvalDomain()` = both legs' BINNING q·η in the
  fitted coarse range [−2.4, 2.2). No-op in reco (the reco gap cut removes q·η ≥ 2.2); in truth it
  drops pairs whose truth q·η migrated just outside, where no ε exists (same status as pairs whose
  truth pair pT / |η^pair| fall outside the cell grid). Part of `Step3PairSelection` in both spaces.
- D4 (2026-10-27) In truth space, Step 2, Step 4, sanity, corrected-MC, kn-stats, overlay and
  `_nogapcut` THROW (reco-only studies); `plot_mc_trig_eff` runs Step 3 only (its Steps 1/2 are
  MC-vs-data); the closure skips the data ε^nc diagnostic.
- D5 (2026-10-27) Closure series = what the default `nocorr` closure carries: `cascade`
  (ε₁ε₂ε_ΔR with the expo→polyu→interp/raw cascade) and `crossx_hybrid` (signal version). The plan
  text said "expo and polyu series"; separate per-form series exist only in `nocorr_9eta`, so the
  default closure is drawn as is (per-form fits are compared in the Step-3 figures).
- D1 (user defaults accepted 2026-10-27, "I approve"): Q1 closure in truth axes with reco cuts;
  Q2 keep crossx_hybrid with the SAME 3 named polyu cells; Q3 single value OS + `sig` only;
  Q4 skip Step 2, Step 4, sanity, Medium.

## Implementation Plan
1. [x] Switch header + path suffixes + stamps.
2. [x] Fill macros (Step 1/3, pair eff, closure) on neutral binning columns.
3. [x] Run truth chain.
4. [x] Overlay plot macros + PNGs.
5. [x] Doc/INDEX/commit (no review loop, user).

## Progress Log
- 2026-10-27 step 1–2 (code): NEW `Utilities/MCTrigEffBinningSpace.h`; `_truthbin` in
  `dr_correction_sample_cfg.h` (hist/singles-fit/closure/plateau/fit files, `DrCorrOutTag`) and
  `PairTrigEffEvaluator.h::FileName`; `MCTrigEffPairSelection.h::Step3PairSelection` veto on binning
  columns + `EvalDomain()`; `FillMCTrigEffHists.cxx` (Step 1 `bin_*`, truth charge split; Step 3 via
  shared selection, `b_*` axes, ε at `b1_/b2_`; stamp), `FitMCSinglesEffcy.cxx`,
  `FillMCTrigEffPairEff.cxx` (cells `b_pair_pt`×|`b_pair_eta`|, mass window reco `minv`),
  `FillMCTrigEffClosure.cxx` (all axes/weights `b_*`; data diagnostic reco-only),
  `plot_mc_trig_eff.cxx`, `fit_dr_corrections.cxx`, evaluators (`SingleMuEffEvaluator`,
  `DrCorrectionEvaluator`, `PairTrigEffEvaluator`, `MCEffEvaluator`) check stamps;
  `RDFBasedHistFillingPP.cxx` RequireReco; reco-only stats macros (`mc_pthat_slice_mass_statistics`,
  `mc_request_stats_boost`) RequireReco. Driver `pipelines/run_mc_trigeff_truth_binned.sh`; overlay
  macro `plot_mc_trig_eff_truth_vs_reco.cxx`. Reco products are NOT regenerated (existing, inputs
  of 2026-09-10 unchanged since).

- 2026-10-27 step 3: equivalence check (scratch RDF, OS tree): reco space — refactored
  `Step3PairSelection` = old reco-veto selection exactly (1 893 905 pairs), EvalDomain loses 0; truth
  space — truth veto keeps 1 893 945, EvalDomain drops 100 (5×10⁻⁵). Truth chain via the driver:
  20/20 singles fits status 0; 6 ΔR fit files (expo/polyu_fixedRp/interp × os/ss, `nocorr`); pair eff;
  closure `nocorr`. Truth closure cascade census: 23 expo + 1 interp (OS cell pT7×|η|3 expo baseline
  C = 0.195 rejected), 0 raw.
- 2026-10-27 step 4: 26 overlay PNGs in `plots/pp_trigger_efficiency/mc_based_truth_binned/`
  (step1_singles 2, step3_dr_fit/{expo,polyu_fixedRp} 8+8, single_value_pair_eff 1, closure 5).
  Single-space Step-3 by-products of `plot_mc_trig_eff` are in `.../truth_binned_only/`.

## Results & Observations
- **Single-muon ε_MC(pT, q·η):** the truth-binned and reco-binned efficiencies and fits are almost
  identical in every q·η bin. The differences that do show up are at the first pT bins (≲ 0.02)
  and in the statistics-limited high-pT points.
- **ε_ΔR fits:** most cells agree within errors. The visible differences are in the fit-unstable
  forward cells: in OS [2, 2.2) × [18.2, 25.8) GeV, for example, the reco expo fit makes a sharp
  step while the truth fit is smooth, although the points agree.
- **Single value ε^pair (OS, sig):** truth and reco agree within stat in all 9 cells, e.g.
  [52.2,74.2)×|η|<1: 0.3181±0.0109 (reco) vs 0.3215±0.0109 (truth).
- **Closure, inclusive:** all OS cascade 0.9976 (reco) vs 0.9986 (truth); signal cascade 0.9933 vs
  0.9938; signal cross-section weight 0.9945 vs 0.9950. Truth binning does NOT change the inclusive closure.
- **Closure, differential:** the two agree bin by bin over most of the plane. The one systematic
  difference is in the forward EDGE η^pair bins (|η^pair| ∈ [2, 2.2]): e.g. pT 18–26 GeV,
  η^pair ∈ [2,2.2): 1.02 (reco) vs 1.12 (truth); η^pair ∈ [−2.2,−2): 0.97 vs 1.06–1.09. These
  edge bins sit beside the reco |η^pair| < 2.2 fiducial cut, so migration across that edge is the
  likely cause. Not investigated further (no request).

## Remaining Work

## Latest Stage
(cleared — DONE 2026-10-27)
