# Data Analysis (pp and Pb+Pb)

<!-- TODO: Full documentation to be written. -->

## Overview

Processes real collision data from ATLAS Run 2 (pp17, PbPb15, PbPb18) and Run 3 (pp24, PbPb23, PbPb24, PbPb25, PbPb26).

**Active datasets (Run 3):** pp24, PbPb23, PbPb24, PbPb25, PbPb26. Run 2 datasets exist for cross-checks but are no longer maintained for new analysis decisions.

## Key files

| File | Role |
|------|------|
| `NTupleProcessingCode/DataAnalysisClasses.h` | `PPAnalysis`, `PbPbAnalysis` |
| `NTupleProcessingCode/DimuonDataAlgCoreT.{h,c}` | Data algorithm core |
| `NTupleProcessingCode/PPExtras.{h,c}` | pp-specific processing |
| `NTupleProcessingCode/PbPbExtras.{h,c}` | PbPb-specific (centrality, event selection) |
| `NTupleProcessingCode/PbPbEventSelConfig.h` | PbPb event selection cut configuration |
| `RDFBasedHistFilling/RDFBasedHistFillingPP.cxx` | pp RDF filler |
| `RDFBasedHistFilling/RDFBasedHistFillingPbPb.cxx` | PbPb RDF filler |
| `plotting_codes/trig_effcy/TrigEffPlotterPP.cxx` | pp trigger efficiency |
| `plotting_codes/trig_effcy/TrigEffPlotterPbPb.cxx` | PbPb trigger efficiency |

## Trigger modes

| Dataset | Trigger | `trigger_mode` | Suffix |
|---------|---------|----------------|--------|
| PbPb23/24/25/26 | single mu4 | 1 | `_single_mu4` |
| pp24 | 2mu4 | 3 | `_2mu4` |

See `DatasetTriggerMap.h` for the full mapping.

## Resonance-cut modes (`resonance_cut_mode`)

The OS resonance veto is applied **OS-only at the ntuple stage** (`DimuonAlgCoreT::ResonanceTagging`). `resonance_cut_mode` selects the veto list and the output-file suffix:

| Mode | Suffix | Veto list (`ParamsSet`) | Used for |
|------|--------|--------------------------|----------|
| 1 (default) | `` (file ends `_mindR_0_02`) | `minv_cuts` (V1): `{0,1.06},{2.9,3.3},{3.55,3.8},{9.08,10.5}` — removes the **entire** light-resonance continuum below 1.06 | **Nominal / cross-section / R_AA** |
| 2 | `_res_cut_v2` | `minv_cuts_v2`: narrow per-peak `{0,0.6},{0.72,0.85},{0.94,1.06},{2.9,3.3}` | **Trigger efficiency** (`trigger_effcy_calc=true` auto-sets mode 2) |
| 0 | `_no_res_cut` | none | **Resonance templates** (φ/J/ψ shapes), MC studies needing resonances present |

**Why nominal uses V1, trigger-eff uses V2:** for the **generic** (no-signal-cut) same-/opposite-sign histograms, V1 removes the light-resonance continuum *cleanly*, whereas V2 cuts only the narrow peak windows and **leaves continuum tails between the windows** that would skew the generic SS/OS plots. Trigger efficiency *wants* V2 precisely so it can probe efficiency in the low-mass region *between* the peaks.

**Key fact:** after the **signal selection** (minv ∈ [1.08, 2.9]) V1 / V2 / none are **identical** — the signal window already excludes every resonance window. So the choice only matters for non-signal-cut (generic / 0–4 GeV template-fit) histograms. (Convention also in memory `project_resonance_cut_modes`; OS-only veto detail in `project_os_resonance_veto`.)

## Condor submit files

- `run_pp_17.sub`, `run_pp_24.sub` -- pp data
- `run_pbpb_23.sub`, `run_pbpb_24_nominal.sub` -- PbPb data
- Various specialized `.sub` files for trigger studies, single-muon trees, etc.
- `run_pbpb_single_mu_only_evts.{sh,sub}` -- Pb+Pb single-muon trees from SINGLE-MUON-ONLY events (below)

## Single-muon trees from single-muon-only events (Pb+Pb, `single_muon_only_events`)

Input of the data-driven mixed-event combinatoric template (`docs/tracking/template_fit_analysis_decisions.md`
TF10 §4c; mixing partners within |Δcentrality| < 5 %). Flag `PbPbAnalysis::single_muon_only_events = true`
(requires `output_single_muon_tree = true`, `pbpb_run3_mu4_force_nominal = true`, trigger_mode 1; Run 3 only; throws
otherwise). After the Pb+Pb event selection, an event is kept iff **exactly one** muon passes the NTP single-muon
selection with the **Medium** WP (`PassSingleMuonSel`, a per-muon mirror of `PassCuts_DataCore` + `PassD0Z0_DataCore`:
combined/Medium/IDCuts/MuonCuts, |η| ≤ 2.4, pT ≥ 4.5 GeV, one-sided Δp/p, PV |d0|, |z0 sinθ|; no gap cuts) and that
muon is matched to HLT_mu4_L1MU3V. The veto is counted with Medium for both WPs, so the trees are disjoint from the
Tight and the Medium pair samples; `requireTight = true` additionally requires the muon Tight (Tight ⊂ Medium events).
`ev_centrality` follows the pair convention (`MuonPairPbPb::PairValueCalcHook`). Output
`single_muon_trees_pbpb_20YY_part<N>_single_mu4_mindR_0_02[_tight]_single_mu_only_evts.root` (tree `muon_tree`,
branch `MuonObj` = `MuonPbPb`) + bookkeeping histogram `h_single_mu_only_evt_counts` in the matching
`hists_cut_acceptance_*` file. Usage: `run_pbpb_single_mu_only_evts.sh <year> <tight 0|1> <part>`.
Produced 2026-11-13 for Pb+Pb 2024 only (hadded `single_muon_trees_pbpb_2024_single_mu4_mindR_0_02[_tight]_single_mu_only_evts.root`:
Medium 34 653 842 muons, Tight 32 803 538; ≥ 84 k muons in every 5 % centrality class up to 85 %).

## pp24 jet-triggered sample (`jettrig_sample`)

The trigger-efficiency DATA check on events selected by jet-only triggers + ≥ 2 reco muons, i.e. by NO muon trigger
(`docs/tracking/pp24_jettrig_mu4_dr_data_check.md`; skim `pp24_jet_triggered_dimuon_skim.md`). Flag
`PPAnalysis::jettrig_sample = true`: pp 24 only, `trigger_mode` 0 or 1, incompatible with `isMinBias`. It switches only
I/O and bookkeeping; every selection is the nominal trig-eff one.
- Input `pp_2024_jettrig/data_pp24jet_part<N>.root` (N ≤ `PPExtras::kJetTrigFileBatchMax`); outputs in the same
  directory, with run suffix `_pp_2024_jettrig`. Mode 0 gets the suffix `_notrig`, not `_min_bias`. The single-muon pass
  writes its own `hists_cut_acceptance_single_muon_trees_*`.
- Extra event-level branches beside `MuonObj` / `MuonPairObj`: `ev_pass_HLT_mu4`, `ev_pass_HLT_2mu4`, `ev_mu4_prescale`
  (from the skim's `f_HLT_mu4_L1MU3V_prescale`). The single-muon pass throws without it.
- One I/O definition: `Utilities/PPJetTrigConfig.h`. Env `JETTRIG_DIR` overrides the directory for dev/stand-in tests only.
- Usage: `run_pp_24_jettrig.sh <part> <tp|pairs|singles>`, or `pipelines/pipeline_pp_jettrig_trig_eff.sh`.

## PbPb event selection

**Five cuts, applied in this order.** The order and the names are fixed by the
`PbPbEvSelCut` enum in `NTupleProcessingCode/PbPbEventSelConfig.h`, which is included by
BOTH the derivation and the application so the two cannot drift; every threshold is
*derived per year from that year's own data* and stored in
`~/usatlasdata/dimuon_data/pbpb_20YY/event_sel_cuts_pbpb_20YY.root`.

| # | `kPbPbEvSelCutLabel` | What is required | Form of the threshold |
|---|---|---|---|
| 1 | `ZDC_FCal_banana` | ZDC E_total below the banana curve at that FCal E_T^{A+C} | TGraph `g_ZDC_FCal_cut`, per-0.1-TeV-FCal-slice two-band Gaussian fit: `max(main μ+5σ, pile-up μ_bg−3σ_bg)` |
| 2 | `ZDC_time` | a_lo < t_A < a_hi AND c_lo < t_C < c_hi, per year from `PbPbZdcTimeCut()` (`PbPbEventSelConfig.h`): ±1.5 ns default; **2025 t_A > −4 ns** (user 2026-10-20, was −0.6 from 2026-10-12: off-centre t_A clusters = side-A ZDC high-gain range (E_A ≈ 10 n) → suspected HG/LG time miscalibration, mostly good events; TEMPORARY until the 2025 ZDC reprocessing; 2026 +0.8 ns upper edge REVERTED 2026-10-13 — runs 522200/522041 dropped instead; `docs/tracking/pbpb_zdc_time_cut2_window.md`) | 4 scalars `ZDC_time_{A,C}_{lo,hi}_ns` (read via `PbPbReadZdcTimeWindow`, which throws on a stale file); 2023/24 files: legacy `ZDC_time_cut_ns` |
| 3 | `ZDC_preamp` | NOT (both sides' preamp sums above threshold) — fails only if A **and** C exceed it | scalars `ZDC_preamp_{A,C}_cut_ADC`; per-run μ+7σ from the optional `t_preamp_per_run` tree where the year's cuts file provides it (2025, 2026) |
| 4 | `nTrk_frac` | N_trk^HItight / N_trk^total above a lower bound, vs N_trk^total | TGraph `g_ntrk_frac_cut_lo`, per-slice Gaussian μ−5σ |
| 5 | `nTrk_FCal_band` | N_trk^HItight inside a band vs FCal E_T^{A+C} | TGraphs `g_ntrk_fcal_cut_{lo,hi}`, per-slice Gaussian [μ−5σ, μ+5σ] |

Cut 1 targets the out-of-time / pile-up band that sits above the main hadronic band in the
ZDC–FCal plane; cuts 4 and 5 target events whose track multiplicity does not match the
calorimeter activity. The **nominal** cut-1 procedure is the two-band Gaussian fit above; an
**alternative quadratic** ("alt banana") procedure exists as a cross-check only — it writes
`event_sel_cuts_pbpb_20YY_alt.root` and its own plot directory, and **no analysis stage reads
it**. Both are documented slide-by-slide, with the physics of the two bands, in
`docs/tracking/event_selection_banana_cut_comparison.md`.

**Where things live:**
- Definition / key names / cut order: `NTupleProcessingCode/PbPbEventSelConfig.h`
- Application: `PbPbExtras::PassEventSel()` (and `InitEventSel()`, which throws if the year's
  cuts file is missing) in `NTupleProcessingCode/PbPbExtras.c`
- Derivation + per-cut figures: `plotting_codes/event_selection/plot_pbpb_event_sel_event_level.cxx`
  (event-level distributions, cut 1) then `plot_pbpb_event_sel_cuts.cxx` (cuts 2–5)
- Run-quality exclusions (applied before every step, incl. the cut derivation): `PbPbBadRuns()` in
  `PbPbEventSelConfig.h` — 2023: 461674, 462964 (ZDC problems); 2026: 522384, 522408 (D7, 2026-10-12)
  + 522200, 522041 (D8, 2026-10-13, TEMPORARY pending collaborators); `PbPbBadLBRanges()` — 2026:
  522336 LB 344–521, 522355 LB ≥ 448. pp24: `PPBadLBRanges()` in `PPEventSelConfig.h` — run 488456
  LB 84–220 (applied in `PPExtras.c`). Any change must move the luminosity in `Utilities/PbPbSampledLumi.h` and
  `PbPbBaseClass.h::make_crossx_factors_pbpb_<yr>()` in the same commit.

<!-- TODO: Document pipeline steps, validation, plotting -->
