# Pythia Fullsim Overlay Analysis

Pythia di-muon pairs from open heavy-flavour decays, fully simulated and reconstructed with HIJING (or Zmumu / data) overlay. Measures muon-pair reconstruction efficiency and detector response as a function of centrality in Pb+Pb conditions.

## Sample types

Controlled by `FullSimSampleType` enum (`MuonObjectsParamsAndHelpers/FullSimSampleType.h`):

| Enum value | Label | Overlay | Input directory (test) |
|-----------|-------|---------|----------------------|
| `hijing` (`pbpb_year = 24`, DEFAULT) | `hijing_overlay_pbpb24` | HIJING b = 0–5 fm, **Pb+Pb 2024 conditions** (r17913; vtx z = −71.2 mm) | `usatlasdata/pythia_fullsim_hijing_overlay_test_sample/` |
| `hijing` (`pbpb_year = 23`) | `hijing_overlay_pbpb23` | HIJING b = 0–5 fm, Pb+Pb 2023 conditions (r17618 / r17662) | `usatlasdata/pythia_fullsim_hijing_overlay_test_sample_pbpb23/` |
| `zmumu` | `zmumu_overlay_pp24` | Z->mumu | `usatlasdata/pythia_fullsim_zmumu_overlay_test_sample/` |
| `data` | `data_overlay_pp24` | Real data | `usatlasdata/pythia_fullsim_data_overlay_test_sample/` |

Helper functions `FullSimSampleInputDir()`, `FullSimSampleLabel()`, `FullSimSamplePlotDir()`, etc. derive all I/O paths from the enum **and the conditions year** (`pbpb_year`, default 24). The year is a
knob everywhere the overlay is read or written: `overlay_pbpb_year` on `PythiaAlgCoreT`, `RDFBasedHistFillingPythiaFullsimOverlay` and `PythiaFullsimRecoEffPlotterOverlay`; `OVERLAY_YEAR` (env,
default 24) in `pipeline_pythia_fullsim_overlay.sh` / the `run_pythia_fullsim_overlay*.sh` scripts; `overlay_year` (last argument) on every MC trigger-efficiency macro. Sanity-check code that
studies r17618 / r17662 / r17663 explicitly names the `_pbpb23` directory. Per-sample directory layout (MC-only products in `mc_trig_eff/`, `reco_eff/` subtrees; NTP + hist-filling outputs flat):
`FullSimSampleType.h` "PER-SAMPLE DIRECTORY LAYOUT" / `pipelines/fullsim_sample_layout.sh`.

**NTUP file names (since 2026-09-17):** `Pythia_5p36TeV_<beam>_hQCD_DiMu_pTH<lo>_<hi>.FullSimHIJINGOverlayPbPb<yy>.vtxz<z>mm_b<lo>_<hi>fm.NTUP.root` — the tag carries the conditions year
and the production configuration (pinned vertex z, HIJING impact-parameter interval; Pb+Pb 2024 requests 5 z points × 4 b intervals on top of 4 beams × 6 slices). `FullSimSampleFileTag(hijing, year)`
= `FullSimHIJINGOverlayPbPb24.vtxz-71_2mm_b0_5fm` (r17864) / `FullSimHIJINGOverlayPbPb23.vtxz-3_3mm_b0_5fm` (r17618); `FullSimOverlayConfigTag(year)` returns the ONE configuration on disk per
year — chaining several z / b points is a physics decision (b intervals carry different cross-section fractions) to be taken when they exist, not a glob. Full naming rule + skim side:
`SkimCode/README.md` "Overlay NTUP naming".

**Vertex-z weight (Pb+Pb 2024 FULL production, user decision 2026-10-29):** the production is UNIFORM over the 5 z points; when combining them, apply a per-event weight w_z = f_z / (N_z/N) per beam × slice × b group, f_z = 0.08 : 0.23 : 0.38 : 0.23 : 0.08 for z = −71.2 / −28.5 / −4.8 / 18.9 / 61.6 mm (Gaussian μ = −4.8, σ = 47.4 mm). Not implemented yet — `docs/placeholder.md` item 12.

**Impact-parameter (b) weight (user 2026-11-12, `tracking/pbpb_overlay_full_efficiencies.md` D1/D4):** each b interval (0–5, 5–9, 9–12 fm) carries weight 1/3, normalized per (beam, slice, b): w = σ·ε_filt·r_iso·(1/3)/N(beam, slice, b)·w_z (stored as `ev_w_b`). An unfarmed (beam, slice, b) cell is ISOSPIN-COMPLETED (the present beams of that (slice, b) scaled by S_all/S_present, S = Σ r_iso σε), so every slice keeps its full σ in every b interval; a missing pn/np/nn beam is fatal in config-set mode.

**Duplicated Pythia events (USER RULE 2026-11-24, automatic, also for future datasets):** some EVNT files were simulated in two configurations. The
config-set NTP keeps ONE copy per Pythia event within each (beam, slice) (first in chain order b, z, merge tid), skips the others and excludes them from
every N (w_z, w_b, σ/N, `cfgset_counts`); they are listed in the output tree `dropped_pythia_duplicates`. Standalone raw-NTUP readers must skip the same events.
Reused HIJING events are kept (each overlaid event counts). Details: `tracking/hijing_overlay_pbpb24_full_sample_ntp_qa.md` §9.

**FULL production (Pb+Pb 2024, since 2026-11-09): NTP config-set mode** — `NTupleProcessingCode/run_pythia_fullsim_overlay_full_sample.sh MODE SET [KIN]`
(Condor: `submit_pythia_fullsim_overlay_full_sample_condor.sh`, frozen code snapshot, per-slice jobs → hadd). SET = `b0to12` (5 z × b 0–5/5–9/9–12, the
PRODUCTION set), `b0to12p` (+ the REGENERATED b > 12 fm, 4 intervals 1/4 each; D25, production from the next frozen-record rerun) or `b12p`
(b > 12 fm alone, QA). b12pfm merge tids < 53867003 (obsolete b = 0 production or superseded old-HIJING-HITS 12+; user 2026-12-09) → fatal; a (slice, b) interval with no farmed beam →
fatal in production. Input = every dataset recorded in the farm record of `pythia_fullsim_hijing_overlay_full_sample/` (LGD farm, read over
xrootd), with part-count and entry checks; unrecorded farm files are reported `EXCLUDED`. The record is the LIVE `merging-record.txt` by default
or a FROZEN copy via `OVERLAY_FARM_RECORD` / `overlay_farm_record` (2026-11-25 analysis pass: `merging-record_frozen_20261125.txt`, 345 merges,
7 071 920 events), stamped in `meta_tree_out` UserInfo `overlay_farm_record`. Weight = σε(e8599 nPDF)·r_iso(4:6:6:9)/N(beam, slice over the set)·w_z (vertex-z Gaussian weight, placeholder item 12). Centrality =
2023 FCal edges (placeholder item 15). Per-muon fields `ev_cfg_vtxz`, `ev_cfg_b`, `ev_beam`, `ev_kin`, `ev_w_vtxz`, `ev_vtx_x/y/z`, `ev_truth_vtx_z`;
output trees `event_tree` (one row per event) and `cfgset_counts` (events + w_z per kin/beam/config). MODE `mc_trig_single_muon_mupt4` = the
single-muon MC-trigger tree with the reco good-muon pT threshold at **4.0 GeV** (`fullsim_reco_mu_pt_min`, suffix `_mupt4`; only legal there, every
other mode 4.5) so the mu4 turn-on fit can start at 4 GeV (mu4_fine_q_eta_no_dr_scale.md D15). Outputs `muon_pairs_pythia_fullsim_hijing_overlay_pbpb24_no_data_resonance_cuts[_mc_trig]_cfgset_<SET>[_mupt4][_single_muon].root`.
QA plots: `plotting_codes/overlay_full_sample_qa/`, tracking `hijing_overlay_pbpb24_full_sample_ntp_qa.md`.

**Efficiency chains on the FULL production (2026-11-12/14, tracking `pbpb_overlay_full_efficiencies.md`) — ONE-CLICK driver
`pipelines/run_pbpb_overlay_mc_efficiencies.sh`** (`OVERLAY_KEY=overlay` FULL = default/production, `overlay_test` + `OVERLAY_YEAR=24|23`
= legacy test samples; `STAGES="trig drfit closure recoeff"`; loops all PbPb centrality classes 0–5/5–10/10–20/20–30/30–50/50–80 %):
- OPT-IN MC mu4 SINGLES VARIANT (2026-12-10, `pbpb_mu4_fullpt_monotonic_fit.md` step 6): `MCTRIGEFF_MU4_SINGLES_VARIANT=fp_D_l8_w2_d03`
  (whitelist, FULL only) runs Steps 3/4 + ΔR fits + closure on MC mu4 singles converted from the joint full-pT centrality fit
  (`pbpb_mu4/make_mc_mu4_singles_variant_files.cxx`, run first) with ALL products in `<overlay FULL>/mu4_singles_variants/<v>/mc_trig_eff/` and
  plots in `plots/pbpb_trigger_efficiency/mu4_singles_<v>/` (`DrCorrSample::products_dir`); Step 1/2 + singles refit, Stage-1 plots, D30 and
  recoeff are not run; crossx / FitMCSinglesEffcy / fixed-path macros throw under the env. Compare plots: `plot_pbpb_dr_fits_presentation.cxx+(step,
  "nominal", true, true)` and `plot_pbpb_mc_trig_eff_closure.cxx+(true)` with the env set. Unset = nominal (byte-identical paths).
- MC trig eff: Step 1 from 4 GeV, 0.1 q·η bins, form `fermi_expu_wmin0p2_lmax15` (= the pp default; ranked best on Pb+Pb data 23–26 and the
  overlay MC), CENTRALITY-BINNED free fits (final decision D11), pp D28 forward low-pT exclusion (D8); Step 3 (cross term) / Step 4
  (single-mu4 leg) per centrality; ΔR corrections = FITTED small-ΔR enhancement forms ONLY (D15, 2026-11-16): `expo_enh`,
  `polyu_enh_rp05` (A ≥ 0, coarse far-ΔR points), in 3 |η^pair| cells and 9 η^pair cells; NO interpolation, NO raw-bin fallback, NO
  C/measured-plateau screen; a cell without an accepted fit gets ε_ΔR = 1. (`interp`, `expo`, `polyu_fixedRp`, `polyu_enh` retired for
  the FULL overlay; the TEST samples keep the legacy methods.) Plot dirs per centrality: `step1_single_mu4`, `step2_dr_binned_single_mu4`,
  `step3_cross_term_dr_correction`, `step4_single_mu4_dr_correction`, `step3_cross_term_dr_fit`, `step4_single_mu4_dr_fit`
  (single source `DrCorrStepDir` in `dr_correction_sample_cfg.h`; pp keeps `step<N>_dr_fit` etc.).
- Pb+Pb ΔR cells (D18 + D20 + D31, `tracking/pbpb_overlay_full_efficiencies.md`): barrel |η^pair| < 1.05 / endcap 1.05–2.2 (D31, 2026-12-10; the
  FULL Step-3/4 hists are filled on {−2.2, −1.05, 1.05, 2.2}, `DrCorrBarrelEndcapFilledEtaEdges`; evaluators read the edge from the fit files) × coarse pair pT × centrality
  unit per (pT, |η|) cell (`DrCorrD20CellRules` in `dr_correction_sample_cfg.h`: own class < 36.74 GeV with the neighbour-mean backup of an
  isolated rejected class; merged units 0–10/10–20/20–80 % or 0–80 % above; high-pT options A = fit / B = ε_ΔR = 1; endcap ≥ 74.24 GeV
  none). Nominal form polyu_enh_rp05 (D22; Steps 3 + 4), expo_enh = form systematic. Applied by `PbPbDrCorrD20Evaluator`; same sign
  (preliminary) by `PbPbDrCorrSSD20Evaluator` (0–80 % per-pT fits, joint S3/S4 rejection). Fit plots `plot_pbpb_dr_fits_d18.cxx`
  (`mc_based/{opposite_sign,same_sign}/`); compact OS presentation set (D31, one 2×2 PNG per step × pair-pT bin: barrel | endcap ×
  0–20 % | 20–80 % units) `plot_pbpb_dr_fits_presentation.cxx` → `mc_based/opposite_sign/presentation/`.
- Pb+Pb union MC closure `RDFBasedHistFilling/FillPbPbMCTrigEffClosure.cxx`: p = ε_ΔR^single(ε1+ε2) − ε1ε2 ε_ΔR^cross, series nodr /
  expo option A / expo option B / rp05 option A (product `_union_d20_nocorr_2eta`); plots `plot_pbpb_mc_trig_eff_closure_views.cxx`
  (per class: pT in η^pair panels, η^pair, m; full pT range) and `plot_pbpb_mc_trig_eff_closure.cxx` (vs centrality, 3 pT ranges), all
  under `mc_based/opposite_sign/closure/`. D21 (user 2026-11-24, TEMPORARY, not propagated): nominal = no ΔR correction for pair
  pT > 52.23 GeV (`kDrCorrD20NominalOption = 'B'`); closure figures show no trigger / ΔR-corrected (fits) / no ΔR correction.
- Pair reco eff EVENT CLASSES (user 2026-12-07, `docs/tracking/pbpb_reco_eff_ntrk_binning.md`): N_trk^{HI Tight} VALUE classes
  (`MuonObjectsParamsAndHelpers/PbPbRecoEffNtrkBins.h`: 0, 450, 900, 1100, 1300, 1550, 1800, 2000, 2250, 2550, ∞; pair-level
  `ntrk_HItight`, no centrality cut) = NOMINAL, sample key `overlay_ntrk`, products `..._full_ntrk<lo>_<hi>`, plots
  `reco_eff_pair/tight/ntrk_binned/ntrk<lo>_<hi>/` (DD10, 2026-12-16), weights tag `PbPbRecoEffNtrk::kWeightsTag` (full-range N_trk weight; enforced), truth-binned legs
  written by the migration filler. The occupancy-centrality key `overlay` (`_ctr<lo>_<hi>`) is FROZEN (the current Pb+Pb crossx reads
  its `_sf_` products) — entry-point argument `binning = "ctr"`. Trigger efficiencies stay centrality-binned.
  - ε vs N_trk class differential in pair pT (columns, reco-eff axis) × η^pair (lines), 4 pT bins per PNG, reco-binned m-integrated SF_2024:
    `plotting_codes/reco_effcy_ntrk_binning/plot_reco_eff_ntrk_in_pt_eta_bins.cxx` → `plots/reco_eff_pair/tight/ntrk_dependence_pt_eta/`: NOMINAL = ε/⟨ε⟩, ⟨ε⟩ = ΣN[R]/ΣN[T] of the same (pT, η^pair) bin over all
    N_trk classes (user 2026-12-16); plain ε in `unnormalized/`. Same macro: `ntrk_dependence_pt/eps_vs_ntrk.png` = η^pair-integrated
    ε/⟨ε⟩ on the reco-eff pT bins, 4 bins per subplot.
- Pair reco eff: 3D (pT, η^pair, m) cells per event class on the pp FINE low-pT pair-pT axis `ParamsSet::pair_pt_reco_effcy_bins` +
  the pp ln-pT interpolation (DEFAULT since D17, user 2026-11-23: the coarse cells miss the strong low-pT dependence and the pT-dependent
  η^pair shape); coarse axis = opt-in env `PAIR_RECO_EFF_OVERLAY_PTCOARSE=1` (`_ptcoarse` products, `reco_eff_pair_ptcoarse/` plots; used
  by `reco_binned/plot_overlay_fullsim_pair_reco_eff_pt_binning_compr.cxx` only); `PAIR_RECO_EFF_OVERLAY_PTFINE` is retired (throws);
  truth-binned ε stays on the coarse RDF axis (as pp); TEST overlay coarse. Closures: nominal ptfine3D_m_interp under `closure/`; strict / split / data-reweighted closures
  (`reco_binned/fill_overlay_fullsim_reco_eff_split_closure.C`, rw target `fill_pbpb_data_pair_eta_smoothness.C`).
- Product names: every FULL product carries `hijing_overlay_pbpb24_full_ctr<lo>_<hi>` (0–5 % included); TEST products keep their old names.
- MC centrality: 2023 FCal edges (placeholder item 15); 50–80 % is filled only by the b 9–12 fm tail (~50–65 %) until the "12+" slices
  are regenerated — read with caution.
- NOT yet propagated to Pb+Pb yields / crossx / R_AA.

**Test samples (legacy, `isTestSample = true` / key `overlay_test`):** both test samples have 6 NTUP files (one per pT-hat slice, ~10k events each, pp beam only): pbpb23 (r17618) and, since
2026-10-15, pbpb24 (r17913; the temporary `allow_missing_slices = (year == 24)` of the single-slice period is deleted — a missing slice is fatal again). When full overlay samples become
available, update `FullSimSampleType.h` paths and the Condor `.sub` file queue count.

**AMI weights (USER RULING 2026-10-15; `docs/ami_weights.md`).** The weight is the Pythia EVGEN's σ·ε_filt. The **pbpb24 TEST** sample's Pythia events were (re)generated under
evgen tag **e8613** (Pythia8 v312) → `PythiaEvgen::e8613`, `ami_info_e8613/` (table A2), all 6 slices incl. pTH125_300. The **pbpb23 TEST** sample → e8599 nPDF (table A). **The
FULL-size HIJING-overlay production again uses the existing e8599 nPDF evgen (4 isospins, nuclear PDF) as input — NOT regenerated with e8613 — so the full-sample overlay analysis uses
the e8599 weights (table A).** Selected by `FullSimSampleEvgen(type, isTestSample, overlay_pbpb_year)`; the AMI `version` (e-tag) is checked in `PythiaAlgCoreT` because e8599 and
e8613 share DSIDs 802776–802781. Tracking: `docs/tracking/hijing_overlay_pbpb24_test_6slices.md`.

**r-tag sanity comparison (2026-09-16):** `NTupleProcessingCode/run_pythia_fullsim_overlay_pbpb23_pTH125_300_slice.sh {pair,single_muon,mc_trig,mc_trig_single_muon}` reprocesses the
pbpb23 sample restricted to the pTH125_300 slice (symlink dir `..._pbpb23/r17618_pTH125_300_run/`, outputs suffixed `_r17618pTH125_300`) as the like-for-like reference for the single-slice
r17864 sample; `plotting_codes/overlay_rtag_checks/plot_r17864_{event_level,vs_r17618_pTH125_300}.cxx` make the comparison plots. Results and the r17864 verdict (broken calorimeter
response, −11 % reco efficiency): `docs/tracking/hijing_overlay_pbpb24_test_sample_skim.md`.

## Key files

### NTuple processing (Stage 1)

| File | Role |
|------|------|
| `NTupleProcessingCode/PythiaAnalysisClasses.h` | Defines `PythiaFullSimOverlayAnalysis` (concrete class) |
| `NTupleProcessingCode/PythiaAlgCoreT.{h,c}` | Template algorithm core; drives event loop |
| `NTupleProcessingCode/PythiaFullSimExtras.{h,c}` | Reco-truth matching, muon quality cuts |
| `NTupleProcessingCode/PythiaFullSimOverlayExtras.{h,c}` | Overlay-specific: centrality, FCal_Et, beam type, weight normalization |
| `NTupleProcessingCode/PythiaTruthExtras.{h,c}` | Truth ancestry tracing (HF origin tagging) |
| `NTupleProcessingCode/run_pythia_fullsim_overlay_condor.sh` | Condor worker script |
| `NTupleProcessingCode/run_pythia_fullsim_overlay.sub` | Condor submit file (queue 1, temporary) |

### Histogram filling (Stage 2)

| File | Role |
|------|------|
| `RDFBasedHistFilling/RDFBasedHistFillingPythiaFullsimOverlay.cxx` | RDF filler: per-centrality filters, 6 quality categories |
| `RDFBasedHistFilling/RDFBasedHistFillingPythiaFullsim.cxx` | Parent: fullsim-specific hist vars (reco effcy, det response) |
| `RDFBasedHistFilling/RDFBasedHistFillingPythia.cxx` | Grandparent: pair categorization (op, single_b) |
| `RDFBasedHistFilling/var1D_pythia_fullsim.json` | 1D variable definitions for fullsim |

### Plotting (Stage 3)

| File | Role |
|------|------|
| `plotting_codes/reco_effcy/PythiaFullsimRecoEffPlotter.cxx` | Base + PP + Overlay plotter classes |
| `plotting_codes/reco_effcy/plot_reco_effcy_pythia_fullsim_pp24.cxx` | Standalone pp caller script |

### Shared

| File | Role |
|------|------|
| `MuonObjectsParamsAndHelpers/FullSimSampleType.h` | Enum + I/O path helpers |
| `MuonObjectsParamsAndHelpers/PbPbBaseClass.h` | Centrality binning (CRTP): `{0,5,10,20,30,50,80}` |
| `MuonObjectsParamsAndHelpers/MuonPairPythia.h` | `MuonPairPythiaFullSimOverlayWTruth`, `MuonPythiaFullSimOverlayWTruth` |

## Class hierarchy

```
PythiaFullSimOverlayAnalysis
  inherits PythiaAlgCoreT<MuonPairPythiaFullSimOverlayWTruth, MuonPythiaFullSimOverlayWTruth, Self,
                           PythiaFullSimExtras, PythiaFullSimOverlayExtras, PythiaTruthExtras>
  inherits PythiaFullSimExtras       -- reco-truth matching, medium/tight quality cuts
  inherits PythiaFullSimOverlayExtras -- overlay branches (centrality, FCal_Et, beam type)
  inherits PythiaTruthExtras          -- truth HF ancestry tracing

RDFBasedHistFillingPythiaFullsimOverlay
  inherits RDFBasedHistFillingPythiaFullsim  -- fullsim hist vars
  inherits PbPbBaseClass                      -- centrality bins

PythiaFullsimRecoEffPlotterOverlay
  inherits PythiaFullsimRecoEffPlotterBase   -- all plot logic
  inherits PbPbBaseClass                      -- centrality loop
```

## Pipeline

```bash
./pipelines/pipeline_pythia_fullsim_overlay.sh hijing [--dry-run]
```

Modes: `hijing`, `zmumu`, `data`. The `--dry-run` flag skips Condor submission and runs stages 2-5 using existing NTP output.

### Stage 1: NTuple processing

**What it does:** Reads NTUP files containing Pythia dimuon events overlaid on HIJING (or other) backgrounds. For each event, traces truth muon ancestry to tag HF origin, matches truth muons to reconstructed muons, applies quality selections, and writes flat `muon_pair_tree_sign1/sign2` trees.

**Overlay-specific processing:**
- Reads centrality (`avg_centrality`), calorimeter energy (`FCal_Et_A/C`), beam type
- Only processes pp beam type (`overlay_only_pp = true` by default)
- Weight: `ami_weight * nominal_beam_ratio / N_beam` (accounts for beam-luminosity ratio in overlay)
- Sets `fill_kn_trees_fullsim = true` to process all 6 kn ranges in a single job

**Condor:** Single job (`queue 1` in `.sub` file). Worker script: `run_pythia_fullsim_overlay_condor.sh <sample_type>`.

**Output:** `muon_pairs_pythia_fullsim_{label}_no_data_resonance_cuts.root`

### Stage 2: Histogram filling

**What it does:** Reads the flat trees via RDataFrame. Creates per-centrality filters on `avg_centrality` using bin edges `{0,5,10,20,30,50,80}`. For each centrality bin and pair category (`_op`, `_single_b`), fills histograms under 6 quality categories:

| Category suffix | Selection |
|----------------|-----------|
| (none) | All pairs in centrality bin |
| `_pass_medium` | `pair_pass_medium` |
| `_pass_tight` | `pair_pass_tight` |
| `_pass_signal_truth` | Truth-level signal region |
| `_pass_medium_and_signal_truth_and_reco` | Medium + truth+reco signal |
| `_pass_tight_and_signal_truth_and_reco` | Tight + truth+reco signal |

Signal region: `truth_minv in [1.08, 2.9]`, `truth_pair_pt > 9`, **both muons passing
`ParamsSet::single_mu_fiducial_gap_cuts` on truth q·η** (applied on both legs before the
pair-level cut), and `|truth_pair_eta| < ParamsSet::pair_eta_fiducial_max`. No ΔR cut
(`dr > 0.05` was removed 2026-06-22).

Also fills inclusive (no centrality cut) histograms via the parent `RDFBasedHistFillingPythiaFullsim`.

**Compilation:**
```bash
cd RDFBasedHistFilling
root -l -b -q '.L RDFBasedHistFillingPythiaFullsimOverlay.cxx+'
```

**Output:** `histograms_pythia_fullsim_{label}_no_data_resonance_cuts.root` (~2000 keys: 672 1D + 582 2D + 582 3D histograms + efficiency projection graphs)

### Stage 3: Plotting

**What it does:** Reads histograms, produces reco efficiency and detector response plots. Runs 4 configurations (medium/tight WP x with/without signal cuts), each covering inclusive + 6 centrality bins = 7 directories.

**Compilation:**
```bash
cd plotting_codes/reco_effcy
root -l -b -q '.L PythiaFullsimRecoEffPlotter.cxx+'
```

**Output structure:**
```
{data_dir}/plots/
  {plot_dir_prefix}_reco_effcy_plots/medium/   -- reco efficiency, all centrality bins
      signed/             reco_effcy_<var>_ss_op_ctrX_Y_mediumWP.png      (1D SS/OS)
      single_b_op_compr/  reco_effcy_<var>_single_b_op_compr_ctrX_Y_mediumWP.png
      2d/                 reco_effcy_2d_<vary>_vs_<varx>[_single_b]_ctrX_Y_mediumWP.png
      distr/              reco_distr_*_mediumWP.png   (pp24 only, from plot_reco_distr_singleb_vs_op_pp24.C)
      ranged/             reco_effcy_<vary>_vs_<varx>_single_b_op_compr_*_mediumWP.png
  {plot_dir_prefix}_reco_effcy_plots/tight/    -- same subdir layout (no distr/)
  {plot_dir_prefix}_reco_effcy_plots_require_signal_cuts/medium/   (+tight)
  {plot_dir_prefix}_det_resp_plots/medium/     -- detector response, ctr_tag in filename
      pair_pt_truth_reco_compr_ctr0_5_mediumWP.png
  {plot_dir_prefix}_det_resp_plots/tight/
```
Within each `_reco_effcy_plots*` / WP directory, plots are sorted into category
subdirectories (`signed/`, `single_b_op_compr/`, `2d/`, `distr/`, `ranged/`).
Detector-response plots live in the separate `_det_resp_plots/` tree (not
subdivided). All centrality bins share each subdirectory; the bin tag
(`_ctrX_Y`) is embedded in each filename. No inclusive (centrality-integrated)
plots are produced for the overlay.

The Powheg pair reco-efficiency plotter (`PowhegFullsimRecoEffPlotter`) uses the
same scheme but with `1d/` (bare `reco_effcy_<var>` — bb/cc-mixed vs single_b,
no SS/OS) in place of `signed/`, and no `distr/`.

### Validation between stages

The pipeline validates output at every transition:
1. After NTP: ROOT file integrity check (non-zombie, has keys) + `muon_pair_tree_sign1/sign2` non-empty
2. After RDF: ROOT file integrity + key count > 0
3. Plotting failures cause immediate exit

## Centrality binning

From `PbPbBaseClass.h`:

| Bin | Edge range | Tag string | Cross-section weight |
|-----|-----------|------------|---------------------|
| 0 | [0, 5) | `_ctr0_5` | `sigma_ctr[0]` |
| 1 | [5, 10) | `_ctr5_10` | `sigma_ctr[1]` |
| 2 | [10, 20) | `_ctr10_20` | `sigma_ctr[2]` |
| 3 | [20, 30) | `_ctr20_30` | `sigma_ctr[3]` |
| 4 | [30, 50) | `_ctr30_50` | `sigma_ctr[4]` |
| 5 | [50, 80) | `_ctr50_80` | `sigma_ctr[5]` |

Centrality is stored as `avg_centrality` (integer percentage) in the overlay NTUP. The HIJING test sample uses a 0–5 fm impact parameter selection (ultra-central), so only ctr [0,5) (~81%) and [5,10) (~18%) are populated; all peripheral bins are empty for this sample.

## Overlay truth pair structure and HF-ancestry

The overlay NTUP `truth_mupair_*` pairs are **Pythia×Pythia** (all barcodes < 200,000). The skimmer pairs only stable truth muons; HIJING hard-scatter particles are not stable muons.

**Three bugs were fixed in Apr 2026 (see [hijing_overlay_debug_summaries.md](hijing_overlay_debug_summaries.md) for details):**

1. **`truth_parents` CollectionProxy missing**: Fixed by `gInterpreter->GenerateDictionary("vector<vector<int>>","vector")` in `InitInputExtra`.

2. **Barcode collision in `GetParticleIndex` cache**: The overlay truth table has ~600–1200 duplicate barcodes per event (Pythia muon + Geant4 secondary assigned the same bc). The cache was built last-writer-wins, so lookups returned the wrong particle. Fixed with `emplace` (first-writer-wins).

3. **`m_eldest_bhadron_barcode` stored beam barcode**: In overlay the b-quark is absent; the chain ends at `B-meson → proton(bc=1)`. The B-meson barcode (not the proton's bc=1) is now stored for same-b matching.

**After fixes**, 500-event test (OS pairs, kn=0): `direct_b` 52%, `from_same_b` 30% — consistent with PP fullsim.

The residual ~15% `s_light` is genuine Geant4 combinatorial background (pion/kaon decay muons passing the pT > 4.5 GeV cut). These pairs appear in `_op` efficiency but not `_single_b`.

## Event-geometry weights and occupancy-matched centrality (FULL sample, APPLIED 2026-12-02, D26)

Derived 2026-11-26/27 (tracking doc `docs/tracking/hijing_overlay_pbpb24_full_sample_ntp_qa.md`, D7–D17); applied to every FULL-overlay efficiency consumer since 2026-12-02
(`docs/tracking/pbpb_overlay_full_efficiencies.md` D26).
- **Event-level field** `MuonPbPbExtra::ev_ntrk_HItight` (= `trk_numqual[3]`, data and MC muons; pair level already has `ntrk_HItight`). Single-muon
  NTP modes rerun with it (frozen 11-25 record); pair modes unchanged.
- **Derivation (standalone, event level):** `plotting_codes/overlay_full_sample_qa/fill_event_geometry.cxx` → `derive_event_geometry_weights.cxx` →
  `plot_event_geometry_weights.cxx`. Output `/usatlas/u/yuhanguo/usatlasdata/dimuon_data/hijing_overlay_event_geometry_weights/event_geometry_weights_<tag>.root`.
  - vertex z: target = linear-interpolation fractions of the selected data z distribution; per (slice, b) raking of the beam × z table (each beam keeps
    its weight, selected z fractions = target). **Dynamic: re-derive after every NTP rerun on a new farm record.**
  - MC centrality = OCCUPANCY-matched: N_trk^{HI Tight} → centrality via the data quantile map (data keep FCal centrality).
  - N_trk weight = KDE ratio data/MC in occupancy 0–50 %, w = 1 outside (0–80 % once b > 12 fm exists). MC density = KDE of the SUMMED raw b
    components with the local kernel h(N) = Σ_b s_b(N) h_b, data smoothed with the identical kernel (D14, 2026-12-02; tag `frozen20261125_sumkde`).
    Full-range variant DERIVED 2026-12-07 (D18: MC no centrality cut vs data FCal 0–80 %, tag `frozen20261125_sumkde_full`), NOT yet applied.
    This is the procedure for application (D14b). Once the b > 12 fm slices exist: sum all four b slices over 0–80 %, smooth, derive vs data 0–80 % (D16).
  - FCal ΣE_T is NOT matched and does not need to be (D15, USER 2026-12-02): the forward calorimeter does not enter muon reconstruction, so its
    data/MC mismatch does not affect the efficiencies; occupancy is matched via N_trk^{HI Tight}, and MC centrality never uses the MC FCal.
- **Application (D26, user 2026-12-02):** every consumer of the FULL NTP takes its RDF node through
  `OverlayEvGeo::ApplyPair` / `ApplySingle` (`MuonObjectsParamsAndHelpers/OverlayEventGeometryRDF.h`), which REDEFINES `weight` / `ev_weight`
  := × `OverlayEvGeo::Factor(kin, beam, cfg_vtxz, cfg_b, ev_w_vtxz, ntrk)` and `avg_centrality` / `ev_centrality` := `OccupancyCentrality(ntrk)`,
  so all downstream cuts/fills use them unchanged (`CheckNtpFile` enforces the farm record and config set; OVERLAY_EVGEO_WEIGHT=off throws).
  Wired: RDFBasedHistFillingPythiaFullsimOverlay (FULL), FillMCTrigEffHists, FillPbPbMCTrigEffClosure, the pair bin-migration and split-closure
  fillers, plot_single_muon_reco_effcy ("overlay"), QA plot_overlay_full_qa_efficiencies / _mu4_centrality_vs_run2. Every weighted product
  carries the TNamed `overlay_event_geometry_weight` = weights tag; its consumers (FitMCSinglesEffcy, FillMCTrigEffHists Steps 3/4,
  fit_dr_corrections, the closure, the reco-eff builders) throw on a missing/other stamp or a D17 study-variant file. FULL-MC centrality
  labels read "Occupancy centrality"; TEST samples, pp and data are unchanged.

## Running manually (without pipeline)

```bash
source ~/setup.sh

# Stage 1: NTuple processing
cd NTupleProcessingCode
root -b -l <<'EOF'
.L PythiaAnalysisClasses.h
PythiaFullSimOverlayAnalysis py(FullSimSampleType::hijing);
// ISOSPIN: the HIJING overlay simulates Pb+Pb, whose nucleons are a p/n mix -> all FOUR
// isospin beams {pp,pn,np,nn} combined 4:6:6:9. That is the DEFAULT. The overlay TEST
// sample on disk has ONLY the pp beam, so a run over it must opt out explicitly:
py.setIsospinBeams(false);         // TEST sample only -- OMIT for the 4-beam full sample
py.fill_kn_trees_fullsim = true;
py.Run();
.q
EOF

# Stage 2: Histogram filling
cd ../RDFBasedHistFilling
root -l -b <<'EOF'
.L RDFBasedHistFillingPythiaFullsimOverlay.cxx+
{ RDFBasedHistFillingPythiaFullsimOverlay fs;
  fs.fullsim_sample_type = FullSimSampleType::hijing;
  fs.Run(); }
.q
EOF

# Stage 3: Plotting
cd ../plotting_codes/reco_effcy
root -l -b <<'EOF'
.L PythiaFullsimRecoEffPlotter.cxx+
{ gROOT->SetBatch(kTRUE);
  PythiaFullsimRecoEffPlotterOverlay pl(FullSimSampleType::hijing, false, false);
  pl.Run(); }
.q
EOF
```
