# Pythia Fullsim PP-Condition Analysis

Pythia di-muon pairs from open heavy-flavour decays, fully simulated and reconstructed under pp (no overlay) conditions. Measures baseline muon-pair reconstruction efficiency and detector response without pile-up or heavy-ion background.

This serves as the reference for comparing overlay results (hijing, zmumu, data) to isolate the effect of the Pb+Pb environment on reconstruction.

## Key files

### NTuple processing (Stage 1)

| File | Role |
|------|------|
| `NTupleProcessingCode/PythiaAnalysisClasses.h` | Defines `PythiaFullSimAnalysis` |
| `NTupleProcessingCode/PythiaAlgCoreT.{h,c}` | Template algorithm core |
| `NTupleProcessingCode/PythiaFullSimExtras.{h,c}` | Reco-truth matching, medium/tight quality cuts |
| `NTupleProcessingCode/PythiaTruthExtras.{h,c}` | Truth ancestry tracing |
| `NTupleProcessingCode/run_pythia_fullsim.sh` | Standalone run script (not Condor) |

### Histogram filling (Stage 2)

| File | Role |
|------|------|
| `RDFBasedHistFilling/RDFBasedHistFillingPythiaFullsim.cxx` | RDF filler: reco effcy vars, detector response |
| `RDFBasedHistFilling/var1D_pythia_fullsim.json` | 1D variable definitions |

### Plotting (Stage 3)

| File | Role |
|------|------|
| `plotting_codes/reco_effcy/PythiaFullsimRecoEffPlotter.cxx` | `PythiaFullsimRecoEffPlotter` (pp child class) |
| `plotting_codes/reco_effcy/plot_reco_effcy_pythia_fullsim_pp24.cxx` | Standalone caller |

## Class hierarchy

```
PythiaFullSimAnalysis
  inherits PythiaAlgCoreT<MuonPairPythiaFullSimWTruth, MuonPythiaFullSimWTruth, Self,
                           PythiaFullSimExtras, PythiaTruthExtras>
  inherits PythiaFullSimExtras   -- reco-truth matching, quality cuts
  inherits PythiaTruthExtras      -- truth HF ancestry

RDFBasedHistFillingPythiaFullsim
  inherits RDFBasedHistFillingPythia  -- pair categorization

PythiaFullsimRecoEffPlotter
  inherits PythiaFullsimRecoEffPlotterBase  -- all plot logic
```

The pp fullsim has no centrality binning (no `PbPbBaseClass`). Histograms are inclusive only.

## Pipeline: `pipelines/pipeline_pythia_fullsim_pp.sh` (2026-07-20)

End-to-end pp-fullsim pipeline for BOTH samples, selected by one argument:

```bash
# FULL production (the "_pdf" sample 803015-803020, read from the LOCALGROUPDISK farm):
./pipelines/pipeline_pythia_fullsim_pp.sh full
# TEST sample:
./pipelines/pipeline_pythia_fullsim_pp.sh test
# smoke test (tiny nevents_max, exercises every stage):
SMOKE_NEVENTS=2000 ./pipelines/pipeline_pythia_fullsim_pp.sh full --dry-run
# with the MC-based trigger efficiency (Stage 3 + Stage 10):
ENABLE_MC_TRIG_EFF=1 ./pipelines/pipeline_pythia_fullsim_pp.sh full
```

Stages: 0 preflight (FULL: all 6 farm slices + the 6 `ami_info_PDF/` files, else FATAL) → 1–3 NTP (nominal,
single-muon, +MC-trigger variants if enabled) → 4 validate → 5 RDF hists → 6 validate → 7 reco-eff
+ det-response → 8 single-muon reco-eff + reco-distr → 9 crossx per pT-hat slice + kn table →
10 MC trig-eff (optional). Env: `USE_TIGHT_WP` (default 1=Tight), `ENABLE_MC_TRIG_EFF` (default 0),
`SKIP_NTP`/`SKIP_RDF`/`SKIP_PLOTS`.

**THE sample switch is `full`/`test`** — it drives the input dir, the Pythia EVGEN whose AMI
cross-sections are read (FULL → the pp-only proton-PDF `_pdf` evgen, `ami_info_PDF/`; TEST → the
4-isospin nuclear-PDF evgen, `ami_info_nPDF/`; both under `pythia_truth_full_sample/pythia_5p36TeV/`,
never a copy in the sample dir), the isospin treatment (`FullSimSampleType.h`) AND the `_full`
output suffix, so they cannot drift. The FULL sample is pp-beam-only with isospin weight 1 (an
HONEST pp cross-section); the TEST sample has 4 isospin beams (a production mistake) and its
absolute σ carries the Pb 4:6:6:9 average — NOT a physical pp σ, and the crossx plot says so. See `docs/tracking/pythia_fullsim_pp24_full_sample_skim.md`
and `docs/ami_weights.md`.

### Manual stages (the pipeline just orchestrates these)

### Stage 1: NTuple processing

```bash
source ~/setup.sh
cd NTupleProcessingCode
root -b -l <<'EOF'
.L PythiaAnalysisClasses.h
PythiaFullSimAnalysis py;
// ISOSPIN: pp CONDITIONS simulate pp collisions -> the pp beam alone, isospin weight 1.
// That is the DEFAULT. The pp24 TEST sample was produced with 4 isospin beams by MISTAKE,
// so a run over the TEST sample must opt back in explicitly:
py.setIsospinBeams(true);          // TEST sample only -- OMIT for the full sample
py.fill_kn_trees_fullsim = true;
py.Run();
.q
EOF
```

Or use the existing script:
```bash
./run_pythia_fullsim.sh
```

All 6 kn ranges are processed in a single job (no batching). The `fullsim_sample_type` defaults to `FullSimSampleType::pp`.

Output: `muon_pairs_pythia_fullsim_pp24_no_data_resonance_cuts.root` in `FullSimSampleInputDir(pp)`.

### Stage 2: Histogram filling

```bash
cd RDFBasedHistFilling
root -l -b <<'EOF'
.L RDFBasedHistFillingPythiaFullsim.cxx+
{ RDFBasedHistFillingPythiaFullsim fs;
  fs.Run(); }
.q
EOF
```

Output: `histograms_pythia_fullsim_pp24_no_data_resonance_cuts.root`

Fills reco efficiency histograms (truth vs reco, pass_medium/pass_tight) and detector response matrices for pair_pt, minv, dr.

Signal-region legs of the **applied** pair reco efficiency (`docs/tracking/pair_reco_eff_gap_acceptance.md`, 2026-09-17):
- `_pass_signal_truth` — DENOMINATOR: truth single-b pair passing the truth **signal cuts only** (mass window, pair pT > 9). **No gap cut.**
- `_pass_{tight,medium}_and_signal_truth_and_reco` — NUMERATOR: + both muons reco-matched, WP, and the reco pair passing the data selection **including the detector-gap cuts** (fiducial q·η windows on both muons, |η^pair| < 2.2) on RECO quantities.
- `_pass_signal_truth_gapcut` — truth signal cuts + truth gap cuts; the MC-vs-data SIGNAL family only (uncorrected shape comparison), NOT an efficiency leg.
- The output carries a `TNamed pair_reco_eff_definition` marker (`Utilities/PairRecoEffDefinition.h`); `build_pp24_fullsim_pair_reco_eff.C` and `PairRecoEffEvaluator` refuse files without it.

The stage-7 plots below are the INCLUSIVE WP ratio (`require_signal_cuts=false`) and do not involve these legs. The applied map is built and drawn separately:
```bash
cd plotting_codes/reco_effcy
root -l -b -q 'build_pp24_fullsim_pair_reco_eff.C+()'          # -> <sample>/reco_eff/pair_reco_eff_pp24_full.root
root -l -b -q 'plot_pp24_fullsim_pair_reco_eff.cxx+()'         # Tight  -> plots/pp24_reco_effcy_plots/tight/applied/
root -l -b -q 'plot_pp24_fullsim_pair_reco_eff.cxx+(true,false)' # Medium -> .../medium/applied/
```

### Stage 3: Plotting

```bash
cd plotting_codes/reco_effcy
root -l -b <<'EOF'
.L PythiaFullsimRecoEffPlotter.cxx+
{ gROOT->SetBatch(kTRUE);
  PythiaFullsimRecoEffPlotter pl(false, false);  // medium WP, no signal cuts
  pl.Run();
  PythiaFullsimRecoEffPlotter pl_tight(true, false);
  pl_tight.Run(); }
.q
EOF
```

Output: plots in `{data_dir}/plots/pp24_reco_effcy_plots/` and `pp24_det_resp_plots/`.
Within each `_reco_effcy_plots/{medium,tight}/` directory, plots are sorted into
category subdirs: `signed/` (1D SS/OS), `single_b_op_compr/`, `2d/`, `distr/`
(reco_distr macro), and `ranged/`. Det-resp plots stay in `_det_resp_plots/`
(not subdivided). See `docs/pythia_fullsim_overlay.md` for the full scheme.

## MC 2mu4 ε_ΔR fits: what is applied (2026-12-07)

Chain `pipelines/run_mc_trigeff_mu4_stitch.sh` (Step-3 fits `fit_dr_corrections.cxx`, plots `plot_dr_correction_fits.cxx`).
ε_ΔR is fitted and applied ONLY per (coarse pair-pT, η^pair) cell — there is no inclusive fit (removed 2026-12-07). Expo
reach limit T = 0.5 for every cell. The APPLIED curves (D11 cascade, the crossx's own `PairTrigEffCrossxEvaluator` call) are drawn
by `plot_dr_fit_applied.cxx` (stitch stage 8) into `<plots>/pp_trigger_efficiency/mc_based/step3_dr_fit/applied/` — the figures
for the note. Their dashed vertical line is the data signal-region ΔR window from `plot_dr_signal_region_quantiles.cxx`
(product `pp_2024/dr_signal_region_quantiles_pp_2024_2mu4_tight.root`, rerun by hand when the data NTuples or the crossx
selection change). Details: `docs/tracking/pp24_dr_fit_plateau_reach_highpt.md`.

Since 2026-12-10 (D15): each pair-pT row is fitted over ΔR ≤ max(0.5, q + 0.4), q = that data window (`DrReach::WindowFitRange`;
env `MCTRIGEFF_DRFIT_RANGE` unset = this rule, `none` = the old [0, 1] / [0, 0.5]); the applied plots draw the upper end as a light
dotted line. That quantile product is therefore an INPUT of the fits: it must exist before stage 3. Point-error model: env
`MCTRIGEFF_DR_ERR_MODEL` = `fired` (default, round 7) | `expected` (D16, needs the Step-3 `errC`/`errD` histograms; opt-in pending
adoption).

## MC trigger efficiency: reco- vs truth-binned (2026-10-27)

One switch, `MCTRIGEFF_BINNING` (`Utilities/MCTrigEffBinningSpace.h`), sets the binning space of the
whole pp MC trigger-efficiency chain (Step-1 singles fill + fit, Step-3 fill + plateau + ΔR fits,
single-value pair efficiency, closure):
- unset / `reco` (nominal): binned and evaluated in reco pT, q·η, ΔR, pair pT, η^pair, m.
- `truth`: the same in truth quantities (`truth_pt`, `truth_charge·truth_eta`, `truth_dr`,
  `truth_pair_pt/eta`, `truth_minv`). Selections stay reco, except the forward low-pT veto, which is
  defined on the binning variables. Products are named `*_truthbin*` and stamped. Loaders refuse a
  product from the other space, and the pp crossx refuses truth (data has no truth).
  Steps 2 and 4, sanity, corrected-MC, overlay and `_nogapcut` are reco-only and throw in truth space.
Driver: `pipelines/run_mc_trigeff_truth_binned.sh` (truth chain + truth-vs-reco overlay figures,
`plotting_codes/trig_effcy/mc_based/plot_mc_trig_eff_truth_vs_reco.cxx` →
`plots/pp_trigger_efficiency/mc_based_truth_binned/`). Tracking: `docs/tracking/mc_trigeff_truth_binned.md`.

## Differences from overlay analysis

| Aspect | PP fullsim | Overlay fullsim |
|--------|-----------|-----------------|
| Background | None | HIJING / Zmumu / data |
| Centrality bins | No | Yes (6 bins) |
| Beam type filter | N/A | pp only (`overlay_only_pp`) |
| Weight | Standard MC weight | `ami_weight * nominal_beam_ratio / N_beam` |
| Extra branches | None | `avg_centrality`, `FCal_Et_A/C` |
| Plotter class | `PythiaFullsimRecoEffPlotter` | `PythiaFullsimRecoEffPlotterOverlay` |

## Additional high-pT / same-sign samples of the FULL sample (2026-11-24)

The FULL sample (803015–803020) includes 7 filtered additional samples (803336–803342, e8631; `FullSimSampleType.h`
`PP24AdditionalSamples()`), chained after the base files of their pT-hat slice. Every event of a combined slice carries
w = 1/Σ_i L_iΘ_i [nb] (L_i = N_i/(σ_iε_i), Θ_i = emulated generator filter) → no double counting; the weight is no longer constant
within a slice, so **never use raw counts as a precision or a slice key**. Switch `fullsim_use_additional_samples` (default true; false →
suffix `_baseonly`). AMI: `ami_weights.md` B1. Details: `tracking/pp24_fullsim_additional_highpt_ss_samples.md`.
