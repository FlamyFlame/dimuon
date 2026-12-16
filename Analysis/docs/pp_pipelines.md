# PP Analysis Pipelines

## Overview

Two pipeline scripts drive the pp 2024 dimuon analysis, mirroring the PbPb
pipeline structure:

| Script | Purpose |
|--------|---------|
| `pipeline_pp_crossx.sh` | Crossx/nominal: mass spectra, differential distributions (trigger_mode=3, 2mu4) |
| `pipeline_pp_trig_eff.sh` | Single-muon trigger efficiency (trigger_mode=1, single_mu4, default fit form fermi_expu_wmin0p2_lmax15, D43) |
| `pipeline_pp_jettrig_trig_eff.sh` | JET-TRIGGERED pp24 sample (no muon trigger): data check of the mu4 efficiency (2 methods vs nominal) and RAW data 2mu4 ε_ΔR vs MC. Not a crossx input. See the section at the end |

Unlike PbPb, PP has **no event selection** (no ZDC, no FCal centrality, no
nTrk_HITight, no preamp cuts) and **no centrality binning**. The only pp event-level
exclusion is the data-quality LB drop of run 488456 LB 84–220 (`PPBadLBRanges(24)`,
`PPEventSelConfig.h`, applied in `PPExtras.c`).

PP crossx uses `trigger_mode=3` (2mu4 trigger), fundamentally different from
PbPb's `trigger_mode=1` + `mu4_nominal_pbpb_NO_trig_calc=true`. This means
PP requires separate NTuple processing for crossx vs trig eff.


## Environment Variables

| Variable | Default | Pipelines | Description |
|----------|---------|-----------|-------------|
| `POLL_SECONDS` | `45` | Both | Condor polling interval (seconds) |
| `CONDOR_TIMEOUT_SECONDS` | `0` | Both | Max wait for condor (0 = no limit) |
| `SKIP_CONDOR` | `0` | Both | Skip condor submit+wait; reuse existing NTuple outputs |
| `SKIP_MC_DATA_COMPR` | `0` | Crossx only | Skip MC-data comparison plots (Stage 8) |
| `RDF_NTHREADS` | `2` | Trig eff only | ROOT implicit MT thread count |

`DATA_BASE` is hardcoded to `/usatlas/u/yuhanguo/usatlasdata/dimuon_data`.
PP data lives in `${DATA_BASE}/pp_2024/`.


## Pipeline 1: Crossx / Nominal (`pipeline_pp_crossx.sh`)

### Purpose

Produce invariant mass spectra and differential cross-section distributions
for pp 2024. Events are selected using the 2mu4 trigger (`trigger_mode=3`).
The luminosity factor comes from `PPBaseClass::CrossxFactorMap()`:
pp24 2mu4 → 1/395.836 pb⁻¹ (2026-10-12: new GRL v144-pro42-02; was 1/400.412 since 2026-06-15, 1/410.815 before; run 488456 LB 84–220 dropped in the NTuple stage, `PPEventSelConfig.h`).

### Stages

| Stage | Description |
|-------|-------------|
| 1 | Submit NTuple nominal condor jobs (`run_pp_24_nominal.sub`, queue 13) |
| 2 | Wait for condor cluster |
| 3 | Validate per-batch ROOT outputs (13 muon_pairs + 13 hists) |
| 4 | hadd into combined files; validate TTree entry counts |
| 5 | RDF crossx hist filling via `run_crossx_hist_filling_pp24.sh` (trigger_mode=3), FOUR outputs, one per pair-reco-efficiency version: unsuffixed = no η^pair reweighting (**nominal**, R_AA input; user 2026-12-16: no η^pair reweighting of ε^reco for pp or Pb+Pb, the `_rw_*` outputs are studies only), `_rw_smooth` ("piecewise smooth"), `_rw_interp` ("interpolation"), `_rw_pspline` ("P-spline", study, 2026-12-10) (`docs/tracking/pp_crossx_propagation_202611.md`). Each output stamps the ε_ΔR fit set it read (`pp_dr_fit_dir` = directory, nominal or `MCTRIGEFF_DRCORR_FIT_DIR` override; `pp_dr_fit_fingerprint` = md5 of its Step-3 fit files); the Stage-8 version comparison refuses mixed stamps, so all versions must be filled together (D4). Per-pair trigger weight = the HYBRID of `Utilities/PairTrigEffCrossxEvaluator.h` (data singles × MC ε_ΔR below 74.24 GeV; single-value MC pair efficiency × SF₁SF₂ in the last two coarse pair-pT bins) — `docs/tracking/pp24_trig_eff_hybrid_application.md`; its load-time census is in the stage log. Since 2026-12-03 SAME-SIGN pairs use the same-sign ε_ΔR fits in region A, and region B has a switch `PairTrigEffCrossxRegionBMode()` (single_value = default | dr_fit = high-pT ΔR-fit tiers) — `docs/tracking/pp24_dr_fit_plateau_reach_highpt.md` |
| 6 | Crossx plotting via `plot_single_b_crossx_pp.cxx()` |
| 7 | Correction sanity plots: `plot_crossx_trig_corr_sanity.C(include_pbpb)` (uncorrected vs corrected) and `plot_crossx_reco_eff_stages.C(include_pbpb)` (uncorrected → + trigger → + trigger + reco, with ratio pads); `INCLUDE_PBPB_SANITY` drives both |
| 8 | (Optional) MC-data comparison: `plot_mc_data_compr_signal.cxx`, `plot_mc_data_pair_pt_in_eta.cxx`, `plot_mc_data_pair_pt_eta_views.cxx` (η^pair in pair-pT bins + `signal/reco_eff_versions/`), `plot_mc_data_compr.cxx` — skip with `SKIP_MC_DATA_COMPR=1` |

### NTuple Configuration

- `trigger_mode = 3` (2mu4)
- `resonance_cut_mode = 1` (default, no suffix)
- `mindR_trig = 0.02` (runtime detection adds `_mindR_0_02` suffix)

### RDF Configuration

| Setting | Value |
|---------|-------|
| `trigger_mode` | `3` → `base_trig_suffix = "_2mu4"` |
| `useCoarseQEtaBin` | `true` → `_coarse_q_eta_bin` suffix |
| `pp_crossx_lumi_factor` | Set from `PPBaseClass::CrossxFactorMap()` |

### Output Files

| File | Path (relative to DATA_BASE) |
|------|------|
| NTuple per-batch muon pairs | `pp_2024/muon_pairs_pp_2024_partN_2mu4_mindR_0_02.root` |
| Combined muon pairs | `pp_2024/muon_pairs_pp_2024_2mu4_mindR_0_02.root` |
| RDF crossx histograms | `pp_2024/histograms_real_pairs_pp_2024_2mu4_coarse_q_eta_bin.root` |
| Crossx plots | `plots/single_b_crossx/pp/` |
| Trig corr sanity plots | `plots/sanity_check_crossx/PP_2024_pair_pt_in_eta_subplots.png`, `PP_2024_reco_eff_stages_pair_pt_in_eta.png` |
| MC-data comparison plots | `plots/mc_data_compr/*.png` (7 plots: DR, Dphi, DR_zoomin ± jacobian ± unity) |


## Pipeline 2: Trigger Efficiency (`pipeline_pp_trig_eff.sh`)

### Purpose

Derive single-muon trigger efficiency as a function of pT and charge × η
(no centrality binning for PP). The erf+log fitting function is used (PP-
specific; PbPb uses fermi+log).

No Pipeline 3 (dR corrections) — the inverse-weighted procedure is biased
on triggered samples, same as PbPb. The code exists as reference only.

### Stages

| Stage | Description |
|-------|-------------|
| 1 | Submit NTuple trig eff condor jobs (`run_pp_24.sub`, queue 13) |
| 2 | Wait for condor cluster |
| 3 | Validate per-batch ROOT outputs |
| 4 | hadd into combined files |
| 5 | RDF P2 hist filling (trigger_mode=1, fine q·η, inline ROOT macro) |
| 6 | pT turn-on fitting via `single_muon_trig_effcy_pT_fitting()` (default pp form fermi_expu_wmin0p2_lmax15, D43) |
| 7 | Validate fitting output: ≥10 TF1s + ≥4 TH2D fallback histograms |
| 8 | Trig eff plotting via `trig_effcy_plot_pp.cxx()` |

### NTuple Configuration

- `trigger_mode = 1` (single_mu4, default)
- `resonance_cut_mode` forced to `2` when `trigger_effcy_calc=true` → `_res_cut_v2` suffix
- `mindR_trig = 0.02` → `_mindR_0_02` suffix

### RDF Configuration

| Setting | Value |
|---------|-------|
| `trigger_mode` | `1` → `base_trig_suffix = "_single_mu4"` |
| `trigger_effcy_calc` | `true` (auto from trigger_mode=1) |
| `useCoarseQEtaBin` | `false` (default) → fine q·η for fitting |

### Output Files

| File | Path (relative to DATA_BASE) |
|------|------|
| NTuple per-batch muon pairs | `pp_2024/muon_pairs_pp_2024_partN_single_mu4_mindR_0_02_res_cut_v2.root` |
| Combined muon pairs | `pp_2024/muon_pairs_pp_2024_single_mu4_mindR_0_02_res_cut_v2.root` |
| RDF histograms | `pp_2024/histograms_real_pairs_pp_2024_single_mu4_coarse_q_eta_bin_qeta_fid.root` |
| pT fit TF1s | `pp_2024/trg_effcy_pT_fitting_to_fermi_expu_wmin0p2_lmax15/single_mu_effcy_pT_fit.root` (= `Mu4FineQEta::PPDataFitFile`) |


## Key Differences from PbPb

| Aspect | PP | PbPb |
|--------|-----|------|
| Event selection | None (only run 488456 LB 84–220 dropped) | 5-cut sequential (ZDC, FCal, preamp, nTrk) |
| Centrality | None | Centrality-dependent efficiency |
| Crossx trigger | trigger_mode=3 (2mu4) | trigger_mode=1 + NO_trig_calc |
| NTuple split | Separate scripts for crossx vs trig eff | Same trigger, different flags |
| pT fitting | erf+log | fermi+log |
| Years | 24 only | 23, 24, 25, 26 |
| Queue count | 13 (all from one year) | 5+2+7+7 = 21 (across 4 years) |
| Pipeline 3 | Not included | Commented out (biased on triggered sample) |


## Queue Count

13 condor jobs per pipeline (12 pp24 parts from the May 2026 skim + part13, the Sep-2026
recovery of run 488534, first NTuple-processed in the 2026-10-13 rerun). Queue count is set in
both pipeline scripts (`QUEUE_COUNT`), the `.sub` files and `PPExtras.c` (`file_batch_max`).


## Pipeline 3: Jet-triggered sample, trigger-efficiency data check (`pipeline_pp_jettrig_trig_eff.sh`)

Tracking doc (the reasoning): `docs/tracking/pp24_jettrig_mu4_dr_data_check.md`. Skim:
`docs/tracking/pp24_jet_triggered_dimuon_skim.md` (`physics_Main`, OR of jet-only chains, ≥ 2 reco muons, run mode `pp2024jet`).

- **Purpose.** Events not selected by any muon trigger. This allows (1) the mu4 efficiency measured directly,
  P[mu4 | offline Tight muon] (prescale-weighted: HLT_mu4_L1MU3V is prescaled in pp24, total L1×HLT prescale per LB ≈ 1–50, up to 2588), and by the nominal
  tag-and-probe P(2mu4 | mu4, ΔR > 0.8), both compared with the nominal fit; (2) RAW data ε_ΔR with the MC Step-3 inverse
  weight (nominal data mu4 fits; selection = `MCTrigEffPairSel::Step3PairSelection` verbatim), compared with the pp MC
  raw values and the APPLIED (crossx) fits. No fit on data, no crossx.
- **One I/O definition:** `Utilities/PPJetTrigConfig.h` (dir `pp_2024_jettrig/`, never `pp_2024/`; env `JETTRIG_DIR` =
  dev/stand-in override only; dev plots go to `jettrig_check_devtest/`).
- **Stages.**
  1. NTuple: `NTupleProcessingCode/run_pp_24_jettrig.sh <part> <tp|pairs|singles>`, PPAnalysis with `jettrig_sample = true`.
     The three passes run in parallel locally:
     - `tp` = trigger_mode 1 pairs;
     - `pairs` = trigger_mode 0 pairs (suffix `_notrig`);
     - `singles` = trigger_mode 0 single-muon tree.
     Extra event branches: `ev_pass_HLT_mu4`, `ev_pass_HLT_2mu4`, `ev_mu4_prescale`.
  2. hadd per pass.
  3. `RDFBasedHistFillingPP(24)` with `trigger_mode = 1`, `jettrig_sample = true` (the nominal tag-and-probe, I/O only).
  4. `RDFBasedHistFilling/FillPPJetTrigEffHists.cxx` (method 1 + data Step-3 hists).
  5. Plots `plotting_codes/trig_effcy/jettrig/plot_jettrig_mu4_compare.cxx`, `plot_jettrig_dr_data_vs_mc.cxx`.
- **Options** (env vars):
  - `SKIP_NTP=1`: reuse the hadded NTuple outputs, checked for integrity and objects;
  - `SKIP_RDF=1`: reuse the Stage-3/4 hist files, checked the same way, plus the tripwires;
  - `JET_PARTS` (default 4), `NEVENTS_MAX` (0 = all), `RDF_NTHREADS` (2, Stage 3 only);
  - `WP=tight|medium` (default tight; Stages 3–5; `docs/muon_wp_registry.md`);
  - `JETTRIG_DIR`: a dev/stand-in directory under the data area, never `pp_2024/` or below it. Its plots go to
    `jettrig_check_devtest[_medium_wp]/`.
- **Outputs** (`pp_2024_jettrig/`):
  - NTuple: `muon_pairs_pp_2024_jettrig_{single_mu4,notrig}_mindR_0_02_res_cut_v2.root`,
    `single_muon_trees_pp_2024_jettrig_notrig_mindR_0_02_res_cut_v2.root`;
  - Stage 3: `histograms_real_pairs_pp_2024_jettrig_single_mu4_coarse_q_eta_bin_qeta_fid[_medium_wp].root`;
  - Stage 4: `jettrig_trig_eff_hists_{tight,medium}.root`;
  - logs: `logs/`;
  - plots: `plots/pp_trigger_efficiency/jettrig_check[_medium_wp]/{mu4/, dr/9eta/{os,ss}/, dr/3eta/{os,ss}/}`.
- **Verify / re-run.**
  - Every stage is validated by artefact: fresh, non-zombie, required trees/histograms non-empty.
  - Tripwires: the TNamed `jettrig_tripwires` in the Stage-4 file must read 0 for all three counts (prescale ≤ 0;
    mu4 match without the HLT_mu4 decision; pass2mu4 without the HLT_2mu4 decision).
  - Tight produces 12 mu4 PNGs (2 charges × 6 groups of 0.1 q·η bins) and 32 ΔR PNGs (2 groupings × 2 signs × 8 coarse
    pair-pT bins). Medium produces fewer mu4 PNGs (coarse q·η list).
  - Medium ΔR plots are REFUSED until the pp MC Medium ε_ΔR fits are regenerated on the 9 GeV pair-pT axis (tracking
    doc R3). Until then a `WP=medium` run ends in a Stage-5 failure (non-zero rc), after the Medium mu4 PNGs are written.
  - Re-run only the plots: `SKIP_NTP=1 SKIP_RDF=1`. Re-run the RDF and the plots: `SKIP_NTP=1`.
  - Inspect `<dir>/logs/{ntp_part*_*,hadd_*,rdf_tagprobe,fill_jettrig_eff,plot_jettrig_*}.log`.
