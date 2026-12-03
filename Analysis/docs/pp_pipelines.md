# PP Analysis Pipelines

## Overview

Two pipeline scripts drive the pp 2024 dimuon analysis, mirroring the PbPb
pipeline structure:

| Script | Purpose |
|--------|---------|
| `pipeline_pp_crossx.sh` | Crossx/nominal: mass spectra, differential distributions (trigger_mode=3, 2mu4) |
| `pipeline_pp_trig_eff.sh` | Single-muon trigger efficiency (trigger_mode=1, single_mu4, erf+log fitting) |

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
| 5 | RDF crossx hist filling via `run_crossx_hist_filling_pp24.sh` (trigger_mode=3), THREE outputs, one per pair-reco-efficiency version: unsuffixed = no η^pair reweighting (R_AA input), `_rw_smooth`, `_rw_interp` (`docs/tracking/pp_crossx_propagation_202611.md`). Per-pair trigger weight = the HYBRID of `Utilities/PairTrigEffCrossxEvaluator.h` (data singles × MC ε_ΔR below 74.24 GeV; single-value MC pair efficiency × SF₁SF₂ in the last two coarse pair-pT bins) — `docs/tracking/pp24_trig_eff_hybrid_application.md`; its load-time census is in the stage log. Since 2026-12-03 SAME-SIGN pairs use the same-sign ε_ΔR fits in region A, and region B has a switch `PairTrigEffCrossxRegionBMode()` (single_value = default | dr_fit = high-pT ΔR-fit tiers) — `docs/tracking/pp24_dr_fit_plateau_reach_highpt.md` |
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
| 6 | pT turn-on fitting via `single_muon_trig_effcy_pT_fitting()` (erf+log) |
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
| RDF histograms | `pp_2024/histograms_real_pairs_pp_2024_single_mu4_fine_q_eta_bin.root` |
| pT fit TF1s | `pp_2024/trg_effcy_pT_fitting_to_erf_plus_log/single_mu_effcy_pT_fit.root` |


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
