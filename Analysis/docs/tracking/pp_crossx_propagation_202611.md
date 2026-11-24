# pp24 crossx: propagate the 2026-11 trigger + reco efficiency updates; data/MC comparison of 3 reco-eff versions

**Created:** 2026-11-24 · **Mode:** Implementation · Session "pp crossx update".
Parents: `mu4_fine_q_eta_no_dr_scale.md` (D43–D51), `pp_reco_eff_pair_eta_reweighting.md` (D10–D13), `pair_reco_eff_fine_low_pt_interp.md`,
`pp24_trig_eff_hybrid_application.md`, `crossx_raa_reco_binned_propagation_20261013.md` (D5), `mc_data_compr_signal_generic_split.md`,
`data_per_run_signal_yield_qa.md` (488239).

## Objective
User 2026-11-24: propagate all recent pp trigger-efficiency updates (0.1 q·η mu4 turn-on in the new default form, no 1/C scaling,
polynomial-primary cells, 9 signed η^pair ΔR cells, relaxed plateau check) and reco-efficiency updates (migration-in, fine pT axis +
interpolation, reweighting versions) through the pp crossx pipeline; update the pp crossx and data/MC comparison plots; new data/MC
set = η^pair dependence in pair-pT bins; data/MC (pT in η^pair bins, η^pair in pT bins) directly comparing norw / rw_smooth / rw_interp.
R_AA plots wait, but the pp file R_AA reads must be updated.

## Autonomy Contract (DONE 2026-11-24)
- Mandate: run autonomously to DONE; do NOT pause to confirm progress. Finishing a
  plan, a passing small test, or one pipeline stage is NOT a stopping point.
- Done = (a) SF_2024 ε^{reco,SF} products (norw, rw_smooth, rw_interp; fine pT, D11 numerator, nodes) built + verified;
  (b) pp24 crossx refilled 3× (unsuffixed = norw, `_rw_smooth`, `_rw_interp`) with the D43–D51 trigger weight, census checked;
  (c) pp crossx plots (Stage 6–7) + data/MC plots (Stage 8) regenerated; (d) new η^pair-in-pT data/MC set; (e) 3-version data/MC
  comparison sets (pT in η^pair, η^pair in pT); (f) R_AA input verified readable (not replotted); (g) reviews, docs, INDEX, commits.
- Stop-and-ask = ANY physics-results-bending ambiguity (no fixed list; use judgment;
  when unsure whether an ambiguity is blocking, treat it as blocking → AskUserQuestion).

## Physics Procedure (AUTHORITATIVE)
### 1. Motivation
The pp crossx on disk (2026-10-13) predates the trigger D34–D51 and reco D10–D13 decisions.
### 2. Top-level equation
dσ/dX = (1/L) Σ_{OS pairs, reco signal selection} w_trig · w_reco, L = 395.836 pb⁻¹, w_trig = 1/ε_trig^pair (hybrid: ε1 ε2 ε_ΔR below
74.24 GeV, single-value pair ε × SF1 SF2 above), w_reco = 1/ε^{reco,SF}(reco pT, η^pair, m),
ε^{reco,SF}_j = Σ_{R_j} w_rw · weight · SF1 · SF2 / Σ_{T_j} w_rw · weight.
### 3. Steps
(a) SF_i = SF_2024 (`Utilities/MuonRecoSFMap.h`, D1) at the RECO (pT, η, φ) of muon i; pT < 5 GeV → [5,6) GeV map bin at the muon η.
    R_j = all reco pairs, truth anywhere (D11). w_rw = truth η^pair weight (PairEtaReweightEvaluator) in numerator AND denominator;
    = 1 for norw. Axis pair_pt_reco_effcy_bins; ln-pT interpolation nodes = the SAME node population as the MC-only product (R^all,
    weighted with the version's full R weight w_rw · weight · SF1 SF2).
(b) Crossx fill ×3; everything else identical (same input, same trigger).
(c) Data/MC: data = trigger- and reco-corrected = truth region without gap cuts → MC `_nogap`. η^pair views on the coarse crossx cells only
    (pair_eta_proj_ranges_coarse_incl_gap); pT panels = pair_pt_coarse_bins; pT axis pT_bins_150.
### 4. Negative constraints
- MC-only products (`pair_reco_eff_reco_binned_pp24_full*.root`) are not modified. SF never on the denominator.
- Pb+Pb: the 10-13 scaled placeholder stays frozen on the OLD coarse SF_2022 pp product (backed up); not rebuilt here.
- Never a silent fallback between versions: every product and crossx file carries its version and the evaluator checks it.
- No binning changes.

## Design Decisions
- D1 (USER 2026-11-24) SF period = SF_2024 (working assumption) in all three versions (resolves reweighting-doc D12).
- D2 (USER 2026-11-24) unsuffixed crossx file (R_AA input) = NO reweighting for now. **NOTE (user): will likely change to a reweighted
  version; same for Pb+Pb — its reweighting factors will be derived soon, so pp and Pb+Pb stay consistent.**
- D3 (USER 2026-11-24) run 488239 INCLUDED as is (no irregular LB/BCID found; temporary, further diagnosis possible).

## Implementation Plan
1. SF cells filler + builder + evaluator marker (§3a) → build 3 products. /review-analysis-code
2. Crossx version switch in RDFBasedHistFillingPP + driver (§3b); refill ×3. /review-analysis-code
3. Stage 6–8 plots; new data/MC macros (§3c). /review-plot
4. Pipeline script, docs, INDEX, commit.

## Progress Log
- 2026-11-24 step 1 DONE: `fill_pp24_fullsim_pair_reco_sf_cells.C` (fine pT, PAIR_RECO_EFF_RW, MuonRecoSFMap 2024, SF nodes), builder with_sf
  unblocked, evaluator `ValueSF` = new definition + `want_rw` check, `ValueSF2022Coarse` = archived one. Identity with the migration files
  ≤ 5e-15 in all 3 versions. Products `reco_eff/pair_reco_eff_reco_binned_sf_pp24_full{,_rw_smooth,_rw_interp}.root`. Old SF_2022 coarse
  product + cells archived in `reco_eff/backup/sf2022_coarse_20261013/`; `build_pbpb_reco_eff_scaled_placeholder.C` repointed there (not rerun).
- step 2 DONE: `RDFBasedHistFillingPP::pair_reco_eff_rw`, output TNamed `pair_reco_eff_version` / `_product`;
  `run_crossx_hist_filling_pp24.sh [norw rw_smooth rw_interp]`. 3 fills. Old file: `pp_2024/backup/..._nominal_20261013.root`.
- step 3 plots: Stage 6–8 rerun on the unsuffixed (norw) file; NEW `plot_mc_data_pair_pt_eta_views.cxx` →
  `mc_data_compr/signal/pair_eta_in_pair_pt_subplots_mc_data_compr.png` and `signal/reco_eff_versions/*.png` (4).

## Results & Observations
### R1 trigger census (identical in the 3 fills)
fermi_expu_wmin0p2_lmax15_fit_only (88 TF1s, data and MC); nocorr_9eta region A: 40 expo / 14 polyu / 0 interp / 0 raw cells (= R17 of the mu4
doc); 1 accepted cell with the screen bypassed (D49); 0 floored / 0 outside the grid. Region B 916 evaluations, 14 on the D1 fallback.
Delivered ε_ΔR spans 0.234–1.177; > 1 at pair-pT bin 5 (36.7–52.2 GeV) × η^pair group 9 (2.0–2.2), ΔR = 0.995 (state wherever the crossx is
quoted). 393 evaluations (0.019 %) capped at ε_trig = 1.
### R2 reco products (Tight): ⟨SF1SF2⟩ = 0.9484; inclusive ε^{reco,SF} 0.56141 (norw) / 0.55608 (rw_smooth) / 0.55608 (rw_interp); 534/540 cells.
### R3 crossx integral (signal region): 10-13 4483.6 pb → norw 4361.0, rw_smooth 4394.8, rw_interp 4393.1 pb; pairs 516 646 → 509 916 (lumi/LB
exclusion v144); L 395.836. rw/norw by cell: central +1.4…+3.7 % (9–26 GeV), [−1.5,−1] up to +2.8 % (26–37 GeV), [1,1.5] −1.6…−2.7 % above
37 GeV, edge cells −0.2…−1.4 % (−3.9 % at 105–150 GeV); rw_interp = rw_smooth within 0.4 %. old/norw trigger-only: forward cells old 2–14 % high above
12.8 GeV, central old ±5 %; largest: old/norw 0.81/0.86 at 52–74 GeV × [∓1.5,∓1] (the +η one = the poorly-shaped accepted 9-bin fit of R16).
Decomposition 10-13 → norw (code review): trigger-only stage 2425.7 → 2431.2 pb (+0.2 %, large cell-wise changes above); reco-only stage
2355.7 → 2259.2 pb (−4.1 %), from SF_2022 ⟨0.915⟩ → SF_2024 ⟨0.948⟩ (ε +3…+10 % at |η^pair| > 1): the −2.7 % total is the SF period.
### R4 Pythia/data = 1.312 (norw, integrated); rises 1.17 (9–10.7 GeV) → 1.35 (≥ 14 GeV); vs η^pair 1.27–1.34, edges 1.37/1.41 (|η| > 2).

### R5 step at 52.23 GeV (plot review C-1; coarse ε_ΔR cell edge) — OPEN → USER
Pythia/data 1.350(36) → 1.115(46) → 1.279(89) (43.8–52, 52–62, 62–74 GeV). Uncorrected data and w_reco are smooth; ⟨w_trig⟩ in data steps 2.26 → 2.86 (+27 %;
10-13: 2.20 → 2.69, +22 %), mostly [−1.5,−1], [1,1.5], [0.5,1]. Check against the MC closure file (`closure/..._nocorr_9eta.root`, signal, coarse η):
TRUE MC ⟨1/ε_2mu4⟩ 1.924(32) → 2.288(60) → 2.459(96), applied MC ⟨w⟩ (cascade) 1.850 → 2.197 → 2.249, closure 0.962 / 0.960 / 0.915; per cell within 2σ.
So the fits reproduce the MC step across the edge (same-sample closure, not independent): a step of that size is in the MC efficiency itself
(+19 ± 4 %); the weight in DATA steps more than in MC. Cause of the data excess (ε_data/ε_MC singles, ΔR spectrum in the cell, within-cell
pT dependence, MC fluctuation, statistics: 1.115 is ~4σ below its lower neighbours, stat. only) NOT identified. Related: R16/R17 of the mu4 doc
(no goodness-of-fit criterion; [1,1.5] fit).
## Remaining Work
- USER: nominal reweighting version (switch pp and Pb+Pb together); R5 step; R7b (reweighting doc).
- **R_AA must NOT be remade yet: the pp file is SF_2024/fine while the Pb+Pb files on disk are anchored on the SF_2022 coarse placeholder (up to ~10 %
  η^pair-dependent mismatch). No code guard exists.** Rebuild Pb+Pb efficiencies + refill first.
- Stale: `run_template_fit_pp24.sh` / mixed outputs (2026-10-15 / 07-07) predate D43–D51; Medium crossx not produced (Medium ε_ΔR fits stale).

## Latest Stage
2026-11-24 DONE: reviews run by two independent reviewers (code PASS, 6 WARNINGs fixed/recorded; plots: W-1/W-2/W-4 fixed, C-1 = R5 open).
