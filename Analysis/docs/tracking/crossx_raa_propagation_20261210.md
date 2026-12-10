# Crossx / MC–data / R_AA propagation of the 2026-12 efficiency updates (pp + Pb+Pb)

**Created:** 2026-12-10 · **Mode:** Implementation · Session "RAA 12/10".
Parents: `raa_real_pbpb_efficiencies_202612.md` (previous propagation, 12-03; procedure inherited unless stated),
`pbpb_overlay_full_efficiencies.md` (D29), `hijing_overlay_pbpb24_full_sample_ntp_qa.md` (D18 full-range N_trk weight),
`pbpb_reco_eff_ntrk_binning.md` (N_trk^{HI Tight} reco eff), `pbpb_mu4_fullpt_monotonic_fit.md` (fp_D_l8_w2_d03),
`pp24_dr_fit_plateau_reach_highpt.md` (window + 0.4, D15), `pp_crossx_propagation_202611.md`.

## Objective (USER 2026-12-10)
Propagate the latest FINISHED pp and Pb+Pb efficiency updates into the crossx (incl. pp MC/data comparison) and R_AA:
- IN: (i) overlay event weight = full-range N_trk^{HI Tight} tag `frozen20261125_sumkde_full` (D18/D29); (ii) Pb+Pb reco eff in
  N_trk^{HI Tight} classes (10); (iii) Pb+Pb data mu4 = full-pT joint monotonic fit `fp_D_l8_w2_d03`; (iv) pp ΔR fit range = data
  ΔR window + 0.4 (D15).
- OUT: reco-eff η^pair reweighting (pp and Pb+Pb); pp ΔR-fit error-model update (D16, other session, uncommitted).
- Previous R_AA kept for comparison: backup `/usatlas/u/yuhanguo/usatlasdata/dimuon_data/plots/single_b_analysis/backup_pre_raa20261210/`
  (RAA PNGs 12-07, crossx plot sets 12-03, all ROOT inputs incl. the 12-03 pp file the old R_AA read; README inside).

## Autonomy Contract (DONE 2026-12-10 ~03:10 — all Done items met)
- Mandate: run autonomously to DONE; do NOT pause to confirm progress. Finishing a
  plan, a passing small test, or one pipeline stage is NOT a stopping point.
- Done = (a) Pb+Pb ε^{reco,SF_2024} products for the 10 N_trk classes built (full-range tag) and checked; (b) Pb+Pb crossx code
  reads fp_D_l8_w2_d03 mu4 + N_trk-class reco eff, /review-analysis-code APPROVED; (c) Pb+Pb 23/24/25/26 nominal + ss_subtr
  refilled on the D29 ε_ΔR fits (pinned `backup_pre_d31_20261210/dr_correction/`), stamps + census checked; (d) pp crossx on the
  pinned window fits (already filled 12-10 02:00; verified), pp truth-binned / nominal closure on the same pinned set; (e) replots:
  R_AA (RAA_plotting mode 6, both SS modes), Pb+Pb crossx plots, pp crossx stage 6–7, pp MC/data set (stage 8);
  (f) old→new R_AA comparison numbers in Results; docs, INDEX, commits; (g) USER 2026-12-10: R_AA MANUAL VERSION TRACKING (not git):
  every backed-up R_AA dir carries `RAA_PROCEDURE.md` (efficiency procedures used, updates in / not in, temporary decisions, inputs);
  done for the pre-12-10 backup AND for a backup of today's new R_AA (`backup_raa20261210/`).
- Stop-and-ask = ANY physics-results-bending ambiguity (no fixed list; use judgment;
  when unsure whether an ambiguity is blocking, treat it as blocking → AskUserQuestion).

## Physics Procedure (AUTHORITATIVE)
### 1. Motivation
The R_AA on disk (12-07) reads pp crossx 12-03 (D11, pre-window ΔR fits) and Pb+Pb crossx 12-03 (frozen pre-D29 ε_ΔR on the 0–50 %
N_trk weight, iso split_sb_d03 mu4, centrality-class reco eff on the 0–50 % weight). All four requested updates postdate it.
### 2. Top-level equation (unchanged from raa_real_pbpb_efficiencies_202612.md §2)
R_AA(X, c) = [1/(⟨T_AA⟩_c N_evt,c)] dn_AA/dX / dσ_pp/dX; per pair w = w_trig · w_reco; N_evt,c ÷ S_c (survival, D8 there).
- **pp**: w_trig = 1/ε^pair_2mu4 with the D11 cascade (own 9-η → own 3-|η| → other sign 9-η → other sign 3-|η| → none), ε_ΔR fits
  T = 0.5 (D12) on the fit range ΔR ≤ max(0.5, q + 0.4), q = data signal-region ΔR window (D15); w_reco = 1/ε^{reco,SF_2024} norw.
- **Pb+Pb**: w_trig = 1/min(ε^pair, 1), ε^pair = ε_ΔR^(4)(ε1+ε2) − ε1ε2 ε_ΔR^(3) (union);
  ε_i = the pair YEAR's data mu4 T&P fit per centrality class, charge, 0.1 q·η, method **fp_D_l8_w2_d03** (applied exactly like
  split_sb_d03: clamp to [first measured point, TF1 xmax], min(ε, 1)); ε_ΔR^(3/4) = overlay FULL **D29** fits (full-range N_trk weight,
  edge 1.0, polyu_enh_rp05, D27 cap), cell sources per raa_real §3b/§3c rules (unchanged code); w_reco = 1/ε^{reco,SF_2024}_k(reco pT,
  η^pair, m), **k = N_trk^{HI Tight} class of the pair's event** (`ntrk_HItight`, PbPbRecoEffNtrkBins.h, 10 value classes), overlay
  FULL on the full-range weight tag, numerator R^all, NO reweighting.
### 3. Steps
(a) Build SF_2024 reco products per N_trk class (fill_overlay_fullsim_pair_reco_sf_cells + build with_sf, binning "ntrk",
    OVERLAY_EVGEO_WEIGHT = kWeightsTag).
(b) Code: RDFBasedHistFillingPbPb.cxx — mu4 method constant → fp_D_l8_w2_d03; reco lookup by N_trk class; stamps.
(c) Refill Pb+Pb 23–26 nominal + ss_subtr with MCTRIGEFF_DRCORR_FIT_DIR = overlay `mc_trig_eff/backup_pre_d31_20261210/dr_correction/`.
(d) pp: crossx already on `pythia_fullsim_full_sample/mc_trig_eff/dr_correction_fitrange_window_add0p4/` (pinned); closure on that set.
(e) Replot (same plots as before; no new plots).
### 4. Negative constraints
- No η^pair reweighting anywhere; unsuffixed pp crossx = norw.
- No D16 (error model) fits and no D31 (edge 1.05) fits: both read only through explicit pinned directories.
- Trigger stays in CENTRALITY classes (R_AA binning, T_AA, N_evt, mu4, ε_ΔR); only the reco eff is looked up by N_trk class.
- Overlay MC mu4 inside the ε_ΔR Steps 3/4 stays the production fits (not fp_D) — as in the D29 fits themselves.
- pp run 488239 duplication NOT fixed here (USER 2026-12-10: skip; all current pp outputs carry it).
- The N_trk reco high-N_trk split-closure excess (+2–10 %) is NOT corrected here (USER: handled later offline; these results feed a
  FUTURE R_AA version, not the current one).

## Design Decisions
- DD1 (USER 2026-12-10) lift both 12-09 holds (Pb+Pb "no refill until trigger final", pp "only after 488239 + final ΔR fit") for this
  propagation; skip 488239.
- DD2 (USER 2026-12-10) Pb+Pb ε_ΔR = D29 fits, read from the pinned backup (D31 in progress in another session overwrites the nominal dir).
- DD3 (USER 2026-12-10) N_trk-class reco eff as built (nominal interp cells, full-range tag).
- DD0 (USER 2026-12-10, leaving for hours) further ambiguities: make the most reasonable decision and proceed (R_AA preliminary; goal =
  rough size of the recent updates' effect). This OVERRIDES the Stop-and-ask line for this task; every such decision logged here as DDn (agent).
- DD4 (USER 2026-12-10) pp: pin the window+0.4 dir; closure regenerated on the same pinned set (closure follows applied procedure).

## Implementation Plan
1. [x] Step (a) N_trk SF products — check vs MC-only products (identity / ratio ≈ ⟨SF1SF2⟩).
2. [x] Step (b) code + /review-analysis-code (include §2, §4).
3. [x] Step (c) Pb+Pb refill + stamp/census check.
4. [x] Step (d) pp verification + closure on pinned set.
5. [x] Step (e) replots (existing plots only; no /review-plot needed for unchanged plot code).
6. [x] Results (old→new), docs (pbpb_pipelines.md, pp_pipelines.md, parent docs), INDEX, commits.

## Progress Log
- 2026-12-10 status survey (3 read-only subagents) → user decisions DD1–DD4. Backup of previous R_AA/crossx made (path in Objective;
  39 RAA PNGs, 251 crossx PNGs, 10 ROOT inputs; byte counts verified identical).

- 2026-12-10 manual R_AA version docs: `backup_pre_raa20261210/RAA_PROCEDURE.md` (12-03 version) and
  `RAA/backup_pre_raa202612/RAA_PROCEDURE.md` (Oct version, reconstructed from docs; copied into the backup too).
- 2026-12-10 step 2 code (RDFBasedHistFillingPbPb.cxx): `kPbPbMu4IsoMethod = "fp_D_l8_w2_d03"` (path + exact iso_method stamp check;
  verified all 4 years' files stamped `fp_D_l8_w2_d03` / `dataYY`); reco = 10 N_trk-class SF products, each checked for a TNamed naming
  `PbPbRecoEffNtrk::Provenance(k)` and `kWeightsTag`; `PbPbRecoEffPair(..., avg_centrality, ntrk_HItight)` at all 3 Defines; pairs
  with ntrk < 0 counted → throw after the loop; stamp `pbpb_reco_eff_version` updated. `ntrk_HItight` (Int_t) present in the
  sign2 pair trees of 23/24/25/26 (`*_mindR_0_02_res_cut_v2.root`).
- 2026-12-10 step 4 (pp): pp nominal crossx (12-10 02:00) stamped `pp_dr_fit_dir = OVERRIDE …/dr_correction_fitrange_window_add0p4/`,
  fingerprint e6983202…, norw → no refill. Nominal `dr_correction/` already partly overwritten by the D16 session (expo OS 9-η at 02:22);
  the D16 session writes its own sets to `dr_correction_window_{expected,fired}_err/`. Closure files (02:03–02:06) were made while
  nominal == window set → snapshot `pythia_fullsim_full_sample/mc_trig_eff/backup/closure_window_add0p4_20261210/` (README).
- DD5 (agent, under DD0) pp truth-binned closure NOT regenerated: it writes the nominal paths the D16 session is rewriting (output
  collision) and is a diagnostic, not on the crossx path.

- 2026-12-10 step 1 DONE: N_trk SF_2024 products (10) built (`run_ntrk_sf.sh` in scratchpad; fill + build with_sf, binning ntrk,
  OVERLAY_EVGEO_WEIGHT=frozen20261125_sumkde_full). Identity vs migration files ≤ 1e-15; ⟨SF1SF2⟩_tight = 0.94855 (= centrality).
  First build was CELL-WISE: builder `write_nodes` omitted key overlay_ntrk although the N_trk doc's nominal is ptfine3D_m_interp and
  the centrality crossx products were interpolated → DD6 (agent, DD0): fixed (`build_pp24_fullsim_pair_reco_eff_reco_binned.C`,
  overlay_ntrk added; cell values unchanged), SF products rebuilt → "INTERPOLATED in ln pT". Inclusive Tight ε^{reco,SF}:
  [0,450) 0.4365, [450,900) 0.4279, [900,1100) 0.4236, [1100,1300) 0.4113, [1300,1550) 0.3989, [1550,1800) 0.3900, [1800,2000) 0.3722,
  [2000,2250) 0.3598, [2250,2550) 0.3516, [2550,∞) 0.3328 (centrality products: 50–80 % 0.436 … 0–5 % 0.341). The MC-only (non-SF)
  N_trk products of 12-07 are still cell-wise (not on the crossx path; rebuild with the next N_trk production).
  Note: ACLiC with a private SetBuildDir gives a double-free at exit for the builder → in-place builds used.
- 2026-12-10 step 3 started: Pb+Pb refill driver `run_pbpb_refill.sh` (scratchpad; nominal 2 years at a time, then ss_subtr).
- 2026-12-10 step 5 (pp part) started: `run_pp_replot.sh` (stage 6 crossx + counts, stage 8 MC/data 4 macros); stage 7 sanity /
  reco stages deferred until after the Pb+Pb refill (they take include_pbpb=true).

- 2026-12-10 step 2 /review-analysis-code APPROVED it.2 (log `.claude/logs/review-analysis-code-20261210-023855-pbpb-mu4-fpd-ntrk-reco.md`):
  it.1 WARNING stale comment → fixed; INFO → exact stamp checks (`ntrk_class` starts with Provenance(k), weights tag == kWeightsTag,
  null/zombie check). Reviewer verified: 10 product inclusives, fp_D files (528 TF1s, same names as split_sb_d03), ntrk_HItight Int_t in
  sign1 + sign2 of all years (min 2–3). The refill was compiled before the amendment (identical behaviour; all products pass exact check).
- 2026-12-10 step 3 DONE: Pb+Pb 23–26 nominal + ss_subtr refilled (02:47–02:55), all 8 FRESH, stamps fp_D / D29 pinned dir / N_trk
  products, `h2d_op_crossx_…_ctr0_5` filled (23: 7931, 24: 5176, 25: 15411, 26: 14646 entries). Reco evaluations ~100 % 3D cells,
  ε > 1 ≤ 0.07 %. D29 census (2024): 8 cell-instances ε_ΔR = 1 lines, e.g. 50–80 % 25.85–36.74 barrel (no accepted neighbour).
- 2026-12-10 step 5 DONE: pp stage 6 (crossx + counts) + stage 8 (4 MC/data macros, 20 PNGs) on the 12-10 pp file; Pb+Pb
  plot_single_b_crossx_pbpb (nominal + SS_subtr, + pt_120), sanity(true), reco stages(true), per-year yield consistency, RAA_plotting
  (18 R_AA PNGs) — all rc 0, 0 error lines. New R_AA backup + RAA_PROCEDURE.md: `plots/single_b_analysis/backup_raa20261210/`.
- 2026-12-10 decomposition (agent, for the user's "how much do the updates matter"): scratch copy of the filler
  (`<scratchpad>/decomp/`, env switches, outputs in scratch only) refilled 23–26 nominal with ONE update reverted each.

- 2026-12-10 (USER) old-vs-new R_AA comparison plots (DIAGNOSIS: version cross-check, no /review-plot): `Analysis/plot_raa_version_compr.cxx`
  (R_AA computed by RAAPlotting itself via new opt-in hooks `pp_infile_override` / `pbpb_infiles_override` / `compute_only`; defaults
  unchanged) → `plots/single_b_analysis/RAA/version_compr_20261203_vs_20261210/` (vs pair pT, vs η^pair, vs centrality; upper pad 12-03
  vs 12-10, lower pad 12-10/12-03 without error bars — same events, errors fully correlated). η^pair: ≤ ±2 % except the edge cells
  (|η^pair| > 2: up to +9 %).

## Results & Observations
### R_AA change 12-03 → 12-10 (integrated OS − SS yield ratios; T_AA, N_evt, lumi identical → = R_AA ratio)
- pp (9–150 GeV) ×1.0023; per pT bin 0.992–1.006 (window+0.4 fits).
- R_AA new/old (9–150): 0–5 % 1.0085, 5–10 % 1.0094, 10–20 % 1.0059, 20–30 % 1.0040, 30–50 % 1.0002, 50–80 % 0.9878 → ≈ 0.408,
  0.444, 0.488, 0.523, 0.587, 0.735. Per fine pT bin ≤ ~3 % below 37 GeV; ≥ 52 GeV bins move 0.45–1.34 (few pairs, stat-dominated).
### Pb+Pb breakdown (new / with-that-update-reverted; inclusive | coarse pair pT 9–13 … 106–150)
| update | 0–5 | 5–10 | 10–20 | 20–30 | 30–50 | 50–80 % |
|---|---|---|---|---|---|---|
| N_trk reco (+ full-range weight) | 1.0116 | 1.0125 | 1.0091 | 1.0071 | 1.0035 | 0.9947 |
| fp_D mu4 | 1.0001 | 1.0002 | 0.9999 | 1.0000 | 0.9996 | 0.9955 |
| D29 ε_ΔR | 0.9992 | 0.9991 | 0.9992 | 0.9991 | 0.9994 | 0.9998 |
| all (product checks) | 1.0109 | 1.0118 | 1.0083 | 1.0063 | 1.0025 | 0.9901 |
- fp_D: ≤ 0.6 % per coarse pT bin except 50–80 % (−0.3…−1.2 %) and the 106–150 bin (±1 %).
- D29 ε_ΔR: −0.3 % at 9–13 GeV, −0.8…−1 % at 37–74 GeV, 0 above 74 (ε_ΔR = 1 there by rule).
- N_trk reco: ±1–3 % below 52 GeV; 52–150 GeV −26 % … +26 % (sparse cells per N_trk class; cf. pbpb_reco_eff_ntrk_binning.md R4).

## Remaining Work
- Commit (by path/hunk; shared files carry sibling hunks). Rebuild the MC-only N_trk products with nodes at the next N_trk production.
- Future R_AA version (USER): N_trk reco closure excess treatment; D31; D16; 488239 dedup; η^pair reweighting (pp + Pb+Pb together).

## Latest Stage
DONE 2026-12-10 — all Done items met; awaiting user review of the numbers.
