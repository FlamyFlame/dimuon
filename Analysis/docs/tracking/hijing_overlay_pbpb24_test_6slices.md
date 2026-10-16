# HIJING overlay Pb+Pb-2024 TEST sample, all 6 pT-hat slices (r17913, e8613): skim, download, analyze

## Objective

The Pb+Pb-2024-conditions HIJING-overlay test production (r17913, pinned vtx z = −71.2 mm,
b = 0–5 fm, pp beam only) now has all six pT-hat slices. pTH125_300 was skimmed and validated in
`hijing_overlay_pbpb24_test_sample_skim.md` (R10–R13). This doc: skim + download (bookkeeping) the
5 new slices, then produce the AMI-weighted analysis plot set on the 6-slice sample.

## Autonomy Contract (DONE 2026-10-16 — all Done items met; /review-plot APPROVED iteration 3)
- Mandate: run autonomously to DONE; do NOT pause to confirm progress. Finishing a
  plan, a passing small test, or one pipeline stage is NOT a stopping point.
- Done = (1) 5 new slices skimmed on the grid, downloaded + hadd-ed into
  `~/usatlasdata/pythia_fullsim_hijing_overlay_test_sample/` under the configuration-keyed NTUP
  names, entry counts = AOD event counts, bookkeeping (rucio/AMI records, merging-record) saved;
  (2) e8613 AMI weights in `ami_info_e8613/` wired into the code (new `PythiaEvgen`), used for ALL
  6 test slices incl. pTH125_300; e8599-for-the-FULL-overlay recorded in this doc + `ami_weights.md`
  + `pythia_fullsim_overlay.md`; TEMPORARY `allow_missing_slices` for pbpb24 removed;
  (3) NTP + RDF chain rerun on the 6-slice sample; (4) AMI-weighted plots, one clear directory tree:
  single-muon mu4 trigger efficiency MC vs Pb+Pb data in 0–5 % (+5–10 % if statistics allow);
  reco efficiency (truth- and reco-binned); detector response with bin-by-bin efficiency + purity;
  pair-pT distributions per pT-hat slice overlaid + summed (THStack); vertex z, d0, z0 + other
  sanity distributions; analogs of `bkg_mc_provenance_20260624/plots_tight/{category_stack_vs_data,
  provenance_stack_xsec}.png` with LINEAR y; (5) result plots through /review-plot; docs, INDEX,
  commits.
- Stop-and-ask = ANY physics-results-bending ambiguity (no fixed list; use judgment;
  when unsure whether an ambiguity is blocking, treat it as blocking → AskUserQuestion).

## Physics Procedure

1. **Motivation.** Validate the 2024-conditions overlay recipe (r17913) over the full pT-hat range
   before the full 4-beam production, and produce the Pb+Pb efficiency/response inputs on it.
2. **Weights.** Per-event weight w_s = σ_s · ε_filt,s / N_s [nb] of the PYTHIA EVGEN of slice s.
   **USER RULING 2026-10-15:** the test sample's Pythia events were generated under evgen tag
   **e8613** (Pythia8 v312, `*.evgen.EVNT.e8613`, DSIDs 802776–802781) → the TEST sample uses the
   e8613 AMI weights, for all 6 slices including pTH125_300 (which previously carried e8599).
   The FULL-size overlay production will use the existing e8599 nPDF evgen (4 isospins, nuclear
   PDF) as input — NOT regenerated with e8613 — so it uses the e8599 weights (`ami_info_nPDF/`).
   Isospin weight 1 (pp beam only).
3. **Steps** — the standard overlay chain, unchanged: NTP (`PythiaAlgCoreT`/`PythiaFullSimAnalysis`,
   truth-seeded Pythia-only muons, prob>0.5 exclusive barcode matching) → RDF hist filling →
   plotters. MC trig eff = Step-1 single-muon mu4 (truth-seeded, Pythia-only) in the FCal
   centrality bin (2023 calibration — known limitation, see sibling doc R12/R13).
4. **Negative constraints.** Never e8599 weights for the TEST sample; never e8613 for the FULL
   one. No HIJING truth muons in efficiencies. Binnings from ParamsSet / CommonEffcyConfig only.

## Design Decisions (user, 2026-10-15)

- **D1 reco-seeded pairs for the provenance stack = NEW NTP flag** (not a raw-NTUP standalone fill): the
  nominal overlay pair trees are truth-seeded (Pythia truth pairs → matched reco), so hadronic / fake
  reco pairs never enter them. New overlay NTP mode builds pairs from all selected reco muons (nominal
  muon cuts) and classifies each muon (real-Pythia / real-HIJING / hadronic / fake from prob, |id|,
  IsPrimary), keeping the flavour category for Pythia real-real pairs; distinct output suffix.
- **D2 category stack vs data: ABSOLUTE**, MC × f_c·σ_inel·⟨T_AA⟩(0–5 %) (PbPbBaseClass), ∫data/∫MC
  printed. MC is pp-beam only (no pn/nn), a few-% isospin mismatch is expected.
- **D3 selection: BOTH** (a) a Pb+Pb `_nosel` analog — gap cuts kept (prerequisite of the trigger
  weight: the mu4 turn-on exists only in the fiducial q·η region), NO pair-pT cut, NO |η^pair| cut, NO
  mass window, m < 4 GeV — new histograms in `RDFBasedHistFillingPbPb`; and (b) the nominal reco signal
  selection (the fiducial of the template fit). Pb+Pb 2024 template-fit fill rerun (it predates the
  2026-09-08 cut adoption).
- **D4 MC centrality for Pb+Pb comparisons: avg_centrality ∈ [0,5)**, same as data.

- **D5 — SETTLED for the template fit (user, 2026-10-15, `template_fit_analysis_decisions.md` TF4):** pairs with ≥1 HIJING-matched
  muon (real-HIJING or HIJING hadronic, with a HIJING or Pythia partner) and fake–HIJING pairs enter NO template (the combinatorics
  comes from data-driven mixed events); hadronic muons get a Pythia/HIJING origin split. Original text follows.
- **D5 HIJING-only reco-seeded pairs: EXCLUDED for now — OPEN DECISION (user, 2026-10-15), to be settled after
  discussion with collaborators.** Every pair of the reco-seeded mode carries the Pythia slice weight σ·ε/N: right for pairs
  with ≥1 real-Pythia muon, wrong for pairs made only of HIJING muons (real-HIJING / hadronic / fake of HIJING origin), which
  occur once per Pb+Pb collision, not once per filtered hard dimuon (after ×T_AA ~450× too low). The stacks use pairs with ≥1
  Pythia muon and state the exclusion. Considerations for the future decision: (+) central Pb+Pb has a large combinatoric
  muon-pair background at high occupancy and HIJING models the underlying event, so HIJING–HIJING and HIJING–Pythia pairs
  could model the combinatorics; (−) HIJING events carry a different weight than Pythia and their own heavy flavour, which
  must NOT be counted as HF muons / signal / physics background (e.g. g→bb̄); a combinatoric model from HIJING + Pythia needs
  a careful weighting so the mass / pT / η dependence is not skewed; (∘) the template fit will likely use mixed-event pairs
  (data-driven), which may make this unnecessary.

- **D-urgent (user, 2026-10-16, "5 slices now + retry grid"):** pTH40_70 (task 53089989) stuck: 1/4 jobs finished,
  3 `activated` at UKI-LT2-QMUL since ~18:45 UTC. Produce the validation plots NOW from the 5 downloaded slices
  (opt-in `allow_missing_slices`, diagnostic-only; every σ-weighted sum/average is BIASED around the pTH40_70 range),
  labelled "no pTH40_70" (snapshot plot tree + README); in parallel resubmit pTH40_70 excluding QMUL; redo all with 6
  slices when it lands (the canonical outputs are then overwritten by the 6-slice rerun).

## Context

New AOD datasets (all `e8613_e8586_s4684_r17913_r17855`):

| slice | DSID | tid |
|---|---|---|
| pTH125_300 | 802776 | 52733789 (already skimmed, Sep2026.v4) |
| pTH70_125 | 802780 | 52843322 |
| pTH40_70 | 802779 | 52843335 |
| pTH24_40 | 802778 | 52843354 |
| pTH14_24 | 802777 | 52843374 |
| pTH8_14 | 802781 | 52843392 |

e8613 EVNT AMI (fetched 2026-10-15, `pythia_truth_full_sample/pythia_5p36TeV/ami_info_e8613/`,
`fetch_ami_info_e8613.sh`):

| slice | DSID | EVNT events | σ [nb] | ε_filt | σ·ε_filt [nb] | e8599 σ·ε_filt | ratio |
|---|---|---|---|---|---|---|---|
| pTH8_14 | 802781 | 9900 | 4.8162e6 | 4.992413e-06 | 24.0445 | 23.7847 | 1.011 |
| pTH14_24 | 802777 | 10000 | 726100 | 4.482349e-05 | 32.5463 | 31.8904 | 1.021 |
| pTH24_40 | 802778 | 10000 | 100200 | 1.9033e-04 | 19.0711 | 19.3375 | 0.986 |
| pTH40_70 | 802779 | 10000 | 13862 | 5.625407e-04 | 7.7980 | 7.7192 | 1.010 |
| pTH70_125 | 802780 | 10000 | 1296.5 | 1.291428e-03 | 1.6743 | 1.6600 | 1.009 |
| pTH125_300 | 802776 | 200000 | 89.541 | 2.342314e-03 | 0.20973 | 0.2097 | 1.000 |

## Implementation Plan
1. [x] grid skim of 5 slices (`grid_sub_pbpb24_test_sample.sh`, VER_TAG Oct2026.v1) + grid_monitor
2. [x] code: `PythiaEvgen::e8613` (+ dir, DSIDs, mapping); drop pbpb24 `allow_missing_slices`
3. [x] docs: ami_weights.md, pythia_fullsim_overlay.md, memory
4. [ ] NTP + RDF (pipeline_pythia_fullsim_overlay.sh hijing, OVERLAY_YEAR=24) + single-muon/mc_trig modes
5. [ ] plots (see Done (4)), /review-plot
6. [ ] commit, INDEX

## Progress Log

### 2026-10-15 steps 1-3
- AMI: `ami show dataset info …evgen.EVNT.e8613` for 802776-802781 → `ami_info_e8613/` (table in Context).
  e8613 pTH125_300 = σ 89.541 nb / ε 2.342314e-3 = exactly the 2026-09-15 "AOD record" numbers.
- rucio record: `~/usatlasdata/pythia_fullsim_hijing_overlay_test_sample/rucio_record_r17913_5slices_20261015.txt`
  (each ~49 GB, 5-10 files).
- Skim: `SkimCode/run_pythia_fullsim_HIJING_overlay/grid_sub_pbpb24_test_sample.sh` VER_TAG **Oct2026.v1**
  (must be run as `cd SkimCode; source setup_25.sh; cd run_pythia_fullsim_HIJING_overlay; lsetup panda; bash grid_sub…`
  — sourcing `../setup_25.sh` from the run dir fails its `cd build_25`). Skim source unchanged since the
  pTH125_300 Sep2026.v4 skim. jediTaskIDs: pTH70_125 **53089976**, pTH40_70 **53089989**, pTH24_40 **53090007**,
  pTH14_24 **53090017**, pTH8_14 **53090027**. Log `grid_sub_oct2026_v1.log`. `grid_monitor.sh --mode overlay -i 10`
  (harness background), stdout `grid_monitor_oct2026_v1.out`.
- Code: `FullSimSampleType.h` `PythiaEvgen::e8613` (+ `PythiaEvgenName/ETag`, dir `ami_info_e8613/`, DSIDs 802776-802781);
  `FullSimSampleEvgen(t, is_test, pbpb_year)` → e8613 iff hijing ∧ TEST ∧ year 24. `PythiaAlgCoreT.c`: passes
  `overlay_pbpb_year`; NEW e-tag guard (AMI `version` must equal `PythiaEvgenETag`, since e8599/e8613 share DSIDs).
  ACLiC unit test of the mapping OK. Deleted the TEMPORARY `allow_missing_slices = (year==24)` in the 5 overlay run
  scripts + Condor worker.
- Docs: `ami_weights.md` (rule paragraph + table A2 + table C full-sample note), `pythia_fullsim_overlay.md`, memory.

### 2026-10-15 step 4/5 preparation (while the grid runs)
- Surveys (read-only subagents, scratch `_sub_survey_{A,B}.md` merged here): MC trig-eff Step 1 overlay chain exists
  (`run_mc_trigeff_round7.sh`, `plot_mc_trig_eff.cxx` Step 1 = MC vs data T&P, AMI-weighted) but 0–5 % is hard-coded
  (FillMCTrigEffHists.cxx:724-738, plot_mc_trig_eff.cxx:377); pbpb24 data T&P has all ctr bins. Reco-binned pair eff +
  purity/bin-by-bin eff exist for pp24 FULL only (`reco_effcy/bin_migration/`, `reco_binned/`); no single-muon
  reco-binned code anywhere. NTP pair trees are TRUTH-seeded (hadronic/fake absent) → D1. d0/z0 in NTP trees (z0 w.r.t.
  PV, not ×sinθ); vtx_z only in raw NTUP. Per-slice trees `muon_pair_tree_kin<k>_sign{1,2}` partition the inclusive ones.
  Old provenance macro `fill_weighted_fullsim.C` points at the deleted `ami_info/` (silent w=0) and put 4/25 on the single
  pp beam (overlay 6.25× low) — not reused.
- Delegated (git worktrees, scratch docs `_sub_trigeff_ctr.md`, `_sub_binmig_overlay.md`, `_sub_reco_seeded_ntp.md`):
  (a) centrality-bin knob for the MC trig-eff chain; (b) overlay port of the pair bin-migration / reco-binned eff /
  purity chain (ctr 0–5, 5–10); (c) reco-seeded NTP mode (D1).
- Pb+Pb `_nosel` (D3a): `RDFBasedHistFillingPbPb.cxx` low_mass_template_calc block now books
  `h1d_crossx_minv_0_4_{op,ss}_dsigma_nosel_ctr<lo>_<hi>` (gap cuts only). Pb+Pb 2024 `_no_res_cut` NTP (Jun 23, predates
  the 2026-07-16 one-sided dp/p fix AND the 4.5 GeV adoption) is being regenerated: Condor cluster 33
  (`run_pbpb_24_no_res_cut.sub`, 2 jobs); the Jun-23 files + the Jul-7 template-fit hist file backed up in
  `dimuon_data/pbpb_2024/backup/no_res_cut_20260623/`.
- New macros `plotting_codes/overlay_validation/plot_overlay_validation_{kinematics,event_level}.cxx` (outputs
  `<sample>/plots/validation/{<wp>/{kinematics,muon_tracks,tables},event_level}/`); tested on pbpb23 (OS signal-reco
  Tight 0–5 %: 2390 pairs, 2.16 nb; truth single-b 5.15 nb).

- (a) MERGED 6365493 (branch 3146bd8): `ctr_bin` knob (index into PbPbBaseClass "default" bins, via
  `GetDrCorrCtrBin`/`GetDrCorrSample(key, wp, year, ctr_bin)` in dr_correction_sample_cfg.h) in FillMCTrigEffHists,
  FitMCSinglesEffcy, plot_mc_trig_eff; `CTR_BIN` env in run_mc_trigeff_round7.sh. ctr_bin=0 → all names byte-identical
  (130 composed paths diffed vs master); non-zero → `_ctr<lo>_<hi>` products + `pbpb<yy>_ctr<lo>_<hi>/` plot leaf;
  pp/noovl throw. dR-fit stages untouched (0–5 % only). CAVEAT: b = 0–5 fm sample → its 5–10 % is the low-b tail of the
  class (pbpb23 single muons: 0–5 % 50 445, 5–10 % 11 465, 10–20 % 454) — not strictly like-for-like with 5–10 % data.
  NOTE: worktrees are created from the stale `origin/master` (b3052ca); the agents were told to rebase onto local master.

- Pb+Pb 2024 `_no_res_cut` NTP regenerated (Condor 33, exit 0 both, 44.9 M + 47.7 M events) and hadd-ed →
  `muon_pairs_pbpb_2024_single_mu4_no_res_cut.root`: OS 418 808 / SS 259 263, min muon pT 4.502, dp/p ∈ [−2479, 0.12]
  (one-sided). The Jun-23 file had OS 706 810, min pT 4.003, dp/p ≥ −0.120 (two-sided) — confirmed stale. Template-fit
  fill (`run_template_fit_pbpb24.sh`, with the new `_nosel`) running.

- Template-fit fill done (exit 0). ctr0_5 OS, 0–4 GeV in-range Σw: selected 18 350 vs `_nosel` 18 656 (+1.7 %); SS
  similar (+4.5 % in integral). `_nosel` has 2× the ENTRIES but they are m > 4 GeV overflow (Σw 27 664 → 67 526): two muons
  with pT > 4.5 GeV and pair pT < 9 GeV need a wide opening angle → high mass. Physics reading: inside m < 4 GeV the pair-pT
  and |η^pair| cuts are nearly inert (kinematically implied).
- Event-level macro tested on pbpb23: per-slice σ = N·w reproduces table A exactly (23.7847 … 0.209729 nb); reco vertex
  −3.3003 mm vs truth −3.3 mm.

- (b) MERGED dee7d21 (branch d4f9c53): `plotting_codes/reco_effcy/pair_reco_eff_sample_cfg.h` (samples pp_full/pp/overlay ×
  ctr_bin, ctr from `GetDrCorrCtrBin`); pp24 macros generalized (pp names/texts verified identical), thin overlay wrappers
  `{fill,plot}_overlay_fullsim_pair_bin_migration`, `{build,plot}_overlay_fullsim_pair_reco_eff{,_reco_binned}`. Products
  `<sample>/reco_eff/pair_{bin_migration,reco_eff_reco_binned,reco_eff}_hijing_overlay_pbpb<yy>_ctr<lo>_<hi>.root` (with a
  centrality marker checked downstream); plots `<sample>/plots/reco_eff_pair/<wp>/ctr<lo>_<hi>/{truth_binned,reco_binned,bin_migration}/`.
  pbpb23 test (scratch, RDF refilled into scratch because the on-disk pbpb23 RDF file (2026-09-09) lacks the mass 3D +
  definition marker): 18/18 closures exact; Tight ε 0.374 ± 0.009 (0–5 %), 0.412 ± 0.020 (5–10 %); 0–5 % pair-pT purity
  0.96/0.95/0.94, bin-by-bin eff 0.98/0.94/0.93; ε alternates bin-to-bin in η^pair (0.29 vs 0.45) = gap acceptance inside ε.

### 2026-10-16 D-urgent (5-slice run + pTH40_70 resubmission)
- pTH40_70 v1 task 53089989: `pbook finish` (3 activated jobs cancelled) then `pbook retry --excludedSite=UKI-LT2-QMUL`
  → refused, task `exhausted` (cancelled jobs count as failures, failed/total HEP-score rate 1.0 > 0.9). Resubmitted
  (user OK) as **jediTaskID 53094269**, VER_TAG **Oct2026.v2**, `--excludedSite=UKI-LT2-QMUL`
  (`grid_sub_pbpb24_test_sample.sh` gains an optional extra-options argument; v1 lines commented with their task IDs;
  log `grid_sub_oct2026_v2.log`). Monitor: `grid_monitor_oct2026_v2.out`. (The exhausted-task monitor run reorganised
  `merging-record.txt`: only blank lines + comment headers added, no data line lost.)
- `ALLOW_MISSING_SLICES` env knob (default false) in run_pythia_fullsim_overlay{,_single_muon,_mc_trig,_single_muon_mc_trig,
  _reco_seeded}.sh → `py.allow_missing_slices`. `plot_overlay_validation_event_level.cxx` gains `allow_missing_slices`
  (default false; missing slice → empty histogram, legend "(missing)"); `plot_overlay_validation_kinematics.cxx` marks a
  slice with no pairs "(no pairs)" in the per-slice legends.
- 4 NTP modes (nominal, single_muon, mc_trig, single_muon_mc_trig), OVERLAY_YEAR=24, 5 slices: done 23:42 (EDT
  2026-10-15), each ~16 CPU-min, every log shows the pTH40_70 SKIPPED warning, no errors. Events: pTH8_14 9900 (= merging
  record), others 10000. Nominal pair trees OS/SS per slice: kin0 2499/551, kin1 3722/858, kin2 4733/1141, kin3 0/0
  (missing), kin4 6209/1734, kin5 6689/2052.
- Downstream chain `scratchpad/run_pbpb24_overlay_downstream.sh` (RDF fill → RecoEffPlotter ×4 → pair bin migration /
  truth- / reco-binned eff ctr 0,1 × Tight/Medium → run_mc_trigeff_round7.sh CTR_BIN 0,1 → validation macros → single-muon
  reco eff), log `<sample>/logs/downstream_<ts>.log{,.full}`.

- Downstream done 00:35 EDT 2026-10-16 after three fixes: (i) scratch driver `set -u` vs atlasLocalSetup; (ii)
  `run_mc_trigeff_round7.sh` plotting stage validated PNGs against the fill chains' CHAIN_MARKER, which lives only in
  their background subshells → every fresh PNG called STALE; now takes its own marker; (iii) same driver: `root -e`
  exits 255 on success → the CTR tag `$(...)` killed the script silently under set -e + pipefail (CTR_BIN≠0 never ran
  from the driver) → `|| true`, regex check kept. (iv) `plot_overlay_validation_event_level.cxx` anonymous namespace →
  `ovl_event_level` (its autoloaded pcm redefined kNkn/kKnColor in the kinematics macro's dictionary → fatal).
- **Snapshot for the user:** `<sample>/plots_5slices_no_pTH40_70_20261016/` (933 PNGs + README; trig_eff/{ctr0_5,ctr5_10}
  copied from `dimuon_data/plots/pbpb_trigger_efficiency/mc_based/pbpb24{,_ctr5_10}/`). Quick look (NOT /review-plot):
  Tight 0–5 % pair ε_reco 0.34–0.40 (27–37 GeV bin 0.49), bin-by-bin eff/purity 0.93–0.98 below 50 GeV; MC mu4 plateau
  ≈0.83 vs data ≈0.78 (MC/data ≈1.05); pair-pT sum shows the expected dip where pTH40_70 is missing.

### 2026-10-16 6-slice run
- pTH40_70 v2 task 53094269 done + downloaded 01:42 (10000 entries, merging record). All 6 slices present.
- NTP 6 slices (nominal, single_muon, mc_trig, single_muon_mc_trig): 6 loaded each, no warnings. reco_seeded was OOM-killed
  (5 parallel NTPs + a pp24 RDF check on a 23 GB node) → rerun alone (log `ntp_overlay_reco_seeded_6slices_20261016_rerun.log`).
- Downstream (ALLOW_MISSING=false) 02:22–02:53: all products fresh, trig eff CTR_BIN 0+1, validation, single-muon (+ 0–10 %,
  Run 2 q·η). Canonical plot dirs now = 6 slices; the 5-slice snapshot dir is kept as is.
- pbpb23 (user: single-muon 0–10 % + pair pT in η^pair bins): single-muon NTP + nominal NTP + RDF + pair bin-migration /
  reco-binned chain rerun (inputs were 2026-08-13 / 2026-09-09, pre-4.5 GeV) → `..._pbpb23/plots/{hijing_overlay_pbpb23_single_muon_reco_effcy,reco_eff_pair}/`.
  Quick look: pbpb23 vs pbpb24 pair ε (Tight 0–5 %) consistent within errors, reco- vs truth-binned agree.

### 2026-10-16 no-DeltaR overlay reco-eff figures (user: "we do not need the dR binning")
- `PlotPairRecoEffTruthBinned` / `PlotPairBinMigration` gain `bool draw_dR = true`; the overlay entry points
  (`plot_overlay_fullsim_pair_reco_eff.cxx`, `bin_migration/plot_overlay_fullsim_pair_bin_migration.cxx`) pass false:
  truth-binned = vs pair pT, vs pair eta (DeltaR-integrated only), DeltaR-integrated map; bin migration = pair pT / pair eta
  / m 1D + response + pT x eta x m cells. pp unchanged (its applied crossx map is DeltaR-binned). Reran pbpb24 ctr 0-5/5-10
  x Tight/Medium (EXIT 0, 3 truth-binned PNGs each). Truth- vs reco-binned comparison (vs pair pT / pair eta / m) unchanged in
  `reco_binned/`. Old DeltaR PNGs from 02:24 remain on disk (deletion not permitted in-session): `truth_binned/
  pair_reco_eff_{vs_dr,3d_cells}.png`, `bin_migration/{dr,cells_pt_eta_dr,cells_compare}/` -- STALE, ignore.
- pbpb24 template-fit stacks remade after the flavor-category fix (6cca311): see `template_fit_analysis_decisions.md`.

### 2026-10-16 /review-plot iteration 1 (FAIL, 13 items: presentation + one physics item)
- **Physics item checked and found expected:** step1 mu4 eff vs eta/phi shows MC/data 1.2-1.8, vs ~1.06 in the pT view. These views are
  pT-integrated over different probe spectra. Data T&P probes start at 4 GeV (32 % at 4-4.5 GeV, mean 5.8); MC probes start at 4.5 GeV
  (mean 7.6). Integrated eff: data 0.54, MC 0.72 -> 1.34. Data eps(pT) folded with the MC spectrum gives 0.68 -> MC/folded 1.06.
  The data-vs-MC probe threshold (4 vs 4.5 GeV) is a trig-eff pipeline follow-up. The data only has 1D eta hists, so a common-pT
  eta view needs a refill.
- FCal centrality in the event-level plot: 0-1 % spike (×3.5) and a tail to 12 % despite b < 5 fm. Consistent with
  sum E_T overflowing the 2023 calibration's 0 % edge. The 0-5/5-10 split matches the skim-doc reference (R12). Not a plotting bug.
- Presentation fixes delegated (reco-binned ratio pads + Wilson intervals; stack data/MC pads + legends; validation
  overlaps + truth-plot WP label; single-muon header strip; trig step1 header + fit equation). Plot index README written:
  `<sample>/plots/README.md` (lists deliverables + the stale DeltaR files).

### 2026-10-16 /review-plot iteration 3: APPROVED
- Log `.claude/logs/review-plot-20261016-060237-overlay-pbpb24-tf-stacks.md`. 0 CRITICAL / 0 WARNING; INFO items left open:
  trig q·η log ticks "9"/"10" crowd; event-level log-y headroom; test-sample turn-on fit parameters at limits (flagged "*").

### 2026-10-16 /review-plot iteration 2 (FAIL, 6 warnings)
- **Physics item, named and expected:** in pair pT, the 9-10 GeV bin has data/MC 1.5 vs 0.9-1.0 in its neighbours. This is the
  generator threshold: the TEST sample has only pT-hat >= 8 GeV slices (no pTH5_8). Recorded in `<sample>/plots/README.md`.
  Quantify with a pTH5_8-inclusive truth sample if needed.
- **Presentation fixes:** `SetNoExponent` on log-pT validation axes; event-level ATLAS label moved above the frame; integral line
  removed from the category-stack header (it stays in the ratio pad); trig step1 q·η label moved into y headroom (frame 0-1.3)
  and legend text enlarged to 0.036 (data entry split). Reruns: validation kinematics x2, event level, stacks pp24/pbpb24, trig
  plot stage x4.

## Results & Observations
**Final summary (2026-10-16):** all 6 pT-hat slices of the pbpb24 HIJING-overlay TEST sample are skimmed and processed. The pTH40_70 slice was resubmitted as Oct2026.v2.
e8613 AMI weights are used, and the plot set passed /review-plot (index: `<sample>/plots/README.md`). Key numbers, Tight, 0-5 %:
- pair eps_reco is 0.34-0.46 vs pair pT, inclusive 0.366;
- bin-by-bin efficiency and purity are 0.95-0.98 below 50 GeV;
- single-muon plateau is 0.7-0.8 (0.55 at 4.5-5 GeV);
- the mu4 plateau is about 0.8, MC and data alike.

The pbpb23 and pbpb24 pair eps agree within errors. The template-fit stacks give data/MC of 0.310 opposite sign and 2.49 same sign; the same-sign excess is because there is no combinatorics template yet.
Named features:
- the trig eta/phi views are pT-integrated over different probe spectra (folded MC/data 1.06);
- the 9-10 GeV pair-pT bin is under-populated by the pT-hat >= 8 GeV threshold.

## Remaining Work
None for this doc. Follow-ups that belong elsewhere:
- data vs MC probe pT threshold of 4 vs 4.5 GeV (MC trig-eff pipeline);
- FULL overlay sample with e8599 weights;
- template-fit normalization and the combinatorics template (`template_fit_analysis_decisions.md`).

## Latest Stage
(cleared — doc closed 2026-10-16)
