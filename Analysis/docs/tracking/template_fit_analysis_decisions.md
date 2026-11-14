# Template fit — analysis decisions (authoritative, persistent)

**Mode:** Implementation (persistent decision record). **Created:** 2026-10-15.
**Reviewer rules:** C++/ROOT/RDF code → `/review-analysis-code`; template-fit result plots → `/review-plot`.

**Precedence (user, 2026-10-15).** This doc records the FINAL analysis decisions of the template fit, or shapes
them gradually. It persists for all future template-fit studies and may later be condensed into a concise
template-fit analysis doc. The earlier template-fit docs (`low_mass_dimuon_template_fit.md` + sub-docs A–E
`tf_*.md`) are EXPLORATIVE: useful but preliminary, kept, to be cleaned up as the study proceeds.
- **Conflict → this doc wins.**
- **Physics-affecting ambiguity, or a conflict that physics reasoning does not settle → pause and ask the user.**

## Objective
Fix the template-fit inputs — MC sample, selection, mass range, fake definition, template categories — and make
the template-fit plots (category stack vs data, provenance stack) for pp and Pb+Pb under these decisions.

## Physics Procedure

### 1. Motivation
The single-b yield is extracted from the reconstructed dimuon mass spectrum by a template fit in the reco
signal-selection fiducial. Each reco pair in MC must belong to exactly one template, with the weight that template
needs. The reco-efficiency correction (bin-by-bin, D7) covers only truth-matched pairs whose truth is in the truth
fiducial T. Every other reco pair in the fiducial is background that the fit must remove.

### 2. Fit fiducial and primary MC sample (TF1, TF2)
- **TF1 — primary MC sample** for the template-fit plots, pp AND Pb+Pb:
  - (1) **no trigger selection** in MC. MC is compared with data that is corrected for the trigger efficiency
    (trigger-only weight `crossx_weight_trig_only` (pp) / `weight_for_dsigma_trig_only` (Pb+Pb), no w_reco);
  - (2) **reconstructed muon pairs that pass the reco signal selection** (the reco fiducial). Definition:
    `analysis_overview.md` §2 — WP (Tight nominal, Medium for the WP systematic), single-muon cuts, detector-gap
    cuts on both muons, |η^pair| < 2.2, pair pT > 9 GeV, mass window.
  - The **no-pair-selection** sample (`_nosel`: gap cuts only, no pair pT / |η^pair| / mass cut) is an
    OCCASIONAL comparison plot only, never the primary template-fit sample.
- **TF2 — fit mass range = reco mass fiducial 1.08 < m_μμ < 2.9 GeV** (`ParamsSet::SignalMinvCutExpr`). The
  0–4 GeV mass range is for occasional explorative or illustrative plots only.

### 3. Fakes (TF3; = D7 of `pair_reco_eff_bin_by_bin_reco_binned.md`)
For reco pairs in the reco fiducial, BOTH of the following are fakes:
- (1) pairs that are **not truth-matched**;
- (2) pairs that are **truth-matched but whose truth fails the truth fiducial**. The reco-efficiency numerator
  requires truth in the truth fiducial T, so these pairs are not corrected by ε^reco and must be removed as
  background.

Truth fiducial T (from D7): truth mass window 1.08–2.9 GeV, truth pair pT > 9 GeV AND below the last canonical coarse
edge (`pair_pt_coarse_bins.back()` = 150 GeV: D7's T is on the reco-eff grid), truth |η^pair| < 2.2, truth muon
pT ≥ 4.5 GeV and |η| ≤ 2.4 (the NTuple truth fiducial). No truth gap cut.

### 4. Template categories (TF4)
Per-muon classes (NTuple processing, reco-seeded mode, `RecoMuonProv`):
- **fake**: not truth-matched (`muon_truth_prob` ≤ 0.5);
- **hadronic**: truth-matched, with |id| ≠ 13 or not primary;
- **real**: truth-matched, |id| = 13 and primary.

Each matched class is further split by generator, **Pythia** vs **HIJING**; pp has Pythia only. The four broad
categories of reco muon pairs in the reco fiducial are:

| # | Template | Pairs (both muons in the reco fiducial) | Source |
|---|---|---|---|
| (1) | **fakes** | (i) both muons NOT truth-matched (to either Pythia or HIJING); (ii) one NOT truth-matched + one truth-matched to Pythia; (iii) both Pythia truth-matched but the pair is OUTSIDE the truth fiducial | MC |
| (2) | **hadronic** | both Pythia hadronic; or one Pythia hadronic + one real Pythia (matched to a Pythia primary muon) | MC |
| (3) | **Pythia physics** | both matched to Pythia truth (real) and the pair is inside the truth fiducial. Split into the single-b signal and the physics backgrounds, plus a tiny fraction of Pythia combinatorics | MC |
| (4) | **combinatorics** | mixed-event pairs | **data-driven (the only non-MC template)** |

- Pythia hadronic = (i) matched to Pythia truth AND (ii) |id| ≠ 13 or not primary.
- **Fake + HIJING pairs do NOT enter the templates.**
- **Fake–fake pairs: Pythia weight for now (TO BE DETERMINED).** A different treatment may be adopted later, or
  the choice added to the systematics.
- **Pairs with ≥1 HIJING-matched muon** (HIJING hadronic or real HIJING), paired with a HIJING- or
  Pythia-matched muon, enter NO template:
  - they are certainly not fake;
  - they must not enter the physics, hadronic or outside-truth-fiducial-fake templates, because HIJING muons do
    not carry the correct weight: the Pythia slice weight σ·ε_filt/N applies per filtered hard-scatter dimuon, not
    per Pb+Pb collision, and HIJING heavy flavour must not count as HF signal or background;
  - they could in principle play the role of combinatorics, but the combinatorics is handled by the data-driven
    template (4).
- **MC templates:** Pythia for the physics backgrounds; for the single-b signal, Pythia, possibly compared with
  POWHEG.

### 4b. Follow-up rulings (user, 2026-10-15)
- **TF5 — mass binning in 1.08–2.9 GeV:** plots in BOTH 26 bins (0.07 GeV) and 13 bins (0.14 GeV; = the 26-bin
  axis merged in pairs). Little statistics. One named ParamsSet binning, never retyped.
- **TF6 — out-of-T Pythia pairs = ONE fakes template**, resonance leakage (J/ψ reco < 2.9, φ reco > 1.08) and
  single-b migration across the T edges included. The plot shades (i)/(ii)/(iii) inside it. Supersedes the separate
  smeared-resonance templates of the explorative umbrella §3h.
- **TF7 — unmatched + Pythia-hadronic → fakes (1)(ii)**: "truth-matched to Pythia" = any Pythia match (real or
  hadronic).
- **TF8 — truth fiducial for SS pairs:** the same kinematic truth cuts, and the truth pair must have the RECO
  sign. For OS this is exactly the D7 T; a charge-flipped pair is out-of-T → fake (iii).
- Hadronic pairs (2) carry no truth-fiducial requirement (T is defined for truth muons only).
- **TF9 — hadronic leaking into fake is acceptable (user, 2026-11-02).** The per-muon truth match uses ONLY the
  ID track (`truthParticleLink` + hit-weighted `truthMatchProbability`, `TrigRates.cxx:1309,1486-1505`); `IsPrimary` =
  status 1 ∧ 0 < barcode < 200000 ∧ charged (`TrigRates.cxx:54`), i.e. a generator-record final-state particle (π/K/K⁰/
  hyperons are generator-stable, so every π/K→μ muon is a Geant4 secondary, never primary). Hence: π/K decay after the ID,
  punch-through and calorimeter interactions → matched to the generator π/K → hadronic (|id| ≠ 13); decay or interaction
  INSIDE the ID with the secondary dominating the hits → Geant4 secondary (barcode > 200000) → hadronic (not primary).
  Leakage goes only hadronic → fake: kinked ID tracks with hits split between π/K and its μ (prob ≤ 0.5), and in-ID
  secondaries not saved in the truth record (invalid link). No hadronic → real leakage (beyond a negligible
  barcode+200000 relabelling of real muons after a recorded in-ID interaction, unverified). **Ruling: this leakage does
  not matter as long as the template fit handles BOTH the hadronic and the fake templates** — no measurement of the
  leakage fraction is required (a measurement from the reco-seeded output was started and stopped on this ruling).

### 4c. Data-driven combinatoric template (TF10, user 2026-11-13; Pb+Pb only)
- **Input = single-muon trees from SINGLE-MUON-ONLY events**, mutually exclusive from the events that carry the
  analysis muon pairs. Purpose: the combinatoric template (4) is built by pairing muons from **different (mixed)
  events with |Δcentrality| < 5 %** (percentile units). Events WITH muon pairs are NOT used, in case their muons
  have different kinematics that would bias the template.
- **Event definition (user 2026-11-13):** exactly ONE muon in the event passes the full analysis single-muon
  selection with the **Medium** WP (combined ∧ Medium ∧ IDCuts ∧ MuonCuts, |η| < 2.4, pT ≥ 4.5 GeV, one-sided
  Δp/p < 0.12, primary-vertex |d0| / |z0 sinθ|), after the Pb+Pb event selection (5 cuts + bad runs/LBs).
  Counting with Medium for BOTH trees makes them exclusive from both the Tight and the Medium pair samples.
- **Two trees:** Medium (the muon above) and Tight (same events, the muon also Tight) → Tight-tree events ⊂
  Medium-tree events. Tight = nominal, Medium = WP systematic.
- **Trigger (user 2026-11-13):** the muon must be matched to HLT_mu4_L1MU3V (the event fired it), mirroring the
  Pb+Pb nominal single-mu4 trigger; with one muon in the event it is the triggering muon.
- **Centrality:** per-event, same convention as the pair NTP (skim `centrality` for 2023/24; FCal → 2023 table for
  2025/26, `MuonPairPbPb::PairValueCalcHook`).
- **Years:** the mode is year-independent; one year is used if its statistics suffice, else years are combined.

- **TF11 — mixed-pair weight = 1/(ε1·ε2) (FINAL, user 2026-11-13).** Each mixed muon independently passed mu4 in its OWN
  event (it alone triggered it), so a mixed pair is ∝ n1ε1·n2ε2 and the weight is 1/(ε1·ε2), each ε_mu4 at the muon's own pT,
  q·η and own-event centrality. There is NO ΔR trigger correlation term (unlike same-event pairs, e.g. 2mu4 ε_ΔR): the two
  muons never were in the detector together. Data pairs keep 1/ε_union (ε_union = 1 − (1−ε1)(1−ε2), Pb+Pb single mu4). The
  1/ε_union and unweighted variants are removed (no weighting ambiguity).
- **TF12 — muons from 80–84 % events (FINAL, user 2026-11-13):** a mixed muon from an 80–84 % event that enters a pair
  with avg_centrality < 80 (|Δctr| ≤ 4 window, only the upper edge of the 50–80 % bin) takes the NEAREST mu4 ε map below
  (50–80 %) for its own-event weight (`own_ctr_suffix`, RDFBasedHistFillingPbPb.cxx). Not dropped.
  General rule (user 2026-11-13): mixing partners are chosen by |Δctr| < 5 % only, so a partner may lie outside the
  pair's analysis centrality bin (any bin edge, incl. beyond 80 %); this is intended.

### 5. Negative constraints
- Do NOT use the `_nosel` sample or the 0–4 GeV range as the primary template-fit input (TF1, TF2).
- Do NOT apply a trigger requirement or weight to the MC templates (TF1). Data carry the trigger-only weight.
- Do NOT count truth-matched pairs with truth outside T as signal or physics background. They are fakes (TF3).
- Do NOT call HIJING-matched pairs fake, and do NOT put them in any MC template (TF4).
- Do NOT classify a muon as real/hadronic by Pythia-block membership. The real/hadronic/fake axis depends ONLY
  on (prob, |id|, IsPrimary); the generator split is a separate axis (umbrella §4, HIJING muons ARE real).

## Context
- Fake definition origin: `pair_reco_eff_bin_by_bin_reco_binned.md` D7 (user 2026-10-13), also recorded in
  `low_mass_dimuon_template_fit.md` Design Decisions.
- Reco-seeded NTuple mode (`store_reco_seeded_pairs`, `_reco_seeded`; per-muon `reco_prov`): built 2026-10-15 for
  the overlay in `hijing_overlay_pbpb24_test_6slices.md` (D1). Its D5 (HIJING-only pairs excluded, OPEN) is
  settled for the template fit by TF4 here.
- Old plots kept as they are (user): `~/usatlasdata/dimuon_data/plots/template_fitting/bkg_mc_provenance_20260624/`.

## Design Decisions
- **TF1–TF8** above (user, 2026-10-15).
- **TF9** above (user, 2026-11-02): hadronic→fake leakage acceptable while the fit has both templates.
- **TF10** above (user, 2026-11-13): combinatoric template from single-muon-only events, mixed with |Δctr| < 5 %;
  Medium-selected one-muon veto, mu4-matched muon.
- **TF12** above (user, 2026-11-13): 80–84 % muons keep the nearest ε map (alternative 'drop before mixing' not adopted).
- **TF11** above (user, 2026-11-13): mixed-pair weight 1/(ε1·ε2) final (no same-event ΔR correlation); old: provisional
  with 1/ε_union and unweighted variants filled for comparison → variants removed.

## Implementation Plan
1. [x] Record TF1–TF4; mark the old template-fit docs explorative (header + INDEX).
2. [x] Settle the open plotting ambiguities with the user → TF5–TF8.
3. [ ] NTuple processing: generator origin for hadronic muons; reco-seeded mode for pp (§4) → /review-analysis-code.
4. [ ] Data template-fit histograms in the TF5 binning (pp24, Pb+Pb 2024 0–5 %) → /review-analysis-code.
6. [x] (TF10, §4c) NTP mode: single-muon trees from single-muon-only Pb+Pb events (Tight + Medium), produce, check
   statistics per centrality → /review-analysis-code.
7. [x] (TF10, §4c) Build the mixed-event combinatoric template from the Step-6 trees (Pb+Pb 2024, Tight + Medium) +
   explorative sanity plots (Δφ, pair pT, η^pair, m_μμ integrated / in the 8 coarse pair-pT bins / in the coarse η^pair
   cells; 0–4 GeV and 1.08–2.9 GeV) → /review-analysis-code (ScrambGen + RDF); plots are diagnosis-type (sanity checks).
5. [ ] Plots: category stack vs data + provenance stack, pp24 + Pb+Pb 2024 0–5 %, reco fiducial, linear y → /review-plot.

## Progress Log
- **Step 3 (2026-10-15, in progress).** Overlay truth container verified (scratch test, pbpb24 pTH14_24, 3000 events):
  layout [Pythia gen][Pythia Geant4][HIJING gen][HIJING Geant4], exactly 1 barcode restart/event, Geant4 barcodes before
  the restart in 1981/2000 events. Matched hadronic reco muons (pT > 4, no WP): 645 = Pythia 40 (all generator-level) +
  HIJING 605 (570 generator, 35 Geant4), 0 with an index outside the container; real: Pythia 2105, HIJING 88.
  NTP edits: `Muon.h` `TruthMatchGen` + `MuonRecoProvExtra::truth_match_gen`, pp muon type gets `MuonRecoProvExtra`;
  `PythiaTruthExtras.h` `GetHijingBlockStartIndex()` (first restart into the generator range) + `TruthContainerSize()`;
  `PythiaFullSimExtras.c` sets the generator per muon + counters (hadronic by generator, matched-without-index, real-class
  vs generator mismatch) and throws on HIJING-classified muons in pp; `PythiaAlgCoreT.c` mode guard admits the pp-conditions
  fullsim; new `run_pythia_fullsim_full_sample_reco_seeded.sh`. NFS reads of the pp24 FULL LGD farm hang (18/75 files in
  D state, 2026-10-15; xrootd reads them fine) → opt-in `PythiaAlgCoreT::fullsim_farm_via_xrootd` (same glob, symlink
  targets read via root://dcgftp.usatlas.bnl.gov:1096//pnfs/…), set in the pp reco-seeded script.
- **Step 4 (2026-10-15, in progress).** `ParamsSet::N_TEMPLATE_FIT_MINV_BINS = 26`, `TemplateFitMinvBins(merge)`; data
  template-fit pass books `h1d_crossx_minv_tf_{op,ss}_dsigma[_ctr]` + `h2d_crossx_minv_tf_vs_pair_pt_coarse_*` (signal
  selection incl. mass window, trigger-only weight) in `RDFBasedHistFilling{PP,PbPb}.cxx`. Pb+Pb 2024 refilled
  (`run_template_fit_pbpb24.sh`, exit 0): ctr0_5 OS 5203 pairs / Σ 6890.2 nb, SS 1131 / 1569.9 nb (0–4 GeV histogram in
  [1.12, 2.88]: 6657.0 / 1524.6, consistent). pp24 `_no_res_cut` NTP was STALE (Jun 23: pre pT > 4.5, pre one-sided Δp/p,
  pre all-vertex) → backed up to `pp_2024/backup/no_res_cut_20260623/` (26 files incl. the Oct-13 template-fit hist file),
  Condor cluster 34 (13 jobs) resubmitted.
- **Step 3–4 review (2026-10-15).** /review-analysis-code APPROVED at iteration 3
  (`.claude/logs/review-analysis-code-20261015-202321-template-fit-categories.md`). Amendments: T gains D7's grid edge
  (truth pair pT < `pair_pt_coarse_bins.back()`); fullsim loop throws on LoadTree < 0 / GetEntry < 0 (a skipped event would
  stay in N_beam); pp reco-seeded script checks the grid proxy and exits 1 on an exception. Committed f7858b2 (code),
  1bc7de7 (docs). pp24 FULL reco-seeded run restarted with all guards.
- **Step 4 pp (2026-10-15).** Condor 34 done (13/13, no errors); hadd → `muon_pairs_pp_2024_2mu4_no_res_cut.root`: OS 4 302 225,
  SS 1 049 215, min muon pT 4.500, dp/p max 0.120 (one-sided; old file 5 468 509 OS, min pT 4.002). pp template-fit refill
  (exit 0, 20:59): `h1d_crossx_minv_tf_op_dsigma` 511 470 pairs / 2429.5 pb, SS 38 377 / 187.3 pb.
- **Step 2 (2026-10-15).** User rulings TF5–TF8 recorded (§4b).
- **Step 1 (2026-10-15).** Doc created; TF1–TF4 recorded; old template-fit doc headers + INDEX scopes marked
  EXPLORATIVE.

- **Step 4 pp FULL, run 1 (2026-10-15 23:05):** `run_pythia_fullsim_full_sample_reco_seeded.sh` (xrootd, 6 slices,
  9.87M events) wrote its output and then hit the pp guard (EXIT 1). Medium muons: 12 452 546. real_pythia 12 411 960
  (99.674 %), hadronic 35 114 (0.282 %, all Pythia), fake 5 465 (0.044 %), **real_hijing 7**. All-reco cross-checks:
  real with `muon_truth_index < 0` = 25, claimed by the nominal barcode match but not real_pythia = 25, index outside
  the container = 32. These are Pythia muons whose NTUP index link is missing; pp has no HIJING. **Fix**
  (PythiaFullSimExtras.{h,c}): pp-only fallback to the nominal barcode match -> real_pythia (counter
  `n_rs_pp_barcode_fallback`), gen = pythia for matched muons in pp; overlay path unchanged; the guard still throws
  on any residual. Smoke (3000 ev/slice) identical to pre-fix. Run 2 started 23:09
  (log `logs/reco_seeded_full_20261015_v2.log`).

- **Step 4 pp FULL, run 2 (2026-10-16 01:40):** EXIT 0. Medium muons 12 452 546: real_pythia 12 411 967, real_hijing **0**,
  hadronic 35 114 (all Pythia), fake 5 465; real with index < 0 = 25, all 25 recovered by the pp barcode fallback;
  "claimed but not real_pythia" 0 (by construction for the fallback muons); generator mismatch 0. Output
  `muon_pairs_pythia_fullsim_pp24_no_data_resonance_cuts_reco_seeded_full.root` (2.45 GB, 01:40). pp24 category stacks running.

- **Flavor-category bug (2026-10-16, found via the stacks' b+c = 0):** `PythiaTruthExtras.c:1323` declared a local
  `bool one_b_one_c` that SHADOWED the enum `pair_flavor_index::one_b_one_c` (5); the assignment stored `true` = 1 =
  `resonance_contaminated` for every b+c pair (since the CRTP port; the old PythiaNTupleFirstPass used the qualified enum).
  Evidence pbpb24 nominal pairs: SS cat1 1252 but res_contam flag 346 (906 = b+c), OS 1300 vs 356 (944); cat5 0. Fix: local
  renamed `is_one_b_one_c`, enum qualified. After rerun: cat1 == flag exactly, cat5 906/944 (reco-seeded 455/505). No other
  enum-shadowing locals in NTupleProcessingCode. Blast radius: ONLY categories 1 vs 5 (single-b/bb/cc/crossx/reco-eff
  unchanged) → template-fit stacks + Pythia truth flavor-split hists (`RDFBasedHistFillingPythiaTruth.cxx`) and
  `plot_flavor_categorized_kinematics.cxx`; NTP outputs made before the fix (pp/overlay nominal, Pythia truth) carry it.
  pbpb24 nominal + reco-seeded rerun; pbpb24 stacks remade (OS b+c 19.9 nb, resonance 492.5→472.7; SS b+c 13.1,
  resonance 28.1→15.0; totals unchanged). pp24 FULL reco-seeded rerun started (3 h).
- **Step 4 pp FULL, run 3 with the flavor fix (2026-10-16 05:54):** EXIT 0; provenance identical to run 2 (real_hijing 0,
  25/25 recovered by barcode fallback, generator mismatch 0). Output rewritten 05:54 (2.45 GB). pp24 stacks remade (05:56, `.../template_fit_categories_20261015/pp24/tight/`):
  OS b+c 3.00 pb (0.07 %), resonance 78.7 pb (1.90 %), total 4134.8, data/MC 0.588 (unchanged); SS b+c 4.03 pb (2.72 %),
  resonance 9.03 (6.09 %), total 148.2, data/MC 1.263 (unchanged).

- **Step 6 (TF10, 2026-11-13) DONE.** NTP flag `single_muon_only_events` in `NTupleProcessingCode/DimuonDataAlgCoreT.{h,c}`
  (`InitInputBranchesSingleMuonOnlyEvents`, `PassSingleMuonSel` = per-muon mirror of `PassCuts_DataCore` +
  `PassD0Z0_DataCore`, `ProcessSingleMuonOnlyEvent`, bookkeeping `h_single_mu_only_evt_counts`) + `PbPbExtras::FillSingleMuonExtra`
  (centrality via `MuonPairPbPb::PairValueCalcHook`); runner `run_pbpb_single_mu_only_evts.{sh,sub}` (year-independent).
  Test (pbpb24 part1, first 300k events): independent raw re-derivation 0/112 309 failures, centrality == skim branch for all,
  0 overlap with the 1879 nominal pairs. /review-analysis-code APPROVED it.1 (4 INFO;
  `.claude/logs/review-analysis-code-20261113-181140-single-mu-only-evts.md`). Condor 44 failed (`set -e` + atlasLocalSetup → exit 1,
  fixed); Condor 45 exit 0. Pb+Pb 2024 (both parts): pass event sel 91 951 987; 0 / 1 / ≥2 Medium muons 53 229 191 / 38 018 737 /
  704 059; 1 Medium not mu4-matched 3 364 895; **Medium tree 34 653 842 muons, Tight tree 32 803 538** (1 850 304 not Tight).
  hadded: `pbpb_2024/single_muon_trees_pbpb_2024_single_mu4_mindR_0_02[_tight]_single_mu_only_evts.root`. Per 5 % centrality
  (Medium): 0–5 % 5.15 M … 40–45 % 1.49 M … 80–85 % 84 k (+102 k at > 85 %, ev_centrality = −1). **Statistics verdict: one
  year (2024) suffices** — even 80–85 % offers ~10^10 mixed pairs within |Δctr| < 5 % vs O(10^3) data pairs per class;
  other years not produced (run the same script if needed).

- **Step 7 (TF10, 2026-11-13) DONE — mixed-event combinatoric template + sanity plots.**
  Code: `ScrambGen/ScrambGen.h` `RunSingleMuOnly(yr, tight)` (sliding |c_i − c_j| ≤ 4, 20 partners/muon, pre-cut pair pT > 9 &
  m < 4, `pair_pass_tight` as in the data NTP, explicit avg_centrality); RDF flag `mixed_event_single_mu_only`
  (input `muon_pairs_pbpb_2024_single_mu4_single_mu_only_evts[_tight]_scrambled.root`, output suffix
  `_template_fit_mixed_event_single_mu_only`), weight columns `weight_tf_mix_prod` (nominal here), `weight_for_dsigma_trig_only`
  (`_wunion`), `weight_tf_unweighted` (`_wnone`); sanity histograms `h1d/h2d_tfsc_*` (data + mixed); runner
  `RDFBasedHistFilling/run_template_fit_mixed_single_mu_only_pbpb24.sh <data|mixed> <tight|medium>`; plot macro
  `plotting_codes/template_fit/plot_mixed_event_single_mu_only_sanity.C`.
  ScrambGen: Tight 32 707 587 muons (95 951 at ev_centrality < 0 excluded) → 654 151 740 pairs generated, stored SS 15 162 616 /
  OS 14 932 152; Medium 34 552 136 → 691 042 720, stored 16 357 251 / 16 139 717.
  **Own-centrality ε lookup:** a muon from an 80–84 % event inside a mixed pair with avg_centrality < 80 uses the nearest map
  below (50–80 %) — affects only the upper edge of the 50–80 % bin (first fill threw on the missing map). Alternative (not
  adopted): drop c ≥ 80 muons in ScrambGen. Listed with the open weight decision.
  Template fit-window entries (Tight, OS): 0–5 % 955 668, 5–10 % 889 050, 10–20 % 1 529 086, 20–30 % 1 130 653, 30–50 % 1 243 070,
  50–80 % 471 808 (data OS 5203 / 4821 / 7983 / 5424 / 5347 / 1824). Weighted SS/OS 0.987–0.994 (both WPs).
  Data template pass refilled (Tight + Medium; input `_no_res_cut` of 2026-10-15): all 96 old histograms bin-by-bin identical
  (backup `pbpb_2024/backup/template_fit_20261015/`), 144 tfsc added.
  /review-analysis-code: it.1 FAIL (1 WARNING: hand-typed window label in the plot macro → labels from the histogram axes;
  INFO: named 0–4 GeV axis constants), it.2 APPROVED (log `.claude/logs/review-analysis-code-20261113-210815-mixed-single-mu-only-template.md`.
  Plots (144 PNG): `plots/template_fitting/mixed_event_single_mu_only_20261113/pbpb24/{tight,medium}/<ctr>/`.
  **Observations:** (i) the three weightings give nearly identical shapes in every view (weight choice is shape-insensitive
  here); (ii) mixed OS ≈ mixed SS; (iii) data SS vs mixed SS 1/(ε1ε2), Tight, fit window, explicit χ² over bins with data SS
  (unit-area): 0–5 % m 20.4/25, Δφ 15.3/13, η^pair 5.1/8, pair pT 30.3/8; 5–10 % 46.5/25, 28.0/12, 4.1/8, 47.6/9; 10–20 %
  33.3/25, 33.6/12, 2.4/8, 81.6/11; 20–30 % 13.7/25, 18.3/12, 3.9/8, 97.1/10; 30–50 % 33.3/25, 41.9/11, 2.8/8, 118.0/8;
  50–80 % 96.7/25, 16.5/10, 3.8/8, 53.3/6. Mass and η^pair shapes agree in central events; data SS pair pT is HARDER than the
  template at all centralities, and the agreement degrades peripherally — consistent with data SS also holding correlated
  bb̄ (B-mixing) pairs whose share relative to combinatorics grows toward peripheral (cf. `tf_k_factor_mixed_event.md` 5a
  k_bb ≈ 0.5). Not a bug. (iv) Data OS is more collinear in Δφ and harder in pair pT (correlated signal). (v) Mixed pairs
  above ~50 GeV pair pT in m < 4 are very rare → the combinatoric template is negligible there.
  (`Chi2TestX "WW"` gave inconsistent Δφ values — bins empty in data SS but filled in the template — and is not used.)

- **TF11 applied (2026-11-13).** `_wunion`/`_wnone` booking and `weight_tf_unweighted` removed from
  `RDFBasedHistFillingPbPb.cxx`; mixed templates refilled (Tight + Medium, exit 0; 204 keys each, no variant histograms; Tight
  0–5 % OS 955 668 pairs, integral 3.12712e6 = unchanged nominal); sanity plots redrawn as mixed OS/SS vs data OS/SS only (144 PNG
  overwritten in place; no ratio pads). Before the removal the three weightings gave nearly identical shapes in every view.

## Results & Observations
- **Truth-match coverage of the hadronic class (2026-11-02, see TF9).** All three Pythia hadronic sources (π/K decay
  in flight, punch-through, material interactions) land in hadronic or fake; none in real. Note `truth_match_id` is
  filled for fakes too (whenever the link is valid), but the reco-seeded output carries no IsPrimary/barcode for
  non-real_pythia muons, so a fake |id| = 13 muon cannot be split primary vs secondary without an NTP flag.

## Remaining Work
Steps 2–5.

## Latest Stage
**2026-11-13 — TF11 applied** (weight 1/(ε1·ε2) final; variants removed; templates refilled; plots redrawn). 80–84 % muons: nearest
map (TF12, final). Next: use the template in the Pb+Pb template fit (Step 5).

**2026-11-13 — Step 7 (TF10) DONE** (/review-analysis-code APPROVED it.2). Mixed-event combinatoric template for Pb+Pb
2024 (Tight + Medium) built and sanity-checked. **OPEN USER DECISION:** (a) weight — DECIDED (TF11); (b) own-centrality ε for 80–84 % muons (nearest map vs drop). Next: use it
in the Pb+Pb template fit (Step 5 plots).

**2026-11-13 — Step 6 (TF10) DONE**: Pb+Pb 2024 single-muon-only-event trees (Medium + Tight) produced. Next (not
started): mixed-event combinatoric template fill from these trees (|Δctr| < 5 %); then Steps 5 (plots).

**(prev) 2026-10-16 06:05 — Step 4 done for pp24 and pbpb24 (post flavor fix).** Next: /review-plot on both stack sets.
