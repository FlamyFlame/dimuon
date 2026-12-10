# Muon Working-Point (WP) Registry — where the Medium/Tight choice lives

**Status:** LIVING reference. **Default WP: TIGHT** — IMPLEMENTED & RERUN 2026-07-08 (changed from
Medium; code committed `11b0748`, `/review-analysis-code` PASS; tight trig-eff turn-on + tight reco-eff
+ tight crossx/R_AA regenerated and `/review-plot` PASS; see `docs/tracking/tight_wp_default_change.md`).
**One open item:** pp-tight reco-eff has no source → INTERIM reuse of Medium Fig.31 (labeled); real
options = keep interim OR peripheral-PbPb-tight proxy (user decision; §4). **Purpose:** single place listing every site where the
muon quality WP is chosen/applied/labeled, so the **WP systematic uncertainty** can be evaluated by
switching Tight→Medium and quantifying the shift in the final result. **Maintenance:** update this
table whenever a new WP-sensitive place is added as the analysis is completed.

## WP definition
`muon_quality` bitmask: **MEDIUM = `& (1|8|32|256)`** (combined|Medium|IDCuts|MuonCuts);
**TIGHT = `& (1|16|32|256)`** (bit 8→16; Tight ⊂ Medium since `getQuality()` Tight=0<Medium=1). Only
this bit changes for the systematic. Full definition: `docs/references/muon_working_points.md`.
There is **NO single source of truth** — the choice is duplicated across the sites below (a future
refactor could centralize it in `ParamsSet.h`).

## Systematic procedure
Nominal = Tight. To evaluate the WP systematic: set every "knob" site below to Medium, rerun the
affected chain (see `signal_selection_change_impact.md` + the blast-radius notes here), and take the
difference in the final observable (crossx / R_AA) as the WP uncertainty term. **Result-affecting**
sites (marked ⚠) move the number; **cosmetic** sites (labels) do not but must be kept consistent.

## Registry (by pipeline stage)

### 0. Skim — NOT a knob (both bits already stored)
- `SkimCode/source/HFtrigValidation/src/TrigRates.cxx:1196-1197` — packs BOTH `+=8` (Medium) and
  `+=16` (Tight) into `muon_quality`. ⇒ **switching WP never needs a re-skim.** (`MyUtils.h:10-11`
  `HI_TIGHT`/`HI_LOOSE` are track quality for centrality — NOT the muon WP; exclude.)

### 1. NTuple processing — MC ⚠ (both flags written; select downstream — no reprocess)
- `NTupleProcessingCode/PythiaFullSimExtras.c:34-37` `PassMuonMediumCuts` (`&1&8&32&256`);
  `:136-137` `pass_medium`/`pass_tight`(`&16`); `:240-241,283-286` `pair_pass_medium`/`pair_pass_tight`
  (+`_and_resonance`). Both flags written unfiltered.
- `NTupleProcessingCode/PowhegFullSimExtras.c:29-32, 154-155, 206-207, 244-245` — same.
- `PythiaFullSimOverlayExtras.c` (PbPb overlay) inherits `PythiaFullSimExtras` masks.
- Struct fields: `MuonObjectsParamsAndHelpers/Muon.h:18,39`, `MuonPairMC.h:53-55`, `MuonPairReco.h:29`.

### 2. NTuple processing — DATA ⚠ (WP is a HARD CUT here; default was Medium)
- `NTupleProcessingCode/DimuonDataAlgCoreT.c:578-590` `PassCuts_DataCore(bool requireTight)`:
  `&1`; `if(requireTight) &16 else &8`; `&32`; `&256`. Called `:673`.
- `:396` `tight_suffix = requireTight?"_tight":""`; `:675` `pair_pass_tight` tagged (`&16`) regardless.
- `DimuonDataAlgCoreT.h:340` `bool requireTight = false;` ← **the DATA WP default**.
- Driver knob (commented): `NTupleProcessingCode/run_pp_24.sh:21`.
- **Two routes to Tight (no re-skim either way):** (a) reprocess data with `requireTight=true`
  (regenerates `muon_pairs_*` trees, `_tight` suffix), OR (b) **preferred, no reprocess:** wire the
  dead RDF `isTight` (see §3) to `Filter("pair_pass_tight")` — the flag is already stored (`:675`).
- Legacy `original_no_template_class/DimuonDataAnalysisBaseClass.*` — same logic, inactive.

### 3. RDF hist-filling ✅ (route (b) is implemented; Tight is the live default)
- **DATA:** `RDFBasedHistFillingData.h` `bool isTight = true;` — **the live DATA WP default**, and
  it IS wired: `RDFBasedHistFillingPP::ApplyMuonWorkingPointFilter()` (`RDFBasedHistFillingPP.cxx`,
  ~`:451-487`) applies `Filter("pair_pass_tight")`. Route (b) of §2, no reprocessing.
  (This section previously said `Data.h:176 bool isTight=false;` "declared but UNUSED, no Filter",
  which had been stale since `tight_wp_default_change.md` S2.3; corrected 2026-08-25.)
- **WHERE it is applied matters (fixed 2026-08-25,
  `docs/tracking/mc_data_compr_signal_generic_split.md` D3):** the filter used to live inside
  `FillHistogramsCrossx` only, while the driver `RDFBasedHistFillingData::FillHistograms` books
  the GENERIC histograms first — so every generic / MC-data-comparison histogram was a **Medium**
  yield divided by **Tight** eps_trig and eps_reco, the mismatched-correction case §4 forbids.
  It is now applied once, above the generic booking, via a `wp_filter_applied` guard, and reaches
  both families; the crossx spectra are provably unchanged (Filter/Define commute, every
  efficiency column being a pure per-entry Define) and every generic histogram moved by the
  expected Tight/Medium factor 0.875-0.895.
- **MC (already both variants):** `RDFBasedHistFillingPythiaFullsim.cxx`, `...Overlay.cxx` (PbPb),
  `...PowhegFullsim.cxx`, `...PowhegFullsimSingleMuon.cxx` build both `_pass_medium` & `_pass_tight`
  hist variants — just select the tight output.

### 3b. Plot sets — WP config var (repo rule: every plot set exposes one, default TIGHT)
- **`mc_data_compr`** (`plotting_codes/mc_data_compr/{plot_mc_data_compr_signal,plot_mc_data_compr,plot_mc_data_pair_pt_in_eta}.cxx`)
  — WP var `McDataComprConfig::MuonWP muon_wp`, **default Tight**, set from the macro argument
  `"tight" | "medium"` (an unknown string throws from `ParseWP`). It switches the **DATA input
  file** to the `_medium_wp` crossx output, i.e. selection AND corrections together.
  It does **NOT** switch the MC: every MC histogram in this set is a TRUTH-quantity histogram,
  and a reconstruction working point does not exist for a truth pair.
  ⚠ The Medium data file has not been produced yet — make it with
  `RDFBasedHistFillingData::isTight = false`; until then `"medium"` throws an actionable error
  rather than silently falling back. (Added 2026-08-25.)
- **pp24 signal-region COUNTS**
  (`plotting_codes/single_b_analysis/plot_pp_counts_pair_pt_in_eta.cxx`)
  — WP var `CountsWP wp`, **default Tight**, third macro argument `"tight" | "medium"`
  (unknown string throws from `ParseCountsWP`). It switches the DATA input file to the
  `_medium_wp` crossx output, which for a COUNTS figure is the whole of the WP: the Medium
  selection changes which pairs exist, and the plot is an unweighted count of them.
  The info line on the canvas is built from `run_year` and the WP, so it cannot go stale
  against the file actually read. Same ⚠ as above: the Medium data file does not exist yet.
  (Added 2026-09-03, `docs/tracking/pp24_stats_and_powheg_fullsim_compr.md`.)
- **pp24 jet-triggered trigger-efficiency DATA check** (`docs/tracking/pp24_jettrig_mu4_dr_data_check.md`). One switch,
  **default Tight**, `WP=tight|medium` in `pipelines/pipeline_pp_jettrig_trig_eff.sh`. It reaches every site:
  - `RDFBasedHistFillingPP::isTight` with `jettrig_sample` (method 2; output `..._qeta_fid[_medium_wp].root`);
  - `FillPPJetTrigEffHists.cxx(bool use_tight_wp)`:
    - pair WP: `pair_pass_tight`, or every NTuple pair for Medium;
    - method-1 probe bit: 16 or 8;
    - inverse-weight fit: `PPDataFitFile("" | "_medium_wp")`;
    - output `jettrig_trig_eff_hists_{tight,medium}.root`;
  - `plot_jettrig_mu4_compare.cxx(bool)` and `plot_jettrig_dr_data_vs_mc.cxx(bool)`: the nominal fit / hist file, the
    MC Step-3 hists and the applied fits are all at that WP; plots go to `jettrig_check[_medium_wp]/`.
  The NTuple jet mode is WP-independent: Medium pairs, with the Tight flags stored. Medium nominal mu4 fits are on the
  coarse q·η list, so the Medium mu4 figure uses those ranges (`Mu4FineQEta::RangesOf`). (Added 2026-12-10.)

### 4. Reco-efficiency ⚠ (Tight input EXISTS; active placeholder built from MEDIUM)
- Active placeholder: `plotting_codes/reco_effcy/build_run2_reco_eff_placeholder.C:85` reads
  `EffFiles/MuonRecoEffcyRun2MC_medium.root` (Tight analog `MuonRecoEffcyRun2MC_tight.root` EXISTS but
  is not used); output keys/labels `:107,121-163` say "medium".
- Consumed in crossx: `RDFBasedHistFillingData.cxx:656` loads `run2_reco_eff_placeholder.root`;
  `:698-699,715` **hardcode medium keys** (`gr_reco_eff_medium_pp_*`, `tf1_reco_eff_medium_pbpb_*`).
  ⇒ **Tight default REQUIRES rebuilding the placeholder from `_tight.root` + switching these keys** —
  else a Tight-selected spectrum gets a mismatched Medium reco-eff correction.
- PbPb: `EfficiencyCorrs/NoOverlayMC.C/.h:126,720-726,870` (default MEDIUM).
- Reco-eff plotters have a `tight_WP` flag. **`PythiaFullsimRecoEffPlotter` DEFAULTS TIGHT**
  (`tight_WP_input = true`, base ctor + pp child ctor; driver `plot_reco_effcy_pythia_fullsim_pp24.cxx`
  takes that default) — the "default false=medium" claim here was STALE (corrected 2026-07-20).
  It also carries `is_test_sample` (default true = TEST; false = FULL production, reads the `_full`
  hist via `GetSampleSuffix()`). Powheg plotters: `PowhegFullsimRecoEffPlotter.cxx`,
  `PowhegFullsimDetRespPlotterSingleMuon.cxx` (verify their defaults if reused).
- `plot_single_muon_reco_effcy.cxx` — **now HAS a WP config var** (`useTight` arg, default TIGHT;
  `pass_tight`/`pass_medium`) plus an `is_test_sample` arg. (Was hardcoded Medium; fixed.)
- Legacy JPsi path: `EfficiencyCorrs/Bins.h:480-522` (`Reco_Medium/Tight_JPsi.root`; files absent).

### 5. Trigger-efficiency ⚠ (framework supports both, default MEDIUM; active pipeline = implicit medium)
- `EfficiencyCorrs/Bins.h:146-162` `enum QualityCut{MEDIUM=0,TIGHT=1}` + `PassQualityCut` (bit8/bit16)
  + labels; `:640` default `m_quality_cut = MEDIUM`; `:724-748` `"_Tight"` name suffix.
- `EfficiencyCorrs/TrigEff.C:96,282-286,541,548` (default MEDIUM); `TrigEffMu4NoL1.C:127,140,1017`
  (default MEDIUM, `l_qual=8`).
- `EfficiencyCorrs/TrigAndRecoEff.C:198-203` — **no direct Tight trigger-eff**; Tight = Medium ×
  (Tight/Medium ratio). ⇒ a genuine Tight default needs the Tight trig-eff derived/validated.
- Active PbPb pipeline `plotting_codes/trig_effcy/TrigEffPlotterPbPb.cxx:561` applies **no WP filter**
  (implicit medium via input trees); label hardcodes `"Medium #mu"`.

**MC-based trigger efficiency (2026-07-10, `mc_trigger_efficiency.md`):**
- `RDFBasedHistFilling/FillMCTrigEffHists.cxx` — `use_tight_wp` arg (default **TIGHT**); Medium
  outputs suffixed `_medium_wp`. Selection column `pass_tight`/`pass_medium` on the `_mc_trig` trees.
- `RDFBasedHistFilling/FitMCSinglesEffcy.cxx` — `use_tight_wp` arg (default **TIGHT**), matching
  input/output `_medium_wp` suffixes.
- `plotting_codes/trig_effcy/mc_based/plot_mc_trig_eff.cxx` — `use_tight_wp` arg (default **TIGHT**).
- All three MC-trig-eff files gained a `pp_full` sample (2026-07-20): pp24 FULL production, same
  WP semantics; intermediate hists/fits labelled `pp24_full`.

**MC trigger-efficiency CLOSURE (2026-08-13, `mc_trig_eff_closure.md`):**
- `RDFBasedHistFilling/FillMCTrigEffClosure.cxx` — `use_tight_wp` arg (default **TIGHT**). Drives
  BOTH the MC selection column (`pass_tight`/`pass_medium`) AND the working point of the DATA
  tag-and-probe eps^nc it is weighted by (`single_mu_effcy_pT_fit{_medium_wp}.root`) and of the
  Step-3 dR fits — the WP must never be mixed across the three (`mc_trigger_efficiency.md` §3.0(d)).
  Outputs suffixed `_medium_wp`.
- `plotting_codes/trig_effcy/mc_based/plot_pbpb_dr_fits_d18.cxx` (2026-11-23, Pb+Pb overlay FULL D18 dR fits) — `use_tight_wp` arg
  (default **TIGHT**); Medium lands in `mc_based_medium/{opposite_sign,same_sign}/` (DrCorrD18PlotBase); needs the Medium D18 fits
  (`fit_dr_corrections` / `merge_pbpb_dr_ctr_hists` / `FillPbPbMCTrigEffClosure` all take `use_tight_wp`; the driver runs Tight only).
  D20 (2026-11-24): `plot_pbpb_mc_trig_eff_closure_views.cxx` takes `use_tight_wp` (throws for Medium: no Medium Pb+Pb closure);
  `plot_pbpb_mc_trig_eff_closure.cxx` (vs centrality) is Tight-only WITHOUT a WP argument (pre-existing gap, to add with the Medium chain).
- `plotting_codes/trig_effcy/mc_based/plot_mc_trig_eff_closure.cxx` — `use_tight_wp` arg
  (default **TIGHT**); Medium lands in the `mc_based_medium/` plot tree via `DrCorrOutTag`.
- `pipelines/run_mc_trigeff_closure.sh` — `WPS` env var, default `"tight medium"` (both produced).
- `plotting_codes/trig_effcy/mc_based/plot_mc_trig_eff_closure_compr_3_vs_9_paireta.cxx` (2026-11-13, D47) — `use_tight_wp` arg
  (default **TIGHT**); Medium reads the `_medium_wp` closures and writes `compr_3_vs_9_paireta_bin/medium/`. The 9-eta
  crossx_hybrid series it needs is booked by FillMCTrigEffClosure for Tight only today (Medium: not available).

**Pythia-fullsim crossx (2026-07-20):** `plotting_codes/pythia_plotting_codes/plot_pythia_fullsim_kn_pt_crossx.cxx`
— **`g_use_tight_wp` config var, default TIGHT** (was HARD-CODED to `pair_pass_medium` in 4 places
while every other pp-fullsim stage used Tight; now `plot_pythia_fullsim_kn_pt_crossx(is_test_sample,
use_tight_wp)`). Its overlay twin `plot_pythia_fullsim_overlay_kn_pt_crossx.cxx` still hard-codes
Medium (PbPb overlay; out of scope for the pp work — flag for the overlay owner).

### 6. Plotting labels — cosmetic (must stay consistent; will go stale)
NOTE: `plot_pp_counts_pair_pt_in_eta.cxx` deliberately does NOT belong in this list — its info
line is CONSTRUCTED from `run_year` and the WP (§3b), which is the pattern the hard-coded labels
below should migrate to.
`plot_single_b_crossx_pp.cxx:28,33,45,50`; `plot_single_b_crossx_pbpb.cxx:14,30`;
`plot_single_muon_reco_effcy.cxx:169,229,317`; `plot_reco_distr_singleb_vs_op_pp24.C:16,88,89,120,121`;
`TrigEffPlotterPbPb.cxx:561`; `build_run2_reco_eff_placeholder.C:151,163`;
`dphi_plots/dphi_mc_data_compr_with_tight.c` (legacy dphi study).

### 7. Study macros (data area, not git-tracked)
- `dimuon_data/plots/template_fitting/d0_discrimination_20260706/code/d0_discrimination.C`,
  `dpop_distribution_20260706/code/dpop_dist.C` — `QBITS` (currently Medium; need a `useTight` config
  var, default Tight — per memory `feedback_plots_wp_config_var`).
- `bkg_mc_provenance_20260624/code/{bkg_mc_provenance.C,fill_weighted_fullsim.C}` — `useTight` already present.

### 8. WP-INDEPENDENT by construction — no config var, and none should be added
- `plotting_codes/single_b_analysis/plot_muon_truth_q_eta_spectrum.cxx` — the TRUTH single-muon
  q·η reference (`muon_gap_cuts/truth_q_eta/`). Its population is truth muons in the truth
  fiducial (`truth_pt > 4.5 && |truth_eta| < 2.4`) with **no reco match**, so there is no
  reconstruction quality to require. Adding a Tight/Medium config var here (the rule that governs
  every other plot set) would advertise a choice that does not exist. The neighbouring DATA figure
  `plot_muon_q_eta_spectrum.cxx` does carry the WP var (§6/§7 style) and is the WP-sensitive one.
  Consistent with the "truth acceptance is WP-independent" line of the blast radius below.

## Blast radius of a Medium↔Tight switch (see also `signal_selection_change_impact.md`)
That doc's "ntuple UNCHANGED" assumption is FALSE for the WP (WP is upstream for DATA). Net
result-affecting chain: DATA WP selection (§2/§3) → data crossx (pp + PbPb 23/24/25/26) → crossx / R_AA /
MC–data / stage plots; **reco-eff placeholder must be rebuilt from the Tight file (§4)** and
**trig-eff must be Tight (§5)** — both move the number (unlike a ΔR change where the placeholder
cancels). Truth acceptance is WP-independent (unchanged). Skim unchanged. MC RDF already has both.

---
*Referenced from the analysis roadmap/status for systematic-uncertainty evaluation. Keep in sync with
`docs/tracking/tight_wp_default_change.md` (the implementation) and memory
`feedback_plots_wp_config_var` (all plot sets must expose a Medium/Tight config var, default Tight).*
