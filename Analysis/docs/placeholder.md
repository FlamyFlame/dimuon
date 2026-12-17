# Placeholder registry

**Purpose.** Single list of every value/correction currently standing in as a
**placeholder** in the analysis, so none silently leaks into final results or the
internal note. Each entry says what is used now, what is actually needed, where it
lives in the code, and what must be disclosed in the note. The roadmap
(`docs/tracking/analysis_roadmap_2026_06.md`, §Q2 and §Q4) is the authoritative
status source; this file is the consolidated quick index.

A symlink to this file exists in the IntNote repo (`IntNotes/placeholder.md`) so
the note writer always has the disclosure list at hand.

Last updated: 2026-12-16 (STATUS notes on items 3, 7, 10, 12–15; new items 19–22; IntNote update `intnote_update_2026_12.md`); 2026-11-14 (items 7, 13, 14: Pb+Pb overlay FULL efficiencies exist, not propagated); 2026-11-13 (items 16-18: pp skim z-vertex, Pb+Pb pileup-survival N_events correction, event-selection note open items); 2026-10-29 (item 12: Pb+Pb-2024 overlay vertex-z reweight to Gaussian; item 11: Pb+Pb 2025 ZDC t^A > −4 ns, revisit after ZDC reprocessing). Previous: 2026-10-13 (item 6: Pb+Pb 2026 D8 + datasets chapter), 2026-09-18. (Item 3: pp ε_reco now contains the gap acceptance, R_AA mixed-fiducial;
item 7: the pp24 hybrid trigger weight. See `docs/tracking/intnote_trig_reco_eff_update_2026_09.md`
and `docs/tracking/pair_reco_eff_gap_acceptance.md` for the code evidence.)

---

## Summary table

| # | Placeholder | Scope | Used now | Needs | Code / data location | Roadmap |
|---|-------------|-------|----------|-------|----------------------|---------|
| 1 | **STATUS 2026-12-16 (note review):** `FCal_ET_Bins_PbPb2024` is byte-identical to the 2023 vector (`MuonPairPbPb.h:108-112`), so ALL Run-3 years are on the 2023 thresholds in effect. **Centrality classification** | PbPb 2024 (provisional own bins), 2025 (2023 thresholds) | 2024: `GetCentralityPbPb2024` with `FCal_ET_Bins_PbPb2024`; 2025: the 2023 Glauber FCal-ET thresholds. **The cross-year FCal scaling is documented but implemented in NO source file** (`grep fcal_scale` over `*.c *.C *.h *.cxx` returns nothing). | Official 2024/2025 Glauber centrality calibration | `MuonPairPbPb.h:147` (2024), `:150` (2025) | Q2.3, ledger step 6 |
| 2 | **⟨T_AA⟩ values** | PbPb 2024, 2025 | 2023 ⟨T_AA⟩ = {26.1428, 20.3241, 14.0502, 8.5074, 3.7733, 0.6716} mb⁻¹ | Official 2024/2025 ⟨T_AA⟩ + uncertainties + citable ref | `PbPbBaseClass.h` `make_crossx_factors_pbpb_2024/2025`; source `IntNotes/data/centrality/TaaValues2023.txt` | Q2.3 |
| 3 | **STATUS 2026-12-16 (note update, `intnote_update_2026_12.md`):** pp nominal = unsuffixed norw ε^{reco,SF_2024} (D11 numerator, fine pT + interp; NO η^pair reweighting, user 2026-12-16). Pb+Pb crossx applies the overlay 3+1D ε^{reco,SF_2024} per N_trk class (`s_pbpb_real_effs = true`); the Run 2 single-muon placeholder below is LEGACY only. Open: DD7 2+1D not in crossx, overlay reco-match deficit (no R_AA levels). Text below is history. **Reconstruction efficiency** — Run 2 single-muon ε_reco proxy (ε₁·ε₂), standing in for the proper 3D pair ε_reco(pair pT, pair η, dR). **pp24 IS NO LONGER A PLACEHOLDER (2026-08-18):** it uses the measured pp24-fullsim 3D pair efficiency (`pair_reco_eff_pp24_full.root`; since 2026-09-17 the gap cuts sit on the RECO leg only so ε_reco CONTAINS the gap acceptance, no ε_acc; since 2026-10-06 from ALL truth OS pairs: inclusive 0.5841 Tight / 0.6351 Medium) via `Utilities/PairRecoEffEvaluator.h`. **Since 2026-10-13 (a2121af) the pp crossx applies the 3D bin-by-bin ε^{reco,SF}_j in RECO (pair pT, η^pair, m_μμ)** (`pair_reco_eff_reco_binned_sf_pp24_full.root`, `docs/tracking/crossx_raa_reco_binned_propagation_20261013.md`) (numerator incl. out-of-T migration-in, D11). **Since 2026-11-24: fine pT axis + ln-pT interpolation, SF_2024 (working assumption), versions norw (unsuffixed, R_AA input, TEMPORARY) / rw_smooth / rw_interp — nominal will likely move to a reweighted version, pp and Pb+Pb together (USER); `docs/tracking/pp_crossx_propagation_202611.md`. Run 488239 included as is (temporary).** PbPb only — and because the PbPb proxy carries NO gap acceptance while pp now does, **R_AA is mixed-fiducial and must not be quoted** (`pair_reco_eff_gap_acceptance.md` R3). | PbPb (all yrs) | **Applied** in crossx as a correction STAGE (`_corr_unfolded_reco[_trig]` hists); **PbPb = colleague's EXACT Run 2 single-μ TF1 fits, BOTH WPs** (`MuonRecoEffcyRun2MC_{tight,medium}.root`, WP-matched key, nominal Tight; evaluated at exact pT); **pp is NOT a placeholder** (measured pp24-fullsim 3D pair eps_reco since 2026-08-18) | Full Pythia fullsim HIJING-overlay (r17662) + full pp24 fullsim → proper 3D pair ε_reco | `RDFBasedHistFilling{Data,PP,PbPb}` (`EvaluateSingleMuonRecoEffPlaceholder`, `CorrectionStages.h`); `EfficiencyCorrs/EffFiles/run2_reco_eff_placeholder.root` | Q4, ledger 12; tracking `reco_eff_placeholder_run2.md` |
| 4 | **σ_PbPb (total hadronic)** | PbPb (all yrs) | 7.8 b at 5.36 TeV — **unvalidated guess** | Citable 5.36 TeV reference | `PbPbBaseClass.h` (guess comment on 2023 helper) | Q2.2 |
| 5 | **Luminosity uncertainty** | all years | not set | Official per-year Run 3 lumi uncertainty | — (note systematics) | Q2.1 |
| 6 | **PbPb 2026 lumi + GRL** — registered 2026-09-10 (`IntNotes/data/luminosity/pbpb_2026/lumitable_pbpb_26_HLT_mu4.csv`, regenerated 2026-10-12 from the updated GRL `physics_HI2026_50ns_noIBL_updated.xml`, 33 runs, 2.40869 nb⁻¹; the full-GRL 2.62316 nb⁻¹ is superseded; `pbpb2026_analysis_support.md`). Runs 522384, 522408 were decided 2026-10-12 (D7, dropped). R_AA lumi = **2.35549 nb⁻¹** after D8 (2026-10-13): runs 522200, 522041 also dropped (shifted ZDC timing) — **TEMPORARY, pending finalization with collaborators**. `IntNotes/tex/datasets.tex` describes the 2026 sample, GRL, D7/D8 exclusions and L = 2.35549 nb⁻¹ (2026-10-13); the provisional D8 carries a \PHtext there (Pb+Pb 2026 GRL/exclusion paragraph). | PbPb 2026 | updated-GRL lumitable minus D8 (31 runs); bad-run list D7 + D8 in `PbPbBadRuns(26)`/`PbPbBadLBRanges(26)`; NTuples being rerun 2026-10-13 (`ntuple_rerun_pp24_pbpb2526_20261013.md`), turn-ons/crossx with the new inputs pending | collaborator confirmation of D8 | `IntNotes/data/luminosity/pbpb_2026/`, `PbPbSampledLumi.h`, `PbPbEventSelConfig.h` | Q2.1/Q2.5 |
| 7 | **STATUS 2026-12-16:** pp = ε1ε2ε_ΔR over 9–150 GeV, D11 dr_fit_cascade (both signs, 9 signed η^pair cells, D15 window fit set) — the region-B single value × SF1SF2 is OBSOLETE (closure comparison only). Pb+Pb = union with ε_ΔR^single and ε_ΔR^cross applied; crossx on disk = D29 fits (edge 1.0), D31 (edge 1.05) enters at the next refill. Text below is history. **dR trigger-correlation correction** — **pp24 IS NO LONGER A DUMMY (2026-08-18):** the pp24 2mu4 pair weight is a HYBRID (`Utilities/PairTrigEffCrossxEvaluator.h`, 2026-09-17, `pp24_trig_eff_hybrid_application.md`): below 74.24 GeV data ε₁ε₂ × MC ε_dR on 6 pair-pT bins × 9 signed η^pair cells (mode `nocorr_9eta` since 2026-11-15, `mu4_fine_q_eta_no_dr_scale.md` D50, code only, crossx not yet rerun; before: 3 |η^pair| groups, mode `nocorr`, until 2026-10-15 called `nocorr_etamerge` —, opposite sign, expo primary / polynomial primary in 3 named forward cells / interp fallback, no raw tier; inclusive OS 0.78 at dR→0), above 74.24 GeV the single-value MC pair efficiency (signal window) × SF₁SF₂; TEMPORARY: one refused cell served by the pT-merged cell (D1), SS pairs on OS numbers (D2); no closure yet on these inputs. **PbPb still applies the BARE union with NO ε_dR at all** (`RDFBasedHistFillingPbPb.cxx:1060`). UPDATE 2026-11-13: the full union ε_ΔR^single(ε1+ε2) − ε1ε2ε_ΔR^cross is now MEASURED and MC-closed on the FULL overlay per centrality (signal-region closure 0.998–1.002; `pbpb_overlay_full_efficiencies.md` R6) — not yet in the Pb+Pb crossx. | PbPb | dummy ε_dR ≡ 1; **and the former ΔR>0.05 SIGNAL cut was removed 2026-06-22 (interim nominal)** — both pending the MC-based dR trigger correction that decides whether any ΔR cut is needed | Fullsim overlay with trigger sim | crossx pipeline (dR corr = 1; no ΔR signal cut); `docs/tracking/remove_dr_cut_signal_selection.md` | Q4 |
| 8 | **Detector response / unfolding** | PbPb + pp | test-sample shapes | Full Pythia fullsim (pp24 + overlay) | unfolding inputs | Q4 |
| 9 | **Δp/p significance + template-fit purity** | PbPb + pp | **DEFERRED** (2026-06-22) — not built; fake-muon purity treated as ~flat (Run 2 dimuon note >98%) for the preliminary chain | **Future TODO needing MC:** signal/bkg Δp/p templates from fullsim + a π/K-enriched MC (Run 3 equivalent not yet identified). Build the fake fit (at RECO level — Δp/p is intrinsically reco) once that MC exists | (to be built) | Q4; tracking `low_mass_dimuon_template_fit.md` §3a |
| 10 | **STATUS 2026-12-16:** no longer omitted — SF_2024 (251211 release) applied to pp and Pb+Pb reco eff as an offline WORKING ASSUMPTION (no release covers pp-ref / HI runs; `pair_eta_w_shape_reco_eff_closure.md` F15); Run 3 HI MCP recommendation still needed. **MCP scale factors** | MC | omitted (pure MC-driven) | Run 3 HI MCP recommendation | — | Q2.7 |
| 11 | **Pb+Pb 2025 ZDC time cut (event-selection cut 2), loosened t^A lower edge** | PbPb 2025 | t^A > **−4 ns** (upper +1.5; t^C ±1.5; 2023/24/26 stay ±1.5) — user decision 2026-10-20 (was −0.6 ns from 2026-10-12). The off-centre t^A clusters (−1.4 ns shoulder, −3 ns blob) are mainly E^A ≈ 10 neutrons = side-A ZDC **high-gain** readout → suspected **HG/LG timing miscalibration**; mostly good events | **REVISIT after the Pb+Pb 2025 ZDC reprocessing**: restore the symmetric ±1.5 ns window if the reprocessed HG/LG times align, then rerun the 2025 chain (evsel → NTuples → trig-eff → crossx → R_AA) | `NTupleProcessingCode/PbPbEventSelConfig.h` `PbPbZdcTimeCut(25)`; `docs/data_analysis.md` cut 2; tracking `pbpb_zdc_time_cut2_window.md` | Q4 |
| 12 | **STATUS 2026-12-16 (datasets agent, from the overlay docs D7/D7b/D7c):** the vertex weight now assigns to the 5 z points the fractions of the selected Pb+Pb 2024 DATA z distribution (not a Gaussian f_z). Verify at the next item review. **Pb+Pb-2024 HIJING-overlay vertex-z mixture (production is UNIFORM over the 5 z points)** | PbPb 2024 overlay MC (reco eff, MC trig eff, det response — every overlay product) | The FULL Pythia+HIJING overlay production (Pb+Pb 2024 conditions; 4 beams × 6 pT-hat slices × 5 z × 4 b) generates EQUAL statistics at the 5 pinned vertices z = −71.2 / −28.5 / −4.8 / 18.9 / 61.6 mm (x = −0.7, y = −0.6 mm), instead of the Gaussian-appropriate split. Still in production (2026-10-29); only test configs on disk, no vertex weight in code | **Offline per-event vertex-z weight (user decision 2026-10-29)** restoring the Gaussian beam-spot shape N(μ = −4.8, σ = 47.4 mm): target fractions **f_z = 0.08 : 0.23 : 0.38 : 0.23 : 0.08** (the 5 z points are the 0.08/0.31/0.50/0.69/0.92 quantiles of that Gaussian). w_z = f_z / (N_z / N), N_z/N = the produced fraction at point z within each beam × slice × b group (= 0.4 / 1.15 / 1.9 / 1.15 / 0.4 if exactly equal); multiplies the AMI and isospin weights. Apply when the production finishes, before any overlay product is built from more than one z point | **IMPLEMENTED 2026-11-09 in the NTP config-set mode** (`PythiaAlgCoreT.c` InitInputFullsim, f renormalized over the z points present per group; stored as `ev_w_vtxz`, folded into `weight`); tracking `hijing_overlay_pbpb24_full_sample_ntp_qa.md`. Still a decision to revisit only if the beam-spot model changes | Q4 |
| 13 | **STATUS 2026-12-16: RESOLVED by D17 (2026-11-23)** — overlay reco eff on the pp fine low-pT axis + interpolation. **HIJING-overlay pair reco efficiency on the 8 COARSE pair-pT bins** (registered 2026-10-30; CONFIRMED 2026-11-13 on the partial FULL production: fine-axis 3D cells have N_eff 2–21 vs pp 249+ → coarse kept, user D12 of `pbpb_overlay_full_efficiencies.md`; REVISIT when the production is finished) | PbPb overlay MC (pair reco eff, bin migration) | The pp24 3D ε^reco(pT, η^pair, m) moved to the finer low-pT axis `ParamsSet::pair_pt_reco_effcy_bins` (15 bins: 9–12.79 and 12.79–18.18 GeV split ×4, 18.18–25.85 ×2) + linear interpolation in ln pT; the overlay (test sample, too few events) stays on `pair_pt_coarse_bins`, cell-wise (`PairRecoEffSample::pt_edges`) | **When the full HIJING-overlay production (~10 M events) is finished: move the overlay reco eff to the fine pT bins** — likely the SAME binning as pp for consistency, unless the low-pT statistics really suffer (user 2026-10-30) | `plotting_codes/reco_effcy/pair_reco_eff_sample_cfg.h` (`pt_edges`), `build_pp24_fullsim_pair_reco_eff_reco_binned.C` (`write_nodes`); tracking `pair_reco_eff_fine_low_pt_interp.md` D4 | Q4 |
| 14 | **STATUS 2026-12-16:** the Pb+Pb crossx applies the data joint monotonic fit fp_D_l8_w2_d03 since 2026-12-10; the choice among the candidate procedures (stitch B / isotonic / monotonic) and the MC adoption remain USER decisions (note \PHbox). **Pb+Pb mu4 single-muon efficiency still the pure FIT at low pT** (registered 2026-10-31; UPDATE 2026-11-13: pp moved to fit-only everywhere (D45), and the Pb+Pb procedure now exists on 0.1 q·η × centrality with the pp default form for data 23–26 + the FULL overlay MC — `pbpb_overlay_full_efficiencies.md`; the crossx still reads the OLD coarse Fermi+log data fits until the propagation step) | Pb+Pb data 23–26 (fermi+log turn-ons in the mu4 UNION crossx weight) + HIJING-overlay MC (ε_MC in the Step-3/4 inverse weights) | pp24 (data T&P ε^nc and MC ε_MC) now applies the INTERPOLATION of the fine-bin points below 6 GeV, blended (linear in ln pT) into the fit over 6–8 GeV (`Utilities/Mu4EffLowPtStitch.h`); Pb+Pb and the overlay keep the fit everywhere (the static flag in `RDFBasedHistFillingData.cxx` is set only by the pp loader; `FillMCTrigEffHists` stitches pp/pp_full only) | **Once (1) the pp trigger-efficiency procedure is finalized AND (2) the HIJING-overlay production is done (or half done): update the Pb+Pb trigger-efficiency procedure the same way** (user 2026-10-31) — rerun the Pb+Pb data fitters (they then also store their graphs), switch the Pb+Pb loader + overlay Step 3/4, refit, rerun Pb+Pb crossx | `RDFBasedHistFillingPbPb.cxx::OpenEffcyPtFitFile`, `FillMCTrigEffHists.cxx` (`mu4_stitch`); tracking `mu4_low_pt_interp_dr_fine_pt.md` D2 | Q4 |
| 15 | **STATUS 2026-12-16 (datasets agent, overlay doc D13):** overlay MC centrality now assigned from N_trk^{HItight} through the data N_trk–centrality relation (occupancy matching), not the FCal edges; still tied to the provisional data centrality (item 1). **Pb+Pb-2024-conditions HIJING-overlay MC centrality = 2023 FCal edges** (registered 2026-11-09, user) | Pythia fullsim HIJING overlay, Pb+Pb 2024 conditions (FULL production, NTP config-set mode) | `ev_centrality` / `avg_centrality` from FCal ΣE_T with `FCal_ET_Bins_PbPb2023` (`PythiaFullSimOverlayExtras.h` `Centrality2023`) | **Once we have centrality for 2024, the PbPb 2024 conditions Pythia Fullsim HIJING Overlay MC analysis should also be updated** (together with the 2024 data, item 1) | `NTupleProcessingCode/PythiaFullSimOverlayExtras.h`; tracking `hijing_overlay_pbpb24_full_sample_ntp_qa.md` | Q2.3 |
| 16 | **pp skim z-vertex requirement** (note `event_selection.tex` §skim) | pp24 + fullsim | skim applies nVtx≥2 and \|z_PV0\|<250 mm to pp too (`TrigRates.cxx:446`; effect 1.3e-6 of events) | intent (user 2026-11-13): NO z cut for pp; removal = pp24 re-skim + rerun of the pp chain — USER DECISION pending | `SkimCode/source/HFtrigValidation/src/TrigRates.cxx`, `run_24pp/TrigRates_CA.py:335` | Q4 |
| 17 | **Pb+Pb pileup-survival N_events correction: systematics + skim-level inefficiency** | Pb+Pb 23–26 | S_bin from the 5 cuts only (HLT_mu4 skim events); no systematic; skim-level cleaning/vertex loss not counted; trigger-independence of S assumed | cut-variation systematic; pre-skim event count; check S vs trigger; decide 0–10 % merged binning; crossx/R_AA not yet refilled with 1/S | `Utilities/PbPbPileupSurvival.h`, `PbPbBaseClass.h`, tracking `pbpb_pileup_survival_ctr_binned.md` | Q4 |
| 18 | **Event-selection section open items** | note | MBTS timing, barrel-calo-ET-vs-track pileup cut, per-cut Run 2 comparison, ⟨μ⟩ of pp24, Run 3 pileup-cut validation in MC, 2026 preamp turnover not re-derived | see `\PHtext` in `IntNotes/tex/event_selection.tex` | note | Q4 |
| 19 | **Overlay results from the pre-rerun 7.07 M subset** (2026-12-16) | Pb+Pb overlay products (trig ε_ΔR, reco eff) | products of the subset before the re-merged frozen record (no b > 12 fm) | rerun on the 10.41 M frozen record, config b0to12p (`hijing_overlay_full_rerun_20261215.md`), then Pb+Pb crossx refill | overlay MC dirs | Q4 |
| 20 | **Pb+Pb 2023/2025/2026 corrected with the 2024-conditions overlay** (2026-12-16) | Pb+Pb 23, 25, 26 | 2024-conditions overlay efficiencies for every year | decide per-year treatment (note `datasets.tex` \PHtext) | — | Q4 |
| 21 | **pp crossx predates the post-488239 data mu4 refit (2026-12-11)** (2026-12-16; the 2026-12-10 fill already reads the 12-01 extended-sample (803336–803342) ε_ΔR + reco products) | pp24 | crossx fill 2026-12-10 | refill at the pp trigger freeze | `pp_crossx_propagation_202611.md` | Q4 |
| 22 | **Muon-WP (Medium) variation not propagated; Pb+Pb-only γγ→μμ veto effect not quantified** (2026-12-16) | pp + Pb+Pb | Tight only | Medium sensitivity (Option A) + veto-effect study | note `muon_pair_selection.tex` | Q4 |
| 23 | **Pb+Pb MC trigger closure does not follow the APPLIED ε_ΔR routing** (found by note review 2026-12-17) | Pb+Pb overlay trigger closure | `FillPbPbMCTrigEffClosure.cxx` optB_nom = D20 per-step rules (neighbour MEAN backup only, edge class → ε_ΔR^cross = 1); crossx `PbPbPairTrigEffCrossxEvaluator.h:131-132` = joint S3+S4 rejection + single-neighbour backup ; ALSO the closure applies NO ε_ΔR in the 52.2–74.2 GeV barrel cell, which the crossx serves with the 0–80 % fit (`OSCellCorrected` ib==6 && iz==1) → quoted closures 1.0045–1.0083 (R17) do not test the applied procedure | redo the closure with the crossx evaluator routing (cf. pp rule feedback_closure_follows_applied_procedure) on the refreshed overlay | `RDFBasedHistFilling/FillPbPbMCTrigEffClosure.cxx`; `pbpb_overlay_full_efficiencies.md` R17 | Q4 |

---

## Detail on the two primary placeholders (2024 / 2025)

### 1–2. Centrality & ⟨T_AA⟩ for PbPb 2024 and 2025

Official Glauber centrality calibrations and ⟨T_AA⟩ for 2024 and 2025 **do not
exist yet**. Until they do:

- **Centrality:** **2024** events are classified with their own provisional
  `FCal_ET_Bins_PbPb2024` via `MuonPairPbPb::GetCentralityPbPb2024`
  (`MuonPairPbPb.h:147`); **2025** events fall back to the **2023** Glauber FCal-ET
  thresholds via `GetCentralityPbPb2023` (`:150`, *"use pbpb2023 thresholds until
  pbpb2025 are derived"*). **The per-year FCal cross-year scale factors
  (`fcal_scale_pbpb_20YY.root`) are documented in several docs but appear in NO
  source file** — `grep fcal_scale` over `*.c *.C *.h *.cxx` returns nothing, so no
  cross-year FCal rescaling is actually applied. Corrected 2026-08-24 against the
  code; the previous text claimed 2023 thresholds for both years and a scaling that
  is not implemented.
- **⟨T_AA⟩:** the crossx normalization for 2024, 2025 and 2026
  (`make_crossx_factors_pbpb_2024/2025/2026` in `PbPbBaseClass.h`) uses the **2023**
  ⟨T_AA⟩ array as a placeholder; only the per-year luminosity is year-specific
  (2024 = 0.85112 [GRL ≥489703, corrected 2026-06-19], 2025 = 2.59933,
  2026 = 2.35549 nb⁻¹ [updated-GRL `physics_HI2026_50ns_noIBL_updated.xml` lumitable 2.40869 minus the D8 runs 522200/522041, 2026-10-13; was 2.62316 full GRL]).
  Source values: `IntNotes/data/centrality/TaaValues2023.txt`.

**2026 FCal→centrality (registered 2026-09-10):** the user decided that Pb+Pb 2026 uses the
**PbPb2023 FCal-E_T thresholds**, exactly as 2024 and 2025 do. This is a registered interim
choice, not an unreviewed placeholder — but it is still interim, and must be revisited if an
official 2026 Glauber calibration appears. (`FCal_ET_Bins_PbPb2024` is byte-identical to the
2023 vector, so all four Run-3 years are on the same calibration.)

**Affects:** centrality binning, cross-section normalization, and R_AA for 2024,
2025 and 2026. **Note disclosure (required):** state explicitly that 2024/2025/2026
centrality and ⟨T_AA⟩ are 2023 placeholders pending official calibrations.

### 3. Reconstruction efficiency

**pp24 IS NO LONGER A PLACEHOLDER (2026-08-18).** The pp cross-section applies the measured
**3D pair** efficiency ε_reco(pair pT, pair η, dR) from the pp24-condition Pythia8 fullsim FULL
production: 8 × 9 × 4 = 288 cells, built by
`plotting_codes/reco_effcy/build_pp24_fullsim_pair_reco_eff.C` into
`~/usatlasdata/pythia_fullsim_full_sample/reco_eff/pair_reco_eff_pp24_full.root` and read at fill time by
`Utilities/PairRecoEffEvaluator.h` (`RDFBasedHistFillingPP.cxx:396-399`). Inclusive value
(pre-2026-09-17, fiducial definition, 2026-09-10 product) **0.7157 Tight / 0.7780 Medium**;
new definition (2026-09-17) **0.5850 Tight / 0.6360 Medium** (single-b pairs); since 2026-10-06
measured on ALL truth opposite-sign pairs of the truth signal region (origin-independence test,
`docs/tracking/pair_reco_eff_origin_test_and_views.md`) — **0.5841 Tight / 0.6351 Medium**. **Since 2026-09-17 the
detector-gap cuts sit on the reco numerator ONLY** — the truth denominator carries the signal
cuts alone — so ε_reco INCLUDES the gap acceptance and there is NO separate ε_acc
(`docs/tracking/pair_reco_eff_gap_acceptance.md`; current inclusive values in its Progress Log).
Figures: `<sample>/plots/pp24_reco_effcy_plots/{tight,medium}/applied/`; the pre-change set is
kept in `.../before_gap_acceptance/`.

**Pb+Pb IS STILL A PLACEHOLDER.** The proper Run 3 correction is the same 3D pair efficiency from
the Pythia+HIJING overlay, but only a small TEST overlay production exists, so Pb+Pb instead uses
a Run 2 **single-muon** product proxy ε_reco(p_a)·ε_reco(p_b), with **no dR dependence at all**:

- the colleague's **exact Run 2 fits** from the Run 2 dimuon analysis (ATL-COM-PHYS-2021-1094) —
  `EfficiencyCorrs/EffFiles/MuonRecoEffcyRun2MC_{tight,medium}.root`, logistic TF1
  `tf1_eff_fit_cent{C}_eta{E}`, single-muon ε_reco(pT, q·η) per centrality (0–10…60–80%), HIJING
  overlay 5.02 TeV. **BOTH working points are built and the consumer picks the WP-matched key**
  (`RDFBasedHistFillingData.cxx:813`); the muon pT is clamped to [4, 19] GeV at the point of use.
- Written into `EfficiencyCorrs/EffFiles/run2_reco_eff_placeholder.root` by
  `plotting_codes/reco_effcy/build_run2_reco_eff_placeholder.C` (63 TF1s per WP).
  `EvaluateSingleMuonRecoEffPlaceholder` loads them and dispatches by centrality; applied in
  `RDFBasedHistFillingPbPb.cxx:1062-1075` as ε₁·ε₂, floored at 0.05 before inversion.
- The pp TGraphs in the same file (HF R_AA note HION-2019-58 Fig. 31, Medium) are reached only
  through the centrality < 0 sentinel, which the Pb+Pb path never takes; they are effectively
  dead now that pp has its own measured map.

**Why this placeholder is poor (must be replaced):** (1) Run 3 muon reco is
expected considerably better than Run 2 (New Small Wheel + other Run 3 muon
upgrades). (2) ε₁·ε₂ does **not** factorize for our signal — the two muons are
nearby, so pair reconstruction is correlated; the proper correction is the 3D
pair ε_reco(pair pT, pair η, dR). For 2024/2025 the eventual overlay ε_reco also
inherits the 2023 centrality placeholder (item 1).

**Nominal-result note (updated 2026-06-16):** the reco placeholder is **now in
the nominal** — `w_reco` is folded into the nominal corrected weight
(`weight_for_RAA_trig_corr` = `weight_for_RAA·w_reco·w_trig`;
`crossx_weight_trig_corr` = `crossx_weight·w_reco·w_trig`), so all standard
crossx histograms and the R_AA 3D input (`h3d_op_crossx_..._vs_centr...`) are
reco+trig corrected (== the validated `_corr_unfolded_reco_trig` stage). Nominal
crossx plots reran (pp24, pbpb_23_24_25_combined). **R_AA (task_06 DONE
2026-06-16):** `RAA_plotting.cxx` modernized to read the RDF crossx outputs
(combined PbPb 23+24+25+26 vs pp24), with SS signal-region histos added to the RDF
(`h3d_ss_...`, `h2d_ss_...`) so R_AA does the OS−SS combinatorial subtraction;
reco-corrected R_AA plots (vs pair pT/η/centrality) in
`dimuon_data/plots/single_b_analysis/RAA/`. See `docs/tracking/raa_from_rdf_crossx.md`.
**Still placeholder/preliminary** — do not quote as final; pre-reco trig-only
nominal preserved in `dimuon_data/crossx_hist_backup_20260616_pre_reco_nominal/`.

> **Year-combination normalization (RESOLVED 2026-06-16):** combined-year Pb+Pb
> results now use the **luminosity-weighted average** `Σ(L_y·h_y)/ΣL_y` (HF R_AA
> note HION-2019-58 §4.1 Eq.3), via single-source `Utilities/PbPbSampledLumi.h`,
> in the crossx combined plotter, R_AA, and the stage plotter. R_AA absolute
> scale is now physical (~0.1–0.9). Still preliminary due to the 2023 ⟨T_AA⟩
> placeholder (items 1–2) and σ_PbPb guess (item 4).

**Needs:** full Pythia fullsim HIJING-overlay (r17662) + full pp24 fullsim →
proper 3D pair ε_reco. **Note disclosure:** quote reco-eff and any
efficiency-derived result as placeholder/preliminary.

---

For items 4–12 see roadmap §Q2 / §Q4 for the dummy strategy and current status.
