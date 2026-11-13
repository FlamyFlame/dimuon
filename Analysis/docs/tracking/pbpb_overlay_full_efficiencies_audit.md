# Readiness audit of the Pb+Pb-MC chain for the FULL overlay sample (2026-11-12) — verbatim subagent records

Companion of `pbpb_overlay_full_efficiencies.md` (step 1). Two INDEPENDENT read-only audits (A: producer-side by area, B: consumer-backward); the cross-checked, consolidated table and the fix status live in the main doc (§Results R1). Line numbers refer to the code state of 2026-11-12 ~16:00 (before the step-2 fixes).

---

## _sub_audit_A — Pb+Pb-MC (HIJING overlay FULL = production) readiness audit (READ-ONLY)
Started 2026-11-12. Requirements R1 (pointers/I-O separation), R2 (0-5% only), R3 (weights), R4 (other test-only).
Format: file:line | now | why (R#) | severity | minimal fix.

### Plan
1. FullSimSampleType.h + fullsim_sample_layout.sh (shell twin)
2. NTP: PythiaAlgCoreT, PythiaFullSimOverlayExtras, run/submit/hadd scripts
3. RDF overlay hist filling
4. MC trig eff (Fill*, Fit*, plotting mc_based, pipelines)
5. Reco eff, migration, det response
6. Template fit readers, crossx readers
7. pipeline_pythia_fullsim_overlay.sh

### Findings
#### Area 1: FullSimSampleType.h + shell twin (checked)
- OK: FullSimSampleInputDir (hijing: FULL=..._full_sample/, TEST 24/23 dirs distinct), FullSimSampleUsesFourBeams (FULL overlay->4 beams),
  FullSimSampleEvgen (FULL overlay->nPDF e8599; TEST24->e8613; TEST23->nPDF), FullSimOverlayProductLabel (_full suffix),
  FullSimOverlayNtpFile (+_cfgset_b0to12), FullSimOverlayProductionConfigSet="b0to12", year-23+FULL throws. Shell twin
  pipelines/fullsim_sample_layout.sh: keys overlay/overlay_test mirror C++ (dirs, labels, ntp stem, set suffix). OK.
- A1.1 FullSimSampleType.h:329-333 FullSimSamplePlotDir(hijing,24) returns "hijing_overlay_pbpb24" for BOTH FULL and TEST24 (no _full). Only
  caller: PythiaFullsimRecoEffPlotter.cxx:690. R1 — if that plot dir is not under the per-sample dir, FULL and TEST24 plots collide. Severity
  depends on caller (see Area 5). Fix: give it is_test_sample and use FullSimOverlayProductLabel.
- A1.2 fullsim_sample_layout.sh:89-95 fullsim_overlay_ntp_set_suffix overlay does not check OVERLAY_YEAR (others do). COSMETIC.
- A1.3 FullSimSampleType.h:207-211 FullSimOverlayConfigTag: test-only single config per year (documented test-only). OK as legacy.

#### Area 2: NTP (PythiaAlgCoreT, overlay Extras, run/submit/hadd)
WEIGHT COMPOSITION (PythiaAlgCoreT.c:1268,1313; PythiaFullSimExtras.c:434,533,781): pair.weight = pair.crossx = muon.ev_weight =
  fullsim_weight_factor = sigma*genFiltEff[nb] (ami_info_nPDF, e8599) * r_iso(4:6:6:9/25) / N_proc(beam,slice summed over ALL configs of the set)
  * w_z, with w_z = (f_z/sum f over z present in b-group g) / (N_z / N_g) per (beam, slice, b) (PythiaAlgCoreT.c:806-816).
  => per (beam,slice), the b intervals enter with their EVENT-COUNT fraction N_g/N (sum_g sum_ev w = N), NOT uniform 1/3 (D1).
  ev_w_vtxz also stored separately on muons/event_tree (diagnostic; weight already includes it -> consumers must NOT multiply again).
- A2.1 PythiaAlgCoreT.c:1313 (+806-816) b-interval weight = event-count mix, not D1 uniform 1/3 per b normalized per (beam,slice,b). R3.
  BLOCKING (D1 user 2026-11-12; partially farmed b interval is under-weighted, b-mix differs per (beam,slice) -> centrality-mix/occupancy
  differs slice-by-slice). Fix: w = sigma*eps*r_iso * (1/n_b_present) / N(beam,slice,b) * w_z  (N per b group; w_z already normalized within g).
  Also update hadd header comment (hadd_...sh:148-149) and run script comment (run_..._full_sample.sh:11), PythiaAlgCoreT.h:364.
  Decide/record: if a whole b interval is absent for one (beam,slice) -> 1/2 renormalization silently changes b-mix for that slice: should throw
  in production (allow_missing_slices=false).
- A2.2 PythiaAlgCoreT.c:768-783 a missing pn/np/nn beam for a slice is SKIPPED with only "no input (skip)" even with allow_missing_slices=false
  (only pp beam is required). With 4 beams in FULL this silently drops a beam (isospin mixture wrong, slice-dependent). R3/R4 BLOCKING.
  Fix: when UseFourIsospinBeams() && !allow_missing_slices, throw for any beam. (Inherited open item of pbpb_overlay_full_efficiencies.md Context.)
  Also the hadd preflight (hadd_...sh:193-197) checks only the allow_missing_slices stamp -> does not catch this.
- A2.3 Process conflict: run_..._full_sample.sh:52 ALLOW_MISSING_SLICES default false (open item (2) of D39 FIXED), but tracking doc §3a says
  allow_missing_slices=true is REQUIRED while the production is partial, and hadd_...sh:193-197 refuses those unless ALLOW_QA_MERGE=1.
  NEEDED: decide production rule for a partial production (e.g. run with true + ALLOW_QA_MERGE=1 and stamp the product as partial),
  otherwise any FULL run on today's farm either throws or produces a hadd-refused file.
- A2.4 PythiaFullSimOverlayExtras.h:31-36,98,115 centrality in cfgset (FULL) mode = GetCentralityPbPb2023 (2023 FCal edges) — placeholder for 2024
  (data 2024 uses GetCentralityPbPb2024, MuonPairPbPb.h:173). R4 NEEDED (documented placeholder, docs/placeholder.md); MC-vs-data centrality
  definitions differ -> must be flagged in every centrality-binned efficiency. Fix later: 2024 MC-calibrated edges.
  TEST samples keep the NTUP 'centrality' branch (line 115) -> TEST vs FULL centrality definitions differ (OK for legacy, note).
- A2.5 PythiaFullSimOverlayExtras.h:139 pair.year = 24 hard-coded also for the pbpb23 TEST sample. COSMETIC unless a consumer keys on `year`
  (check Area 3).
- A2.6 submit_..._condor.sh:101 default JOBS includes all 5 production modes on b0to12 + pair:b12p QA. OK. request_memory 6GB; one job per kin
  (6 per mode). OK. hadd script: requires all 6 slices, stamps checked, backups. OK.
- OK: InitInputFullsim cfgset guard (hijing, !isTestSample, year 24) PythiaAlgCoreT.c:622; merging-record part/entry cross-check; AMI
  e-tag/DSID guard (default expected_ami_dsids = nPDF list, run script line 45); N_proc normalization; read-error fatal; output suffix
  _cfgset_<set>_kin<k>[_mupt4]; output dir = FULL input dir (distinct from TEST). mupt4 4.0 GeV allowed only for mc_trig single-muon mode.
- A2.7 NTupleProcessingCode/run_pythia_fullsim_overlay*.sh (test-only scripts: overlay, mc_trig, single_muon, single_muon_mc_trig,
  reco_seeded, condor): all isTestSample=true + expected_ami_dsids pp-beam list -> legacy, OK. run_pythia_fullsim_overlay.sub:49-52
  "TEMPORARY queue 1" note (test-only; FULL uses the separate submit script) COSMETIC.

#### Area 3: RDF hist filling (RDFBasedHistFillingPythiaFullsimOverlay.cxx)
- OK: is_test_sample default false (line 24); input/output = FULL dir + _cfgset_b0to12 (lines 39-51) -> distinct from TEST; weight spec "" -> `weight`
  column (full NTP weight incl. w_z); centrality loop over ALL PbPbBaseClass "default" bins {0,5,10,20,30,50,80} (lines 68-117, 122-191); avg_centrality
  from muon ev_centrality (Centrality2023 in FULL; -1 beyond 85% excluded).
- A3.1 RDFBasedHistFillingPythiaFullsimOverlay.cxx:16 RunYear() = 24 hard-coded -> PbPbBaseClass sets crossx_factors for 2024 data (unused for MC
  efficiencies). For overlay_pbpb_year=23 TEST: wrong year but only crossx factors (unused). COSMETIC.
- A3.2 inherits the weight issue A2.1 (b-interval mix) — no extra weight factor applied downstream (correct: weight already includes w_z;
  nobody should multiply ev_w_vtxz again).

#### Area 7 (early): pipelines/pipeline_pythia_fullsim_overlay.sh
- OK: mode hijing = FULL (IS_FULL, ntp label/set suffix via shell twin), hijing_test = legacy (OVERLAY_YEAR); RDF + plotter get is_test_sample/overlay_pbpb_year.
- A7.1 pipeline_pythia_fullsim_overlay.sh:304,331 FULL Stage 1/2 submit+hadd ONLY "pair:b0to12"; the other production NTP modes (single_muon,
  mc_trig_single_muon_mupt4, mc_trig_pair, reco_seeded) are not run/merged by any pipeline (only by hand via submit script default list + hadd).
  NEEDED (production completeness; hadd per mode).
- A7.2 :304 forces ALLOW_MISSING_SLICES=false -> on the partial farm the jobs throw if a pp-beam slice is unfarmed (OK, intended) but silently
  skip missing pn/np/nn (A2.2). See A2.3 for the partial-production policy conflict.
- A7.3 :31-32 TODO D39a comment: reco-eff builders take one ctr_bin per call (see Area 5). :271-275 dry-run claims a TEST_DIR but Stage 3 writes the real
  path (pre-existing) COSMETIC.

#### Area 4: MC trig eff — dr_correction_sample_cfg.h
- OK: keys overlay (FULL; dir full_sample, label hijing_overlay_pbpb24_full, plot leaf pbpb24_full) / overlay_test (legacy); DrCorrIsOverlay;
  is_full_sample = !is_test (plateau guard enforced for FULL); DrCorrDataRefDir -> pbpb_2024 for FULL. Product files carry label+ctr suffix.
- A4.1 dr_correction_sample_cfg.h:49,147 ctr_bin default 0 (= 0-5 %, "the nominal (doc D2)"), :191 ctr_file_suffix "" for bin 0 (0-5 % product
  names are the UNSUFFIXED names). R2 NEEDED: every caller that does not pass ctr_bin gets 0-5 % only; for FULL the unsuffixed name reads as
  "inclusive" but is 0-5 %. Fix: for key overlay (FULL) always suffix (ctr_file_suffix = cb.tag) and require explicit ctr_bin (or loop in drivers);
  keep ""-for-bin-0 only for overlay_test (byte-identical legacy). Also :182-186 TODO D39a.
- A4.2 no "all-centrality inclusive" (0-80 %) bin exists in GetDrCorrCtrBin (only PbPbBaseClass bins). Fine for R2 if every bin is run; note.
- A4.3 Utilities/PairTrigEffEvaluator.h:187 PairTrigEff::FileName(sample_dir, mc_label, wp) has NO ctr token; FillMCTrigEffPairEff.cxx:99 and
  FillMCTrigEffClosure.cxx:270 are pp-ONLY (throw for overlay). So: Pb+Pb pair-eff / MC closure (Obj step 3: closure of eps1+eps2-eps1eps2eps_dR)
  DOES NOT EXIST. NEEDED (new feature; when added, file name must carry ctr token).

#### Area 4b: FillMCTrigEffHists.cxx / FitMCSinglesEffcy.cxx
- OK: GetSampleConfig (FillMCTrigEffHists.cxx:214-224) overlay FULL reads FullSimOverlayNtpFile(_mc_trig, cfgset) pairs + _mupt4 singles (4 GeV Step 1,
  Mu4FineQEta.h:454-457 MCStep1MinPt("overlay")=4.0); overlay_test reads legacy 4.5 GeV files. Weights: singles `ev_weight`, pairs `weight` everywhere
  (num/denom/numraw/stats; inverse weights weight*sf/(eps1 eps2)) -> full NTP weight (incl. w_z) used. Overlay trigger cond = both legs mu4 (cross term).
  Truth-seeded Pythia muons only (NTP). Plateau guard for FULL (is_full_sample).
- A4.4 FillMCTrigEffHists.cxx:660 ctr_bin default 0; :859-877 overlay selection = ONE centrality bin (ev_centrality / avg_centrality in [lo,hi)), comments
  "0-5% nominal, doc D2"; :1324,:1493 step3 / kn-stats same. FitMCSinglesEffcy.cxx:209 ctr_bin default 0. R2 NEEDED: production = loop over all 6 bins
  (driver) — no driver loops today (A4.8).
- A4.5 FillMCTrigEffHists.cxx:235-242 + :166-176 corrected-MC study data ref = Pb+Pb data "_ctr<lo>_<hi>" of the bin (OK, follows ctr_bin), BUT
  corrected_mc for FULL overlay: MCStep1MinPt -> 4.5 GeV and cfg.singles_file = "" for FULL (:222) -> throws ":has no 4.5 GeV single-muon MC-trigger
  input" (inherited open item 3). NEEDED (loud failure, not silent). Fix: add 4.5 GeV single_muon mc_trig NTP mode for FULL, or port study to 4 GeV.
- A4.6 Mu4FineQEta.h:461-464 UsedForMC = pp_full Tight only -> overlay FULL Step 1 is COARSE q*eta, fitted with fermi_plus_log
  (FitMCSinglesEffcy.cxx:226-229), Step-3 forward veto = generic round-7 "(pT>7 || q*eta>-2)" (FillMCTrigEffHists.cxx:820-825) which was derived on
  the pp r16578 trigger config, not on the overlay. Data ref fit = pbpb_2024/trg_effcy_pT_fitting_to_fermi_plus_log (coarse). R4 NEEDED (tracking doc
  Obj 2 requires 0.1 q*eta + pp forms ranked on Pb+Pb; also the veto's relevance to the FULL overlay must be re-derived — D28-style per-0.1-bin
  exclusions for overlay).
- A4.7 FillMCTrigEffHists.cxx Medium WP for overlay FULL: Step 1 from 4 GeV for both WPs (MCStep1MinPt ignores WP) — needs pass_medium in the _mupt4
  file (inherited open item 5: "overlay Medium Step 1 also from 4 GeV" — consistent with pp_full; fine if NTP mode writes medium flags). OK-ish, verify at run.

#### Area 4c: plotting_codes/trig_effcy/mc_based + pipelines
- A4.8 Centrality NOT plumbed (R2 NEEDED — Step-3 dR fits per centrality impossible):
  fit_dr_corrections.cxx:363,370 (GetDrCorrSample(sample,wp,year) -> ctr_bin 0), fit_dr_corrections_all :1510;
  plot_dr_correction_fits.cxx:293,315,1399; combine_dr_correction_fits.cxx:166,176; plot_mc_singles_2d_effcy.cxx:154,164;
  write_mc_pair_statistics_tables.cxx:129,133; write_mc_pair_statistics_tables_projected.cxx:123; plot_mc_trig_eff_corrected.cxx:376 (+ :399
  hard-coded c.ctr = "_ctr0_5"). Only FillMCTrigEffHists / FitMCSinglesEffcy / plot_mc_trig_eff take ctr_bin.
  Drivers: pipelines/run_mc_trigeff_round7.sh:49 CTR_BIN default 0, one bin per invocation, :197-199 skips 2D maps + stat tables for CTR_BIN!=0;
  run_dr_correction_fits.sh:97 TODO, no CTR_BIN at all (fits/plots of bins !=0 impossible); run_mc_trigeff_corrected.sh no CTR_BIN.
  Fix: add ctr_bin arg to these macros (pass into GetDrCorrSample), loop CTR_BIN over PbPbBaseClass bins in the drivers; drop hard-coded _ctr0_5.
- A4.9 pipelines/run_mc_trigeff_corrected.sh:55 SAMPLES default "pp_full overlay" -> overlay FULL throws (A4.5). COSMETIC/NEEDED (loud).
- A4.10 plot_mc_trig_eff.cxx:20,425-431, FillMCTrigEffHists.cxx:28,149,159,167, Utilities/SingleMuEffEvaluator.h:83: comments/texts "0-5% (D2)" and
  "overlay pair sample (0-5% only) is ~4x thinner" -> step2_coarse=true for overlay (plot_mc_trig_eff.cxx:436) is a test-stat choice; re-evaluate for FULL. COSMETIC.
- A4.11 plot_mc_trig_eff.cxx:463 noovl comparison pinned to overlay_test 23 (explicitly legacy; correct). OK.
- OK: pipeline_pbpb_trig_eff.sh = data only (no overlay read). Pb+Pb crossx (RDFBasedHistFillingPbPb.cxx:7-40,1013,1103) reads the pp-anchored reco
  placeholder (pp full-sample dir) and data trig eff -> no overlay MC product consumed (consistent with "not propagated").

#### Evidence: farm composition (merging-record.txt, 2026-11-12, datasets per (beam, slice, b) in set b0to12)
  np pTH14_24: b0_5=1, b5_9=0 (!), b9_12=2;  pp pTH125_300: b0_5=0 (!), b5_9=1, b9_12=2; every other (beam,slice) has all 3 b intervals
  (1-4 datasets each). Every (beam, slice) has >=1 dataset -> no beam currently skipped, but TWO (beam, slice) lack a whole b interval.
  => With today's code (A2.1) these two slices enter with a b-mix of only two intervals by event count -> centrality composition of
  that (beam,slice) wrong; with D1 uniform-1/3 it must THROW (or renormalize 1/2 knowingly). BLOCKING for production on the current farm.

#### Area 5: reco eff / bin migration / det response
- OK: pair_reco_eff_sample_cfg.h:98-170 GetPairRecoEffSample: "overlay" = FULL (dir full_sample, ntup/hist _cfgset_b0to12, label
  hijing_overlay_pbpb24_full + ctr tag ALWAYS in names incl. 0-5 %), "overlay_test" legacy; products in <sample>/reco_eff, plots <sample>/plots ->
  distinct. Wrappers build_overlay_fullsim_pair_reco_eff.C:19, fill_overlay_fullsim_pair_bin_migration.C:21, build_..._reco_binned.C:20,
  plot_*overlay*.cxx: overlay_test_sample default false (FULL). bin migration fill weighted with `weight` (fill_pp24_fullsim_pair_bin_migration.C:
  181-202) and avg_centrality filter (:117-121). Truth-binned/reco-binned builders read the RDF _ctr legs (weighted). PythiaFullsimRecoEffPlotter
  overlay class: is_test_sample=false for hijing (:671), loops ALL ctr bins (:679-681), inputs with _cfgset token (:694-700); plots go to
  <sample dir>/plots/<prefix>_* -> FULL/TEST distinct by directory (so A1.1 FullSimSamplePlotDir no-collision -> COSMETIC).
  plot_single_muon_reco_effcy.cxx: mode overlay=FULL single_muon cfgset file, ev_weight, all ctr bins + inclusive. OK.
- A5.1 R2 NEEDED: all overlay reco-eff entry points take ONE ctr_bin (default 0 = 0-5 %): build_overlay_fullsim_pair_reco_eff.C:19,
  plot_overlay_fullsim_pair_reco_eff.cxx:18, fill_overlay_fullsim_pair_bin_migration.C:21, plot_overlay_fullsim_pair_bin_migration.cxx:19,
  build_overlay_fullsim_pair_reco_eff_reco_binned.C:20, plot_overlay_fullsim_pair_reco_eff_reco_binned.cxx:18; pair_reco_eff_sample_cfg.h:24 TODO.
  No driver loops the 6 bins (pipeline_pythia_fullsim_overlay.sh runs only the RDF + PythiaFullsimRecoEffPlotter). Fix: driver loop over
  PbPbBaseClass bins (each bin writes its own _ctr file -> no clobber).
- A5.2 pair_reco_eff_sample_cfg.h:154-158 overlay pT axis = pair_pt_coarse_bins (fine pair_pt_reco_effcy_bins only for pp_full). Tracking doc
  Obj 4: pp 3D binning incl. fine low-pT if stats allow -> NEEDED (decision after stats; binning change = user-approval item per CLAUDE.md).
- A5.3 Reco-eff closures (strict / split / reweighted) exist only for pp24 (reco_binned/fill_pp24_fullsim_reco_eff_split_closure.C,
  plot_pp24_fullsim_reco_eff_split_closure.cxx, ..._pair_eta_smoothness_closure.C): no overlay equivalents. NEEDED.
- A5.4 COSMETIC: header comments of build_overlay_fullsim_pair_reco_eff.C:10, fill_overlay_...:12, build_..._reco_binned.C:9-11,
  build_pp24_fullsim_pair_reco_eff.C:53-55 give output name ..._hijing_overlay_pbpb<yy>_ctr.. (FULL is ..._pbpb24_full_ctr..).
- A5.5 PythiaFullsimRecoEffPlotter.cxx:48 base default is_test_sample = true (pp plotter: pp TEST default) — pp-side, out of scope; overlay
  subclass overrides. OK.

#### Area 6: template fit / other readers
- A6.1 plotting_codes/template_fit/plot_template_fit_category_stacks.cxx:149 `ctr_lo = 0, ctr_hi = 5` hard-coded (D4), :166 data `_ctr0_5`,
  :184 mc_scale uses cf.at(0) (0-5 % crossx factor), :199 text "0-5 %". R2 NEEDED (loop centrality bins; cf.at(ictr)).
- A6.2 same file :186-197 normalization of a centrality-selected FULL overlay = OPEN user decision (P_MC(bin|set)); guarded by a throw unless
  TEMPLATE_FIT_OVERLAY_FULL_NORM_ACK=1. Not silent; NEEDED (user decision). NB: with D1 uniform b the P_MC(bin|set) factor changes again.
- A6.3 reco-seeded weight (PythiaAlgCoreT.h:434-440 caveat): HIJING-only pairs carry the Pythia slice weight (~450x low) -> R3 known/documented
  (template-fit TF4); NEEDED for any HIJING-origin background category from FULL.
- A6.4 plotting_codes/single_b_analysis/plot_muon_truth_q_eta_spectrum.cxx:23-24,581 hard-codes the overlay TEST sample (is_test_sample=true) for
  the Pb+Pb truth q*eta spectrum. R1 NEEDED (switch to FULL single_muon cfgset file with an overlay_test option).
- A6.5 plotting_codes/pythia_plotting_codes/plot_pythia_fullsim_overlay_kn_pt_crossx.cxx:29-40 hard-codes TEST (stat-error forecast / per-kn
  crossx). R1 COSMETIC/NEEDED-low (legacy study; add FULL switch if reused).
- A6.6 pipelines/run_ntp_singles_round7_nvtx.sh:19,36 legacy driver pinned to overlay_test + OVERLAY_YEAR=23: explicitly legacy. OK.
- OK (diagnostic, FULL-aware): plotting_codes/overlay_full_sample_qa/*.C read set b0to12 (b12p only in QA kinematics explicitly), ev_weight.
  overlay_validation/*, overlay_rtag_checks/*, plot_*r17618_vs_r17662*: legacy TEST studies by design.
- OK: Pb+Pb crossx (RDFBasedHistFillingPbPb.cxx) consumes no overlay product (reco = pp-anchored placeholder, trig = data). The template-fit
  data pass is data-only.

#### Area 8: cross-cutting provenance
- A8.1 R1 BLOCKING (stale product at the production path): hadd_pythia_fullsim_overlay_full_sample.sh writes the SAME output name whether
  ALLOW_QA_MERGE=1 (QA, partial farm) or production; and NO consumer (RDF overlay class, FillMCTrigEffHists, reco-eff cfg, template fit) checks the
  input's meta_tree_out stamp. Today: <full>/muon_pairs_pythia_fullsim_hijing_overlay_pbpb24_no_data_resonance_cuts_cfgset_b0to12.root
  (2026-11-09 22:40, 932 MB) has allow_missing_slices stamp = ABSENT (pre-stamp QA merge, old event-count b mix) -> RDF overlay hist filling /
  bin migration would silently read it as production. Fix: QA merges get a distinct suffix (e.g. _qa) or consumers require stamp
  allow_missing_slices=="false" (+ a weight-scheme stamp, e.g. TNamed "b_weight"="uniform_1/3" after A2.1) and THROW otherwise; move the
  current file to backup/.
- A8.2 NEEDED: DrCorrDataRefDir (dr_correction_sample_cfg.h:296-300) gives ONE data year (= overlay_year 24) as the MC's data reference; tracking
  doc Obj 2 needs Pb+Pb data 23/24/25/26 per year beside the FULL MC (data-side fitters exist per year; the MC-vs-data overlay plots compare
  only to 2024).
- A8.3 OK: no consumer multiplies ev_w_vtxz/w_vtxz again (only QA divides it out for per-z views). No production reader can reach set b12p
  (FullSimOverlayProductionConfigSet hard-wired "b0to12"; QA macros throw on cfg_b==3).

### SUMMARY (top findings)
BLOCKING: A2.1 (b-interval weight = event-count mix, D1 uniform 1/3 per b not implemented; PythiaAlgCoreT.c:806-816,1313);
          A2.2 (missing pn/np/nn beam silently skipped even in production, PythiaAlgCoreT.c:768-783);
          farm evidence: np pTH14_24 lacks b5-9, pp pTH125_300 lacks b0-5 -> silent wrong b-mix today;
          A8.1 (QA merge and production share one file name; stale pre-stamp QA merge sits at the production pair path; no consumer checks stamps).
NEEDED:   A2.3 partial-production policy vs ALLOW_MISSING_SLICES=false/hadd refusal; A2.4 MC centrality = 2023 FCal edges (placeholder) vs data 2024;
          R2: ctr_bin default 0 = 0-5 % everywhere, one bin per call, no driver loops (A4.1/A4.4/A4.8/A5.1/A6.1) and 7 macros cannot take ctr_bin
          at all (fit_dr_corrections, plot_dr_correction_fits, combine_dr_correction_fits, plot_mc_singles_2d_effcy, write_mc_pair_statistics_tables
          [_projected], plot_mc_trig_eff_corrected with hard-coded "_ctr0_5"); template fit hard-coded 0-5 % + cf.at(0) + open normalization;
          A4.3 Pb+Pb pair-eff/closure does not exist (pp-only throws); A4.5 corrected-MC study throws for FULL; A4.6 overlay Step 1 coarse q*eta +
          fermi_plus_log + pp-derived fwd veto; A5.2 coarse pair-pT axis only; A5.3 no overlay reco-eff closures; A6.4 truth q*eta spectrum reads TEST;
          A7.1 pipeline runs only the pair NTP mode; A8.2 single data year reference.
COSMETIC: A1.1, A1.2, A2.5 (pair.year=24 for pbpb23 TEST), A3.1, A4.9, A4.10, A5.4, A6.5, A7.3.
Verified OK: D39 key switch (overlay=FULL/overlay_test=legacy) in FullSimSampleType.h, shell twin, dr_correction_sample_cfg.h, FillMCTrigEffHists,
          FitMCSinglesEffcy, RDF overlay class, PythiaFullsimRecoEffPlotter, pair_reco_eff_sample_cfg.h + all overlay reco-eff wrappers, template-fit
          reader, plot_single_muon_reco_effcy; I/O distinct (dir + _full label + _cfgset token); AMI e8599 nPDF + DSID + e-tag guard; 4 isospin
          beams 4:6:6:9 for FULL; every fill weighted with `weight`/`ev_weight` (= full NTP weight incl. w_z); 4 GeV Step-1 input for FULL.

---

## _sub_audit_B — consumers-backward audit of HIJING-overlay (Pb+Pb MC) FULL vs TEST
Read-only. Append-only findings.
### Plan
1. Core config: FullSimSampleType.h, fullsim_sample_layout.sh, ParamsSet overlay bits
2. Producer: PythiaAlgCoreT.c weight composition, run/submit scripts (full sample)
3. Consumers: RDF overlay filler, reco-eff builders, MC trig eff (FillMCTrigEffHists, FitMCSinglesEffcy, dr corr), PbPb data filler (applying corrections), plotters, pipelines
### Findings

#### P0. Core config / producer (FullSimSampleType.h, PythiaAlgCoreT, overlay Extras) — mostly FINE
- FullSimSampleType.h already has D39 helpers: FullSimOverlayNtpSetSuffix ("_cfgset_b0to12" for FULL), FullSimOverlayNtpFile, FullSimOverlayProductLabel ("hijing_overlay_pbpb24_full"), FullSimCheckOverlaySample (FULL+23 throws). Evgen: FULL -> nPDF e8599; TEST24 -> e8613; TEST23 -> nPDF.
- PythiaAlgCoreT.h:336 isTestSample=false default; :343 overlay_pbpb_year=24; :350 allow_missing_slices=false; :367 overlay_config_set="" ; :374 fullsim_reco_mu_pt_min=4.5 (4.0 -> "_mupt4").
- WEIGHT (PythiaAlgCoreT.c:1268,1313): fullsim_weight_factor = sigma*eps_filt[nb] * r_iso / N_proc(beam,slice summed over ALL configs of the set) * w_z. w_z (c.c:790-812) = f_z/(N_z/N_g), g = (beam,slice,b) group, f renormalised over z present. => ev_w_vtxz IS ALREADY FOLDED into pair `weight`/muon `ev_weight` (PythiaFullSimExtras.c:434,673) and event_tree `weight`. Consumers must NOT multiply by ev_w_vtxz again (double counting) -> check every consumer.
- Physics note (not a bug, flag to user): relative weight of b intervals = production event counts (1/N over whole set), not the geometric b cross-section fraction. Fine only if every consumer bins in centrality and treats each cent bin as normalised separately (efficiency ratios) — absolute MC yields summed over centrality are NOT min-bias-weighted.
- Centrality (PythiaFullSimOverlayExtras.h:98,115): cfgset mode -> GetCentralityPbPb2023(FCal) (2023 edges, user 2026-11-09); TEST samples keep NTUP `centrality` branch. Pair: avg_centrality=(c1+c2)/2.
- PythiaFullSimOverlayExtras.h:139 `pair.year = 24` hardcoded also for pbpb23 TEST sample — COSMETIC (legacy).
- Non-cfgset + isTestSample=false + hijing: input dir = FULL, file tag = single test config (vtxz-71_2mm_b0_5fm) with ".NTUP.part*.root" glob — farm names carry ".tid<id>" so nothing matches -> throws (pp beam missing) unless allow_missing_slices. SAFE (loud) but no explicit guard message; NEEDED-minor: explicit throw "FULL overlay requires overlay_config_set".
- run_pythia_fullsim_overlay_full_sample.sh / submit_..._condor.sh / hadd_..._full_sample.sh: modes pair, single_muon, mc_trig_single_muon_mupt4, mc_trig_pair, reco_seeded on b0to12 (+ pair:b12p QA). Hadd refuses missing/QA slices. FINE. Note: NO plain `mc_trig_single_muon` (4.5 GeV) mode and no `_mc_trig ..._single_muon` without mupt4 for FULL -> any consumer that wants the 4.5 GeV single-muon MC-trig tree for FULL has no input (check consumers).

#### C1. MC trigger-efficiency chain (FillMCTrigEffHists / FitMCSinglesEffcy / dr_correction_sample_cfg.h / drivers)
- dr_correction_sample_cfg.h:113-204: keys "overlay" (FULL, label hijing_overlay_pbpb24_full, plot leaf pbpb24_full<ctr>/) vs "overlay_test" (label hijing_overlay_pbpb<yy>, leaf pbpb<yy><ctr>/). Distinct labels+dirs+leaves -> no overwrite. FINE.
- Default key in drivers: run_mc_trigeff_round7.sh:47 SAMPLES="pp_full overlay noovl" -> FULL; run_dr_correction_fits.sh:100 "pp_full overlay" -> FULL. FINE.
- FillMCTrigEffHists.cxx:221-223: FULL pair_file = ..._mc_trig_cfgset_b0to12.root; singles_file = "" (no 4.5 GeV single-muon FULL input); singles_file_pt4 = ..._mc_trig_cfgset_b0to12_mupt4_single_muon.root. Weights: `ev_weight`(singles, :980,:1173) / `weight`(pairs) -> include w_z already, not re-multiplied. FINE.
- CENTRALITY (NEEDED, known TODO D39a): one ctr_bin per call, default 0 = 0-5 % (dr_correction_sample_cfg.h:49,147; FillMCTrigEffHists:862-876,1324,1493 `avg_centrality`/`ev_centrality` in [lo,hi)). Drivers run_mc_trigeff_round7.sh:49 CTR_BIN default 0 and one bin per invocation; run_dr_correction_fits.sh:97 TODO, does not even take CTR_BIN (plot_mc_trig_eff / fit_dr_corrections calls at :315/:356/:410 pass only OVERLAY_YEAR -> ctr_bin 0 hardcoded by default arg). Round7 comment :31-32: 2D-singles & statistics-table macros are not centrality-aware (SKIPPED for CTR_BIN!=0). Fix: loop CTR_BIN over PbPbBaseClass "default" bins in both drivers, add ctr_bin arg pass-through in run_dr_correction_fits.sh.
- Corrected-MC study on FULL: MCStep1MinPt(overlay, corrected=true)=4.5 -> singles_file "" -> FillMCTrigEffHists throws logic_error (:765-766). run_mc_trigeff_corrected.sh:55 default SAMPLES="pp_full overlay" -> the default invocation FAILS loudly for overlay (header :50 admits it). NEEDED (either add a FULL 4.5 GeV `mc_trig_single_muon` NTP mode or drop overlay from the default SAMPLES).
- FillMCTrigEffClosure.cxx:272-283: pp only (throws for overlay). Pb+Pb closure = NEEDED feature, not wrong.
- Physics note: the centrality definition differs FULL (2023 FCal edges recomputed, PythiaFullSimOverlayExtras.h:115) vs TEST (NTUP `centrality` branch). Data-reference ctr tag in GetDrCorrCtrBin uses PbPbBaseClass default with yr=overlay_year(24). Consistent edges for 2024 data? (2024 data uses GetCentralityPbPb2024; MC uses 2023 edges by user decision 2026-11-09) -> flag only.

#### C2. Pb+Pb crossx (RDFBasedHistFillingPbPb.cxx) — does NOT consume any overlay product
- :22-40,1013,1103: reco eff = pp24-anchored placeholder `pbpb_reco_eff_scaled_placeholder.root` in pp24 FULL reco_eff/ (C_Run2(pT,cent) x eps^{reco,SF}). No overlay reco-eff, no overlay MC trig eff (data-driven mu4). => NEEDED (adopt overlay FULL reco-eff per centrality once built); not silent-wrong today.

#### C3. Reco-eff chain (pair_reco_eff_sample_cfg.h, build_overlay_*, fill/plot bin migration, RDF overlay class, PythiaFullsimRecoEffPlotter)
- RDFBasedHistFillingPythiaFullsimOverlay.cxx:24 is_test_sample=false default (FULL); :47-51 input/output carry "_cfgset_b0to12" -> FULL and TEST outputs distinct (also different dirs). :68-114 loops ALL PbPbBaseClass "default" ctr bins {0,5,10,20,30,50,80} on `avg_centrality`; weight column "weight" (RDFBasedHistFillingPythia.cxx:13) = includes w_z. FINE. :16 RunYear()=24 also for pbpb23 TEST (cosmetic, legacy).
- PythiaFullsimRecoEffPlotter.cxx:671 overlay ctor -> is_test_sample=false for hijing; :694-703 input with set suffix; :679 loops all ctr bins; plot dirs under the sample dir (FULL vs TEST distinct dirs). FINE. (Base default :48 is_test_sample=true is for pp plotter, out of scope.)
- pair_reco_eff_sample_cfg.h:98-150: "overlay"=FULL (product_label hijing_overlay_pbpb24_full_ctr<lo>_<hi>), "overlay_test" legacy; ntup_path via FullSimOverlayNtpFile, hist_path with set suffix. Distinct names. Weight `weight`. FINE.
- build_overlay_fullsim_pair_reco_eff.C:20, reco_binned/build_overlay_..._reco_binned.C, bin_migration/fill_overlay_... :20: default (24, ctr_bin=0, FULL). ONE ctr_bin per call, default 0-5 %. NEEDED (D39a): loop over ctr_bin 0..5 in a driver; no driver currently builds overlay reco-eff products at all (pipeline_pythia_fullsim_overlay.sh only fills RDF + plots; header :31-32 TODO).
- COSMETIC stale header comments: build_overlay_fullsim_pair_reco_eff.C:9 & fill_overlay_fullsim_pair_bin_migration.C:9-12 still give pbpb<yy> names without "_cfgset_b0to12"/"_full".

#### X1. STATE OF FULL INPUTS ON DISK (checked 2026-11-12, read-only)
- Present merged: ..._cfgset_b0to12.root (pair, 11-09 22:40), ..._cfgset_b0to12_single_muon.root, ..._mc_trig_cfgset_b0to12_mupt4_single_muon.root, ..._cfgset_b12p.root. ABSENT: _mc_trig_cfgset_b0to12.root (mc_trig_pair -> FillMCTrigEffHists Steps 2-4 cannot run), _reco_seeded_cfgset_b0to12.root (template-fit stacks), histograms_* (RDF), reco_eff/, mc_trig_eff/.
- Merged pair file: meta_tree_out allow_missing_slices = ABSENT (pre-stamp QA merge); cfgset_counts has 111 (kin,beam,config) rows of 360 expected (6x4x15); per (kin,beam) 2-7 of 15 configs. merging-record.txt updated 11-12 (after the merge). => existing FULL merges are PARTIAL QA products.
- BLOCKING (silent): NO consumer checks completeness/stamp: grep of allow_missing_slices|cfgset_counts|merging-record outside NTupleProcessingCode hits only QA macros. FillMCTrigEffHists, RDF overlay class, bin-migration/reco-eff builders would read the partial file without complaint. Fix: a shared check (FullSimSampleType.h helper) called by every overlay-FULL consumer: require meta allow_missing_slices=="false" and cfgset_counts rows == 6*4*15 (or == configs in merging-record), else throw (opt-in QA override).

#### X2. BLOCKING-physics (STOP-AND-ASK): b-interval normalization makes the per-centrality pT-hat mixture slice-dependent
- Weight 1/N(beam,slice over the whole set) (PythiaAlgCoreT.c:1313; user 2026-11-09 "event-count mix of the b intervals"). b intervals map ~disjointly to centrality (QA doc: b0-5->0-10 %, 5-9->10-30 %, 9-12->30-65 %). In a centrality class fed by interval b, slice s carries total weight ~ sigma_s * N(s,b)/N(s) instead of ~ sigma_s. Correct only if N(s,b)/N(s) is the same for every (beam, slice). On the current partial merge it varies strongly (2-7 of 15 configs per (kin,beam)) -> slice-dependent reweighting of the pT-hat mixture inside every centrality class -> does NOT cancel in per-centrality efficiencies (same mechanism as a wrong AMI weight). Even complete, any per-config event-count imbalance (failed jobs, 1235 memory failures, unequal requests) leaks in.
- Minimal fix: normalise per (beam, slice, b): w = sigma*eps*r_iso * f_b / N(beam,slice,b) * w_z with a slice-independent f_b (e.g. 1/3, or the HIJING geometric b fractions); per-centrality ratios then independent of the production mix. Needs user decision (changes the 2026-11-09 ruling).
- Related NEEDED: 50-80 % class is populated only by the b 9-12 tail (~50-65 %); 65-80 % absent until "12+" regenerated -> efficiency for 50-80 % is biased toward 50-65 %; consumers looping all 6 bins should flag/skip 50-80 %.

#### C4. X1 refinement: production gate is (beam,slice)-level only
- PythiaAlgCoreT.c:770 allow_missing_slices guards only an EMPTY (beam=pp, slice); in cfgset mode a config missing inside a (beam,slice) is silently skipped (n_cfg=0, c.c:805-821; w_z renormalised). run_pythia_fullsim_overlay_full_sample.sh / pipeline Stage 1 run with ALLOW_MISSING_SLICES=false and still accept 2-of-15 configs. Combined with X2 -> silent slice-dependent bias even in a "production" merge. Fix: in cfgset mode with !allow_missing_slices, throw unless every config of the set is present for every (beam, slice) (or at least every b interval), i.e. make production = complete grid.

#### C5. ΔR-correction fit/plot macros have no ctr_bin argument (NEEDED, D39a)
- fit_dr_corrections.cxx:363/370, plot_dr_correction_fits.cxx:290/315, combine_dr_correction_fits.cxx:161/176, plot_mc_singles_2d_effcy.cxx:153/164, write_mc_pair_statistics_tables*.cxx:129/119: GetDrCorrSample(sample, wp, overlay_year) -> ctr_bin 0 (0-5 %) only. plot_mc_trig_eff.cxx:394 does take ctr_bin. run_dr_correction_fits.sh has no CTR_BIN at all. plot_mc_trig_eff_corrected.cxx:399 hardcodes "_ctr0_5".
- plot_mc_trig_eff.cxx:463: r17663 comparison pinned to overlay_test 23 explicitly — intentional legacy, FINE.

#### C6. Template-fit category stacks (plot_template_fit_category_stacks.cxx)
- :8-31 default overlay_test_sample=false -> FULL `_reco_seeded_cfgset_b0to12.root` (NOT on disk yet -> NTP reco_seeded:b0to12 + hadd needed). :20 ctr 0-5 % only (TODO D39a). :57-68 absolute MC normalisation of a centrality-selected FULL sample is an OPEN user decision, guarded by TEMPLATE_FIT_OVERLAY_FULL_NORM_ACK (throws otherwise) — FINE as a guard; same root issue as X2. Output leaf system+"_full" (:96-97) distinct. FINE.

#### C7. Other consumers
- plot_single_muon_reco_effcy.cxx:76-99: modes overlay (FULL) / overlay_test; FullSimOverlayNtpFile; plots under the sample dir (distinct); all ctr bins (BuildCtrBins "default"); weight ev_weight. FINE.
- plot_muon_truth_q_eta_spectrum.cxx:581-585: PbPb sample HARDCODED TEST (is_test_sample=true, pp beam only, e8613 for 24); output name "muon_truth_q_eta_spectrum_pbpb_overlay" (:584) carries neither year nor TEST/FULL -> 23 vs 24 runs overwrite each other; switching to FULL would overwrite the TEST figure. NEEDED (minor; truth-level, no centrality): add FULL option, put the product label in fname.
- plot_pythia_fullsim_overlay_kn_pt_crossx.cxx:29-40: TEST by design (N_full/N_test scale factors) — legacy, explicit. FINE.
- overlay_validation/plot_overlay_validation_{kinematics,event_level}.cxx (:210, :49): TEST explicit (test_6slices doc) — legacy, FINE. plot_overlay_fcal_by_b.C: FULL QA explicit, FINE.
- overlay_rtag_checks/* and reco_effcy/*r17618_vs_r17662*: pbpb23/pbpb24 TEST explicit sanity studies — FINE.
- overlay_full_sample_qa/*.C: FULL hardcoded paths explicit (QA); use `weight`/`ev_weight` (w_z included) and divide w_z out only for per-z plots, w_bnorm for per-b — FINE.
- NTP test run scripts (run_pythia_fullsim_overlay{,_single_muon,_mc_trig,_single_muon_mc_trig,_reco_seeded,_condor,_r17662_nodr,_pbpb23_pTH125_300_slice}.sh, run_rtag_comparison.sh): all set isTestSample=true explicitly (needed since the default flipped to false) + e8613 DSID list — FINE.
- FillMCTrigEffClosure.cxx, FillMCTrigEffPairEff, run_mc_trigeff_{closure,mu4_stitch,pair_eff,truth_binned}.sh, pipeline_pythia_fullsim_pp.sh: pp only — no overlay path (NEEDED feature for Pb+Pb closure, not wrong).
- RDFBasedHistFillingPbPb.cxx: consumes NO overlay product (reco-eff placeholder anchored to pp24; data-driven trig). NEEDED to adopt overlay FULL reco-eff per centrality later.
- EfficiencyCorrs/* (Run 2 legacy NoOverlayMC) not referenced by any current code. make_lowmass_overlay.C, TrigEffPlotterPbPb, SingleBCrossxPlotterBase, plot_crossx_reco_eff_stages, plot_muon_q_eta_spectrum, plot_pair_pt_proxy_b_hadron, plot_mu4_fit_impact_metrics, plot_pp24_mu4_applied_eff: "overlay" = drawing overlay, false positives.
- Physics flag: FULL centrality uses 2023 FCal edges (PythiaFullSimOverlayExtras.h:33-35,98,115; user 2026-11-09 placeholder) while Pb+Pb 2024 data uses GetCentralityPbPb2024 -> MC/data classes are different FCal ranges until 2024 MC edges exist. TEST samples use the NTUP `centrality` branch (a third definition). Known placeholder; keep in mind for every per-centrality comparison.
- COSMETIC: PythiaFullSimOverlayExtras.h:139 pair.year=24 and RDF overlay/plotter RunYear()=24 also for pbpb23 TEST.

### PRIORITIZED SUMMARY
BLOCKING (silent-wrong):
 B1 (X2, stop-and-ask) weight 1/N(beam,slice over set) -> per-centrality pT-hat mixture ∝ sigma_s*N(s,b)/N(s); slice-dependent unless every (beam,slice) has the same b composition; doesn't cancel in efficiencies. Fix: normalise per (beam,slice,b) with slice-independent f_b.
 B2 (X1+C4) no completeness gate: production NTP accepts missing configs inside a (beam,slice); no consumer checks allow_missing_slices stamp / cfgset_counts. The merged FULL files on disk (11-09) are partial QA merges (111/360 config rows, stamp absent) and are what every FULL consumer would read today.
NEEDED:
 N1 centrality: MC trig-eff chain + ΔR fit/plot macros + reco-eff builders + template stacks are one ctr_bin per call, default 0-5 %; drivers don't loop; run_dr_correction_fits.sh and fit/plot/combine_dr_correction_fits, plot_mc_singles_2d_effcy, write_mc_pair_statistics_tables* take no ctr_bin.
 N2 missing FULL NTP outputs: _mc_trig_cfgset_b0to12.root (Steps 2-4), _reco_seeded_cfgset_b0to12.root (template stacks); no histograms_* / reco_eff / mc_trig_eff products.
 N3 corrected-MC study default SAMPLES includes overlay but FULL has no 4.5 GeV single-muon MC-trig tree -> throws.
 N4 50-80 % only populated to ~65 % (b 9-12 tail) until "12+" regenerated.
 N5 Pb+Pb crossx still uses the pp24-anchored reco-eff placeholder; no overlay product consumed.
 N6 plot_muon_truth_q_eta_spectrum.cxx PbPb hardcoded TEST, fname without sample tag.
 N7 non-cfgset hijing FULL (isTestSample=false, empty overlay_config_set) only fails via missing-file throw; add explicit guard.
COSMETIC: stale header names in build_overlay_fullsim_pair_reco_eff.C:9, fill_overlay_fullsim_pair_bin_migration.C:9-12; year=24 hardcoded for pbpb23 TEST; 2023-vs-2024 FCal-edge placeholder (physics flag).
FINE: FullSimSampleType.h helpers, shell twin, AMI/evgen per sample, weight incl. w_z with no double counting anywhere, FULL/TEST names+dirs+plot leaves distinct everywhere checked, RDF overlay filler (all 6 ctr bins), reco-eff plotter, single-muon reco eff plot, legacy test scripts/QA explicit.
