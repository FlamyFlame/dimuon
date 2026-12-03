# pp24 MC trigger + reco efficiencies rerun on the extended FULL sample; ΔR-fit statistics study (OS > 74 GeV, SS)

**Mode:** Implementation (rerun + study, no procedure change). **Created:** 2026-11-30.
**Parents:** `pp24_fullsim_additional_highpt_ss_samples.md` (samples, w = 1/Σ L_iΘ_i, NTP rerun, Hand-over),
`mu4_fine_q_eta_no_dr_scale.md` (trigger procedure D43–D51), `pp24_trig_eff_hybrid_application.md` (hybrid, D1/D2/D3),
`pp_reco_eff_pair_eta_reweighting.md` + `pair_reco_eff_fine_low_pt_interp.md` (reco procedure), `pp_crossx_propagation_202611.md`
(last full propagation, SF_2024).

## Objective
USER 2026-11-30: after the pp24 FULL NTP rerun (with the 7 additional samples) finishes, (1) back up and rerun ALL pp MC reco and
trigger efficiencies; (2) quantify the improvement from the additional high-pT and same-sign statistics; (3) assess whether the
statistics now suffice for the ΔR fit ε_ΔR in pair-pT bins × 9 signed η^pair cells (or 3 |η^pair| groups) for (i) OS pairs with
pair pT > 74 GeV and (ii) SS pairs at all pair pT.
Done = (a) backups of every product + plot dir listed below; (b) Tight chains T1–T9 and R0–R8 rerun, sanity-checked (non-empty,
converged counts, census vs 2026-11-24); (c) old-vs-new comparison (N_eff, fit errors, closures); (d) ΔR-fit statistics report for
(i)/(ii) in both groupings; (e) doc, INDEX, commit. NOT in scope: pp crossx refill / R_AA (user asked for efficiencies only; R_AA
also blocked by the Pb+Pb SF_2022 anchor), Medium WP chain (stale since 2026-09, not the Nov nominal), code/procedure changes.

## Physics Procedure (AUTHORITATIVE)
1. **Motivation.** The hybrid trigger weight uses single-value pair ε above 74.24 GeV (D1 merged cells) and OS numbers for SS pairs (D2)
   only because the MC lacked high-pT and SS statistics; the additional samples (803336–803342) were requested to lift both limits.
2. **Top-level.** Unchanged: w_trig = 1/ε_trig^pair, ε_trig^pair = ε1 ε2 ε_ΔR(ΔR; pT^pair, η^pair cell) for pT^pair ∈ [9, 74.24) GeV
   (OS, `nocorr_9eta`), single-value ε^pair_MC × SF1 SF2 above; w_reco = 1/ε^{reco,SF}(pT, η^pair, m) in 3 versions (norw / rw_smooth /
   rw_interp). Every MC histogram is filled with the per-event weight w (now 1/Σ L_iΘ_i, varying within a pT-hat slice).
3. **Steps.** Exactly the 2026-11 nominal procedures of the parent docs, Tight WP; only the MC input changes.
   (a) Statistics measure: N_eff = (Σw)²/Σw² (= (content/error)² of a Sumw2 histogram). Raw counts are NOT a precision measure any more.
   (b) ΔR-fit feasibility per cell (pair-pT bin × η^pair cell, sign): N_eff of the denominator; fit converged + existing pp acceptance
       (fit_ok, C ≥ 0.5, C/plateau ∈ [2/3, 1.5] with the D49 skip); χ²/ndf and p-value (reported — pp has NO GoF gate, R16 open);
       relative errors of C and of ε_ΔR at small ΔR; same quantities on the backed-up (pre-additional) products for the improvement.
       The verdict "enough statistics" is evidence for the USER, not an automatic switch.
4. **Negative constraints.** No change to cuts, binnings (pair_pt_coarse_bins, pair_eta_proj_ranges_coarse_incl_gap), fit forms, routing
   or gates (M1 raw-count gate stays as is in this rerun; N_eff numbers are reported for the user's decision). Do not run the closed
   sizing studies (mc_pthat_slice_mass_statistics, mc_request_stats_boost, *_projected), *_crossterm, alt chains, Pb+Pb placeholder.
   Data T&P fits and the data NTP are inputs, not rerun. Never overwrite a backup.

## Design Decisions
- D1 (agent, default) Tight only; Medium chain stale since 2026-09 and not part of the Nov nominal → not rerun (stated to user).
- D2 (agent) D44 systematic alt-form MC fit (fermi_invpt2_shift_pow) IS rerun (cheap MC-only product of the trigger chain).
- D3 (agent) Feasibility study reads the ΔR fits the live driver already produces for ALL 8 pT bins × both signs × both groupings
  (`fit_dr_corrections`), so no code change is needed to answer (i)/(ii).

## Rerun map (merged from two independent subagent maps, 2026-11-30, cross-checked: consistent)
D=/usatlas/u/yuhanguo/usatlasdata/pythia_fullsim_full_sample, TE=$D/mc_trig_eff, RE=$D/reco_eff,
PT=/usatlas/u/yuhanguo/usatlasdata/dimuon_data/plots/pp_trigger_efficiency, PR=$D/plots/pp24_reco_effcy_plots. All local ACLiC.
- T1 `FillMCTrigEffHists.cxx+("pp_full", false, true)` (+ MCTRIGEFF_BINNING=truth twin) → $TE/hists/mc_trig_eff_hists_pp24_full{,_truthbin}.root
- T2 `FitMCSinglesEffcy.cxx+("pp_full", true)` (+ truth twin) → $TE/singles_fits/…; D44 alt form `alt_fit_study/fit_plot_mu4_alt_forms.cxx`
- T3–T7c `pipelines/run_mc_trigeff_mu4_stitch.sh` (Step 3, plateau + plots, ΔR fits {expo,polyu_fixedRp,interp}×{os,ss}×{nocorr_9eta,nocorr},
  fit plots, pair eff, closure ×2, comparison plots)
- T8 `pipelines/run_mc_trigeff_truth_binned.sh` (after T7); T9 mu4 plots (plot_mu4_singles_qeta_split, plot_pp24_mu4_applied_eff,
  plot_mc_singles_2d_effcy, write_mc_pair_statistics_tables — NOT _projected)
- R0 `SKIP_NTP=1 pipelines/pipeline_pythia_fullsim_pp.sh full` (RDF fullsim hists + legacy plots; parallel with T)
- R2 `fill_pp24_fullsim_pair_eta_reweight_ref.C+(true)` (parallel); R1 `fill_pp24_data_pair_eta_reweight_target.C+(true)` (after T6)
- R3 `build_pp24_pair_eta_reweight.cxx+(true)`; R4–R7 per version {norw, rw_smooth, rw_interp}: migration → MC-only product → SF cells →
  SF product; R8 plots (Tight + Medium plotter views) + strict/split closures.
(Full detail with inputs/outputs: subagent maps merged here 2026-11-30; see Progress Log.)

## Progress Log
- 2026-11-30: plan written; NTP rerun (6 modes) running (`run_pp24_full_ntp_additional_samples.sh`, launched 21:07).

- 2026-12-01 03:38 step 0 DONE: NTP 6 modes OK (`logs/ntp_additional_20261124/status.txt`). NTP closure: Σw OS sign2 36.1231 → 36.1242
  (+0.03 %), SS sign1 8.37979 → 8.37761 (−0.03 %); kin0 (pTH 5–8, no additional sample) bit-identical; kin5 OS 0.131067 → 0.131332,
  SS 0.0418287 → 0.0418573. Raw / N_eff (all slices): OS 4.05 M / 3.316 M → 6.21 M / 3.322 M; SS 0.987 M / 0.799 M → 2.007 M / 0.819 M;
  kin5 OS N_eff 2.12e5 → 2.58e5, SS 6.77e4 → 8.99e4 (the gain is concentrated in the filtered phase space, not inclusive).
  σ(base, in filter)/σε(AMI): 803336 1.014(11), 803337 1.025(24), 803338 0.992(5), 803339 0.998(8), 803340 1.002(11), 803341 0.991(9),
  803342 1.0052(24); own-filter failures 0/170k, 1/60k, 5/1M, 3/500k, 0/130k, 1/990k, 0/170k.
- 2026-12-01 step 1 DONE backups (cp -a, tag pre_additional_samples_20261201): $TE/backup/<tag>/{hists,singles_fits,dr_correction,pair_eff,closure};
  $RE/backup/<tag>/ (all top-level products + pair_eta_reweight/ + closure/); $D/backup/<tag>/histograms_..._full.root;
  dimuon_data/pp_2024/pair_eta_reweight_backup_<tag>/; plots/pp_trigger_efficiency/backup_<tag>/{mc_based,mc_based_truth_binned,mu4};
  $D/plots_backup_<tag>/ (751 files, byte-identical size).
- 2026-12-01 step 2 PLAN: job A = T1 FillMCTrigEffHists("pp_full",false,true) → T2 FitMCSinglesEffcy("pp_full",true) → D44
  fit_plot_mu4_alt_forms("fermi_invpt2_shift_pow"); job B (parallel, disjoint outputs) = R0 `SKIP_NTP=1 pipeline_pythia_fullsim_pp.sh full`
  → R2 fill_pp24_fullsim_pair_eta_reweight_ref.C+(true). Logs $D/logs/mc_effs_rerun_20261201/. Truth-binned twins come from T8's driver.

- 2026-12-01 step 2 launched (jobs A/B as planned). Study macro `plotting_codes/trig_effcy/mc_based/dr_fit_statistics_study.C` (read-only census
  per cell: N_eff of the Step-3 denominator in ΔR<0.2 / 0.2–1, empty graph points, fit_ok, χ², ndf, p, C±eC, measured plateau, CURRENT pp
  acceptance via DrCorrPlateauUsable/DrCorrBaselineConsistent; groupings via MakeDrEtaGroups, no retyped edges). Run on the BACKUP (old) →
  `plots/pp_trigger_efficiency/mc_based/dr_fit_statistics_study/dr_fit_stats_old.csv` (576 rows). Validation vs 11-24 census: OS 9-η region A
  54/54 expo + 54/54 polyu accepted (routing 40/14 ✓); D49 cell C 1.1433±0.0123 vs plateau 0.546±0.118 ✓; R16 cell p = 1e-11 ✓.

- 2026-12-01 03:40–03:53: R0 pipeline (SKIP_NTP=1) all stages OK; R2 ref: reco pairs 1152142, truth T 1775919. T1 Step 1 OK (72 TH1 + 32 TH2;
  P(mu4) integrated μ+ 0.8013, μ− 0.7936); T2 88 fits 0 failed. Job C norw R4–R7 rc 0: migration closures vs R0 all 0; SF-cells identity 0;
  ε^{reco,SF} Tight inclusive 0.56142(55) (11-24: 0.56141), 540/540 cells measured (was 534/540), range [0.284, 0.982]; MC-only Tight 0.59194,
  1 cell ε>1 (1.017, not capped). Stitch driver (T3–T7c) launched 03:5x, logs `$D/logs/mc_effs_rerun_20261201/stitch/`; D44 still running.

- 2026-12-01 04:10–04:25: T8 truth-binned chain DONE (8 stages OK); T9 mu4 plots + 2D maps + pair-statistics tables (NOT _projected) rc 0;
  D44 alt form: 44+44 data, 44+44 MC fits, 0 unconverged (data refit = deterministic redo, inputs unchanged). Job D: R1 data target, R3 weights,
  rw_smooth/rw_interp R4–R7, R8 reco-binned + migration plots (Tight + Medium views, 3 versions), split/strict closures (rw_smooth, rw_interp;
  norw-prior plots) all rc 0. Empty-graph scan (hand-over item 3): 48 new product files, 1283 TGraphs, 0 empty.
- 2026-12-01 study macro amended before review: interp acceptance was fit_ok-only and C the parameter named "C" → now line-by-line the
  DrCorrectionEvaluator rule (C = last TF1 parameter; interp C = gknots at kDrMax with DrCorrPlateauUsable(C,0); DrCorrGoFAccepted,
  DrCorrBaselineScreenOff; p = DrCorrFitPValue). Reproduces the new closure-log evaluator census exactly (OS 9-η expo/polyu/interp 66/63/67 of
  72, 3-|η| 24/23/23 of 24; rejected interp cells (5,9),(6,3),(7,1)). expo numbers unchanged. /review-analysis-code started
  (`.claude/logs/review-analysis-code-20261201-042850-dr-fit-stats-study.md`).

## Results & Observations
### R1 trigger chain (T3–T7c, 2026-12-01 03:53–04:10, all stages OK)
- Crossx routing UNCHANGED: region A 54 cells = 40 expo / 14 polyu / 0 interp (= 11-24). Region B: OS cells all delivered, 0 evaluations on
  the D1 ptmerge fallback (was 14); refused only SS [74,150) × |η| 2.0–2.2 (raw 43/5/48 < 50). Closure (9-η, all OS, cascade) 0.99946, signal
  0.99525; 2258 evaluations (0.13 %) capped at ε_trig = 1.
- D49 cell [52.2,74.2) × η^pair (2.0,2.2): measured plateau 0.546±0.118 → 0.060±0.016 (C/plateau 18, accepted via the D49 skip, rel. err 27 %).
### R2 high-pT PLATEAUS are statistically starved (pre-existing; NOT caused by the new samples)
- Plateau window ΔR 2–3.5 at pair pT > 52 GeV: N_eff(den) ≈ 6–20 per 9-η cell, old AND new (6.5→7.5, 6.0→7.5, 9→10, 14→17, 20→21): the
  additional samples (m < 10 GeV filters) cannot populate m ≈ pT·ΔR ≳ 100 GeV. Yet quoted plateau errors are 0.003–0.03 (binomial with
  N_eff ≈ 7 → ~0.15–0.2) → the plateau error is UNDERESTIMATED in starved cells (likely the all-pass degenerate case), which is why
  old→new "pulls" reach −10 (e.g. OS [105,150)×[1,1.5) 1.149±0.019 → 0.552±0.058). Consequence: the C/plateau screen and D49 skip are
  judged against meaningless plateaus above ~52 GeV. Not blocking the rerun (region-A routing identical); reported to the user.
- Production-consistency check (raw farm NTUPs, part01, truth-matched μ, 10–30 GeV): SS_m10_pT20 vs base pTH125_300: HLT mu4 barrel 0.857
  vs 0.861, endcap 0.944 vs 0.943, L1 identical → same trigger simulation; pT45 samples differ by a few % (boosted close pairs).
### R3 ΔR-fit statistics study (dr_fit_stats_{old,new}.csv, digest dr_fit_stats_digest.txt, detail dr_fit_stats_summary_i_ii.txt in
`plots/pp_trigger_efficiency/mc_based/dr_fit_statistics_study/`); expo = crossx primary form, "gof" = p ≥ 1e-3 (pp has no GoF gate)
- (i) OS > 74 GeV, 9-η: median N_eff(ΔR<0.2) 151 → 2232 (74–105), 33 → 1940 (105–150); N_eff(0.2–1) only 21 → 77, 5 → 10. Accepted (current
  rule) 8→7 / 6→5 of 9; GoF-ok 4→3 / 6→5 of 9: with the precision gained, expo fails GoF in most central cells (p down to 1e-244) and C runs
  away (0.33, 0.64, 2.97). 3-|η|: accepted 3/3 both bins, GoF 2/3, 1/3.
- (ii) SS, 9-η: pT 9–52 GeV now viable (accepted 9,9,9,9,7 of 9; GoF 9,9,8,7,6), 52–74: 9/9 accepted, GoF 5/9; 74–105: 7/9 acc, GoF 2/9;
  105–150: 4/9, 7/9 cells sparse. 3-|η|: all accepted up to 74 GeV (GoF 2–3/3), above: GoF 0/3, 1/3. Old SS was starved from 25.8 GeV on
  (median N_eff(ΔR<0.2) 87 → 811, 38 → 924, 16 → 1067, 8 → 557, 1 → 79).
- Physics reading: above 74 GeV the signal-window pairs live at ΔR ≲ 0.2 (2m/pT kinematics), where the statistics are now large, but the
  baseline C of a free-baseline ΔR fit is anchored by ΔR 0.2–1 (higher-mass pairs, untouched by the m<10 filters) and by a starved plateau.


### R4 reco efficiencies (Tight)
- ε^{reco,SF} inclusive: norw 0.56142(55) (11-24 0.56141), rw_smooth 0.55612, rw_interp 0.55612 (11-24 0.55608); 540/540 cells in all three
  (was 534/540). MC-only norw 0.59194 (1 cell ε = 1.017 > 1, not capped, migration-in). All migration closures vs R0 and SF-cell identities = 0.
- Split closure (rw_smooth file, ptfine3D_m_interp, nominal replica 0 vs bootstrap RMS; TH2 axes = (replica, flat cell)): inclusive +0.25 % → +0.19 %,
  χ²/cell 1.05 → 1.13 (pt_in_eta), 1.02 → 1.08 (eta_in_pt); max |cell dev| 5.86 → 0.24 and 2.71 → 0.13 (starved high-pT cells now filled);
  the few |pull| > 3 cells are the SAME cells as before (31, 70; strict: 17, 6, 0) → pre-existing. Strict closure inclusive +0.11 % unchanged.

### R5 ΔR reach of m < 10 GeV pairs (USER request 2026-12-03; diagnosis plot `diag_dr_mass_lt10_by_pair_pt.cxx` →
`dr_fit_statistics_study/dr_mass_lt10_by_pair_pt_ss_os_dr0_{2,1}.png` (linear y, user 2026-12-03; log 0–4 version removed) + `_fractions.txt`; combined mc_trig pair trees, only cut minv < 10, weighted)
- Plateau window ΔR 2–3.5: weighted fraction 0 (≤1e-5) in EVERY pair-pT bin ≥ 9 GeV, both signs → m < 10 GeV samples can never feed the
  plateau (kinematic reach ΔR_max ≈ m/√(pT_min(pT−pT_min)): 1.9 at 9–13 GeV, ≈0.5 above 74 GeV).
- ΔR 0.2–1 (anchors the free baseline C): OS 74–105 / 105–150 GeV: 3.5 % / 2.1 % of the weight (N_eff 241 / 9) → the OS gain is ≥ 96 % at
  ΔR < 0.2. SS NOT: 39 % / 26 % in 0.2–1 (N_eff 4378 / 495) — m < 10 SS pairs (different b hadrons, higher m, asymmetric legs) reach larger ΔR;
  the SS high-pT failure is the plateau + GoF, not the 0.2–1 region.

## Remaining Work
- Done items (a)–(d) MET 2026-12-01; study macro /review-analysis-code APPROVED it. 2
  (`.claude/logs/review-analysis-code-20261201-042850-dr-fit-stats-study.md`).
- The regenerated RESULT plots (trigger mc_based/, closures, reco_binned/, migration, closures) come from unchanged, previously reviewed
  macros on the new input; a /review-plot pass on the new content has NOT been run → offered to the user.
- USER decisions (evidence R1–R4): (1) SS own ΔR fits below 74 GeV (now viable) vs D2 SS-on-OS; (2) above 74 GeV keep the single-value pair ε
  (OS now fully delivered) — free-baseline ΔR fits there are not supported (GoF, C runaway, starved 0.2–1); (3) plateau screen / D49 above
  ~52 GeV judged against N_eff ≈ 7 plateaus with underestimated errors (R2); (4) hand-over M1 N_eff gate.
- Stale downstream (not rerun, by request): pp crossx (3 versions) + data/MC comparison; R_AA input; template-fit inputs (reco_seeded);
  Medium WP chain (stale since 2026-09).

## Latest Stage
2026-12-01 DONE (rerun + study); awaiting user decisions above.

## Appendix A — subagent rerun map A (verbatim, 2026-11-30)
### SECTION 1 — ORDERED RERUN MAP (pp24 fullsim FULL, nominal = Tight, as last run Nov 2026)
Notation: A=/usatlas/u/yuhanguo/workarea/dimuon_codes/Analysis ; D=/usatlas/u/yuhanguo/usatlasdata/pythia_fullsim_full_sample ;
TE=$D/mc_trig_eff ; RE=$D/reco_eff ; PT=/usatlas/u/yuhanguo/usatlasdata/dimuon_data/plots/pp_trigger_efficiency ;
PR=$D/plots/pp24_reco_effcy_plots ; NTP stem = $D/muon_pairs_pythia_fullsim_pp24_no_data_resonance_cuts<sfx>.root
All local (ROOT ACLiC, `source /usatlas/u/yuhanguo/setup.sh`); NONE uses Condor (the only Condor piece in pp trig eff is the DATA T&P NTP, pipeline_pp_trig_eff.sh Stage 1, not needed).

#### Step 0 (in progress, other agent) — NTP, 6 modes
run_pp24_full_ntp_additional_samples.sh -> _full, _mc_trig_full, _single_muon_full, _mc_trig_single_muon_full, _mc_trig_mupt4_single_muon_full, _reco_seeded_full. Old -> $D/backup/pre_additional_samples_20261124/.
Map of consumers: _mc_trig_full (pairs) -> trig Step 2/3, sanity, pair eff, closure; _mc_trig_mupt4_single_muon_full -> Tight Step 1 (D33); _mc_trig_single_muon_full -> Medium Step 1 (4.5 GeV) [UNCERTAIN: also Tight sanity? round7 sanity for pp_full Tight now reads 4 GeV file per mu4 doc l.~651]; _full (truth-seeded pairs) -> RDF fullsim hists, migration, SF cells, closures, reweight-ref truth N_g; _reco_seeded_full -> reweight MC reference (also template fit, out of scope); _single_muon_full -> RDF/single-muon reco-eff plots (pipeline Stage 8).

#### BACKUP FIRST (before anything below)
Copy (cp -a, not mv) $TE/{hists,singles_fits,dr_correction,pair_eff,closure}, $RE (top-level *.root + pair_eta_reweight/ + closure/), $D/histograms_pythia_fullsim_pp24_no_data_resonance_cuts_full.root, plots $PT/mc_based, $PT/mc_based_truth_binned, $PT/mu4/{pT_fitting,applied_eff,fit_over_data}, $PR, plus data-side $A/../.. dimuon_data/pp_2024/pair_eta_reweight/ (the data target is refilled in R1). Existing precedent dirs: $TE/backup/<tag>/, $RE/backup/<tag>/, $PT/<tag>/ (e.g. backup_fermi_invpt2_7interp_coarse_20261111). NB run_mc_trigeff_mu4_stitch.sh and the reco macros do NOT back up (they overwrite); round7/pp_fullsim drivers only back up the plot dir.

#### TRIGGER (MC) — T1..T8
T1 Step 1 + Step 2 hists (Tight)  [MC-only input; plots later compare to data]
  (a) eps_MC(pT, q.eta, charge) num/den 2D (0.1 q.eta axis via Mu4FineQEta, from 4 GeV, D33) + Step-2 dR-binned singles + per-sign pair hists.
  (b) cd $A/RDFBasedHistFilling; root -l -b -q 'FillMCTrigEffHists.cxx+("pp_full", false, true)'   (= run_pp_fullsim_trigeff_fullsample.sh:72; round7 :153 with defaults). Last nominal run 2026-11-11 01:52 (mu4 doc l.~636 "Step 1 refilled (reco, truth, pt80)").
  (c) _mc_trig_mupt4_single_muon_full.root (Step 1) + _mc_trig_full.root (pairs).
  (d) $TE/hists/mc_trig_eff_hists_pp24_full.root.
  (f) MC only. (g) ~6 min (NTP done 01:46 -> hist 01:52 on 11-11). (h) local.
  + Truth-binned twin: MCTRIGEFF_BINNING=truth same call -> $TE/hists/mc_trig_eff_hists_pp24_full_truthbin.root (run_mc_trigeff_truth_binned.sh stage 1).
  + Sanity (Physics Procedure 3.5): FillMCTrigEffHists("pp_full", false, true, false, true) -> _sanity.root. On disk 2026-09-10 = NOT part of the Nov nominal (stale since D33); plot_mc_trig_eff prints the SANITY block if present. OPTIONAL / UNCERTAIN whether user wants it.
  + Study fills NOT nominal: MCTRIGEFF_SINGLES_PT80 (_singles_pt80), MCTRIGEFF_SINGLES_QETA002 (_singles_qeta002, diagnosis), corrected_mc (throws for pp_full).
T2 MC single-muon turn-on fits (Tight)  [MC only]
  (a) eps_MC fit per (charge, 0.1 q.eta) unit, D43 form fermi_expu_wmin0p2_lmax15, FIT ONLY (D45), range [4,60], EX0, D28 forward-low-pT exclusion.
  (b) cd $A/RDFBasedHistFilling; root -l -b -q 'FitMCSinglesEffcy.cxx+("pp_full", true)'  (run_pp_fullsim_trigeff_fullsample.sh:78). Last 2026-11-12 15:29 (mu4 doc 11-12 T2 progress).
  (c) T1 hists. (d) $TE/singles_fits/single_mu_effcy_pT_fit_mc_pp24_full.root. Truth twin (MCTRIGEFF_BINNING=truth) -> _truthbin.root.
  (e) after T1. Check: 88 fits converged, at-limit counts (R16: lambda at 15 in 11/88 MC), F>1 capped (2 reco).
  (f) MC only. (h) local, minutes.
  + D44 SYSTEMATIC alt form fermi_invpt2_shift_pow: $A/plotting_codes/trig_effcy/alt_fit_study/fit_plot_mu4_alt_forms.cxx -> $TE/singles_fits/single_mu_effcy_pT_fit_mc_pp24_full_fermi_invpt2_shift_pow.root (11-11 22:47). Starts from the FROZEN D34 fits ($TE/backup/fermi_invpt2_7interp_coarse_20261111/). Not consumed by the nominal chain; UNCERTAIN whether to refit (user: systematic).
T3 Step 3 hists (Tight, OS+SS, coarse pair pT x 9 eta^pair source bins x dR zoom)  [MC only]
  (b) run_mc_trigeff_mu4_stitch.sh stage 1: FillMCTrigEffHists("pp_full", true, true). (c) _mc_trig_full.root + T2 fit file (inverse weights 1/(eps1 eps2)).
  (d) $TE/hists/mc_trig_eff_hists_pp24_full_step3.root (check key h_mc_dr_os_zoom_vs_pt_eta_num + mu4_eff_form == fermi_expu_wmin0p2_lmax15_fit_only). (g) ~12 min (11-12 15:33->15:45).
  NO Step 4 for pp (D48: FillMCTrigEffHists throws for pp keys, FillMCTrigEffHists.cxx:~664).
T4 Plateau map + Step 1-3 plots
  (b) stage 2: cd $A/plotting_codes/trig_effcy/mc_based; root -l -b -q 'plot_mc_trig_eff.cxx+("pp_full", true)'.
  (d) $TE/dr_correction/dr_correction_plateaus_pp24_full.root (key h_step3_os_plateau) + plots $PT/mc_based/{step1_singles, step1_sanity_check, step2_dr_binned_singles, step3_dr_correction}.
  (f) plots read data T&P (Step-1 MC-vs-data panels) -> data+MC plots; plateau product MC only. Must precede T5 (fit_dr_corrections WARNS, not throws, if plateau file older than Step-3 hists: fit_dr_corrections.cxx:576-583).
T5 Step-3 dR fits  [MC only]
  (b) stage 3: for g in nocorr_9eta nocorr; m in expo polyu_fixedRp interp; s in os ss: root -l -b -q 'fit_dr_corrections.cxx+("pp_full", true, 3, "<m>", "<s>", "<g>")'.
  (d) $TE/dr_correction/dr_correction_fits_pp24_full_step3_<m>_<s>_<g>.root (12 files; key h_step3_fit_ok).
  T5b stage 4 plots: plot_dr_correction_fits.cxx+("pp_full", true, 3, m, g, v in dr0_1|dr0_2) -> $PT/mc_based/step3_dr_fit/{9,3}_paireta_bin/<m>/{,dR0_2/}.
T6 Single-value pair efficiency (region B)  [MC only]
  (b) stage 5: cd $A/RDFBasedHistFilling; root -l -b -q 'FillMCTrigEffPairEff.cxx+("pp_full", true)'. (c) _mc_trig_full.root + T2 fit (for K). (d) $TE/pair_eff/pair_trig_eff_pp24_full.root (key provenance). Prints REFUSED cells (raw < 50).
  Optional tables: run_mc_trigeff_pair_eff.sh Stage 4 write_pair_trig_eff_tables("pp_full", true) -> $PT/mc_based/single_value_pair_eff_tables/*.csv [UNCERTAIN path; last 09-08]. Stage 3 disabled.
T7 MC closure  [MC + DATA T&P fit (diagnostic numerator and hybrid SF)]
  (b) stage 6: FillMCTrigEffClosure.cxx+("pp_full", true, "<g>") for g in nocorr_9eta nocorr. (c) T2, T5, T6 + data fit pp_2024/trg_effcy_pT_fitting_to_fermi_expu_wmin0p2_lmax15/ (FillMCTrigEffClosure.cxx:368-372).
  (d) $TE/closure/mc_trig_eff_closure_pp24_full_{nocorr_9eta,nocorr}.root (key h_closure_all_os_den, form stamp). Loads PairTrigEffCrossxEvaluator -> SAME throws as crossx (region-A no-curve throw for nocorr_9eta; kMaxFallbackCells).
  T7b stage 7 plots: plot_mc_trig_eff_closure + plot_mc_trig_eff_closure_eta_mass (+ "crossx_hybrid") -> $PT/mc_based/closure/{9,3}_paireta_bin/...
  T7c stage 8: plot_dr_fit_compr_3_vs_9_paireta("pp_full",true), plot_mc_trig_eff_closure_compr_3_vs_9_paireta(true), plot_mc_trig_eff_closure_compare("pp_full",true) -> $PT/mc_based/step3_dr_fit/compr_3_vs_9_paireta_bin/, $PT/mc_based/closure/compr_3_vs_9_paireta_bin/.
  ==> T3..T7c = ONE command: `bash $A/pipelines/run_mc_trigeff_mu4_stitch.sh` (defaults PTVAR=coarse MU4FORM=interp GROUPINGS="nocorr_9eta nocorr"; LOG_DIR default pipelines/logs_mu4_fine_qeta_interp_coarse). Last full live run 2026-11-15 FIRST_STAGE=2 23:0x-23:25 (~25 min); stage 1 ~12 min extra.
T8 Truth-binned chain (comparison deliverable, MC only)
  (b) `bash $A/pipelines/run_mc_trigeff_truth_binned.sh` (all stages; MCTRIGEFF_BINNING=truth internal). Stages: Step1, FitMCSinglesEffcy, Step3, plateau, dR fits nocorr only (3 |eta|), pair eff, closure nocorr, stage 8 plot_mc_trig_eff_truth_vs_reco (reads live reco chain => run AFTER T7).
  (d) $TE/{hists,singles_fits,dr_correction,pair_eff,closure}/*_truthbin*; plots $PT/mc_based_truth_binned/. Last 2026-11-12 16:0x-16:37.
T9 mu4 single-muon plots (data+MC)
  plot_mu4_singles_qeta_split.cxx (mc_based/; `root -l -b -q 'plot_mu4_singles_qeta_split.cxx+'`) -> $PT/mc_based/step1_singles/... (split PNGs; $PT/mu4/pT_fitting/mc_pp24_full = symlinks there);
  plot_pp24_mu4_applied_eff.cxx (trig_effcy/; `root -l -b -q 'plot_pp24_mu4_applied_eff.cxx+()'`) -> $PT/mu4/{applied_eff,fit_over_data}; plot_mc_singles_2d_effcy.cxx+("pp_full", true, 24) (2D maps, round7 l.222); write_mc_pair_statistics_tables.cxx+("pp_full", true, 24) (count tables; round7 l.245 — NOT the closed _projected one). Data+MC (read data fit + MC fit).
  Study/diagnosis producers (NOT nominal; rerun only if wanted): alt_fit_study/* (incl. fit_form_impact_metrics), pt80_study, qeta002_study, diag_pair_eta_fwd_plateau.cxx, diag_dr_cell_failed_fit.cxx, plot_mu4_qeta_edge_vs_pt_diagnosis.cxx.
MEDIUM WP (systematic): Step1 hists + singles fit current (11-11/11-12); Medium Step 3 / dR fits / pair eff / closure are STALE since 2026-09 (8 GeV axis; Medium crossx throws) — pre-existing; mu4_stitch driver is Tight-only. If wanted: FillMCTrigEffHists("pp_full", false/true, false), FitMCSinglesEffcy("pp_full", false), then Step3 + plot_mc_trig_eff("pp_full", false) + fit_dr_corrections("pp_full", false, ...) (run_dr_correction_fits.sh SAMPLES=pp_full WPS=medium) + FillMCTrigEffPairEff("pp_full", false) + closure. USER decision (not part of Nov nominal).
NOT to run: *_crossterm (Pb+Pb-doc cross-check, branch pp_crossterm_check unmerged); _pt4bin / _ptfine / _mu4fitonly alt chains (archived, need ALLOW_ALT_CHAIN=1); corrected_mc (throws for pp_full); Step 4 pp (throws).
DATA-side trigger inputs (NOT rerun; unaffected by MC): data T&P hists + fits pp_2024/trg_effcy_pT_fitting_to_fermi_expu_wmin0p2_lmax15/ (SingleMuEffcyPtTurnOnFitter, pipeline_pp_trig_eff.sh Stage 6). Open R7: data T&P hists (09-09) older than data ntuple (10-13), +0.09 % probes.

#### RECO — R0..R8 (macros in $A/plotting_codes/reco_effcy/{reco_binned,bin_migration}; env switch PAIR_RECO_EFF_RW = unset(norw) | rw_smooth | rw_interp drives filler+builder+plotters together, pair_reco_eff_sample_cfg.h:33-35,186-193; pp_full only)
R0 RDF fullsim hist filling (prerequisite: closure legs of the migration filler + legacy reco-eff/det-resp plots + MC side of data/MC comparison)
  (a) truth/reco 3D legs h_truth_{dr,minv}_effcy_vs_..._op{_pass_signal_truth,_pass_<wp>_and_signal_truth_and_reco}, _nogap twins, det response.
  (b) pipeline_pythia_fullsim_pp.sh Stage 5: `cd $A/RDFBasedHistFilling; root -l -b` + `.L RDFBasedHistFillingPythiaFullsim.cxx+` + `{RDFBasedHistFillingPythiaFullsim fs; fs.is_test_sample=false; fs.Run();}`; i.e. `SKIP_NTP=1 bash pipelines/pipeline_pythia_fullsim_pp.sh full` runs Stage 0 preflight + 4 validate + 5 + 6 validate + 7-9 plots (Stage 5 backs up the hist file to $D/backup/). Last run 2026-10-13 12:51 (_nogap added).
  (c) NTP _full.root (+ _single_muon_full for Stage 8 plots). (d) $D/histograms_pythia_fullsim_pp24_no_data_resonance_cuts_full.root (validation key h_pair_pt_single_b_pass_tight).
  (f) MC only. (g) UNCERTAIN (not documented). (h) local.
  Stages 7-8 plots (PythiaFullsimRecoEffPlotter -> $D/plots/pp24_reco_effcy_plots/, pp24_det_resp_plots/; plot_single_muon_reco_effcy("pp","default",true,false) -> $D/plots/pp24_single_muon_reco_effcy/) = legacy truth-binned reco-eff / det-response / single-muon views, MC only. Stage 9 = plot_pythia_fullsim_kn_pt_crossx(false,true) + make_kn_contributor_table(false) (statistics plot; default entry does NOT run the closed projected part).
  Legacy truth-binned pair eps(pT, eta^pair, dR): build_pp24_fullsim_pair_reco_eff.C -> $RE/pair_reco_eff_pp24_full.root (2026-10-06); NOT consumed by the crossx any more (RDFBasedHistFillingPP.cxx:339-345 "REPLACES the truth-binned eps_reco ... PairRecoEffEvaluator.h"); views plot_pp24_fullsim_pair_reco_eff{,_views}.cxx -> $PR/tight/signal_region/all_os/vs_*. UNCERTAIN whether the user wants these refreshed (not part of Nov nominal).
R1 Reweight DATA TARGET  [DATA + current trigger (needs T2,T5,T6 MC products via the crossx hybrid + data T&P fits)]
  (b) cd reco_binned; root -l -b -q 'fill_pp24_data_pair_eta_reweight_target.C+(true)'. (c) pp24 data NTP (2mu4 _mindR_0_02), PairTrigEffCrossxEvaluator. (d) /usatlas/u/yuhanguo/usatlasdata/dimuon_data/pp_2024/pair_eta_reweight/pair_eta_reweight_target_pp24_2mu4.root (11-23 18:05). (e) AFTER the trigger chain (w_trig = crossx hybrid weight, reweighting doc §3a). Data NTP itself unchanged; only the trigger weight changes.
R2 Reweight MC REFERENCE  [MC only]
  (b) root -l -b -q 'fill_pp24_fullsim_pair_eta_reweight_ref.C+(true)'. (c) _reco_seeded_full.root (reco OS, x SF1SF2 SF_2024) + _full.root (truth T for N_g). (d) $RE/pair_eta_reweight/pair_eta_reweight_ref_pp24_full_tightWP.root (11-23 18:05).
R3 Weight builder (rw_smooth + rw_interp)  [data/MC ratio -> data+MC]
  (b) root -l -b -q 'build_pp24_pair_eta_reweight.cxx+(true)'. (c) R1, R2. (d) $RE/pair_eta_reweight/pair_eta_reweight_weights_pp24_full_tightWP_{rw_smooth,rw_interp}.root + plots $PR/tight/signal_region/all_os/reco_binned/pair_eta_reweight/pair_eta_reweight_tightWP_{rw_smooth,rw_interp}.png + report txt. Procedure constants: kMergeFromPtBin=4 (build_pp24_pair_eta_reweight.cxx:62), sigma_r/r <= 10 %, gap A<0.8, 2 sigma breakpoints (D7-D10). Tight weight used for both WPs.
R4 Migration cells x 3 versions  [MC only for norw; rw versions = MC x data-derived weight]
  (b) cd bin_migration; for v in "" rw_smooth rw_interp: `PAIR_RECO_EFF_RW=$v root -l -b -q 'fill_pp24_fullsim_pair_bin_migration.C+'`. (c) _full.root sign2 + R0 hist file (closure, THROWS on mismatch) + (rw) R3 weights. (d) $RE/pair_bin_migration_pp24_full{,_rw_smooth,_rw_interp}.root (11-23 22:11-22:15). (g) ~1-2 min each.
R5 MC-only reco-binned product x 3  (b) cd reco_binned; per v: `PAIR_RECO_EFF_RW=$v root -l -b -q 'build_pp24_fullsim_pair_reco_eff_reco_binned.C+'`. (d) $RE/pair_reco_eff_reco_binned_pp24_full{,_rw_smooth,_rw_interp}.root. Guard: throws if migration file older than NTP (build...C:114-119), definition/binning TNamed checks, re-closure vs R0 hist file.
R6 SF cells x 3 (SF_2024)  (b) per v: `PAIR_RECO_EFF_RW=$v root -l -b -q 'fill_pp24_fullsim_pair_reco_sf_cells.C+'`. (c) _full.root + same-version migration file (identity enforced -> throw). (d) $RE/pair_reco_sf_cells_pp24_full{,_rw_smooth,_rw_interp}.root (11-24 11:19-11:21).
R7 SF-corrected CROSSX product x 3  (b) per v: `PAIR_RECO_EFF_RW=$v root -l -b -q 'build_pp24_fullsim_pair_reco_eff_reco_binned.C+(true)'`. (d) $RE/pair_reco_eff_reco_binned_sf_pp24_full{,_rw_smooth,_rw_interp}.root (= crossx input, RDFBasedHistFillingPP.cxx:391-393; unsuffixed = norw = R_AA input, D2). 
R8 Reco plots + closures
  plots: per v, `PAIR_RECO_EFF_RW=$v root -l -b -q 'plot_pp24_fullsim_pair_reco_eff_reco_binned.cxx+(true)'` and (false) for Medium (WP systematic), `PAIR_RECO_EFF_RW=$v root -l -b -q 'plot_pp24_fullsim_pair_bin_migration.cxx+(true)'`/(false) -> $PR/<wp>/signal_region/all_os/{,rw_smooth/,rw_interp/}{reco_binned,bin_migration}/ (incl. migration_ratio/).
  closures (Tight only, MC; rw prior from R3): env UNSET; for rw in rw_smooth rw_interp, strict in false true: `root -l -b -q 'fill_pp24_fullsim_reco_eff_split_closure.C+(true, <strict>, true, "<rw>")'` -> $RE/closure/pair_reco_eff_split_closure_pp24_full_tightWP{,_strict_same_sample}_ptfine_<rw>.root; plots `plot_pp24_fullsim_reco_eff_split_closure.cxx+(true, <strict>, true, "<rw>", <nom_prior>)` (nom_prior=true -> closure/norw/) -> $PR/tight/signal_region/all_os/reco_binned/closure/{rw_smooth,rw_interp,norw}/{strict,split}/.
  /review-plot applies to these result plots (open item in reweighting doc).
NOT to rerun: build_pbpb_reco_eff_scaled_placeholder.C (Pb+Pb placeholder frozen on $RE/backup/sf2022_coarse_20261013/, pp_crossx doc §4); overlay builders; F4/F8 smoothness/sf-decomposition investigation macros (fill_pp24_data_pair_eta_smoothness.C, fill_pp24_fullsim_pair_eta_smoothness_closure.C, fill_pp24_data_sf_decomposition.C, table_pp24_sf_decomposition.cxx, syst_pp24_pair_eta_within_cell_shape.cxx, plot_pp24_fullsim_muon_reco_sf_vs_qeta.C) unless the user asks (UNCERTAIN: syst_... is the within-cell-shape systematic R4 of reco-binned doc).

#### ORDER / DAG (summary)
NTP(6 modes) -> [T1 Step1(+truth twin)] -> T2 FitMCSinglesEffcy(+truth) -> run_mc_trigeff_mu4_stitch.sh (T3 Step3 -> T4 plateau/plots -> T5 dR fits x{9eta,3eta}x{os,ss}x3 forms -> T5b fit plots -> T6 pair eff -> T7 closure x2 -> plots -> compr) -> T8 run_mc_trigeff_truth_binned.sh (its stage 8 needs T7) -> T9 mu4 plots.
NTP -> R0 RDF fullsim hists (independent of trigger; can run in parallel with T1-T9: different outputs) -> R2 MC ref (needs only NTP; parallel OK).
Trigger T2+T5+T6 DONE -> R1 data target (crossx hybrid trigger weight) -> R3 weights -> R4 migration x3 -> R5 MC-only product x3 -> R6 SF cells x3 -> R7 SF product x3 -> R8 plots + closures.
(norw R4/R5/R6/R7 need only R0 + NTP, so the norw chain can start before R1-R3; rw chains need R3.)
Downstream (NOT in this map, but stale after it): pp crossx run_crossx_hist_filling_pp24.sh [norw rw_smooth rw_interp] + Stage 6-8 plots; MC-data comparison (needs R0 _nogap); R_AA input (unsuffixed file); template fit inputs (reco_seeded).
MC-only vs data+MC: T1,T2,T3,T5,T6, R0,R2,R4(norw),R5(norw) = MC only. Data+MC: T4 plots & T9 plots (MC vs data panels), T7 closure (data T&P fit as diagnostic numerator + region-B SF of the hybrid), R1 (data), R3 (data/MC), R4-R7 rw versions (data-derived weights), R6/R7 SF_2024 (= data/MC muon SF map from MuonRecoSFMap.h, not analysis data).

#### CLOSED SIZING STUDIES — must NOT be rerun on the new sample (hand-over item 4)
- plotting_codes/trig_effcy/mc_based/mc_pthat_slice_mass_statistics.cxx (hand-over: throws) -> plots $PT/mc_pthat_slice_mass_stats{,_medium}.
- plotting_codes/trig_effcy/mc_based/mc_request_stats_boost.cxx — THROWS if the input tree's UserInfo has TNamed pp24_full_samples (mc_request_stats_boost.cxx:102-104); use backup or _baseonly file.
- write_mc_pair_statistics_tables_projected + Utilities/PtHatKn45ProjectedStats.h + plot_pythia_fullsim_kn_pt_crossx_projected() (plot_pythia_fullsim_kn_pt_crossx.cxx:1063-1070; pipeline Stage 9 default entry does NOT call it).
- Also study-only (not sizing, but not nominal): *_crossterm, _pt4bin, _ptfine, _mu4fitonly, corrected_mc, signal_leg_spectra (D24), alt_fit_study, pt80, qeta002.
- Hand-over item 1 (M1): PairTrigEffEvaluator MinCellPairs=50 RAW gate (PairTrigEffEvaluator.h:284), same in FillMCTrigEffPairEff REFUSED list + table macros: decision pending (N_eff); with boosted samples raw counts no longer measure precision (weights x1/28 in 125-300, x1/89 in 70-125 GeV).

#### GUARDS THAT WILL / MAY FIRE
1. Freshness/artefact checks in drivers: run_mc_trigeff_mu4_stitch.sh check_artifact (mtime >= stage start + key) and check_form (mu4_eff_form == Mu4Stitch::FormToken -> fermi_expu_wmin0p2_lmax15_fit_only); truth chain check_truth_artifact (stamp "truth"); round7 val_file; pipeline_pythia_fullsim_pp.sh require_fresh + hist_filled(h_pair_pt_single_b_pass_tight).
2. fit_dr_corrections: WARNING (not fatal) if plateau file older than Step-3 hist (fit_dr_corrections.cxx:576-583) -> always run plot_mc_trig_eff between Step 3 and the fits (driver does).
3. DrCorrectionCrossxEvaluator::CheckMu4Form (DrCorrectionCrossxEvaluator.h:154, :423): Step-3 / fit form stamp must match the singles fit file -> T2 must precede T3.
4. Crossx/closure hybrid load: region-A cell with neither primary nor interp -> THROW (DrCorrectionCrossxEvaluator.h:263); split-edge/stale-fit checks (PairTrigEffCrossxEvaluator.h:99-127); region-B second refused cell -> THROW (kMaxFallbackCells=1, :78,:162); a refused cell with fallback not delivered -> THROW (:177-182).
5. FillMCTrigEffHists: missing _mupt4 file THROWS (FillMCTrigEffHists.cxx:767); Step 4 for pp THROWS; corrected_mc + pp_full THROWS; qeta002/pt80 flags Step-1-only.
6. Reco builder: "cell file is OLDER than the ntuple -- refill it" (build_pp24_fullsim_pair_reco_eff_reco_binned.C:118) -> fires for every migration/SF-cells file until refilled after the NTP (hand-over item 6). Migration filler THROWS if N[T]/N[TR] differ from the RDF hist file legs (fill_pp24_fullsim_pair_bin_migration.C, closure section) -> R0 must be rerun first. SF-cells filler THROWS if unweighted cells != same-version migration file. Builder checks 'reweight' TNamed; evaluator want_rw marker; crossx checks pair_reco_eff_version TNamed.
7. Closure plotter throws if PAIR_RECO_EFF_RW is set (plot_pp24_fullsim_reco_eff_split_closure.cxx:113-114); split-closure filler is Tight-only.
8. pipeline_pythia_fullsim_pp.sh Stage 0 (full): all 6 base slices + all 7 additional samples in the farm, 6 AMI files in ami_info_PDF (additional samples' AMI = ami_info_PDF_e8631_filtered, checked inside PythiaAlgCoreT at NTP time, not here).
9. NO downstream sample-record check: no trig/reco product verifies that its NTP contains the additional samples (only mc_request_stats_boost reads pp24_full_samples). Freshness (mtime) is the only protection -> the reco builder mtime guard is the only automatic one; trigger products rely on the drivers' stage-start mtime checks.
10. BayesDivide empty-graph hazard (Mu4FineQEta.h:339, HistFillUtils.h:67,107) with event-varying weights: check Step-1 graphs non-empty (hand-over item 3) — nothing throws automatically.
11. Filter-edge weight mixing near pair pT 45 GeV / m 10 GeV (hand-over item 5): look for error-bar discontinuities.
- CORRECTION/UNCERTAIN (checked 2026-11-30): mc_pthat_slice_mass_statistics.cxx has NO explicit pp24_full_samples / additional-sample guard (grep empty); its GetPathInfo calls (:629, :842) are input-file stat checks. The hand-over's "(throws)" could not be confirmed -> do NOT rely on it refusing; simply do not run it. mc_request_stats_boost.cxx DOES throw (:102-104).
- Sanity mode input: FillMCTrigEffHists uses singles_file_pt4 for Step-1 products (:763-765); whether the do_sanity pass reads the 4 GeV or 4.5 GeV singles file for pp_full Tight is UNCERTAIN (mu4 doc says "do_sanity / MCTRIGEFF_NO_GAPCUT pp_full Tight passes now read the 4 GeV file"). Sanity product on disk is 2026-09-10 (not refreshed in Nov) -> not part of the Nov nominal.
#### STATUS: scratch doc complete (2026-11-30).

## Appendix B — subagent rerun map B (verbatim, 2026-11-30)
### Rerun map B (output side) - pp24 fullsim FULL MC efficiency products
Written 2026-11-30 ~23:35. D=/usatlas/u/yuhanguo/usatlasdata/pythia_fullsim_full_sample  A=Analysis (workarea)

#### 0. State of NTP inputs RIGHT NOW (IMPORTANT)
- NTP is being (re)run RIGHT NOW (other session / run_pp24_full_ntp_additional_samples.sh): logs D/logs/ntp_additional_20261124/{ntp_full,ntp_mc_trig_full}.log (mtime 23:29, at "event 1250000 / 1879994").
- Only 2 of 6 mode files exist at top level of D: muon_pairs_..._full.root (23:28) and ..._mc_trig_full.root (23:29) -> PARTIAL/being written (4.16/4.32 GB; old were 3.03/3.11 GB).
- hists_pythia_ntuple_processing_*_full.root and *_mc_trig_full.root are 466/482 B stubs (21:09) = in-progress.
- Other 4 modes (single_muon, mc_trig_single_muon [?], mc_trig_mupt4_single_muon, reco_seeded) are NOT at top level; their previous versions are in D/backup/pre_additional_samples_20261124/ (backup made 2026-11-30 21:08):
  muon_pairs_*_full.root(09-10), _mc_trig_full(09-10), _mc_trig_mupt4_single_muon_full(11-11), _mc_trig_single_muon_full(09-10), _reco_seeded_full(10-16), _single_muon_full(09-10)
  => the 6 modes = {full, single_muon, mc_trig, mc_trig_single_muon, mc_trig_mupt4_single_muon, reco_seeded}
- Obsolete dir (skip): D/mc_trig_eff_coarse_q_eta_bin_obsolete/

#### 1. NTP driver (the 6 modes)  [producer of ALL inputs]
- A/pipelines/run_pp24_full_ntp_additional_samples.sh : backs up old outputs to D/backup/pre_additional_samples_20261124/, then runs 6 modes 2-in-parallel (shared ACLiC .so md5 guard); in NTupleProcessingCode/:
  _full -> run_pythia_fullsim_full_sample.sh ; _mc_trig_full -> run_pythia_fullsim_mc_trig_full_sample.sh ; _single_muon_full -> run_pythia_fullsim_single_muon_full_sample.sh ;
  _mc_trig_single_muon_full -> run_pythia_fullsim_single_muon_mc_trig_full_sample.sh ; _mc_trig_mupt4_single_muon_full -> run_pythia_fullsim_single_muon_mc_trig_mupt4_full_sample.sh (xrootd, needs grid proxy) ; _reco_seeded_full -> run_pythia_fullsim_full_sample_reco_seeded.sh
- Old/other drivers (July): pipeline_pythia_fullsim_pp.sh (Stage1-3 NTP, 5 RDF hist fill, 7-9 plots, 10 mc trig chain; ENABLE_MC_TRIG_EFF=1), run_pp_fullsim_trigeff_fullsample.sh (old Task-2 chain, SUPERSEDED by round7/mu4_stitch) 
- Tracking doc w/ hand-over: A/docs/tracking/pp24_fullsim_additional_highpt_ss_samples.md (section "Hand-over: decisions for the trigger/reco-efficiency rerun": M1 PairTrigEffEvaluator N_eff gate decision; BayesDivide empty graph check; closed sizing studies do not rerun; "reco-binned builder's mtime guard enforces refill").
- NOTE: NTP is IN PROGRESS at 23:29 for 2 modes (full, mc_trig); other 4 not started; run_one writes ntp<suffix>.log in D/logs/ntp_additional_20261124/ (only ntp_full.log, ntp_mc_trig_full.log exist). status.txt empty.

#### 2. MC TRIG-EFF products (pp24 full) in D/mc_trig_eff/  (mtimes = last Nov build)
 hists/        mc_trig_eff_hists_pp24_full.root (11-11 01:52, Step1) ; _singles_pt80 (11-11 01:56) ; _singles_qeta002 (11-09) ; _step3 (11-12 15:45) ; _step3_crossterm (11-15 23:20) ; _truthbin (11-11 01:53) ; _truthbin_step3 (11-12 16:08) ; _medium_wp (11-11 19:21), _sanity (09-10)
 singles_fits/ single_mu_effcy_pT_fit_mc_pp24_full.root (11-12 15:29) ; _truthbin ; _medium_wp ; _pt80 ; _fermi_* form variants (11-11 20:54..23:44; study alternatives; default form fermi_expu_wmin0p2_lmax15)
 dr_correction/ dr_correction_fits_pp24_full_step3_{expo,interp,polyu_fixedRp}_{os,ss}_nocorr{,_9eta}.root (11-15 23:10) ; *_expo_enh/polyu_enh/polyu_enh_rp05 *_crossterm (11-15 23:25-28) ; _truthbin_* (11-12) ; dr_correction_plateaus_pp24_full{,_crossterm,_truthbin}.root
 pair_eff/     pair_trig_eff_pp24_full.root (11-15 23:15) ; _truthbin (11-12) ; _medium_wp (09-08 STALE old)
 closure/      mc_trig_eff_closure_pp24_full_nocorr{,_9eta}.root (11-15 23:16/23:19) ; _truthbin_nocorr (11-12) ; _signal_leg_spectra (11-10)
 Medium WP leftovers (medium_wp_*, 09-08/09-10, pt4bin 08-xx) are OLD/obsolete vintages: NOT part of Nov chain (UNCERTAIN whether to refresh).

#### 3. RECO-EFF products (pp24 full) in D/reco_eff/  (all derived from NTP modes _full [truth-seeded nominal], _reco_seeded_full, and data)
All in A/plotting_codes/reco_effcy/ ; run from the macro's own dir; all "Tight" = arg true. env PAIR_RECO_EFF_RW = rw_smooth|rw_interp|unset(norw) selects version/suffix.
 R0 (precursor; reads NTP _full) RDFBasedHistFillingPythiaFullsim (Stage 5 of pipeline_pythia_fullsim_pp.sh: `.L RDFBasedHistFillingPythiaFullsim.cxx+ ; fs.is_test_sample=false; fs.Run()`) -> D/histograms_pythia_fullsim_pp24_no_data_resonance_cuts_full.root (10-13; STALE vs new NTP; ALSO the build_* macros RE-CLOSE against the RDF legs of this file => MUST be refilled BEFORE R4/R5; "mtime guard")
 R1 [reads DATA pp24 2mu4 + MC trig-eff products] reco_binned/fill_pp24_data_pair_eta_reweight_target.C+(true) -> dimuon_data/pp_2024/pair_eta_reweight/pair_eta_reweight_target_pp24_2mu4.root (11-23). Needs the FINAL MC trig products (dR fits nocorr_9eta, pair_eff, singles fits) => must come AFTER section 2 chain. Reads data -> NOT an MC-only product.
 R2 [reads NTP _reco_seeded_full + _full] reco_binned/fill_pp24_fullsim_pair_eta_reweight_ref.C+(true) -> D/reco_eff/pair_eta_reweight/pair_eta_reweight_ref_pp24_full_tightWP.root (11-23 18:05)
 R3 [R1+R2] reco_binned/build_pp24_pair_eta_reweight.cxx+(true) -> pair_eta_reweight_weights_pp24_full_tightWP_{rw_smooth,rw_interp}.root (11-23 22:40)
 R4 [NTP _full + R3 weights] bin_migration/fill_pp24_fullsim_pair_bin_migration.C+  x3 versions (PAIR_RECO_EFF_RW unset / rw_smooth / rw_interp) -> reco_eff/pair_bin_migration_pp24_full{,_rw_smooth,_rw_interp}.root (11-23 22:11-22:15)
 R5 reco_binned/build_pp24_fullsim_pair_reco_eff_reco_binned.C+ (MC only, x3 versions) -> pair_reco_eff_reco_binned_pp24_full{,_rw_smooth,_rw_interp}.root  (**3D bin-by-bin reco eff, D11**)
 R6 [NTP _full] reco_binned/fill_pp24_fullsim_pair_reco_sf_cells.C+  x3 -> pair_reco_sf_cells_pp24_full{,_rw_*}.root (11-24 11:19-11:21)
 R7 build_pp24_fullsim_pair_reco_eff_reco_binned.C+(true) (SF mode) x3 -> pair_reco_eff_reco_binned_sf_pp24_full{,_rw_*}.root  (**pp crossx input, SF_2024**)
 R8 closures [NTP _full]: reco_binned/fill_pp24_fullsim_reco_eff_split_closure.C+(true,[strict],..., rw_version?) -> reco_eff/closure/pair_reco_eff_split_closure_pp24_full_tightWP{,_strict_same_sample}_ptfine_{rw_smooth,rw_interp}.root (11-23 22:18-22:20; only rw versions exist; norw closures were deleted/backed up to reco_eff/backup/norw_d7_20261123)
 R9 plots (PNG only; read R4/R5/R8): bin_migration/plot_pp24_fullsim_pair_bin_migration.cxx+(true|false), reco_binned/plot_pp24_fullsim_pair_reco_eff_reco_binned.cxx+(true|false), reco_binned/plot_pp24_fullsim_reco_eff_split_closure.cxx+(true,<strict>,true,"rw_smooth",<nom_prior>) -> D/plots/pp24_reco_effcy_plots/{tight,medium}/...
 Older/legacy 3D (NOT refreshed in Nov): reco_eff/pair_reco_eff_pp24_full.root (10-06; build_pp24_fullsim_pair_reco_eff.C; superseded by R5? UNCERTAIN, plot_pp24_fullsim_pair_reco_eff{,_views}.cxx read it), reco_eff/pbpb_reco_eff_scaled_placeholder.root (10-13; FROZEN by D1 of pp_crossx_propagation_202611: do NOT rebuild; anchored on backup/sf2022_coarse_20261013).
 Single-muon reco eff (PNG only): plotting_codes/reco_effcy/plot_single_muon_reco_effcy.cxx+("pp","default",true,false) reads NTP _single_muon_full -> D/plots/pp24_single_muon_reco_effcy/ (last 10-06). fill/plot_pp24_fullsim_muon_reco_sf_vs_qeta.C (Oct 29; reads NTP; SF diagnostic).
 Det response + reco-eff 1D plots: PythiaFullsimRecoEffPlotter.cxx (pl(true); pl.is_test_sample=false; pl.Run()) reads D/histograms_..._full.root -> D/plots/pp24_reco_effcy_plots/.. and pp24_det_resp_plots (last 07-20/10-06): only if user wants.

#### 4. Trig-eff producers (A = Analysis; all pp_full, Tight=true unless noted; macros ACLiC from their dir)
 T1 [NTP _mc_trig_mupt4_single_muon_full (Tight Step1, 4 GeV) ; Medium Step1 uses _mc_trig_single_muon_full] A/RDFBasedHistFilling/FillMCTrigEffHists.cxx+("pp_full", false, true)  -> hists/mc_trig_eff_hists_pp24_full.root  (Step1/2). Medium: (...,false,false) -> _medium_wp. Last Nov-11 (01:52 / 19:21). Not in any driver script for the 0.1 q*eta / D33 vintage: it was run ad hoc (UNCERTAIN exact args beyond the pattern shown in run_mc_trigeff_truth_binned.sh stage 1 = same call with MCTRIGEFF_BINNING=truth).
 T2 FitMCSinglesEffcy.cxx+("pp_full", true) [Medium: false] -> singles_fits/single_mu_effcy_pT_fit_mc_pp24_full{,_medium_wp}.root (last 11-12 15:29). Reads T1 (throws if Step-1 pT threshold TNamed differs).
 T3 [NTP _mc_trig_full] FillMCTrigEffHists.cxx+("pp_full", true, true) (Step 3; no Step4 for pp since D48) -> hists/mc_trig_eff_hists_pp24_full_step3.root.  Needs T2.
 T4 plot_mc_trig_eff.cxx+("pp_full", true)  (A/plotting_codes/trig_effcy/mc_based) -> dr_correction/dr_correction_plateaus_pp24_full.root + Step1-3 PNG (D40: plots directly in dimuon_data/plots/pp_trigger_efficiency/mc_based/). Medium plots: plot_mc_trig_eff("pp_full", false) -> mc_based_medium.
 T5 fit_dr_corrections.cxx+("pp_full", true, 3, m, s, g) for g in {nocorr_9eta, nocorr} x m in {expo, polyu_fixedRp, interp} x s in {os, ss} (12 fits) -> dr_correction_fits_pp24_full_step3_<m>_<s>_<g>.root (11-15 23:10). T6 plot_dr_correction_fits.cxx+(..."dr0_1"|"dr0_2") PNG only.
 T7 [NTP _mc_trig_full] FillMCTrigEffPairEff.cxx+("pp_full", true) -> pair_eff/pair_trig_eff_pp24_full.root (11-15 23:15) (single-value pair eff; hand-over item M1: N_eff gate decision BEFORE/at this refill; REFUSED list there).
 T8 [NTP _mc_trig_full] FillMCTrigEffClosure.cxx+("pp_full", true, g) g in {nocorr_9eta, nocorr} -> closure/mc_trig_eff_closure_pp24_full_<g>.root ; plots plot_mc_trig_eff_closure{,_eta_mass}.cxx+, plot_dr_fit_compr_3_vs_9_paireta, plot_mc_trig_eff_closure_compr_3_vs_9_paireta.cxx+(true), plot_mc_trig_eff_closure_compare.cxx+("pp_full",true).
   T3..T8 = ONE driver: A/pipelines/run_mc_trigeff_mu4_stitch.sh  (defaults PTVAR=coarse MU4FORM=interp = the only live chain; FIRST_STAGE=1 does Step3..8; Nov-15 run used FIRST_STAGE=2 because Step 3 was already fresh). Logs default -> A/pipelines/logs_mu4_fine_qeta_interp_coarse/ (files there are the 2026-11-11 vintage; NO log found for the 2026-11-15 FIRST_STAGE=2 run -> UNCERTAIN where it logged).
 T9 truth-binned parallel chain (MCTRIGEFF_BINNING=truth): A/pipelines/run_mc_trigeff_truth_binned.sh (stages 1-8; reads _mc_trig_mupt4_single_muon_full? [Step1 Tight] + _mc_trig_full) -> *_truthbin* products (hists 11-11/11-12, singles fit 11-12, dr fits/plateaus 11-12, pair_eff truthbin 11-12, closure truthbin 11-12) + plots/pp_trigger_efficiency/mc_based_truth_binned/. Logs: A/pipelines/logs_truth_binned/ (11-11 vintage).
 T10 Medium WP: only Step1 (hists_medium_wp 11-11 19:21) + singles fit _medium_wp (11-12) were refreshed in Nov; medium Step3/dR/closure/pair_eff medium products are Sep/Aug vintage (obsolete coarse-q-eta era) -> UNCERTAIN whether a Medium full chain is wanted; mu4_stitch hardcodes Tight.
 T11 (data+MC consumer, PNG only) A/plotting_codes/trig_effcy/plot_pp24_mu4_applied_eff.cxx -> plots/pp_trigger_efficiency/mu4/ (11-12): reads MC singles fit AND data fits -> reads DATA-derived fits; regenerate after T2.
 T12 R-plots of Step-1 only: plot_mc_trig_eff with MCTRIGEFF_STEP1_ONLY=1 -> step1_singles/mc_vs_data (study-ish PNGs); plot_mc_singles_2d_effcy.cxx (round7 driver; step1_singles_data_mc).
 Pair-efficiency single-value stage driver (older): A/pipelines/run_mc_trigeff_pair_eff.sh (tables write_pair_trig_eff_tables.cxx; Stage 3 disabled). SUPERSEDED for pp by mu4_stitch stage 5 (UNCERTAIN: tables write_pair_trig_eff_tables.cxx -> single_value_pair_eff_tables/ CSV are not refreshed by mu4_stitch; may need run_mc_trigeff_pair_eff.sh SKIP_FILL=1? and its stage 4 only).
 Optional opt-in STUDY products (NOT needed by crossx; rerun only if user wants): hists _singles_pt80 (MCTRIGEFF_SINGLES_PT80=1), _singles_qeta002 (MCTRIGEFF_SINGLES_QETA002=1), singles_fits fermi_* alt forms + pt80 (A/plotting_codes/trig_effcy/alt_fit_study/*, pt80_study/*, qeta002_study/*), closure/..._signal_leg_spectra (FillMCTrigEffClosure MCTRIGEFF_CLOSURE_LEG_SPECTRA=1), *_crossterm products (unmerged branch pp_crossterm_check; "never invoked by a driver"; nothing needs it), plot_mc_trig_eff_closure_2x2_compare.cxx.
 RETIRED / DO NOT RUN: run_mc_trigeff_corrected.sh (retired 2026-08-05, needs I_MEAN_IT=1), run_mc_trigeff_round7.sh for pp_full (superseded; also would re-run Step4? it skips Step4 for pp now; but runs step1+fit+sanity chain in one: usable for T1/T2 only - UNCERTAIN, it passes (sample, step3?...) args w/o the mupt4 handling check), run_pp_fullsim_trigeff_fullsample.sh (July; its [2],[2b] re-run NTP and BACK UP mupt4 file; would redo NTP -> do NOT use), mc_trig_eff_coarse_q_eta_bin_obsolete/, run_mc_trigeff_closure.sh (older 4/8-bin multi-mode; its header says canonical closure is now produced by mu4_stitch stages 6-8).

#### 5. DO NOT RERUN (sizing / closed studies, per hand-over item 4 of pp24_fullsim_additional_highpt_ss_samples.md)
 - A/plotting_codes/trig_effcy/mc_based/mc_pthat_slice_mass_statistics.cxx (throws) -> plots/pp_trigger_efficiency/mc_pthat_slice_mass_stats*
 - A/plotting_codes/trig_effcy/mc_based/mc_request_stats_boost.cxx (throws on a pair file already containing the additional samples)
 - A/plotting_codes/trig_effcy/mc_based/write_mc_pair_statistics_tables_projected.cxx ; A/Utilities/PtHatKn45ProjectedStats.h ; projected part (plot_impl_projected) of A/plotting_codes/pythia_plotting_codes/plot_pythia_fullsim_kn_pt_crossx.cxx (throws on the additional-sample sample) -> D/plots/projected_stats/ (Sep-03 CSV/PNG)
 - NB: pipeline_pythia_fullsim_pp.sh Stage 9 calls plot_pythia_fullsim_kn_pt_crossx + make_kn_contributor_table (non-projected = ordinary stats plots, fine) but do NOT use the whole pipeline script for a rerun (it re-runs NTP stages, backs up, etc.).
 - Also frozen: reco_eff/pbpb_reco_eff_scaled_placeholder.root (build_pbpb_reco_eff_scaled_placeholder.C), reco_eff/backup/*, mc_trig_eff/backup/*.
#### 6. Producers that read DATA (not MC-only)
 - R1 fill_pp24_data_pair_eta_reweight_target.C (pp24 data + trig weight from MC products) -> dimuon_data/pp_2024/pair_eta_reweight/...
 - T11 plot_pp24_mu4_applied_eff.cxx (data fits vs MC fits)
 - alt_fit_study/pt80_study/qeta002_study fill_* macros (data tag-and-probe); data fits pp_2024/trg_effcy_pT_fitting_to_fermi_expu_wmin0p2_lmax15 (data-only; NOT affected by MC rerun; do not touch)
 - fill_pp24_data_sf_decomposition.C / table_pp24_sf_decomposition.cxx (data+MC SF decomposition; diag)
 - pp crossx fill (RDFBasedHistFillingPP, run_crossx_hist_filling_pp24.sh [norw rw_smooth rw_interp]) is the DOWNSTREAM CONSUMER (stale after refill; R_AA stale) - not an efficiency product.
#### 7. Other NTP consumers (not efficiency products; note only)
 template_fit/plot_template_fit_category_stacks.cxx (reads reco_seeded), mc_data_compr/plot_mc_data_pair_pt_in_eta.cxx, pythia_plotting_codes/{check_R_*,make_kn_contributor_table,plot_pair_pt_proxy_b_hadron}, single_b_analysis/plot_muon_truth_q_eta_spectrum.cxx, reco_binned/fill_pp24_fullsim_pair_eta_smoothness_closure.C + plot_pp24_pair_eta_smoothness (Oct-31 diag).

#### 8. DEPENDENCY ORDER (proposed)
 0. NTP 6 modes (running now; pair-driver md5 guard). Pre-req of everything. Wait for ALL 6 (only 2 present) & sanity checks (closure Σw per tree new vs backup, step (d) of Latest Stage).
 1. R0: RDFBasedHistFillingPythiaFullsim (histograms_..._full.root) [needs _full]  -> before R5/R7 (builder RE-CLOSES against it)
 2. T1 (Step1 reco+truth, Tight; Medium) [needs _mc_trig_mupt4_single_muon_full, _mc_trig_single_muon_full]
 3. T2 FitMCSinglesEffcy (Tight, truth via env, Medium)
 4. T3..T8 = run_mc_trigeff_mu4_stitch.sh [FIRST_STAGE=1] [needs _mc_trig_full]; then T9 truth-binned chain (parallel-safe? it writes *_truthbin* names; but compile of the same ACLiC .so's => run serially, UNCERTAIN)
 5. T11 plot_pp24_mu4_applied_eff
 6. R2 (reco-seeded ref) can run any time after NTP (independent of trig chain); R1 (data target) needs T3..T8 products (dR fits nocorr_9eta, pair_eff, singles fit).
 7. R3 build weights [R1,R2] -> R4 migration x3 [needs R3 for rw versions] -> R5 builder x3 -> R6 sf cells x3 -> R7 builder SF x3 -> R8 closures -> R9 plots (Tight+Medium).
 8. Downstream (outside this map): pp24 crossx refill x3 (run_crossx_hist_filling_pp24.sh), crossx plots, MC/data plots, R_AA stale.
 Key caveat: the reweight chain (R1->R3) feeds on trig products, so reco-eff rw versions depend on trig chain completing first; norw reco-eff (R4 unsuffixed, R5, R6, R7) does NOT.
 UNCERTAIN: R4/R6 compile from different dirs; NO driver script exists for the reco-eff chain (ran ad hoc 11-23/11-24, no logs found) - must be assembled manually from the macro Usage lines above.
#### 9. Logs of last invocations
 - NTP Nov-30 (in progress): D/logs/ntp_additional_20261124/{compile,setup,ntp_full,ntp_mc_trig_full}.log ; driver status in status.txt (empty until a pair finishes)
 - NTP mupt4: D/logs/ntp_mc_trig_mupt4_single_muon_20261111_002518_xrootd.log (11-11 01:46, rc 0)
 - Earlier NTP: D/logs/reco_seeded_full_20261016_flavorfix.log (reco_seeded last, 10-16), D/logs/medium_wp_pass_20260721*.log, pipeline_run_tight_20260720*.log, trigeff_rerun_tight_20260720*.log
 - Trig chain: A/pipelines/logs_mu4_fine_qeta_interp_coarse/ (11-11 vintage), logs_mu4_stitch_coarse/ (10-31/11-03), logs_truth_binned/ (11-11), logs_pair_eff/ , logs_closure/ (Oct-15). 11-15 FIRST_STAGE=2 run: no log found. Record: docs/tracking/mu4_fine_q_eta_no_dr_scale.md lines 848-870 (D48-D51 DONE entry, 'FIRST_STAGE=2 run_mc_trigeff_mu4_stitch.sh 23:0x-23:25').
 - Reco-eff chain: no logs; record in docs/tracking/pp_reco_eff_pair_eta_reweighting.md (Progress Log, 2026-11-23 steps 1-6 / round 4) and pp_crossx_propagation_202611.md (step 1, 2026-11-24).
