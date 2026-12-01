# pp24 Pythia fullsim: additional high-pT + same-sign samples — skim, LGD, weighting, NTuple processing

**Mode:** Implementation. **Created:** 2026-11-24. **Parents:** `additional_mc_request_jo_test.md` (request, filters),
`pythia_fullsim_pp24_full_sample_skim.md` (existing FULL sample: skim, farm, AMI guard).

## Objective
(1) Skim the 7 additional pp24-conditions fullsim samples (803336–803342) and replicate to BNL-OSG2_LOCALGROUPDISK;
(2) make them part of the pp24 FULL sample in the NTuple processing with event weights that do not double count any
phase space; (3) check/adapt all downstream code; (4) rerun the pp24 FULL NTuple processing (all modes). NOT in scope:
rerunning trigger/reco efficiencies (future agent; hand-over section below).

## Autonomy Contract (DONE 2026-12-01)
- Mandate: run autonomously to DONE; do NOT pause to confirm progress. Finishing a
  plan, a passing small test, or one pipeline stage is NOT a stopping point.
- Done = (1) 7 skims finished (every AOD file), on LGD (rule OK), symlink farm built, entries verified vs AOD; (2) reader +
  overlap weight in PythiaAlgCoreT, reviewed (/review-analysis-code), own AMI weights (e8631) registered in
  `docs/ami_weights.md`; weight closure (old-only vs combined cross sections) passes; (3) downstream consumer audit, code
  changes in place; (4) pp24 FULL NTP outputs of ALL modes (nominal, mc_trig, single_muon, mc_trig single_muon, mc_trig
  mupt4 single_muon, reco_seeded) rerun, old outputs backed up, sanity-checked; (5) hand-over section here; docs +
  INDEX updated; committed.
- Stop-and-ask = ANY physics-results-bending ambiguity (no fixed list; use judgment;
  when unsure whether an ambiguity is blocking, treat it as blocking → AskUserQuestion).

## Physics Procedure (AUTHORITATIVE)
**§1 Motivation.** OS MC is statistics-starved at high pair pT, SS over almost the full range (see parents). The new
samples are the same physics process as the FULL sample with tighter generator filters; they ADD integrated luminosity
in sub-regions of the FULL sample's phase space.

**§2 Samples** (pp beam, isospin weight 1; generator as FULL: A14 NNPDF23LO HardQCD; Pythia 8.317 vs 8.308). Every event
also passes the FULL filter F0 = ≥2 muons pT>3.7, |η|<2.5. Filter muon = final-state truth muon, pT>3.7 GeV, |η|<2.5.

| DSID | slice | filter F_i: exists a filter-muon pair with | AMI e8631 σ [nb] | ε_filt |
|---|---|---|---|---|
| 803342 | 24–40 | SS, 0<m<10 | 101810 | 1.273815e-5 |
| 803340 | 40–70 | SS, 0<m<10, pT>20 | 13114 | 3.785107e-6 |
| 803341 | 70–125 | any sign, 0<m<10, pT>45 | 1176.9 | 4.367408e-5 |
| 803336 | 70–125 | SS, 0<m<10, pT>20 | 1176.9 | 3.103392e-5 |
| 803338 | 125–300 | any sign, 0<m<10, pT>45 | 82.552 | 2.756453e-4 |
| 803339 | 125–300 | SS, 0<m<10, pT>20 | 82.552 | 1.280108e-4 |
| 803337 | 125–300 | SS, 0<m<10, pT>50 | 82.552 | 1.383841e-5 |

**§3 Weight.** Within one pT-hat slice, sample i (i=0 the existing one) has effective luminosity
L_i = N_i /(σ_i ε_i) (own N processed, own AMI). An event e of ANY sample gets
 **w(e) = 1 / Σ_i L_i·Θ_i(e)**, Θ_i(e)=1 iff e passes filter F_i (Θ_0≡1), evaluated from the event's generator-level truth.
Any observable then has expectation Σ_e w = σ(observable) exactly: the events of sample i in the region with pattern Θ
number L_i Θ_i dσ, so Σ_i L_i Θ_i dσ·w = dσ. No phase space is double counted, whatever the overlaps. Without additional
samples w = σ_0ε_0/N_0 = the existing weight.

**§4 Negative constraints.** No naive stacking with w_i=σ_iε_i/N_i (double counts). No partitioning that discards events.
Θ_i uses truth with the FILTER definition (3.7/2.5, m<10, pT thresholds), never analysis or reco cuts; generator muons
only (no Geant4 secondaries). An event of sample i failing its own Θ_i = wrong emulation → quantify, never ignore.
Existing weights/AMI files never overwritten; other samples (TEST, overlay) byte-unchanged.

## Design Decisions
- **D1** additional-sample file names: `Pythia_5p36TeV_pp_hQCD_DiMu_pTH<lo>_<hi>_<filt>.FullSimPP24.NTUP.partNN.root` with
  <filt> = SS_m10 | SS_m10_pT20 | SS_m10_pT50 | m10_pT45, in the same farm dir (not matched by the existing glob).

## Progress Log
- 2026-11-24: AOD: production tasks all terminal. AOD events 803336 170k, 803337 60k (EVNT 70k), 803338 1M, 803339 500k,
  803340 130k (EVNT 170k), 803341 990k (EVNT 1M), 803342 170k. 803337/803340/803341 are PanDA `finished` (some jobs
  failed) — the missing AOD files are a statistics loss only. The SS samples are 170k/170k/170k/70k vs the 0.5M/0.5M/
  0.5M/0.2M in the 2026-09 request tables: AMI evgen totals equal this, i.e. that is what was produced.

- 2026-11-24, weight prerequisites VALIDATED on the existing FULL NTUPs (emulated filter, all status-1 truth muons; G4 secondaries absent
  from `truth_muon_*`, 0 entries with barcode ≥200000; F0 reproduced for 100 % of events). σ(old sample, in filter region)/σε(AMI e8631):
  803338 0.9925±0.0052, 803339 0.998±0.008, 803337 1.025±0.024, 803341 0.991±0.009, 803336 1.014±0.011, 803340 1.002±0.011,
  803342 1.0052±0.0024 → Pythia 8.308 vs 8.317 and both AMI normalizations agree. NB: /pnfs NFS reads hang (D state) → xrootd.
- 2026-11-24, local skim test (803337 AOD, 200 evts): rc 0, 200/200 entries, branch list IDENTICAL to the FullJuly2026.v2 farm (261).
  Grid tasks submitted (`SkimCode/run_pythia_fullsim_additional_highpt_ss/grid_sub.sh`, VER FullNov2026.v1): 803336 53815038, 803337
  53815015, 803338 53815045, 803339 53815051, 803340 53815057, 803341 53815063, 803342 53815068. Driver (wait → LGD rule → farm →
  verify): `SkimCode/scripts/fullsim_pp24_additional_to_lgd.sh`, log `~/usatlasdata/pythia_fullsim_full_sample/lgd_farm.log`.
- 2026-11-24, consumer audit (subagent): physics products all weighted + sumw2/N_eff; no slice-by-weight lookups; no accidental glob match.
  To change: M1 `PairTrigEffEvaluator.h` raw-count gate (nraw<50) → N_eff (affects crossx); M3/M5/M6 text/labels; B1
  `mc_pthat_slice_mass_statistics`, M2 `mc_request_stats_boost`, M4 projected tables = closed sizing studies, must not run on the new file.
- 2026-11-24, code: `FullSimSampleType.h` (`PP24AdditionalSamples`), `PythiaAlgCoreT.{h,c}` (additional samples chained after the base
  files of their slice; `fullsim_use_additional_samples` default true, pp24 FULL only, off → suffix `_baseonly`; w = 1/Σ L_iΘ_i;
  per-sample nevents_max; own AMI + DSID/e8631 check; own-filter failures > 2+1e-4·N throw; provenance TNamed `pp24_full_samples`
  in `meta_tree_out` UserInfo), `PythiaFullSimExtras::PassGeneratorPairFilter`. ACLiC compiles. Run scripts: xrootd + non-zero exit on throw.
  AMI files: `pythia_truth_full_sample/pythia_5p36TeV/ami_info_PDF_e8631_filtered/`. Neutral consumer fixes: M2 guard, M3, M5, M6, pipeline Stage 0.
- 2026-11-24, M1 NOT changed (D2): on the CURRENT products a N_eff≥50 gate would refuse cells that are delivered today (e.g. os_sig
  ptmerge pt 74.2 |η| 2.0–2.2: raw 65, N_eff 27) and a second refused cell throws in the crossx (`kMaxFallbackCells`=1) → results decision.

- 2026-11-25: v1 skim tasks never got a job (33 h `pending`): JEDI brokerage "no candidates" — 3–4 AODs × 8.6 GB/job need
  27.5 GB scratch, the sites holding the input (CSCS-LCG2_DATADISK, IN2P3-CC_DATADISK) offer 20 GB. Killed (0 jobs), resubmitted as
  FullNov2026.v2 with nFilesPerJob=2: 803336 53839405, 803337 53839408, 803338 53839411, 803339 53839417, 803340 53839418,
  803341 53839423, 803342 53839426. Driver now exits (rc 2) if a task is still pending 6 h after its start. BigPanDA JSON now needs a
  token → status via pandaclient (`getJediTaskDetails`, `get_task_details_json` errorDialog; JEDI log
  `http://aipanda098.cern.ch:25080/cache/jedilog/<tid>`, gzip).

- 2026-11-25 22:10: v2 passes the scratch check; all 7 wait on TEMPORARY site problems only (IN2P3-CC/CSCS queue caps for
  User Analysis). JEDI waits ≤36 h with data locality, then brokers without it (remote read). Driver restarted with PENDING_MAX_H=40.
  Grid proxy expires 2026-11-29 22:42 GMT.

- 2026-11-26/27: FARMED (entries = AOD): 803340 130000 (1 part), 803342 170000 (2), 803336 170000 (2), 803337 60000 (1). The three
  large tasks (803338 53839411, 803339 53839417, 803341 53839423) advance in batches of 10 jobs only (20 files each after 40 h; the
  input sites IN2P3/CSCS are capped for User Analysis; "pending" between batches). Driver misread "pending" as no-progress (fixed:
  `-nojobs` suffix). 2026-11-27 19:10 UTC: input AODs replicated to BNL-OSG2_SCRATCHDISK (14-day rules 91a930ce…, 3b744b33…,
  fef156fc…; `lgd_rules_input_aod_scratchdisk.txt`) so BNL becomes a brokerage candidate.
- 2026-11-27, real-file smoke (3000 evts/sample, 4 additional samples): rc 0 nominal + mc_trig single-muon; own-filter failures 0/3000
  each; closure σ(base in filter)/σε: 803342 1.11±0.07, 803340 1.02±0.22, 803336 0.87±0.11, 803337 0.69±0.20 (3000-event base subsets).

- 2026-11-28: FARMED 803339 (53839417) and 803341 (53839423), entries = AOD → 6/7. 803338 v2 (53839411) stuck after 20/100 files
  (its merge jobs wait for capped IN2P3) → killed; resubmitted as FullNov2026.v3 (53881225) with --excludedSite IN2P3/CSCS, input on
  BNL-OSG2_SCRATCHDISK. grid_sub.sh: VER_TAG_OVERRIDE / EXTRA_OPTS; driver TASKS accept a per-task version.

- 2026-11-30 20:5x: 803338 v3 (53881225) `done` (finished*100). Driver had died (last log 20:26, apierror since the proxy expired
  2026-11-29 22:42 GMT; proxy renewed by the user 2026-11-30 20:31). USER (2026-11-30): move everything to LGD, then rerun the NTP.
  Plan: relaunch the driver (harness background) → (b)–(e) of Latest Stage.

- 2026-11-30 21:07: FARMED 803338 (v3 53881225, rule 840589b2…): 9 parts, 999997 entries (AOD 1000000) → 7/7 on LGD, driver
  DONE (0 bad). Code review already APPROVED (iteration 5, 2026-11-27). Next: `pipelines/run_pp24_full_ntp_additional_samples.sh`.

- 2026-11-30 21:07 → 2026-12-01 03:38: NTP rerun, 6 modes OK. Closure: Σw OS sign2 36.1231 → 36.1242 (+0.03 %), SS sign1 8.37979 → 8.37761
  (−0.03 %); kin0 bit-identical; base/AMI σ ratios 0.991–1.025 (all within ~2σ); own-filter failures 0,1,5,3,0,1,0. Details and the downstream
  efficiency rerun: `pp24_mc_effs_rerun_additional_samples.md`.

## Hand-over: decisions for the trigger/reco-efficiency rerun
1. **M1** `Utilities/PairTrigEffEvaluator.h` MinCellPairs=50 on RAW pairs: raw counts no longer measure precision where boosted
   (weight ×1/28 in 125–300, ×1/89 in 70–125) and unboosted events mix. Decide N_eff (=(den/err)²) gate after the refill; same gate in
   `FillMCTrigEffPairEff.cxx` (REFUSED list) and the table macros.
2. Statistics limits to revisit: D1 merged cells/fallback, D2 SS-on-OS, D3 (signal-window ε on all pairs), dR fit routing and screens
   (`dr_correction_sample_cfg.h`), no N_eff merging for pp, reco-eff `kMergeFromPtBin`=4, fallbacks; split closures unchanged.
3. `RDFBasedHistFilling` BayesDivide (Mu4FineQEta.h:339, HistFillUtils.h:67,107): in an all-pass bin a num>den rounding excess (3e-16
   relative) returns an EMPTY graph; event-varying weights make it more likely — check graphs are non-empty.
4. `mc_pthat_slice_mass_statistics` (throws), `mc_request_stats_boost` (throws), `write_mc_pair_statistics_tables_projected` /
   `PtHatKn45ProjectedStats.h` / projected part of `plot_pythia_fullsim_kn_pt_crossx` = closed sizing studies, do not rerun.
5. Cells/efficiencies in pair pT just below 45 GeV, m≈10 GeV (filter edges) mix weights: look for error-bar discontinuities, not biases.
6. Everything derived from these pair/single-muon files is stale until refilled (reco-binned builder's mtime guard enforces it).

## Remaining Work / Latest Stage
2026-12-01: ALL Done items met — (1) 7/7 skims farmed (LGD rules OK, entries = AOD within tolerance); (2) code APPROVED (review it. 5,
2026-11-27), AMI e8631 registered; (3) consumer audit + neutral fixes; (4) NTP 6 modes rerun 2026-11-30 21:07 → 12-01 03:38 (0 failed), old
outputs in `backup/pre_additional_samples_20261124/`, closure PASSED (Σw OS +0.03 %, SS −0.03 %, kin0 bit-identical; base/AMI ratios within
2.5 %; own-filter failures ≤ 5/sample); (5) hand-over below. Follow-up rerun of all pp MC trigger + reco efficiencies + ΔR-fit statistics
study: `pp24_mc_effs_rerun_additional_samples.md`. Open for the USER: hand-over M1 (N_eff gate) and D1–D3 limits (evidence in that doc).
