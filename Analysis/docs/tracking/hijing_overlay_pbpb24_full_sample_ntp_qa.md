# HIJING overlay Pb+Pb-2024 FULL sample: ntuple processing + configuration QA

## Objective

Run the ntuple processing (NTP) on every HIJING-overlay FULL-production dataset that is skimmed and
on the LGD farm (`available_ok` in `merging-record.txt`), and make QA / sanity-check plots that would
expose a production MISCONFIGURATION of any of the four DSID dimensions (pT-hat slice, isospin,
impact parameter b, vertex z) or of other analysis-relevant inputs — the kind of problem the "12+"
b = 0 fm finding was (`hijing_overlay_pbpb24_full_sample_skim.md` R3). **QA, not final results**: do
NOT wait for the in-flight skims, do NOT port the recent pp MC procedure updates (another session).
The NTP input setting must be DYNAMIC: a rerun picks up every dataset farmed since.

Plots: `/usatlas/u/yuhanguo/usatlasdata/dimuon_data/plots/hijing_overlay_full_sample_qa/<category>/`.

## Physics Procedure

1. **Sample.** e8599 nPDF Pythia8 HardQCD DiMu (4 isospin beams pp/pn/np/nn × 6 pT-hat slices) ×
   (vertex z ∈ {−71.2, −28.5, −4.8, 18.9, 61.6} mm, x = −0.7, y = −0.6 mm) × (HIJING b ∈ {0–5, 5–9,
   9–12, "12+"} fm). "12+" (860253) is b = 0 fm in truth (skim doc R3) → kept, but never mixed into
   any combination; shown only as its own series in per-b QA, labelled as b = 0.
2. **Input set (dynamic).** One NTP run per CONFIG SET: set A = the 15 (z, b ∈ {0–5, 5–9, 9–12})
   configs; set B = the 5 "12+" configs. Per (beam, slice) the chain = every NTUP part of every merge
   tid of the set's configs whose dataset is recorded in `merging-record.txt` (entries == AOD events)
   with the recorded part count; anything else on disk is excluded and reported. Missing (beam, slice)
   or configs are allowed (QA); recorded in the meta tree and the run log.
3. **Weight (MC always AMI-weighted).** Per event
   `w = σ·ε_filt(e8599 nPDF, beam, slice) [nb] × r_iso(beam) / N(beam, slice) × w_z`,
   r_iso = 4:6:6:9 / 25, N = events of that (beam, slice) chained over the whole set (event-count mix
   of the b intervals, user 2026-11-09). **Vertex-z weight (user 2026-10-29, reconfirmed 2026-11-09):**
   the production is uniform over z; w_z = f_z / (N_z / N_g) per group g = (beam, slice, b),
   f_z = 0.08 : 0.23 : 0.38 : 0.23 : 0.08 for z = −71.2 / −28.5 / −4.8 / 18.9 / 61.6 mm (Gaussian
   μ = −4.8, σ = 47.4 mm), renormalized over the z points PRESENT in g. Σ_g w = σε r_iso N_g/N. Stored
   separately as `ev_w_vtxz` so per-z plots can divide it out.
4. **Centrality.** Reco-level QA in centrality classes from FCal ΣE_T with the **2023 FCal edges**
   (`FCal_ET_Bins_PbPb2023`; placeholder for 2024 — `docs/placeholder.md`): 0–10, 10–20, 20–30,
   30–50 % (+ 50–80 % only if b 9–12 populates it with usable statistics). Truth-level-only QA (truth
   pair mass, origin categories, truth pair pT) has no b/centrality dependence → shown per b, no
   centrality bins (user 2026-11-09).
5. **Muons.** Pythia muons ONLY (NTP is truth-seeded on Pythia truth muons, barcode < 200000 generator
   block; HIJING muons never enter). Truth quantities = Pythia truth muons; reco quantities = reco
   muons truth-matched (prob > 0.5, barcode) to a Pythia truth muon AND passing all good-muon cuts
   (Tight WP incl. |Δp/p| one-sided, |d0| < 2 mm, |z0 sinθ| < 2 mm).
6. **mu4 trigger-efficiency mode (D15 of `mu4_fine_q_eta_no_dr_scale.md` baked in from the start).**
   A dedicated NTP mode (single-muon MC-trigger tree) with the reco good-muon pT threshold at
   **4.0 GeV** (distinct output suffix); every other mode keeps 4.5 GeV. Only the single-muon mu4
   efficiency may read it.
7. **QA quantities** (Tight WP; coarse binnings from their single sources: `pair_pt_coarse_bins`,
   `pair_eta_proj_ranges_coarse_incl_gap`, `q_eta_proj_ranges_coarse_incl_gap`):
   - vertex: reco PV z per z config and combined (w_z), truth vertex z, reco x, y; muon d0,
     z0 sinθ MC vs Pb+Pb 2024 data (data = muons of signal-region OS pairs of the existing pbpb24 pair
     trees, shape, in the ±2 mm window, centrality bins) + MC N−1 (IP cut off) tails.
   - pair pT: truth signal-fiducial pair pT summed and per slice, per z, per b, per beam (isospin);
     reco Tight signal-region pair pT in centrality classes.
   - single-muon mu4 ε (Tight, coarse q·η, pT from 4 GeV, centrality classes).
   - single-muon reco ε (Tight; truth pT, truth q·η coarse; centrality classes) vs the Run 2 MC fits
     (`MuonRecoEffcyRun2MC_tight.root`, colleague's exact fits).
   - truth 0–4 GeV pair mass, origin-categorized, OS and SS, per b: both truth muons pT > 4.5,
     |η| < 2.4, gap cuts on truth q·η, truth pair pT > 9 GeV, |η^pair| < 2.2, no resonance veto.
   - others: pT-hat per slice (stitching), centrality per b, event/weight table per config.
8. **Negative constraints.** No HIJING muon in any plot. Never combine "12+" with the other b. Never
   re-invent a binning. The 4.0 GeV threshold only in the mu4 mode. No result here is final
   (no crossx/R_AA use).
9. **One copy per Pythia event (USER 2026-11-24).** Within each (beam, pT-hat slice) the NTP pre-scans all chained files; an event with the same
   eventNumber and the same two first truth-muon pT (1e-3) as an earlier entry is a second copy: skipped, and excluded from N (w_z, w_b,
   normalization, `cfgset_counts`). The FIRST copy in chain order (b interval, vertex z, merge tid) is kept; identical in every run mode. The skipped
   events are listed in the output tree `dropped_pythia_duplicates` (kin, beam, cfg, tid, chain entry, eventNumber); any standalone reader of
   the raw NTUPs must skip the same events (`fill_event_geometry.cxx` does). Reused HIJING events are NEVER removed.

## Context

- Skim/bookkeeping (owner of the farm, `merging-record.txt`): `hijing_overlay_pbpb24_full_sample_skim.md`.
- Overlay NTP: `docs/pythia_fullsim_overlay.md`; truth-seeded MC trig: memory `project_mc_trigeff_truth_seeded`.
- pp24 FULL farm reading precedent (`fullsim_farm_via_xrootd`): `pythia_fullsim_pp24_full_sample_skim.md`.

## Design Decisions

- D1 (user 2026-11-09): w_z applied in combined plots (supersedes "stick to uniform" reading).
- D2 (user 2026-11-09): per-b only for b QA; elsewhere sum b 0–5/5–9/9–12 with AMI weight, no "12+";
  reco QA centrality-binned (2023 FCal edges); truth QA per b, no centrality.
- D3 (user 2026-11-09): d0/z0 data comparison = existing pbpb24 data, in-window, + MC N−1.
- D4 (user 2026-11-09): truth-mass selection = signal fiducial minus the mass window.
- D5: config set = one NTP run; per-event config indices (`ev_cfg_vtxz`, `ev_cfg_b`, `ev_beam`,
  `ev_kin`) + event vertex on the overlay muon object; one event tree for vertex QA. Reason: one
  normalization N(beam, slice) per set (D2) needs all configs in one job.
- D6: input = farm glob ∩ `merging-record.txt` (+ part count check) → dynamic, never a partial dataset.
- D7 (USER 2026-11-25): vertex-z target fractions F_z = LINEAR-INTERPOLATION ("hat") weights of the MEASURED Pb+Pb 2024 data z
  distribution (event-geometry selection): F_i = ∫ p_data(z) φ_i(z) dz, φ_i = piecewise-linear hat on the 5 points, flat beyond the outer
  points (data 11-24 hists: 0.187/0.223/0.192/0.220/0.179). Replaces f_z = 0.08/0.23/0.38/0.23/0.08 (rms 31 vs data 48 mm). Reason: the MC
  vertex is 5 exact points (100 % of the weight within 0.2 mm), so a weight only sets 5 fractions = a quadrature rule for ⟨O(z)⟩_data;
  hat weights are exact for any O linear between the points (cell fractions only for O constant per cell).
  **DYNAMIC:** w_z(g, i) = (F_i / Σ_{present} F) / (N_{g,i} / N_g), g = (slice, beam, b), from the NTP's per-config counts — MUST be
  re-derived whenever newly skimmed / uploaded datasets change the per-z proportions N_{g,i} (every NTP rerun); F itself only changes if
  the data selection changes.
- D7b (USER 2026-11-26, from the review): F is measured on SELECTED data (HLT_mu4, ≥ 2 μ, event cuts) but w_z acts on PRODUCED events;
  after selection the MC fractions would be F_i ε_MC(g, i) (ε varies 1–3 % between z points in a test subset). Target = F_i / ε_{g,i},
  renormalized over the present z: w_z(g, i) = (F_i/ε_{g,i} / Σ_present F/ε) / (N_{g,i}/N_g), ε_{g,i} = selected / produced MC events of the
  fill selection. The SELECTED MC z fractions of every group then equal F; produced fractions ≈ the unbiased beam spot if ε_data(z) ≈ ε_MC(z).
  Dynamic like D7 (ε also re-derived at every rerun).
- D7c (USER 2026-11-26): incomplete production (12 of 72 (slice, beam, b) groups lack z points, mostly b 0–5 fm at low pT-hat) → w_z(beam, z)
  per (slice, b) by RAKING (iterative proportional fitting) of the beam × z weight table: each beam keeps its total produced weight (isospin,
  σ, w_b unchanged) AND the selected z fractions = F; a missing (beam, z) cell is compensated by the other beams at that z (isospin composition
  at that z shifts, cf. D4 isospin completion). Exact z closure; cost = larger w_z spread in sparse tables (0.20–3.80 on the frozen 11-25 record).
- D13 (USER 2026-11-26): OCCUPANCY-MATCHED MC CENTRALITY. HIJING's FCal–N_trk relation differs from data (MC ⟨N_trk^{HI Tight}⟩ at fixed FCal
  8–15 % low over 0–50 %), so a 1D N_trk weight with FCal classes cannot match both the class populations and the within-class occupancy. MC
  centrality is taken from N_trk^{HI Tight} through the DATA quantile map (N_c: data fraction with N_trk ≥ N_c = data fraction with FCal ≥
  FCal_ET_Bins_PbPb2024[c], same selected sample, every percentile edge); data keep FCal centrality. The N_trk weight domain becomes
  occupancy 0–50 % (N_trk ≥ 316 on the 11-25 sample) for data AND MC; w = 1 outside (D9). Every overlay-MC centrality binning downstream must use
  OverlayEvGeo::OccupancyCentrality(N_trk) instead of the MC FCal (part of the wiring, after approval). Supporting plots + table requested by the user
  for collaborators (ntrk_vs_fcal_profile.png, ntrk_closure_per_class.png, event_geometry_ntrk_per_class_<tag>.txt).
- D12 (USER 2026-11-26): new event-level field `ev_ntrk_HItight` (= trk_numqual[3]) in MuonPbPbExtra (data AND MC muons); filled in
  PythiaFullSimOverlayExtras::FillMuonOverlay and PbPbExtras::{FillMuonPairExtra (m1/m2), FillSingleMuonExtra}. Pair level already carries
  ntrk_HItight → pair NTP modes NOT rerun; the two single-muon modes are rerun (Condor 2977, worktree snapshot). Weights are applied
  DOWNSTREAM through `MuonObjectsParamsAndHelpers/OverlayEventGeometryWeight.h` (OverlayEvGeo::Factor, CheckNtpFile) in EVERY consumer
  (single-muon and pair, RDF and standalone) — wiring only after the user approves the weights.
- D8 (USER 2026-11-25; **MC density SUPERSEDED by D14 2026-12-02** — bandwidths h_b, data kernel, bootstrap, systematics unchanged): N_trk^{HI Tight} weight w(N) = p_data(N) / p_MC(N), MC density = weighted Gaussian KDE PER b COMPONENT
  (0–5 / 5–9 / 9–12 fm), bandwidth h_b = 0.9 min(σ_b, IQR_b/1.34) n_b^{-1/5} with n_b = DISTINCT HIJING events (not overlaid events);
  data smoothed with the same local kernel (h(N) = Σ_b s_b(N) h_b, s_b = MC component share) so the smoothing bias cancels to first order;
  w stored as a continuous function (linear interpolation of a 1-track grid). Uncertainty: Poisson bootstrap over distinct HIJING events
  (per (z, b)); bandwidth ×0.5 / ×2 as a systematic. Derived AFTER the D7 z weight (N_trk acceptance depends on z). A reused HIJING event
  counts once per overlaid event (user rule 2026-11-24).
- D9 (USER 2026-11-25): N_trk weight domain = centrality 0–50 % (FCal ΣE_T ≥ FCal_ET_Bins_PbPb2024[49], data AND MC classified by FCal as in
  the analysis); both conditional densities normalized in that class; MC events outside 0–50 % get w = 1 (the 50–80 % bin alone is not
  corrected). **TO DO (procedure: D16): extend to 0–80 % once the b > 12 fm set (b0to12p, D25 of pbpb_overlay_full_efficiencies.md) is in the NTP.**
- D11 (USER 2026-11-26): derivation always EVENT-level (the weights are event weights), never from signal-region pairs; stays in
  standalone code (fill_event_geometry.cxx → derive_event_geometry_weights.cxx), not in the NTP.
- D14 (USER 2026-12-02): N_trk KDE on the SUMMED MC — the raw per-b weighted MC N_trk histograms are added FIRST, then smoothed with the
  local balloon kernel h(N) = Σ_b s_b(N) h_b (s_b from per-b pilot KDEs with fixed Silverman h_b, unchanged); the data are smoothed with the
  IDENTICAL h(N). Supersedes the D8 MC density (sum of per-b fixed-h_b KDEs). Reason: the transition regions between b components are smoothed as
  one distribution. Both densities are conditional on the 0–50 % domain and set to 0 below it (D9 unchanged); this zeroing leaves both densities
  for N ≥ 316 untouched and only changes the global sums, a constant absorbed by the normalization c (Σ w_z w_ntrk / Σ w_z = 1.000000) → physics-neutral. Weights tag `frozen20261125_sumkde`
  (helper default); `frozen20261125` kept for comparison.
- D14b (USER 2026-12-02): sum-then-smooth (D14) and smooth-then-sum (D8) differ by ≤ 3.6 % (< 0.7 bootstrap rms, N_trk 500–1000 only); **D14 is the
  procedure used for APPLICATION.** The D8 variant is removed from the code (`frozen20261125` weights file kept only as a reference); per-b smoothed
  curves are no longer stored or plotted (ntrk_weight.png: data smoothed, MC smoothed, MC raw). The per-b pilot KDEs remain internal (they only set h(N)).
- D16 (USER 2026-12-02) — PLAN for when the regenerated "12+" (b > 12 fm) slices are available (b0to12p set, D25 of pbpb_overlay_full_efficiencies.md):
  sum the raw MC N_trk of ALL FOUR b slices (0–5, 5–9, 9–12, 12+ fm) over occupancy centrality 0–80 %, smooth the sum (D14 kernel, now with 4
  components), and compare with / derive the weight against the data in 0–80 % (replaces the D9 0–50 % domain and its w = 1 edge discontinuity).
- D15 (USER 2026-12-02): the residual FCal ΣE_T data/MC mismatch after the event-geometry weights does NOT matter for the overlay efficiencies:
  FCal ΣE_T (forward calorimeter, 3.1 < |η| < 4.9) does not enter muon reconstruction (ID + MS) and therefore does not affect the efficiency
  evaluation. What matters is the occupancy seen by the muon reconstruction, which is matched through N_trk^{HI Tight} (weight + occupancy-matched
  MC centrality, D13); MC FCal is never used for MC centrality. No FCal weight is derived.
- D17 (USER 2026-12-02): before approving the NEW vertex-z weight (D7/D7b/D7c) for all MC efficiencies, its EFFICIENCY IMPACT is measured: mu4
  raw ε (0.1 q·η) and the reco-binned pair reco ε, WITH vs WITHOUT the new w_z, both × the APPROVED N_trk weight (D14, approved by the user
  2026-12-02) and with occupancy centrality (D13). Opt-in env OVERLAY_EVGEO_STUDY (ntrk | ntrk_vtxz) in FillMCTrigEffHists (Step 1) and
  FillPairBinMigration (explicit ApplyOverlayEvgeoStudy), products `_evgeo_<variant>`; nominal chain untouched. Results: 2026-12-02 RESULTS entry.
- D18 (USER 2026-12-07): N_trk^{HI Tight} weight over the FULL range, derived NOW without the b > 12 fm set (b 9–12 fm already populates the
  peripheral N_trk range; matching only 0–50 % can bias): **MC NO centrality cut (all selected events), data FCal centrality 0–80 %** (80–100 % =
  UPC background, not simulated). D14 KDE unchanged (h_b now from the full per-b distributions), D7c w_z unchanged, c over ALL MC events, the weight
  applies to EVERY MC event (no w = 1 region → removes the D9 316-track discontinuity). Supersedes D9/D16 for the DERIVATION (tag
  `frozen20261125_sumkde_full`, `derive_event_geometry_weights.cxx` domain = full); **NOT propagated** — helper default and every consumer stay
  on `frozen20261125_sumkde` (c050) until the user decides. When the b > 12 fm set exists: rerun with the 4 components (D16 then = D18 + one more b).
- D10: weights are DERIVED and validated on the event-geometry plots (weights ROOT file in the data area); wiring them into the NTP /
  efficiency chain is a separate user decision (blast radius: every overlay efficiency of pbpb_overlay_full_efficiencies.md).

## Implementation Plan

1. [x] NTP: config-set input + record filter + w_z + config/vertex fields + event tree + 2023-edge
   centrality (full sample) + `reco_mu_pt_min` 4.0 mode. → /review-analysis-code (§2, §3, §5, §6).
2. [x] Test on a small subset (nevents_max), check weights/indices.
3. [x] Run NTP: {pair, single_muon, mc_trig_single_muon_mupt4} × {set A, set B} (Condor).
4. [x] QA macros + plots (diagnosis plots, exempt from /review-plot).
5. [x] Docs: pythia_fullsim_overlay.md, placeholder.md (centrality 2024 MC note), this doc.

## Progress Log

### 2026-11-09 step 1–2 (NTP code + smoke tests)
- Code: `FullSimSampleType.h` (OverlayPbPb24* grid: z, tags, f_z, b tags, ConfigSet "b0to12"/"b12p"), `Muon.h`
  (`MuonOverlayCfgExtra`: ev_cfg_vtxz, ev_cfg_b, ev_beam, ev_kin, ev_w_vtxz, ev_vtx_x/y/z, ev_truth_vtx_z on the overlay
  muon only), `MuonPairPbPb.h` (GetCentrality* public), `PythiaAlgCoreT.{h,c}` (ReadOverlayMergingRecord, config-set
  chaining + part-count + entries checks, EXCLUDED report, w_z, `cfgset_counts`, per-event cur_* via GetTreeNumber,
  `fullsim_only_kin`, `fullsim_reco_mu_pt_min` 4.0 guard, suffixes `_cfgset_<set>`, `_kin<k>`, `_mupt4`),
  `PythiaFullSimExtras.c` (PassMuonMediumCuts uses the knob), `PythiaFullSimOverlayExtras.h` (vtx binding, `event_tree`,
  2023-edge centrality in config-set mode). Run script `NTupleProcessingCode/run_pythia_fullsim_overlay_full_sample.sh MODE SET [KIN]`;
  Condor `submit_pythia_fullsim_overlay_full_sample_condor.sh` (frozen code snapshot under `<sample>/logs/`).
- Smoke (NEVENTS_MAX=300): pair kin0/kin2, single_muon kin0, mc_trig mupt4 kin0 OK. w_z checked by hand (e.g. b5–9 two z
  at 18k: 0.516/1.484). mupt4 tree: Tight 4.0–4.5 GeV 345, <4.0 0; nominal single_muon: no medium muon <4.5.
  Throughput ~30 ev/s → per-slice Condor jobs. Farm: 154 recorded datasets (A 2.12 M, B 0.68 M events).
- /review-analysis-code it.1 FAIL (2 WARNING: exclusion not reported; ev_kin tied to fill_kn_trees_fullsim) → fixed; it.2 running.
- QA macros delegated (scratch docs `_sub_overlay_qa_eff_1.md`, `_sub_overlay_qa_kin_1.md`):
  `plotting_codes/overlay_full_sample_qa/plot_overlay_full_qa_{efficiencies,kinematics}.C`.

### 2026-11-09 step 3 (Condor) + step 4 (QA macros, dev)
- /review-analysis-code it.2 PASS (0 CRITICAL/WARNING; log `.claude/logs/review-analysis-code-20261109-172915-overlay-full-cfgset-ntp.md`).
- Condor cluster 40 (24 jobs) KILLED: ACLiC recompiled inside every job (snapshot path resolves to /gpfs/mnt/atlasgpfs01/usatlas/data/...
  on the nodes, ≠ the /usatlas/u/... path it was compiled under) → concurrent recompiles corrupted the .so (ld errors, crashes in 11 jobs).
  Fix: snapshot compiled under its `readlink -f` path; jobs load the prebuilt `PythiaAnalysisClasses_h.so` (env `NTP_LOAD`, run script
  default unchanged). Local test of the .so-load path OK (no recompile). Resubmitted: cluster **41**, logs
  `<sample>/logs/ntp_20261109_175952/`.
- QA macros (from sub-agent scratch docs, merged):
  - `plot_overlay_full_qa_efficiencies.C(reco_file, mu4_file, outdir, useTight=true, show_ctr50_80=-1)` → `trig_eff/`, `reco_eff/`
    (+`medium_wp/`). pT axis = the existing single-muon mu4 axis `pT_bins_8`+`pT_bins_60` (4–60 GeV, duplicate 8.0 edge dropped);
    reco ε starts at the 4.5 edge. q·η = `q_eta_proj_ranges_coarse_incl_gap`. Centrality = PbPbBaseClass "default" with 0–5/5–10 merged.
    Errors weighted-binomial; bins with N_eff < 10 not drawn. 50–80 % drawn only if ≥ half its cells pass. Run 2 Tight TF1 overlay:
    our q·η bin → containing Run 2 bin; 30–50 / 50–80 % show both Run 2 sub-range curves (never averaged); fitted range only (3.5–20 GeV).
    Throws if a "12+" muon is in the input.
  - `plot_overlay_full_qa_kinematics.C(setA_files, setB_files, outdir, with_data=true)` → `vertex/`, `impact_parameter/`, `pair_pt/`,
    `truth_mass/`, `other/`. In-macro checks: set membership, w_vtxz > 0, N−1 (Tight w/o IP) ∧ IP == stored pass_tight (0 mismatch).
    One pair-pT axis (`pair_pt_coarse_bins`). 50–80 % only if ≥ 200 raw MC signal-region pairs. Vertex panels zoomed around the request
    values + `vertex_summary.csv` (mean/rms/min/max/far counts) so a displaced vertex is not hidden. Data d0/z0 = pbpb24
    `_single_mu4_mindR_0_02` sign2, pair_pass_tight + crossx signal region. Log y only for pair pT and N−1 IP tails (commented).
  - Smoke numbers (kin2): reco vtx x −0.701, y −0.601 mm (rms 0.010); reco − pinned z −0.004 mm; truth − pinned z ≤ 3e-6 mm.
- Not possible from NTP output: pT-hat distribution (`pTHat`/`QHard`/`mHat` = 0 in fullsim; the NTUP has no pT-hat branch either) →
  slice stitching checked with `pair_pt/truth_pair_pt_per_slice.png` instead.

### 2026-11-09 step 3 results + step 4 (efficiency plots final, kinematics preview)
- Cluster 41: 23/24 OK (rc 0, "written"); pair b0to12 kin1 died after input init (`basic_string: construction from null`,
  transient? same slice OK in the other modes) → retried alone, cluster 42 (running). Validation: every output's cfgset_counts
  total == event_tree rows == merging-record total per slice (A 273k/476k/378k/286k/270k/439k; B 92.2k/85.99k/139.98k/90k/128.49k/
  139.96k). hadd → `..._cfgset_b0to12_single_muon.root` (2 122 000 ev, 3 273 460 µ), `..._mc_trig_cfgset_b0to12_mupt4_single_muon.root`
  (2 122 000 ev, 3 531 361 µ), `..._cfgset_b12p.root` (676 620 ev, 344 831 OS pairs).
- Efficiency QA (final inputs) → `plots/hijing_overlay_full_sample_qa/{trig_eff,reco_eff}/`. 50–80 % drawn (96.5 % of cells N_eff ≥ 10,
  from the b 9–12 tail). Reco ε (Tight) 0.65–0.80 in 0–10 %, close to the Run 2 fits; low-pT turn-on slower than Run 2 in |qη| < 1.5;
  ordered with b (central lowest). mu4 ε starts at 4 GeV, plateau ≈ 0.9; b 0–5 / 0–10 % ≈ 10 % lower (≈ 0.80–0.85).
- Kinematics preview (set A without kin1 + set B, `_devtest_kin_preview/`): FOUND a normalization artifact in the per-b / per-z
  comparisons — subsets cover different (slice, beam) cells while farming is partial (b 5–9 looked 0.25× b 0–5 at high pT).
  FIX in `plot_overlay_full_qa_kinematics.C`: per-subset renormalization w_S = weight·N_set(kin,beam)/N_S(kin,beam) (from
  cfgset_counts) and ratios to a reference from the SAME cells (DrawWithRatio `refs`); truth mass per b uses w_bnorm. Coverage
  printed: b0 19, b1 16, b2 20, b12p 20 of 24 cells; z −71.2 20, −28.5 20, −4.8 14, 18.9 0, 61.6 1.
  After fix: per-z ratios flat; per-b: b 0–5, 9–12 flat, b 5–9 ≈ 0.8 above 50 GeV, "12+"(b=0) +15 % at 9–12 GeV then ≈ 0.8 → truth-level
  b dependence must not exist → under investigation (HIJING-muon leak into the Pythia truth list in central events? per-cell
  truth multiplicities per b).
- Vertex: every farmed (z, b): truth = pinned z (≤ 3e-6 mm), reco x −0.70, y −0.60 mm (rms 0.01), reco − truth z rms 0.01 mm, 0 events
  > 1 mm. Centrality per b: b 0–5 → 0–10 %, 5–9 → 10–30 %, 9–12 → 30–65 %, "12+" → 0 % (b = 0 confirmed). 50–80 % class = the b 9–12
  tail only (≈ 50–65 %). d0 (signal region, in window): data more peaked at 0 than Pythia-matched MC in all centralities (observation).

### 2026-11-09 step 3–4 final
- Retry cluster 42 OK (pair b0to12 kin1: 476 000 ev, 179 220 OS) → the cluster-41 failure was transient. hadd
  `..._cfgset_b0to12.root`: 2 122 000 ev, 1 047 194 OS pairs (== record). Final kinematics plots made from the full inputs.
- Final coverage (slice, beam cells of 24): b 0–5 23, 5–9 18, 9–12 24, "12+" 20; z −71.2 24, −28.5 24, −4.8 15, 18.9 0, 61.6 1.
- Per-b truth pair pT (same-cell ratios): flat for all b within errors, incl. "12+"; b 5–9 ≈ 0.85 ± 0.1 above 50 GeV (18 cells,
  statistical). The preview deviation of "12+" was caused by the missing slice-1 file → NO truth-level b dependence (the HIJING-leak
  check was stopped as unnecessary). Per-z: flat. Per isospin beam: flat (np +40 % ± 30 % in the last bin, statistical).
- Slice stitching (truth pair pT per slice): smooth sum, each slice contributes in its expected range.

### 2026-11-11 reco-ε plots vs Run 2 raw points (user requests 1–3)
- User: reco ε in the Run 2 binnings (q·η = `q_eta_proj_ranges_coarse_incl_gap_run2`, 9 bins; centrality = Run 2 App. F.1 classes
  0–10/10–20/20–30/30–40/40–50/50–60/60–80 %), overlay Run 3 and the Run 2 RAW points (not the fit) in each q·η subplot, overwrite
  `reco_eff_vs_pt_ctr*_tight.png`; remove the Run 2 MC fit from all reco-ε plots; one extra high-resolution PNG with all centralities
  overlaid per q·η subplot. (The request said "trigger efficiencies" in its first sentence; read as reconstruction — every other
  part of it and App. F.1 are reconstruction.)
- Run 2 raw points = `gr_Eff_cent{C}_eta{E}` of `EfficiencyCorrs/EffFiles/MuonRecoEffcyRun2MC_tight.root`: numerator AND denominator at
  truth pT (`EfficiencyCorrs/NoOverlayMC.C`, same definition as ours; `gr_Eff_rec` = numerator at reco pT, not used). C: 0–10→12,
  10–20→13, 20–30→4, 30–40→5, 40–50→6, 50–60→7, 60–80→8 (`muon_reco_effcy_run2.txt`). Run 2 x axis 3.5–20 GeV → frame starts at 3.5.
- `plot_overlay_full_qa_efficiencies.C`: reco view uses the Run 2 binnings; view A overlays Run 2 raw points; all TF1 code removed;
  view D `reco_eff_vs_pt_ctr_overlay_all_qeta_hires_tight.png` (6824×5648 px, gStyle image scaling 4); legends moved into pad 1 when
  the grid has no free pad (9 panels; they were silently dropped before). mu4 plots unchanged (10 coarse bins, §4 classes).
  Stale old-binning PNGs removed (`ctr30_50`, `ctr50_80`, `ctr_overlay_qeta9`).
- Run 3 statistics per class (raw truth muons): 0–10 % 1.21 M … 60–80 % 54 k (b 9–12 tail); all 7 classes drawn.
- Observations: Run 3 ≈ Run 2 within a few % in most cells above 5 GeV; in −0.5 < qη < 0.5 Run 3 is ≈ 5–7 % LOWER than Run 2 above
  ~7 GeV (30–40 %, similar in other classes); the first Run 3 bin (4.5–4.7 GeV) lies below the Run 2 turn-on point at the same pT.

### 2026-11-11 mu4 centrality dependence vs Run 2; d0/z0 binning check
- Run 2 has NO centrality-binned trigger-efficiency ROOT output in our area (`EfficiencyCorrs/TrigEff.C` fills num/den in 14
  centrality bins into `01RootFiles/TrigEff_<name>.root`, not present; Run 2 ε_trig is DATA-driven, their overlay MC had no
  trigger simulation). What Run 2 APPLIED (note §3.1.3 Fig. 7; `TrigEff.C GetTriggerEfficiency`): centrality-integrated ε(pT,qη) ×
  a pT- and qη-independent factor 0.950/1.000/1.021/1.029/1.037/1.041/1.045 (0–10 … 50–60, > 60 %).
- New `plot_overlay_full_qa_mu4_centrality_vs_run2.C` → `trig_eff/mu4_eff_centrality_dependence_vs_run2_tight.{png,csv}`: Run 3
  ε(cent)/ε(10–20 %) per Run 2 qη bin, simple average over the 9 qη bins, in the Fig. 7 pT intervals 4–5/5–6/6–8/8–20 GeV,
  vs the Run 2 factor (normalized to 10–20 %, = unchanged). Reference 10–20 % instead of 0–100 % because our 0–100 % is the
  production's b mix, not a Pb+Pb centrality distribution (user's point).
- **CORRECTION 2026-11-15 (user):** the "Run 2" curve above was the single applied factor, identical in all 4 pT bins — NOT what
  Fig. 7 shows, and the "Run 2 has no centrality-binned output" statement was wrong for Fig. 7. The actual Fig. 7 canvas macros
  are in `EfficiencyCorrs/EffFiles/PbPb_Mu4Effcy_Run2_CentrDep/can_eff_centdep_Mu4_RefAll{40_50,50_60,60_80,80_200}_MuonSelectionCut1.C`
  (comparison use ONLY; NOT placeholders; the centrality-integrated × factor is not used). Pad 2 = Run 2 Tight ε vs centrality
  (q·η-integrated, 7 classes 0–10/10–20/20–30/30–40/**40–60**/60–80/80–100 %), pad 3 = ε/ε(0–100 %) (+ dashed applied factor ±3 %,
  ignored). Macro now parses pad 2 as text, normalizes to 10–20 % (cross-check vs pad 3 in code, throws on mismatch); Run 2 error
  from the two classes' errors (ref point 0); CSV is long-format (`source` = run2/run3; ref-point err = 0 for both).
- Corrected result (Run 3 MC vs Run 2 data, ε(cent)/ε(10–20 %)): Run 2 depends on pT (0–10 %: 0.930/0.958/0.960/0.975 for
  4–5/5–6/6–8/8–20 GeV; 60–80 %: 1.097/1.061/1.009/0.997), Run 3 MC (0.880/0.908/0.921/0.932; 1.203/1.090/1.056/1.014). Run 3 has
  the STRONGER centrality dependence at every pT, by ≈ 0.04–0.05 in 0–10 %, and 4–5 GeV peripheral (40–80 %) is ≈ 0.10 above Run 2
  (Run 2 errors 2–4 % there); 8–20 GeV: Run 2 flat within errors, Run 3 within ≈ 1–2 % of Run 2 above 20 %. Run 3 averages over 9 q·η
  bins, Run 2 is q·η-integrated (not identical weighting).
- d0 / z0 sinθ (user 2026-11-11): the existing comparison IS centrality-binned (0–10/10–20/20–30/30–50/50–80 %), MC = Pythia
  truth-seeded, both legs truth-matched + Tight in the reco signal region, set A (b 0–5/5–9/9–12 summed, "12+" excluded), AMI ×
  isospin / N × w_z weight before shape normalization; data = same signal region and classes. Data d0 peak height (normalized)
  ≈ 4.7 (0–10 %) → 3.8 (50–80 %), MC ≈ 3.0–3.1 in every class: the data–MC gap shrinks toward peripheral (consistent with the
  user's UE-background explanation) but persists in 50–80 %.

## Results & Observations

QA verdict for the 154 farmed datasets (2026-11-09): **no new production misconfiguration found** besides the known "12+" = b 0 (R3).
- **Vertex z / x / y:** every farmed (z, b) is pinned exactly as requested (truth z = request to float precision; reco x −0.700,
  y −0.600 mm, rms 0.01 mm; reco − truth z rms 0.01 mm; 0 events with |Δz| > 1 mm) (`vertex/vertex_summary.csv`).
  The combined-z w_z fractions cannot yet reproduce f_z because z = 18.9 is unfarmed and 61.6 has one cell (f renormalized over
  present z per group) — expected until the production completes.
- **Impact parameter:** centrality (2023 edges) b 0–5 → 0–10 %, 5–9 → 10–30 %, 9–12 → 30–65 %, "12+" → 0 % (b = 0). The 50–80 %
  class is only the b 9–12 tail (≈ 50–65 %); 65–80 % is unpopulated until a true b > 12 sample exists.
- **pT-hat / isospin / b / z:** truth pair pT flat across beams, b and z (same-cell comparison); slices stitch smoothly.
  pT-hat itself is not stored in the fullsim NTP / NTUP.
- **Truth 0–4 GeV mass:** same origin composition for all b (single b dominant 1–3 GeV; J/ψ, ω/φ resonances).
- **Reco ε (Tight):** compared with the Run 2 RAW points in the Run 2 binnings (2026-11-11): agreement within a few % in most cells
  above 5 GeV; |qη| < 0.5 Run 3 ≈ 5–7 % lower above ~7 GeV; ordered with b / centrality (central lowest).
- **mu4 ε (Tight, from 4 GeV):** plateau ≈ 0.9; b 0–5 / 0–10 % about 10 % lower (≈ 0.80–0.85) — occupancy dependence, to be
  compared with data T&P when the overlay trig-eff chain is ported.
- **d0, z0 sinθ (signal-region muons, in window):** Pb+Pb 2024 data are more peaked at 0 than Pythia-matched MC in every
  centrality class (core ≈ 4.7 vs 3.1 normalized height for d0). Not resolved: data contain non-HF / background muons (more prompt),
  and/or the MC IP resolution differs. Possible follow-up: MC prompt (resonance) muons vs data J/ψ-window muons.

## Remaining Work
- **USER RULE 2026-11-24:** a reused HIJING event enters the vertex-z / N_trk^{HI Tight} / FCal distributions (and the derived weights) once
  PER OVERLAID EVENT, i.e. as often as it is used in the efficiencies; never deduplicate HIJING events. (The filler already does this.)
- **USER RULE 2026-11-24 (standing, applies to every dataset farmed later):** a duplicated PYTHIA input event enters ONCE — one copy is removed in
  the NTP and all N (w_z, w_b, σ/N) count kept events only. Implemented automatically in the config-set NTP (Physics Procedure §9); takes effect at
  the next NTP rerun (after the second skim batch); outputs of 2026-11-12 still contain the duplicates.
- Rerun steps 3–4 as more datasets are farmed: `NTupleProcessingCode/submit_pythia_fullsim_overlay_full_sample_condor.sh`, then
  hadd (drop `_kin<k>`), then the two macros (defaults = the hadded files). Input selection is automatic (merging-record.txt).
- When the production is complete: set `allow_missing_slices = false` in the run script for any non-QA use.
- Optional follow-ups for the user: d0/z0 data–MC core difference; mu4 ε central-b drop vs data; pT-hat not stored (NTP change if wanted).
- **TO DO (USER 2026-11-24) — after the SECOND BATCH of skims is finished** (blocked on it; skim doc owns the batch): (1) redo the
  FCal ΣE_T, N_trk^{HI Tight} and vertex-z data–MC comparison plots with ALL statistics available (rerun NTP first: the MC group
  weights and the input list are tied to the NTP's event_tree / cfgset_counts); (2) derive TWO ADDITIONAL MC event weights so that the
  MC vertex-z distribution and the MC N_trk^{HI Tight} distribution agree with the Pb+Pb 2024 data. Inputs to settle before (2):
  the HIJING-event reuse and the f_z cell issue of the 2026-11-24 entry below.
- Cleanup (deletion was not permitted to the agent): smoke-test NTP outputs `<sample>/*_smoketest.root`, dev plots
  `plots/hijing_overlay_full_sample_qa/_devtest_{eff,kin,kin_preview}/`; per-slice inputs `<sample>/*_kin[0-5]*.root` (hadded).
- **EVENT-GEOMETRY WEIGHTS (2026-11-27) — PENDING USER APPROVAL; nothing downstream uses them yet.** After approval: wire
  `OverlayEvGeo::Factor` + `OccupancyCentrality` into ALL 11 direct consumers (2026-11-26 entry; single-muon AND pair, RDF and standalone; call
  CheckNtpFile/Get before any RDF loop), then rerun every affected overlay product (pbpb_overlay_full_efficiencies.md chain, reco-eff, template-fit
  stacks, QA). Re-derive the weights after EVERY NTP rerun on a new farm record (dynamic w_z; CheckNtpFile enforces it). TO DO: N_trk domain
  0–80 % once the b > 12 fm set (b0to12p) is in the NTP (removes the D9 edge discontinuity).

## Latest Stage

2026-12-07: D18 (user) — N_trk weight over the FULL range (MC no centrality cut, data FCal 0–80 %) DERIVED (tag frozen20261125_sumkde_full,
2026-12-07 RESULTS entry) + plots. 2026-12-07 (user): adopted for the TRIGGER-efficiency chain only (OverlayEvGeo::kTrigTag; pbpb_overlay_full_efficiencies.md D29, R15); reco chain + helper default stay on frozen20261125_sumkde pending the reco update; crossx/R_AA not rerun.

2026-12-02: D17 user decision "Approve, wire it in" → the event-geometry weights (w_z + N_trk KDE, tag frozen20261125_sumkde) and the
occupancy-matched centrality are APPLIED to every FULL-overlay efficiency consumer — implementation, reruns and reviews are owned by
`pbpb_overlay_full_efficiencies.md` D26 (helper `MuonObjectsParamsAndHelpers/OverlayEventGeometryRDF.h`). The "11 consumers, not yet wired" note
of 2026-11-27 is superseded.

2026-11-09: steps 1–5 DONE for the 154 datasets farmed at 17:39 EST. Next = periodic reruns (Remaining Work).

### 2026-11-11 — "12+" (b = 0 fm) shown ONLY in impact_parameter/ plots
`plot_overlay_full_qa_kinematics.C`: `bShown` = {0,1,2} for every plot (vertex, pair_pt, truth_mass, other/event_counts grid, vertex_summary.csv); `bShownIP` (= + "12+") only for `impact_parameter/` (centrality_per_b, fcal_et_per_b_event_tree, truth_pair_pt_per_b). Rerun done. The 12+ NTUPs are being removed from LGD, so the impact_parameter plots (made while the 12+ ntuple still existed) are backed up at `plots/hijing_overlay_full_sample_qa/impact_parameter_backup_wrong_ip12+/` — they cannot be reproduced after removal; a rerun without set B will drop 12+ from them. `cfgset_counts.csv` still lists 12+ (bookkeeping table, not a plot).

### 2026-11-16 — PLAN: event-level FCal ΣE_T and N_trk^HI-Tight, Pb+Pb 2024 data vs overlay MC (user request)
User: are the MC event-geometry variables (FCal ΣE_T, N_trk^{HI Tight}) shaped like data, i.e. is an MC reweighting needed?
2 PNGs (linear y, log y), 2 panels (FCal left, N_trk right), Pb+Pb 2024 data vs overlay MC with the CURRENT production weight.
User decisions (2026-11-16): EVENT-level (one entry per event, not per pair); STANDALONE from the raw NTUPs (no NTP rerun);
event-level HLT_mu4_L1MU3V in both (data skim is triggered; no per-muon match); >= 2 raw reco muons (muon collection size, no WP,
no truth match) — data per the user (MC filters on 2 truth muons), applied to MC too for an identical reco-level selection; data after
the 5 event-selection cuts + bad run/LB exclusion, mirrored EXACTLY from PbPbExtras::PassEventSel (same logic as
plotting_codes/event_selection/fill_pbpb_evsel_run_lb_diag.cxx). N_trk^{HI Tight} = trk_numqual[3] (pT > 400 MeV); FCal = (FCal_Et_P+FCal_Et_N)
MeV -> TeV. MC weight = the NTP event_tree weight, constant per (slice, beam, z, b) group (checked: 155 groups, spread 0), attached by
config; MC input = exactly the NTP's datasets (groups present in event_tree; per-group raw entries must equal cfgset_counts). No MC
event selection (ZDC not simulated). Shapes normalized by the weighted event count in 0–50 % (fully populated by b < 12 fm), centrality
edges of the 2023/2024 FCal calibration drawn. Diagnosis plots (exempt from /review-plot). Output plots/hijing_overlay_full_sample_qa/event_geometry/.

### 2026-11-16 — RESULTS: event-level FCal ΣE_T / N_trk^HI-Tight, Pb+Pb 2024 data vs overlay MC (diagnosis)
- Code: `plotting_codes/overlay_full_sample_qa/build_event_geometry_mc_inputs.py` (MC input list = exactly the NTP's datasets: 155 groups, record
  entries == NTP n_events in every group, 1008 raw files; 46 record groups farmed after the NTP skipped), `fill_event_geometry.cxx` (standalone
  raw-NTUP filler, selection as in the plan; data event selection = line-by-line PbPbExtras::PassEventSel), `plot_event_geometry.cxx`.
  Fill: 22 local jobs, all rc 0; hists `plots/hijing_overlay_full_sample_qa/event_geometry/hists/{data_pbpb24,mc_overlay_full}.root`.
- Counts: data 92 650 031 read → HLT_mu4 84 844 777 → ≥ 2 muons 50 484 259 → event selection 50 120 561 (99.3 %). MC: Σw read = 84.67 =
  the NTP event_tree Σw (all 2 953 000 events); HLT_mu4 85 %, ≥ 2 reco muons 84 % of Σw; 2 579 931 events filled.
- Plots: `event_geometry/fcal_ntrk_data_vs_overlay_{liny,logy}.png` (normalized to the 0–50 % event count of each sample; ratio data/MC).
- Fractions of 0–80 % events per crossx class (data | MC | data/MC): 0–5 % 0.263 | 0.251 | 1.05; 5–10 % 0.215 | 0.121 | 1.78; 10–20 % 0.271 |
  0.138 | 1.96; 20–30 % 0.140 | 0.144 | 0.97; 30–50 % 0.094 | 0.246 | 0.38; 50–80 % 0.018 | 0.100 | 0.17.
- FINDINGS: (1) the MC b mix (1/3 per b interval, flat-in-interval) is far from the data's (hard-process ∝ T_AB(b)) centrality distribution:
  data/MC ratio 0.1–2.3 across FCal, with b-interval structure (MC peaks at the b 9–12 fm region ≈ 0.4–0.6 TeV and b 0–5 fm ≈ 4–4.3 TeV).
  (2) HIJING FCal ΣE_T is TOO HIGH in central events: data end at ≈ 4.8 TeV, MC extends to ≥ 5.6 TeV; 8.1 % of MC 0–80 % events have
  FCal > 4.8 TeV (data 0.85 %); mean FCal in the 0–5 % class 4.54 (MC) vs 4.29 TeV (data). N_trk^{HI Tight} tail also longer in MC (to ≈ 3450 vs
  ≈ 3000). → with the data FCal edges, MC central events are classified MORE central than data events of the same occupancy; (2) is a
  calibration/shape mismatch, (1) is a weighting choice. Neither is reweighted (nothing changed; user to decide).
- (3) FCal ↔ occupancy relation differs: ⟨N_trk^{HI Tight}⟩ at fixed FCal, data/MC = 0.95 (0.1 TeV), 1.07 (0.5), 1.08 (1.0), 1.14 (2.0), 1.17 (2.5),
  1.16 (3.0–3.5), 1.14 (4.0–4.8) (profile of h_ntrk_vs_fcal). I.e. an MC event in a given FCal class has ≈ 14 % FEWER HI-Tight tracks than a data event
  of the same class (consistent with the TEST-sample ratio 0.91 in hijing_overlay_pbpb24_test_sample_skim.md). FCal-defined MC classes are therefore
  NOT occupancy-matched to the data classes — the direction of the efficiency bias depends on whether the relevant (ID / MS) occupancy is
  better tracked by FCal or by N_trk. Open for the user: occupancy-matched MC centrality (e.g. FCal percentile matching or a FCal scale) and/or
  a data-driven b (centrality) reweighting of the MC.

### 2026-11-24 — MC statistics of the event_geometry plots; HIJING-event reuse; vertex-z data vs MC (user request)
Plan: (1) look for hidden requirements / statistics loss in the event_geometry MC; (2) vertex-z data vs MC with the current weights
(MC incl. w_z, data unweighted), same selection; (3) note on the two future weights (Remaining Work). Diagnosis plots.
- **No hidden MC cut.** Events: NTP of 2026-11-12 = 2 953 000 (farm 2026-11-18: 260 records incl. later ones; `available_ok` 5.097 M) →
  the plots are FROZEN to the 11-12 NTP (46 groups farmed later skipped). HLT_mu4 85.4 %, ≥ 2 muons 98.2 % of those (Σw) → 2 579 931 filled.
  Skim |z_PV0| < 250 mm ∧ nVtx ≥ 2 applies to data AND MC, loses no MC event (entries == AOD events). Σw-based N_eff = 909 548 filled
  (1 066 116 of 2.953 M before selection): 1–1.6 % per 40 GeV FCal bin.
- **ROOT CAUSE of the scatter (~20–40 % bin to bin, ≫ 1–1.6 %): the SAME HIJING events are reused.** Residuals of the raw FCal spectrum
  (20 GeV bins, minus neighbour mean) of kin 0–2 vs kin 3–5 (independent Pythia) at fixed (z, b): correlation 0.97–0.99, rms 0.24–0.53 vs
  Poisson 0.03–0.07. Truth fingerprint (first 60 truth pT after the barcode reset to 1 = HIJING block): b 0–5 490, b 5–9 500, b 9–12 500
  distinct HIJING events per (z, b) in ALL 15 configs (z 0–2 sampled 4 k–52 k events, z 3–4 4 k–18 k); different datasets (kin, beam) use the same set,
  every file uses all of it; no overlap between any configs (7450 distinct over the 15). Within one HIJING event FCal rms 0.009 TeV, N_trk rms 7–18 (between:
  0.28–0.67 TeV, 154–368). The HIJING HITS pools hold 49 000 (49 files; b 0–5) / 50 000 (50 files) events per (z, b) (rucio merge.HITS e8613_s468x_s4688):
  **exactly 1 % used** (490 = 49 × 10, 500 = 50 × 10; suggests the first 10 events of each file, not verified which).
  Consequence: plotted error bars are far too small, and more merges of the same configs do NOT reduce the scatter of event-geometry
  quantities; only the 5 z points × 3 b (7 450 HIJING events in total) do. N_trk / FCal weights derived bin-by-bin would fit these spikes.
  Occupancy-dependent quantities (trigger, reco ε vs centrality) have correlated statistics beyond their quoted errors (size not measured).
  USER 2026-11-24: reuse of the HIJING pool across slices/isospins is ACCEPTED; reuse of PYTHIA input events is NOT allowed (next entry). USER 2026-11-25: using only 1 % of the pool is NOT acceptable → reported (2026-11-25 entry).
- Vertex z: `fill_event_geometry.cxx` + `h_vtxz` (vtx_z[0], 0.1 mm bins; rerun bit-identical for h_fcal/h_ntrk/h_cnt, hists in
  `event_geometry/hists/vtxz_20261124/`), `plot_vtxz_data_vs_overlay.cxx` → `event_geometry/vtxz_data_vs_overlay.png`.
  Data: mean −5.62, rms 47.68 mm, Gaussian fit μ −5.56, σ 48.43 → the model N(−4.8, 47.4) is good. MC (11-12 NTP): mean −26.2, rms 22.2
  (z = 18.9 / 61.6 nearly absent). Fractions in midpoint cells, data | MC | f_z: 0.179|0.145|0.08, 0.230|0.527|0.23, 0.193|0.306|0.38,
  0.227|0.022|0.23, 0.171|0.002|0.08.
- **f_z does not reproduce the Gaussian width even when complete:** rms 31.05 mm vs 47.4; data / f_z = 2.24, 1.00, 0.51, 0.99, 2.13. The 5 points are the
  0.08/0.31/0.50/0.69/0.92 quantiles and f_z are the probabilities BETWEEN them (0.08 tail, 0.23, 0.38 = the whole [−28.5, 18.9], ...), assigned
  to the points; the outermost 8 % each side sit at ±1.4σ, and each interior interval is pulled toward the centre. Midpoint-cell Gaussian
  masses: 0.171/0.231/0.197/0.231/0.171. f_z NOT changed (user decision); to be settled with the new z weight.

### 2026-11-24 — Pythia-event duplication audit of the farm (event-level, all 260 recorded datasets, 5 096 940 events)
Key = (beam, slice) + eventNumber + (pT, η) of the first two truth muons; all events read (= recorded, 0 dataset mismatches).
- Within one dataset: 0 duplicates. Same muons with a different eventNumber: 0. 22 of 24 (beam, slice): 0 duplicates.
- **19 985 duplicated Pythia events (0.39 % of the farm), only pTH70_125 pp (9 986 of 220 000 = 4.5 %) and pn (9 999 of 165 000 = 6.1 %)**, 4 dataset pairs,
  5000 events = one shared EVNT file each (same z, different b): pp 72752/72832 (tid53149337 / 53149733, z −71.2, b 5–9 / 9–12), pp 72850/72865
  (53160782 / 53181157, z −4.8, b 0–5 / 5–9), pn 72752/72832 (53149322 / 53149691, z −71.2, b 5–9 / 9–12), pn 72838/72847 (53158406 / 53158646, z −28.5,
  b 0–5 / 5–9). = skim doc R1 (metadata), now confirmed in the NTUPs. (4999 / 4986 matches in two pairs, remainder not matched by the fingerprint.)
- The other 4 R1 overlaps between valid requests were not both farmed on 11-18 (pp 72886/72887, 72889/72897; pn 72865/72866, 72869/72886)
  → up to 40 000 duplicates when complete.
- Effect: each dataset is normalized by its own N, so no normalization bias; the copies are correlated (statistical errors at high pair pT slightly underestimated).
  **Superseded same day (USER): one copy removed in the NTP (Physics Procedure §9).** eventNumber alone gives exactly 10 000 (pp) + 10 000 (pn); the 15
  extra ones are the same events with truth-muon pT differing by ≲ 1e-4 (hence the 1e-3 tolerance), so the total is 20 000.

### 2026-11-24 — one copy per Pythia event implemented in the NTP (Physics Procedure §9)
`PythiaAlgCoreT.{h,c}` (`FindPythiaDuplicates`, N_norm), `PythiaFullSimOverlayExtras.h` (tree `dropped_pythia_duplicates`); raw readers
`build_event_geometry_mc_inputs.py` / `fill_event_geometry.cxx` mirror the drop. Throws if an eventNumber repeats within one dataset or a config is emptied;
same eventNumber with different muons = kept + WARNING. Mock farm (pn 53149322 + 53149691 + one pp/np/nn dataset, full loop): 5000 dropped, event_tree
60 000 = 65 000 − 5000, pn N = 25 000, Σw per (beam, b) = rows × σε r/N × w_z w_b. /review-analysis-code PASS it.1 (7 INFO; two made hard errors, wording fixed).
No production rerun (after the second batch).

### 2026-11-25 — HIJING 1 % usage: USER says NOT acceptable → report to production; direct evidence collected
(Clarification: reuse of the same HIJING pool across slices/isospins is expected; using only 1 % of the pool is not.) Root cause from the pile
task configuration (task 53198982, req 72900): nEventsPerJob = 10, `--inputCavernHitsFile` = ONE whole HIJING HITS file (1000 events) per job,
`--numberOfCavernBkg=1`, `--skipEvents` applies to the Pythia input only, no skip for the cavern input → every job reads HIJING events 1–10 of its
file. Job logs (runargs.HITtoRDO of jobs 1, 2, 150, 1000) confirm. In the merged NTUP every 10-event block (one pile job) holds 10 distinct HIJING
events and only 49 disjoint 10-event sets occur (one per HIJING file). Evidence bundle + README: `~/usatlasdata/dimuon_data/hijing_overlay_bkg_reuse_evidence/`.
Report to production is the user's (draft given in chat).

### 2026-11-25 — PLAN: event-geometry replot on the 7.07 M-event NTP + vertex-z / N_trk^{HI Tight} weight proposals (user request)
User: (1) remake vertex z / FCal ΣE_T / N_trk^{HI Tight} data–MC plots with all LGD statistics (expected to help little: 490–500 HIJING
events per (z, b)); (2) derive weights NOW with the current sample (HIJING fix ≥ 2–3 weeks away): (2a) smoothing proposal for N_trk;
(2b) vertex z — log-y view, how to reweight 5 discrete points to the continuous data distribution, "dynamic" fractions that must be
re-derived whenever newly farmed datasets change the per-z proportions (note in this doc AND in code).
- Input NTP: NOT resubmitted by this session — session "hijing skim" runs it (pbpb_overlay_full_efficiencies.md step 17, Condor 2975,
  frozen record `merging-record_frozen_20261125.txt` = 345 merges, 7 071 920 events, b0to12, allow_missing_slices false) and hadds; this
  session consumes the hadded pair output only (event_tree / cfgset_counts / dropped_pythia_duplicates), writes nothing in the sample dir.
- Then: build_event_geometry_mc_inputs.py (reads the NTP's frozen-record stamp; no date cut) → fill_event_geometry.cxx (MC refill; data
  hists reused — data selection unchanged) into a NEW hist dir `event_geometry/hists/frozen20261125/` → plots (vertex z in lin + log y).
- Pre-check (2026-11-25, 11-24 MC hists): the MC vertex peaks ARE isolated — 100.000000 % of the MC weight within 0.2 mm of the 5 points
  (reco PV resolution ≈ 0.01 mm); no tail exists to see in log y. A per-event weight can only set the 5 peak fractions.
- Frozen record z coverage: events per z 1.358/1.512/1.479/1.418/1.305 M (0.19–0.21 each); 60 of 72 (beam, slice, b) groups have all 5 z,
  10 have 4, 2 have 2 → with this sample the combined-z mismatch is dominated by f_z itself (rms 31 vs 48 mm), not by incompleteness.
- Weights: proposals to the user before any code (stop-and-ask: target fractions, N_trk smoothing, normalization domain).
- 2026-11-26 code (uncommitted, pending review): `fill_event_geometry.cxx` + h_ntrk_fine / h_ntrk_fine_c050 (1-track bins) + MC per-event tree
  `ev` (key, HIJING fingerprint hj, ntrk, fcal, vz, w, w_vtxz); smoke on 2 MC files (3104 filled) + 200 k data events OK.
- USER Q 2026-11-26 (provenance / where to apply). Facts: the weight inputs are the STANDALONE raw-NTUP filler (event level; user
  decision 2026-11-16), NTP output used only for the MC group weights + input list. NTP carriers: pair objects (MuonPairPbPb) carry
  ntrk_HItight (= trk_numqual[3], same as the filler), FCal_Et, m1/m2.ev_vtx_z, ev_cfg_vtxz/b, ev_beam, ev_kin, ev_w_vtxz → both weights
  applicable DOWNSTREAM to pair products. Single-muon objects (MuonOverlayCfgExtra: reco-eff single, mu4 trig eff) carry vertex z / cfg /
  ev_w_vtxz / ev_FCal_Et but NO N_trk; the overlay event_tree has no N_trk, no HLT_mu4 flag, no raw-muon count.
- USER 2026-11-26: (D11) the weights are EVENT-level → the derivation is ALWAYS event-level (never from signal-region pairs); the weight
  derivation stays in the STANDALONE code (not moved into the NTP). Event weight is computed only in the NTP; downstream code multiplies
  analysis factors on `weight` (SF/ε trigger weights, data η^pair reweighting in the split closure) = precedent for downstream application.
  Pair objects already carry ntrk_HItight in all overlay pair modes; single-muon objects need a new event-level field (location + rerun of
  the two single-muon modes asked to the user).
- 2026-11-26 data refill (frozen20261125 hist dir, 16 local jobs): h_fcal / h_ntrk / h_vtxz / h_cnt BIT-IDENTICAL to the 11-24 fill (50 120 561
  events); new h_ntrk_fine_c050 = 49 198 543 (98.2 % of the selected data events are in 0–50 %).
- NEW `derive_event_geometry_weights.cxx` (D7–D9): hat F_z from data h_vtxz; dynamic w_z(new) per (slice, beam, z, b) from the NTP cfgset_counts
  (tree `w_vtxz_groups`); per-b weighted KDE (Silverman h_b on distinct-HIJING counts), data smoothed with the local MC kernel, normalization c
  (0–50 % MC yield preserved), Poisson bootstrap over distinct HIJING events, bandwidth ×0.5/×2; output
  `/usatlas/u/yuhanguo/usatlasdata/dimuon_data/hijing_overlay_event_geometry_weights/event_geometry_weights_<tag>.root` (+ validation hists).
  NEW `plot_event_geometry_weights.cxx` → `plots/.../event_geometry/weights_<tag>/{ntrk_weight,ntrk_fcal_closure,vtxz_fractions}.png`.
  `plot_event_geometry.cxx` / `plot_vtxz_data_vs_overlay.cxx`: hist_dir argument, outputs in `event_geometry/<hist_dir>/`, vertex z lin + log y.
  Test (41 of 1008 old-NTP MC files, scratch): F = 0.1871/0.2229/0.1915/0.2200/0.1785; h_b = 72 / 68 / 33 tracks (b 0–5 / 5–9 / 9–12; distinct
  HIJING events in 0–50 %: 1470 / 1500 / 705), c = 1.003; w(N_trk) 0.1 (N 200) … 2.5 (N 2600), bootstrap rms 0.02–0.2, bandwidth variation
  ≲ 10 % in the bulk. N_trk closure ≈ 1 after the weight; FCal stays off (expected, HIJING FCal too high — the weight does not use FCal).

### 2026-11-26 — production derivation on the 7.07 M-event NTP (frozen 11-25 record) + helper + single-muon field
- NTP (pair, hadded by session "hijing skim" 11:52): 344 groups == frozen record, 7 031 920 events + 40 000 dropped Pythia duplicates.
  MC refill 12 local jobs: 6 162 414 selected events, 7 450 distinct HIJING events (= the pool count). Data: unchanged (bit-identical).
- Weights `/usatlas/u/yuhanguo/usatlasdata/dimuon_data/hijing_overlay_event_geometry_weights/event_geometry_weights_frozen20261125.root`:
  F = 0.1871/0.2229/0.1915/0.2200/0.1785; selection eff per (slice, beam, z, b) 0.762–0.935, z-dependence within a slice < 0.5 % (D7b tiny);
  raked w_z 0.20–3.80 (18 tables, ≤ 71 iterations) → selected MC z fractions = F exactly (before: 0.065/0.245/0.380/0.237/0.073 with f_z;
  0.153/0.248/0.200/0.234/0.166 with per-group renormalization). N_trk: h_b = 66.2/62.8/27.1 tracks (n_b = 2450/2500/1920 distinct HIJING
  events in 0–50 %), c = 1.0007, w ∈ [0.05, 2.28] over the valid range [194, 3492]; N_trk closure ≈ 1 except the low edge (N ≲ 350, 0.8);
  FCal unchanged mismatch (HIJING FCal too high), as expected.
- Plots: `plots/hijing_overlay_full_sample_qa/event_geometry/frozen20261125/{fcal_ntrk_data_vs_overlay,vtxz_data_vs_overlay}_{liny,logy}.png`
  (production weights) and `.../event_geometry/weights_frozen20261125/{ntrk_weight,ntrk_fcal_closure,vtxz_fractions}.png`.
- Helper `OverlayEventGeometryWeight.h` tested on the pair NTP: CheckNtpFile OK (wrong file throws); 2 M OS pairs Σw·factor/Σw = 0.999,
  0 events outside the N_trk range.
- Downstream consumers (two independent enumerations, agree): 11 direct weighted readers — single-muon: FillMCTrigEffHists Step 1 (mupt4),
  plot_single_muon_reco_effcy, plot_muon_truth_q_eta_spectrum, QA plot_overlay_full_qa_efficiencies / _mu4_centrality_vs_run2; pair:
  RDFBasedHistFillingPythiaFullsimOverlay (weight map RDFBasedHistFillingPythia.cxx:13), FillMCTrigEffHists Steps 2–4, FillPbPbMCTrigEffClosure,
  fill_pp24_fullsim_pair_bin_migration.C (via fill_overlay_..., incl. the raw Sum("weight") counters), fill_overlay_fullsim_reco_eff_split_closure.C,
  plot_template_fit_category_stacks.cxx (reco_seeded), QA plot_overlay_full_qa_kinematics.C. The 3 event-geometry derivation codes must keep the raw weight.
- ev_ntrk_HItight: change made in worktree `<sample>/logs/wt_ntrk_field_20261126` (shared checkout was edited ~12:05–12:12 then restored
  with original mtimes; session "hijing skim" verified no library rebuilt). Smoke (300 ev, kin2, both single-muon modes): branch filled (e.g. 2713 at
  FCal 4.96 TeV). Condor 2977 (12 jobs, tag ntrkfield20261126, frozen record) running.
- Review it.2 fixes: plot y title; helper Key() throws outside b0to12 indices; weights file stores `config_set` (from the NTP name), CheckNtpFile
  requires the `_cfgset_<set>` token. NEW `weights_frozen20261125/ntrk_closure_per_class.png` (reviewer INFO 3).
- **FINDING (2026-11-26, per FCal centrality class, data | MC new w_z | MC new w_z × w(N_trk)):** ⟨N_trk⟩ 0–5 % 2530 | 2359 | 2380 (data/MC 1.06);
  5–10 % 2090 | 1837 | 1824 (1.15); 10–20 % 1611 | 1379 | 1408 (1.15); 20–30 % 1090 | 948 | 967 (1.13); 30–50 % 627 | 494 | 567 (1.11). Class
  fractions of 0–50 %: 0–5 % 0.268 | 0.272 | **0.432**; 5–10 % 0.213 | 0.135 | 0.177; 10–20 % 0.282 | 0.152 | 0.205; 20–30 % 0.140 | 0.161 | 0.110;
  30–50 % 0.099 | 0.280 | 0.077. → The inclusive N_trk weight matches N_trk but NOT the within-class occupancy (MC 6–15 % low in every FCal class, as
  on 11-16) and it DISTORTS the FCal class populations (0–5 % 0.27 → 0.43), because HIJING's FCal–N_trk relation differs from data (FCal too high
  at fixed N_trk). A 1D weight cannot match both. Method question to the USER (stop-and-ask) before review it.3.

### 2026-11-27 — D13 occupancy-matched centrality: results (frozen 11-25 record)
- Occupancy edges (data map): 5 % 2281.0, 10 % 1894.4, 20 % 1291.3, 30 % 851.2, 50 % 315.5, 80 % 41.6 tracks. N_trk weight: h_b 66.2/62.8/25.7,
  n_b 2450/2500/1947, c = 1.00093, valid range [316, 3492], max 2.24 at 2595. w_z unchanged (raking; selected z fractions = F).
- `<N_trk>` ± std. dev. [fraction of 0–50 %] (`/usatlas/u/yuhanguo/usatlasdata/dimuon_data/hijing_overlay_event_geometry_weights/event_geometry_ntrk_per_class_frozen20261125.txt`):
  | class | data (FCal) | MC FCal, w_z | MC FCal, w_z w(N) | MC occupancy, w_z w(N) |
  | 0–5 % | 2530 ± 177 [0.266] | 2367 ± 299 [0.272] | 2381 ± 253 [0.422] | 2543 ± 171 [0.265] |
  | 5–10 % | 2090 ± 136 [0.214] | 1838 ± 123 [0.136] | 1825 ± 125 [0.175] | 2087 ± 111 [0.217] |
  | 10–20 % | 1611 ± 187 [0.281] | 1379 ± 165 [0.152] | 1408 ± 158 [0.200] | 1610 ± 173 [0.277] |
  | 20–30 % | 1090 ± 138 [0.141] | 946 ± 119 [0.163] | 966 ± 121 [0.109] | 1085 ± 127 [0.143] |
  | 30–50 % | 627 ± 159 [0.097] | 492 ± 138 [0.276] | 506 ± 164 [0.094] | 622 ± 152 [0.097] |
  (data ⟨N_trk⟩ / std. dev. from the 20-track × 0.02 TeV 2D histogram, class by FCal bin centre; data fractions exactly from h_fcal; MC exact per event.) Occupancy classes: ⟨N_trk⟩ within 0.8 %,
  populations within 0.005 of data; FCal classes: ⟨N_trk⟩ 6–21 % low.
- Plots `plots/hijing_overlay_full_sample_qa/event_geometry/weights_frozen20261125/`: ntrk_vs_fcal_profile.png (data/MC of ⟨N_trk⟩ 1.03–1.15 vs FCal),
  ntrk_closure_per_class.png, ntrk_weight.png, ntrk_fcal_closure.png, vtxz_fractions.png.
- Single-muon NTP rerun (Condor 2977, worktree snapshot, all 12 jobs rc 0) hadded 2026-11-27 00:17 (old merges → backup/*.bak_20261127_001736): mupt4
  merge identical to the 12:00 one (11 719 661 entries, Σ ev_weight 141.837534, 344 groups, 7 031 920 events) + ev_ntrk_HItight (0 unfilled, mean 1185);
  single_muon 10 871 804 muons, Σ 115.218252, ev_ntrk_HItight 0 unfilled.
- Helper (new signature Factor(kin, beam, z, b, ev_w_vtxz, ntrk), OccupancyCentrality(ntrk)) on 3 M single muons: Σw·factor/Σw = 1.042, 0 outside the
  validity range; b0to12p name and b = 3 throw.
- Review it.3 (INFO, wording): MC occupancy-class populations equal the data FCal-class populations only up to the finite distinct-HIJING statistics
  (raw MC N_trk lumpy at ~500 HIJING events per class, smooth weight): residual ≤ 0.004 absolute (≤ 1.5 % relative), NOT a bin-edge effect; on the data
  side the quantile map is exact (≤ 0.0003). Data class fractions in the table now come exactly from h_fcal. Hard N_trk class edges in MC vs smeared
  N_trk tails of data FCal classes → MC within-class std. dev. smaller (5–10 %: 111 vs 136; 10–20 %: 173 vs 187; 20–30 %: 127 vs 138); means match within
  0.8 % — adequate if efficiencies are ~linear in occupancy within a class.
- **Caveat:** the N_trk weight is DISCONTINUOUS at the D9 domain edge (N_trk 315 → 316: w 1 → 0.126) — the MC (b 9–12 fm pile-up) over-populates the
  peripheral end of 0–50 % while 50–80 % is uncorrected by decision; resolves with the 0–80 % domain once the b > 12 fm set exists.
- 2026-11-27: NEW `weights_frozen20261125/vtxz_weight_illustration.png` (user request: "how we go from discrete to continuous"): data dN/dz split into the
  linear-interpolation components data × φ_i(z) (areas = F_i), the hat functions φ_i(z), and the per-point fractions (target F_i, MC production w_z, MC new
  w_z). /review-plot APPROVED it.3.

### 2026-12-02 — PLAN: N_trk KDE on the SUMMED MC (D14) + "min-stat" question + replot (user request)
User: (1) smooth the SUM of the raw per-b MC N_trk histograms instead of summing per-b KDEs (better transition between b slices);
(2) the N_trk closure is cut at ≈ 300 — min-stat cut? lift it; (3) before/after weight + closure plots, replot all N_trk/FCal plots of
weights_frozen20261125 into a new dir; (4) record that the FCal ΣE_T data/MC mismatch does not matter for the efficiencies.
- (2) ANSWER: there is NO min-event/bin cut in derive_event_geometry_weights.cxx. The edge at N_trk = 316 is the D9/D13 domain (occupancy
  0–50 %, data quantile map); the closure panel is drawn/normalized inside it. USER 2026-12-02: KEEP the 0–50 % domain (0–80 % still waits
  for the b > 12 fm set). → no min-stat change; the requested "before/after" = before/after the smoothing change only.
- (1) USER 2026-12-02 bandwidth choice: local balloon kernel h(N) = Σ_b s_b(N) h_b (s_b from the per-b pilot KDEs, h_b Silverman per b as
  before), applied to the SUMMED raw MC histogram AND to the data with the identical kernel.
- Output: weights file tag `frozen20261125_sumkde` (old `frozen20261125` kept for the comparison), plots `event_geometry/weights_frozen20261125_sumkde/`
  + comparison `event_geometry/weights_compare_frozen20261125_vs_frozen20261125_sumkde/`. Weights still PENDING approval; nothing downstream uses them.
- Reviews: derive change → /review-analysis-code (§D8 with D14); weight/closure plots feed an applied correction → /review-plot.

### 2026-12-02 — RESULTS: D14 summed-MC KDE (tag frozen20261125_sumkde)
- Code: `derive_event_geometry_weights.cxx` Weight(): pilot per-b KDEs → h(N); p_MC = KDE(Σ_b raw MC); p_data = KDE(data) with the same h(N);
  both 0 below the domain threshold (without it the balloon kernel, dominated there by the widest pilot tail h = 66, leaked the edge peak down to
  N ≈ 180 — cosmetic, w never evaluated there; c absorbs it). New `out_tag` argument (weights ROOT + per-class table); default tag = `<hist_dir>_sumkde`, so a D14 run cannot overwrite the D8 reference files. An intermediate run wrote the
  table under the OLD name; `event_geometry_ntrk_per_class_frozen20261125.txt` regenerated with the HEAD code (identical to the 11-27 values).
- Inputs unchanged: h_b 66.2/62.8/25.7, n_b 2450/2500/1947, domain N_trk ≥ 316, valid range [316, 3492], w_z unchanged.
- w new/old: two regions in the b 9–12 / 5–9 fm transition — [500, 695] up to +3.6 % (N 578) and [706, 987] down to −2.9 % (N 792); everywhere
  else in [316, 3492] within 0.5 % (≤ 0.4 % at 1500–2000, h_b of b 0–5 and 5–9 nearly equal). Max |Δw| / bootstrap rms = 0.70 (N 896); no new
  discontinuity (reviewer scan); max w 2.240 at 2595 unchanged; c = 1.00921 vs 1.00093 (D8) — absorbed. Closure (N_trk, FCal) visually unchanged;
  per-class table changes ≤ 1 track in the means, ≤ 0.001 in the fractions.
- Plots: `plots/hijing_overlay_full_sample_qa/event_geometry/weights_frozen20261125_sumkde/` (all 9 plots of the weights_frozen20261125 set,
  regenerated with D14) and `.../event_geometry/weights_compare_frozen20261125_vs_frozen20261125_sumkde/{ntrk_weight_compare,ntrk_fcal_closure_compare}.png`
  (new macro `plot_event_geometry_weights_compare.cxx`).
- Helper `OverlayEventGeometryWeight.h` default tag → `frozen20261125_sumkde` (tested: CheckNtpFile OK, NTrkFactor(600) = 0.3908). Still PENDING approval.
- Reviews 2026-12-02: /review-analysis-code APPROVED it.2 (default tag method-suffixed `<hist_dir>_sumkde` so D8 outputs cannot be clobbered; D8 marked
  superseded); /review-plot APPROVED it.2 (per-class y-title crop fixed: margin 0.23, centred title; display components `kde_mc_c050_b*` = s_b p_MC
  now sum exactly to the total). Weights still PENDING user approval; nothing downstream uses them.

### 2026-12-02 — D14b / D16 recorded (user); ntrk_weight.png without per-b curves
- derive_event_geometry_weights.cxx: per-b display components (`kde_mc_c050_b*`) no longer written; pilot KDEs internal only. Weights rerun: identical
  (c = 1.00921, same w table). `weights_frozen20261125_sumkde/ntrk_weight.png` top panel = data smoothed, MC smoothed, MC not smoothed.

### 2026-12-02 — PLAN: efficiency impact of the NEW vertex-z weight (D17, user request)
User: the hat-function (linear-interpolation) z weight looks reasonable, but its effect on efficiencies is not obvious (weight enters numerator AND
denominator) → before approving it for all MC efficiencies, compare WITH vs WITHOUT the new w_z, both on top of the APPROVED N_trk^{HI Tight}
weight (D14 sum-then-smooth, **APPROVED by the user 2026-12-02**) and the original NTP weight:
- variant `ntrk`      : w = weight_NTP (incl. the production f_z w_vtxz) × NTrkFactor(N_trk)
- variant `ntrk_vtxz` : w = weight_NTP × VtxZFactor (w_z new / w_vtxz NTP) × NTrkFactor(N_trk)
MC centrality in BOTH variants = occupancy-matched (D13, OccupancyCentrality(N_trk)), the 6 crossx classes; tag `frozen20261125_sumkde`; only w_z differs.
Products (opt-in env `OVERLAY_EVGEO_STUDY` = ntrk | ntrk_vtxz, overlay FULL only, distinct `_evgeo_<variant>` names, nominal untouched):
(1) mu4 Step 1 (FillMCTrigEffHists, Step 1 only; Step 2 skipped): raw ε (Mu4FineQEta::MakeGraph, the fitter's estimator) per 0.1 q·η bin, per
    charge, per class; (2) pair reco eff RECO-binned (fill_overlay_fullsim_pair_bin_migration.C → N[R_j]/N[T_j] via reco_binned_cells.h, same
    cells as the product): pair pT in each η^pair cell and η^pair in each pair-pT bin (m-integrated), Tight, per class. Comparison plotter: both
    variants + ratio (with/without). Plots `plots/hijing_overlay_full_sample_qa/event_geometry/vtxz_weight_eff_impact/`.
Reviews: /review-analysis-code (filler switches), /review-plot (efficiency comparison set). Nothing wired into the nominal chain.

### 2026-12-02 — RESULTS: efficiency impact of the new vertex-z weight (D17)
- Code: `OverlayEventGeometryWeight.h` (StudyVariant / StudySuffix / StudyFactor), `FillMCTrigEffHists.cxx` (Step 1 only, Step 2 skipped under the
  study), `pair_reco_eff_sample_cfg.h` (ApplyOverlayEvgeoStudy — explicit opt-in; GetPairRecoEffSample never reads the env, so builders/closures/plotters
  stay nominal), `fill_pp24_fullsim_pair_bin_migration.C` (occupancy filter on pair-level ntrk_HItight, w_ana = weight × StudyFactor(m1 event
  fields), closure vs the FCal RDF legs skipped), NEW plotter `plotting_codes/overlay_full_sample_qa/plot_evgeo_vtxz_eff_impact.cxx`.
  /review-analysis-code APPROVED it.2 (.claude/logs/review-analysis-code-20261202-184808-evgeo-study-switch.md; it.1 WARNING = env read in the shared
  sample config, fixed). Weights tag frozen20261125_sumkde, NTP of the frozen 11-25 record.
  /review-plot APPROVED it.3 (.claude/logs/review-plot-20261202-191211-vtxz-weight-eff-impact.md; legend = physics wording: Gaussian production
  fractions vs Pb+Pb 2024 data z_vtx linear interpolation; header as legend rows, min canvas width 1100 px — free TLatex detached scripts).
- Products: `<sample>/mc_trig_eff/hists/mc_trig_eff_hists_hijing_overlay_pbpb24_full_ctr<lo>_<hi>_evgeo_{ntrk,ntrk_vtxz}.root`,
  `<sample>/reco_eff/pair_bin_migration_hijing_overlay_pbpb24_full_ctr<lo>_<hi>_evgeo_{ntrk,ntrk_vtxz}.root` (6 occupancy classes; both variants
  identical entries per class, e.g. 430 716 μ+ in 0–5 %). Plots: `plots/hijing_overlay_full_sample_qa/event_geometry/vtxz_weight_eff_impact/`
  (`mu4_raw/ctr*/` 72 PNGs, `reco_eff_reco_binned/ctr*/` 12 PNGs, `summary.txt`).
- Ratio r = ε(data-z weight) / ε(Gaussian production weight):
  - **pair reco ε (Tight, all cells), inclusive:** 0–5 % 0.36253 → 0.35965 (r 0.9921); 5–10 % 0.38787 → 0.38429 (0.9908); 10–20 % 0.41333 → 0.41121
    (0.9949); 20–30 % 0.44222 → 0.44112 (0.9975); 30–50 % 0.45434 → 0.45334 (0.9978); 50–80 % 0.46097 → 0.46008 (0.9981). Same sign in every class,
    −0.8/−0.9 % central → −0.2 % peripheral; per-figure 1/band²-weighted ⟨r−1⟩ −0.1 to −0.7 %.
  - **mu4 raw ε:** per-figure weighted ⟨r−1⟩ within ±0.9 % (most ≤ 0.3 %), no common sign across q·η / charge / class.
  - Point-by-point: scatter at the level of the per-point statistical error (10–24 % of points beyond the 1σ band in central classes, 2–13 % peripheral;
    isolated large ratios in sparse cells) — expected, the raked w_z (0.20–3.80) redistributes weight among the same events; no pT, q·η or η^pair trend seen.
- Interpretation: the weight choice moves the mu4 efficiency by ≲ 1 % (no systematic direction) and lowers the pair reco efficiency coherently by
  0.2–0.9 % (central largest) — plausibly the larger weight on the outer z points (±61.6 mm: 0.08 → ≈ 0.18) and their different η acceptance. Not
  approved/wired: the decision is the user's.

### 2026-12-07 — PLAN: N_trk^{HI Tight} weight over the FULL range (D18, user request; DERIVE ONLY, no propagation)
User: the 9–12 fm slice already gives substantial peripheral MC statistics; matching only in centrality 0–50 % can bias → match N_trk^{HI Tight}
data vs MC over the full range NOW (without the b > 12 fm set): **MC no centrality cut; data FCal centrality 0–80 %** (0–80 % avoids the UPC
background, which is not simulated). Derive only — the helper default tag, consumers and efficiencies stay on `frozen20261125_sumkde`.
- Pre-check (20-track bins, frozen 11-25 MC, production weights): MC b 9–12 fm populates N_trk down to ≈ 40–60; data FCal 0–80 % starts at ≈ 20–40
  (80 % edge FCal 0.0632 TeV ↔ occupancy N 41.6); MC peripheral share ≈ 5–8× data's for N 100–500 → weights < 1 there, only the N < 60 edge has data > MC.
- Method = D14 unchanged (sum raw per-b MC, local balloon kernel h(N) = Σ_b s_b h_b, identical kernel on data, Silverman h_b on distinct HIJING events
  — now computed over the full MC range), D7c w_z unchanged. Domain: MC all events (nthr = 0), data h_ntrk_fine_c080 (FCal ≥ FCal_ET_Bins_PbPb2024[79]);
  normalization c over ALL MC events; w applies to every MC event (no w = 1 region, removes the D9 316-track discontinuity); valid range = MC support.
- Code: fill_event_geometry.cxx + h_ntrk_fine_c080 (data refill, 16 local jobs, NEW hist dir `frozen20261125_c080` first, other hists must be
  bit-identical, then the new data file replaces frozen20261125/data_pbpb24.root with a backup); derive_event_geometry_weights.cxx new argument
  `domain` = c050 (default, reproduces frozen20261125_sumkde) | full → tag `frozen20261125_sumkde_full`, object names `*_full`;
  plot_event_geometry_weights.cxx + compare plotter for the new tag (plots `event_geometry/weights_frozen20261125_sumkde_full/` + compare vs c050).
- Reviews: /review-analysis-code (derive + filler), /review-plot (weight/closure plots feed a correction).

### 2026-12-07 — RESULTS: full-range N_trk weight (D18; derived, NOT propagated)
- Data refill (fill_event_geometry.cxx + `h_ntrk_fine_c080`; 16 local jobs into `event_geometry/hists/frozen20261125_c080data/`): every existing
  histogram BIT-IDENTICAL to the 11-26 fill; new file copied to `hists/frozen20261125/data_pbpb24.root` (old → `.bak_20261207`). Data FCal 0–80 %:
  50 079 110 of 50 120 561 selected events (99.917 %). First attempt: the 8 part-2 jobs read 0 entries (LGD via xrootd, grid proxy expired
  2026-11-30) and still wrote empty outputs with exit 0 → filler now THROWS on a 0-entry chain; rerun after the user renewed the proxy.
- `derive_event_geometry_weights.cxx` domain argument: c050 reproduces `frozen20261125_sumkde` EXACTLY (max |Δw| = 0, c = 1.00921); full →
  `/usatlas/u/yuhanguo/usatlasdata/dimuon_data/hijing_overlay_event_geometry_weights/event_geometry_weights_frozen20261125_sumkde_full.root`
  (objects `*_full`, TNamed ntrk_weight_domain) + `event_geometry_ntrk_per_class_frozen20261125_sumkde_full.txt`.
- Inputs: h_b = 66.2 / 62.8 / 31.2 tracks (b 9–12 fm now 2500 distinct HIJING events, mean N 405, σ 166; was 25.7 in 0–50 %); c = 1.00247; valid range
  (MC support) [37, 3492]; max w 2.49 at N 2595.
- **w_full / w_c050 = 1.11, CONSTANT for N ≥ 316** (both are the same data/MC density ratio there; only the normalization differs: the MC's 8× peripheral
  excess now gets w ≈ 0.12–0.5 instead of 1 and its weight moves to N ≥ 316) → within any centrality class inside 0–50 % the weight SHAPE is
  unchanged; only the peripheral-vs-central balance changes. Below 316: w drops from 1 to 0.12 (N ≈ 250) and rises again at the MC-support edge
  (N < 60: 1.3; bandwidth ×0.5: 2.2) where data 0–80 % has its lowest-N_trk events (data N < 40: 0.01 %).
- Closure: N_trk data/MC ≈ 1 over 0–2900 (same > 2900 high tail as c050); 50–80 % class population data 0.018 | MC w_z 0.100 | MC w_z w(N) 0.015 (FCal
  classes), occupancy classes 0.017; 0–50 % classes unchanged within 0.005 vs c050. FCal: known HIJING mismatch (D15), not corrected.
- Plots `/usatlas/u/yuhanguo/usatlasdata/dimuon_data/plots/hijing_overlay_full_sample_qa/event_geometry/weights_frozen20261125_sumkde_full/` (all 10 of
  the weight set + NEW ntrk_fcal_closure_logy.png) and `.../event_geometry/weights_compare_frozen20261125_sumkde_vs_frozen20261125_sumkde_full/`
  {ntrk_weight_compare, ntrk_fcal_closure_compare}.png (c050 drawn as applied: w = 1 below 316). `event_geometry/frozen20261125/fcal_ntrk_data_vs_overlay_*`
  (production weights only) unchanged — inputs bit-identical.
- Review (opus, combined code + plot) APPROVED: c050 unchanged, domains/normalization/table correct, ratio 1.111 explained (MC 11.5 % of events
  below N 316 vs data 1.76 %; (1−0.0176)/(1−0.115) ≈ 1.110). **W1 (record for adoption):** w for N ≲ 100 is set by the MC-support edge (no b > 12 fm),
  not by data — at N 37: w 1.34 ± 0.44 (bootstrap), bandwidth ×0.5/×2 → 2.25/0.48; yield impact < 0.1 % (MC 0.03 % / data 0.05 % below N 60), but
  per-event weights ≈ 2 possible → consider a clamp / fixed value there when adopting. Fixed: per-file 0-entry check of the filler chain (W2), htf80
  Sumw2, c050 note wording, log-y headroom per panel. Open INFO (pre-existing): ratio-pad range 2.5 clips a few w_z-only points; compare-plot dashed
  c050 line renders solid (1-track segments).
