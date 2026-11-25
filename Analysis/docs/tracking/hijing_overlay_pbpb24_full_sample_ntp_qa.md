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

## Latest Stage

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
