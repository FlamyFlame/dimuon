# Pb+Pb efficiencies from the HIJING-overlay FULL sample (mu4 fine q·η, Step-3 ΔR, pair reco eff)

Mode: **IMPLEMENTATION**. Opened 2026-11-12 (session "hijing overlay efficiencies"). Parents:
`hijing_overlay_pbpb24_full_sample_ntp_qa.md` (NTP config-set mode, QA), `mu4_fine_q_eta_no_dr_scale.md`
(pp procedure, D37/D39 = overlay full-sample code switch, D43–D46), `mc_trigger_efficiency.md` (§3 Pb+Pb union / cross term),
`pair_reco_eff_bin_by_bin_reco_binned.md`, `pair_reco_eff_fine_low_pt_interp.md`.

## Objective
User 2026-11-12 (target: R_AA with non-placeholder Pb+Pb efficiencies by the weekend; this doc = the efficiencies ONLY,
NOT propagated to Pb+Pb yields / crossx / R_AA — the user validates them first):
1. Code readiness of the WHOLE Pb+Pb-MC chain for the FULL overlay sample as PRODUCTION mode: production pointers correct;
   I/O of every chain (trig eff, crossx-side readers, reco eff, migration, det response, template fit) cleanly separated
   between FULL (production) and the TEST samples (pbpb24 test, pbpb23 test = legacy, one-switch selectable); remove the
   0–5 %-only setting (every production result centrality-binned, all bins); sum all configurations (pT-hat, isospin — AMI
   weights for those two —, vertex z Gaussian weight, b slices uniform weight) in every Pb+Pb-MC plot; find any other
   test-only setting.
2. Single-muon mu4 ε in 0.1 q·η bins, pp pT binning, Pb+Pb data per year (23/24/25/26) + overlay MC, centrality-binned; test
   the pp fit forms on Pb+Pb, rank them, list the top two.
3. Best form → Step-3 ΔR fit (no Step 4) → Pb+Pb-MC-only closure with
   ε^pair = ε(pT1) + ε(pT2) − ε(pT1) ε(pT2) ε_ΔR^cross(ΔR; pair pT, η^pair).
4. Pair reco efficiency plots (truth- and reco-binned, bin-migration criteria, closure strict / split / reweighted), same 3D
   binning as pp incl. the fine low-pT axis if the statistics allow.

## Autonomy Contract (DONE 2026-11-14, session "hijing overlay efficiencies" — all Done items met; see Progress Log 2026-11-14 "final reviews")
- Mandate: run autonomously to DONE; do NOT pause to confirm progress. Finishing a
  plan, a passing small test, or one pipeline stage is NOT a stopping point.
- Done = (1) audit table of every test-only setting in the Pb+Pb-MC chain, each fixed or justified; FULL = production default,
  TEST/pbpb23 reachable by one switch with distinct I/O; NTP rerun on the farmed FULL datasets with uniform-b weighting
  (pair, single_muon, mc_trig pair, mc_trig_single_muon_mupt4), hadded, sanity-checked; (2) Pb+Pb mu4 ε (data 23/24/25/26
  incl. refilled pbpb26 T&P, overlay MC) in 0.1 q·η × centrality, all pp forms fitted, ranking table + top two; plots;
  (3) Step-3 ΔR fits (centrality-binned) with the best form + MC closure plots; (4) pair reco-eff plot sets (truth-/reco-binned,
  migration criteria, strict / split / reweighted closures), centrality-binned, binning choice justified by statistics;
  reviews (/review-analysis-code, /review-plot), docs, INDEX, commit. NOT: Pb+Pb yields, crossx, R_AA.
- Stop-and-ask = ANY physics-results-bending ambiguity (no fixed list; use judgment;
  when unsure whether an ambiguity is blocking, treat it as blocking → AskUserQuestion).

## Autonomy Contract (DONE 2026-11-26 — session "hijing skim"; single_muon NTP mode handed to session "hijing reweight zvtx nTrk" by user instruction)
- Mandate: run autonomously to DONE; do NOT pause to confirm progress. Finishing a
  plan, a passing small test, or one pipeline stage is NOT a stopping point.
- Done = (1) D23: frozen farm record `merging-record_frozen_20261125.txt` (345 merges, 7 071 920 ev, sha1 13de595e…) read by an
  opt-in NTP parameter; NTP rerun of the 5 production modes on set b0to12 (Condor), hadded, sanity-checked (cfgset_counts == frozen
  record per config, allow_missing_slices false, duplicates removed as committed b7b041e); (2) D22: polyu_enh_rp05 = nominal ΔR form
  (Steps 3 + 4, OS + SS), expo_enh = form systematic, in code + closure series + plots, /review-analysis-code; (3) the efficiency chain
  `run_pbpb_overlay_mc_efficiencies.sh` all stages (trig drfit closure recoeff) rerun on the new NTP, exit 0; plots /review-plot;
  census of failed cells / closure numbers vs the 2.95 M results; docs (this doc, skim doc, pythia_fullsim_overlay.md), INDEX, commit.
  NOT: Pb+Pb yields / crossx / R_AA (unchanged negative constraint).
- Stop-and-ask = ANY physics-results-bending ambiguity (no fixed list; use judgment;
  when unsure whether an ambiguity is blocking, treat it as blocking → AskUserQuestion).

## Physics Procedure (AUTHORITATIVE)
### 1. Motivation
Pb+Pb trigger and reconstruction efficiencies depend on the detector occupancy (centrality). The test samples were one
0–5 fm slice at one vertex (0–5 % only); the FULL production (5 z × b 0–5/5–9/9–12 fm × 4 isospin beams × 6 pT-hat slices)
covers 0–~65 % and replaces the placeholders (Run 2 fits / pp-anchored).
### 2. Top-level equations
- MC event weight: w = σ·ε_filt(e8599 nPDF; beam, slice) [nb] × r_iso(beam) × (1/3) / N(beam, slice, b) × w_z,
  r_iso = 4:6:6:9 / 25, b ∈ {0–5, 5–9, 9–12} fm each with weight 1/3 (USER 2026-11-12: uniform b weights; normalized per b
  interval so a partially farmed interval is not under-weighted), w_z = Gaussian vertex weight per (beam, slice, b) group
  (f_z = 0.08:0.23:0.38:0.23:0.08, renormalized over the z present in the group). "12+" (b = 0, BAD_CONFIG) never read.
- **D26 (USER 2026-12-02) EVENT-GEOMETRY WEIGHTS APPLIED** (supersedes the w_z and the MC-centrality lines of this section for the FULL
  sample; TEST samples unchanged): w → w × w_z(new)/w_z(production) × w(N_trk^{HI Tight}) (OverlayEvGeo::Factor, tag frozen20261125_sumkde:
  vertex-z hat-function fractions of the Pb+Pb 2024 data, raked (hijing_overlay_pbpb24_full_sample_ntp_qa.md D7/D7b/D7c); N_trk KDE of the
  summed MC (D14), occupancy 0–50 %, 1 outside); MC centrality = OCCUPANCY-matched OverlayEvGeo::OccupancyCentrality(N_trk^{HI Tight}) (D13),
  same 6 crossx classes, on EVERY leg / numerator / denominator. Efficiency impact of the w_z change measured first (ntp_qa doc D17).
- **D29 (USER 2026-12-07) TRIGGER chain on the FULL-RANGE N_trk weight:** every TRIGGER-efficiency product (mu4 Step 1 + fits, Steps 2–4,
  ΔR fits, closure, their plots) uses tag `frozen20261125_sumkde_full` (ntp_qa doc D18: MC no centrality cut vs data FCal 0–80 %, applied
  to every MC event, no w = 1 region); the RECO-efficiency chain stays on `frozen20261125_sumkde` (0–50 %) until its own additional
  update (user). Vertex-z part and occupancy map identical in both tags. Within any class inside 0–50 % the two N_trk weights differ by a
  constant (1.11) → those classes' efficiencies should not move; the 50–80 % class and the merged 0–80 % / 20–80 % ΔR units can.
- Centrality: MC from FCal ΣE_T with the 2023 edges (placeholder for 2024, `docs/placeholder.md`); classes = the crossx
  classes of `PbPbBaseClass` (0–5, 5–10, 10–20, 20–30, 30–50, 50–80 %). MC 50–80 % is filled only by the b 9–12 tail
  (≈ 50–65 %): produced, flagged (USER 2026-11-12).
- Single-muon: ε(pT, q·η; charge, centrality) per 0.1 q·η bin (axis of `Mu4FineQEta`, pp definition), pT axis = the pp
  data/MC axis, one fitted function per unit (pp D45: fit only, no interpolation).
- Pair (Pb+Pb trigger = single mu4, at least one leg): ε^pair = ε_ΔR^single(ΔR) (ε1 + ε2) − ε1 ε2 ε_ΔR^cross(ΔR; pair-pT cell, η^pair cell,
  centrality) (D10, USER 2026-11-13: Step 4 INCLUDED; the original request had ε_ΔR^single ≡ 1). Both ε_ΔR = f(ΔR) below ΔR = 1, f(1) above
  (pp D1/D10 convention, no 1/C). D15 (USER 2026-11-16): f = a FIT (enhancement forms expo_enh / polyu_enh_rp05, A ≥ 0) — no interpolation,
  no raw-bin fallback, no C/measured-plateau screen; a cell without an accepted fit (fit_ok = 0 or C < 0.5 / σ_C ≥ C) has ε_ΔR = 1.
  D18 (USER 2026-11-23; OPPOSITE-SIGN pairs): ΔR-fit cells = 2 |η^pair| cells, barrel |η^pair| < 1.0 / endcap 1.0–2.2 (1.0 = existing
  edge of the filled axis; RPC/TGC overlap 1.0–1.05) × pair pT (ParamsSet coarse) × CENTRALITY GROUP depending on pair pT: < 36.7 GeV the
  6 classes; 36.7–52.2 GeV {0–10, 10–20, 20–80 %}; ≥ 52.2 GeV centrality-integrated 0–80 %. A merged-centrality cell = the per-class
  Step-3/4 histograms SUMMED before the ratio (same weights; the per-class single-muon ε stays in each class's inverse weight). Same-sign:
  NOT decided (user), study only (§3d').
  D20 (USER 2026-11-24; supersedes the D18 units above 36.7 GeV): form expo_enh (Steps 3 + 4, OS + SS; rp05/rp05 = temporary form
  systematic). OS cells: 36.7–52.2 GeV barrel {0–10, 10–20, 20–80 %}, endcap 0–80 %; 52.2–74.2 GeV both cells 0–80 % (option A) or
  ε_ΔR = 1 (option B); ≥ 74.2 GeV barrel 0–80 % (A) or 1 (B), endcap ε_ΔR = 1. Below 36.7 GeV an isolated rejected class (both
  neighbours accepted) takes ε_ΔR = ½(f_{k−1} + f_{k+1}) per step. SS: the 0–80 % per-pT fits with JOINT S3/S4 cell rejection (→ 1 in
  both steps), preliminary.
  **D31 (USER 2026-12-10; supersedes the D18 edge 1.0): barrel / endcap boundary |η^pair| = 1.05** (end of the RPC/TGC overlap
  1.0–1.05), OS AND SS, Steps 3 AND 4. 1.05 is not an edge of the 9-bin crossx η^pair axis, so the overlay-FULL Step-3/4 histograms are
  FILLED on the signed axis {−2.2, −1.05, 1.05, 2.2} (outer edges = ParamsSet::pair_eta_fiducial_max) and folded in |η^pair| as before;
  every consumer assigns a pair to a cell with the edge read from the fit file it evaluates (a frozen 1.0 snapshot stays self-consistent).
  D22 (USER 2026-11-25; supersedes the D20 (i) form choice): NOMINAL form = polyu_enh_rp05 (Steps 3 + 4, OS + SS); form systematic =
  expo_enh. The D20 cells / options / backups / SS joint rejection are unchanged (only the form is swapped).
  D27 (USER 2026-12-03): below the cell's first fitted ΔR point x₁ the correction may NOT rise: f̃(ΔR) = min(f(ΔR), f(x₁)) for ΔR < x₁
  (constant at the last measured level, or the fit's own value where it comes down); the fit itself is unchanged (no data below x₁).
  D23 (USER 2026-11-25): MC input = the FROZEN farm record `merging-record_frozen_20261125.txt` (345 merges, 7.07 M events; was the
  live record, 2.95 M at the 2026-11-12 NTP) → every MC efficiency redone on it.
  D21 (USER 2026-11-24, TEMPORARY, to be discussed with colleagues; NOT propagated): nominal = option B, i.e. NO ΔR correction for
  pair pT > 52.23 GeV (`kDrCorrD20NominalOption`).
- Pair reco: ε^reco_j = N[R_j]/N[T_j] per reco 3D cell (pT, η^pair, m) per centrality class (pp D7 definition).
  **SUPERSEDED for the event class (USER 2026-12-07, `pbpb_reco_eff_ntrk_binning.md`):** the pair reco eff is binned in 10
  N_trk^{HI Tight} VALUE classes (key `overlay_ntrk`, weights frozen20261125_sumkde_full); the centrality-class products here are
  frozen (crossx still reads their `_sf_` versions). Trigger efficiencies keep the centrality classes.
  Pair-pT axis = ParamsSet::pair_pt_reco_effcy_bins (pp fine low-pT axis); ε evaluated with the pp linear interpolation in ln pT
  between the per-cell N[R]-weighted mean-pT nodes (as pp, `pair_reco_eff_fine_low_pt_interp.md`) — D17 (USER 2026-11-23).
### 3. Steps
(a) NTP: uniform-b normalization + isospin completion (D4); rerun modes pair / single_muon / mc_trig (pair) /
    mc_trig_single_muon_mupt4 / reco_seeded on set b0to12 over the farmed datasets, allow_missing_slices = false (D5).
(b) mu4 Step 1: MC = truth-seeded Pythia muons, Tight, reco pT ≥ 4.0 (mupt4 tree), numerator = mu4-matched; data = Pb+Pb T&P
    per year (existing hists 23/24/25, refilled 26), Tight. Same fit ranges / EX0 / weighted-mean x as pp.
(c) Form study: every pp study form; criterion = pp D36/D41 (abnormal point |F/y − 1| > 1 % and > 2.5σ; unit = (charge, q·η)
    with ≥ 3), χ²/ndf, parameters at limits, D42 slope audit; ranked separately for data and MC.
(d) Step 3 per centrality class with the best form; ΔR fit; closure = Σ_MC pairs w·ε^pair vs Σ w·(pass trigger).
(d') D18 same-sign study (Steps 3 + 4, both forms): SS and OS overlaid, barrel/endcap, (pT, centrality)-integrated and per pT bin
    (centrality-integrated) — answers: is there a SS low-ΔR correction at all, is a pT dependence observable, is it like OS. User decides
    how SS is corrected in data (none / one value / per pT / OS 3D values). → D20: per pT, joint rejection, preliminary.
(d'') D20 closure (all OS + signal; pair pT in η^pair panels, η^pair and m in pair-pT panels, full pT range): option A vs option B vs
    no dR correction, expo/expo (+ rp05/rp05 option A as the form systematic in the numbers).
(e) Reco eff: migration filler + builder per centrality on the pp fine low-pT axis + ln-pT interpolation (DEFAULT, D17, user
    2026-11-23; supersedes the earlier "iff N_eff supports it"); coarse = opt-in `_ptcoarse` (comparison only).
### 4. Negative constraints
- No propagation to Pb+Pb yields / crossx / R_AA. pp code paths and pp outputs untouched.
- Never read set B ("12+"). Never re-invent a binning (pair pT, η^pair, q·η, centrality from their single sources).
- Step 4 IS applied (D10). No interpolation of the TRIGGER ε anywhere — neither the single-muon ε nor ε_ΔR (D15: fitted ε_ΔR only).
  (The pair RECO eff uses the pp ln-pT interpolation between fine-cell nodes, D17 — not a trigger efficiency.)
- No HIJING muons in MC efficiencies (truth-seeded Pythia only).

## Context
- Concurrency: session "mu4 efficiencies 1/pT twists" is editing (uncommitted) Mu4FineQEta.h, Mu4EffLowPtStitch.h,
  FitMCSinglesEffcy.cxx, SingleMuEffcyPtTurnOnFitter.cxx, plot_mc_trig_eff.cxx, plot_mu4_singles_qeta_split.cxx,
  plot_pp24_mu4_applied_eff.cxx, fit_plot_mu4_alt_forms.cxx → do not edit those until it commits (message sent 2026-11-12 15:40).
  Session "hijing overlay skim" grows the farm (merging-record.txt) → NTP input is a snapshot at submission (recorded).
- Open items inherited from D39 (mu4 doc): template-fit normalization of a centrality-selected overlay; corrected-MC study has
  no 4.5 GeV input for the FULL overlay; overlay Medium Step 1 from 4 GeV; a missing np/pn/nn beam silently skipped
  (PythiaAlgCoreT.c ~770–783); legacy QA macros read the TEST sample.

## Design Decisions
- D1 (USER 2026-11-12) b intervals uniform: weight 1/3 each, normalized per (beam, slice, b) (replaces the 2026-11-09 QA
  event-count mix N(beam, slice)).
- D2 (USER 2026-11-12) data T&P: refill pbpb26 only (its hists predate the 2026-10-13 ntuple); 23/24/25 existing.
- D3 (USER 2026-11-12) MC 50–80 % produced and flagged (b 9–12 tail only, ≈ 50–65 %).
- D4 (agent, follows from D1 + "sum all configurations") ISOSPIN COMPLETION per (slice, b): an unfarmed (beam, slice, b) cell
  (2026-11-12: pp pTH125_300 b 0–5, np pTH14_24 b 5–9) is not dropped; the present beams of that (slice, b) are scaled by
  S_all/S_present, S = Σ r_iso σε. Physics: each b interval feeds its own centrality range; dropping the cell would remove
  r_iso σ of that beam from that slice's cross-section only there, i.e. change the pT-hat mixture in that centrality range
  (slice-dependent → does not cancel in efficiencies). Completion keeps every slice at its full σ in every b; only the
  isospin composition of that cell changes (negligible for muon kinematics). Folded into w_b; printed per job.
- D6 (USER 2026-11-12) reco-eff split closure "rw" prior for Pb+Pb = Pb+Pb DATA reco η^pair per centrality class (crossx
  signal selection, 23+24+25+26 summed), weighted with the CURRENT Pb+Pb crossx trigger weight; only the within-cell shape
  changes. **REVISIT (USER 2026-11-12): redo this reweighting once the Pb+Pb trigger efficiencies are finalized** (the current
  Pb+Pb crossx trigger weight is the pre-existing coarse-q·η Fermi+log one, not this doc's result).
- D7 (USER 2026-11-12) the rw split closure is a DIAGNOSTIC only (no direct impact on the procedure / results) → a reasonable
  data-side guard suffices: a fine η^pair bin is reweighted only if the Pb+Pb data target has ≥ 10 RAW pairs (Poisson error
  ≲ 30 %) in addition to the pp guard N_eff(R_B) ≥ 20; else w = 1 (`kMinDataCounts`, fill_overlay_fullsim_reco_eff_split_closure.C).
- D8 (USER 2026-11-12) the pp D28 MC forward low-pT exclusion (Mu4FineQEta::MCExclusions, identical list and pT bounds)
  APPLIES to the overlay MC: excluded from the MC mu4 fits and from Steps 2–4. Evidence (diagnosis, overlay MC / Pb+Pb 2024
  data, same graph maker): −2.4 < q·η < −2.0 MC/data 1.5–2.9 at 4.25–4.57 GeV, 1.1–1.6 at 4.72 GeV, in 0–5, 5–10, 10–20, 30–50 %
  and both charges (same pattern as pp: the MC turn-on is too early forward-negative). Side observation: in +1.8 < q·η < +2.2
  MC/data ≈ 0.75–0.85 at 4.7–5.2 GeV (MC LOWER) — not excluded (not part of D28), noted for the data/MC comparison.
- D9 (USER 2026-11-12; **SUPERSEDED by D17, 2026-11-23**) Pb+Pb pair reco eff on the canonical COARSE 3D cells (pair_pt_coarse_bins × coarse η^pair × m) per
  centrality, existing 3D→2D→inclusive fallback; the pp fine low-pT axis is NOT used for Pb+Pb (opt-in code kept,
  env PAIR_RECO_EFF_OVERLAY_PTFINE=1, `_ptfine` products/plots). Revisit when the production completes. Evidence = R2.
- D10 (USER 2026-11-13) Pb+Pb trigger weight = the FULL union ε_ΔR^single(ε1+ε2) − ε1ε2 ε_ΔR^cross (Step 4 INCLUDED) with a
  FREE ΔR shape (the pp expo restriction A ≤ 0 = "inefficiency only" does not hold for Pb+Pb): nominal = the `interp` tier of
  BOTH steps, raw f (no plateau division), flat f(1) above ΔR = 1 (Step 4 fitted in mode nocorr, like Step 3). KEEP the first
  version (cascade with the pp shape, ε_ΔR^single ≡ 1) and make a closure figure comparing the two directly.
  Code: DrCorrectionEvaluator / DrCorrectionCascadeEvaluator get an optional `step` (default 3 → pp unchanged).
- Q (USER 2026-11-13) "Step 3 requires BOTH muons to pass mu4, not either?" → YES: numerator = m1.passmu4 && m2.passmu4, each
  offline muon individually matched (IMatchingTool, ΔR < 0.02, `MuonTriggerMatchDR`) to an HLT_mu4 muon; NOT the event-level
  2mu4 decision and NOT "either muon". Difference to 2mu4: the single-chain per-muon match has no exclusive assignment (the dimuon
  match disambiguates a shared HLT object), so two offline muons within ~0.04 can share one HLT muon — but the enhancement extends
  smoothly to ΔR ≈ 0.2 (0–5 %: 1.46, 1.32, 1.27, 1.15 in 0.05 steps; 50–80 %: 1.19 … 1.05), far beyond the cone → a genuine
  positive correlation of the two legs' trigger outcomes at small ΔR (consistent with shared L1 RoI / HLT seeding), followed by a
  dip 0.91–0.97 at ΔR 0.25–0.45 (pp-like overlap inefficiency). The single-leg ratio has the SAME shape (0–5 %: 1.17 at ΔR < 0.05,
  0.96–0.98 at 0.25–0.45, ≈ 1 above 0.5): the other muon's presence raises this leg's match probability at small ΔR.
- **D11 — FINAL DECISION (USER 2026-11-13): Pb+Pb single-muon mu4 efficiencies are fitted CENTRALITY-BINNED (all parameters free
  per centrality class), for Pb+Pb DATA (per year) AND the overlay MC. The centrality-integrated alternatives (a 0–80 % shared
  high-pT shape with per-class P, x0, w; or a centrality-integrated fit × centrality factor) are COMPLETELY REVERSED.**
  History: a shared high-pT shape was briefly adopted for the MC after the plot review flagged high-pT drift (17–30 % of data
  units, 12 % MC, 6 % pp24 change > 10 % between 10 and 60 GeV). Reversed because (i) MC statistics per (centrality, charge,
  0.1 q·η) unit are comparable to Pb+Pb data at all pT and better above 13 GeV, (ii) no unit of the best or second form has
  ≥ 3 abnormal points in any sample/centrality, (iii) the union closure with the centrality-binned fits is at pp quality (R6),
  (iv) the 50–80 % statistics concern is EXPECTED (MC: b 9–12 fm tail until the "12+" regeneration; data: peripheral yield) and is
  handled by reading that class with caution, not by changing the procedure. Clean-up (2026-11-13): the shared-shape code
  (Mu4FineQEta::FitBestDefaultFixedShape / SharedShape keys, the FitMCSinglesEffcy overlay branch, the study form
  `fermi_expu_wmin0p2_lmax15_sharedshape`) was never committed and is removed (diff kept as
  `<scratchpad>/shared_shape_reverted_20261113.patch`); its driver disabled; it produced NO output files or plots; the production
  MC fits were refitted centrality-binned and verified bit-identical (max |ΔF| = 0, 528 TF1) to the free fits that Step 3/4, the ΔR
  fits and the closure (R6) were built on, so nothing downstream was affected.
  NOTE for another session: `plotting_codes/trig_effcy/pbpb_mu4/plot_pbpb_mu4_mc_vs_data.cxx` (commit 940c830, not this
  session's) still references Mu4FineQEta::SharedShapeKey() and no longer compiles; its guard can simply be dropped.
  Evidence numbers (scratch stats_mu4.C; mu4 denominator N_eff per (ctr, charge, 0.1 q·η) unit, median all pT / > 13.24 GeV):
  overlay MC 2813/258 (0–5 %), 1422/131, 1703/176, 1785/170, 4255/381, 1883/165 (50–80 %); data 2024 (smallest year) 2658/62 …
  252/10, data 2025 (largest) 8130/176 … 746/31; weakest: data 50–80 % (> 13 GeV median 10–31, min 2–8), then data 2024 30–50 %
  (min 7); MC thinnest class 5–10 %. Abnormal-point units (≥ 3 points |F/y−1| > 1 % and > 2.5σ): 0 for fermi_expu_wmin0p2_lmax15
  and fermi_invpt2_pow in all 4 data years and the MC, all centralities (≤ 1 unit with 2 points per sample).
- Q (USER 2026-11-13) "centrality-integrated × centrality factor?" → NO: data and MC are fitted per centrality class, all
  parameters free. The diagnostic "does ε(ctr)/ε(10–20 %) depend on coarse q·η" was DROPPED (user 2026-11-14: only relevant to
  the reversed centrality-integrated procedure; never run).
- D12 (USER 2026-11-13; **SUPERSEDED by D17, 2026-11-23**; TO REVISIT when the full-size production is finished) = D9 restated: Pb+Pb pair reco eff on the COARSE
  pair-pT axis because the current statistics do not support the pp fine low-pT axis (R2); move to the pp binning if the
  finished sample supports it.
- D10 fix (plot review it.1 #1, 2026-11-13): the interp tier had knots only below Rp (0.5 Step 3 / 0.3 Step 4) and held ONE
  0.05-wide knot from there — contrary to D10's "raw f up to ΔR = 1". fit_dr_corrections.cxx (overlay FULL, nocorr only): knots
  over the whole fit range [0, 1], flat at the last knot above 1. pp / TEST unchanged.
- D5 (agent) production NTP with allow_missing_slices = FALSE: every (beam, slice) of set b0to12 has ≥ 1 farmed config
  (checked), so the production setting runs; a missing (beam, slice) — now for ANY beam (audit A2.2) — is fatal. Supersedes
  §3a's "true is required" (written before the farm check).
- D13 (USER 2026-11-14, session "pbpb dR fit"; STUDY, nominal D10 interp unchanged until the user picks) Pb+Pb ΔR fits of Steps 3
  AND 4 (overlay FULL, nocorr): user observation = a small-ΔR ENHANCEMENT confined to ΔR < 0.3 (Step 3 possibly slightly above in
  isolated bins), decreasing with pair pT (Step 3: first three pair-pT bins, ≲ 25 GeV; Step 4: maybe up to 52–74 GeV, noisy); the
  pp inefficiency-only expo (A ≤ 0) cannot describe it. Requested: (i) COARSE ΔR points above 0.3 (Step 4) / 0.4 (Step 3), ≥ 2×
  the 0.05 width, to stop far-ΔR fluctuations biasing the fit; (ii) two candidate shapes with the constraint FLIPPED (enhancement,
  A ≥ 0) that reach the plateau by ΔR = 0.3 (HARD restriction; widened for an individual cell ONLY if that cell's enhancement
  is expected to extend beyond 0.3): an exponential and a polynomial, compare; (iii) suggestions for further improvement.
  Mechanism question (Q of 2026-11-13) is NOT pursued by a re-skim (user: too costly); the union s(ε1+ε2) − Rε1ε2 will be tested
  by the user's closure once both fits are satisfactory.

- D14 (USER 2026-11-15, session "pp cross term check"; ONE-TIME CROSS-CHECK, not part of any pp or Pb+Pb chain) Hypothesis: the
  Step-3 small-ΔR ENHANCEMENT of the Pb+Pb cross term (P(both legs HLT_mu4-matched)/(ε1ε2)) vs the pp 2mu4 INEFFICIENCY comes from
  the trigger requirement (2mu4 = two L1 RoIs + two HLT muons; per-leg mu4 = two HLT muons, one RoI may be shared), not from Pb+Pb /
  HIJING. Test: the SAME cross-term numerator on the pp24 fullsim FULL sample (Step 3, OS+SS, Tight, inverse weights = the pp MC
  mu4 fits as in nominal pp Step 3), fitted with the Pb+Pb D13 forms (expo_enh, polyu_enh, polyu_enh_rp05) on the D13 coarse
  far-ΔR points, nocorr (3 |η|) + nocorr_9eta. Goodness of fit irrelevant (qualitative). Code: env MCTRIGEFF_PP_CROSSTERM=1 (pp_full
  only; products "_crossterm"; plots `plots/pbpb_trigger_efficiency/pp_cross_term_dR_fit_cross_check/`); worktree branch
  `pp_crossterm_check`. Never invoked by a driver.

- D15 (USER 2026-11-16, session "hijing dR fitting forms compr"; after the user's own review of the 0–5 % Step 3 + 4 fits)
  Pb+Pb overlay FULL ΔR (Steps 3 AND 4): (i) polyu_enh REMOVED (unconstrained; code + plot dirs); expo and polyu_fixedRp REMOVED
  for Pb+Pb (low-ΔR-inefficiency forms for 2mu4, not for the cross term / single mu4; pp unchanged); (ii) the C/measured-plateau
  ratio screen (DrCorrBaselineConsistent) REMOVED for Pb+Pb (the compr_3_vs_9 interp/raw look was NOT caused by it: that macro was
  hard-wired to method "interp"; census below); (iii) NO interpolation / raw-bin fallback in Pb+Pb: only fitted ε_ΔR; a cell still
  rejected (fit_ok = 0, or C < 0.5 / σ_C ≥ C = DrCorrPlateauUsable) gets ε_ΔR = 1 (USER), counted + flagged; (iv) closure comparison
  of 3 form combinations S3/S4 = expo_enh/expo_enh, expo_enh/polyu_enh_rp05, rp05/rp05 on 3 |η^pair| ONLY (USER), views pT < 74.24 GeV,
  η^pair, mass, centrality; high-pT (> 74 GeV) behaviour = FUTURE separate task (user: e.g. 0–5 % S3 3|η| 105–150 GeV fit shows an
  enhancement while 74–105 shows none); (v) no *_ratio.png in the Pb+Pb ΔR-fit plots; (vi) Pb+Pb plot dirs renamed step1_single_mu4,
  step2_dr_binned_single_mu4, step3_cross_term_dr_correction, step4_single_mu4_dr_correction, step3_cross_term_dr_fit,
  step4_single_mu4_dr_fit. The D10 "full" interp nominal and the first-version cascade series are thereby retired for Pb+Pb.
  Census (scratch rej.C, OS, pT < 74.24 GeV, 6 ctr): interp S3 3|η| 108 cells: 76 ok / 18 fit_ok=0 / 3 C<0.5 / 11 C-plateau only.
  Still rejected WITHOUT the C/plateau screen, 3 |η| (pt5 = 36.7–52.2, pt6 = 52.2–74.2 GeV, eta3 = 2.0–2.2): expo_enh S3 0–5 pt6,
  5–10 pt5, 5–10 pt6 (C 0.28–0.30), 20–30 pt6 (fit_ok 0); S4 20–30 pt6, 50–80 pt6 (fit_ok 0); rp05 S3 0–5 pt6, 5–10 pt6, 50–80 pt6
  (C ≤ 0.37), 20–30 pt6 (fit_ok 0); S4 same 2 as expo_enh. 9 η: 29 (S3) / 8–9 (S4) of 324 per method.

- D16 (USER 2026-11-16, after R9) remedy for the forward-cell non-closure (fit points carried by few high-weight pairs): (1) FIRST a minimum
  Kish N_eff rule for the ΔR points of the Pb+Pb FULL enhancement fits, refit + redo the closure; (2) ONLY IF large non-closure remains, a
  goodness-of-fit acceptance — cut chosen carefully, list the affected cells to avoid bias, and FLAG any (pair-pT, η^pair) cell that is
  treated differently across centralities (dR correction applied in some classes, ε_ΔR = 1 in others) for human attention.

- **D17 — DECISION (USER 2026-11-23; supersedes D9 / D12): Pb+Pb pair reco eff (overlay FULL) on the pp FINE low-pT pair-pT axis
  `ParamsSet::pair_pt_reco_effcy_bins` (15 bins) with the pp ln-pT interpolation of the reco-binned evaluator — the pp24 MC procedure.**
  Physics (user, from `reco_eff_pair/tight/ctr*/reco_binned/pt_binning_comparison/`): (1) the coarse low-pT cells cannot follow the strong
  pT dependence of ε_reco at low pair pT; (2) at low pair pT the η^pair dependence of ε_reco itself changes with pair pT. The limited
  per-cell statistics of the currently farmed slices (R2) is a TEMPORARY constraint (further slices in production) and does not outweigh
  a procedure bias. Implementation: fine = the FULL-overlay DEFAULT (unsuffixed products / plots, coarse ones overwritten, no backup);
  coarse = opt-in `PAIR_RECO_EFF_OVERLAY_PTCOARSE=1` → `_ptcoarse` products, used ONLY by the pt_binning_comparison macro (plots kept as
  they are); the old opt-in env `PAIR_RECO_EFF_OVERLAY_PTFINE` is retired (throws). Closures: the pT-axis procedure set (coarse3D_m /
  ptfine3D_m / nominal ptfine3D_m_interp) becomes the top-level `closure/` set (was `closure/pt_fine_interp/`); the coarse-pT η/m-axis
  procedure study → opt-in `_ptcoarse`, `closure/pt_coarse/`. Truth-binned ε stays on the coarse RDF axis, as in pp (legacy, not the
  D7 applied product). TEST overlay unchanged (coarse). Nothing propagated (no Pb+Pb consumer of these products).

- **D18 — DECISION (USER 2026-11-23; after the user's review of the D16 Step-3/4 fit plots): systematic ΔR-fit cells so the fit succeeds in
  the vast majority of cells; joint S3/S4 per-cell rejection = LAST RESORT only (not adopted); uniform-→1 across centrality REJECTED (user:
  a true ΔR correction can exist where a fit fails for statistics → biases that pair-pT bin in R_AA).**
  User observations (OS): (1) SS cannot be fitted in nearly any (pT, η^pair, ctr) cell; (2) where |η| 2.0–2.2 fits, it is similar to 1–2
  (often all three |η| cells similar; the 9–12.8 GeV forward enhancement may be stronger but the narrow bin cannot be fitted in most cells);
  (3) Step-3 expo_enh enhancement decreases with centrality, fastest 0–5 → 5–10 → 10–20 %, flattening from ~20–30 / 30–50 % on, at higher
  pT ~stable over 30–80 %; (4) statistics run out at 36.7–52.2 GeV and above 52.2 GeV only a few cells can be fitted.
  Changes: (i) Pb+Pb FULL 9-η^pair ΔR fits DELETED (code path, ROOT products, plots incl. compr_3_vs_9; user: rm permanently); pp
  `nocorr_9eta` untouched (pp crossx D50). (ii) current 3-|η| SS/OS overlay fit plots → backup `mc_based/same_sign_op_sign_overlay_3_pair_eta_bin_backup/`
  (no `3_paireta_bin/` level); not produced by code any more. (iii) OS: cells per §2 D18 (2 |η| × pT-dependent centrality groups); plots
  OS only (raw + fit), `mc_based/opposite_sign/<step>/<form>/<pT bin>/<centrality>.png`, one subplot per |η| cell, ONE y range per pT bin
  (both |η| cells, all centralities). (iv) SS study `mc_based/same_sign/<step>/<form>/{pair_pT_integrated, pair_pT_binned/<pT bin>}`: SS + OS
  raw + fit overlaid, barrel/endcap, centrality-integrated; one y range across |η| (and across pT bins except outliers); failed fit → raw only.
  (v) OS closure (all-OS + signal) redone with the 3 S3/S4 form combinations. (vi) TEST outputs → `mc_based/pbpb24_test/` (`pbpb23_test/`);
  FULL is the production, more statistics later OVERWRITE in place (no new dirs). Barrel/endcap edge: |η^pair| = 1.0 (user).
  Form: expo_enh/expo_enh likely nominal (rp05 shapes may overfit), decided after (v).
  OPEN (USER decides, do not decide): cells that still fail after D18 — Scenario I (one centrality class fails in a (pT, |η|) cell): backup =
  neighbouring-class fit / mean of the two neighbours / centrality-integrated, chosen from the centrality dependence; Scenario II (several
  classes fail): coarser centrality groups (as 36.7–52.2) or integrated. Until decided, a failed cell keeps the D15 ε_ΔR = 1 in the closure.
  NOTE for data application: any backup used for a statistics-limited cell must be REVERTED to that cell's own fit once the additional
  overlay statistics (in production) arrive and the ΔR fits are redone.

- **D19 — DECISION (USER 2026-11-23, pp_reco_eff_pair_eta_reweighting.md D11): D7 REVERTED for the FULL overlay reco efficiency
  too.** ε^reco numerator = R^all_j (reco cell, reco selection, truth-matched, truth ANYWHERE incl. out-of-T migration-in); the
  1/ε weight corrects the migration-in (signal-like shape, a template fit cannot separate it). Code: shared
  `reco_binned_cells.h` (RatioOverCells), builder nodes from the new `h_cell_minv_Rlnpt_<wp>` (migration filler), evaluator
  marker (D11 text), `fill_overlay_fullsim_reco_eff_split_closure.C` inR. **NOT rerun** (user): the Pb+Pb reco efficiency will also
  get a truth η^pair reweighting, which needs the finalized Pb+Pb trigger-efficiency procedure. Existing overlay reco-eff products
  carry the D7 marker → the evaluator REFUSES them and the builder needs a migration refill (no `h_cell_minv_Rlnpt`) — by design.
  The legacy TEST-sample results are not touched.

- **D20 — DECISION (USER 2026-11-24, after the D18 fits / closure / plot review R11; supersedes the D18 OPEN items).**
  (i) FORM: expo_enh is NOMINAL for Step 3 AND Step 4, opposite AND same sign (user: unless a better function is found, expo_enh
  captures the physical shapes more reliably than rp05, which may overfit). Form systematic = rp05/rp05, TEMPORARY (to be reconsidered).
  The mixed expo/rp05 combination is retired.
  (ii) OS HIGH-pT CELLS (statistics; Steps 3 AND 4 alike), per coarse pair-pT bin × |η^pair| cell:
  36.7–52.2 GeV: barrel 0–1 = the 3 units 0–10 / 10–20 / 20–80 % (as D18); endcap 1–2.2 = centrality-INTEGRATED 0–80 % fit.
  52.2–74.2 GeV: both |η| cells 0–80 %, OPTION A = use the fit, OPTION B = no dR correction (ε_ΔR = 1) in both cells.
  ≥ 74.2 GeV: endcap 1–2.2 NO correction (user confirmed "|η| 2–2.2" = the whole endcap cell); barrel 0–1 0–80 %, OPTION A fit /
  OPTION B no correction. A and B are compared in the closure; the choice is the user's after that.
  (iii) OS LOW-pT BACKUP (Scenario I, coarse pair-pT bins < 36.7 GeV, the 6 classes): a (pT, |η|, class) cell whose fit is rejected
  while BOTH centrality neighbours are accepted gets ε_ΔR = ½ (f_lower-centrality-neighbour + f_higher-centrality-neighbour), evaluated
  at ΔR (drawn as a dashed magenta line). PER STEP: the other step keeps its own accepted fit (no joint rejection for OS).
  Census (expo_enh, 2026-11-24): Step 3 no failure < 36.7 GeV; Step 4 two: 18.2–25.8 barrel 20–30 % (→ ½(10–20 + 30–50)) and
  25.8–36.7 endcap 30–50 % (→ ½(20–30 + 50–80)). (The user's example named Step 3 for the second; in the fits it is Step 4 that fails.)
  Edge-class or adjacent-class failures (Scenario II) are not covered → ε_ΔR = 1 + loud census (none exist at present).
  Backups are statistics stop-gaps: REVERT to the cell's own fit when the additional overlay statistics arrive.
  (iv) SAME SIGN (data application): per-pT 0–80 % SS fits (barrel / endcap × coarse pair pT) with JOINT cell rejection: if the Step-3
  OR the Step-4 SS fit of a cell is rejected, ε_ΔR = 1 for BOTH steps in that cell. HIGHLY UNRELIABLE AND PRELIMINARY (user): the SS
  fits are dominated by a few high-weight pairs, even pT-integrated (Step-4 pT-integrated endcap SS = flat < 1, unlike the 1.2 enhancement
  at 12.8–18.2 GeV) → a restudy is required later. New plot set of the APPLIED SS correction per pT (jointly rejected → flat 1 in both steps).
  (v) Closure plots for the procedure go under `mc_based/opposite_sign/closure/` (all OS + signal; pT in η^pair panels, η^pair and mass in
  pair-pT panels, full pT range, options A vs B + no-dR reference); the D18 form-comparison closure plots are retired to backup.

- **D21 — PROPOSAL / TEMPORARY DECISION (USER 2026-11-24, after R12; to be discussed with colleagues): NO ΔR correction for pair
  pT > 52.23 GeV** (= D20 option B: ε_ΔR = 1 in every D20 option-dependent cell, i.e. 52.23–74.24 GeV both |η| cells and ≥ 74.24 GeV
  barrel; the endcap ≥ 74.24 GeV is uncorrected anyway). Code constant `kDrCorrD20NominalOption = 'B'` (dr_correction_sample_cfg.h);
  NOT propagated to Pb+Pb event yields / crossx / R_AA. Presentation (user): the closure figures show THREE series only — no trigger
  requirement (baseline), ΔR-corrected with the fits (fits wherever available, incl. > 52.23 GeV), no ΔR correction — never "option
  A / B" wording (hard to explain; A/B differ only > 52.23 GeV, which the two series already show). η^pair and m_μμ closure views are
  shown in pair-pT bins ONLY (no 9–150 GeV integrated panel): the analysis is pair-pT binned, every effect is judged per pair-pT bin.
  Fit plots: the option-dependent cells read "nominal (temporary): ε_ΔR = 1; fit shown for comparison".
  Input for the discussion (closure_values.txt, per coarse pT bin): with NO ΔR correction > 52.23 GeV the signal-region closure is < 1 in
  all 18 (centrality × pT bin) cells, 0.879–0.998 (typically −2 to −6 %), the fits closer to 1 in 16/18 (e.g. 20–30 % 52.23–74.24:
  0.965 ± 0.017 vs 0.999 ± 0.018); exception all-OS 0–5 % 52.23–74.24: fits 1.030 ± 0.011 vs none 0.9925 ± 0.011. → a −2 to −6 %
  bias (or a corresponding systematic) above 52.23 GeV if D21 is kept.
- **D22 — DECISION (USER 2026-11-25): polyu_enh_rp05 is the NOMINAL ΔR-fit form (Steps 3 AND 4, OS AND SS); expo_enh becomes the
  form systematic.** Swaps D20 (i). Not applied to data yet (no consequence outside the MC efficiency chain).
  USER 2026-11-25 (clarification): the role only labels; BOTH forms are fitted, plotted and compared everywhere — fit plots (OS + SS,
  unchanged), closure vs centrality (unchanged), the pp-layout closure VIEWS now draw both fit series (optA_nom + optA_syst + no-dR +
  no-trigger; were nominal only), the SS applied set is produced for both forms (driver loops nominal + form_syst).
- **D23 — DECISION (USER 2026-11-25): freeze the MC input** to the LGD farm as of 2026-11-25 21:50 EST (`merging-record_frozen_20261125.txt`,
  read-only, 345 merges, 7 071 920 events = 2.39× the 2026-11-12 NTP; 0.34 M still in skim, ~0.5 M b0–12 still in production) and redo
  the MC efficiency analysis. Opt-in NTP parameter `overlay_farm_record` (default = the live record). Caveat: when production retries a
  frozen merge, the skim bookkeeping later SWAPS its farm links (superseded skim removed) → a later rerun from this frozen record then
  throws (part-count check) instead of reading different events; the frozen result itself stays valid.
- D24 (USER 2026-11-25): the D23 rerun INCLUDES the reco-eff stage with the D19 code (numerator R^all incl. migration-in, no Pb+Pb
  η^pair reweighting yet = the pp "norw" analogue); the reweighting follows later as planned (supersedes D19's "NOT rerun").
- **D25 — DECISION (USER 2026-11-25): ip12+ (the REGENERATED b > 12 fm HIJING, skim doc R6) joins the NTuple-processing config set:
  4 b intervals, uniform weight 1/4 each** (D1 extended; normalized per (beam, slice, b)). Timing (user): code NOW, used from the NEXT
  frozen-record rerun (no regenerated 12+ dataset is in the 2026-11-25 frozen record; only vertex −71.2 mm has started). The vertex-z and
  N_trk^{HI Tight} MC weights (other session) are PAUSED (HIJING event-reuse issue) — not part of this. Code: config set "b0to12p" =
  z × {0–5, 5–9, 9–12, > 12} fm; production set stays "b0to12" until that rerun (switch = FullSimOverlayProductionConfigSet + the shell
  twin, together); b12pfm datasets with merge tid < 53867003 (obsolete b = 0 production or superseded old-HIJING-HITS 12+; 53813025 until 2026-12-09) THROW in the NTP; a (slice, b) interval with
  NO farmed beam is FATAL in production (was a warning: it changes the pT-hat mixture of that centrality range; QA via
  allow_missing_slices). Old b = 0 NTP output `..._cfgset_b12p.root` moved to `<sample>/backup/obsolete_b0_ip12p_ntp/`.
  SWITCH LIST for b0to12 → b0to12p (code review 2026-11-25; do ALL at the switch): FullSimSampleType.h FullSimOverlayProductionConfigSet
  + pipelines/fullsim_sample_layout.sh:91 (together); hard-coded b0to12 names / defaults: submit_..._condor.sh default JOBS (its `pair:b12p`
  QA job now fails until 12+ is farmed), pipeline_pythia_fullsim_overlay.sh:300–331, overlay_full_sample_qa/{fill_event_geometry.cxx:53,
  build_event_geometry_mc_inputs.py:15,20 (3 BTAGS), plot_overlay_full_qa_mu4_centrality_vs_run2.C:100,121, plot_overlay_full_qa_kinematics.C:
  69–70,312–320 + "b 0-12 fm" labels, plot_overlay_full_qa_efficiencies.C:160,272,298 (refuse cfg_b = 3)}; labels: dr_correction_sample_cfg.h
  DrCorrMCCtrFootnote "b < 12 fm only" + DrCorrCtrHasTopClass "*", plot_event_geometry.cxx:7,96 ("1/3 each"), Muon.h:124 comment; comments in
  FillMCTrigEffHists, FitMCSinglesEffcy, RDFBasedHistFillingPythiaFullsimOverlay, pair_reco_eff_sample_cfg.h, plot_single_muon_reco_effcy,
  PythiaFullsimRecoEffPlotter, plot_template_fit_category_stacks, PythiaAlgCoreT.h:362. Product names carry `_cfgset_<set>` → no silent mixing.
- **D27 — DECISION (USER 2026-12-03): NO RISE OF ε_ΔR BELOW THE FIRST MEASURED ΔR POINT.** User: in the SS per-pT fits a rising
  trend of the first points makes the fit shoot up to an unphysically high value at ΔR = 0 (e.g. SS endcap 25.8–36.7 GeV, Steps 3 AND 4);
  "restrict the fit to be either constant or slightly come down at dR below the first point (or at least use the first point as an
  inflection point: we don't have statistics to know what happens at dR below this point)". Census of the D26 fits (scratch dump_cells.C,
  f(0)/f(x₁) > 1.1): SS polyu_enh_rp05 S3 25.8–36.7 endcap 1.732 vs f(x₁ = 0.057) 1.386, S4 same cell 1.660 vs 1.257, S4 105.5–150 barrel 1.17×;
  SS expo_enh S3 36.7–52.2 endcap 4.92 vs 1.76 (= the R12 "5.9" value); OS: 0–5 % S3 36.7–52.2 barrel both forms 1.12×, 0–5 % S4 rp05
  52.2–74.2 endcap 1.11×, 0–10 % S3 rp05 52.2–74.2 endcap 1.13×, 10–20 % S3 rp05 74.2–105.5 endcap 1.48× → the pathology is NOT SS-only.
  RULE: for every enhancement-form cell (expo_enh AND polyu_enh_rp05, Steps 3 AND 4, OS AND SS, every centrality unit) with x₁ = the ΔR of
  the cell's first FITTED point: f̃(ΔR) = min(f(ΔR), f(x₁)) for ΔR < x₁, f̃ = f for ΔR ≥ x₁ — i.e. constant at f(x₁) where the fit would rise,
  the fit's own value where it comes down. Applied only to cells where the fit rises somewhere on [0, x₁) (sup > f(x₁)); other cells keep
  the plain formula (byte-identical behaviour). Physics: below x₁ there is NO measurement, so the cap changes no fitted point → χ², GoF
  (D16), C, fit_ok and the acceptance census are unchanged; only the unmeasured extrapolation is bounded by the last measured level.
  Implementation: the cap is baked into the STORED TF1 formula (x₁ and the same parameters; C stays the last parameter), so every
  consumer that Evals the TF1 (DrCorrectionEvaluator / PbPbDrCorrD20Evaluator / closure filler / plotters / neighbour-mean backup) gets it
  without a code change; map h_stepN_lowdr_cap_x1 (x₁ if capped, 0 otherwise) + report list. pp forms (expo / polyu_fixedRp, A ≤ 0) untouched.
- **D30 — REQUEST (USER 2026-12-09, session "pbpb dR plots"): the Pb+Pb analogues of the pp Stage-2 plots
  (`pp24_dr_fit_plateau_reach_highpt.md` S1 + S4).** (1) DIAGNOSIS: ΔR distribution of the Pb+Pb DATA signal-region pairs per coarse
  pair-pT bin with the one-sided 2.5σ upper-tail quantile line, checked for sign / η^pair (9 signed + 5 |η^pair|) dependence; agent
  addition: centrality dependence (the Pb+Pb ε_ΔR cells are centrality-dependent). (2) APPLIED ε_ΔR plots: exactly what the Pb+Pb
  crossx / R_AA applies — `PbPbPairTrigEffCrossxEvaluator` (the crossx object itself; OS joint S3/S4 sources own / neighbour-mean /
  single neighbour / 1, SS 0–80 % in the OS-corrected cells only), Steps 3 AND 4, with the data quantile line. These are the IntNote
  figures and MUST always follow the live Pb+Pb crossx procedure (never legacy) — reminder recorded for the note-writing agent
  (academic_writing_workflow.md) together with the pp equivalent. Agent readings: data = Pb+Pb 2023–2026 combined (the crossx years),
  Tight, the crossx `signal_cuts` + centrality acceptance 0–80 % (RDFBasedHistFillingPbPb::FillHistogramsCrossx), input = the
  ntuple-processing output `muon_pairs_pbpb_20YY_single_mu4_mindR_0_02.root` (sign2 = OS, sign1 = SS), raw counts; the plotter reads
  the fit dir the crossx code reads (DrCorrFitDir: nominal unless MCTRIGEFF_DRCORR_FIT_DIR) and compares it with the `pbpb_dr_fit_dir`
  stamp of every year's crossx output (mismatch = crossx stale vs the plotted fits, printed + provenance.txt; never on the figure — no prose on plots).
- **D31 — DECISION + REQUEST (USER 2026-12-10, session "pbpb dR barrel endcap 1.05").** (1) "actually perform the barrel / endcap split
  using 1.05 not 1.0, both OS + SS; rerun the full fit" (Steps 3 + 4). Old: fold of the 9-bin crossx axis at its existing ±1.0 edges
  (D18, because 1.05 was not an edge). New: the overlay-FULL Step-3/4 hists are FILLED on {−2.2, −1.05, 1.05, 2.2} (edge from
  DrCorrD18EtaBoundaries = {1.05}, outer from ParamsSet::pair_eta_fiducial_max; never retyped), the fold logic unchanged; pp and the
  overlay TEST keep the 9-bin axis. Physics reason: 1.05 is the end of the RPC-barrel / TGC-endcap overlap (KB
  ATLAS_Run2_muon_reconstruction.md), so pairs at 1.0–1.05 are barrel-triggered. Cell assignment in every evaluator (closure, crossx
  PbPbPairTrigEffCrossxEvaluator, SS) reads the edge from the fit file (was: compared to the constant) → the R_AA doc's frozen 1.0
  snapshot (MCTRIGEFF_DRCORR_FIT_DIR) keeps evaluating on its own cells. Rerun: trig (Steps 3/4 only; Step 1/2 and mu4 fits are
  η^pair-independent → reused), drfit, closure. Pre-D31 products backed up to `<overlay FULL>/mc_trig_eff/backup_pre_d31_20261210/`.
  NOT propagated to crossx / R_AA (unchanged negative constraint). (2) NEW presentation plot set, OS only: per (step, coarse pair-pT bin)
  ONE 2×2 PNG — columns barrel | endcap, rows {0–5, 5–10, 10–20 %} | {20–30, 30–50, 50–80 %}, each class raw points + its fit overlaid
  (USER 2026-12-10 answers: 2×2 per step; where the D20 rule merges centrality, plot ONLY the merged unit — raw + unit fit; a unit
  spanning both rows is drawn in the top row). Curve = the stored unit fit (D27 cap included), rejected fit → raw only.
## Implementation Plan
| # | Step | § | Review | Status |
|---|---|---|---|---|
| 1 | Readiness audit (2 independent read-only subagents, cross-checked) | Obj 1 | — | DONE (R1) |
| 2 | NTP uniform-b weight + fixes from audit; NTP rerun (Condor) + hadd + checks | §2, §3a | /review-analysis-code | TODO |
| 3 | pbpb26 data T&P refill | §3b | — | TODO |
| 4 | Pb+Pb mu4 fine-q·η fitters (data per year, MC) × centrality; form study + ranking | §3b–c | /review-analysis-code, /review-plot | TODO |
| 5 | Step 3 per centrality + ΔR fit + closure | §3d | /review-analysis-code, /review-plot | TODO |
| 6 | Reco eff: stats → binning; migration/builder/plots/closures per centrality | §3e | /review-analysis-code, /review-plot | TODO |
| 7 | Docs (pythia_fullsim_overlay.md, placeholder.md, INDEX), commit | — | — | TODO |
| 8 | D18 code: 2-|η| barrel/endcap mode, pT-dependent centrality groups (merged hists), evaluator, Pb+Pb 9-η removal | §2 D18, §3d | /review-analysis-code | DONE (APPROVED it.2) |
| 9 | D18 file moves: 3-|η| SS/OS backup, 9-η rm, TEST dirs → pbpb24_test/pbpb23_test | D18 (i)(ii)(vi) | — | DONE (9-η staged for USER rm) |
| 10 | D18 OS plots + SS study plots | §3d, §3d' | /review-plot | DONE (plot review running) |
| 11 | D18 OS closure, 3 form combinations; list cells still failing (Scenario I / II) → USER | §3d | /review-plot | DONE (R11); Scenario I/II = USER |
| 12 | D20 code: per-(pT, |η|) cell rules + options A/B, neighbour-mean backup, SS joint rejection evaluator, closure series A/B/nodr/rp05-A | §2 D20, §3d | /review-analysis-code | DONE (APPROVED it.1) |
| 13 | D20 plots: OS fit plots (applied status, magenta backup), SS applied set, closure under opposite_sign/closure/ | §3d', §3d'' | /review-plot | DONE (APPROVED it.3) |
| 14 | Rerun (fits unchanged → plots + closure), census of remaining issues → USER (A vs B) | §3d'' | — | DONE (R12); A vs B + remaining issues = USER |
| 15 | D23 NTP: frozen-record parameter (worktree, clean HEAD), smoke, Condor 5 modes × 6 slices, hadd, sanity | §2 D23, §3a | /review-analysis-code (small) | DONE (4 modes; single_muon → other session) |
| 16 | D22 code: rp05 nominal / expo_enh systematic (closure series, SS applied, plot labels, driver) | §2 D22, §3d | /review-analysis-code | DONE (APPROVED it.1) |
| 18 | D25 code: config set b0to12p (4 b, 1/4), obsolete-12+ guard, missing-(slice, b) fatal; tests | §2 D25 | /review-analysis-code | DONE (APPROVED it.2) |
| 17 | Full chain rerun (trig drfit closure recoeff) on the D23 NTP; census + comparison to 2.95 M | §3b–e | /review-plot | DONE (R13; plot review APPROVED it.2 after C4 investigation) |

## Progress Log
### 2026-12-10 D31 (session "pbpb dR fit") — barrel / endcap edge 1.05 + OS presentation set (results R17)
- Code (worktree `../dimuon_codes_wt_d31`, branch `pbpb_dr_be105`, from HEAD 368e396 — a sibling pp session had uncommitted edits in
  FillMCTrigEffHists / fit_dr_corrections / dr_correction_{cell_groups,ratio,reach}.h that must not enter this run):
  dr_correction_sample_cfg.h DrCorrD18EtaBoundaries {1.05} + DrCorrBarrelEndcapFilledEtaEdges + DrCorrClosureBarrelEdgeKey +
  DrCorrD20CellText(edge); FillMCTrigEffHists.cxx overlay-FULL pair-η axis {−2.2, −1.05, 1.05, 2.2} (Steps 3/4 + pair-count stats);
  PbPbPairTrigEffCrossxEvaluator.h + dr_correction_apply.h cell edge READ from the fit files (consistency over units / steps / signs);
  FillPbPbMCTrigEffClosure.cxx stamps `dr_cell_barrel_edge`, both closure plotters label from it; η labels %.1f/%.2g → %.3g (1.05 printed
  "1.1") in plot_mc_trig_eff, fit_dr_corrections, plot_pbpb_dr_fit_applied, write_mc_pair_statistics_tables(_projected); NEW
  plot_pbpb_dr_fits_presentation.cxx (wired into the driver drfit stage, Steps 3 + 4, nominal form).
- Backup: `<overlay FULL>/mc_trig_eff/backup_pre_d31_20261210/{closure,dr_correction,hists,singles_fits}` (367 files).
- Run: driver STAGES="trig drfit closure", log `pipelines/logs_pbpb_overlay_eff/20261210_020558_overlay24` (worktree), exit 0. (A first
  attempt failed at compile: my own parallel compile check raced the driver's ACLiC build in the same dir — nothing was produced.)
- Checks: Step-3 hist η axis = {−2.2, −1.05, 1.05, 2.2}, total integral 2.58909 = pre-D31 (same pairs); 528 mu4 TF1s bit-identical to the
  backup (Step 1 η^pair-independent, as expected); every nocorr_2eta fit file barrel edge 1.05 (was 1.0); closure stamp 1.05.
- Presentation PNGs: `plots/pbpb_trigger_efficiency/mc_based/opposite_sign/presentation/{step3_cross_term_dr_fit,step4_single_mu4_dr_fit}/polyu_enh_rp05/pair_pt_<lo>_<hi>.png` (8 + 8).
- Reviews: /review-analysis-code APPROVED it.3 (it.1: labels printed 1.05 as "1.1", closure header vs evaluated edge; it.2: parameter text
  clipping) `.claude/logs/review-analysis-code-20261210-015551-pbpb-dr-be105.md`; /review-plot (presentation set) APPROVED it.2 (it.1:
  ParAtLimit tolerance 0.05 flagged real A ≈ 0.04 as "(lim.)" → ParOnBound |p − bound| < 1e-4; empty panels no frame)
  `.claude/logs/review-plot-20261210-024810-pbpb-dr-presentation-d31.md`.
- Merge: commit 8de694d, merged --no-ff into master 460be3b (on top of the sibling's pp commit bba632f, whose fit changes are pp-gated by
  DrReach::Applies); the merged code refits ctr0_5 S3 rp05 OS and ctr0_80 S4 rp05 SS bit-identically (max |Δf| = 0). Worktree removed,
  run log copied to the main checkout `pipelines/logs_pbpb_overlay_eff/20261210_020558_overlay24`.
- Deferred (text only): fit_dr_corrections.cxx r_etamerge_note report text still says "three |eta| bins" / "filled histograms UNCHANGED".
### 2026-12-09 D30 (session "pbpb dR plots") — Pb+Pb data ΔR window + APPLIED ε_ΔR figures (results R16)
- NEW plotting_codes/trig_effcy/mc_based/plot_pbpb_dr_signal_region_quantiles.cxx (diagnosis, pp S1 port + centrality panels): rc 0,
  11 PNG + table in plots/pbpb_trigger_efficiency/mc_based/signal_region_dr_window/, product dimuon_data/pbpb_combined/
  dr_signal_region_quantiles_pbpb_23_24_25_26_single_mu4_tight.root; selection cross-checked: raw OS counts per year = crossx `_counts`.
- Utilities/PbPbPairTrigEffCrossxEvaluator.h: EvalSS(step, …) factored out of Eval (the plot entry point); Eval bit-identical
  (old vs new header, 200k random pairs both signs / all classes, identical stats counters; scratch evt/).
- NEW plot_pbpb_dr_fit_applied.cxx → plots/pbpb_trigger_efficiency/mc_based/applied_dr_correction/step{3_cross_term,4_single_leg}/
  (32 PNG = 2 steps × 8 coarse pair-pT bins × barrel/endcap; 6 centrality panels, OS + SS) + provenance.txt (fit dir read vs the
  crossx stamps: all four years DIFFERENT = frozen 12-03 set → crossx / R_AA stale vs the figures).
- Driver run_pbpb_overlay_mc_efficiencies.sh: drfit stage (FULL, overlay 24) compiles + runs plot_pbpb_dr_fit_applied after the
  per-unit plots (fresh-checks provenance.txt); not executed through the driver here (plotter run directly, same call).
- IntNote rule: academic_writing_workflow.md G4 — the note's ΔR-fit figures are the APPLIED sets (pp + Pb+Pb), regenerated before
  syncing, provenance mismatch flagged (USER 2026-12-09).
- /review-plot on the applied set: log .claude/logs/review-plot-20261209-145141-pbpb-applied-dr-fit.md (it.1 FAIL: joint-rejection
  wording + missing symbol definitions → amended; it.2 APPROVED, INFO only: central-class plateaus 0.86–0.92 below 1 set by
  the ΔR 0.375–0.5 points, acting only beyond the data window).
### 2026-11-25 D22 + D23 code (session "hijing skim"; D22 by a subagent, scratch merged here then deleted)
- D23: commit 1e86719 (+ worktree branch ntp_frozen_record_20261125 = 29deeba on 839738e): `PythiaAlgCoreT` member
  `overlay_farm_record` (default "merging-record.txt"), ReadOverlayMergingRecord(dir, fname) (basename only), stamp TNamed
  "overlay_farm_record" in meta_tree_out (config-set mode); run script `OVERLAY_FARM_RECORD`, Condor submit forwards + checks it.
  defaf89: `build_event_geometry_mc_inputs.py` reads the stamp (frozen record → no NTP_DAY cut). /review-analysis-code APPROVED it.2
  (.claude/logs/review-analysis-code-20261125-215023-ntp-frozen-farm-record.md). Smoke (300 ev, pair, kin2): cfgset_counts == frozen
  record, 58 groups, 1 445 000 ev, 0 mismatches. Production: Condor cluster 2975 (30 jobs: pair, single_muon, mc_trig_single_muon_mupt4,
  mc_trig_pair, reco_seeded × kin0–5), snapshot from the clean worktree (master's uncommitted pp24-additional NTP edits of another
  session excluded), logs `<sample>/logs/ntp_frozen20261125/`.
- D22: `dr_correction_sample_cfg.h` single source DrCorrPbPbNominalForm() = "polyu_enh_rp05", DrCorrPbPbFormSystForm() = "expo_enh"
  (+ DrCorrFormShortText, DrCorrEnhFormEqText, DrCorrPbPbFormRoleText, DrCorrPbPbResolveForm; `inline const char*`, no static
  objects); FillPbPbMCTrigEffClosure.cxx series keys form-neutral optA_nom / optB_nom / optA_syst; plot_pbpb_mc_trig_eff_closure{,_views}.cxx
  keys / legends / equation text / closure_values.txt header derived (views equation had been hard-coded expo_enh);
  plot_pbpb_dr_fits_d18.cxx form arg accepts "nominal" | "form_syst" (default nominal), role in figure definition line + txt headers;
  driver ss_applied → "nominal". Form-intrinsic files unchanged (fit_dr_corrections, plot_dr_correction_fits, dr_correction_coarse_dr.h,
  dr_correction_apply.h evaluators take the form as argument, run_dr_correction_fits.sh fits both). All 7 macros compile; series check
  PASS. /review-analysis-code APPROVED it.1 (.claude/logs/review-analysis-code-20261125-215410-pbpb-d22-rp05-nominal.md); INFO: after the
  rerun, `same_sign/<step>/expo_enh/pair_pT_binned_applied_joint_rejection/` is the superseded D20 applied set (nominal now under
  polyu_enh_rp05/); 0.3 / 0.5 literals in the equation text duplicate kEnhRmax / kEnhRp05. Known artifact (pre-existing, not D22): several
  ACLiC libs sharing the header in ONE root session → heap error at exit; production runs one lib per process.
### 2026-11-12 step 2a (NTP uniform-b weight, code) + step 3 start
- Coordination: pp session committed its T2 code (e88602d) and runs pp24 chains in the shared checkout for ~1–2 h; agreed: NO
  edits to trig-eff files (FillMCTrigEff*, FitMCSinglesEffcy, Mu4*.h, dr_correction_*, evaluators, plot_mc_trig_eff*) until it
  messages "done". NTP / reco-eff / data hist filling are free.
- NTP code: `PythiaAlgCoreT.{h,c}` per-file `w_b = N(kin,beam) / (n_b N(kin,beam,b))`, n_b = b intervals DEFINED in the set
  (3), folded into `fullsim_weight_factor` (= σε r_iso w_z /(3 N_b)); a b interval with no farmed event for a (slice, beam) is
  printed as WARNING (its 1/3 is then absent). Stored: `cfgset_counts.w_b`, `event_tree.w_b`, muon `ev_w_b` (Muon.h
  `MuonOverlayCfgExtra`). Run-script header updated.
- Smoke (NEVENTS_MAX=300, pair, kin2, ALLOW_MISSING_SLICES=false → no (beam, slice) missing in b0to12): rc 0; hand check pp
  pTH24_40 N = 180000, b0–5 108000 → w_b 0.5556, b5–9/9–12 36000 → 1.6667; pn b5–9 22000 of 118000 → 1.788. Output
  `..._cfgset_b0to12_kin2_smoketest_wb.root` (to delete).
- Step 3: pbpb26 T&P refill started (backup `pbpb_2026/backup/..._qeta_fid.root.bak_20260917_pre_refill`), same call as
  `pipeline_pbpb_trig_eff.sh` stage 5 (trigger_mode 1, mindR_trig 0.02).
- Step 1 DONE: two independent read-only audits (A producer-side, B consumer-backward); merged → R1 table; verbatim records
  → `pbpb_overlay_full_efficiencies_audit.md` (scratch files deleted).
### 2026-11-12 step 3 (pbpb26 T&P refill) + step 4a (data form study)
- pbpb26 T&P refilled 16:06 (ROOT rc 0). New/old probe counts: ctr0_5 sign1 den 0.9758, num 0.9754; ctr30_50 sign2 den 0.9241;
  ctr50_80 sign2 den 0.9243 (2026 run/LB exclusion, centrality-dependent as expected from the excluded runs).
- NEW macro `plotting_codes/trig_effcy/pbpb_mu4/fit_pbpb_mu4_forms.cxx` (forms + fitters INCLUDED from
  alt_fit_study/fit_plot_mu4_alt_forms.cxx; fermi_poly2log copied verbatim from fit_plot_mu4_fermi_poly2log.cxx — the two pp
  macros cannot be included together (guard-less split drawer) — diff-checked identical; fermi_invpt2 formula = the
  Mu4FineQEta::FormNameOf string). 9 forms × 528 units (44 q·η × 2 charges × 6 centralities) per sample. Outputs
  `pbpb_20<yy>/trig_eff_fit_form_study_0p1_q_eta/{single_mu_effcy_pT_fit_<form>.root, <form>_summary.txt}`.
- data23/24/25 done (16:05–~17:00): unconverged units only for logquad (23: 1), invpt3 (23: 5, 24: 6, 25: 18), invpt2/poly2log
  (25: 1 each). data26 started ~18:12 after the refill; it recompiled because the pp session changed
  dr_correction_sample_cfg.h (commit a1fdd10, 16:14), used here only for GetDrCorrCtrBin (centrality edges) → fit code identical
  for all four years.
### 2026-11-13 Pb+Pb 2024 mu4 MC vs data plots, 0–5 % (user request)
- NEW `plotting_codes/trig_effcy/pbpb_mu4/plot_pbpb_mu4_mc_vs_data.cxx` (arg ctr_bin; reuses the Split:: helpers of
  mc_based/plot_mu4_singles_qeta_split.cxx; nothing refitted): per 0.1 q·η bin, data24 T&P points (black) + overlay MC points (kRed)
  + data fit (kGray+2) + MC fit (kRed+2), both the default form AS APPLIED, centrality-binned (data `_ctr0_5` objects of the R3 study
  file, MC = FitMCSinglesEffcy ctr0_5 product, free fits); ratio pad MC/data points (MC averaged in data bins) + MC fit / data fit
  line. D8-excluded MC points not drawn. 12 PNGs → `plots/pbpb_trigger_efficiency/mc_based/pbpb24_full_ctr0_5/step1_singles/mc_vs_data/
  step1_eff_pt_{muplus,muminus}_q_eta_<group>.png`. /review-plot APPROVED it.1 (INFO only).
- Reviewer observations (to quantify): barrel plateau MC > data (e.g. μ− −0.5<q·η<−0.4 ≈ 0.80 vs 0.57) — MC P(mu4 | reco μ) vs data
  T&P P(mu4 | mu4 tag); a few applied fits bend above ~30 GeV driven by single sparse points (μ+ −2.0<q·η<−1.9 data, μ+ −1.9<q·η<−1.8 MC).
- Same macro run for ctr_bin 1–5 (user): 12 PNGs each in `pbpb24_full_ctr{5_10,10_20,20_30,30_50,50_80}/step1_singles/mc_vs_data/`, rc 0
  (72 PNGs in all). Not re-reviewed: same code as the approved 0–5 % set. Visual (50–80 %, μ+ barrel): data sparse, data fits swing
  strongly above ~15 GeV on single points (0.0<q·η<0.1 falls to ≈ 0.37 at 60 GeV; −0.4<q·η<−0.3 rises to 1.0); MC/data plateau ≈ 1.1–1.5.
### 2026-11-13 old Pb+Pb efficiency plots moved to backup (user request)
Old = from the TEST sample, or the old procedure (coarse q·η, post-ΔR-fit plateau correction, 4 GeV cut era). `mv`, nothing deleted:
- `dimuon_data/plots/pbpb_trigger_efficiency/backup_old_procedure_20261113/`: `mc_based_test_sample/{pbpb24,pbpb24_ctr5_10}` (was
  mc_based/pbpb24*), `mc_based_medium_test_sample/`, `mc_statistics_pt8bins{,_medium}_test_sample/`, `mu4_coarse_q_eta_data/` (was mu4/:
  Pb+Pb data coarse q·η Fermi+log no_corr / pT_fitting), `mu4_mu4noL1/` (empty), `old_4GeV_cut/`.
- `pythia_fullsim_hijing_overlay_test_sample{,_pbpb23}/plots/backup_test_sample_efficiencies_20261113/`: the reco-eff, single-muon
  reco-eff, det-response and reco_eff_pair plot trees of the two test samples (validation / r-tag / debug plots left in place).
- LEFT live: `pbpb_trigger_efficiency/{mu4_fine_q_eta, mc_based/pbpb24_full_ctr*, mc_based/closure_vs_centrality}`, the full-sample
  `reco_eff_pair/`. ROOT PRODUCTS not moved: the Pb+Pb data coarse fit files (`pbpb_20<yy>/trg_effcy_pT_fitting_to_fermi_plus_log/`)
  are still READ by the current Pb+Pb crossx (not yet propagated, per Objective); the test-sample products live in the test-sample
  directories (legacy mode inputs). The overlay FULL QA plots (`plots/hijing_overlay_full_sample_qa/`, coarse-q·η QA diagnostics of
  the NTP QA doc) also stay.
### 2026-11-12 step 5a (overlay MC trig chain per centrality on the R3 form)
- Mu4FineQEta.h (812d4ff): UsedForMC / UsesDefaultForm include "overlay". Chain `<scratchpad>/run_ovl_trig_chain.sh` ctr 0..5:
  FillMCTrigEffHists Step 1+2 (refilled: Step 2 now with the D28 leg exclusion) → FitMCSinglesEffcy (0.1 q·η, fermi_expu_wmin0p2_lmax15,
  [4, 60], D28) → Step 3: 6/6 rc 0, 0 errors; `mc_trig_eff/singles_fits/single_mu_effcy_pT_fit_mc_hijing_overlay_pbpb24_full_ctr<lo>_<hi>.root`,
  `mc_trig_eff/hists/..._ctr<lo>_<hi>_step3.root` (30 TH1D + 6 TH2D + 30 TH3D each).
- Production MC fits vs the form-study fits: max |ΔF| over [4.5, 60] = 0 for all 528 TF1 (bit-identical).
- dR fits / closure HELD until the pp session commits D47 (dr_correction_sample_cfg.h, DrCorrectionCrossxEvaluator.h,
  dr_correction_apply.h, FillMCTrigEffClosure.cxx). Top-two split plots (data 23–26 + MC, 6 centralities) running →
  `dimuon_data/plots/pbpb_trigger_efficiency/mu4_fine_q_eta/<sample>/<form>/<ctr>/`.
### 2026-11-12 step 6b (reco-eff chain, coarse 3D per centrality, D9) + commits
- Scratch driver `<scratchpad>/run_recoeff_chain.sh` per ctr 0..5: truth-binned build+plot, reco-binned build+plot, migration
  plots, strict + split (nom, rw) closure fill + plots: 54/54 steps rc 0, 0 error lines; 246 PNGs under
  `pythia_fullsim_hijing_overlay_full_sample/plots/reco_eff_pair/tight/ctr<lo>_<hi>/{truth_binned,reco_binned,bin_migration,...}`,
  closure files `reco_eff/closure/pair_reco_eff_split_closure_hijing_overlay_pbpb24_full_ctr<lo>_<hi>_tightWP[_strict_same_sample].root`.
  /review-plot pending (result plots).
- Commits d5f2932 (NTP weights), bdd24d8 (ctr tags + ctr_bin args), 395e76c (reco-eff closures), 816973f (mu4 form study, union
  closure filler, docs). pp session informed (Muon.h / dr_correction_sample_cfg.h pp-neutral).
### 2026-11-12 step 4b (overlay Step 1 per centrality + RDF overlay filling + data26 forms)
- FillMCTrigEffHists("overlay", Step 1+2, Tight, ctr_bin 0..5): `mc_trig_eff/hists/mc_trig_eff_hists_hijing_overlay_pbpb24_full_ctr<lo>_<hi>.root`
  (72 TH1D + 32 TH2D each, 0 errors).
- RDF overlay hist filling (FULL, cfgset_b0to12) → `histograms_pythia_fullsim_hijing_overlay_pbpb24_no_data_resonance_cuts_cfgset_b0to12.root`
  (15 MB, RDF_OVERLAY_DONE).
- data26 form study complete (9/9). A first overlay MC form study WITHOUT the forward exclusion was stopped after D8 (not a result);
  rerun with the D28 exclusion (fit_pbpb_mu4_forms.cxx MC branch: SplitMCExcluded + exclusion token in the file).
### 2026-11-12 step 2c (NTP production done + merged + checked)
- Cluster 43: 30/30 jobs wrote their outputs; only warnings = the two unfarmed cells, isospin-completed (×1.19039 slice 5 b0–5,
  ×1.31546 slice 1 b5–9). hadd (NEWER_THAN submission stamp) of all 5 modes rc 0; old QA merges moved to `<sample>/backup/` by the script.
- Checks (every merged file): event_tree 2 953 000 = merging-record snapshot (155 datasets of b0to12); cfgset_counts 155 rows;
  allow_missing_slices = false. OS pairs: pair / mc_trig 1 438 765, reco_seeded 884 503; single-muon trees: mupt4 4 915 079,
  single_muon 4 524 918. Σw per (slice, b) IDENTICAL across b0–5/5–9/9–12 in every slice (e.g. kin0 7.9474 nb each, kin5 0.069936)
  → uniform b weights (D1) verified; per-beam sums ≈ 4:6:6:9 with the completion visible (kin1 b5–9: np 0, others ×1.315).
### 2026-11-12 step 6a (reco-eff closure port, subagent; scratch merged verbatim below, then deleted)
- NEW (plotting_codes/reco_effcy/reco_binned/): `fill_overlay_fullsim_reco_eff_split_closure.C` (copy of the pp core with the
  overlay sample/centrality; header lists the mirrored pp lines; event key (ev_kin, ev_beam, ev_num): ev_num = entry index in the
  (slice, beam) TChain, checked 0 events with varying weight/centrality/config), `fill_pbpb_data_pair_eta_smoothness.C` (D6
  target: subclasses RDFBasedHistFillingPbPb, FillHistogramsCrossx's own weighted node, one year per process, +
  `combine_pbpb_data_pair_eta_smoothness()` 23+24+25+26), `plot_overlay_fullsim_reco_eff_split_closure.cxx`,
  `pbpb_pair_eta_smoothness_common.h` (target paths, `dimuon_data/pbpb_combined_reco_eff_rw/`).
- Functional test on the OLD QA overlay file (not results): strict coarse3D_m eta_in_pt 64/72 bins exactly 1, m_in_pt 24/32; every
  off bin = a fallback / floor cell (pT bins 5–7); total 0.99998. 2024 data target counts = the nominal crossx file (5176 pairs 0–5 %).
- OPEN (physics, for the user): the pp rw guard requires only MC N_eff and D > 0; Pb+Pb 0–5 % data is sparse above ~26 GeV
  (22/44 fine bins empty at pT bin 6, 38/44 at bin 7) → data fluctuations enter w = D/R directly. Extend the guard with a minimum
  data count per fine bin? (not changed.)
- 18:46 D6 rw target produced: `dimuon_data/pbpb_combined_reco_eff_rw/pair_eta_smoothness_pbpb{23,24,25,26}_single_mu4.root` (162 hists
  each, rc 0) + `..._pbpb_combined_23_24_25_26_single_mu4.root`.
<details><summary>subagent scratch (verbatim)</summary>

# _sub_recoeff_closure_1 — overlay FULL reco-eff split/strict closure port (subagent scratch, append-only)

##### Task
Port pp24 split + strict same-sample reco-eff closure to HIJING overlay FULL (Pb+Pb 2024 cond.), one FCal ctr bin per run.
New files only: reco_binned/fill_overlay_fullsim_reco_eff_split_closure.C, reco_binned/fill_pbpb_data_pair_eta_smoothness.C,
reco_binned/plot_overlay_fullsim_reco_eff_split_closure.cxx. No git, no edits to existing files.

##### Step 0 (read) — DONE
- pp filler core (fill_pp24_fullsim_reco_eff_split_closure.C) is a single function with hardcoded input/output/D source
  (L186-190, L329 SmoothnessDataFile) -> NOT parameterizable without editing; decision: copy the core with minimal changes.
- Overlay migration filler applies centrality via Filter([lo,hi](int ctr){ctr>=lo&&ctr<hi}, {"avg_centrality"}) on df_all
  BEFORE the signal Defines (fill_pp24_fullsim_pair_bin_migration.C L118-122), same sig_truth/sig_reco builders as pp.
- Pb+Pb crossx (RDFBasedHistFillingPbPb.cxx FillHistogramsCrossx L1009-): tight filter L1042-45, centrality acceptance
  L1071-77, signal_cuts L1028-33, w_trig = 1/(e1+e2-e1 e2) L1087-1099, df_map "df_single_b_crossx_weighted" L1248.
  Plan for data filler: subclass PbPb, call parent FillHistogramsCrossx, then drop its booked histos and book the fine
  eta^pair hists on df_map["df_single_b_crossx_weighted"] with weight*w_trig (zero retyped cuts).

##### Step 1 plan: inspect overlay NTP columns / event key

##### Step 1 results — overlay event key (DONE)
- NTuple processing fullsim path (PythiaAlgCoreT.c ProcessDataHook L1300-1390): ev_num = jev = entry index in the
  (kin, beam) TChain (ALL files/configs of that slice+beam chained) -> unique within (kin, beam), NOT a per-file index.
  Config-set weight = ami*nom_ratio/N_proc * w_vtxz(file) * w_b(file) (L1376) = per-event constant.
- Per-kin Condor jobs hadded (run_pythia_fullsim_overlay_full_sample.sh L36-38) -> each (kin, beam) chain complete in one job.
- Leaves present: m1.ev_kin, m1.ev_beam, m1.ev_num, m1.ev_cfg_vtxz, m1.ev_cfg_b (int).
- Check on the on-disk OLD file (scratchpad evkey_check.C): 1047194 OS pairs, 1019301 events by (kin,beam,ev_num);
  m1/m2 mismatch 0; weight varies within event 0; avg_centrality varies 0; cfg varies 0;
  (ev_num, weight) keys = 1019301, colliding events 0 -> the pp key would also be valid here.
- DECISION: overlay hash key = (m1.ev_kin, m1.ev_beam, m1.ev_num) (unique by construction, no float in the key).
- Data trigger-eff fits are process-static (s_effcy_pT_fit_map, OpenEffcyPtFitFile L720-724 returns if loaded)
  -> data filler runs ONE year per process, plus a combine step.

##### Step 2 plan — overlay filler (copy of pp core; pp core not parameterizable: hardcoded in_file/out L186-190, D source L329-337, tight-only throw L151, "Pythia pp24" texts)
Changes vs pp: sample = GetPairRecoEffSample("overlay",24,ctr_bin,out_dir); centrality Filter == migration filler L118-122;
event key (ev_kin, ev_beam, ev_num); ept = S.pt_edges (checked == coarse EV::PtEdges()); D_k from Pb+Pb combined data file
h_pair_eta_fine_trig<ctr_tag>_pt<k>; strict mode tolerates a missing D file (rw := nom, recorded); optional ntup_override +
max_entries (Range, no IMT) for tests; outputs S.reco_dir/closure/pair_reco_eff_split_closure_<label>_<wp>WP[_strict_same_sample][_ptfine].root

##### Step 2 results — overlay filler written + strict test (DONE)
- Files: reco_binned/fill_overlay_fullsim_reco_eff_split_closure.C, reco_binned/pbpb_pair_eta_smoothness_common.h (path helpers, new).
- Compiles (ACLiC). Small test (max_entries 1e5): 26744 pairs in 0-5%, OK.
- STRICT, ctr_bin 0, Tight, FULL on-disk OLD QA file (functional only): 1047194 pairs, 283690 in 0-5%;
  eps_inclusive 0.364477; coarse3D_m empty 3D cells 15/288 (2D 0/72); inR outside cells 2.
  Output: scratchpad/recoeff_test/reco_eff/closure/pair_reco_eff_split_closure_hijing_overlay_pbpb24_full_ctr0_5_tightWP_strict_same_sample.root
  Cell-aligned check (scratchpad strict_check.C / strict_explain.C), replica 0, coarse3D_m:
   eta_in_pt: 72 bins, 64 exactly 1 (|x-1|<1e-6); 8 off (0.406-0.989), ALL in pT bins 5-7 containing a cell with T>0,R=0 (10 cells)
              or eps<kMinEff floor (4 cells) -> explained (Eval fallback/floor), as stated in the pp header.
   m_in_pt:   32 bins, 24 exactly 1; 8 off (0.936-0.996), all explained the same way.
   totals corr/truth: coarse3D_m 0.999980, fine3D_m 0.999938, fine2D 0.999994, coarse3D_dR 0.999275.

##### Step 3 — data filler + plotter (in progress)
- reco_binned/fill_pbpb_data_pair_eta_smoothness.C: subclass of RDFBasedHistFillingPbPb; calls parent FillHistogramsCrossx,
  clears hist maps, books on df_map "df_single_b_crossx_weighted" (weight, weight*w_trig), per ctr bin (crossx ctr_filter string),
  per coarse pT. First run failed: column "cw_raw" already defined by parent (PbPb.cxx L1232) -> renamed to rwt_raw / rwt_trig.
  combine_pbpb_data_pair_eta_smoothness(): sums 23-26, throws on any missing year / WP / ctr mismatch.
- Overlay filler: added rw_data_dir test override (+ TNamed test_run).
- reco_binned/plot_overlay_fullsim_reco_eff_split_closure.cxx: compiled; strict run on test output -> 3 PNGs in
  scratchpad/recoeff_test/plots/reco_eff_pair/tight/ctr0_5/reco_binned/closure/strict_same_sample/ (eta_in_pt checked visually:
  ratio = 1 except the explained high-pT bins).
- Data test running in background into scratchpad/recoeff_test/rw/ (4 years + combine).
- 2024 data check: counts ctr0_5 = 5176.0, ctr50_80 = 1817.0 == crossx h2d_op_crossx_w_signal_cuts_vs_pair_eta_vs_pair_pt_ctr*_counts of histograms_real_pairs_pbpb_2024_single_mu4_no_trg_plots_nominal.root (exact). trig ctr0_5 = 5833.9; counts ctr0_5 pt7 = 0.

##### Step 4 results — full functional test (DONE)
- Data test (scratchpad/recoeff_test/rw/): 4 years filled (162 hists each, ctr0_5..ctr50_80), combined OK.
  Combined 0-5% Tight counts per coarse pT bin: 18474, 14660, 6677, 2358, 769, 185, 35, 6 (empty fine bins 0,0,0,1,1,4,22,38 of 44).
- SPLIT ctr0 Tight on OLD QA file + test D_k: half A 141659 / B 142031 pairs; eps_incl 0.365607; coarse3D_m empty 28/288 (2D 3/72);
  reweight guard (w=1) 108/220 fine bins; per group w=1: 6,7,20,40,38 of 44; others w in [0.62,1.62].
  Output scratchpad/recoeff_test/reco_eff/closure/pair_reco_eff_split_closure_hijing_overlay_pbpb24_full_ctr0_5_tightWP.root
- Plotter: 19 split PNGs + 3 strict PNGs under scratchpad/recoeff_test/plots/reco_eff_pair/tight/ctr0_5/reco_binned/closure/.
  Visual: low pT closes within errors; higher pT panels statistics-limited on the old QA file (functional only, NOT a result).
##### Open: (a) data-side statistical guard on D_k (only D>0 now; pp data large, Pb+Pb 0-5% high-pT sparse); (b) ptfine for overlay pending user.

</details>
### 2026-11-12 step 2b (audit fixes in the NTP) + NTP production rerun
- `PythiaAlgCoreT.c`: (i) a missing beam of ANY isospin is fatal in config-set mode unless allow_missing_slices (A2.2);
  (ii) isospin completion per (slice, b) (D4), post-pass after the isospin ratios, scales w_b of the present beams; printed.
  Smoke NEVENTS_MAX=200 pair kin5 / kin1: "isospin completion slice 5 b b0_5fm: × 1.19039" (pp 4/25 missing → 25/21 = 1.190 ✓),
  "slice 1 b b5_9fm: × 1.31546" (np 6/25 missing → 25/19 = 1.316 ✓), rc 0.
- Condor cluster 43 (30 jobs = {pair, single_muon, mc_trig_single_muon_mupt4, mc_trig_pair, reco_seeded} × 6 slices, set b0to12,
  ALLOW_MISSING_SLICES=false), logs `<sample>/logs/ntp_20261112_160106/`; merging-record snapshot at submission =
  `<scratchpad>/merging-record_at_submit.txt` (155 lines). Then hadd per mode (NEWER_THAN = submission stamp).

### 2026-11-13 coarse vs fine pair-pT reco-eff comparison (user request; D9/D12 judged by eye; nothing applied changes)
- Fine products built (env PAIR_RECO_EFF_OVERLAY_PTFINE=1): `reco_eff/pair_reco_eff_reco_binned_hijing_overlay_pbpb24_full_ctr<lo>_<hi>_ptfine.root`
  (6 ctr, rc 0; carry ln-pT nodes + interp marker, as pp). Inclusive ε identical to coarse (0–5 %: 0.365149).
- NEW `plotting_codes/reco_effcy/reco_binned/plot_overlay_fullsim_pair_reco_eff_pt_binning_compr.cxx` (includes the pp reco-binned plotter
  helpers): reco-binned ε, coarse (pair_pt_coarse_bins) vs fine (pair_pt_reco_effcy_bins) per subplot; same 3 figures/layout as `vs_*`
  (vs_pair_pt: both series with pT-bin bars; vs_pair_eta / vs_minv: 8 coarse pT panels, coarse + its fine sub-bins); ratio pad
  ε(fine)/ε(coarse parent), error = fine error only (subset, correlated). Checks pass for all 6 ctr: fine cells summed == coarse (T, R, TR;
  rel diff 0), each axis == its product (0). 18 PNGs + values txt → `plots/reco_eff_pair/tight/ctr<lo>_<hi>/reco_binned/pt_binning_comparison/`.
  Diagnosis plots (binning decision aid) → no /review-plot.
- Strict same-sample closure, ptfine mode (procedures coarse3D_m / ptfine3D_m / ptfine3D_m_interp, = pp R1/R2):
  `reco_eff/closure/..._ctr<lo>_<hi>_tightWP_strict_same_sample_ptfine.root`, plots `.../reco_binned/closure/pt_fine_interp/procedures/strict_same_sample/`
  (6 PNG × 6 ctr). 0–5 %: coarse shows the pp-like ±5–10 % saw-tooth below 26 GeV in pT_bins_150; fine cell-wise = 1 there BY
  CONSTRUCTION (crossx bins are unions of fine cells); fine+interp within a few %.
- Observation (5–10 %, lowest-statistics class): fine low-pT points scatter ±10–30 % around the coarse value in forward |η^pair| > 1.5
  cells (errors comparable), central cells ±5–15 %; lowest fine bin 9–9.83 GeV sits 20–40 % below the coarse cell in most η cells
  (same within-cell slope as pp). User judges.

### 2026-11-14 split-sample closure, coarse vs fine pair pT (user: "direct comparison for the proper closure as well")
- `fill_overlay_fullsim_reco_eff_split_closure.C(k, true, false, true)` + plotter, k = 0..5: halves A/B ≈ 50/50 (0–5 %: 182460/182621),
  priors nom + rw (rw guard w = 1 in 67–179 of 220 fine η bins); files `reco_eff/closure/..._ctr<lo>_<hi>_tightWP_ptfine.root`, plots
  `.../reco_binned/closure/pt_fine_interp/procedures/{split_nominal,split_reweighted}/` (6 views × 2 priors × 6 ctr).
- Metric (scratch split_metric.C; pt_in_eta view = pT_bins_150 × 9 η^pair; error = bootstrap RMS of corrected/truth; χ²/ndf vs 1 |
  error-weighted mean |r−1|), pT < 25.85 GeV, split nom:
  | ctr | coarse | fine cell-wise | fine + interp |
  |---|---|---|---|
  | 0–5 | 1.34 / 10.1 % | 0.69 / 9.0 % | 0.99 / 9.2 % |
  | 5–10 | 0.79 / 11.5 % | 0.75 / 14.6 % | 0.70 / 12.8 % |
  | 10–20 | 1.21 / 11.7 % | 0.60 / 11.0 % | 0.90 / 11.6 % |
  | 20–30 | 1.16 / 12.6 % | 0.65 / 14.3 % | 0.72 / 11.6 % |
  | 30–50 | 1.54 / 7.5 % | 1.00 / 7.4 % | 1.12 / 6.9 % |
  | 50–80 | 1.09 / 11.0 % | 0.73 / 13.0 % | 0.83 / 11.3 % |
  rw prior: same within 0.05 in χ²/ndf. 25.85–74.24 GeV: all three ≈ equal (axes identical there; interp differs slightly).
  Strict (same metric, < 25.85 GeV): coarse χ²/ndf 1.3–3.4, |r−1| 4–7 %; fine cell-wise 0–0.4 (by construction); fine+interp 0.7–1.1, 0.7–1.6 %.
- Reading: in the split test every procedure is consistent with 1 within the half-sample statistics (χ²/ndf ≲ 1.5); the coarse
  within-cell bias (strict: 4–7 %) is below the split-test resolution (7–15 % per bin) — the coarse procedure shows χ²/ndf 1.1–1.5 vs
  fine 0.6–1.0 in 5 of 6 classes, i.e. the fine axis does not cost visible closure and removes a bias that the strict test sees.

### 2026-11-14 3-vs-9 η^pair ΔR comparison + pp-layout closure plot sets (user request, session "pbpb efficiencies plot")
- FillPbPbMCTrigEffClosure.cxx: + signal mass view h_closure_signal_minv_{den,fired,num_k,A_k,B_k} on (pT_bins_150 × ParamsSet::SignalMinvRecoEffcyBins(),
  the pp mass axis), same nodes/weights. Refilled 6 ctr × {nocorr, nocorr_9eta}: 12/12 rc 0; the 28 pre-existing histograms per file
  BIT-IDENTICAL to the backup (max rel diff 0; backup `<overlay>/mc_trig_eff/closure/backup_pre_minv_20261114/`), 14 new each.
- NEW plot_pbpb_dr_fit_compr_3_vs_9_paireta.cxx (ctr_bin, step): applied ε_ΔR (interp tier through DrCorrectionEvaluator = what the
  closure "full" series applies) 3 |η^pair| vs 9 η^pair, measured points of both, ratio 3/9; every pair-pT cell (no hybrid split in
  Pb+Pb). Steps 3 AND 4 (Step 4 is applied in Pb+Pb, D10). 96 PNGs → `pbpb24_full_ctr<lo>_<hi>/step{3,4}_dr_fit/compr_3_vs_9_paireta_bin/`.
  9-η Step 3, 0–5 %: 31 cells interpolated, 35 on the measured-bin fallback, 6 no correction (evaluator census).
- NEW plot_pbpb_mc_trig_eff_closure_views.cxx (ctr_bin): series "full" (nominal D10); per ctr `closure/{3_paireta_bin,9_paireta_bin,
  compr_3_vs_9_paireta_bin}/` × {closure_pair_pt_<all_opposite_sign|single_b_signal_cuts>[ _below_74GeV].png (9 η^pair panels),
  eta_mass_views/closure_pair_eta_<sel>.png, eta_mass_views/closure_minv_single_b_signal_cuts.png (panels: 9–150 + 8 coarse pT)}
  + compr_3_vs_9_paireta_bin/closure_values.txt: 126 PNGs, rc 0. 74.24 = pair_pt_coarse_bins edge (the pp hybrid split), guarded.
  Check: 0–5 % all-OS inclusive 1.0004 (3 |η|) / 1.0017 (9 η) = R6. The older `closure/union_closure_*.png` (nominal vs first version) kept.
- OBSERVATION (for the user, not changed): the interp tier's flat value above ΔR = 1 is the LAST knot (0.95–1.0 bin) and is often many
  σ off the 0.5–1 plateau, e.g. 30–50 % Step 4 pT cell 7 |η|<1: f(1) = 0.29 vs plateau 1.00 ± 0.04; 30–50 % Step 3 pT cell 1 |η|<1:
  0.76 vs 1.005 ± 0.018; 0–5 % Step 3 pT cell 2 1<|η|<2: 0.69 vs 0.94 ± 0.05; several high-pT forward cells f(1) = 0. All-OS pairs
  above ΔR = 1 (≈ 45 % at 0–5 %) take that value (scratch f1.C).
- /review-plot it.1 (opus reviewer): plots faithful, numbers verified (C 1.0004/1.0017, raw ε 0.924, refill bit-identical); verdict FAIL on
  PHYSICS (D10 procedure, not the plots): the interp ε_ΔR copies spikes far beyond their error bars, and f(1) = last knot biases cells, e.g.
  30–50 % 9–12.79 GeV all-OS 3 |η| |η|<1 bins C = 1.028–1.029 ("nodr" 0.994–1.003); 9 η 2.0–2.2: 1.46 (30–50 %), 1.39 (0–5 %); suspects
  underestimated errors of weighted 0.05-wide bins. → USER DECISION (D10 owner). WARNING: p ≤ 0 occurs in "full" (5–10 %, 9 η,
  105.5–125.8 GeV, −1.5<η<−1.0: num_full < 0) — the filler counts p > 1 only. Fixed in the plots: bins with MC pairs but corrected ≤ 0 are
  drawn as open ▽ at the ratio-pad bottom and counted in the header; ΔR-figure panel titles %.4g; nice ratio-pad limits. All 222 PNGs
  regenerated (rc 0). Filler p ≤ 0 counter NOT added (needs a refill; with the D10 decision).

### 2026-11-14 D13 step 1 — enhancement-form ΔR fits, Steps 3 + 4 (session "pbpb dR fit"; git worktree branch `pbpb_dr_fit_enh`)
- Code (worktree `/usatlas/u/yuhanguo/workarea/dimuon_codes_wt_drfit`, NOT yet merged): NEW `plotting_codes/trig_effcy/mc_based/
  dr_correction_coarse_dr.h` (single source of the coarse far-ΔR edges: Step 3 fine 0.05 below 0.4 then {0.4,0.6,0.8,1.0}; Step 4
  fine below 0.3 then {0.3,0.5,0.7,1.0}; num/denom/errA/errB/covP/covQ summed before the ratio, conditional errors, bin-centre x);
  `fit_dr_corrections.cxx` methods `expo_enh` / `polyu_enh` / `polyu_enh_rp05` (overlay FULL + nocorr modes only, throw elsewhere;
  A = f(0) − C ≥ 0; expo_enh R_e ∈ [0.05, 0.3], p ∈ [1, 8]; polyu R_p fixed 0.3 / 0.5; multi-start seeds, lowest-χ² valid → final
  fit; `physical` screen over [0, 1]; per-cell R_max override table `kEnhRmaxOverride`, EMPTY); `plot_dr_correction_fits.cxx`
  equations + draws the coarse points that were fitted. Existing methods / products untouched.
- Runs: 144 fits (6 ctr × Steps 3/4 × 3 methods × OS/SS × nocorr/nocorr_9eta), nfail 0; products
  `dr_correction_fits_hijing_overlay_pbpb24_full_ctr<c>_step<s>_<method>_<sign>_<mode>.root`; plots
  `plots/pbpb_trigger_efficiency/mc_based/pbpb24_full_ctr<c>/step<s>_dr_fit/{3,9}_paireta_bin/<method>/`.
- Comparison (scratch cmp_enh.C; OS; each stored function scored, no refit, on the FINE 0.05 points and on the coarse points; all
  8 pair-pT bins) — MEDIAN per-cell χ²/ndf, fine | coarse; n(p < 0.01)/n on coarse:
  Step 3, 3 |η|: pp-shape expo fine 2.4–4.1, coarse 3.6–6.0, 11–17/19–22 bad; expo_enh fine 1.3–2.2, coarse 1.1–1.8, 2–6/21;
  polyu_enh fine 1.2–1.9, coarse 1.1–1.6, 2–5/21; polyu_enh_rp05 coarse 1.0–1.7, 2–4/21.
  Step 3, 9 η: expo coarse 3.3–5.3, 37–45/56–65 bad; expo_enh coarse 1.3–1.7, 14–20/56–65; polyu_enh 1.2–1.6, 7–19/56–65; rp05 1.1–1.4, 7–19.
  Step 4, 3 |η| (old expo is UNrestricted there): expo coarse 1.3–1.8; expo_enh 0.8–1.4; polyu_enh 0.8–1.5; rp05 0.9–1.4.
  Step 4, 9 η: polyu_enh coarse 1.0–1.2, 6–12/56–65 bad; expo_enh 1.2–1.5, 9–15.
  fit_ok = 0: expo_enh 0–2 cells (3 |η|) / 3–9 (9 η) per ctr — all with A railed at 0 where R_e, p are UNDETERMINED (degenerate →
  MINUIT invalid); polyu_enh 0 (3 |η|) / 0–2 (9 η).
- Fine-bin χ² MEANS are dominated by a few far-ΔR 0.05 bins with ratio ≈ 0.01–0.05 and tiny errors (e.g. 0.012 ± 0.007 at 0.825;
  50–80 %, pt5 η2) = high-weight pairs that did not fire (pT-hat-slice weights): the conditional error underestimates such bins →
  exactly the far-ΔR fluctuation the coarse points remove (the coarse mean χ² is 1.5–4 instead of 3–118).

### 2026-11-14 final reviews + one-click driver (session "hijing overlay efficiencies"; Autonomy Contract Done met)
- Plot review (log `.claude/logs/review-plot-20261113-203958-pbpb-overlay-eff-plots.md`), rounds 2–5. Fixes:
  - interp ΔR fits: one `rp_eff` (overlay FULL interp nocorr = 1.0, D10) in knots, fit report and provenance "Rp="; the plotter's
    equation and read-back take R_p from the provenance (commit 2262a3c). All interp fits refit (numerically identical) + replotted,
    6 ctr × Step 3/4 × nocorr/nocorr_9eta × OS/SS; read-back: 0 PERSISTENCE/flatness flags in 24 files; canvas C = report = read-back
    (e.g. Step 3 0–5 % inclusive OS C = 0.9670).
  - vs-centrality closure: "50-80%*" + corner footnote "* MC: b < 12 fm only (≈ 50-65%)" (D3).
  - reco-eff split closure: off-scale arrows; comparison legend in its own band above the panels.
- Pipeline review of `pipelines/run_pbpb_overlay_mc_efficiencies.sh`, 3 rounds → PASS (round 3). Per-step log grep (exceptions,
  aborts, ROOT Error(), SKIPPED), product freshness vs a start marker, pinned sub-driver knobs + refused leaking env vars, flock +
  provenance.txt, all selected-stage macros compiled up front and a FATAL check for any library rebuilt mid-run, validated ctr tag,
  rw target via PbPbRwCombinedFile. Functional test FULL STAGES="closure recoeff" CTR_BINS=0: clean (logs
  `pipelines/logs_pbpb_overlay_eff/20261114_005112_overlay24/`). Commits f2806c1 (driver), 392f6d6 (q·η spectrum switch).
- Coordination: session "pbpb dR fit" (D13) held its edits of fit_dr_corrections / plot_dr_correction_fits until this session's
  rerun finished (all-clear given 2026-11-14 ~00:40); it develops new methods in a worktree, new product names only.

### 2026-11-14 D13 step 2 — code review (4 it., APPROVED), final products, merged (feda829) (session "pbpb dR fit")
- /review-analysis-code (log `.claude/logs/review-analysis-code-20261114-005820-pbpb-dr-enh-fits.md`): it.1 expo_enh A = 0 degeneracy
  (R_e, p undetermined → invalid fit, C error ×100 too small) → A = 0 cells refitted as FLAT C (A = 0, R_e, p fixed; also after the
  final fit, lower-limit test only); baseline-C issue → root cause CONFIRMED: in ctr5_10 S3 9η cell pt4_eta2 the far-ΔR 0.05 bins have
  Kish N_eff = D²/σ_D² = 1.0–4.3 (the 0.825 bin with ratio 0.013 is ONE pair) → the conditional error is meaningless there; REPORTED
  per fit ("SUSPECT baseline: |C−1| > 0.2 and > 3σ"), NOT screened — the remedy (point-level N_eff rule) is a USER decision.
  it.2/3: flat-C annotation "A = 0 (C only)", fixed parameters not printed as "± 0" (D13 methods only), Form-buffer hygiene. it.4 PASS.
- Final products (rerun after the fixes; 144 fits + 72 plot sets, nfail 0): expo_enh FAILED 0/48 reports (283 flat-C cells over all
  expo_enh files); polyu_enh/rp05 FAILED 5 cells (sparse 9-η, 4 same-sign). Merged via worktree branch `pbpb_dr_fit_enh` (3c3ff1f,
  merge feda829); merged build reproduces the fit (Σ χ²/ndf ctr0_5 S3 polyu_enh OS identical, 39.3491409702). Worktree removed.

### 2026-11-16 D15 step 1 — code + file moves (session "hijing dR fitting forms compr")
- fit_dr_corrections.cxx: polyu_enh removed (IsEnhMethod = expo_enh | polyu_enh_rp05); overlay FULL throws on any other method
  (expo, polyu_fixedRp, interp); interp_full_range (D10) removed. dr_correction_sample_cfg.h: DrCorrBaselineScreenOff(key) +
  DrCorrFitOnly(key) (= overlay FULL), DrCorrStepDir / DrCorrFitDir (single source of the step plot-dir names; Pb+Pb-conditions keys
  get the D15 names, pp unchanged; shell twin `step_fit_dir` in run_dr_correction_fits.sh). dr_correction_apply.h
  (DrCorrectionEvaluator): fit-only → no C/plateau screen, interp throws, rejected cell → ε_ΔR = 1 (counted n_cells_fit_only_unity,
  printed per cell). plot_dr_correction_fits.cxx: no SS/OS ratio canvases for Pb+Pb (`draw_sign_ratio`), the evaluator's C screen now
  also marks enh-form cells "fit rejected" (before: drawn as accepted although C < 0.5). FillPbPbMCTrigEffClosure.cxx: series nodr +
  s3expoenh_s4expoenh / s3expoenh_s4rp05 / s3rp05_s4rp05 (TNamed form_combos + combo_<key>), nocorr only, p ≤ 0 counter, product
  `_union_formcmp_nocorr`. plot_pbpb_mc_trig_eff_closure_views.cxx → `closure/form_comparison/` (pT < 74.24 GeV, η^pair and m views in
  9–74.24 + 6 coarse cells). plot_pbpb_mc_trig_eff_closure.cxx rewritten: inclusive (9–74.24 GeV) closure vs centrality, 3 combos,
  all-OS | signal. plot_pbpb_dr_fit_compr_3_vs_9_paireta.cxx: method argument (expo_enh | rp05), `<method>/` subdir. Driver: FULL drfit
  = enh forms Steps 3 + 4 both modes; TEST legacy unchanged.
- Files (moved, nothing deleted; the user's deletion command was declined by the permission prompt): retired plot dirs/PNGs (expo,
  polyu_fixedRp, interp, polyu_enh method dirs; ratio/ + *_ratio.png; interp compr PNGs; closure/; closure_vs_centrality/) →
  `plots/pbpb_trigger_efficiency/backup_retired_20261116/`; products → `<overlay FULL>/mc_trig_eff/dr_correction/backup_removed_forms_20261116/`
  (4 methods × steps × signs × modes × 6 ctr) and `.../closure/backup_retired_D10_20261116/` (12 `_union_nocorr*` files). Live dirs renamed.
- Compiled clean (ACLiC): fit_dr_corrections, plot_dr_correction_fits, plot_pbpb_dr_fit_compr_3_vs_9_paireta, plot_mc_trig_eff,
  plot_pbpb_mu4_mc_vs_data, FillPbPbMCTrigEffClosure, FillMCTrigEffClosure (pp), plot_dr_fit_compr_3_vs_9_paireta (pp).
- RUNNING: `STAGES="drfit closure" run_pbpb_overlay_mc_efficiencies.sh` (FULL, 6 ctr).

### 2026-11-16 centrality-shape comparison plots (session "centrality shape comparison"; nothing refitted)
- Macros: `plotting_codes/trig_effcy/pbpb_mu4/plot_pbpb_mu4_centrality_shapes.cxx("mc"|"data23".."data26")`,
  `plotting_codes/trig_effcy/mc_based/plot_pbpb_dr_fit_centrality_shapes.cxx(step 3|4, "expo_enh"|"polyu_enh_rp05")`.
- Outputs `plots/pbpb_trigger_efficiency/mc_based/pbpb24_full_centrality_dependence/`: step1_single_mu4/<sample>/ (12 PNGs × 5 samples; MOVED 2026-11-26 (user) → `mu4_fine_q_eta/centrality_dependence/<sample>/`),
  step3_cross_term_dr_fit/<form>/ and step4_single_mu4_dr_fit/<form>/ (8 PNGs each, all 3 |η^pair| cells). Per subplot: the 6 classes' fits AS
  APPLIED (Step 1 AppliedFit; ΔR DrCorrectionEvaluator::Eval, ε_ΔR = 1 dotted without accepted fit, rejected stored fits dashed), measured points of
  0–5 / 10–20 / 50–80 %, ratio pad to 10–20 %; R_max / R_p from the fit provenance. Census per (step, form): rejected stored fits 5 / 4 / 8 / 7 (S3 expo,
  S3 rp05, S4 expo, S4 rp05) = R10; (class, cell) without accepted fit 58 / 57 / 52 / 51 of 144 (incl. empty high-pT cells).
- /review-plot APPROVED at it.4 (log `.claude/logs/review-plot-20261116-174622-pbpb-eff-centrality-shapes.md`; it.1–3 fixes: dashed rendering,
  unfitted classes + ratio with rejected reference, form constants, significance points, text/error-bar headroom).
- Observation: Step 1 — the centrality dependence is NOT a pure normalization: ratio to 10–20 % ≈ 0.6–0.9 (0–5 %) and 1.1–1.4 (30–80 %) at
  4–5 GeV, converging to ≈ 0.9–1.1 on the plateau (> 7–8 GeV), in data and MC alike (the turn-on moves with centrality, not only the plateau);
  high-pT differences are mostly within the points' errors. ΔR — the small-ΔR enhancement amplitude varies with centrality (largest 0–5 %), plateau
  levels differ by a few % between classes.

### 2026-11-23 D18 — systematic dR-fit cells (session "D15/D16 resume"; user request; code review APPROVED it.2)
- Code: dr_correction_sample_cfg.h (modes nocorr_2eta / nocorr_2eta_ptint; merged centrality units via DrCorrPbPbCtrGroupDefs +
  GetDrCorrSampleCtrUnit, units 6 = 0-10, 7 = 20-80, 8 = 0-80 %; D18 rule DrCorrD18PtRules by coarse pT-bin index; DrCorrD18CellText;
  DrCorrD18PlotBase; TEST plot leaf pbpb<yy>_test), dr_correction_cell_groups.h (mode-aware fold, MakeDrPtGroups), fit_dr_corrections.cxx
  (FULL <-> D18 modes only; FULL no longer reads the plateau file — map re-measured, reported only; merged-unit staleness throw),
  merge_pbpb_dr_ctr_hists.cxx (NEW: summed member Step-3/4 hists, TNamed tokens must agree), dr_correction_apply.h (DrCorrFitOnlyCellAccepted
  shared acceptance, cross-checked in DrCorrectionEvaluator; PbPbDrCorrD18Evaluator), FillPbPbMCTrigEffClosure.cxx (D18 cells, output
  _union_formcmp_nocorr_2eta), plot_pbpb_dr_fits_d18.cxx (NEW), closure plotters (input + cell text), driver (FULL drfit rewritten: Stage 1
  plot_mc_trig_eff per class, merges, fits, D18 plots; TEST branch legacy). pp unchanged (reviewer-verified callers).
- Runs: final pipelines/logs_pbpb_overlay_eff/20261123_122445_overlay24 (STAGES="drfit closure"), results R11. Review log
  .claude/logs/review-analysis-code-20261123-115615-pbpb-dr-d18-cells.md. Plot gotcha: Clone() of a read-back TF1 re-streams its TFormula
  and fails ("number of parameters computed (5) != stored (4)") -> draw f->Eval into a TGraph.
- Not done: user rm of plots/pbpb_trigger_efficiency/TO_DELETE_9_pair_eta_bin_20261123/ (331 MB; agent rm blocked); stale (3-|eta|, D16)
  pbpb24_full_centrality_dependence/step{3,4}_* plots and old FULL _nocorr fit ROOT files left in place; plot_pbpb_dr_fit_compr_3_vs_9_paireta.cxx
  orphaned (no caller).

### 2026-11-24 D21 — temporary nominal = no ΔR correction > 52.23 GeV; closure figures simplified (session "D18 resume"; user request)
- Code: dr_correction_sample_cfg.h (kDrCorrD20NominalOption = 'B', DrCorrD20OptionPtMin derived from the rule, DrCorrD20CellText without
  A/B wording), plot_pbpb_mc_trig_eff_closure_views.cxx (series: no trigger / ΔR-corrected with the fits / no ΔR correction; η^pair and
  m views in the 8 coarse pair-pT panels only; closure_values.txt per coarse pair-pT bin with a series legend),
  plot_pbpb_mc_trig_eff_closure.cxx (series: no ΔR correction / exp. fits / poly. fits; option-B series dropped), plot_pbpb_dr_fits_d18.cxx
  (option-dependent cells: "nominal (temporary): ε_ΔR = 1; fit shown for comparison"; fit_acceptance.txt "NOMINAL none (D21,
  temporary); fit available"). Closure ROOT files unchanged (no refill). Plots regenerated.

### 2026-11-24 D20 — cells per (pT, |η|), options A/B, neighbour-mean backup, SS joint rejection (session "D18 resume"; user request)
- Code: dr_correction_sample_cfg.h (DrCorrD20CellRules replaces DrCorrD18PtRules; DrCorrD20Rule / CellCorrected / CtrUnit / PerClassCell /
  UnitsForPtBin / AllUnits / CellText), dr_correction_apply.h (PbPbDrCorrD20Evaluator replaces PbPbDrCorrD18Evaluator; PbPbDrCorrSSD20Evaluator),
  FillPbPbMCTrigEffClosure.cxx (series nodr / optA_expo / optB_expo / optA_rp05, `_union_d20_nocorr_2eta`, census TNamed + S3/S4
  inconsistency count), plot_pbpb_dr_fits_d18.cxx (applied status per cell from the evaluator, magenta dashed backup, "ss_applied" set),
  plot_pbpb_mc_trig_eff_closure{,_views}.cxx (opposite_sign/closure/, full pT range, 3 pT ranges vs centrality), driver. Unit test scratch
  ev_test.C nfail = 0. /review-analysis-code APPROVED it.1.
- Files: D18 form-comparison closure plots (6 classes) + old closure_vs_centrality PNG → mc_based/backup_retired_20261124_d18_form_comparison_closure/.
- Run: pipelines/logs_pbpb_overlay_eff/20261124_011950_overlay24 (STAGES="drfit closure"), results R12. Docs: pythia_fullsim_overlay.md, muon_wp_registry.md.

### 2026-11-23 D17 — fine low-pT pair-pT axis adopted for the Pb+Pb pair reco eff (session "pbpb reco eff fine pT"; user request + "redo closure too")
- Code: `pair_reco_eff_sample_cfg.h` (key "overlay" → `pair_pt_reco_effcy_bins`; coarse opt-in `PAIR_RECO_EFF_OVERLAY_PTCOARSE=1` → `_ptcoarse`,
  throws for other values / keys; retired `PAIR_RECO_EFF_OVERLAY_PTFINE` throws); overlay closure filler/plotter default `ptfine = true`
  (unsuffixed, top-level `closure/`; legacy coarse-pT η/m study opt-in → `_ptcoarse`, `closure/pt_coarse/`; views/D_k on coarse
  EV::PtEdges as pp; guard S.pt_edges == PtEdgesRecoEffcy); `plot_overlay_fullsim_pair_reco_eff_pt_binning_compr.cxx` coarse side via
  PTCOARSE (output path unchanged); driver comment + env refusal; comments in the pp24 builder / migration filler. /review-analysis-code
  APPROVED it.2 (`.claude/logs/review-analysis-code-20261123-013027-pbpb-reco-eff-fine-pt.md`; it.1 = doc gaps: Physics Procedure §2/§3e/§4
  + `docs/pythia_fullsim_overlay.md`, fixed).
- Files: existing coarse products renamed → `*_ptcoarse.root` (migration, reco-binned, closure; keeps the comparison macro reproducible).
  Scratch test ctr 0 bit-identical to the 2026-11-12 `_ptfine` products. Production: driver `STAGES=recoeff` all 6 ctr, log
  `pipelines/logs_pbpb_overlay_eff/20261123_013605_overlay24` (first start 013015 stopped: header edited mid-run), all steps ok.
  New unsuffixed products == old `_ptfine` products: migration / reco-binned max rel diff ≤ 5.6e-16, closure split / strict ≤ 6.0e-14
  (6 ctr). NTuple inputs unchanged since 2026-11-12. 318 PNGs rewritten under `plots/reco_eff_pair/tight/ctr*/`; truth-binned stays
  coarse (as pp); pt_binning_comparison untouched (user).
- LEFT FOR THE USER (deletion denied by the permission system): stale duplicates `reco_eff/*_ptfine.root` (12), `reco_eff/closure/*_ptfine.root`
  (12), plots `ctr*/reco_binned/closure/pt_fine_interp/` (204 PNGs) — superseded by the unsuffixed / top-level ones.
- /review-plot APPROVED it.4 (`.claude/logs/review-plot-20261123-015731-pbpb-reco-eff-fine-pt.md`). Closure plotter
  (`plot_overlay_fullsim_reco_eff_split_closure.cxx`) amended for the Pb+Pb half-sample statistics: ratio ranges = data-driven, clamped to
  [0.5, 1.5] (`CappedRatioRange`; pp fixed 0.8–1.2 / 0.85–1.15 hid most points), procedures legend in a band pad, comparison panel labels
  above the frame, panel-0 log headroom, reweighted/not-reweighted line drawn only over non-empty bins; `ParamsSet.h` comment lists the FULL
  overlay as a consumer of pair_pt_reco_effcy_bins. Closure PNGs regenerated (inputs unchanged).
  Split closure, nominal fine+interp, ptfine_in_eta view, χ²/n vs 1 (reviewer recomputation, bootstrap σ): 0–5 % 117.8/133, 5–10 %
  104.7/132, 10–20 % 158.6/132, 20–30 % 157.5/130, 30–50 % 125.5/133, 50–80 % 109.1/133 (rw prior within ±2); procedure ranking
  coarse > fine+interp > fine cell-wise (0–5 %: 168.7 / 117.8 / 94.6). The excess in 10–20 / 20–30 % comes from single low-side sparse
  high-pT cells with truth but no reco (bootstrap RMS non-Gaussian there), not a trend. Inclusive ε^reco: 0–5 % 0.365149, 5–10 % 0.389827,
  50–80 % 0.455785.

- **2026-12-02 (session "vtxz weight eff impact") D26 — event-geometry weights + occupancy centrality in EVERY FULL-overlay efficiency
  consumer (user: "propagate the updated weight with z-vertex weight and nTrk HITight weight to all MC trigger and reconstruction
  efficiency plots, including mu4 efficiencies and dR fit for trigger, and all closure plots").**
  - Code: NEW `MuonObjectsParamsAndHelpers/OverlayEventGeometryRDF.h` — `ApplyPair` (Redefine `weight` := weight × Factor(m1 event
    fields, ntrk_HItight), `avg_centrality` := OccupancyCentrality(ntrk_HItight)) / `ApplySingle` (`ev_weight`, `ev_centrality`), both
    after `RequireOn()` + `CheckNtpFile` (farm record + config set); study variant only as an explicit argument (D17 products, `_evgeo_<v>`).
    Provenance stamp TNamed `overlay_event_geometry_weight` = weights tag (frozen20261125_sumkde); `RequireStamp` rejects missing/other/empty
    tag, D17 study files (`overlay_evgeo_study`) and OVERLAY_EVGEO_WEIGHT=off. Wired: RDFBasedHistFillingPythiaFullsimOverlay (FULL: the 4
    root nodes; stamp in WriteOutputExtra), FillMCTrigEffHists (Steps 1–4, kn split, sanity; Step 1 `w = ev_weight`, cut on ev_centrality;
    stamp; checks the singles fit file at both LoadFits sites), FitMCSinglesEffcy (check input, stamp fit), fit_dr_corrections (overlay_full:
    check hists, stamp fits), FillPbPbMCTrigEffClosure (ApplyPair; checks singles fit / Step-3 / every dR fit file; stamp), bin-migration
    filler + split-closure filler (ApplyPair when `S.evgeo_weighted` = FULL), reco-eff builders (check input, stamp output),
    plot_single_muon_reco_effcy ("overlay"), QA plot_overlay_full_qa_efficiencies / _mu4_centrality_vs_run2 (ApplySingle). Centrality
    provenance/labels via `PairRecoEffSample::ctr_kind` = "Occupancy centrality" (FULL) / "FCal centrality" (TEST) in every writer + checker;
    closure x title "Occupancy centrality class". TEST samples, pp, data untouched. merge_pbpb_dr_ctr_hists carries the stamp (equality check).
  - /review-analysis-code APPROVED it.3 (`.claude/logs/review-analysis-code-20261202-200528-d26-evgeo-wiring.md`; it.1: study env leak,
    closure label, missing stamps; it.2: closure did not check its inputs' stamps + 3 INFO, all fixed). Unit checks: ApplyPair Σw (OS,
    occupancy 0–5 %) 7.62932651 = manual loop, count 419242 = manual; ApplySingle Σ = manual; negative tests (pre-D26 backup, study file,
    off) all throw.
  - Rerun: RDF overlay hist refill (old → `backup/..._cfgset_b0to12.root_bak_20261202_pre_evgeo`), driver all stages (logs
    `pipelines/logs_pbpb_overlay_eff/20261202_201858_overlay24`, exit 0), then STAGES="closure recoeff" after the it.2 amendments
    (`20261202_211521_overlay24`, exit 0). Outside the driver: plot_single_muon_reco_effcy("overlay",...,Tight) 24 PNG;
    plot_overlay_full_qa_efficiencies Tight 34 + Medium 34 PNG (medium_wp/ first production outside _devtest_eff);
    plot_overlay_full_qa_mu4_centrality_vs_run2 1 PNG; plot_pbpb_mu4_mc_vs_data (6 classes); plot_pbpb_dr_fit_centrality_shapes (steps 3/4 ×
    expo_enh/polyu_enh_rp05); fit_pbpb_mu4_forms("overlay","",true, mc_input = mc_trig_eff/hists/mc_trig_eff_hists_hijing_overlay_pbpb24_full%s.root)
    (528 units/form, 0 not converged, 648 PNG); plot_pbpb_mu4_centrality_shapes("mc") 12 PNG. 1824 PNGs regenerated in total. All 121+12
    fresh ROOT products stamped except the 6 `dr_correction_plateaus_*` tables (plot_mc_trig_eff; NOT read for the overlay FULL — D18
    re-measures the plateaus from the stamped hist file).
  - Values: reco-binned Tight inclusive ε^reco 0–5 % 0.359647 ± 0.00303 (pre-D26 0.365149), 5–10 % 0.384290 (0.389827), 10–20 % 0.411208,
    20–30 % 0.441124, 30–50 % 0.453343, 50–80 % 0.460075 (0.455785): central classes −1.5 %, peripheral +0.9 % — the occupancy-matched
    classes move the most central MC class to higher N_trk; monotone in centrality. Trigger closure 0–5 %, 9–12.79 GeV, all OS inclusive:
    no ΔR corr 0.9992 ± 0.0043, nominal fits 1.0027 ± 0.0043; signal 0.9869 ± 0.0083 / 0.9936 ± 0.0084.
  - NOT rerun (by design): the D17 study variants (`_evgeo_*`, plots `event_geometry/vtxz_weight_eff_impact/`), pt_binning_comparison
    (user 2026-11-23: untouched; its `_ptcoarse` inputs are pre-D26 and its CheckProduct now refuses them), TEST-sample products, crossx/R_AA
    (negative constraint).

- **2026-12-03 (session "pbpb dR fits") D27 — no rise of ε_ΔR below the first fitted point** (user request; plan in Latest Stage).
  Worktree `dimuon_codes_wt_d27` / branch `pbpb_dr_lowdr_cap` (session "pp24 dR plateau reach" was editing + compiling fit_dr_corrections.cxx
  in the main checkout). Code: fit_dr_corrections.cxx `CapBelowFirstPoint` (after ParAtLimit) — applied to every enhancement-form cell after
  the fit, before Write; capped formula `TMath::Min(F(x),(F(x1))+1e30*(x>=x1))` (F(x1) = formula with the token x → literal x1, regex `\bx\b`),
  same parameters / errors / raw limits / χ² / NDF, self-checks (identical ≥ x1, ≤ f(x1) below, same free-parameter count); map
  `h_stepN_lowdr_cap_x1`; "# D27" list in fit_report_*.txt; provenance clause. Plotters: plot_pbpb_dr_fits_d18.cxx (header equation clause
  "ΔR < ΔR_1 (first point): min[f(ΔR), f(ΔR_1)]" + per-cell "capped below ΔR_1 = x"; throws without the map), plot_pbpb_dr_fit_centrality_shapes.cxx
  (same clause). /review-analysis-code APPROVED it.1 (`.claude/logs/review-analysis-code-20261203-030843-pbpb-dr-lowdr-cap.md`; 5 INFO).
  Test first on SS 0–80 % S3 rp05 (7 capped). Rerun: driver STAGES="drfit closure" from the worktree (log
  `pipelines/logs_pbpb_overlay_eff/20261203_030905_overlay24` (run from the worktree; closure re-verified on the merged code: 20261203_040149_overlay24), exit 0) + plot_pbpb_dr_fit_centrality_shapes
  (3/4 × both forms, rc 0); 557 PNGs. Pre-change fit files / closure texts kept in the session scratchpad for the comparison (R14).
- **2026-12-07 (session "nTrk full-range weight") D29 — trigger chain on the full-range N_trk weight** (user request; plan in Latest Stage).
  Code: OverlayEventGeometryWeight.h `kTrigTag = "frozen20261125_sumkde_full"`, weights file domain (TNamed `ntrk_weight_domain`, absent = c050)
  → `w_ntrk_hitight_<domain>`, threshold 0 for "full", unknown domain throws; driver: per-stage tag (EVGEO_TAG_TRIG resolved from the header
  into provenance.txt, exported for trig/drfit/closure, unset for recoeff), inherited OVERLAY_EVGEO_WEIGHT and OVERLAY_EVGEO_STUDY refused,
  recoeff records the rw target's mtime + count of newer ΔR-fit files (warning, not fatal); plot_overlay_full_qa_efficiencies.C `which` =
  "mu4" | "reco" REQUIRED (mu4 requires kTrigTag, reco kDefaultTag); plot_overlay_full_qa_mu4_centrality_vs_run2.C requires kTrigTag.
  Pre-D29 trigger products backed up: `<overlay FULL>/mc_trig_eff/backup_pre_d29_20261207/{closure,dr_correction,hists,singles_fits}` (162 files).
  Rerun: driver STAGES="trig drfit closure" (log `pipelines/logs_pbpb_overlay_eff/20261207_182028_overlay24`, exit 0; stamps =
  frozen20261125_sumkde_full); out of driver: plot_pbpb_mu4_mc_vs_data (6 × 12 PNG), plot_pbpb_dr_fit_centrality_shapes (3/4 × expo_enh /
  polyu_enh_rp05, 32 PNG), plot_pbpb_mu4_centrality_shapes("mc") 12 PNG, fit_pbpb_mu4_forms("overlay", plots) (first pass killed externally
  mid-write of fermi_invpt2_shift_pow — no error in the log, rc 15; the 4 unfinished forms rerun one per process; 528 units/form, not fitted/not converged: nominal fermi_expu_wmin0p2_lmax15 0, fermi_invpt2 1, fermi_linlog 1, fermi_invpt3 4, fermi_invpt2_shift_pow 36 = status −99 by design (7 points < npar + 1, q·η ∈ [−2.4, −2.1], 6 per class), 648 PNG), QA mu4 Tight 16 + Medium 16
  PNG + mu4-vs-Run 2 1 PNG (OVERLAY_EVGEO_WEIGHT = kTrigTag). NOT rerun: recoeff, reco QA, isotonic MC closure, D17 `_evgeo_*` study, crossx/R_AA.
  Plot review ESCALATED it.1 (`.claude/logs/review-plot-20261207-204402-d29-overlay-trig-replot.md`): header fix in plot_mc_trig_eff.cxx
  (Step-1 pT overlay headline wrapped onto 2 lines; charge had been clipped), measurement plots rerun for all 6 classes; two items → USER (R15).
  The plot_pbpb_dr_fit_centrality_shapes set was rerun but still reads the RETIRED 3-|η| `_os_nocorr` fits (2026-11-16) → its content is
  NOT D29 (pending D27 item 4).
  Results: R15.
## Results & Observations
### R17 — D31 barrel / endcap edge 1.05 (2026-12-10, session "pbpb dR fit"; log 20261210_020558_overlay24)
- Closure, signal region, D21 nominal (optB_nom), 9–74.24 GeV, old (edge 1.0) → new: 0–5 % 1.0019 → 1.0045 (±0.0037), 5–10 % 1.0047 → 1.0049,
  10–20 % 1.0005 → 1.0004, 20–30 % 1.0025 → 1.0026, 30–50 % 1.0024 → 1.0027, 50–80 % 1.0054 → 1.0083 (±0.0015). Per coarse pT bin moves ≤ 0.01
  except 50–80 % 25.85–36.74 GeV 1.033 → 1.004 (its barrel Step-4 fit is now accepted) and 0–5 % 9–12.79 GeV 0.994 → 1.003.
- Applied-source census changes (closure logs, option A nominal; F fit, M neighbour mean, 1 none, S3 S4):
  NEW rejections without backup: 0–5 % barrel 9–12.79 GeV Step 3 (points scatter 0.75–1.55 at 0.1–0.35; edge class → ε_ΔR = 1 in S3 only);
  30–50 % and 50–80 % endcap 12.79–18.18 GeV Step 3 (both rejected → no neighbour mean for 30–50 %, 50–80 % edge class).
  RESOLVED: barrel 52.23–74.24 GeV 0–80 % Step 4 (was rejected) now accepted; 50–80 % barrel 25.85–36.74 Step 4 now accepted.
  Unchanged: 30–50 % barrel 25.85–36.74 Step 3 neighbour-mean backup. S3/S4-inconsistent cells (one step corrected) per class 2–6 (was 1–3),
  incl. the form-systematic series. → USER (Scenario I/II-type decisions are the user's).
- fit_ok (converged) counts per file move by ≤ 2 cells; SS 0–80 % Step 4 one more converged cell.
### R16 — D30 Pb+Pb signal-region ΔR window + applied ε_ΔR (2026-12-09, session "pbpb dR plots")
- DATA ΔR window (Pb+Pb 23+24+25+26, HLT_mu4, Tight, 0–80 %, crossx signal_cuts; raw counts OS 44721 / 30454 / 89315 / 83082 per
  year = the crossx `_counts` h3d integrals EXACTLY; SS 42838 in total): one-sided 2.5σ upper quantile q, OS η^pair/centrality-
  integrated per coarse pair-pT bin: 0.586, 0.434, 0.325, 0.253, 0.195, 0.158, 0.115, 0.103 (crossx-weighted 0.592 … 0.114) — the
  same as pp (0.576 … 0.070, pp R6): kinematic. NO centrality dependence (OS 9–12.8 GeV: 0.588 / 0.588 / 0.587 / 0.582 / 0.581 /
  0.578 from 0–5 to 50–80 %; 12.8–18.2: 0.432–0.438), no η^pair dependence beyond statistics; SS ≈ 0.01 higher than OS in bins 1–4
  (0.596 vs 0.586, outside the order-statistic bands; pp showed +0.005) — negligible on the fit scale. → ONE line (OS integrated)
  in the applied figures, as pp. From 18 GeV up the signal never reaches ΔR > 0.33, i.e. only the enhancement region and the
  approach to C matter (the fits' far-ΔR points only act through C).
  Macro plot_pbpb_dr_signal_region_quantiles.cxx → plots/pbpb_trigger_efficiency/mc_based/signal_region_dr_window/ (11 PNG + table);
  product dimuon_data/pbpb_combined/dr_signal_region_quantiles_pbpb_23_24_25_26_single_mu4_tight.root.
- APPLIED ε_ΔR (plot_pbpb_dr_fit_applied.cxx → plots/pbpb_trigger_efficiency/mc_based/applied_dr_correction/, 32 PNG +
  provenance.txt): curves = PbPbPairTrigEffCrossxEvaluator::EvalOS / EvalSS (EvalSS factored out of Eval; Eval bit-identical,
  200k random pairs incl. stats counters). Reads the NOMINAL fit dir (D29 fits); every year's crossx output (12-03) is stamped
  `frozen_raa202612_dr_correction/` (pre-D29) → provenance.txt flags the crossx / R_AA as stale relative to the figures.
- **→ USER: the crossx evaluator's routing CHANGES on the D29 fits vs the frozen set (consequence of D29, not of D30; applies at
  the next crossx refill):** (a) 52.23–74.24 GeV barrel, all 6 classes: 0–80 % fit applied → now REJECTED (D16 GoF p < 1e-3 on
  the 0–80 % unit) → ε_ΔR = 1; (b) 25.85–36.74 barrel: 50–80 % now jointly rejected with NO accepted neighbour → ε_ΔR = 1 (was
  its own fit); 30–50 % mean(20–30, 50–80) → the 20–30 % fit alone; (c) 36.74–52.23 barrel: 20–80 % unit now jointly accepted (the
  R15 one-point-plateau Step-4 cell) → 20–30 / 30–50 / 50–80 % on it instead of the 10–20 % neighbour; (d) 12.79–18.18 endcap
  50–80 %: own fit (was 30–50 %); (e) SS: 9–12.8 GeV endcap now applied (S4 accepted), 12.8–18.2 GeV endcap no longer (S4
  rejected). Evaluator census on nominal: 7 (class, cell) with no backup → ε_ΔR = 1 (frozen: 0).
  USER 2026-12-09: do NOT refill the Pb+Pb crossx / R_AA yet — the Pb+Pb trigger efficiencies are not final; the frozen-vs-nominal
  mismatch stays until then (provenance.txt keeps flagging it).
### R15 — D29 trigger chain on the full-range N_trk weight (2026-12-07; log 20261207_182028_overlay24)
- Histograms: in every class inside 0–30 % every Step-1–4 histogram scales by exactly 1.1113 (= full/c050 weight ratio above N = 316) →
  efficiencies bit-identical; 30–50 %: ×1.1088, ε identical to 3 decimals; 50–80 %: weight sum ×0.14 (the c050 tag had w = 1 there),
  single-muon ε changes ≤ 0.01.
- Closure (ratio corrected/true; old = 20261203_040149_overlay24, new):

  | class | sample | nodr old→new | optA_nom old→new | optA_syst old→new | optB_nom old→new |
  |---|---|---|---|---|---|
  | 0–5 % | all_os | 0.9970→0.9970 | 1.00266→1.00270 | 1.00129→1.00132 | 1.00253→1.00254 |
  | 0–5 % | signal | 0.9903→0.9903 | 1.00195→1.00203 | 1.00041→1.00041 | 1.00187→1.00188 |
  | 5–10 % | all_os | 0.9950→0.9950 | 0.99921→0.99925 | 1.00167→1.00169 | 0.99907→0.99908 |
  | 5–10 % | signal | 0.9881→0.9881 | 1.00479→1.00489 | 0.99887→0.99886 | 1.00469→1.00470 |
  | 10–20 % | all_os | 0.9945→0.9945 | 0.99664→0.99670 | 1.00180→1.00182 | 0.99651→0.99652 |
  | 10–20 % | signal | 0.9888→0.9888 | 1.00058→1.00068 | 0.99820→0.99819 | 1.00049→1.00049 |
  | 20–30 % | all_os | 0.9940→0.9940 | 1.00024→1.00008 | 1.00207→1.00205 | 1.00009→0.99987 |
  | 20–30 % | signal | 0.9908→0.9908 | 1.00332→1.00264 | 1.00009→1.00004 | 1.00321→1.00243 |
  | 30–50 % | all_os | 0.9947→0.9947 | 0.99827→0.99810 | 1.00225→1.00223 | 0.99812→0.99791 |
  | 30–50 % | signal | 0.9906→0.9906 | 1.00316→1.00255 | 0.99857→0.99852 | 1.00305→1.00235 |
  | 50–80 % | all_os | 0.9955→0.9953 | 0.99815→1.00007 | 1.00111→0.99997 | 0.99800→0.99987 |
  | 50–80 % | signal | 0.9944→0.9951 | 1.00029→1.00556 | 1.00019→0.99908 | 1.00019→1.00534 |

  Raw ε and nodr move only in 50–80 % (own-class products); optA/optB move by ≤ 1e-3 in 0–50 % through the merged ΔR units
  (20–80 % / 0–80 %) whose 50–80 % content changed. Largest change: 50–80 % signal optA_nom +0.5 % (now 1.0056).
- → USER (plot review): Step-4 polyu_enh_rp05 20–80 % barrel 36.7–52.2 GeV cell (f_step4_pt5_eta1) was REJECTED before D29 (χ²/ndf 9.5,
  ε_ΔR = 1) and is ACCEPTED now (A 0.118, C 0.899, χ²/ndf 3.86) with the plateau set by the single ΔR = 0.4 point (0.905 ± 0.005; the
  ΔR 0.6/0.85 points 2.4–2.7σ above). Barrel closure in that bin optA_nom 1.030–1.037 for 20–30/30–50/50–80 % (overshoot pre-existing,
  proxy 1.064 → 1.037 for 30–50 %). Needs a rule (minimum precision / large-ΔR consistency for C, or reject) — user decision.
- Blast radius: crossx/R_AA (PbPbPairTrigEffCrossxEvaluator.h / RDFBasedHistFillingPbPb.cxx read these products in place, no stamp check)
  are NOT rerun — a later crossx rerun picks the D29 products up. The reco chain's Pb+Pb data rw target
  (pair_eta_smoothness_pbpb_combined_23_24_25_26_single_mu4.root, 2026-11-12) already predates 102 ΔR-fit files (D26/D27/D29) — part of
  the reco "additional update".

### R14 — D27 cap below the first fitted point (2026-12-03; fits + closure rerun, log 20261203_030905_overlay24)
- FITS: 48 fit files compared with the pre-D27 copies (scratch cmp_cap.C): 0 problems — parameters, errors, limits, fit_ok, GoF p,
  free-parameter count identical; f identical for ΔR ≥ ΔR_1; capped f ≤ f(ΔR_1) below. 426 capped cells in total: an enhancement form with
  A > 0 rises toward ΔR = 0 by construction, so the cap binds in essentially EVERY enhanced cell (code-review INFO 1); in most the change is
  small (smooth expo_enh: f'(0) = 0), the user's pathological cells change strongly: SS 0–80 % 25.85–36.74 endcap polyu S3 ε(0) 1.732 → 1.387,
  S4 1.660 → 1.257 (ΔR_1 = 0.057; the S4 fit itself overshoots its first point 1.165 ± 0.080 → the cap holds the FIT value at ΔR_1); SS expo
  S3 36.7–52.2 endcap 4.92 → f(0.025) = 1.76 (the R12 "5.9" curve). OS cells of the census (0–5 % S3 36.7–52.2 barrel 1.47 → 1.32 expo / 1.31 rp05;
  10–20 % S3 rp05 74.2–105.5 endcap 1.58 → 1.07 at ΔR_1 = 0.049) likewise flattened.
- CLOSURE (closure_values.txt, all OS + signal, inclusive η^pair): only the polyu nominal series moves by ≥ 0.001, only above 74.24 GeV:
  max inclusive change +0.0018 (5–10 % 105.5–150: 0.9990 → 1.0008 ± 0.0154), max per-η-cell 0.0038 (± 0.040); expo / no-dR / D21-B
  unchanged at 0.001. Physics: the minimum opening angle is ≈ 2m/pT, so pairs with m > 1.08 GeV populate ΔR < ΔR_1 = 0.025 only above
  pT^pair ≈ 86 GeV — the extrapolation region carries almost no MC pairs below that, so the cap is a protection for the DATA application
  (all-SS / low-mass / high-pT pairs) more than a closure change. Acceptance census unchanged (fits identical).
### R13 — D22/D23 rerun on the frozen 7.07 M-event NTP (2026-11-26; log pipelines/logs_pbpb_overlay_eff/20261126_115720_overlay24, all stages, exit 0)
- INPUT: OS pairs 3 477 499 (was 1 438 765 = ×2.42), mupt4 muons 11 719 661; 344 config groups = frozen record.
- NTP MODES (frozen record, all checked 344 groups == record): pair, mc_trig_pair, mc_trig_single_muon_mupt4, reco_seeded (OS 2 142 912,
  SS 645 281; was 884 503 OS) hadded by this session. single_muon + mupt4 single-muon are being RERUN by session "hijing reweight zvtx nTrk"
  (user instruction: + event-level ev_ntrk_HItight branch, add-only, same events/weights) — its mupt4 merge will replace the one used here
  (results unchanged by an added branch).
  DONE 2026-11-27 (cluster 2977, worktree HEAD + ev_ntrk_HItight only; old merges → backup/*.bak_20261127_001736.root): mupt4 merge verified
  identical to the one used here (entries 11 719 661, Σ ev_weight 141.837534, cfgset_counts 344 rows / 7 031 920) + the new branch;
  single_muon 10 871 804 muons, Σ ev_weight 115.218252, same frozen record.
- FIT ACCEPTANCE (OS, 60 units per step/form; A / f / G): S3 rp05 54/1/3, S3 expo 56/1/1, S4 rp05 54/1/3, S4 expo 54/1/3. Rejected:
  rp05 S3 12.8–18.2 barrel 10–20 % (→ backup ½(5–10 + 20–30)), 12.8–18.2 endcap 50–80 % and 18.2–25.8 barrel 50–80 % (edge class → NONE);
  expo S3 25.8–36.7 barrel 0–5 % (edge → NONE); S4 both forms 36.7–52.2 barrel unit 20–80 % (→ NONE); S4 rp05 12.8–18.2 barrel 10–20 %
  and 18.2–25.8 barrel 20–30 % (backups); S4 expo 18.2–25.8 barrel 20–30 %, 25.8–36.7 endcap 30–50 % (backups); 105.5–150 endcap 0–80 %
  fit_ok = 0 both (uncorrected by D20 anyway). vs R12 (2.95 M): expo had 0 cells with one step corrected and the other ε_ΔR = 1; now the
  GoF rule (p < 1e-3) rejects more cells as the statistical errors shrink.
- SIGNAL CLOSURE (inclusive η^pair; nodr / rp05 / expo): ≤ 36.7 GeV mostly 0.99–1.01 for both forms, EXCEPT expo 0–5 % 25.85–36.74
  0.953 (S3 rejected, S4 applied) and rp05 50–80 % 12.79–25.85 1.015–1.020 (S3 rejected, edge). 36.74–52.23: 0–20 % 1.004–1.010;
  20–30 % 1.038 / 1.037, 30–50 % 1.051 / 1.049, 50–80 % 1.062 / 1.060 (nodr 0.973–0.994) ← the 20–80 % barrel unit with S4 rejected (S3
  enhancement applied alone → p too small → over-correction). > 52.23 GeV (fits, option A): 0.925–1.019; D21 option B = nodr 0.91–0.97.
- INVESTIGATION (plot review C4, 2026-11-26; subagent scratch merged, files <scratchpad>/inv_5080/): 50–80 % 18.18–25.85 GeV ENDCAP signal
  1.024 (poly) / 1.011 (expo) although BOTH fits accepted (census FF). Root cause = PROCEDURE property, no code bug: (i) the MEASURED binned ε_ΔR
  close the cell (1.0013 signal, 0.9999 all-OS) → inputs fine; (ii) p ≈ 1.85 ε_ΔR^single − 0.86 ε_ΔR^cross is a near-cancellation (no-ΔR
  closure 0.99–1.00 in every ΔR bin), so independently-fitted 1–3 % shape residuals of S3 and S4 add instead of cancelling; (iii) the measured
  ε_ΔR step sharply at ΔR ≈ 0.15 (S4 1.05 → 0.98–1.00; S3 1.12 → 0.96–1.02): expo_enh steepness p at its upper limit 8 in every fit dumped,
  rp05 (R_p = 0.5 fixed) dips too deep at 0.25–0.3; (iv) S4 point ΔR 0.15–0.20 has σ = 0.0086 vs 0.014 neighbours because the leg-covariance
  term covP − R²covQ (dr_correction_ratio.h:53) came out negative → 2.6× weight in the fit; diagonal-only error moves the signal closure by
  −1.7 % (poly) / −0.6 % (expo) (rp05 S4 χ² 18.6/5, p ≈ 0.002, just passes p > 1e-3). Swap test (signal): poly both 1.0239, S3 fit + S4
  measured 1.0120, S3 measured + S4 fit 1.0162; expo 1.0113 / 1.0038 / 1.0103. 20–30 % same cell: fit shift only +0.4–0.5 %; its forward
  panels 1.016 are ε_ΔR varying with η inside the merged 1.0–2.2 cell (+1 %, measured-ε_ΔR closure 1.012 there, 0.988–0.992 below 1.5).
- OTHER REVIEW NOTES: forward high-pT cells ≈ 0.65 identical in all series (0–5 % 52–74 GeV η 2.0–2.2: 0.672 ± 0.100; 74–105 η 1.0–1.5:
  0.644 ± 0.117; 10–20 % all-OS 74–105 η −2.2…−2.0 ≈ 0.55) = single-muon ε / statistics, not ΔR; poly closes +0.3–0.6 % above expo below
  36.7 GeV in every class (form systematic).
- → USER (procedure): one-step rejections now produce up to +6 % / −5 % non-closure; options e.g. joint S3/S4 rejection for OS (was
  rejected in D20 (iii)), a coarser centrality unit / form choice per cell, or a looser GoF threshold; plus the investigation's points: a
  form able to follow the ΔR ≈ 0.15 step (or a free R_p / wider expo steepness limit), an error floor for the conditional ε_ΔR error (negative
  leg covariance), a union-level acceptance (closure of the S3+S4 combination per cell) instead of per-step GoF only.
### R12 — D20 cells, options A vs B (2026-11-24; log pipelines/logs_pbpb_overlay_eff/20261124_011950_overlay24, STAGES="drfit closure"; fits
identical to R11 — same inputs, refitted by the driver)
- APPLIED CENSUS (expo/expo, PbPbDrCorrD20Evaluator; codes S3S4 per pT bin): every class FF in all corrected cells except Step-4 backups
  20–30 % 18.2–25.8 barrel (½(10–20 + 30–50 %)) and 30–50 % 25.8–36.7 endcap (½(20–30 + 50–80 %)); 0 cells without a backup; 0 cells
  with one step corrected and the other ε_ΔR = 1 (D20 item 6). rp05/rp05 (systematic only): 1 such cell, 12.8–18.2 endcap 50–80 % (S4
  edge-class GoF rejection, no backup by rule).
- CLOSURE vs centrality (`opposite_sign/closure/closure_vs_centrality/`): 9–74.24 GeV all-OS nodr 0.9925–0.9966, A 1.0014–1.0062,
  B 1.0013–1.0060 (bin 6 is a small share), rp05-A 0.9973–1.0015; signal nodr 0.983–0.995, A/B 0.995–1.003. 52.23–150 GeV all-OS
  nodr = B 0.945–0.983, A 0.979–1.023 (30–50 % 1.023 ± 0.005, B 0.983 ± 0.005); signal B 0.944–0.978, A 0.970–1.006. → above 52 GeV A
  removes the 2–5 % deficit of B; residual A excess +1–2 % (all-OS).
- PER CELL (scratch hipt.C, crossx η panels folded at |η| = 1): 36.74–52.23 endcap (0–80 % fit) all-OS 1.026–1.037 in EVERY class (nodr
  0.97–1.00), signal 1.010–1.027; barrel (3 units) all-OS 1.010–1.018. 52.23–74.24 option A: barrel 0.95–1.03, endcap 1.017–1.042 (nodr
  0.97–1.00). ≥ 74.24 barrel option A 0.99–1.04 vs B 0.94–0.98; ENDCAP ≥ 74.24 (ε_ΔR = 1 in both options) nodr 0.85–0.99 (±3–6 %, 0–5 %
  0.845 ± 0.048 at 74–105 GeV).
- SS applied (joint rejection, expo_enh): barrel corrected in pT bins 1–7 (8: both rejected); endcap only 12.8–18.2 and 36.74–52.23 GeV;
  the accepted S3 SS endcap 36.74–52.23 fit reaches ε_ΔR ≈ 5.9 at small ΔR (few-pair dominated; preliminary per D20 (iv)).
- REMAINING ISSUES → USER: (1) A vs B; (2) endcap ≥ 36.74 GeV over-correction +2–4 % with the integrated fits (S4 baseline C < 1, e.g.
  C = 0.94 in 36.74–52.23 endcap 0–80 %, lowers p for every ΔR > ~0.3; nodr closes better there); (3) uncorrected endcap ≥ 74.24 GeV
  undershoot (−1 to −15 %, statistics-limited); (4) SS endcap S3 fit value 5.9; (5) rp05 systematic edge-class cell; (6) per-cell closure
  views are the only validation above 74 GeV (no independent sample); (7) barrel ≥ 74.24 GeV baselines C = 0.876 ± 0.047 (S3), 0.90 / 0.92
  (S4, 74–105 / 105–150): part of option A there is a ΔR-INDEPENDENT 8–12 % level, i.e. a single-muon ε mismatch absorbed into ε_ΔR, not a
  close-pair effect; option A all-OS |η^pair| < 0.5 1.03–1.04 in 0–5 / 30–50 %; (8) SS S3 74.24–105.5 barrel fit accepted with σ_C = 0
  (failed covariance passes the σ_C ≥ C test trivially; curve flat ≈ 0.996) — acceptance-rule question.
### R11 — D18 cells (2026-11-23; logs pipelines/logs_pbpb_overlay_eff/20261123_115603_overlay24 (drfit) + 20261123_120754_overlay24 (closure))
- FIT SUCCESS (OS, 30 (pT bin, D18 unit) combinations x 2 |eta^pair| = 60 cells per step/form; `mc_based/opposite_sign/<step>/<form>/fit_acceptance.txt`):
  S3 expo_enh and rp05: 57/60 applied each, rejected 36.7-52.2 endcap 0-10 % (GoF), 74.2-105.5 and 105.5-150 endcap 0-80 % (fit_ok 0).
  S4 expo_enh: 56/60, rejected 18.2-25.8 barrel 20-30 % (GoF), 25.8-36.7 endcap 30-50 % (GoF), 36.7-52.2 endcap 20-80 % (GoF), 105.5-150
  endcap 0-80 % (fit_ok 0); S4 rp05: 55/60, the same + 12.8-18.2 endcap 50-80 % (GoF). (D16: 92 of 432 rejected on the 3-|eta| cells.)
- CLOSURE, inclusive 9 < pT < 74.24 GeV (closure_vs_centrality/form_comparison_closure_vs_centrality_below_74GeV.png), 6 classes:
  expo/expo all-OS 1.0016-1.0063 (all > 1), signal 0.9947-1.0035; rp05/rp05 all-OS 0.997-1.001, signal 0.997-1.007; mixed expo/rp05 signal
  +0.6 to +1.3 % in 4/6 classes (as R9/R10). Forward eta^pair panels 2.0-2.2 (expo/expo): all-OS 0.982-1.019, signal 0.966-1.023 (was
  up to 1.07-1.25 per cell in R9). Whole pT range (9-150) expo/expo all-OS 1.0016-1.0063, signal 0.9947-1.0035.
- PER-CELL NON-CLOSURE FOUND BY THE PLOT REVIEW (2026-11-23, CRITICAL, -> USER): 36.7-52.2 GeV endcap (1 < |eta^pair| < 2.2), expo/expo,
  closure (nodr -> expo/expo): 0-5 % all-OS 1.004 -> 1.050, signal 1.005 -> 0.959; 5-10 % 0.972 -> 1.036 / 0.998 -> 0.950; 10-20 % 0.990 ->
  1.036 / 0.999 -> 1.046. Cause (unit 0-10 %): S3 GoF-rejected (-> 1) while S4 is ACCEPTED with baseline C = 0.831 +- 0.025 (chi2/ndf 3.86,
  p > 1e-3) set by ONE far point (0.78 +- 0.03 at dR 0.85; neighbours 1.01 at 0.4, 1.10 at 0.6) -> eps_single = 0.83 for all dR > 0.3. Same
  class as R9 (few-pair far-dR point with a small conditional error), not caught by N_eff >= 10 or GoF. Also unvalidated (> 74 GeV, outside the
  closure plots): 0-80 % barrel 74.2-105.5 GeV S3 C = 0.876 +- 0.047, S4 C = 0.899 +- 0.014 (pulled by dR 0.275 / 0.4 points).
- SAME-SIGN study (0-80 %, `mc_based/same_sign/<step>/<form>/fit_summary.txt`): SS fits now converge in most barrel/endcap x pT cells up to
  74 GeV; Step 3 SS shows a small-dR enhancement (pT-integrated A = 0.19 +- 0.04 barrel, 0.20 +- 0.06 endcap, R_e ~ 0.23-0.25), OS
  pT-integrated fails GoF (pT dependence mixed into one cell). Judgement (none / one value / per pT / OS 3D) = USER.
### R10 — D16 N_eff rule + GoF acceptance (2026-11-16; closure log 20261116_115959_overlay24; census text files in
`plots/pbpb_trigger_efficiency/mc_based/closure_vs_centrality/d16_census/` = scratch gof.C / cross.C)
- Step 1, N_eff ≥ 10 merging (22 % of points < 10, mostly far ΔR): inclusive closure ~unchanged; large single-cell non-closure REMAINED. The
  20–30 % 18–26 GeV forward outlier point (0.848 ± 0.016 at ΔR 0.175) has N_eff ≈ 52 → not a low-statistics point; the fits fail on a
  genuine dip at ΔR 0.15–0.25. Side effect: sparse forward cells 36–74 GeV |η| 2.0–2.2 now have too few points → fit_ok = 0 in ALL centralities.
- Step 2, GoF p < 1e-3 (kDrCorrFitMinPValue): rejects 24 of 432 cell-fits (6 ctr × 18 cells × 2 steps × 2 forms, < 74 GeV); total rejected 92.
  Cured: 20–30 % 18–26 fwd (1.07–1.17 → within 5 %), 10–20 % 36–52 GeV 1–2 (1.10–1.14 → within 5 %).
  Inclusive (all-OS | signal), S3/S4 expo/expo, expo/rp05, rp05/rp05: 0.9984–1.0065 / 0.9965–1.0007 / 0.9971–1.0013 | 0.9973–1.0046 /
  1.0011–1.0133 / 0.9989–1.0067 → expo/expo and rp05/rp05 both within ~0.7 %; mixed expo/rp05 still +1.2–1.3 % (signal, 20–50 %).
- REMAINING |C−1| > 5 % cells (all-OS): mostly |η| 2.0–2.2 (statistics: nodr itself 0.94 at 0–5 % 52–74 GeV), and cells where ONE step is
  rejected while the other is applied: 0–5 % 36.7–52.2 |η|<1 (S3 GoF-rejected, S4 applied) 0.93–0.94 vs nodr 0.999; 20–30 % 25.8–36.7 fwd
  and 52–74 GeV 1–2 (S3 fit_ok 0, S4 applied) 0.93–0.95. Physics: the Step-3 (cross) and Step-4 (single) enhancements largely CANCEL in the
  union (nodr closes within ~1 % in most cells), so applying one without the other biases the cell. → proposal for the USER: reject a cell
  JOINTLY (both steps → 1) when either step's fit is rejected.
- CROSS-CENTRALITY (human attention, D16): 27 (step, form, cell) combinations are treated DIFFERENTLY across centrality (fit in some classes,
  ε_ΔR = 1 in others), e.g. S3 18.2–25.8 GeV |η| 2.0–2.2 expo_enh AAAGGA, S4 36.7–52.2 GeV |η| 1–2 expo_enh GAGGAG, S3 52–74 GeV |η| 1–2
  ffAfAf (A = applied, f = fit_ok 0, G = GoF, per 0–5|5–10|10–20|20–30|30–50|50–80); full list in d16_census/dr_fit_acceptance_vs_centrality.txt.
### R9 — D15 closure FORM COMPARISON (2026-11-16; fitted ε_ΔR only, 3 |η^pair| cells, rejected cell → 1; 9 < pT^pair < 74.24 GeV)
Inclusive C (conditional err.) — S3/S4 = expo_enh/expo_enh | expo_enh/rp05 | rp05/rp05 (nodr all-OS 0.993–0.997):
| ctr | all-OS | signal |
|---|---|---|
| 0–5 | 1.0045 / 0.9991 / 1.0014 (±0.0020) | 0.9981 / 1.0104 / 1.0018 (±0.0036) |
| 5–10 | 1.0030 / 0.9993 / 0.9994 (±0.0023) | 0.9960 / 1.0000 / 0.9991 (±0.0042) |
| 10–20 | 1.0030 / 0.9967 / 0.9972 (±0.0017) | 1.0013 / 1.0072 / 1.0028 (±0.0031) |
| 20–30 | 1.0122 / 1.0036 / 1.0035 (±0.0014) | 1.0058 / 1.0154 / 1.0016 (±0.0027) |
| 30–50 | 1.0019 / 0.9973 / 0.9979 (±0.0009) | 1.0015 / 1.0132 / 1.0063 (±0.0015) |
| 50–80 | 1.0074 / 1.0014 / 1.0053 (±0.0013–0.0033) | 1.0059 / 1.0130 / 1.0049 (±0.0022–0.0039) |
- Signal region: expo/expo and rp05/rp05 within ≲ 0.6 %; the MIXED expo_enh/rp05 is systematically high (+1.0–1.5 % in 4/6 classes).
- FORWARD-CELL FAILURE (code review it.2, CRITICAL, escalated to the USER): in |η^pair| 2.0–2.2 single cells the fitted corrections close WORSE
  than no correction: 20–30 % 18.2–25.8 GeV all-OS 1.22–1.25 (expo/expo), 1.09–1.13 (rp05/rp05) vs nodr 0.99–1.01; 30–50 % 52–74 GeV 1.20–1.23
  (all forms); 10–20 % 9–10.7 GeV expo/rp05 0.78. Root cause (fit plots): the fits are pulled by ONE fine ΔR point carried by few high-weight
  pairs with an underestimated conditional error — 20–30 % S4 OS expo_enh: 0.85 at ΔR ≈ 0.17 → C = 0.917 applied for all ΔR > 0.2 while the far
  points sit at 1.05–1.1 (χ²/ndf 12.2); S3 same cell: A railed at 0, C = 1.11. Not code; = the open D13 item (point-level N_eff rule) + no GoF
  acceptance. The removed C/plateau screen would NOT have caught it (C/plateau = 0.85, limit 1/1.5).
- rp05 Step 4 dips to ε_single = 0.39 (50–80 %, pT bin 5, |η| 2.0–2.2) → p ≤ 0 for 43 / 37 all-OS (17 / 9 signal) fired pairs in the two
  rp05-S4 series (TParameters n_ple0_*); p > 1 in 0.8–37 k fired pairs per series (expo/expo fewest).
- Figures: `pbpb24_full_ctr<lo>_<hi>/closure/form_comparison/{closure_pair_pt_*_below_74GeV.png, eta_mass_views/*.png, closure_values.txt}`,
  `closure_vs_centrality/form_comparison_closure_vs_centrality_below_74GeV.png`; applied fits `step{3_cross_term,4_single_mu4}_dr_fit/compr_3_vs_9_paireta_bin/<method>/`.
  Plot review (/review-plot) NOT yet run — pending the user's decision on the forward-cell fits (outputs may change).
### R8 — D14 pp cross-term cross-check (2026-11-15; pp24 fullsim FULL, Tight, Step 3, inverse weights = pp MC mu4 fits)
Raw ε_ΔR = num/denom (OS, η^pair summed), normalized to the same ratio at ΔR ∈ [0.6, 1.0) (C ≈ 1.00 in all), 0.05 ΔR steps from 0
(scratch cmp_cross.C) — SAME pairs, SAME weights, only the trigger requirement differs between rows 1 and 2:
| pair pT [GeV] | pp 2mu4 | pp cross term | overlay cross 0–5 % | overlay cross 30–50 % |
|---|---|---|---|---|
| 9.0–12.8 | 0.91 0.89 0.89 0.88 0.89 0.91 | 1.36 1.26 1.20 1.10 1.00 0.95 | 1.73 1.58 1.44 1.25 1.10 1.00 | 1.39 1.23 1.15 1.12 0.94 0.91 |
| 12.8–18.2 | 0.83 0.81 0.83 0.85 0.89 0.94 | 1.19 1.16 1.13 1.03 0.96 0.95 | 1.43 1.30 1.17 1.13 0.89 0.94 | 1.17 1.16 1.12 1.06 0.95 0.95 |
| 18.2–25.8 | 0.73 0.73 0.78 0.85 0.91 0.95 | 1.14 1.13 1.11 1.02 0.97 0.97 | 1.34 1.27 1.27 1.11 0.98 0.94 | 1.12 1.14 1.12 1.03 0.96 0.96 |
| 36.7–52.2 | 0.47 0.57 0.75 0.85 0.90 0.91 | 1.09 1.09 1.08 1.02 0.96 0.92 | 1.41 1.27 1.23 1.04 1.20 1.36 | 1.01 1.04 1.02 0.90 0.93 0.95 |
| 52.2–74.2 | 0.38 0.51 0.70 0.84 1.01 0.97 | 1.07 1.08 1.08 1.01 1.04 0.98 | 1.21 1.00 1.02 1.24 1.20 1.38 | 1.06 1.08 1.12 1.08 0.93 1.07 |
- pp cross term: ENHANCEMENT (> 1) below ΔR ≈ 0.2, plateau by ≈ 0.25 then a small 0.95 dip — same shape as the overlay cross term;
  pp 2mu4 on the identical pairs: inefficiency, deepening with pair pT. → the sign flip is caused by the trigger requirement
  (2mu4 needs two RoIs + two HLT muons; per-leg mu4 matching does not), NOT by Pb+Pb / HIJING. The overlay 30–50 % ≈ pp; 0–5 % is
  larger at low pair pT (1.73 vs 1.36) → an additional occupancy-dependent part on top.
- Fits (polyu_enh, OS, 3 |η|, f(0) = C + A): 1.26 / 1.42 / 1.31 (9–12.8 GeV, |η| groups), 1.16 / 1.11 / 0.97 (12.8–18.2), ~1.1 at
  higher pT in the central group; expo_enh similar. A ≫ 0 at low pair pT. χ²/ndf up to 34 (pp statistics; goodness irrelevant, user).
  Plots (156 PNG): `plots/pbpb_trigger_efficiency/pp_cross_term_dR_fit_cross_check/mc_based/step3_dr_fit/{3,9}_paireta_bin/<method>/`
  (+ plot_mc_trig_eff's Step-1/3 figures there as byproduct); products `pythia_fullsim_full_sample/mc_trig_eff/{hists,dr_correction}/*_crossterm.root`.
### R7 — D13 Pb+Pb enhancement-form ΔR fits, Steps 3 + 4 (2026-11-14; OS; scratch cmp_enh.C: each stored function scored on the
SAME coarse points; median per-cell χ²/ndf range over the 6 ctr; n(p < 0.01) per ctr)
| step / mode | pp-shape expo (S3 A ≤ 0; S4 unrestricted) | expo_enh | polyu_enh (R_p 0.3) | polyu_enh_rp05 |
|---|---|---|---|---|
| S3, 3 \|η\| | 3.6–6.0; 11–17 of 19–22 bad | 1.06–1.65; 2–6 | 1.10–1.58; 2–5 | 1.02–1.66; 2–4 |
| S3, 9 η | 3.3–5.3; 36–45 of 56–65 | 1.28–1.62; 10–20 | 1.19–1.55; 7–19 | 1.07–1.43; 7–19 |
| S4, 3 \|η\| | 1.3–1.8; 2–6 | 0.84–1.33; 2–4 | 0.82–1.50; 2–3 | 0.88–1.38; 1–4 |
| S4, 9 η | (not produced) | 1.16–1.37; 8–15 | 0.99–1.20; 6–12 | 0.91–1.32; 5–10 |
- Both enhancement forms fix the Step-3 misdescription (median χ²/ndf 4–6 → 1.1–1.6). expo_enh ≈ polyu_enh in χ²; polyu_enh is better
  behaved (no degenerate parameters at A = 0; expo_enh rails R_e at 0.3 / p at 8 = step-like edge in many cells). rp05 (follows the
  0.25–0.45 dip) improves Step 3 most at low pair pT in 0–10 % (0–5 % S3 9η 1.31 → 1.07) but does NOT satisfy "plateau by 0.3".
- 9 η^pair is FITTABLE with the improvements (polyu_enh medians 1.0–1.5, failure fraction 12–32 % S3 vs 10–25 % in 3 |η|); whether 9 η
  helps the CLOSURE is the user's test (R5: per-cell statistics made 9 η worse before).
- A (polyu_enh, OS, 3 |η|) > 2σ mainly in the first 2–3 pair-pT bins (≲ 25 GeV), Steps 3 AND 4; sporadic significant A at 36–74 GeV in
  0–10 % — consistent with the user's observation. No cell needed R_max > 0.3 (override table empty): the measured Step-3 enhancement ends
  by ≈ 0.25 (0–5 %, 9–12.8 GeV, 1 < |η| < 2: 1.95, 1.77, 1.48, 1.35, 1.25, 0.98 in 0.05 steps).
- Far-ΔR points with Kish N_eff ~ 1 still pull C in some cells (SUSPECT list per fit); coarse merging cannot cure a bin that is one pair.
### R1 — readiness audit (step 1; two independent audits, cross-checked; verbatim: `pbpb_overlay_full_efficiencies_audit.md`)
Both audits agree on every BLOCKING item; A adds A2.2 (missing pn/np/nn) and the pipeline/data-reference items, B adds N6/N7.
Verified OK by both: the D39 `overlay` (FULL) / `overlay_test` (legacy) switch, distinct FULL vs TEST I/O (directory, `_full`
label, `_cfgset_b0to12` token), no production reader of set B, e8599 nPDF AMI guard, 4 beams 4:6:6:9, every fill uses the full
stored weight (w_z folded once), Step 1 reads the 4 GeV tree, RDF overlay class + reco-eff plotters loop all 6 centralities.
| ID | Finding | Severity | Status |
|---|---|---|---|
| A2.1/B1 | b intervals mixed by event count (N over the whole set) → slice-dependent pT-hat mixture per centrality | BLOCKING | FIXED (D1, w_b) |
| A2.1 farm | (beam, slice, b) cells unfarmed (pp pTH125_300 b0–5, np pTH14_24 b5–9) | BLOCKING | FIXED (D4 isospin completion) |
| A2.2 | missing pn/np/nn beam skipped silently even with allow_missing_slices=false | BLOCKING | FIXED (fatal in config-set mode) |
| A8.1/B2 | QA merges (11-09, old weight, no stamp) sit at the production path; no reader checks stamps / completeness | BLOCKING | production NTP rerun overwrites them (hadd backs up); reader-side stamp check TODO (FullSimSampleType.h is in the pp session's recompile set → after it finishes) |
| A2.3 | doc said allow_missing=true required vs hadd refusing QA slices | contradiction | resolved (D5) |
| N1 | 0–5 % default / one ctr_bin per call; ctr_bin 0 writes UNSUFFIXED product names (read as inclusive); 7 macros have no ctr argument (fit_dr_corrections, plot_dr_correction_fits, combine_dr_correction_fits, plot_mc_singles_2d_effcy, write_mc_pair_statistics_tables[_projected], plot_mc_trig_eff_corrected `_ctr0_5`); template-fit stacks 0–5 % + cf.at(0) | NEEDED | TODO steps 4–6 (trig-eff files after the pp session) |
| N2 | FULL `_mc_trig_cfgset_b0to12` + `_reco_seeded_cfgset_b0to12` NTP outputs absent | NEEDED | running (cluster 43) |
| N3 | corrected-MC study: no 4.5 GeV single-muon tree for FULL (throws; run_mc_trigeff_corrected.sh includes overlay by default) | NEEDED | TODO (exclude overlay from the default list or port to 4 GeV) |
| A-PbPb | no Pb+Pb pair-eff / MC closure step (FillMCTrigEffPairEff/Closure pp-only); overlay Step 1 coarse q·η + Fermi+log + pp forward veto | NEEDED | TODO steps 4–5 |
| A-reco | reco-eff pT axis coarse for overlay; no overlay closures (strict/split/reweighted) | NEEDED | TODO step 6 (fine axis = the pp canonical vector, statistics check) |
| A-pipe | pipeline_pythia_fullsim_overlay.sh runs/merges only `pair` | NEEDED | TODO |
| A-data | MC-vs-data reference = one year (DrCorrDataRefDir 2024) | NEEDED | TODO step 4 (per-year data fits) |
| N4 | 50–80 % = b 9–12 tail (≈ 50–65 %) | physics | D3 (flagged) |
| N5 | Pb+Pb crossx uses the pp-anchored placeholder | out of scope | not propagated (Objective) |
| N6 | plot_muon_truth_q_eta_spectrum.cxx hard-codes TEST, output name untagged (23/24 overwrite) | NEEDED | TODO |
| N7 | hijing + isTestSample=false without overlay_config_set fails only by missing files | COSMETIC | TODO guard |
| A2.4 | MC centrality = 2023 FCal edges (placeholder) vs 2024 data definition | physics | placeholder (docs/placeholder.md) |
| cosm. | stale header comments (build_overlay_fullsim_pair_reco_eff.C:9, fill_overlay_fullsim_pair_bin_migration.C:9-12, hadd header weight text); `pair.year = 24` hard-coded (PythiaFullSimOverlayExtras.h:139) also for the pbpb23 TEST; RunYear 24 in the overlay RDF class | COSMETIC | TODO |
| legacy | overlay_validation/, overlay_rtag_checks/, r17618-vs-r17662, plot_pythia_fullsim_overlay_kn_pt_crossx read TEST on purpose | OK | keep |

### R6 — union closure after the D10 knot fix (2026-11-13; nominal "full", signal region, pT < 74.24 GeV, crossx bins)
| ctr | 3 \|η\|: C / χ²/ndf / w-rms | 9 η: C / χ²/ndf / w-rms | all-OS 3 \|η\| C / w-rms |
|---|---|---|---|
| 0–5 | 1.0023 / 1.28 / 2.3 % | 1.0012 / 0.85 / 2.3 % | 1.0004 / 1.9 % |
| 5–10 | 0.9975 / 1.66 / 2.9 % | 0.9975 / 1.13 / 2.6 % | 1.0016 / 2.1 % |
| 10–20 | 1.0002 / 1.00 / 1.8 % | 1.0003 / (one ~0-error bin) / 2.0 % | 1.0039 / 1.5 % |
| 20–30 | 0.9980 / 1.78 / 2.0 % | 0.9983 / 33.8 / 2.0 % | 1.0020 / 1.3 % |
| 30–50 | 1.0020 / 2.34 / 1.2 % | 1.0019 / 0.77 / 1.0 % | 1.0064 / 1.8 % |
| 50–80 | 1.0010 / 3.52 / 1.8 % | 1.0017 / 16.1 / 1.3 % | 1.0014 / 1.1 % |
pp24 reference (ΔR cascade): signal 0.995 / 3.0 / 1.9 % (3 |η|), 0.995 / 1.8 / 1.5 % (9 η). → With the fix the Pb+Pb closure is at
pp quality; 3 |η| vs 9 η now comparable in the signal region (9 η worse in all-OS: w-rms up to 12 %), so 3 |η| stays nominal.
The first version (pp shape, no Step 4) stays at 1.018–1.025. R4/R5 numbers BEFORE the fix are superseded.

### R4 — Step-3 ΔR fits + Pb+Pb union MC closure (step 5; overlay FULL, Tight, OS, mode nocorr = 3 |η^pair| groups)
- Products per centrality: `mc_trig_eff/dr_correction/dr_correction_{plateaus,fits_*_step3_{expo,polyu_fixedRp,interp}_{os,ss}_nocorr}_hijing_overlay_pbpb24_full_ctr<lo>_<hi>.root`,
  plots `plots/pbpb_trigger_efficiency/mc_based/pbpb24_full_ctr<lo>_<hi>/step3_dr_fit/3_paireta_bin/` (108 PNG + readback per ctr).
  (Driver artefact check looked in pbpb24_full/ without the centrality leaf → 12 false "missing" per run; driver fixed.)
- Closure C = Σ_fired w/p / Σ_all w, p = ε1 + ε2 − ε1ε2 ε_ΔR (`mc_trig_eff/closure/mc_trig_eff_closure_..._ctr<lo>_<hi>_union_nocorr.root`):
  | ctr | raw union ε (all OS) | C nodr all/sig | C cascade all/sig | C interp-only all/sig |
  |---|---|---|---|---|
  | 0–5 | 0.924 | 0.996 / 0.986 | 1.033 / 1.021 | 1.053 / 0.997 |
  | 5–10 | 0.945 | 0.993 / 0.983 | 1.030 / 1.019 | — |
  | 10–20 | 0.959 | 0.993 / 0.989 | 1.024 / 1.019 | — |
  | 20–30 | 0.970 | 0.997 / 0.992 | 1.030 / 1.021 | — |
  | 30–50 | 0.973 | 0.995 / 0.994 | 1.027 / 1.025 | — |
  | 50–80 | 0.975 | 0.995 / 0.995 | 1.020 / 1.018 | 1.009 / 0.989 |
- Diagnosis: (i) the MEASURED cross-term ratio R = Σ w[both mu4]/(ε1ε2) / Σ w is NON-MONOTONIC in ΔR: 0–0.25: 1.216 (0–5 %)…1.090
  (50–80 %) = an ENHANCEMENT (close muons both matched), 0.25–0.5: 0.95–0.97 (dip), > 0.5: ≈ 1.00; each of the first two bins holds
  ~26 % of the pairs. The pp `expo` tier carries the pp shape restriction A ≤ 0 (f monotone increasing; "correlation = inefficiency",
  user 2026-09-07) → it cannot follow the Pb+Pb enhancement. (ii) the single-leg ratio (Step 4, ε_ΔR^single, set ≡ 1 by the request)
  is NOT 1: inclusive OS 1.0165 (0–5 %), 1.0087, 1.0066, 1.0078, 1.0061, 1.0028 (50–80 %); inclusive cross term 1.049 … 1.011.
  With ε_single ≡ 1 the union formula is not self-consistent: the interp-only series has p > 1 in 4–18 k pairs. Ignoring Step 4
  alone predicts C ≈ [s(ε1+ε2) − Rε1ε2]/[(ε1+ε2) − Rε1ε2] ≈ 1.033 for s = 1.0165, ε ≈ 0.95 (= the measured 0–5 % cascade C).
  → USER 2026-11-13 (D10): include Step 4 + free ΔR shape; keep the first version; comparison figure.
- D10 result (Step 4 fitted nocorr, interp + expo; closure series "full" = ε_single(ε1+ε2) − ε1ε2 ε_cross, both interp):
  | ctr | full all-OS | full signal | first version (cascade, pp shape, no Step 4) all-OS | signal |
  |---|---|---|---|---|
  | 0–5 | 1.0134 ± 0.0020 | 0.9907 ± 0.0036 | 1.0329 ± 0.0020 | 1.0207 ± 0.0037 |
  | 5–10 | 1.0138 ± 0.0024 | 0.9954 ± 0.0042 | 1.0297 ± 0.0024 | 1.0190 ± 0.0043 |
  | 10–20 | 0.9829 ± 0.0016 | 0.9789 ± 0.0029 | 1.0236 ± 0.0017 | 1.0192 ± 0.0031 |
  | 20–30 | 1.0103 ± 0.0016 | 0.9968 ± 0.0028 | 1.0296 ± 0.0015 | 1.0212 ± 0.0026 |
  | 30–50 | 1.0210 ± 0.0009 | 1.0136 ± 0.0016 | 1.0266 ± 0.0009 | 1.0251 ± 0.0015 |
  | 50–80 | 1.0262 ± 0.0018 | 1.0184 ± 0.0024 | 1.0199 ± 0.0013 | 1.0181 ± 0.0022 |
  Step 4 + free shape removes most of the central signal-region bias (0.98–1.00 in 0–30 %) but neither version closes at 1 %
  everywhere; per (pT, η^pair) bin both scatter ±5 % (cell statistics). "full" still has p > 1 in 1–21 k pairs (noise of the
  interp tier in sparse cells). HYPOTHESIS (untested): the pp convention "flat f(1) above ΔR = 1" — the measured single-leg ratio
  above ΔR = 1 is 1.02–1.05 in 0–5 % (≈ 45 % of all-OS pairs sit at ΔR > 1), which fits the all-OS > signal pattern.
  Figures: `plots/pbpb_trigger_efficiency/mc_based/pbpb24_full_ctr<lo>_<hi>/closure/union_closure_{all_os,signal}.png`,
  `.../mc_based/closure_vs_centrality/union_closure_inclusive_vs_centrality.png` (plot_pbpb_mc_trig_eff_closure.cxx).

### R5 — Pb+Pb vs pp closure, single-b signal region, 3 |η^pair| vs 9 η^pair ΔR cells (USER 2026-11-13)
Signal region = MCTrigEffPairSel::SingleBSignalCutsReco (OS, Tight, 1.08 < m < 2.9 GeV, pair pT > 9 GeV, gap cuts, |η^pair| < 2.2 =
the crossx selection). Metrics on the crossx bins (pT_bins_150 × 9 η^pair), pT < 74.24 GeV (pp ΔR-correction range), conditional
errors (scratch closmetric.C):
| sample / weight | signal C | signal χ²/ndf vs 1 | signal w-rms(C−1) | all-OS C | all-OS w-rms |
|---|---|---|---|---|---|
| pp24 ΔR cascade, 3 \|η\| | 0.9949 ± 0.0012 | 3.0 | 1.9 % | 1.0002 | 1.0 % |
| pp24 ΔR cascade, 9 η | 0.9952 ± 0.0012 | 1.8 | 1.5 % | 0.9995 | 0.8 % |
| Pb+Pb full (Step 4 + free shape), 3 \|η\|, 0–5 / 5–10 / 10–20 / 20–30 / 30–50 / 50–80 % | 0.991 / 0.995 / 0.979 / 0.997 / 1.014 / 1.018 | 1.7 / 2.0 / 2.5 / 8.3 / 7.5 / 6.1 | 3.1 / 3.4 / 4.5 / 4.5 / 4.3 / 3.4 % | 1.013 / 1.014 / 0.983 / 1.010 / 1.021 / 1.026 | 3.6–5.4 % |
| Pb+Pb full, 9 η | 0.994 / 1.004 / 0.979 / 1.001 / 1.014 / 1.022 | 2.4 / 3.8 / (one ~0-error bin) / 5.6 / 67 / 6.0 | 5.0 / 8.7 / 5.8 / 6.9 / 4.9 / 5.2 % | 1.016 / 1.036 / 0.988 / 1.017 / 1.022 / 1.033 | 6.1–14 % |
| Pb+Pb first version (pp shape, no Step 4), 3 \|η\| | 1.018–1.025 | 5–74 | 3.0–4.7 % | 1.020–1.033 | 2.8–4.8 % |
→ Pb+Pb non-closure is WORSE than pp: inclusive offset 1–2 % (pp 0.5 %), per-bin spread 2–3× pp. 9 η helps pp (more statistics per
cell) but HURTS Pb+Pb (per-cell statistics, spread ×1.5–2) → 3 |η^pair| stays the Pb+Pb choice. User note: ΔR > 1 does not
matter for single-b signal pairs (ΔR ≲ 0.8, narrower at high pT) → no full-ΔR-range fit. Figures:
`.../pbpb24_full_ctr<lo>_<hi>/closure/union_closure_3eta_vs_9eta_{all_os,signal}.png`,
`.../closure_vs_centrality/union_closure_3eta_vs_9eta_inclusive_vs_centrality.png`.

### R3 — Pb+Pb mu4 fit-form ranking (step 4; 528 units per sample = 44 q·η × 2 charges × 6 centralities; abnormal point = |F/y−1| > 1 % and > 2.5σ, unit abnormal = ≥ 3; MC with the D28 exclusion, D8)
| form | data 23–26 abn pts | overlay MC abn pts | all 2640 units: abn units / abn pts / >3σ pts | χ²/ndf | unconverged | step / cap / hold kinks |
|---|---|---|---|---|---|---|
| **fermi_expu_wmin0p2_lmax15** (pp default D43) | 46 | 11 | 0 / 57 / 5 | 1.105 | 0 | 0 / 163 / 289 |
| **fermi_invpt2_pow** | 66 | 12 | 0 / 78 / 10 | 1.190 | 0 | 254 / 179 / 504 |
| fermi_invpt2_shift_pow (pp syst D44) | 53 | 12 | 0 / 65 / 6 | 1.374 | 36 (MC) | 209 / 215 / 598 |
| fermi_invpt2 (D34) | 89 | 15 | 0 / 104 / 21 | 1.110 | 5 | 246 / 226 / 343 |
| fermi_invpt3 | 71 | 10 | 0 / 81 / 14 | 1.221 | 49 | 311 / 233 / 467 |
| fermi_invpt2_shift | 71 | 14 | 0 / 85 / 11 | 1.197 | 0 | 231 / 240 / 945 |
| fermi_poly2log (pp syst D35) | 104 | 22 | 1 / 126 / 20 | 1.157 | 1 | 186 / 527 / 2258 |
| fermi_linlog (Pb+Pb applied so far) | 216 | 35 | 6 / 251 / 59 | 1.275 | 0 | 152 / 437 / 1309 |
| fermi_logquad_monotone | 174 | 35 | 7 / 209 / 41 | 1.340 | 2 | 172 / 384 / 788 |
TOP TWO: (1) fermi_expu_wmin0p2_lmax15 — best in every year, in MC and combined on every criterion (same form as pp → one form for
pp and Pb+Pb); (2) fermi_invpt2_pow (0 unconverged; shift_pow has fewer abnormal points but 36 unconverged MC fits). Per-year tables:
`pbpb_20<yy>/trig_eff_fit_form_study_0p1_q_eta/form_ranking.txt`, MC `<overlay>/mc_trig_eff/singles_fits/form_study_0p1_q_eta/form_ranking.txt`.
Caveat (as pp R14): parameters at a limit in ~75 % of expu units, mostly d = ±1 (~45 %), then b, λ, w = 0.2. The fit is judged as applied.
Applied: Mu4FineQEta::UsedForMC / UsesDefaultForm include "overlay" (Tight, not corrected) → FitMCSinglesEffcy overlay = 0.1 q·η,
default form, D28 exclusion; Pb+Pb DATA product = the study file of that form (not propagated to the crossx, per Objective).

### R2 — reco-eff statistics per centrality (step 6; truth population T, Kish N_eff from the migration cells; 2.95 M events)
Coarse axis (9, 12.79, 18.18, 25.85, 36.74, 52.23, 74.24, 105.5, 150): N_eff per pT bin 0–5 %: 9084 / 9117 / 4864 / 1970 / 820 / 376 / 263 / 132;
5–10 %: 4185 … 95; 30–50 %: 12270 … 216. Smallest 3D cell (36 (η, m) cells per pT bin): 0–5 % 59 / 51 / 23 / 8 / 3 / 2 / 2 / 1; cells with
N_eff < 100: 7 / 8 / 10 / 31 / 35 / 36 / 35 / 32 (0–5 %), 4 / 5 / 8 / 26 / … (30–50 %), 9–14 at the lowest bins elsewhere.
Fine axis (15 bins): lowest-bin N_eff 532–1515 (pp: 36.5k), smallest 3D cell 2–21 (pp: 249–576), 15–36 of 36 cells < 100 in EVERY
bin → fine low-pT axis not supported (D9). Both axes: migration closure vs the RDF overlay class max |rel diff| = 0 (12 files).
Product files `reco_eff/pair_bin_migration_hijing_overlay_pbpb24_full_ctr<lo>_<hi>[_ptfine].root`.

## Remaining Work
- D31 → USER (2026-12-10, R17): new S3 rejections with no D20 backup on the 1.05 cells — 0–5 % barrel 9–12.79 GeV (edge class),
  30–50 % and 50–80 % endcap 12.79–18.18 GeV (both neighbours rejected / edge class) → ε_ΔR^cross = 1 there while S4 is applied;
  S3/S4-inconsistent cells now 2–6 per class. Crossx / R_AA rerun on the D31 fits = user decision (blast radius: Pb+Pb crossx + R_AA).
- D27 → USER (2026-12-03): (1) scope — the cap binds in essentially every enhanced cell (A > 0 ⇒ f rises toward 0), not only the
  pathological ones; changes are tiny where f is smooth (closure ≤ 0.002 inclusive) — keep universal, or cap only above a rise threshold?
  (2) SS expo S3 36.7–52.2 endcap: capped at f(0.025) = 1.76, but the curve still climbs 1.0 → 1.76 within ΔR 0.07 → 0.025 on ONE point
  (1.764 ± 0.876, A = 3.9 ± 4) — candidate for rejection / a minimum-precision rule on the first point. (3) The cap holds the FIT value at
  ΔR_1, which can exceed the first point (SS S4 25.85–36.74 endcap: f(ΔR_1) = 1.257 vs point 1.165 ± 0.080). (4) PRE-EXISTING: the
  centrality-shape plots (`pbpb24_full_centrality_dependence/`, plot_pbpb_dr_fit_centrality_shapes.cxx mode "nocorr") draw the RETIRED
  3-|η^pair| fits (2026-11-16, uncapped), not the applied 2-|η| D18 cells — switch to nocorr_2eta (3 → 2 |η| panels)?
- D26 left-overs (2026-12-02): `_ptcoarse` reco-binned products + pt_binning_comparison plots are pre-D26 (user 2026-11-23: untouched;
  `plot_overlay_fullsim_pair_reco_eff_pt_binning_compr` now refuses the FCal-centrality inputs — rebuild with PAIR_RECO_EFF_OVERLAY_PTCOARSE=1
  first); D17 study `_evgeo_*` products are pre-wiring by design; pre-existing cropped header in
  `pbpb24_full_ctr*/step3_cross_term_dr_correction/step3_raw_joint_trigger_probability_by_sign.png` (plot_mc_trig_eff.cxx) and in the QA
  `reco_eff_vs_pt_b_overlay_*.png` legend header (plot-review INFO).
- FUTURE (user remark 2026-11-12, NOT this doc's task; for another agent, pp AND Pb+Pb): the pp split closure WITH reweighting
  shows ENHANCED non-closure vs the MC prior → the data/MC η^pair difference matters when MC-derived reco efficiencies are applied
  to data → the reweighting should become part of the reco-efficiency EVALUATION itself (not only of the closure test). That agent
  refines and finalizes the reweighting: (1) a refined minimum count per fine η^pair bin, (2) smoothing of the data (target) η^pair
  distributions. The rw closure here is a simple diagnostic to visualize that non-closure (D7), not a precision procedure.
- REVISIT (user 2026-11-12, D6): reco-eff "rw" split closure with the FINALIZED Pb+Pb trigger efficiencies as the data
  trigger weight.
- BACKUP DIAGNOSIS (user 2026-11-14; NON-OPTIMAL, run only if needed): Step-4 single-leg ratio split into L1 (`lg_pass_l1`) and
  HLT|L1 parts (Step 2 already books numl1/numhlt). LIMITATION: `muon_match_L1MU3V` is a geometric match to ANY L1 RoI within
  ΔR < 0.2 (SkimCode TrigRates.cxx:1543–1556), so for ΔR < 0.2 both muons match the same RoI and the split cannot tell one shared
  RoI from two — blind exactly in the enhanced region. The discriminating test (one vs two distinct RoIs / HLT muons per pair)
  needs RoI and HLT-muon η/φ in the skim → re-skim, NOT planned (user: too time-consuming unless absolutely necessary).
  Mechanism hypothesis (unverified): shared-RoI "common fate" — a muon without its own RoI is still HLT-reconstructed inside the
  partner's RoI, and HLT_mu4 per-muon matching (ΔR < 0.02, non-exclusive) needs no second trigger object, unlike pp 2mu4; Step 3
  ≈ (Step 4)² (1.17² = 1.37 vs 1.46 at ΔR < 0.05, 0–5 %).

## Latest Stage
2026-12-10 (session "pbpb dR fit") D31 DONE — edge 1.05 in fits + closure (R17), presentation set (16 PNGs), reviews APPROVED, merged
460be3b. WAITING FOR THE USER: R17 new rejected cells without backup (0–5 % barrel 9–12.79 S3; 30–50 / 50–80 % endcap 12.79–18.18 S3).
NOT propagated to crossx / R_AA (the live crossx reading the nominal fit dir picks up 1.05 at its next rerun; the R_AA doc's frozen
snapshot keeps 1.0, self-consistently). Data-side D30 applied plots (plot_d30_applied) regenerated by the driver on the new fits.
2026-12-10 (session "pbpb dR barrel endcap 1.05") D31 PLAN — per §2 D31 / Design Decision D31. Work in git worktree
`../dimuon_codes_wt_d31` (branch `pbpb_dr_be105`) from HEAD: a sibling pp session has UNCOMMITTED edits in FillMCTrigEffHists.cxx,
fit_dr_corrections.cxx, dr_correction_{cell_groups,ratio,reach}.h that must not enter this production run. Steps:
(1) code: DrCorrD18EtaBoundaries 1.05; FillMCTrigEffHists overlay-FULL Step-3/4 η^pair axis; evaluators read the edge from the fit file;
small test (fold builds, 1.0 throws); /review-analysis-code (§2 D31); (2) backup pre-D31 products; driver STAGES="trig drfit closure"
(trig: Steps 3/4 only); census vs pre-D31; (3) NEW plot_pbpb_dr_fits_presentation.cxx (2×2 per step × pT bin), /review-plot;
(4) docs (Progress Log, R17, INDEX), commit by hunk into master.
2026-12-09 (session "pbpb dR plots") D30 DONE (/review-plot APPROVED it.2; results R16; USER items in R16). Was: PLAN — (1) NEW plot_pbpb_dr_signal_region_quantiles.cxx (diagnosis; pp S1 port + centrality
panels; quantile product in the data area); (2) NEW plot_pbpb_dr_fit_applied.cxx: per (Step 3/4, coarse pair-pT bin, |η^pair| cell) one
PNG, 6 centrality panels, OS + SS overlaid, curve = PbPbPairTrigEffCrossxEvaluator (EvalOS / SS path), points of the serving unit,
source + form + χ²/ndf + D27 cap per panel, data 2.5σ line; out plots/pbpb_trigger_efficiency/mc_based/applied_dr_correction/;
(3) wire into run_pbpb_overlay_mc_efficiencies.sh after drfit; /review-plot on the applied set (result plot; quantile set = diagnosis);
(4) IntNote reminder (pp + Pb+Pb) in academic_writing_workflow.md; docs, INDEX, commit.
2026-12-07 (session "nTrk full-range weight") D29 DONE — trigger chain + its out-of-driver plots on `frozen20261125_sumkde_full`;
Progress Log 2026-12-07 D29, R15. WAITING FOR THE USER: R15 one-point-plateau cell; centrality-shape set on retired fits (D27 item 4). Reco chain untouched (stays on frozen20261125_sumkde, awaiting its own update). Not propagated to crossx/R_AA.
2026-12-07 (session "nTrk full-range weight") D29 PLAN — user: "update all HIJING overlay trigger efficiency plots" with the full-range
N_trk weight (ntp_qa D18); reco eff NOT (needs an additional update). Steps: (1) OverlayEventGeometryWeight.h reads a domain-"full" weights
file (w_ntrk_hitight_full, threshold 0); (2) run_pbpb_overlay_mc_efficiencies.sh: per-stage weight tag (trig/drfit/closure → full tag,
recoeff → helper default), an external OVERLAY_EVGEO_WEIGHT refused; plot_overlay_full_qa_efficiencies.C: `which` = both|mu4|reco so the
mu4 QA can be redone alone; /review-analysis-code; (3) driver STAGES="trig drfit closure"; out-of-driver trigger plots with the full tag:
plot_pbpb_mu4_mc_vs_data (6), plot_pbpb_dr_fit_centrality_shapes (3/4 × 2 forms), fit_pbpb_mu4_forms("overlay", plots),
plot_pbpb_mu4_centrality_shapes("mc"), QA mu4 (plot_overlay_full_qa_efficiencies mu4, _mu4_centrality_vs_run2); before/after numbers;
/review-plot; (4) docs + commit. NOT: reco eff (all of recoeff stage, single-muon reco QA), crossx/R_AA (trig products are overwritten in
place → a later crossx rerun picks them up; not rerun here).
2026-12-03 (session "pbpb dR fits") D27 DONE — cap in the stored TF1 of every enhancement-form cell (426 capped), drfit + closure rerun
(log pipelines/logs_pbpb_overlay_eff/20261203_030905_overlay24), R14; /review-analysis-code APPROVED it.1
(`.claude/logs/review-analysis-code-20261203-030843-pbpb-dr-lowdr-cap.md`), /review-plot APPROVED it.2 (`.claude/logs/review-plot-*-pbpb-dr-lowdr-cap-plots.md`;
it.1: closure definition lines lacked the clause → added; centrality-shape clause reverted, see Remaining Work). Branch merged with master
(trivial Write-line conflict, both kept); merged code reproduces the production fits exactly and the closure stage was rerun on it.
WAITING FOR THE USER: D27 open points in Remaining Work. Not propagated by this session (a sibling session's R_AA-with-real-Pb+Pb-
efficiencies doc consumes these fits — its products predate D27).
2026-12-03 (session "pbpb dR fits") D27 PLAN — user: no shoot-up of the enhancement-form ΔR fits below the first measured point.
Per §2 D27 (Physics Procedure) / Design Decision D27. Work in git worktree `../dimuon_codes_wt_d27` (branch `pbpb_dr_lowdr_cap`) because
session "pp24 dR plateau reach" is editing + compiling fit_dr_corrections.cxx in the main checkout (shared ACLiC .so). Steps:
(1) fit_dr_corrections.cxx: after the enh fit, cap via the stored TF1 formula, h_stepN_lowdr_cap_x1 map, report list; small test on the
SS 0–80 % files first; (2) fit-plot equation text in plot_pbpb_dr_fits_d18.cxx (+ shape plotter) states the cap where applied;
/review-analysis-code (§2 D27); (3) rerun driver STAGES="drfit closure" (+ dR-fit centrality shapes), census before/after, closure
before/after; /review-plot; (4) docs (Progress Log, R14, INDEX), commit by hunk into master (pp session's uncommitted hunks untouched).
2026-12-02 (session "vtxz weight eff impact") D26 DONE — weights + occupancy centrality wired into every FULL-overlay efficiency consumer
(/review-analysis-code APPROVED it.3), full chain + out-of-driver plotters rerun (1824 PNGs), /review-plot APPROVED it.2
(`.claude/logs/review-plot-20261202-221607-d26-overlay-eff-replot.md`). Details: Progress Log 2026-12-02 D26. Not propagated to crossx/R_AA.
2026-12-02 (session "vtxz weight eff impact") D26 PLAN — user: "propagate the updated weight (z-vertex + N_trk HI Tight) to all MC trigger and
reconstruction efficiency plots, incl. mu4 efficiencies and dR fit for trigger, and all closure plots".
Done = (1) MuonObjectsParamsAndHelpers/OverlayEventGeometryRDF.h: ApplyPair (Redefine weight, avg_centrality := occupancy) / ApplySingle (ev_weight,
ev_centrality) for the FULL overlay NTP (CheckNtpFile), wired into RDFBasedHistFillingPythiaFullsimOverlay (FULL), FillMCTrigEffHists (Steps 1–4,
sanity), FillPbPbMCTrigEffClosure, the bin-migration filler (D17 study switch folded in), fill_overlay_fullsim_reco_eff_split_closure,
plot_single_muon_reco_effcy, QA plot_overlay_full_qa_efficiencies / _mu4_centrality_vs_run2; centrality provenance texts "Occupancy centrality"
for the FULL sample in every writer + checker; /review-analysis-code; (2) rerun: RDF overlay hist refill, run_pbpb_overlay_mc_efficiencies.sh all
stages (trig drfit closure recoeff), single-muon reco eff, QA efficiency plots; outputs sanity-checked; /review-plot on the efficiency/closure
set; docs; commit. NOT: template-fit stacks, kinematics QA (not efficiencies); crossx/R_AA (no Pb+Pb propagation, unchanged negative constraint).
2026-11-26 13:45 (session "hijing skim") DONE — D22/D23/D24/D25: frozen-record NTP (4 modes), RDF refill, full chain (log
20261126_115720_overlay24), R13, plot review APPROVED it.2 (.claude/logs/review-plot-20261126-125934-pbpb-closure-views-both-forms.md).
WAITING FOR THE USER: R13 "→ USER" (one-step rejections; union-level residual amplification; form able to follow the ΔR ≈ 0.15 step; error
floor; A vs B). Stale: same_sign/<step>/expo_enh/pair_pT_binned_applied_joint_rejection/ is now the form-SYSTEMATIC set (regenerated), not
stale. Nothing propagated.
2026-11-26 12:05 (session "hijing skim") step 15/17: hadded + checked pair, mc_trig_pair, mc_trig_single_muon_mupt4 (each: 344 groups ==
frozen record, Σ n_events 7 031 920 + 40 000 dropped duplicates (8 shared EVNT files × 5000) = 7 071 920; stamp overlay_farm_record;
OS pairs 3 477 499 (was 1 438 765), SS 927 979; mupt4 muon_tree 11 719 661); session "hijing reweight zvtx nTrk" notified (consumes pair).
RDF overlay hist refill DONE (histograms_..._cfgset_b0to12.root, 976/800/800 1D/2D/3D, 0 errors; old → backup/..._bak_20261112_pre_frozen).
RUNNING: driver STAGES="trig drfit closure recoeff" (harness-owned); single_muon kin0/4 + reco_seeded kin0 retries (cluster 2976) → hadd.
2026-11-26 08:45 (session "hijing skim") step 15: cluster 2975 done, 24/30 OK; 6 (pair kin3, reco_seeded kin0, single_muon kin0/3/4,
mupt4 kin0) failed on the runtime AutoDict (vector<vector<int>>) race in the shared snapshot (ld error → null-string exception; ROOT exit 0;
same as the 2026-11-12 cluster 42) → resubmitted alone with the SAME snapshot (AutoDict now built): cluster 2976; failed logs in
logs/ntp_frozen20261125/failed_try1/. Next: hadd 5 modes (NEWER_THAN .submit_stamp) → checks → notify session "hijing reweight zvtx nTrk"
(pair) → RDF overlay hist refill → driver all stages.
2026-11-25 22:00 (session "hijing skim") PLAN D22 + D23 (Autonomy Contract above): step 15 NTP from a clean worktree
(`dimuon_codes_wt_ntpfreeze`, branch ntp_frozen_record_20261125; master has uncommitted pp24-additional NTP edits of another session that
must not enter this snapshot), smoke test running; step 16 D22 code in the main checkout meanwhile; step 17 after hadd.
2026-11-24 (session "D18 resume") D21 PLAN: constant kDrCorrD20NominalOption = 'B' + DrCorrD20CellText (no A/B wording) in
dr_correction_sample_cfg.h; plot_pbpb_mc_trig_eff_closure_views.cxx (series: fits / no ΔR correction; pT panels = coarse bins only;
closure_values.txt per coarse pT bin), plot_pbpb_mc_trig_eff_closure.cxx (drop option-B series, relabel), plot_pbpb_dr_fits_d18.cxx
(status wording + fit_acceptance.txt). Closure ROOT files unchanged (no refill). Regenerate plots → /review-plot → docs → commit.
2026-11-24 (session "D18 resume") D20 steps 12–14 DONE: code (review APPROVED it.1, log .claude/logs/review-analysis-code-20261124-011957-pbpb-dr-d20-cells.md;
5 INFO deferred: closure pT ranges by edge index, n_uncovered not persisted, double-counted inner counters for backups, vs-centrality
plotter Tight-only, SS evaluator pT-edge check), production rerun 20261124_011950_overlay24 (exit 0), closure views regenerated after a
header-line fix; R12. /review-plot APPROVED it.3 (.claude/logs/review-plot-20261124-013825-pbpb-dr-d20-plots.md; display fixes: min 2-panel
canvas width, dashed backup drawn with few segments, 3-line cell text, off-scale applied curves listed, status rows above the frame).
WAITING FOR THE USER: option A vs B and the R12 remaining issues. Nothing propagated.
2026-11-24 (session "D18 resume") D20 PLAN (user decisions recorded in D20): step 12 code (dr_correction_sample_cfg.h D20 rule table per
(pT bin, |η| cell) + option A/B; dr_correction_apply.h PbPbDrCorrD20Evaluator (neighbour-mean backup, census of S3/S4 status) +
PbPbDrCorrSSD20Evaluator (joint rejection); FillPbPbMCTrigEffClosure.cxx series nodr / A expo / B expo / A rp05 → `_union_d20_nocorr_2eta`;
plot_pbpb_dr_fits_d18.cxx (OS status per cell + magenta backup; "ss_applied" set); closure plotters → mc_based/opposite_sign/closure/,
full pT range; driver) → 13 plots → 14 rerun (no refit needed: every cell D20 uses is already fitted, census 2026-11-24) → USER.
Old D18 form-comparison closure plots → backup_retired_20261124/ (mv, no rm).

2026-11-23 (session "D15/D16 resume") D18 step 8 code DONE (compiled, unit tests: merge exact, fit on merged unit OK), step 9 file moves
DONE (3-|eta| SS/OS backup; 9-eta plots + ROOT products MOVED to plots/pbpb_trigger_efficiency/TO_DELETE_9_pair_eta_bin_20261123/ — the
agent's rm was blocked by the permission system, USER to rm; old closure form_comparison + closure-vs-centrality PNG ->
backup_retired_20261123/). NOW: driver STAGES="drfit closure" (steps 10-11).
2026-11-23 (session "D15/D16 resume") D18 PLAN (user decisions recorded in D18): step 8 code → 9 file moves → 10 plots → 11 closure +
failure census → USER (Scenario I/II). Files: dr_correction_cell_groups.h (2-|η| grouping), dr_correction_sample_cfg.h (centrality groups,
plot dirs), fit_dr_corrections.cxx / plot_dr_correction_fits.cxx / dr_correction_apply.h / FillPbPbMCTrigEffClosure.cxx, drivers
run_pbpb_overlay_mc_efficiencies.sh + run_dr_correction_fits.sh. pp untouched. Superseded the joint-rejection questions below.

2026-11-23 (session "D15/D16 resume") D16 questions (a) joint per-cell rejection, (b) 27 cross-centrality inconsistencies, (c) form
were asked again; the user answered "No preference" to all three. Recommendations offered: (a) joint S3+S4 → 1; (b) uniform → 1 in all
centrality classes; (c) expo_enh/expo_enh nominal, rp05/rp05 = form systematic. NOT implemented: waiting for an explicit go-ahead.

2026-11-23 (session "pbpb reco eff fine pT") DONE — D17: Pb+Pb pair reco eff on the pp fine low-pT pair-pT axis + ln-pT interp; all
reco-eff products + plots (6 ctr) regenerated, closures redone (user), code review APPROVED it.2, plot review APPROVED it.4 (Progress Log
2026-11-23). Stale `_ptfine` duplicates + `closure/pt_fine_interp/` deleted by the user (2026-11-23, verified 0 left). Nothing
propagated (no Pb+Pb consumer).

2026-11-16 (session "centrality shape comparison") DONE (Progress Log same date; /review-plot APPROVED it.4). Was: PLAN — user: show EXPLICITLY that the centrality dependence is not only a
normalization (motivates D11 centrality-binned fits vs "centrality-integrated × factor"). Fitted functions AS APPLIED, the 6 centrality
classes overlaid in every subplot + ratio pad ε(ctr)/ε(10–20 %) (flat ratio = pure normalization). Nothing refitted.
(a) Step 1 single mu4 (default form fermi_expu_wmin0p2_lmax15, AppliedFit): samples overlay MC (FitMCSinglesEffcy per ctr) and Pb+Pb data
    23/24/25/26 (form-study files, `_ctr<lo>_<hi>` objects); one PNG per (sample, charge, q·η group = Mu4FineQEta::SplitGroups), subplot per
    0.1 q·η bin. Macro plotting_codes/trig_effcy/pbpb_mu4/plot_pbpb_mu4_centrality_shapes.cxx.
(b) Steps 3 + 4 ΔR fits (overlay FULL, OS, nocorr = 3 |η^pair| cells, both D15 forms expo_enh / polyu_enh_rp05, D16 products): one PNG per
    (step, form, pair-pT bin), subplot per |η^pair| cell; accepted fits solid, rejected (DrCorrectionEvaluator: fit_ok 0 / GoF / C) dashed
    = ε_ΔR = 1 applied. Macro plotting_codes/trig_effcy/mc_based/plot_pbpb_dr_fit_centrality_shapes.cxx.
Output plots/pbpb_trigger_efficiency/mc_based/pbpb24_full_centrality_dependence/{step1_single_mu4/<sample>/ (since 2026-11-26: mu4_fine_q_eta/centrality_dependence/<sample>/), step3_cross_term_dr_fit/<form>/,
step4_single_mu4_dr_fit/<form>/}. Efficiency-result plots → /review-plot.

2026-11-16 ~13:00 (D16) steps 1+2 DONE (R10). WAITING FOR THE USER: (a) joint per-cell rejection (both steps → 1 if either fit rejected)?
(b) the 27 cross-centrality inconsistencies; (c) form choice. Then /review-analysis-code (D16 code) + /review-plot on the final set.

2026-11-16 ~02:45 (session "hijing dR fitting forms compr", D15): code + reruns DONE (drfit 6 ctr: logs pipelines/logs_pbpb_overlay_eff/
20261116_013537_overlay24; closure: 20261116_021809_overlay24); results R9. /review-analysis-code ESCALATED at it.2 (log
.claude/logs/review-analysis-code-20261116-013636-pbpb-dr-fit-only-d15.md): forward-cell fits pulled by low-N_eff points → closure 1.1–1.28 in
single cells. WAITING FOR THE USER: (1) a remedy for few-pair points (point-level N_eff rule / GoF screen / per-cell form) or accept;
(2) rp05 S4 p ≤ 0 handling; (3) the form choice. Then /review-plot on the D15 plot set. Not committed beyond the checkpoint commit.

2026-11-15 23:40 (session "pp cross term check", D14) DONE — pp cross term shows the SAME small-ΔR enhancement (R8). Code on branch
`pp_crossterm_check` (NOT merged: master has uncommitted sibling edits in the same files; opt-in only, nothing needs it).

2026-11-14 ~01:20 (session "hijing overlay efficiencies"): DONE — Autonomy Contract met (Progress Log "final reviews"). Doc stays
ACTIVE for: D13 (session "pbpb dR fit", running), user judgements D12 (reco-eff binning; resolved: D17) and the D10 interp noise / f(1) point,
template-fit 0–5 % stack normalization (user decision), and Remaining Work. Nothing propagated to yields / crossx / R_AA (user).

2026-11-14 (session "pbpb dR fit", D13) DONE — enhancement-form ΔR fits (expo_enh, polyu_enh, polyu_enh_rp05) on coarse far-ΔR points,
Steps 3 + 4, 6 ctr, 3 |η| + 9 η, both signs; code review APPROVED (it. 4), plot review PASS (it. 1); merged feda829; results R7.
OPEN for the USER: (1) which shape becomes nominal (recommendation: polyu_enh; rp05 if the 0.25–0.45 dip should be followed — it breaks
"plateau by 0.3"; optional: enforce f ≥ C on [0, R_p] for polyu_enh, plot review INFO 1); (2) point-level statistical rule for
far-ΔR points carried by 1–2 high-weight pairs (Kish N_eff ~ 1; e.g. drop/merge points with N_eff < N_min) — changes fit inputs;
(3) 3 |η| vs 9 η via the user's union closure; the closure/consumers (FillPbPbMCTrigEffClosure, DrCorrectionEvaluator) do not yet read
the new methods.

2026-11-14 (session "pbpb efficiencies plot"): DONE — 3-vs-9 ΔR comparisons (Steps 3, 4) + pp-layout closure plot sets, all 6 centralities
(Progress Log 2026-11-14). OPEN for the user: D10 interp noise / f(1) = last knot (review it.1 CRITICAL), p ≤ 0 counter in the filler.

2026-11-14: coarse-vs-fine pair-pT reco-eff comparison + strict AND split ptfine closures DONE (Progress Log); awaiting the user's binning judgement (D12) — resolved: D17 (2026-11-23).

2026-11-12 ~18:45. DONE: audit (R1), NTP fixes (D1/D4/D5), pbpb26 T&P refill, data23/24/25 form study (data26 running).
Code since: dr_correction_sample_cfg.h FULL-overlay `ctr_file_suffix` = the tag for EVERY bin (bin 0 → `_ctr0_5`; TEST/pp
unchanged; pp session informed + agreed); run_mc_trigeff_round7.sh `label_of` follows (OVL_CTR_TAG).
RUNNING: Condor 43 (NTP, ~16/30 done), data26 form study.
NEXT (in order):
1. hadd 5 modes (NEWER_THAN stamp) → sanity (cfgset_counts vs merging-record snapshot, w_b, entries).
2. Overlay Step 1 per centrality: FillMCTrigEffHists("overlay", false, true, ..., 24, k) k = 0..5 (Step-1 hists only).
3. Overlay MC form study (fit_pbpb_mu4_forms "overlay", mc_input = DrCorrHistFile pattern) + D28 check: overlay MC vs Pb+Pb data
   in q·η < −1.8 at low pT → ASK the user whether the pp forward exclusion applies to the overlay.
4. Rank data + MC → top two; switch Mu4FineQEta::UsedForMC / UsesDefaultForm to include "overlay" (Tight) if the best form is the
   pp default (expu) → FitMCSinglesEffcy overlay per ctr; Pb+Pb data production fit (SingleMuEffcyPtTurnOnFitter PbPb, 0.1 q·η,
   best form) per year; plots (best two) for data + MC.
5. Step 3 per ctr (FillMCTrigEffHists do_step3) → fit_dr_corrections per ctr (needs a ctr argument) → new Pb+Pb union closure
   macro (ε1+ε2−ε1ε2ε_ΔR^cross, ε_ΔR^single ≡ 1) → plots.
6. Reco eff: RDF overlay hist filling (FULL) → statistics per 3D cell × centrality (coarse vs fine pT) → migration/builder/plots
   per ctr → strict/split closures + rw prior (D6, Pb+Pb data per centrality).
