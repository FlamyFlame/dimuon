# Pb+Pb reco efficiency: data-driven truth η^pair reweighting of the HIJING-overlay MC per N_trk^{HI Tight} class (study)

**Created:** 2026-12-10 · **Mode:** Implementation (study; applied ε^reco untouched) · Session "pbpb pair eta reweight ntrk".
Parents: `pp_reco_eff_pair_eta_reweighting.md` (the pp procedure, D6–D13, R10 P-spline), `pbpb_reco_eff_ntrk_binning.md` (N_trk
classes, §4), `pbpb_overlay_full_efficiencies.md` (trigger chain D29).

## Decision 2026-12-16 (USER, final): NO η^pair reweighting of the reco efficiency
We do not reweight the η^pair distribution for the reconstruction efficiencies, neither for pp nor for Pb+Pb.
- Data and MC η^pair distributions do differ systematically in the gap areas, but muons in these areas are already cut
  away, so the difference does not affect the analysis.
- Outside the gap areas (the η^pair regions we study) there is no systematic difference, only statistical
  fluctuations. A reweighting factor derived from them would carry the fluctuations into the analysis.

Consequences: the study below is not applied to the Pb+Pb ε^reco, and its statistics options are not pursued. No code
or output changes. Full record: `pp_reco_eff_pair_eta_reweighting.md` §Decision 2026-12-16.

## Objective
User 2026-12-10: apply the pp η^pair reweighting procedure to Pb+Pb, per N_trk^{HI Tight} class (10 classes,
`PbPbRecoEffNtrkBins.h`) × the pp reweighting pT groups. Concern: statistics per (N_trk, pT) cell. Deliverables:
1. two tables: statistics per (N_trk class, pair-pT group) in Pb+Pb 2024 data and in the HIJING overlay MC;
2. two tables: statistics per pair-pT group in pp24 data and pp24 MC;
3. the reweighting per N_trk class with piecewise pol0/pol1 smoothing (pp `rw_smooth`) and P-spline smoothing (pp `rw_pspline`);
   no KDE, no low-pT interpolation (`rw_interp`). Study only: no ε^reco re-derivation, no crossx.

## Physics Procedure (AUTHORITATIVE; = pp §2–§3 per N_trk class k, deviations marked)
1. **Motivation** (pp §1): ε^reco_j averages ε(η^pair) inside a coarse cell with the MC truth η^pair shape; the gap structure makes
   a data/MC shape difference bias ε_j. In Pb+Pb the ε^reco is binned in N_trk^{HI Tight} classes, so the shape is compared per class.
2. **Weight:** w_k(pT^t, η^t) = N_{k,g} · S_{k,g}(η^t), g = pp pT group (pair_pt_coarse_bins, bins ≥ 4 merged: 9–12.8, 12.8–18.2,
   18.2–25.8, 25.8–36.7, 36.7–150 GeV), η^t = SIGNED truth η^pair; N_{k,g} from Σ_{T∈k,g} w·weight = Σ_{T∈k,g} weight.
3. **Data target D_{k,g}(η):** Pb+Pb **2024 only** (USER 2026-12-10), RDFBasedHistFillingPbPb crossx selection (Tight, FCal 0–80 %
   centrality acceptance, signal cuts incl. gap cuts), weight × w_trig, reco η^pair on the 0.1 axis, event class = pair-level
   ntrk_HItight ∈ class k. w_trig = the existing 2026-12-07 target = **D29 nominal fits** (USER 2026-12-10; crossx still on frozen 12-03;
   revisit when the Pb+Pb trigger is final). File: `dimuon_data/pbpb_combined_reco_eff_rw/pair_eta_smoothness_pbpb24_single_mu4.root`
   (`h_pair_eta_fine_trig_ntrk<lo>_<hi>_pt<k>`), no lumi factor (shape only).
4. **MC reference M_{k,g}(η):** FULL overlay, RECO-SEEDED ntuple (`..._reco_seeded_cfgset_b0to12.root`, sign2), **both muons
   reco_prov = real_pythia** (USER 2026-12-10; deviation from pp D2 "all reco OS pairs": HIJING-matched / hadronic / fake muons carry
   the Pythia event weight, which gives them no physical rate), Tight + the same reco signal selection string as the data, weight ×
   OverlayEvGeo factor (tag `frozen20261125_sumkde_full`, reco N_trk chain DD5) × SF1·SF2 (SF_2024, as ε^{reco,SF} and pp D1), no
   trigger, no centrality cut (the N_trk class replaces it, as ε^reco). Class = pair-level ntrk_HItight.
   Truth T_{k,g}: truth-seeded FULL NTP (sign2), inT (truth signal region, truth (pT, η^pair, m) in the ε axes), same event weight.
5. **Ratio / classes / min-stat / smoothing:** pp §3c–f verbatim per (k, g): r = D/M (unit area), σ_r/r = √(1/N_eff^D + 1/N_eff^M);
   GAP bin if (M/T)/75th pct < 0.8; merge inside a region until σ_r/r ≤ 10 %; plateaus split at adjacent > 2σ; pol0/pol1 (p > 0.05)
   = **piecewise smooth**; **P-spline** = pp R10 (`pair_eta_reweight_pspline.h`, (λ, ρ) by AIC on the raw 0.1 ratios).
6. **Negative constraints:** no ±η fold; never w = 1 for low statistics; never re-invent pT / η^pair / N_trk axes (read
   ParamsSet / PbPbRecoEffNtrkBins.h); no HIJING muons in M; never overwrite pp products; nothing applied to ε^reco / crossx.

## Design Decisions
- DD1 (USER 2026-12-10) MC reference = Pythia-real pairs only (both muons real_pythia).
- DD2 (USER 2026-12-10) data = Pb+Pb 2024 only (overlay = 2024 conditions); tables show 2024.
- DD3 (USER 2026-12-10) data w_trig = existing D29-filled 2024 target (no refill).
- DD4 (agent) pT groups = the pp reweighting groups (user: "same coarse pair pT binning as pp").
- DD5 (agent) the pp builder `build_pp24_pair_eta_reweight.cxx` is included (its `rw::` core + `ps::FitGroup`), not edited
  (shared file, uncommitted edits of another session); a new Pb+Pb builder loops over N_trk classes.

## Implementation Plan
1. MC ref filler `plotting_codes/reco_effcy/reco_binned/fill_overlay_fullsim_pair_eta_reweight_ref.C` (§4) →
   `<overlay FULL>/reco_eff/pair_eta_reweight/pair_eta_reweight_ref_hijing_overlay_pbpb24_full_ntrk_tightWP.root`. Review: /review-analysis-code.
2. Statistics tables macro (deliverables 1–2) → txt in the data area. 
3. Builder `build_pbpb24_pair_eta_reweight_ntrk.cxx` (§5) → weights per (class, version) + one PNG per (class, version)
   (2 versions × 10 classes) + report. Review: /review-plot (study plots of a correction input).

## Progress Log
(append-only)
- 2026-12-10 step 1 DONE: `fill_overlay_fullsim_pair_eta_reweight_ref.C` (test 200k entries in scratch, then full) →
  `<overlay FULL>/reco_eff/pair_eta_reweight/pair_eta_reweight_ref_hijing_overlay_pbpb24_full_ntrk_tightWP.root`: crossx reco sel
  414 938 OS pairs, Pythia-real 405 080 (97.6 %), truth T 917 279.
- 2026-12-10 step 2 DONE: `table_pair_eta_reweight_stats.cxx` → `<overlay FULL>/plots/reco_eff_pair/tight/pair_eta_reweight_ntrk/
  pair_eta_reweight_input_statistics_tightWP.txt` (4 tables + 2023–26 summed reference).
- 2026-12-10 step 3 DONE: `build_pbpb24_pair_eta_reweight_ntrk.cxx` → weights `<overlay FULL>/reco_eff/pair_eta_reweight/
  pair_eta_reweight_weights_hijing_overlay_pbpb24_full_ntrk<lo>_<hi>_tightWP_{rw_smooth,rw_pspline}.root` (20 files, evaluator format,
  read back for the plots), 10 PNGs `<overlay FULL>/plots/reco_eff_pair/tight/pair_eta_reweight_ntrk/pair_eta_reweight_ntrk<lo>_<hi>_tightWP.png`
  + `pair_eta_reweight_ntrk_report_tightWP.txt`. Reviews (/review-analysis-code, /review-plot) DEFERRED until the user decides whether
  the Pb+Pb reweighting goes ahead in this form (same precedent as the pp KDE / P-spline studies).

## Results & Observations
- R1 STATISTICS (Tight; cell = N raw (N_eff)). Pb+Pb 2024 data is the limiting sample: 30.5k pairs in total, per (N_trk class, pT
  group) N_eff ≈ 1000–2000 (9–18 GeV), 360–730 (18–26), 120–220 (26–37), 44–105 (37–150 GeV) → per 0.1 η^pair bin ≈ 25–45 / 9–17 /
  3–5 / 1–2.5 pairs, i.e. σ_r/r ≈ 20 % / 30 % / 50 % / ≥ 70 % per bin. Overlay MC N_eff per cell 1.4k–12k (9–18 GeV), 360–1.5k
  (≥ 26 GeV); ≈ 2–10× data. Compare pp24: data N_eff 174k / 182k / 75k / 22k / 5.3k, MC 164k / 177k / 88k / 33k / 18k per group — a
  single Pb+Pb (class, group) cell has ~100–200× less data than the pp group. Pb+Pb 2023–26 summed: 245k pairs (8.1× 2024).
- R2 PIECEWISE SMOOTH: min-stat merging (σ_r/r ≤ 10 %) collapses 44 bins to 7–24 points per cell; 1–12 regions per cell FAIL the
  10 % criterion as a whole (kept as one raw point); no plateau breakpoints anywhere (nothing is 2σ significant). At ≥ 25.8 GeV
  the weight jumps between 0.4 and 2 region to region (noise). Gap classification (A = M/T) is itself noisy at ≥ 25.8 GeV in the
  high-N_trk classes (MC N_eff 350–900): many spurious one-bin "gap" regions.
- R3 P-SPLINE: AIC picks λ at/near the scan maximum (1e5–1e6, EDF 2–3 ≈ a straight line) in most cells, i.e. the data support no
  structure beyond a linear trend; a few cells pick low λ (EDF 6–14) and wiggle by ±30–50 % (e.g. 2550+ class, 25.8–36.7 GeV).
  N_g(P-spline) = 0.94–1.46 (mostly > 1.02) vs N_g(piecewise) = 0.90–1.06 (pp: 0.993 vs 0.992): the P-spline fits RAW 0.1-bin ratios with σ_r ∝ r
  (Neyman χ²), which biases the fit low when per-bin counts are O(1–10) (downward fluctuations get smaller errors). Global level
  is restored by N_g, but the bias is larger where the statistics are lower (gap regions, high pT) → shape bias. The pp procedure
  is not designed for this statistics regime.
- R4 Physics hint: the low-pT (9–18 GeV) cells, where statistics are adequate, show a broad data/MC shape in the most central
  classes (e.g. N_trk ≥ 2550, 9–12.8 GeV: ≈ 0.8 at |η^pair| > 1.5, ≈ 1.25 at 0 < η^pair < 0.8), consistent in sign with the open
  overlay reco-match deficit ((η,φ)-localized, `project_overlay_full_reco_match_deficit`). Not quantified.

## Remaining Work
- → USER: statistics are insufficient for 10 N_trk classes × 5 pT groups with 2024 data alone (R1–R3). Options: fewer N_trk classes
  for the weight only (ε^reco keeps 10), all Pb+Pb years summed (8×), fewer pT groups, or a Poisson-likelihood P-spline (fixes R3
  bias). Then reviews + possible ε^reco application.

## Latest Stage
2026-12-16: CLOSED by the user decision above (no reweighting).
2026-12-10: steps 1–3 DONE (R1–R4); AWAITING USER on the statistics options (Remaining Work). Reviews deferred.
