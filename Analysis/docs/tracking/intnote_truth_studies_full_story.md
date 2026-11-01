# IntNote truth-level studies section: full story (mass window, cleanness, proxy subtlety)

Mode: **IMPLEMENTATION**. Opened 2026-10-28.

## Objective
Rewrite `IntNotes/tex/truth_level_studies.tex` so that it stands on its own as the full generator-level
story of the single-b dimuon signal (user, 2026-10-28):
1. flavour- and origin-categorised truth mass THStacks (SS and OS) motivate the fiducial mass window and
   show the cleanness of the signal;
2. an illustrative single-b truth mass plot (0–4 GeV) in 4 log pair-pT bins 9–150 GeV with dashed lines at
   the window and the mass-window-only acceptance per bin in the legend (illustrative, NOT the final A_sig);
3. advantages over the Run 2 single-HF-muon measurement (kinematic control via R_pair; flavour-unambiguous,
   low-background signal without a b/c template fit);
4. the two new proxy plots (2D with TProfile; R_pair in b-hadron pT bins) and the b-hadron-pT dependence of
   R_pair, which matters for interpreting the pair-pT dependence of R_AA;
5. any further detail needed for a complete story.

## Physics Procedure
1. **Motivation.** The truth section must justify, from generator level alone, why the observable is the
   single-b OS dimuon pair in 1.08 < m < 2.9 GeV, differential in pair pT, and what pair pT means physically.
2. **Quantities.** (a) dσ/dm per flavour / origin category, SS and OS, truth signal region MINUS the mass
   window: pair pT > 9 GeV, |η^pair| < 2.2, both muons pT > 4.5 GeV, |η| < 2.4 (NTuple-stage truth fiducial),
   NO gap cuts (user 2026-10-28). (b) Single-b OS dσ/dm (unit area per bin) in the 4 log pair-pT bins
   (`ParamsSet::pair_pt_coarse_bins_4bin` = every second edge of `pair_pt_coarse_bins`; user-specified for
   this plot), |η^pair| < 2.2; A_m(bin) = N[window]/N[all masses] = the interim A_sig^mass of
   `signal_acceptance_mass_window.md` (`SignalAcceptanceDefinition::NumExpr/DenomExpr`), η^pair-integrated.
   (c) R_pair = pT^pair / pT(last b hadron) and its dependence on pT^b (macro `plot_pair_pt_proxy_b_hadron.cxx`).
3. **Sample.** Central Pythia8 5.36 TeV truth-only sample (ATLHI-596; 4 isospin beams, nPDF), NTuple-processing
   output `muon_pairs_pythia_5p36TeV_no_data_resonance_cuts.root` (trees sign1 = SS, sign2 = OS), per-pair
   `weight` (nb). Categories = NTuple branches `muon_pair_flavor_category` / `muon_pair_origin_category`.
4. **Negative constraints.** A_m is NOT the final signal acceptance (no muon-cut factor, PD4 pending; B→J/ψ
   generator dependence R4 open) — the note must say so. No gap cuts. No re-invented binning. No private sample.

## Design Decisions
- D1 (user 2026-10-28): new note-grade stacks in the truth signal region minus the window (not the existing
  all-pair-pT plots, not the gap-cut `_sigsel` hists); both flavour and origin stacks.
- D2: origin stack = 7 open-HF origin categories + single b + resonances + "other pairs" (the complement), so
  each stack sums to the total in the region (the existing plotter silently omitted the complement).
- D3: new macro `plotting_codes/pythia_plotting_codes/plot_truth_mass_window_motivation.cxx`, outputs under
  `.../plots/truth_level_studies/mass_window_motivation/`; existing macros/plots untouched.

## Implementation Plan
1. Macro + 3 PNGs (flavour stack, origin stack, single-b mass in pair-pT bins) — /review-plot. [DONE, APPROVED it. 2]
2. Note rewrite (+ manifest entries for 5 new figures) — /review-note. [DONE, APPROVED it. 3; required the truth NTuple rerun D4]
3. /sync-note-figures, /compile-note, commit. [DONE]

## Progress Log

### Step 1 (2026-10-28) — macro + plots produced; /review-plot APPROVED iteration 2
- Review log `.claude/logs/review-plot-20261028-151517-truth-mass-window-proxy.md`. It.1 fixes: OS stack y range
  = 1.5 x stacked max below 2.9 GeV (J/psi bin off scale — caption must say so); A_m defined in legend header;
  explicit ParamsSet-built selection headers; kViridis on 2D maps; pT^b bins from pair_pt_coarse_bins_4bin.
  The proxy macro (`plot_pair_pt_proxy_b_hadron.cxx`, two new plots) was amended too; all 6 of its PNGs re-rendered.
- Reviewer finding for the note text: the pT^pair>9 threshold (R > 9 GeV/pT^b) sculpts the low-R edge of the
  first THREE pT^b bins (edges ~0.49, ~0.25, ~0.12-0.24), so much of the <R> fall 0.698→0.422 is selection-driven.
- `plotting_codes/pythia_plotting_codes/plot_truth_mass_window_motivation.cxx` →
  `/usatlas/u/yuhanguo/usatlasdata/dimuon_data/plots/truth_level_studies/mass_window_motivation/`
  {truth_minv_flavor_stack, truth_minv_origin_stack, single_b_minv_in_pair_pt_bins}.png + mass_window_numbers.txt.
- Pre-check (scratch chk_cat.C): `from_same_b` ≡ flavour single b (OS weight 8.1607 nb = A_sig den 8.16069).

### Step 2 (2026-10-28) — note drafted; /review-note it.1 FAIL → truth NTuple rerun
- `IntNotes/tex/truth_level_studies.tex` rewritten; 5 figures added to `figure_manifest.yaml`; copy-sync done (4
  out-of-scope STALE figures of other sections restored to their committed copies, provenance marked STALE); builds
  clean (54 pp). Review log `.claude/logs/review-note-*-truth-studies-full-story.md`.
- it.1 CRITICAL: the central truth NTuple (2026-09-09) predates 6cca311 (2026-10-16 enum-shadowing fix) → b+c pairs
  stored as flavour 1 "resonance + other μ" (SS 9.1 % = 6.7 % + b,c 2.4 %). **D4 (user 2026-10-28): rerun the central
  5.36 TeV truth NTuple** (`pipeline_pythia_truth.sh nonprivate_5p36`, Condor cluster 39, overwrites nominal
  muon_pairs/histograms; old files backed up in `.../pythia_5p36TeV/pre_flavfix_backup_20261028/`). After it: compare
  per-category weights (only 1↔5 may move) and A_m/A_sig (AMI-code changes since 09-09, e.g. 7e8c837, must not shift them),
  rerun plot_truth_mass_window_motivation.cxx + proxy macro, re-sync, update res+other/b,c numbers.
- it.1 WARNINGs fixed in text: resonance list = code resonance_ids (ρ,η,ω,η′,φ,J/ψ,Υ; ψ(2S) via %10000) incl. Dalitz;
  SS is not a direct OS-background estimate (b,b 0.401 vs 0.207 nb; c,c 0.290 vs 0.002 nb, g→cc̄ OS-only); threshold
  edges for all 4 pT^b intervals; mass-peak shift = selection + pT^pair binning of a falling spectrum, not separated.

### Step 2c (2026-10-31) — cluster 39: kn1 HUNG (NFS) → local-copy rerun of kn1
- Cluster 39: kn0/2/3/4/5 done 10/28 in 11-25 min (outputs 2026-10-28 19:2x-19:38); kn1 held at the 3-day limit
  (220 MB, log stopped after printing the /pnfs input dir). `dd` test: pn_pTH14_24 over NFS times out (>300 s), nn/np/pp
  ~20 s. Pipeline EXIT=1 before hadd → nominal combined/RDF files untouched. condor_rm 39.
- Workaround (opt-in, default unchanged): `PythiaAlgCoreT::truth_centrprod_input_dir_override` (env
  `PYTHIA_TRUTH_LOCAL_INPUT_DIR` in run_pythia_truth_kn.sh; throws on a missing copy). kn1 inputs copied via xrdcp to
  `/usatlas/u/yuhanguo/usatlasdata/pythia_truth_full_sample/local_copy_kn1_20261031/pythia_5p36TeV/` (4 beams, 51.5 GB);
  sizes + adler32 == server (nn 89e59c4f, np 6bb05c29, pn 0f6efece, pp f66f3dda). Guard test OK. kn1 run interactively
  from the copies; /review-analysis-code running. Next: SKIP_CONDOR=1 pipeline (hadd, RDF, plots) → compare vs
  `scratchpad/cmp_old.txt` (old: SS flav1 1.06794 / flag 0.397644; OS flav1 1.09102 / flag 0.396016; A_m 0.749335).

### Step 3 (2026-10-31) — DONE
- kn1 from local copies (/review-analysis-code APPROVED it.1, log `.claude/logs/review-analysis-code-20261031-192216-truth-local-input-override.md`):
  3 563 400 entries, AMI nPDF DSIDs 802758/802765/802771/802777. `SKIP_CONDOR=1` pipeline EXIT=0 (hadd 19:44, RDF 19:46,
  categorized plots). Old/new NTuple: totals identical (SS N 1515680 W 7.57161; OS N 5827402 W 32.6857 nb); flavour 1 =
  resonance_contaminated flag exactly (SS 0.397644, OS 0.396016); flavour 5 b,c SS 0.670293, OS 0.695009 (was 0); all other
  flavours and A_m 0.749335 identical → the AMI-code commits since 09-09 moved nothing.
- Flavour stack redrawn (origin stack byte-identical); note numbers updated (SS res+other μ 6.7 % + b,c 2.4 %; OS 0.2 % + 0.06 %).
- /review-note APPROVED iteration 3 (log `.claude/logs/review-note-20261028-153019-truth-studies-full-story.md`); two
  INFO edits after PASS, rebuild clean. Note 54+ pp, no undefined refs/overfull boxes. Figures synced; 5 figures of
  OTHER sections (trigeff_pbpb23_turnon_ctr0_5_muplus, trigeff_singles_mc_vs_data_muplus, recoeff_pp24_rb_vs_{pair_eta,pair_pt,mass})
  kept at committed copies (STALE in provenance; their sources changed, text not re-reviewed); 2 trigger ε_ΔR figures MISSING-SOURCE (pre-existing).
- Left on disk for the user (deletion declined): `/usatlas/u/yuhanguo/usatlasdata/pythia_truth_full_sample/local_copy_kn1_20261031/` (51.5 GB),
  `.../pythia_5p36TeV/pre_flavfix_backup_20261028/` (old NTuple + RDF hists, 2.7 GB).

## Results & Observations
- **OS window composition** (truth signal region, 1.08<m<2.9): single b 85.9 %, b,b (two b hadrons) 5.6 %,
  c,c 4.1 %, γ→μμ 2.5 %, resonances 1.6 %, resonance + other μ 0.3 %. By origin: GS-FSR 8.7 %, FE 0.6 %,
  GS-ISR 0.3 %. σ_window OS 7.1186 nb, SS 0.2325 nb (SS = 89.1 % b,b; 79.1 % GS-FSR); OS non-single-b 1.0034 nb.
- **A_m** (single b, |η^pair|<2.2): 0.7542±0.0005 (9–18.2), 0.7342±0.0009 (18.2–36.7), 0.7105±0.0024
  (36.7–74.2), 0.7146±0.0057 (74.2–150); all >9 GeV 0.7493 (= R1 of signal_acceptance_mass_window.md).
  Fraction above 4 GeV ≤0.18 %. Mass peak shifts down with pair pT (≈2.0 → ≈1.6 GeV).
- **★ B→J/ψX→μμ is NOT single b in the Pythia NTuple**: J/ψ daughters get parent_group=resonance_decay and
  `HFMuonPairAnalysis()` (sets from_same_b) runs only if both muons are HF (`PythiaTruthExtras.c` ~1590) →
  flavour = resonances. The single-b mass shape has no J/ψ peak. ⇒ the "J/ψ [3.0,3.2] 3.1 %" in
  signal_acceptance_mass_window.md R1 is single-b CONTINUUM, and R4's POWHEG 31 % vs Pythia 3.1 % is a
  TAGGING-CONVENTION difference (POWHEG tags them b_to_c, R4), not a generator BR difference. Reported to user.
- **R widths** (single b, signal selection incl. window; scratch chk_Rwidth.C): pair ⟨R⟩ 0.5556, RMS 0.1386
  (rel 0.250); leading μ 0.3349 / 0.1013 (0.303); subleading μ 0.2240 / 0.0681 (0.304).
- **R vs pT^b** (proxy macro, 4 log pT^b bins): ⟨R_pair⟩ 0.698, 0.554, 0.462, 0.422 — opposite trend to
  ⟨R_pair | pT^pair⟩ (0.539 → 0.678): conditional means under a steeply falling spectrum + thresholds.
- Bib keys: HION-2019-58 (2109.00411, 5.02 TeV R_AA), HION-2019-11 (v_n), HION-2015-06 (2.76 TeV).

## Remaining Work
None for this doc. Follow-ups outside its scope: other-section STALE figures; R4 B→J/ψ convention (signal_acceptance_mass_window.md).

## Latest Stage
(cleared — DONE 2026-10-31)
