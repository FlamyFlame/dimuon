# Systematics plan — pp cross-section and R_AA (prep, no code)

**Mode:** Implementation (prep stage). **Created:** 2026-11-02.
**Companions:** `docs/systematic_uncertainties.md` (registry: WHERE inputs live + measured sizes — update it
when a source below is evaluated), `docs/roadmap_tasks/task_08_systematics.md` (variation-framework design:
`_syst_<source>_<updown>` outputs, ratio + smoothing plotter), `docs/muon_wp_registry.md`,
`docs/signal_selection_change_impact.md` (blast radius of any cut variation).
**Reviewer rules:** variation code → `/review-analysis-code`; per-source ratio plots and summary tables →
`/review-plot` (they are result plots); pipeline driving the variations → `/review-pipeline`.

## Objective

Fix the list of systematic sources for (1) the pp24 differential single-b dimuon cross-section and (2) the
Pb+Pb/pp R_AA, with, per source, the evaluation method and how it combines (across sources, and between pp
and Pb+Pb in the ratio). This is the plan the evaluations will follow; the trigger- and reconstruction-
efficiency sources will be evaluated next with the user's additional samples.

## Physics Procedure

### 1. Motivation
Every correction in the chain (§2) is either measured with finite precision, modelled by MC, or chosen among
defensible alternatives. A systematic quantifies how much the final dσ/dX and R_AA move when that input is
moved within its knowledge. In R_AA, inputs common to pp and Pb+Pb partly cancel; the method must keep that
cancellation (vary both coherently) and must not invent it where the inputs are independent.

### 2. Top-level equations (current method, `analysis_overview.md` §4)
```
dσ_pp/dX |_k = 1/(L_pp ΔX_k) · 1/A_sig(k) · Σ_{j∈k} N^sig_j / ε^{reco,SF}_j
N^sig_j      = template-fit signal yield in reco cell j of the trigger-weighted (w_trig = 1/ε_trig^pair) OS pairs
R_AA(X, c)   = [ 1/(N_evt(c) ⟨T_AA(c)⟩) · dN_PbPb/dX ] / [ dσ_pp/dX ],  N_evt(c) = f_c · σ_PbPb · L_PbPb
```
- X = pair p_T (16 bins of `ParamsSet::pT_bins_150`) inside the coarse η^pair cells
  (`CommonEffcyConfig::pair_eta_proj_ranges_coarse_incl_gap`); c = centrality class.
- j = 3D reco cell (pair p_T on `pair_pt_reco_effcy_bins`, η^pair, m_μμ); ε^{reco,SF}_j = 1/C_j bin-by-bin
  (reco eff + migration + gap acceptance), SF-corrected, ln p_T-interpolated.
- ε_trig^pair: pp24 2mu4 HYBRID (ε₁^nc ε₂^nc ε_ΔR for pair p_T < 74.24 GeV; ε^pair_MC·SF₁SF₂ above);
  Pb+Pb mu4 union ε₁+ε₂−ε₁ε₂ (no correlation term, placeholder).
- A_sig = truth signal-region fraction (mass window + single-muon p_T/|η| cuts) of single-b OS pairs in the
  measured range (pair p_T > 9, |η^pair| < 2.2).
- L_pp = 395.836 pb⁻¹ (2mu4, v144 GRL); Pb+Pb: σ_PbPb (7.8 b, unvalidated), f_c, L_PbPb per year,
  lumi-weighted year combination; ⟨T_AA⟩ (2023 Glauber placeholder for all years).

### 3. Per-source method (the source list; §4 = how they combine)
Notation: **V** = vary the input, rerun the affected stage(s) to the final observable, δ = ratio − 1 per bin.
"R_AA treatment": **corr** = vary pp and Pb+Pb coherently and take δ of R_AA itself (partial cancellation);
**uncorr** = δ_pp and δ_PbPb added in quadrature; **PbPb-only** / **pp-only** = enters one side only.

**A. Normalization (global, bin-independent → shown as boxes, not in point-by-point bands)**
| # | Source | Evaluation | R_AA |
|---|---|---|---|
| A1 | pp luminosity | official pp-ref 2024 LUCID uncertainty (placeholder #5; Run 2: 1.6 %) | pp-only, global |
| A2 | ⟨T_AA⟩ | official Glauber-variation uncertainty per centrality class (atlas_centrality_2023; Run 2 HF-µ: 0.9–4.6 %) | per-c global box |
| A3 | N_evt: σ_PbPb, L_PbPb, f_c | σ_PbPb and L_PbPb enter R_AA through N_evt = f_c σ_PbPb L_PbPb (current method); take official uncertainties. **Suggestion:** use the centrality-note σ_PbPb/MB efficiency and check N_evt against the MB-stream event count; σ_PbPb·⟨T_AA⟩ correlation must come from the same Glauber variation | PbPb-only, global |
| A4 | Centrality definition | shift the FCal ΣE_T thresholds by the MB-efficiency uncertainty (ATLAS standard ±1 %-ish, from the centrality note), refill yields, recompute f_c and ⟨T_AA⟩ consistently | PbPb-only, per c (largest peripheral) |

**B. Trigger efficiency**
| # | Source | Evaluation | R_AA |
|---|---|---|---|
| B1 | ε^nc data T&P statistics | toys: fluctuate the T&P (p_T, q·η) points within stat errors, refit/re-stitch, rerun weights; RMS of the crossx per bin (better than fit-parameter ±1σ, which ignores the interpolation region) | uncorr (pp 2mu4 data vs PbPb mu4 data, independent samples) |
| B2 | ε^nc method | (i) T&P definition: tag requirements, probe ΔR > 0.8 threshold, OS vs SS probes (fake-probe contamination); (ii) low-p_T stitch: interpolation vs fit, blend window 6–8 GeV moved; envelope of (i), quadrature with (ii) | uncorr |
| B3 | ε_ΔR correlation correction (pp, MC) | (i) fit form expo/poly/interp; (ii) plateau window [2,3.5] vs [1,4] (already stored, registry §1a); (iii) coarse vs fine (`_ptfine`) cells; (iv) residual MC closure non-closure (`mc_trig_eff_closure.md`); (v) MC/data second-leg mismatch (registry §1b) — evaluate with the new samples: data-driven ΔR check on close-by pairs where possible. Envelope within (i)+(iii), quadrature across (i)–(v) | pp-only |
| B4 | High-p_T single-value pair ε (pp bins 7–8) | MC stat of ε^pair_MC (binomial/bootstrap); SF₁SF₂ ±1σ; merged-cell and SS-on-OS temporaries vs the requested high-p_T / SS-filtered MC; discontinuity at 74.24 GeV (compare hybrid vs ΔR method in bin 6/7) | pp-only |
| B5 | Pb+Pb missing correlation term | union without ε_ΔR vs overlay-MC true trigger efficiency (closure on HIJING overlay, per centrality); non-closure → systematic | PbPb-only |
| B6 | Trigger-eff centrality dependence (PbPb) | T&P ε^nc split in centrality vs integrated; difference if significant | PbPb-only |

**C. Reconstruction efficiency / detector correction (3D bin-by-bin)**
| # | Source | Evaluation | R_AA |
|---|---|---|---|
| C1 | MC statistics of C_j | bootstrap (Poisson-weight replicas) of the fullsim sample → replica C_j → RMS of result; one shared replica set for all MC-derived inputs keeps their correlations | pp: pp-only; PbPb overlay: uncorr. (Placeholder anchoring makes it **corr** today — artifact, note it) |
| C2 | Data/MC muon SFs | MuonEfficiencyScaleFactors systematic + stat variations (WP-matched), each ±1σ, legs coherent; plus p_T < 5 GeV prescription (nearest slice vs SF = 1, already defined) and SF period (2022 vs 2024 release, registry/roadmap Q2.7) | corr where the same SF set serves both systems |
| C3 | Prior (truth-shape) dependence of C_j | reweight MC truth (p_T, η^pair, m) to the corrected data (1–2 iterations), recompute C_j; also POWHEG-shaped truth | corr if both use reweighted pp-like priors; else uncorr |
| C4 | Within-cell η^pair shape | already defined (overview §4c, |δ| ≤ 5 % central low-p_T) | pp-only (until overlay has its own) |
| C5 | ε^reco interpolation | ln p_T interpolation vs cell-wise; fine vs coarse axis | corr-ish (same method both sides) |
| C6 | Close-by pair reconstruction | MC-only effect (shared hits, ambiguity); validate with the user's additional samples (e.g. data vs MC in ΔR-dependent ratios, or J/ψ/low-mass pairs); assign residual data/MC difference vs ΔR or m | corr (detector) |
| C7 | Pb+Pb overlay ε (once replacing the placeholder) | MC stat (C1), HIJING occupancy modelling: reweight overlay FCal/N_ch to data per class; vertex-z mixture (placeholder #12); centrality mapping MC↔data | PbPb-only |
| C8 | Placeholder Pb+Pb ε (until C7) | C_Run2 centrality ratio: Run 2 vs Run 3 occupancy — large, provisional; mark R_AA preliminary rather than inventing a number | PbPb-only |

**D. Muon momentum and working point**
| # | Source | Evaluation | R_AA |
|---|---|---|---|
| D1 | Momentum scale & resolution | MCP calibration variations (ID, MS, scale, sagitta) on MC reco muons → recompute C_j (p_T steeply falling + 4.5 GeV threshold + mass-window edges). Check first whether the skim stores the variations; else smear/shift by MCP numbers. Run 2 HF-µ: 1–3 % | corr |
| D2 | WP Tight ↔ Medium | rerun FULL chain with Medium (trig ε, reco ε, SF, template fit) — every site in `muon_wp_registry.md`. It is a consistency test; overlaps C2 → apply a Barlow significance test and assign only the significant part (Run 2 dimuon assigned it outright: 0.5–2 %) | corr (same WP both) — but fake fraction differs in Pb+Pb, so take δ of R_AA |

**E. Signal extraction (template fit, `template_fit_analysis_decisions.md`)**
| # | Source | Evaluation | R_AA |
|---|---|---|---|
| E1 | Combinatorial template | mixed-event vs SS-based (k factor) normalization; mixing-class definition | uncorr (data-driven per system) |
| E2 | Fake / hadronic templates | Δp/p-template-based fake yield vs MC fake fraction; fake rate ±X % (Run 2 HF-µ: ±20 %); fake–fake weight choice (TF open item) | uncorr (different underlying event) |
| E3 | Physics-background shapes (g→QQ̄, FEX) | Pythia vs POWHEG+Pythia-stitch; vary g→QQ̄ fraction; float vs fix components | corr (same MC templates; vary coherently) |
| E4 | Signal template shape | Pythia vs POWHEG single-b shape; B→J/ψ fraction | corr |
| E5 | Fit configuration | mass binning 26 vs 13 bins; fit range edges; envelope | uncorr (fit stat-like) |
| E6 | Template MC statistics | toys fluctuating template bins | uncorr |

**F. Signal acceptance A_sig (pp cross-section only)**
| # | Source | Evaluation | R_AA |
|---|---|---|---|
| F1 | Generator / decay model | Pythia vs POWHEG (B→J/ψ fraction 3 % vs 31 %; interim A_sig^mass 0.749 vs 0.513!), EvtGen tables, fragmentation; envelope | **corr → cancels to first order** |
| F2 | Soft-muon extrapolation (A_μ ≈ 0.15) | same generator variations on the muon-p_T part, once the no-filter sample exists | corr |
| F3 | Medium modification of A_sig | A_sig is computed from pp-like truth; reweight the truth b-hadron p_T spectrum by a suppression model (or the measured R_AA, iterate) and recompute A_sig for Pb+Pb | PbPb-only residual |

**G. Selection variations (robustness; assign only if significant by Barlow)**
| # | Source | Evaluation | R_AA |
|---|---|---|---|
| G1 | Reco-level cuts corrected by MC | Δp/p < 0.12 (one-sided), d0/z0 vertex cuts, vary data AND MC consistently → corrected result | corr |
| G2 | pp all-vertex association / pile-up | vary |z0 sinθ| association; pairs from two pile-up vertices | pp-only |
| G3 | Pb+Pb event selection | nominal vs `_alt` banana; 2025 ZDC-time window (−4 ns temporary) vs ±1.5 | PbPb-only |
| G4 | Year combination | χ² consistency of 23/24/25/26 per bin; assign spread only if inconsistent | PbPb-only |

### 4. Combination rules
1. **Per variation:** δ = O_var/O_nom − 1 per final bin, with the SAME binning as the result.
2. **Within a source:** alternatives of one choice (fit forms, generators, method A vs B) → **envelope** (max |δ|);
   independent sub-components (stat, SF terms) → **quadrature**; ±1σ pairs → symmetrize as max(|δ_up|, |δ_down|)
   (keep asymmetric only if the sign pattern is physical and stable).
3. **Statistical noise in δ:** for cut/WP/consistency variations use the Barlow test (σ_Δ² = |σ_var² − σ_nom²| for
   subsets) and assign only significant shifts; smooth stat-dominated δ by a fit vs p_T (Run 2 smoothed vs
   centrality); stat-type sources (B1, C1, E6) by toys/bootstrap, not by ±1σ shifts.
4. **Across sources:** quadrature (sources independent by construction — check for double counting: D2 vs C2/E2,
   B3(iv) vs B3(i)).
5. **R_AA:** for every "corr" source, apply the variation to BOTH systems in one run and take δ of R_AA directly
   (Run 2 dimuon and HF-µ practice); for "uncorr" sources δ_RAA² = δ_pp² + δ_PbPb². Global A1–A3 as boxes at 1.
6. **Bookkeeping:** tag each source point-to-point-uncorrelated vs bin-correlated (needed for theory comparison and
   for any combined fit); store per-source δ histograms in one ROOT file per observable.

### 5. Negative constraints
- Do NOT re-invent binnings for systematics: δ on the result binning (`.claude/CLAUDE.md` §Binnings).
- Do NOT vary a cut in data only — any cut whose efficiency is MC-corrected must be varied in MC too.
- Do NOT reuse pp ε_ΔR / reco-eff variations for Pb+Pb as if independent when Pb+Pb is anchored to pp24
  (placeholder) — they are then fully correlated and cancel; say so instead of adding them.
- Do NOT assign a cancellation the inputs do not have: pp 2mu4 vs Pb+Pb mu4 trigger efficiencies are independent.
- Do NOT treat signal-region definitions (mass window, pair p_T > 9, |η^pair| < 2.2) as systematics — they define
  the measurement; vary them only as robustness checks (G).
- Do NOT add a T_AA or lumi term into the point-to-point band.
- New MC samples for evaluations: AMI weights of THAT dataset first (`ami_weights.md`, BLOCKING).

## Context — Run 2 references and how we differ

**Run 2 HF-muon R_AA** (note Sec. 5, pp. 47–59, Table 8; PLB 829 137077 Table 1). Single-muon, charm/bottom
separated. Sources: muon reco eff (MCP SF ±1σ, cancels in R_AA), trigger (pp T&P variations: bkg/signal fit model,
HLT matching, tag quality; Pb+Pb r_trig Fermi-fit 68 % band, PbPb-only), momentum scale/resolution (J/ψ calib stat,
1–3 %), momentum-imbalance template (signal shape, hadronic reweighting, d0 ranges), fake rate ±20 % (max
variation, uncorrelated pp↔PbPb), prompt background (onia/W/Z σ ±10–20 %), charm/bottom separation (FONLL, Λc/D,
D⁺/D⁰, parent R_AA, overlay sample), lumi 1.6 %, ⟨T_AA⟩ Glauber 0.9–4.6 %. Every source = full rerun; quadrature;
correlated terms varied in R_AA directly. Totals: pp b→µ 3.1–7.4 %, R_AA b→µ 5.4–18 %. No WP, event-selection or
MC-stat source.
**Run 2 dimuon** (ATL-COM-PHYS-2021-1094 Systematics + SystematicsPP; PRL 132 202301). Measured Δφ widths only
(yields toggled off) → normalization never assigned. Sources: WP Tight↔Medium (full rerun, also the only fake
coverage; 0.5–2 %), reco+trig eff ±1σ (MCP / HION-2020-10, ~0.1 %), Δη cut, fit model (leading), higher vₙ,
M_μμ acceptance (SS vs mixed), DY PDF (≤1 %). Smoothed by fit vs centrality; quadrature; PbPb/pp ratio recomputed
with both varied. No ΔR correction, no pair efficiency, no purity syst (>98 %), no closure number, no MC-stat term.
**Run 1 thesis Ch7** reported absolute T_AA-scaled yields with only trig-stat, Δp/p cut and reco-eff bounds.

**Our differences that create NEW sources:** absolute cross-section (A1–A3, F) — Run 2 dimuon had none; pair-level
ε_trig with MC ΔR correction and a high-p_T hybrid (B3–B5); 3D pair reco efficiency + bin-by-bin migration (C1,
C3–C6); gap-cut acceptance folded into ε_reco (C4); different triggers in pp (2mu4) and Pb+Pb (mu4) → trigger
systematics do NOT cancel (B); a background-dominated low-mass template fit with g→QQ̄ as the key background (E3) —
much larger than Run 2's >98 % purity; truth acceptance A_sig with a large generator dependence (F1) that cancels in
R_AA only to first order; pp all-vertex pairs (G2); four Pb+Pb years combined (G4). Our signal is b-only with no
charm/bottom separation (no Λc/D or FONLL flavour-fraction terms).

## Design Decisions
- **DD1 (proposal, pending user):** stat-type sources via a common bootstrap of MC + toys of data-driven inputs
  rather than ±1σ fit-parameter shifts. Reason: the stitch/interpolation inputs are point-wise, and a shared
  replica set preserves correlations between ε_trig, C_j and templates measured on the same MC.
- **DD2 (proposal, pending user):** WP variation assigned only beyond Barlow significance, to avoid double counting
  with the SF (C2) and fake (E2) terms. Run 2 assigned it outright.
- **DD3 (suggestion, user decision):** quote the pp cross-section ALSO as a fiducial one (without A_sig), since F1/F2
  is a model extrapolation (A_μ ≈ 0.15) that would likely dominate the absolute uncertainty; R_AA is unaffected to
  first order either way.

## Implementation Plan
| # | Step | Reviewer | Status |
|---|---|---|---|
| 1 | This plan + source list | — | DONE 2026-11-02 |
| 2 | User review of §3/§4 + DD1–DD3 | — | pending |
| 3 | Trigger-efficiency systematics B1–B6 with the user's additional samples (per §3B) | /review-analysis-code, /review-plot | todo |
| 4 | Reco-efficiency systematics C1–C6 with the additional samples (per §3C) | /review-analysis-code, /review-plot | todo |
| 5 | Variation framework (task_08 design) + cheap sources: D2, G3, C2, A-boxes | /review-pipeline | todo |
| 6 | Template-fit systematics E1–E6 once the nominal fit exists | /review-analysis-code, /review-plot | blocked (fit) |
| 7 | A_sig F1–F3 once the no-muon-p_T-filter sample exists | /review-plot | blocked (sample) |
| 8 | Combination + summary tables/plots (§4); registry update | /review-plot | todo |

## Progress Log
- **Step 1 (2026-11-02):** Run 2 HF-µ R_AA and Run 2 dimuon systematics read (note + paper/Letter, thesis Ch7);
  source list and combination rules written (§3–§4). No code.

## Remaining Work
Steps 2–8. Open external inputs: pp-ref 2024 lumi uncertainty, official ⟨T_AA⟩/σ_PbPb/centrality uncertainties
(placeholders #2, #4, #5), MCP Run 3 HI SF/calibration recommendations (Q2.7).

## Latest Stage
Step 1 done; awaiting user review (step 2) and the additional trigger/reco samples (steps 3–4).
