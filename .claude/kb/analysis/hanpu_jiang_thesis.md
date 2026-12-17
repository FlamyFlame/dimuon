# Hanpu Jiang PhD Thesis — sPHENIX Inclusive Jet Cross Section, p+p 200 GeV

**Source:** Hanpu Jiang, *Measurement of the Inclusive Jet Cross Section in
Proton-Proton Collisions at a Center-of-Mass Energy of 200 GeV with the sPHENIX
Detector*, PhD thesis, Columbia University (2026); advisor W. Zajc.
**Report no. / DOI:** none recorded in the PDF (CDS/sPHENIX not searched; add if one appears).
**PDF:** `./Hanpu_thesis.pdf` (PRIMARY; symlink → private repo FlamyFlame/thesis, `~/workarea/thesis/references/`; 201 pp; gs-extracted text; pages 30, 193 fail in gs, conclusion pp. 153–155 extract almost empty)
**Classification:** PRIMARY (for **thesis writing**; physics content is a different experiment/observable)
**Added:** 2026-12-16

> **What this thesis is.** The most recent **Columbia nuclear-physics PhD thesis**
> (2026, same department/graduate-school template as the PI's). A single pp
> cross-section measurement at RHIC (sPHENIX, 2024 run, **69.2 pb⁻¹**, anti-kt
> R=0.2–0.8, calorimetric jets 19–81 GeV) with a **detector-calibration chapter**
> (HCal cosmic-muon calibration + JES) that is the structural analog of the PI's
> **ZDC detector-work chapter**. Two values: **(1) thesis structure / length / style
> template**, complementary to [[yun_tian_thesis]] (Tian = multi-analysis HI thesis,
> 2018; Jiang = single-measurement + hardware-calibration thesis, 2026);
> **(2) pp cross-section method parallels** (trigger turn-on per-object weight,
> luminosity, bootstrap statistics). **No HF, no muons, no Pb+Pb.**

## Relevance to this analysis   (specific)

| What in this source | Where it serves OUR work | Use type |
|---|---|---|
| **Chapter flow & page budget** of a 2026 Columbia thesis (Intro 5 pp → Theory 40 → Collider/Detector 19 → Datasets 10 → Calibration 33 → Measurement 45 → Conclusion 3 → Refs 8 → Appendices 17) | **PI thesis outline**: scale chapters; shows a standalone "Data Calibration" chapter for own detector work → model for the **ZDC chapter** | [background-for-writing → thesis] |
| **Theory chapter structure** (SM/QCD Lagrangian → running α_s → factorization & PDFs → partonic σ (LO 2→2 table) → shower/hadronization/MPI/Pythia → observable-specific pQCD) | Thesis Ch.2 skeleton for the pp side of our b→μμ measurement (factorization, Pythia generation, NLO comparison); HI side → [[hi_big_picture]], [[open_hf_production]] | [background-for-writing → thesis] |
| **§3.2.5 global detectors: sPHENIX ZDC** (zero-degree calorimeters ≈18 m from the IP, mainly neutrals) + refs [78] (RHIC ZDC) / [79] (MBD/ZDC Vernier σ note) | Model for the **detector-description part of the PI's ZDC chapter** (how a forward calorimeter is introduced in a thesis); different experiment — no ATLAS ZDC content | [background-for-writing → thesis] |
| **Short, problem-first Introduction** (5 pp: QCD → observable → why this √s/kinematics → prior measurements (PHENIX, STAR) → detector → chapter roadmap) | Thesis Ch.1 pattern; contrasts with Tian's longer physics intro | [background-for-writing → thesis] |
| **Per-object trigger-efficiency weight**: reference-trigger (MB) method, saturating turn-on fit, binomial-likelihood fit, **ε floored at 0.01 (max weight 100)**, fit-covariance 68% band → systematic | Parallels our pp24 2mu4 / single-mu4 trig-eff weight and its 0.01 floor (memory `project_tf1_eval_out_of_range`); IntNote trigger-eff section phrasing | [background-for-writing] (method contrast, not adopted) |
| **Luminosity from MB scaler + Vernier σ_MBD + Poisson pileup correction** | Phrasing for our pp/Pb+Pb luminosity section (ours = ATLAS lumi tables, different method) | [background-for-writing] |
| **Bootstrap (Poisson-weight replicas, "the method used by ATLAS") through full correction chain** | Model wording if our crossx/R_AA stat errors use replicas; IntNote/thesis statistics paragraph | [background-for-writing] |
| **Correction-chain exposition** (purity → Bayesian unfolding → efficiency; each systematic re-runs the full chain) | Template for presenting our crossx correction chain (purity/template fit → ε_trig → ε_reco → normalization) in the thesis | [background-for-writing → thesis] |
| **Data vs NLO/NNLO/SCET + Pythia non-perturbative correction** (hadron/parton ratio) | Model for our data-vs-POWHEG/Pythia comparison discussion (Stage 8 MC–data plots) | [background-for-writing] |

## Scope & condition-difference warnings

- **sPHENIX at RHIC, p+p √s = 200 GeV, 2024 run**, calorimetric anti-kt jets. OUR
  analysis is **ATLAS Run 3, 5.36 TeV, pp24 + Pb+Pb 23/24/25, single-b → μμ pairs**.
  Different experiment, energy, observable, detector, trigger and luminosity method.
  **Nothing numerical transfers.** Use this source for **structure, exposition and
  method-phrasing only**; do not cite it as support for any ATLAS procedure.
- Its pp jet σ is **unfolded** (Bayesian, RooUnfold); our crossx uses bin-by-bin
  efficiency/det-response corrections — do not infer that we should unfold from
  this source (GUIDE §5).
- The thesis was written with sPHENIX "Internal" plots; it does not show a
  Pb+Pb measurement (the pp result is motivated as a reference for future
  sPHENIX heavy-ion jet measurements, Abstract).

## Content summary

### Thesis architecture (TOC, printed page numbers)  [thesis template]

| Ch. | Title | pp | Notes |
|---|---|---|---|
| — | Abstract, TOC, List of Figs/Tables, Acknowledgments | i–xvii | Abstract ≈ 1 page: measurement, calibration, correction chain, theory comparison, physics reach (x up to ≈0.8, gluon PDF, HI reference) |
| 1 | Introduction | 1–5 | QCD/confinement → jets as parton proxies (Fig 1.1 schematic) → RHIC kinematics x_T = 2p_T/√s ≈ 0.2–0.8 → prior PHENIX/STAR results → sPHENIX → roadmap |
| 2 | Theory Background | 6–45 | 2.1 QCD (SM, Lagrangian/SU(3), running α_s); 2.2 factorization, PDFs, hard σ (Table 2.1 LO matrix elements); 2.3 shower, hadronization (Lund string), UE/MPI, Pythia; 2.4 jet reco (IRC safety, anti-kt); 2.5 inclusive jet σ, R-dependence, fixed-order pQCD, motivation at 200 GeV |
| 3 | Collider and Detector | 46–64 | RHIC complex + 2024 run; sPHENIX subsystems (tracking, EMCal, solenoid, HCal, global detectors incl. MBD/ZDC, readout/waveform fit, trigger/DAQ) |
| 4 | Datasets | 65–74 | 4.1 physics data (run selection as bullet list of DQ criteria, triggers, **luminosity**), 4.2 simulation (Pythia slices table, σ per sample, stitching thresholds), 4.3 cosmic-ray data |
| 5 | Data Calibration | 75–107 | EMCal (π⁰/η mass); **HCal cosmic-muon calibration** (tower-by-tower MPV, tower-slope, temperature/LED gain, pileup, stability/uncertainty); **two-pass JES** with smoothing/closure figures |
| 6 | Jet Cross Section Measurement | 108–152 | selections (table), trigger eff; simulation & response (z-vertex, EM-fraction, prior reweighting, purity/efficiency); Bayesian unfolding (iterations, closure, bootstrap); systematics (JES, JER, unfolding, trigger); results; theory comparisons; **ML vertex reconstruction** side-project (6.7) |
| — | Conclusion | 153–155 | |
| — | References | 156–163 | ≈ 90+ refs |
| App. | A all-R results; B JER from dijet bisector; C comparison to PHENIX/STAR | 164–180 | |

Style observations (from the extracted text): short declarative sentences; each
chapter opens with a paragraph saying what it does and how it feeds later chapters
and closes with a hand-off paragraph (e.g. end of Ch.3 → "Chapter 4 first
introduces the data sets … Chapter 5 describes the calibration", p.63); figures
from collaboration papers are credited "Reproduced from Ref. [n]" / "Figure courtesy
of the sPHENIX Collaboration"; own-work figures labeled "sPHENIX Internal".
Detector-work chapter cites the collaboration calibration notes it is based on
("Figure from Ref. [82]/[83]") — the model for presenting the PI's ZDC work that
also exists in ATLAS documents.

### Luminosity (§4.1.3, p.66–70)  [background-for-writing]
L_int = N_MBD^live · P_Jet10 / σ_MBD · c_corr (Eq. 4.1), P = average prescale
(live/scaled scalers), **σ_MBD = 25.2 (+2.3/−1.7) mb** from the sPHENIX Vernier scan.
Pileup: Poisson in collisions per crossing, μ = R_true/f, f = 111 × 78.196 kHz ≈
8.68 MHz; c_corr = Σ_{k≥1} k P(k,μ) / Σ_{k≥1} P(k,μ) (Eq. 4.3); R_true from
R_MBD^raw via a GEANT4-derived lookup (single-collision MBD both-sides prob 0.562,
Eq. 4.4). Total **69.2 pb⁻¹**. Stability check: N_jet/L_int vs run (two
crossing-angle periods differ by ≈10%, p.68).

### Trigger efficiency (§6.1.2, p.111–113)  [background-for-writing]
Reference-trigger method in MB events, **per jet** (all jets, not leading only),
vs **uncalibrated** p_T: ε = N(jets in events with Jet10 fired)/N(jets in MB events)
(Eq. 6.2). Fit: **ε(p_T) = A[1 − exp(−(p_T − p_0)/b)] for p_T > p_0, 0 otherwise**
(Eq. 6.3), binomial-likelihood fit, separately per R and crossing angle. Per-jet
weight 1/ε, **ε floored at 0.01** (max weight 100). Systematic: 68% band from the
fit covariance, band edges re-fitted with smooth functions, propagated through the
full chain (§6.4.4).

### Correction chain, unfolding, statistics (§6.3, p.126–134)
Purity (remove fakes) → D'Agostini Bayesian unfolding (RooUnfold) → reconstruction
efficiency (applied after unfolding to avoid double counting). Iterations chosen by
minimizing quadrature sum of iteration-to-iteration RMS change and RMS stat error
(1–20 scanned). **Bootstrap**: Poisson(1) per-event weights per replica, each replica
re-run through the full chain; MC-response statistics a separate component (p.130–134).
σ: d²σ/dp_T dη = N / (L · Δp_T · Δη), Δη = 2(1.1 − R) (§6.5).

### Systematics (§6.4, p.135–138)
JES ±2.5% (largest experimental uncertainty; steep spectrum amplifies it), JER
nominal +5% smear varied ±2%, unfolding (prior reweighting on/off; +1 iteration),
trigger efficiency (fit band). Each by re-running the full chain.

### Results (§6.5–6.6, p.139–146)
σ falls ≈5 orders of magnitude over 19–81 GeV; NLO (CT18, NNPDF3.0, MSHT20),
NNLOJET and SCET lie **above** data, more at high p_T; SCET+NP closest at low p_T
(R=0.4). NP correction = Pythia hadron/parton ratio (MPI+hadronization off at
parton level); explains much of the R-dependence of the data/theory ratio.

## References worth future reading   (§6; ≤3)

**None worth adding.** The bibliography is jet/pQCD/PDF/sPHENIX-detector material
(PHENIX/STAR jet σ, CT18/MSHT20/NNPDF, NNLOJET, SCET, RooUnfold, sPHENIX
calibration notes) — none serves the single-b dimuon analysis. The ATLAS bootstrap
references it cites ([88,89]) are generic statistics notes; not needed in the KB.

## Related KB docs   (knowledge graph)

- [[yun_tian_thesis]] — the other Columbia thesis template (2018, multi-analysis
  HI/HF, includes a ZDC-performance chapter); use both together for the PI's thesis outline.
- [[atlas_run2_muon_trigger]] — the ATLAS trigger-efficiency method we actually
  follow; this thesis's per-jet reference-trigger weight is a phrasing contrast only.
- [[hi_big_picture]] — HI/QGP intro material this thesis lacks (its Ch.2 is pp QCD only).
- [[gluon_splitting_flavour_excitation]] — our pp-QCD background mechanisms; this
  thesis's Ch.2.2–2.3 (factorization, shower, Pythia) is pedagogical background for it.
