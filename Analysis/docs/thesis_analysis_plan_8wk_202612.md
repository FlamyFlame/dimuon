# 8-week plan: finish the analysis + internal note + PhD thesis (2026-12-17 → 2027-02-14)

Written 2026-12-16 from: tracking `INDEX.md` (all ACTIVE scope lines), `analysis_roadmap_2026_06.md`,
`docs/placeholder.md` (18 items), `systematics_pp_crossx_raa_plan.md`, `template_fit_analysis_decisions.md`,
`tf_nominal_fit_build.md`, `signal_acceptance_mass_window.md`, `hijing_overlay_full_rerun_20261215.md`;
IntNote `ANA-HION-2023-07-INT1` (58 pp, built 2026-11-13); Run 2 references: dimuon note
ATL-COM-PHYS-2021-1094 (127 pp), HF-muon R_AA note (95 pp); thesis templates: Yun Tian (Columbia 2018, 495 pp,
KB `yun_tian_thesis`), Hanpu Jiang (Columbia 2026, 201 pp, KB `hanpu_jiang_thesis`).

---

## 0. Reality check (read first)

Below, every remaining task gets an estimate in working days (1 d ≈ 8 h). The estimates are already
inflated for repeat passes: the factor ×1.5–2 covers reviewer loops, a closure that fails, a rerun after an
upstream fix, and a follow-up cross-check.

| Track | Work needed (realistic) | Capacity in 8 weeks |
|---|---|---|
| Analysis code + reruns | **41–69 d** (§3) | ≈ 26 d at ~30 h/wk, with the holiday weeks counted at ~60 % |
| Internal-note writing | **26–32 d** (§1) | (the same 26 d) |
| Thesis writing | 1 + 3 + 2 + 2 weeks, your split | ≈ 25 h/wk |

**The analysis track is overcommitted by a factor of about 2.5–4.** Agent sessions run in parallel and that
helps, but the real bottlenecks are your decisions, the review cycles, and the external inputs (§5), and
parallel sessions do not shorten those. The 8-week plan below is therefore built on **Option A**:

- **Option A (the plan below).** By 2027-02-14 you have a complete thesis draft and a complete note v1, with
  results that are **near-final but explicitly preliminary**:
  - external-input placeholders stay where they are, disclosed: 2024/25 centrality + ⟨T_AA⟩, Run 3 lumi
    uncertainty, σ_PbPb, the 2025 ZDC-time window;
  - systematics are evaluated for the dominant sources only, and the subleading ones get conservative flat
    estimates;
  - the Δp/p fake-muon yield program (`tf_dpop_fake_muon_program.md`) is **descoped to a systematic**;
  - the Medium-WP full chain (D2) is not run, and a quoted sensitivity stands in for it.
- **Option B (§7).** Full rigor on every systematic, the full Δp/p program and the Medium-WP chain, with
  results ready for ATLAS review. Realistically **16 weeks (to 2027-04-11), plus a 2-week contingency (to
  2027-04-25)**. The thesis non-analysis chapters keep your 8-week schedule.

**How to read "d" against capacity.** The task estimates are effort-days of agent-assisted work. With ~2
parallel agent streams (reruns, coding and fits running while you write or decide), they cost roughly
**0.55–0.6×** of your own attention. On that basis:
- **Option A** needs ≈ 37–56 effective days against ≈ 26 available. It is feasible only with the descopes
  above and with flat estimates taken early wherever a systematic resists.
- **Option B** needs ≈ 49–72 effective days against ≈ 66 available over 16 weeks.
- The external inputs (§5) are outside both counts.

**DECIDED 2026-12-16 (user): Option A.** The week plan below is the operative plan.
**Freeze rule for both options:** after week 2, no new alternative procedures, fit forms or binning variants.
From then on, only the nominal procedure and its systematic variations get built.

---

## 1. Internal-note audit — what is missing or unfinished, and the writing cost

The note has 58 pp. Chapter skeleton: Introduction / Datasets / Analysis (event selection, truth studies,
trigger eff, reco eff) / **Results = "Place your results here." / Conclusion = "Place your conclusion here."**
Compared with the Run 2 dimuon note (Intro, Datasets, Efficiency corrections, Analysis = selections + yield
extraction, Momentum imbalance & template fitting, Systematics, Results, 12 appendices), the gaps are:

| Note section | State now | What is missing | Writing estimate (incl. /review-note loop) | Ready to write when |
|---|---|---|---|---|
| Introduction | stub, 418 words, 2 citation PHs | motivation, Run 2 context, observable, note roadmap (2–3 pp) | 1 d (reuse the thesis Ch.1 drafted in W2) | W7 |
| Datasets | written, 1160 words, 4 PH | MC section is stale: FULL re-merged HIJING overlay (frozen record 2026-12-15, b0to12p), pp24 FULL + additional samples (803336–), private no-muon-pT acceptance sample, POWHEG role; lumi-uncertainty PH | 1 d | W2 (overlay frozen) |
| Event selection | written, 1500 words, 2 PH (placeholder #18) | **MUON + PAIR SELECTION IS MISSING ENTIRELY.** Needs Tight WP, one-sided Δp/p<0.12, d0/z0 + pp all-vertex association, gap/fiducial cuts, OS/SS, resonance vetoes, signal region (mass window, pair pT>9, \|η^pair\|<2.2). Event-selection open items #18 also still open | **2–2.5 d** (new, 4–6 pp) | now (stable) |
| Truth-level studies | complete, 0 PH | — | 0 | done |
| Trigger efficiency | written, 6900 words, 5 PH, last updated 2026-10 | **stale against the current procedure:** pp fit-only (D45), 9 signed η^pair ε_ΔR cells (D50), fit range D15, error model D16, hybrid status; Pb+Pb full-overlay ε_ΔR (union with the measured correlation term), Pb+Pb data mu4 final procedure; jettrig data cross-check | **3–4 d** (heavy edit + refreshed figures) | pp: W2; Pb+Pb: W3 |
| Reconstruction efficiency | written, 6400 words, **16 PH** | fine-pT axis + interpolation, D11 numerator, reco-eff version (norw vs rw) decision, Pb+Pb overlay FULL in N_trk classes (DD7 2+1D, N_trk smoothing), overlay reco-match deficit (open physics item) | **2.5–3 d** | W3 |
| **Signal extraction / template fit** | **missing** | OS−SS + MC(S+G) + resonance templates, Pb+Pb mixed-event combinatoric (TF10–TF12), fit per bin, fake/hadronic treatment, validation (10–15 pp, the largest new section) | **4–5 d** | W4–W5 |
| **Signal acceptance A_sig** | **missing** | definition (mass window + muon cuts), private sample, A_μ≈0.15 extrapolation + its model dependence | 1.5–2 d | W5 |
| **Cross section & R_AA definition / normalization** | **missing** (pieces sit in datasets/event-selection) | the formula chain, lumi, N_evt with pileup survival 1/S, ⟨T_AA⟩, year combination, bin-by-bin correction order | 1.5–2 d | W5 |
| **Systematic uncertainties** | **missing** | ~30 sources in 7 groups (A–G of the systematics plan) → per-source paragraphs + summary tables | **4–5 d** | W6–W7 |
| **Results** | **empty** | pp crossx, Pb+Pb crossx per centrality, R_AA, comparison with Run 2 HF-muon R_AA + POWHEG/Pythia, MC–data | 2–2.5 d | W7 |
| **Conclusion** | **empty** | — | 0.5 d | W8 |
| **Appendices** | none | closures, per-year consistency, Medium-WP sensitivity, fit parameters, extra efficiency maps (Run 2 note had 12) | 2 d | W7–W8 |
| Final gates (G1–G7) | — | /sync-note-figures, /check-note-sync, /verify-citations, /compile-note | 1–1.5 d | W8 |
| **Total** | | | **≈ 26–32 d** | |

Pages: realistically 58 → ~110–130 pp, the same scale as the Run 2 note (127 pp).

---

## 2. Thesis structure, and the new writing you may have missed

You budgeted new writing for **Introduction** (3 wk) and **ZDC** (2 wk), with the rest ported from the note.
Both templates show that the following sections **also need new writing**, because an internal note does not
contain them:

| # | Section | Why it is new | Typical size (Tian / Jiang) | Where I placed it |
|---|---|---|---|---|
| 1 | **Theory / physics-background chapter** (QCD, QGP, HF production, energy loss + dead cone, b vs c, HF-decay leptons, prior measurements) | The note intro is 2–3 pp; a thesis has a full chapter | 18 pp / 40 pp | inside the 3 intro weeks, **if** your "introduction" means Ch.1 + Ch.2. Please confirm |
| 2 | **LHC + ATLAS detector chapter** (ID, calorimeters/FCal, muon spectrometer, trigger/DAQ, forward detectors) | The note cites, it does not describe | 25 pp / 19 pp | W4 (end of the intro block). **Not in your budget** |
| 3 | **Physics-object reconstruction & centrality pedagogy** (tracking, muon reco types/WPs, Glauber + FCal centrality) | The note assumes it | ~10 pp | W4 / W7 (partly from KB `ATLAS_Run2_muon_reconstruction`, `glauber_modeling`) |
| 4 | **MC generators & simulation pedagogy** (Pythia8 pTHat slices + AMI weights, HIJING overlay, POWHEG bb+cc, Geant4) | The note lists samples without explaining the generators | 5–8 pp | W7 (expansion of Datasets) |
| 5 | **Results discussion & model / Run 2 comparison** | Note results are terse; the thesis must interpret them | 10–15 pp | W8 |
| 6 | **Conclusion & outlook** | new | 3–5 pp | W8 |
| 7 | **Abstract, acknowledgments, front matter, GSAS formatting** | new | — | W1 (template) + W8 (text) |
| 8 | **Any other service / qualification work** besides the ZDC (if it exists) | new | — | ask, see §6 |

Suggested outline (target ~200–250 pp, near Jiang's length; Tian's 495 pp covers 4 analyses):
1 Intro · 2 Theory background · 3 LHC & ATLAS · 4 ZDC work · 5 Data & simulation · 6 Event/muon/pair
selection & centrality · 7 Truth-level studies · 8 Trigger & reconstruction efficiency · 9 Signal extraction
& acceptance · 10 Cross section, R_AA & systematics · 11 Results & discussion · 12 Conclusion · Appendices.
Chapter source: 1–4 and 11–12 new; 5–10 from the note (expanded for pedagogy, **~3–4 pp/day when porting**
against ~1–1.5 pp/day for new text).

---

## 3. Remaining analysis work (from the ACTIVE tracking docs)

Each entry gives the nominal estimate → realistic estimate (with passes), and a risk level.

| ID | Task | Docs | Est. | Risk |
|---|---|---|---|---|
| A0 | **Decision sweep.** ~10 items are waiting on you: pp mu4 coarse vs fine ΔR cells; Pb+Pb mu4 procedure (stitch B / isotonic / monotonic fp_D_l8_w2_d03); reco-eff nominal version (norw vs rw_*); hybrid D1/D2 temporaries; N_trk merged classes R9; 80–84 % centrality ε (TF12); pp skim z-vertex (#16); systematics-plan review (DD1–DD3); PD4 acceptance (A_μ); D3 high-pT over-correction | `mu4_low_pt_interp_dr_fine_pt`, `pbpb_mu4_*` (3 docs), `pp_crossx_propagation_202611`, `pp24_trig_eff_hybrid_application`, `pbpb_reco_eff_ntrk_binning`, `systematics_pp_crossx_raa_plan`, `signal_acceptance_mass_window` | 1.5 → 3 d (each decision triggers follow-up work) | medium |
| A1 | Finish the HIJING-overlay FULL rerun (autonomous; NTP 5 modes, b0to12p weights, every product) | `hijing_overlay_full_rerun_20261215` | runs on its own; your time 1 → 2 d monitoring/checks | medium |
| A2 | pp trigger efficiency **freeze**: dR-fit plateau reach, conclusion of the jettrig data check, closure → pp crossx refill (all versions → one nominal) | `pp24_dr_fit_plateau_reach_highpt`, `pp24_jettrig_mu4_dr_data_check`, `pp_crossx_propagation_202611` | 3 → 5 d | medium |
| A3 | Pb+Pb trigger efficiency final: data mu4 (chosen procedure, 23–26) + overlay FULL ε_ΔR union → Pb+Pb crossx | `pbpb_overlay_full_efficiencies`, `pbpb_mu4_fullpt_monotonic_fit`, placeholder #7, #14 | 5 → 8 d | **high** |
| A4 | Pb+Pb reco efficiency (N_trk classes, 2+1D, smoothing) → Pb+Pb crossx; overlay reco-match deficit (open physics, placeholder for R_AA levels) | `pbpb_reco_eff_ntrk_binning`, memory overlay deficit | 3 → 6 d | **high** (open deficit) |
| A5 | Pb+Pb pileup-survival 1/S into crossx (+ its systematic) | `pbpb_pileup_survival_ctr_binned`, #17 | 1 → 2 d | low |
| A6 | **Template fit production**: pp per-bin OS−SS+S+G+resonances; Pb+Pb fit with the mixed-event combinatoric (TF10–12, Step 5); validation; wire N_sig into crossx/R_AA (replaces provisional OS−SS) | `template_fit_analysis_decisions`, `tf_nominal_fit_build` | 7 → 12 d | **high** (physics) |
| A6' | Δp/p fake-muon program: **Option A = systematic only** (fake-fraction variation) / Option B = full D0–D5 | `tf_dpop_fake_muon_program` | A: 2 → 3 d; B: 8 → 12 d | high |
| A7 | Signal acceptance A_sig: grid sample status → NTuple → RDF target → plots → reviews | `signal_acceptance_mass_window` (grid chain under nohup since 2026-10-07) | 3 → 5 d (+ grid latency) | medium |
| A8 | Systematics: variation framework + dominant sources (A1–A4 normalization, B1–B5 trigger, C1–C3 + C7 reco, E1–E5 template, F1–F2 acceptance, G3–G4) + flat estimates for the rest + combination | `systematics_pp_crossx_raa_plan` | A: 10 → 15 d; B: 15 → 22 d | **high** |
| A9 | Final crossx + R_AA (pp, Pb+Pb 23–26 combined), year-consistency check, data vs POWHEG/Pythia + Run 2 HF-muon comparison; /review-plot; backups per the R_AA-tracking rule | `raa_from_rdf_crossx`, `crossx_raa_*` | 3 → 5 d | medium |
| A10 | Freeze + reproducibility: one tagged full-chain rerun from clean inputs, versioned outputs | — | 2 → 3 d | low |
| | **Total (Option A)** | | **≈ 41 → 69 d** | |

---

## 4. Week-by-week plan (Option A)

Hours assumed: ~30 h/wk analysis + ~25 h/wk thesis (W1–W2 are holiday weeks at ~60 %). "Note" means the
internal-note share of that week's analysis hours.

### W0 — Thu 17 – Sun 20 Dec (kick-off, ~2 d)
- **Analysis:** send the external-input requests now, since their lead time sets the end date (§5).
  Prepare the A0 decision list as one page. A1 overlay rerun keeps running.
- **Thesis:** confirm the GSAS dissertation format requirements and the committee/defense timeline.

### W1 — 21 – 27 Dec (holiday-reduced)
- **Analysis (≈18 h: code 10 h / note 8 h):**
  - A0 decision sweep, ideally all decided this week;
  - A1 overlay rerun checks;
  - A7 check the grid chain state and restart if it stopped;
  - start A2.
  - Note: **muon & pair selection section** (2 d). It is fully stable and was missing.
- **Thesis (≈15 h): reading & formatting/prep.**
  - Columbia LaTeX template plus your macros, merged bib (note bib + KB refs), figure pipeline (copy-based,
    as in the note);
  - outline with a page budget per §2;
  - read Tian Ch.1–3 and Jiang Ch.1–2 for structure, plus KB `hi_big_picture` and `open_hf_production`.

### W2 — 28 Dec – 3 Jan (holiday-reduced)
- **Analysis (≈18 h: code 12 h / note 6 h):**
  - A2 pp trigger freeze → pp crossx refill + closure (finish);
  - A5 pileup survival.
  - Note: **Datasets update** (overlay frozen record, new pp samples) + **trigger-eff pp part** (start).
  - **Freeze rule in force from the end of this week.**
- **Thesis (≈15 h): Introduction 1/3.**
  - Ch.1 Introduction (5–7 pp);
  - start Ch.2: QCD, factorization, PDFs/nPDF, heavy-quark production at the LHC.

### W3 — 4 – 10 Jan
- **Analysis (30 h: code 18 h / note 12 h):**
  - A3 Pb+Pb trigger final (data mu4 + overlay ε_ΔR);
  - A4 Pb+Pb reco eff → Pb+Pb crossx refill.
  - Note: **trigger-eff section** (finish pp + Pb+Pb, 2 d) and **reco-eff section** update (start).
- **Thesis (25 h): Introduction 2/3.**
  - Ch.2: QGP and HI collisions (Glauber, centrality, R_AA definition);
  - Ch.2: HF in medium (collisional/radiative energy loss, dead cone, mass hierarchy, transport).

### W4 — 11 – 17 Jan
- **Analysis (30 h: code 20 h / note 10 h):**
  - A6 template fit production (pp per bin + Pb+Pb with the mixed-event combinatoric);
  - A6' fake-muon systematic;
  - A3/A4 second passes, since closures usually need one.
  - Note: **reco-eff section** (finish) + **signal-extraction section** (start).
- **Thesis (25 h): Introduction 3/3.**
  - Ch.2: HF-decay leptons, the single-b dimuon idea, prior measurements (Run 2 HF-muon R_AA/v_n, Run 2
    dimuon Δφ, ALICE/CMS b-hadron);
  - **Ch.3 LHC & ATLAS detector** (new, not in your budget; ~3 d, compress by reusing Tian Ch.3 structure).

### W5 — 18 – 24 Jan
- **Analysis (30 h: code 18 h / note 12 h):**
  - A6 validation + wire N_sig into crossx/R_AA;
  - A7 A_sig finalize;
  - A8 start the variation framework + normalization/trigger sources.
  - Note: **signal-extraction** (finish), **acceptance**, **cross-section/R_AA definition**.
- **Thesis (25 h): ZDC 1/2.**
  - ATLAS ZDC description and its role in HI (event selection cut 2 uses ZDC timing; ties into your
    analysis);
  - your ZDC work, part 1 (method, data).

### W6 — 25 – 31 Jan
- **Analysis (30 h: code 18 h / note 12 h):**
  - A8 reco/template/acceptance sources, flat estimates for the rest, combination tables.
  - Note: **systematics section** (start → ~70 %).
- **Thesis (25 h): ZDC 2/2.**
  - ZDC work, part 2 (performance results, calibration/monitoring outcome, impact on physics);
  - chapter summary.

### W7 — 1 – 7 Feb
- **Analysis (30 h: code 16 h / note 14 h):**
  - A9 final crossx + R_AA, year consistency, model + Run 2 comparison, /review-plot.
  - Note: **systematics** (finish), **Results**, **appendices**, **note Introduction** (from thesis Ch.1).
- **Thesis (25 h): analysis chapters 1/2 (port from the note).**
  - Ch.5 data & simulation, with the MC-generator pedagogy (new part);
  - Ch.6 selection + centrality;
  - Ch.7 truth studies;
  - Ch.8 efficiencies.

### W8 — 8 – 14 Feb
- **Analysis (30 h: code 12 h / note 18 h):**
  - A10 freeze + tagged full-chain rerun, buffer for regressions.
  - Note: **Conclusion**, gates G1–G7 (/sync-note-figures, /check-note-sync, /verify-citations,
    /compile-note), circulate v1.
- **Thesis (25 h): analysis chapters 2/2 + closing.**
  - Ch.9–10 (signal extraction, acceptance, crossx/R_AA, systematics);
  - **Ch.11 results & discussion (new)**, Ch.12 conclusion, abstract, acknowledgments;
  - one full read-through.

**Critical path:** A0 decisions (W1) → A3/A4 Pb+Pb efficiencies (W3–4) → A6 template fit (W4–5) → A8
systematics (W5–6) → A9 results (W7) → note Results/Systematics → thesis Ch.10–11 (W8). A slip in A6 or A3
moves the thesis results chapter one-for-one. The intro and ZDC thesis blocks are off the critical path, so
they are the natural buffer: if analysis slips, swap one ZDC week with W8.

---

## 5. External dependencies (lead time sets the end date; request in W0)

| Input | Needed for | Placeholder now |
|---|---|---|
| Pb+Pb 2024/2025 centrality calibration + ⟨T_AA⟩ (+ uncertainties) | R_AA normalization, overlay centrality | 2023 values (#1, #2, #15) |
| Run 3 per-year luminosity uncertainty (pp-ref 2024, Pb+Pb 23–26) | systematics A1 | not set (#5) |
| σ_PbPb at 5.36 TeV, citable | N_evt | 7.8 b guess (#4) |
| Pb+Pb 2025 ZDC reprocessing (HG/LG timing) | cut 2 window | t^A > −4 ns (#11) |
| Pb+Pb 2026 run exclusions (D8) confirmed by collaborators | 2026 lumi | provisional (#6) |
| MCP Run 3 HI SF recommendation | reco SF | SF_2024 working assumption (#10) |
| HIJING 12+ fm regeneration (b=0 bug) | overlay b>12 fm | current b0to12p config |

---

## 6. Questions for you (these change the plan)

1. ~~Option A or B?~~ **Option A chosen (user, 2026-12-16).**
2. Does "introduction (3 wk)" include the theory-background chapter? Where should the ATLAS-detector chapter
   (~3 d) go?
3. What does the ZDC work consist of (calibration, timing, monitoring, trigger)? Is any of it already written
   (qualification-task note, talks)? That decides whether 2 weeks is generous or tight.
4. Is there a hard external deadline (defense date, committee submission) that fixes W8?

---

## 7. Option B — full-rigor plan (16 weeks, 2026-12-21 → 2027-04-11; contingency to 2027-04-25)

**What B adds on top of A:**

| Addition | Est. nominal → realistic |
|---|---|
| A6' full Δp/p fake-muon program D0–D5: muon-level Δp/p templates (fullsim real μ + a π/K-enriched MC to be identified), reco-level yield fit, propagation to the pair fit, double-subtraction check | 8 → 12 d (instead of 2 → 3) |
| A8 every systematic source individually: A1–A4, B1–B6, C1–C8, D1, E1–E6, F1–F3, G1–G4, with correlations through to R_AA | 15 → 22 d (instead of 10 → 15) |
| D2 Medium-WP full chain (trigger ε, reco ε, SF, template fit, crossx) | 5 → 8 d |
| Note: full fake-muon section, a longer systematics chapter, a round of group comments | +4 → +6 d |

**Totals for B:**
- analysis ≈ 57 → 92 d;
- note ≈ 30 → 38 d;
- ≈ 49–72 effective days at the 0.55–0.6× agent factor.

**Hours assumed:**
- W1–W2 (holidays): analysis 18 h/wk, thesis 15 h/wk;
- W3–W8: analysis 30 h/wk, thesis 25 h/wk;
- W9–W16: analysis 40 h/wk, thesis 15 h/wk.

**Freeze rule:** after W2, as in A. External-input requests (§5) are sent in W0 (Dec 17–20), as in A.

| Wk | Dates | Analysis: code | Analysis: note | Thesis |
|---|---|---|---|---|
| W1 | 21–27 Dec | A0 decision sweep; A1 overlay rerun checks; A7 grid chain check/restart; start A2 | muon & pair selection (new) | **prep**: GSAS format, LaTeX template, merged bib, outline + page budget; read Tian Ch.1–3, Jiang Ch.1–2 |
| W2 | 28 Dec–3 Jan | A2 pp trigger freeze → pp crossx refill + closure; A5 pileup survival. **Freeze** | Datasets update; trig-eff pp part (start) | **Intro 1/3**: Ch.1; Ch.2 QCD, factorization, (n)PDFs, HQ production |
| W3 | 4–10 Jan | A3 Pb+Pb trigger (data mu4 + overlay ε_ΔR); A4 Pb+Pb reco (N_trk) | trig-eff pp + Pb+Pb | **Intro 2/3**: QGP, Glauber/centrality, R_AA; HF energy loss, dead cone |
| W4 | 11–17 Jan | A3/A4 second pass (closures) → Pb+Pb crossx refill | reco-eff update | **Intro 3/3**: HF-decay leptons, single-b dimuon idea, prior measurements; **Ch.3 LHC & ATLAS** |
| W5 | 18–24 Jan | A6 pp template fit production + resonance templates; A6' D0–D1: muon-level Δp/p templates, π/K-enriched MC choice | reco-eff finish | **ZDC 1/2**: ATLAS ZDC + its HI role; your work part 1 |
| W6 | 25–31 Jan | A6 Pb+Pb fit with mixed-event combinatoric; A6' D2–D3: reco-level muon Δp/p yield fit | signal extraction (start) | **ZDC 2/2**: your work part 2, performance, summary |
| W7 | 1–7 Feb | A6 validation + wire N_sig into crossx/R_AA; A6' D4–D5: propagation to the pair fit, double-subtraction test | signal extraction (cont.) | Ch.3 finish + reconstruction/centrality pedagogy; Ch.5 data & simulation (MC-generator pedagogy) |
| W8 | 8–14 Feb | A7 A_sig finalize; A6/A6' review loops | signal extraction incl. fake-muon (finish); acceptance; crossx/R_AA definition | Ch.6 selection & centrality; Ch.7 truth studies (both stable) |
| W9 | 15–21 Feb | A8 variation framework; normalization A1–A4; trigger B1–B3 | (light) appendix: closures | Ch.8 trigger efficiency (port) |
| W10 | 22–28 Feb | A8 trigger B4–B6; reco C1–C4 | systematics (start) | Ch.8 reconstruction efficiency (port) |
| W11 | 1–7 Mar | A8 reco C5–C8; momentum D1; **launch the D2 Medium-WP chain** (agent reruns in parallel) | systematics (cont.) | Ch.9 signal extraction (port from the note draft) |
| W12 | 8–14 Mar | A8 template E1–E6; acceptance F1–F3; selection G1–G4; D2 Medium chain complete + compared | systematics (cont.) | Ch.9 acceptance + fake-muon |
| W13 | 15–21 Mar | A8 combination, correlations, summary tables/plots; /review-plot | systematics (finish) | buffer: revise Ch.1–4 with advisor/committee feedback |
| W14 | 22–28 Mar | A9 final crossx + R_AA (23–26 combined), year consistency, model + Run 2 comparison; take in any external inputs that have arrived | Results; appendices | Ch.10 cross section, R_AA & systematics |
| W15 | 29 Mar–4 Apr | A10 freeze + tagged full-chain rerun; backups | Intro + conclusion; gates G1–G7; **circulate note v1 to the group** | Ch.11 results & discussion (new) |
| W16 | 5–11 Apr | buffer: regressions, group comments | note v1.1 from comments | Ch.12 conclusion, abstract, acknowledgments; full read-through → advisor |
| (W17–18) | 12–25 Apr | contingency: the template fit or Pb+Pb efficiencies slip (most likely), or external inputs arrive late and force a refill | | |

**Critical path (B):** A0 (W1) → A3/A4 (W3–4) → A6 + A6' (W5–8) → A8 (W9–13) → A9 (W14) → thesis Ch.10–11
(W14–15). The longest chain is A6' → A6 → A8-E: the fake-muon result feeds the template-fit systematics. If
no usable π/K-enriched MC is identified by the end of W5, fall back to A's "systematic only" treatment for
A6'; that saves ~1.5 weeks.

**What B still cannot guarantee:** the external inputs (§5). If the 2024/25 centrality and ⟨T_AA⟩ or the
Run 3 lumi uncertainties have not arrived by W14, B ends with the same disclosed placeholders as A for those
items. Every other part of the result is then final.

