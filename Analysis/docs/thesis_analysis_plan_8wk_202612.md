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
| Analysis code + reruns | **41–69 d** (§3) | ≈ 30 d at ~30 h/wk (all 8 weeks counted as full weeks) |
| Internal-note writing | **26–32 d** (§1) | (the same 30 d) |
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
- **Option A** needs ≈ 37–56 effective days against ≈ 30 available. It is feasible only with the descopes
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
| Introduction | stub, 418 words, 2 citation PHs | motivation, Run 2 context, observable, note roadmap (2–3 pp) | 1 d (reuse the thesis Ch.1 drafted in Week2) | Week7 |
| Datasets | written, 1160 words, 4 PH | MC section is stale: FULL re-merged HIJING overlay (frozen record 2026-12-15, b0to12p), pp24 FULL + additional samples (803336–), private no-muon-pT acceptance sample, POWHEG role; lumi-uncertainty PH | 1 d | Week1 (overlay frozen) |
| Event selection | written, 1500 words, 2 PH (placeholder #18) | **MUON + PAIR SELECTION IS MISSING ENTIRELY.** Needs Tight WP, one-sided Δp/p<0.12, d0/z0 + pp all-vertex association, gap/fiducial cuts, OS/SS, resonance vetoes, signal region (mass window, pair pT>9, \|η^pair\|<2.2). Event-selection open items #18 also still open | **2–2.5 d** (new, 4–6 pp) | now (stable) |
| Truth-level studies | complete, 0 PH | — | 0 | done |
| Trigger efficiency | written, 6900 words, 5 PH, last updated 2026-10 | **stale against the current procedure:** pp fit-only (D45), 9 signed η^pair ε_ΔR cells (D50), fit range D15, error model D16, hybrid status; Pb+Pb full-overlay ε_ΔR (union with the measured correlation term), Pb+Pb data mu4 final procedure; jettrig data cross-check | **3–4 d** (heavy edit + refreshed figures) | pp: Week2; Pb+Pb: Week3 |
| Reconstruction efficiency | written, 6400 words, **16 PH** | fine-pT axis + interpolation, D11 numerator, reco-eff version (norw vs rw) decision, Pb+Pb overlay FULL in N_trk classes (DD7 2+1D, N_trk smoothing), overlay reco-match deficit (open physics item) | **2.5–3 d** | Week3 |
| **Signal extraction / template fit** | **missing** | OS−SS + MC(S+G) + resonance templates, Pb+Pb mixed-event combinatoric (TF10–TF12), fit per bin, fake/hadronic treatment, validation (10–15 pp, the largest new section) | **4–5 d** | Week4–Week5 |
| **Signal acceptance A_sig** | **missing** | definition (mass window + muon cuts), private sample, A_μ≈0.15 extrapolation + its model dependence | 1.5–2 d | Week5 |
| **Cross section & R_AA definition / normalization** | **missing** (pieces sit in datasets/event-selection) | the formula chain, lumi, N_evt with pileup survival 1/S, ⟨T_AA⟩, year combination, bin-by-bin correction order | 1.5–2 d | Week5 |
| **Systematic uncertainties** | **missing** | ~30 sources in 7 groups (A–G of the systematics plan) → per-source paragraphs + summary tables | **4–5 d** | Week6–Week7 |
| **Results** | **empty** | pp crossx, Pb+Pb crossx per centrality, R_AA, comparison with Run 2 HF-muon R_AA + POWHEG/Pythia, MC–data | 2–2.5 d | Week7 |
| **Conclusion** | **empty** | — | 0.5 d | Week8 |
| **Appendices** | none | closures, per-year consistency, Medium-WP sensitivity, fit parameters, extra efficiency maps (Run 2 note had 12) | 2 d | Week7–Week8 |
| Final gates (G1–G7) | — | /sync-note-figures, /check-note-sync, /verify-citations, /compile-note | 1–1.5 d | Week8 |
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
| 2 | **LHC + ATLAS detector chapter** (ID, calorimeters/FCal, muon spectrometer, trigger/DAQ, forward detectors) | The note cites, it does not describe | 25 pp / 19 pp | Week4 (end of the intro block). **Not in your budget** |
| 3 | **Physics-object reconstruction & centrality pedagogy** (tracking, muon reco types/WPs, Glauber + FCal centrality) | The note assumes it | ~10 pp | Week4 / Week7 (partly from KB `ATLAS_Run2_muon_reconstruction`, `glauber_modeling`) |
| 4 | **MC generators & simulation pedagogy** (Pythia8 pTHat slices + AMI weights, HIJING overlay, POWHEG bb+cc, Geant4) | The note lists samples without explaining the generators | 5–8 pp | Week7 (expansion of Datasets) |
| 5 | **Results discussion & model / Run 2 comparison** | Note results are terse; the thesis must interpret them | 10–15 pp | Week8 |
| 6 | **Conclusion & outlook** | new | 3–5 pp | Week8 |
| 7 | **Abstract, acknowledgments, front matter, GSAS formatting** | new | — | Week1 (template) + Week8 (text) |
| 8 | **Any other service / qualification work** besides the ZDC (if it exists) | new | — | ask, see §6 |

Suggested outline (target ~200–250 pp, near Jiang's length; Tian's 495 pp covers 4 analyses):
1 Intro · 2 Theory background · 3 LHC & ATLAS · 4 ZDC work · 5 Data & simulation · 6 Event/muon/pair
selection & centrality · 7 Truth-level studies · 8 Trigger & reconstruction efficiency · 9 Signal extraction
& acceptance · 10 Cross section, R_AA & systematics · 11 Results & discussion · 12 Conclusion · Appendices.
Chapter source: 1–4 and 11–12 new; 5–10 from the note (expanded for pedagogy, **~3–4 pp/day when porting**
against ~1–1.5 pp/day for new text).

---

## 3. Remaining analysis work (from the ACTIVE tracking docs)

Each task gives the nominal estimate → realistic estimate (with passes) and a risk level.

- **Decision sweep.** About 10 items are waiting on you.
  - The items:
    - pp mu4: coarse vs fine ΔR cells;
    - Pb+Pb mu4 procedure: stitch B / isotonic / monotonic fp_D_l8_w2_d03;
    - reco-eff nominal version: norw vs rw_*;
    - the hybrid trigger weight's temporaries D1/D2 and the D3 high-pT over-correction;
    - N_trk merged classes (R9);
    - 80–84 % centrality ε (TF12);
    - pp skim z-vertex (placeholder #16);
    - systematics-plan review (DD1–DD3);
    - PD4 acceptance (A_μ).
  - Docs: `mu4_low_pt_interp_dr_fine_pt`, `pbpb_mu4_*` (3 docs), `pp_crossx_propagation_202611`,
    `pp24_trig_eff_hybrid_application`, `pbpb_reco_eff_ntrk_binning`, `systematics_pp_crossx_raa_plan`,
    `signal_acceptance_mass_window`.
  - Estimate: 1.5 → 3 d (each decision triggers follow-up work). Risk: medium.
- **HIJING-overlay FULL rerun.** Autonomous: NTP in 5 modes, b0to12p weights, every product.
  - Doc: `hijing_overlay_full_rerun_20261215`.
  - Estimate: it runs on its own; your time is 1 → 2 d of monitoring and checks. Risk: medium.
- **pp trigger-efficiency freeze → pp crossx refill.**
  - Steps: dR-fit plateau reach, conclusion of the jet-triggered data check, closure, then the pp crossx
    refill (all versions → one nominal).
  - Docs: `pp24_dr_fit_plateau_reach_highpt`, `pp24_jettrig_mu4_dr_data_check`, `pp_crossx_propagation_202611`.
  - Estimate: 3 → 5 d. Risk: medium.
- **Pb+Pb trigger efficiency, final → Pb+Pb crossx.**
  - Data mu4 (chosen procedure, 2023–26) + overlay FULL ε_ΔR union.
  - Docs: `pbpb_overlay_full_efficiencies`, `pbpb_mu4_fullpt_monotonic_fit`, placeholders #7, #14.
  - Estimate: 5 → 8 d. Risk: **high**.
- **Pb+Pb reconstruction efficiency → Pb+Pb crossx.**
  - N_trk classes, 2+1D, smoothing.
  - The overlay reco-match deficit is open physics; it is the reason R_AA levels are not quoted yet.
  - Doc: `pbpb_reco_eff_ntrk_binning`.
  - Estimate: 3 → 6 d. Risk: **high** (open deficit).
- **Pb+Pb pileup-survival correction 1/S → crossx** (+ its systematic).
  - Doc: `pbpb_pileup_survival_ctr_binned`, placeholder #17.
  - Estimate: 1 → 2 d. Risk: low.
- **Template-fit production → N_sig into crossx/R_AA.**
  - Steps:
    - pp per-bin fit (OS−SS + S + G + resonances);
    - Pb+Pb fit with the mixed-event combinatoric (TF10–12, Step 5);
    - validation;
    - wire N_sig into crossx/R_AA, replacing the provisional OS−SS.
  - Docs: `template_fit_analysis_decisions`, `tf_nominal_fit_build`.
  - Estimate: 7 → 12 d. Risk: **high** (physics).
- **Δp/p fake-muon program.**
  - Option A = systematic only (fake-fraction variation); Option B = the full program D0–D5.
  - Doc: `tf_dpop_fake_muon_program`.
  - Estimate: A 2 → 3 d; B 8 → 12 d. Risk: high.
- **Signal acceptance A_sig.**
  - Steps: grid sample status → NTuple → RDF target → plots → reviews.
  - Doc: `signal_acceptance_mass_window` (the grid chain has run under nohup since 2026-10-07).
  - Estimate: 3 → 5 d, plus grid latency. Risk: medium.
- **Systematics.**
  - Option A scope:
    - variation framework;
    - dominant sources: normalization (lumi, ⟨T_AA⟩, N_evt, centrality), trigger (T&P statistics/method,
      ε_ΔR, high-pT pair ε, Pb+Pb correlation term), reco (MC statistics, SFs, prior, overlay), template fit
      (combinatoric, fake, physics-background shapes, signal shape, fit configuration), acceptance
      (generator, soft-muon extrapolation), selection (Pb+Pb event selection, year combination);
    - flat estimates for the rest;
    - combination.
  - Doc: `systematics_pp_crossx_raa_plan`.
  - Estimate: A 10 → 15 d; B 15 → 22 d. Risk: **high**.
- **Final crossx + R_AA.**
  - pp and Pb+Pb 2023–26 combined, year-consistency check, data vs POWHEG/Pythia and vs the Run 2 HF-muon
    R_AA.
  - /review-plot; backups per the R_AA version-tracking rule.
  - Docs: `raa_from_rdf_crossx`, `crossx_raa_*`.
  - Estimate: 3 → 5 d. Risk: medium.
- **Freeze + reproducibility.** One tagged full-chain rerun from clean inputs, with versioned outputs.
  - Estimate: 2 → 3 d. Risk: low.
- **Total (Option A): ≈ 41 → 69 d.**

---

## 4. Week-by-week plan (Option A)

Every week has the same capacity: ~30 h analysis (code + internal note) + ~25 h thesis. Weeks 1–2 are
counted as full weeks so that work is pulled forward; that leaves about 3 days of explicit buffer in Week8.

### Week0 — Thu 17 – Sun 20 Dec (kick-off)
- **Analysis:**
  - send the external-input requests now; their lead time sets the end date (§5);
  - prepare the one-page list of the ~10 pending decisions (§3, decision sweep);
  - the HIJING-overlay FULL rerun keeps running.
- **Thesis:** confirm the GSAS dissertation format requirements and the committee/defense timeline.

### Week1 — 21 – 27 Dec
- **Analysis:**
  - decision sweep: decide all ~10 pending items this week;
  - check the HIJING-overlay FULL rerun outputs;
  - check the signal-acceptance grid chain (private no-muon-pT-filter sample) and restart it if it stopped;
  - pp trigger-efficiency freeze: dR-fit plateau reach + conclusion of the jet-triggered data check.
  - Note:
    - **muon & pair selection section** (new; the content is fully stable);
    - **Datasets update** (overlay frozen record, new pp samples).
- **Thesis: reading & formatting/prep.**
  - Columbia LaTeX template plus your macros, merged bib (note bib + KB refs), figure pipeline (copy-based,
    as in the note);
  - outline with a page budget per §2;
  - read Tian Ch.1–3 and Jiang Ch.1–2 for structure, plus KB `hi_big_picture` and `open_hf_production`.

### Week2 — 28 Dec – 3 Jan
- **Analysis:**
  - pp trigger closure → pp crossx refill (all versions → one nominal);
  - Pb+Pb pileup-survival correction 1/S into the crossx;
  - start the Pb+Pb trigger efficiency, final version: data mu4 with the chosen procedure.
  - Note: **trigger-efficiency section, pp part.**
  - **Freeze rule in force from the end of this week.**
- **Thesis: Introduction 1/3.**
  - Ch.1 Introduction (5–7 pp);
  - start Ch.2: QCD, factorization, PDFs/nPDF, heavy-quark production at the LHC.

### Week3 — 4 – 10 Jan
- **Analysis:**
  - Pb+Pb trigger efficiency, final: data mu4 + overlay FULL ε_ΔR union;
  - Pb+Pb reconstruction efficiency (N_trk classes) → Pb+Pb crossx refill.
  - Note:
    - **trigger-efficiency section** (finish the Pb+Pb part);
    - **reconstruction-efficiency section** update (start).
- **Thesis: Introduction 2/3.**
  - Ch.2: QGP and HI collisions (Glauber, centrality, R_AA definition);
  - Ch.2: HF in medium (collisional/radiative energy loss, dead cone, mass hierarchy, transport).

### Week4 — 11 – 17 Jan
- **Analysis:**
  - template-fit production: pp per bin + Pb+Pb with the mixed-event combinatoric;
  - Δp/p fake-muon contribution as a systematic (fake-fraction variation);
  - second passes on the Pb+Pb trigger and reconstruction efficiencies, since closures usually need one.
  - Note:
    - **reconstruction-efficiency section** (finish);
    - **signal-extraction section** (start).
- **Thesis: Introduction 3/3.**
  - Ch.2: HF-decay leptons, the single-b dimuon idea, prior measurements (Run 2 HF-muon R_AA/v_n, Run 2
    dimuon Δφ, ALICE/CMS b-hadron);
  - **Ch.3 LHC & ATLAS detector** (new, not in your budget; ~3 d, compress by reusing Tian Ch.3 structure).

### Week5 — 18 – 24 Jan
- **Analysis:**
  - template-fit validation + wire N_sig into crossx/R_AA;
  - signal acceptance A_sig: finalize;
  - systematics: start the variation framework + normalization and trigger sources.
  - Note:
    - **signal-extraction section** (finish);
    - **acceptance section**;
    - **cross-section/R_AA definition section**.
- **Thesis: ZDC 1/2.**
  - ATLAS ZDC description and its role in HI (event-selection cut 2 uses ZDC timing; ties into your
    analysis);
  - your ZDC work, part 1 (method, data).

### Week6 — 25 – 31 Jan
- **Analysis:**
  - systematics: reconstruction, template-fit and acceptance sources; flat estimates for the rest;
    combination tables.
  - Note: **systematics section** (start → ~70 %).
- **Thesis: ZDC 2/2.**
  - ZDC work, part 2 (performance results, calibration/monitoring outcome, impact on physics);
  - chapter summary.

### Week7 — 1 – 7 Feb
- **Analysis:**
  - final crossx + R_AA, year consistency, model + Run 2 comparison;
  - /review-plot.
  - Note:
    - **systematics section** (finish);
    - **Results**;
    - **appendices**;
    - **note Introduction** (from thesis Ch.1).
- **Thesis: analysis chapters 1/2 (port from the note).**
  - Ch.5 data & simulation, with the MC-generator pedagogy (new part);
  - Ch.6 selection + centrality;
  - Ch.7 truth studies;
  - Ch.8 efficiencies.

### Week8 — 8 – 14 Feb
- **Analysis:**
  - freeze + one tagged full-chain rerun from clean inputs, versioned outputs;
  - **buffer (~3 d)** for slips and regressions, gained by pulling work into Weeks 1–2.
  - Note:
    - **Conclusion**;
    - gates G1–G7 (/sync-note-figures, /check-note-sync, /verify-citations, /compile-note);
    - circulate v1.
- **Thesis: analysis chapters 2/2 + closing.**
  - Ch.9–10 (signal extraction, acceptance, crossx/R_AA, systematics);
  - **Ch.11 results & discussion (new)**, Ch.12 conclusion, abstract, acknowledgments;
  - one full read-through.

**Critical path:**
- the chain: decisions (Week1) → Pb+Pb trigger and reconstruction efficiencies (Week2–4) → template fit
  (Week4–5) → systematics (Week5–6) → final results (Week7) → note Results/Systematics → thesis Ch.10–11
  (Week8);
- a slip in the template fit or in the Pb+Pb efficiencies first uses up the Week8 buffer, then moves the
  thesis results chapter one-for-one;
- the intro and ZDC thesis blocks are off the critical path, so they are the second buffer: if analysis slips
  further, swap one ZDC week with Week8.

---

## 5. External dependencies (lead time sets the end date; request in Week0)

| Input | Needed for | Placeholder now |
|---|---|---|
| Pb+Pb 2024/2025 centrality calibration + ⟨T_AA⟩ (+ uncertainties) | R_AA normalization, overlay centrality | 2023 values (#1, #2, #15) |
| Run 3 per-year luminosity uncertainty (pp-ref 2024, Pb+Pb 23–26) | lumi systematic | not set (#5) |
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
4. Is there a hard external deadline (defense date, committee submission) that fixes Week8?

---

## 7. Option B — full-rigor plan (16 weeks, 2026-12-21 → 2027-04-11; contingency to 2027-04-25)

**What B adds on top of A:**

| Addition | Est. nominal → realistic |
|---|---|
| Full Δp/p fake-muon program D0–D5: muon-level Δp/p templates (fullsim real μ + a π/K-enriched MC to be identified), reco-level yield fit, propagation to the pair fit, double-subtraction check | 8 → 12 d (instead of 2 → 3) |
| Every systematic source evaluated individually (normalization, trigger, reco, momentum scale, template fit, acceptance, selection: all sources of the systematics plan), with correlations through to R_AA | 15 → 22 d (instead of 10 → 15) |
| Medium-WP full chain (trigger ε, reco ε, SF, template fit, crossx) | 5 → 8 d |
| Note: full fake-muon section, a longer systematics chapter, a round of group comments | +4 → +6 d |

**Totals for B:**
- analysis ≈ 57 → 92 d;
- note ≈ 30 → 38 d;
- ≈ 49–72 effective days at the 0.55–0.6× agent factor.

**Hours assumed:**
- Week1–Week2 (holidays): analysis 18 h/wk, thesis 15 h/wk;
- Week3–Week8: analysis 30 h/wk, thesis 25 h/wk;
- Week9–Week16: analysis 40 h/wk, thesis 15 h/wk.

**Freeze rule:** after Week2, as in A. External-input requests (§5) are sent in Week0 (Dec 17–20), as in A.

| Week | Dates | Analysis: code | Analysis: note | Thesis |
|---|---|---|---|---|
| Week1 | 21–27 Dec | decision sweep; HIJING-overlay FULL rerun checks; signal-acceptance grid chain check/restart; start the pp trigger-efficiency freeze | muon & pair selection (new) | **prep**: GSAS format, LaTeX template, merged bib, outline + page budget; read Tian Ch.1–3, Jiang Ch.1–2 |
| Week2 | 28 Dec–3 Jan | pp trigger freeze → pp crossx refill + closure; Pb+Pb pileup-survival correction. **Freeze** | Datasets update; trig-eff pp part (start) | **Intro 1/3**: Ch.1; Ch.2 QCD, factorization, (n)PDFs, HQ production |
| Week3 | 4–10 Jan | Pb+Pb trigger efficiency (data mu4 + overlay ε_ΔR); Pb+Pb reconstruction efficiency (N_trk) | trig-eff pp + Pb+Pb | **Intro 2/3**: QGP, Glauber/centrality, R_AA; HF energy loss, dead cone |
| Week4 | 11–17 Jan | Pb+Pb trigger/reco second pass (closures) → Pb+Pb crossx refill | reco-eff update | **Intro 3/3**: HF-decay leptons, single-b dimuon idea, prior measurements; **Ch.3 LHC & ATLAS** |
| Week5 | 18–24 Jan | pp template-fit production + resonance templates; fake-muon program D0–D1: muon-level Δp/p templates, π/K-enriched MC choice | reco-eff finish | **ZDC 1/2**: ATLAS ZDC + its HI role; your work part 1 |
| Week6 | 25–31 Jan | Pb+Pb template fit with the mixed-event combinatoric; fake-muon program D2–D3: reco-level muon Δp/p yield fit | signal extraction (start) | **ZDC 2/2**: your work part 2, performance, summary |
| Week7 | 1–7 Feb | template-fit validation + wire N_sig into crossx/R_AA; fake-muon program D4–D5: propagation to the pair fit, double-subtraction test | signal extraction (cont.) | Ch.3 finish + reconstruction/centrality pedagogy; Ch.5 data & simulation (MC-generator pedagogy) |
| Week8 | 8–14 Feb | signal acceptance A_sig finalize; template-fit/fake-muon review loops | signal extraction incl. fake-muon (finish); acceptance; crossx/R_AA definition | Ch.6 selection & centrality; Ch.7 truth studies (both stable) |
| Week9 | 15–21 Feb | systematics: variation framework; normalization (lumi, ⟨T_AA⟩, N_evt, centrality); trigger (T&P statistics, T&P method, ε_ΔR) | (light) appendix: closures | Ch.8 trigger efficiency (port) |
| Week10 | 22–28 Feb | systematics: trigger (high-pT pair ε, Pb+Pb correlation term, centrality dependence); reco (MC statistics, SFs, prior, within-cell η^pair shape) | systematics (start) | Ch.8 reconstruction efficiency (port) |
| Week11 | 1–7 Mar | systematics: reco (interpolation, close-by pairs, overlay ε); momentum scale/resolution; **launch the Medium-WP full chain** (agent reruns in parallel) | systematics (cont.) | Ch.9 signal extraction (port from the note draft) |
| Week12 | 8–14 Mar | systematics: template fit (combinatoric, fake, physics-background shapes, signal shape, fit configuration, template statistics); acceptance (generator, soft-muon extrapolation, medium modification); selection (reco cuts, pp vertex association, Pb+Pb event selection, year combination); Medium-WP chain complete + compared | systematics (cont.) | Ch.9 acceptance + fake-muon |
| Week13 | 15–21 Mar | systematics combination, correlations, summary tables/plots; /review-plot | systematics (finish) | buffer: revise Ch.1–4 with advisor/committee feedback |
| Week14 | 22–28 Mar | final crossx + R_AA (2023–26 combined), year consistency, model + Run 2 comparison; take in any external inputs that have arrived | Results; appendices | Ch.10 cross section, R_AA & systematics |
| Week15 | 29 Mar–4 Apr | freeze + tagged full-chain rerun; backups | Intro + conclusion; gates G1–G7; **circulate note v1 to the group** | Ch.11 results & discussion (new) |
| Week16 | 5–11 Apr | buffer: regressions, group comments | note v1.1 from comments | Ch.12 conclusion, abstract, acknowledgments; full read-through → advisor |
| (Week17–18) | 12–25 Apr | contingency: the template fit or Pb+Pb efficiencies slip (most likely), or external inputs arrive late and force a refill | | |

**Critical path (B):**
- the chain: decisions (Week1) → Pb+Pb trigger and reconstruction efficiencies (Week3–4) → template fit +
  fake-muon program (Week5–8) → systematics (Week9–13) → final results (Week14) → thesis Ch.10–11
  (Week14–15);
- the longest link is fake-muon program → template fit → template-fit systematics, because the fake-muon
  result feeds the template-fit systematics;
- fallback: if no usable π/K-enriched MC is identified by the end of Week5, treat the fake-muon contribution
  as a systematic only, as in A; that saves ~1.5 weeks.

**What B still cannot guarantee:** the external inputs (§5). If the 2024/25 centrality and ⟨T_AA⟩ or the
Run 3 lumi uncertainties have not arrived by Week14, B ends with the same disclosed placeholders as A for those
items. Every other part of the result is then final.

