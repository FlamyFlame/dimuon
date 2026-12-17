# Plan to finish the analysis, the internal note and the PhD thesis (17 Dec 2026 → 14 Feb 2027)

Based on the analysis status and the internal note ANA-HION-2023-07-INT1 (58 pages, last built 13 Nov 2026)
as of 16 Dec 2026.

References used:
- **Analysis:** the Run 2 internal notes, i.e. the back-to-back dimuon note ATL-COM-PHYS-2021-1094 (127 pages)
  and the heavy-flavour-muon R_AA note (95 pages).
- **Thesis writing:** two Columbia theses, Yun Tian (2018) and Hanpu Jiang (2026).

---

## Summary

Every remaining task below carries an estimate in working days (1 day ≈ 8 h). The estimates already include
repeat passes, at a factor of about 1.5–2 over a single clean pass. That covers a closure that fails, a rerun
after an upstream fix, review iterations, and follow-up cross-checks.

| Track | Work needed (realistic) | Available in 8 weeks |
|---|---|---|
| Analysis code + reruns | **48–77 days** | ≈ 30 days (~30 h/week) |
| Internal-note writing | **26–32 days** | (shared with the line above) |
| Thesis writing | 1 week prep + 3 weeks introduction + 2 weeks ZDC + 2 weeks analysis chapters | ~25 h/week |

Much of the coding and rerunning runs unattended, in parallel with the writing. The demand on my own time is
therefore about 55–60 % of the raw effort, i.e. about 41–60 days against about 30 available. Even so, the
work does not fit in 8 weeks at full rigor. Two options:

- **Option A — chosen (16 Dec 2026).** By 14 Feb 2027: a complete thesis draft and internal note v1, with
  results that are **near-final but explicitly preliminary**:
  - inputs not yet available from outside the analysis stay as disclosed placeholders (see "External
    inputs");
  - systematics get a dedicated 4-week block (Week4–Week7, with the efficiency systematics started in
    Week1); the dominant sources are evaluated in full, the subleading ones get conservative flat estimates;
  - the fake-muon (Δp/p) contribution is treated as a systematic uncertainty, without the full muon-level
    yield extraction;
  - the full analysis chain is not rerun with Medium muons; a quoted sensitivity stands in for it.
- **Option B (last section).** Full rigor on every systematic, the full fake-muon program and the Medium-muon
  chain, ready for ATLAS review. Realistically **16 weeks (to 11 Apr 2027), plus 2 weeks of contingency (to
  25 Apr 2027)**. The non-analysis thesis chapters keep the 8-week schedule.

**Freeze rule (both options):** after Week2 no new alternative procedures, fit forms or binning variants are
introduced. From then on, only the nominal procedure and its systematic variations are built.

---

## Internal note — what is missing or unfinished, and the writing cost

Current chapters: Introduction / Datasets / Analysis (event selection, truth-level studies, trigger
efficiency, reconstruction efficiency) / Results (empty) / Conclusion (empty). Compared with the Run 2 dimuon
note (Introduction, Datasets, Efficiency corrections, Selections and yield extraction, Momentum imbalance and
template fitting, Systematics, Results, 12 appendices), the gaps are:

| Note section | State now | What is missing | Writing estimate (incl. review) | Can be written in |
|---|---|---|---|---|
| Introduction | short draft (~1 page), 2 missing citations | motivation, Run 2 context, observable, note outline (2–3 pages) | 1 day (reuses the thesis introduction) | Week8 |
| Datasets | written, 4 open placeholders | MC description out of date: final HIJING-overlay production, extended pp Pythia samples, the private generator-level sample for the acceptance, role of POWHEG; luminosity uncertainty | 1 day | Week2 |
| Event selection | written, 2 open placeholders | **Muon and pair selection is missing entirely:** Tight working point, one-sided Δp/p < 0.12, d0/z0 and the pp all-vertex association, detector-gap fiducial cuts, opposite/same sign, resonance vetoes, signal region (mass window, pair pT > 9 GeV, \|η^pair\| < 2.2). Also open: several Pb+Pb event-selection details | **2–2.5 days** (new, 4–6 pages) | Week1 |
| Truth-level studies | complete | — | 0 | done |
| Trigger efficiency | written (last updated Oct 2026), 5 placeholders | **Out of date against the current procedure.** pp: fit-only single-muon efficiencies, ε_ΔR in 9 signed η^pair cells, new ΔR fit range and point-error model, high-pT treatment. Pb+Pb: full-overlay ε_ΔR in the single-muon-trigger union, final data mu4 procedure. Data cross-check with the jet-triggered sample | **3–4 days** (heavy edit + new figures) | pp: Week2; Pb+Pb: Week3 |
| Reconstruction efficiency | written, 16 placeholders | fine low-pT binning with interpolation; numerator including migration into the measured region; Pb+Pb overlay efficiency in N_trk classes with smoothing in N_trk; comparison with Luke's Z tag-and-probe results; open overlay matching deficit | **2.5–3 days** | Week3–Week4 |
| **Signal extraction / template fit** | **missing** | OS−SS + MC (signal + correlated background) + resonance templates; Pb+Pb mixed-event combinatoric; per-bin fits; fake/hadronic treatment; validation (10–15 pages, the largest new section) | **4–5 days** | Week4–Week5 |
| **Signal acceptance** | **missing** | definition (mass window + single-muon cuts), private sample, the ≈0.15 soft-muon extrapolation factor and its model dependence | 1.5–2 days | Week5 |
| **Cross section and R_AA definition** | **missing** (pieces sit in Datasets / Event selection) | the formula chain; luminosity; number of events with the pileup-survival correction; ⟨T_AA⟩; year combination; order of corrections | 1.5–2 days | Week5 |
| **Systematic uncertainties** | **missing** | ~30 sources in 7 groups → per-source paragraphs + summary tables | **4–5 days** | Week5–Week7 |
| **Results** | **empty** | pp cross section; Pb+Pb per centrality; R_AA; comparison with the Run 2 heavy-flavour-muon R_AA and POWHEG/Pythia; MC–data comparisons | 2–2.5 days | Week7 |
| **Conclusion** | **empty** | — | 0.5 day | Week8 |
| **Appendices** | none | closure tests, per-year consistency, Medium-muon sensitivity, fit parameters, additional efficiency maps | 2 days | Week7–Week8 |
| Final checks | — | figures up to date, numbers in the text match the analysis outputs, citations, clean compile | 1–1.5 days | Week8 |
| **Total** | | | **≈ 26–32 days** | |

Expected length: 58 → ~110–130 pages, the same scale as the Run 2 dimuon note.

---

## Thesis — structure and sections that need new writing

New writing was budgeted for the **Introduction** (3 weeks) and the **ZDC work** (2 weeks), with the rest
adapted from the internal note. The two Columbia theses show that the following **also need new writing**,
because an internal note does not contain them:

| Section | Why it is new | Typical size (Tian / Jiang) | Placed in |
|---|---|---|---|
| **Physics background** (QCD, QGP, heavy-flavour production, energy loss and dead cone, b vs c, heavy-flavour decay leptons, prior measurements) | the note introduction is 2–3 pages; a thesis has a full chapter | 18 / 40 pages | inside the 3 introduction weeks (to be confirmed) |
| **LHC and ATLAS detector** (inner detector, calorimeters incl. FCal, muon spectrometer, trigger/DAQ, forward detectors) | the note cites it but does not describe it | 25 / 19 pages | Week4 (not in the original budget) |
| **Reconstruction and centrality** (tracking, muon reconstruction and working points, Glauber model and FCal centrality) | the note assumes it | ~10 pages | Week4 / Week7 |
| **Event generation and simulation** (Pythia8 pT-hat slices and cross-section weights, HIJING overlay, POWHEG bb̄ + cc̄, Geant4) | the note lists the samples without explaining the generators | 5–8 pages | Week7 (expansion of Datasets) |
| **Results discussion** (models, comparison with Run 2) | the note results are terse; the thesis must interpret them | 10–15 pages | Week8 |
| **Conclusion and outlook** | new | 3–5 pages | Week8 |
| **Abstract, acknowledgments, front matter, GSAS formatting** | new | — | Week1 (template) + Week8 (text) |
| **Other service / qualification work** besides the ZDC (if any) | new | — | to be confirmed |

Proposed outline (~200–250 pages; Jiang's thesis is 201 pages, Tian's 495 pages covers four analyses):
1 Introduction · 2 Physics background · 3 LHC and ATLAS · 4 ZDC work · 5 Data and simulation ·
6 Event, muon and pair selection; centrality · 7 Truth-level studies · 8 Trigger and reconstruction
efficiency · 9 Signal extraction and acceptance · 10 Cross section, R_AA and systematics · 11 Results and
discussion · 12 Conclusion · Appendices.

Chapters 1–4 and 11–12 are new. Chapters 5–10 are adapted from the note, expanded with more explanation.
Adapting runs at about 3–4 pages/day, against about 1–1.5 pages/day for new text.

---

## Remaining analysis work

Each task gives the nominal estimate → realistic estimate (with repeat passes) and a risk level.

- **Open analysis decisions.**
  - pp single-muon trigger efficiency at low pT: coarse vs fine ΔR cells.
  - Pb+Pb single-muon (mu4) trigger efficiency at high pT: choice among three procedures — stitched low/high-pT
    fit, joint fit across centralities with an ordering constraint, monotonic full-pT joint fit.
  - **Pb+Pb ΔR (close-by) trigger-correlation fit:** remaining fit choices.
  - High-pT pair trigger efficiency (pp): two temporary choices (a merged pT cell; same-sign pairs using the
    opposite-sign values) and the over-correction seen at 74–106 GeV.
  - Pb+Pb reconstruction efficiency: merging of the highest N_trk classes.
  - Trigger efficiency for muons in the 80–84 % centrality range of the mixed-event template.
  - pp skim: whether to remove the vertex-z requirement (needs a pp re-skim if removed).
  - Review of the systematics plan.
  - Signal acceptance: whether the definition with the ≈0.15 soft-muon extrapolation stands.
  - Estimate: 1.5 → 3 days (each decision triggers follow-up work). Risk: medium.
- **Final HIJING-overlay production: full rerun of the MC chain** (all reconstruction products, impact
  parameter up to and above 12 fm, event-geometry weights). Running.
  - Estimate: 1 → 2 days of checks. Risk: medium.
- **HIJING-overlay reconstruction efficiency vs data.** Compare with Luke's Z tag-and-probe results and match
  at 20 GeV.
  - Estimate: 1.5 → 3 days. Risk: medium (depends on the size of the difference).
- **pp trigger efficiency: freeze → pp cross-section refill.**
  - Steps: ΔR-fit plateau reach, conclusion of the jet-triggered data cross-check, closure, then the pp cross
    section refilled with one nominal version.
  - Estimate: 3 → 5 days. Risk: medium.
- **Pb+Pb trigger efficiency, final → Pb+Pb cross section.** Data mu4 efficiency (2023–26, chosen procedure)
  combined with the ΔR-correlation correction from the full overlay.
  - Estimate: 5 → 8 days. Risk: **high**.
- **Pb+Pb reconstruction efficiency → Pb+Pb cross section.**
  - N_trk classes, smoothing in N_trk.
  - The overlay matching deficit is still open; until it is understood, R_AA levels are not quoted.
  - Estimate: 3 → 6 days. Risk: **high**.
- **Pb+Pb pileup-survival correction** of the number of events, applied in the cross section (plus its
  systematic).
  - Estimate: 1 → 2 days. Risk: low.
- **Template-fit production → signal yields into the cross section and R_AA.**
  - Steps:
    - pp per-bin fit (OS−SS + signal + correlated background + resonances);
    - Pb+Pb fit with the mixed-event combinatoric;
    - validation;
    - signal yields replace the provisional OS−SS in the cross section and R_AA.
  - Estimate: 7 → 12 days. Risk: **high**.
- **Fake muons (Δp/p).**
  - Option A: systematic only (fake-fraction variation). Option B: full muon-level template fit propagated to
    the pair fit.
  - Estimate: A 2 → 3 days; B 8 → 12 days. Risk: high.
- **Signal acceptance.** The private generator-level sample (no muon-pT filter) has been in production on
  the grid since Oct 2026. Remaining: processing, acceptance maps, review.
  - Estimate: 3 → 5 days, plus grid latency. Risk: medium.
- **Systematics.**
  - Efficiency systematics (start in Week1): trigger (tag-and-probe statistics and method, ε_ΔR,
    high-pT pair efficiency, Pb+Pb correlation term); reconstruction (MC statistics, scale factors, prior,
    overlay, comparison with the Z tag-and-probe results).
  - Then:
    - normalization (luminosity, ⟨T_AA⟩, number of events, centrality);
    - template fit (combinatoric, fakes, correlated-background shapes, signal shape, fit configuration);
    - acceptance (generator, soft-muon extrapolation);
    - selection (Pb+Pb event selection, year combination).
  - Flat estimates for the subleading sources; combination.
  - Estimate: A 15 → 20 days (at least 3–4 weeks of calendar time); B 20 → 28 days. Risk: **high**.
- **Final cross section and R_AA.**
  - pp and Pb+Pb 2023–26 combined, year-consistency check, comparison with POWHEG/Pythia and the Run 2
    heavy-flavour-muon R_AA.
  - Plot review; versioned backup of each R_AA iteration.
  - Estimate: 3 → 5 days. Risk: medium.
- **Freeze and reproducibility.** One full-chain rerun from clean inputs, with versioned outputs.
  - Estimate: 2 → 3 days. Risk: low.
- **Total (Option A): ≈ 48 → 77 days.**

---

## Week-by-week plan (Option A)

Every week has the same capacity: ~30 h analysis (code + internal note) and ~25 h thesis. Systematics have a
dedicated 4-week block (Week4–Week7); the efficiency systematics start in Week1. About 2 days of buffer are
kept in Week8.

### Week0 — Thu 17 – Sun 20 Dec (kick-off)
- **Analysis:**
  - send the requests for the external inputs (see "External inputs"); their lead time sets the end date;
  - list the open analysis decisions on one page;
  - the final HIJING-overlay rerun keeps running.
- **Thesis:** confirm the GSAS dissertation format requirements and the committee/defense timeline.

### Week1 — 21 – 27 Dec
- **Analysis:**
  - settle the open analysis decisions, **including the Pb+Pb ΔR fit decisions**;
  - **compare the HIJING-overlay reconstruction efficiencies with Luke's Z tag-and-probe results and match
    them at 20 GeV**;
  - **start the efficiency systematics** (trigger and reconstruction);
  - check the outputs of the final HIJING-overlay rerun;
  - check the grid production of the private acceptance sample;
  - pp trigger efficiency: ΔR-fit plateau reach + conclusion of the jet-triggered data cross-check.
  - Note: **muon and pair selection section** (new; the content is stable).
- **Thesis: reading, formatting and preparation.**
  - Columbia LaTeX template and macros, merged bibliography, figure workflow;
  - outline with a page budget per chapter;
  - read Tian Ch. 1–3 and Jiang Ch. 1–2 for structure, plus the main review articles (Busza–Rajagopal–van der
    Schee; Dong–Lee–Rapp).

### Week2 — 28 Dec – 3 Jan
- **Analysis:**
  - pp trigger closure → pp cross section refilled with one nominal version;
  - Pb+Pb pileup-survival correction into the cross section;
  - start the final Pb+Pb trigger efficiency: data mu4 with the chosen procedure;
  - start the template-fit production: pp per-bin fits;
  - efficiency systematics (continued).
  - Note:
    - **Datasets update** (final overlay production, new pp samples);
    - **trigger-efficiency section, pp part**.
  - **Freeze rule in force from the end of this week.**
- **Thesis: Introduction 1/3.**
  - Ch. 1 Introduction (5–7 pages);
  - start Ch. 2: QCD, factorization, PDFs/nPDFs, heavy-quark production at the LHC.

### Week3 — 4 – 10 Jan
- **Analysis:**
  - final Pb+Pb trigger efficiency: data mu4 + overlay ΔR-correlation correction;
  - Pb+Pb reconstruction efficiency (N_trk classes, matched to the Z tag-and-probe) → Pb+Pb cross section
    refilled;
  - template fit: Pb+Pb with the mixed-event combinatoric; validation;
  - fake-muon contribution as a systematic (fake-fraction variation).
  - Note:
    - **trigger-efficiency section** (finish the Pb+Pb part);
    - **reconstruction-efficiency section** update (start).
- **Thesis: Introduction 2/3.**
  - Ch. 2: QGP and heavy-ion collisions (Glauber model, centrality, R_AA);
  - Ch. 2: heavy flavour in the medium (collisional/radiative energy loss, dead cone, mass hierarchy,
    transport).

### Week4 — 11 – 17 Jan
- **Analysis:**
  - signal yields into the cross section and R_AA;
  - signal acceptance: final;
  - second passes on the Pb+Pb trigger and reconstruction efficiencies (closures usually need one);
  - **systematics 1/4:** efficiency systematics (trigger, reconstruction) completed.
  - Note:
    - **reconstruction-efficiency section** (finish);
    - **signal-extraction section** (start).
- **Thesis: Introduction 3/3.**
  - Ch. 2: heavy-flavour decay leptons, the single-b dimuon idea, prior measurements (Run 2 heavy-flavour-muon
    R_AA and v_n, Run 2 dimuon Δφ, ALICE/CMS b-hadron results);
  - **Ch. 3 LHC and ATLAS detector** (~3 days, following the structure of Tian Ch. 3).

### Week5 — 18 – 24 Jan
- **Analysis:**
  - **systematics 2/4:** normalization (luminosity, ⟨T_AA⟩, number of events, centrality) and template fit
    (combinatoric, fakes, correlated-background shapes, signal shape, fit configuration).
  - Note:
    - **signal-extraction section** (finish);
    - **acceptance section**;
    - **cross-section and R_AA definition**;
    - **systematics section**: efficiency part.
- **Thesis: ZDC 1/2.**
  - ATLAS ZDC description and its role in heavy-ion running (the Pb+Pb event selection uses ZDC timing,
    which ties into the analysis);
  - ZDC work, part 1 (method, data).

### Week6 — 25 – 31 Jan
- **Analysis:**
  - **systematics 3/4:** acceptance (generator, soft-muon extrapolation), selection (Pb+Pb event selection,
    year combination), momentum scale; flat estimates for the subleading sources.
  - Note: **systematics section** (continued, → ~70 %).
- **Thesis: ZDC 2/2.**
  - ZDC work, part 2 (performance results, calibration/monitoring outcome, impact on physics);
  - chapter summary.

### Week7 — 1 – 7 Feb
- **Analysis:**
  - **systematics 4/4:** combination, correlations between years and between pp and Pb+Pb, summary tables;
  - final cross section and R_AA, year consistency, comparison with models and Run 2;
  - plot review.
  - Note:
    - **systematics section** (finish);
    - **Results**;
    - **appendices**.
- **Thesis: analysis chapters 1/2 (adapted from the note).**
  - Ch. 5 data and simulation, with the event-generation part (new);
  - Ch. 6 selection and centrality;
  - Ch. 7 truth-level studies;
  - Ch. 8 efficiencies.

### Week8 — 8 – 14 Feb
- **Analysis:**
  - freeze + one full-chain rerun from clean inputs, versioned outputs;
  - **buffer (~2 days)** for slips and regressions.
  - Note:
    - **Introduction** (from the thesis introduction);
    - **Conclusion**;
    - final checks (figures, numbers, citations, compile);
    - circulate v1.
- **Thesis: analysis chapters 2/2 and closing.**
  - Ch. 9–10 (signal extraction, acceptance, cross section and R_AA, systematics);
  - **Ch. 11 results and discussion (new)**, Ch. 12 conclusion, abstract, acknowledgments;
  - one full read-through.

**Critical path:**
- open decisions (Week1) → Pb+Pb trigger and reconstruction efficiencies (Week1–4) and template fit
  (Week2–4) → systematics (Week1 for the efficiencies, dedicated block Week4–7) → final results (Week7) → note
  Results and Systematics → thesis Ch. 10–11 (Week8);
- the template fit moves one week earlier than before to make room for the 4-week systematics block; a slip
  in the template fit or in the Pb+Pb efficiencies first uses up the Week8 buffer, then delays the thesis
  results chapter by the same amount;
- the introduction and ZDC writing are off the critical path and are the second buffer: if the analysis
  slips further, one ZDC week can swap with Week8.

---

## External inputs (requested in Week0; their lead time sets the end date)

| Input | Needed for | Used until then |
|---|---|---|
| Pb+Pb 2024/2025 centrality calibration and ⟨T_AA⟩ (with uncertainties) | R_AA normalization, overlay centrality | 2023 values |
| Run 3 per-year luminosity uncertainty (pp reference 2024, Pb+Pb 2023–26) | luminosity systematic | not set |
| Total Pb+Pb hadronic cross section at 5.36 TeV, citable | number of events | 7.8 b (unvalidated) |
| Pb+Pb 2025 ZDC reprocessing (high/low-gain timing) | ZDC timing cut window | loosened side-A window (t_A > −4 ns) |
| Confirmation of the Pb+Pb 2026 run exclusions (two runs with shifted ZDC timing) | 2026 luminosity | provisional exclusion |
| Muon performance group: Run 3 heavy-ion muon scale-factor recommendation | reconstruction scale factors | 2024 scale factors as a working assumption |
| Confirmation of the b > 12 fm HIJING component of the final overlay production | overlay MC | current production |

---

## Open points

1. Does the 3-week introduction block include the physics-background chapter? Where should the ATLAS-detector
   chapter (~3 days) go?
2. Scope of the ZDC chapter (calibration, timing, monitoring, trigger?), and whether parts are already
   written (qualification-task documentation, talks). This decides whether 2 weeks is generous or tight.
3. Any hard deadline (defense date, committee submission) that fixes Week8.

---

## Option B — full-rigor plan (16 weeks, 21 Dec 2026 → 11 Apr 2027; contingency to 25 Apr 2027)

**Additions on top of Option A:**

| Addition | Estimate, nominal → realistic |
|---|---|
| Full fake-muon program: muon-level Δp/p templates (real muons from full simulation + a π/K-enriched MC sample still to be identified), muon-level yield fit, propagation to the pair fit, check against double background subtraction | 8 → 12 days (instead of 2 → 3) |
| Every systematic source evaluated individually (normalization, trigger, reconstruction, momentum scale, template fit, acceptance, selection), with correlations carried through to R_AA | 20 → 28 days (instead of 15 → 20) |
| Full analysis chain with Medium muons (trigger efficiency, reconstruction efficiency, scale factors, template fit, cross section) | 5 → 8 days |
| Note: full fake-muon section, longer systematics chapter, one round of group comments | +4 → +6 days |

**Totals:** analysis ≈ 71 → 102 days; note ≈ 30 → 38 days. Demand on my own time ≈ 56–77 days, against
≈ 66 available over 16 weeks; the 2 contingency weeks cover the upper end. Systematics get 5 dedicated
weeks (Week9–Week13), on top of the efficiency systematics started in Week1.

**Hours:**
- Week1–Week2: analysis 18 h/week, thesis 15 h/week;
- Week3–Week8: analysis 30 h/week, thesis 25 h/week;
- Week9–Week16: analysis 40 h/week, thesis 15 h/week.

**Freeze rule:** after Week2, as in Option A. External inputs are requested in Week0, as in Option A.

| Week | Dates | Analysis: code | Analysis: note | Thesis |
|---|---|---|---|---|
| Week1 | 21–27 Dec | open decisions incl. the Pb+Pb ΔR fit decisions; overlay reconstruction efficiency vs Luke's Z tag-and-probe, matched at 20 GeV; start of the efficiency systematics; check the overlay rerun and the acceptance-sample production | muon and pair selection (new) | **preparation**: GSAS format, LaTeX template, bibliography, outline and page budget; read Tian Ch. 1–3 and Jiang Ch. 1–2 |
| Week2 | 28 Dec–3 Jan | pp trigger freeze → pp cross section + closure; Pb+Pb pileup-survival correction. **Freeze** | Datasets update; trigger efficiency pp part (start) | **Introduction 1/3**: Ch. 1; Ch. 2 QCD, factorization, (n)PDFs, heavy-quark production |
| Week3 | 4–10 Jan | Pb+Pb trigger efficiency (data mu4 + overlay ΔR correction); Pb+Pb reconstruction efficiency (N_trk) | trigger efficiency pp + Pb+Pb | **Introduction 2/3**: QGP, Glauber/centrality, R_AA; heavy-flavour energy loss, dead cone |
| Week4 | 11–17 Jan | Pb+Pb trigger/reconstruction second pass (closures) → Pb+Pb cross section | reconstruction efficiency update | **Introduction 3/3**: decay leptons, single-b dimuon idea, prior measurements; **Ch. 3 LHC and ATLAS** |
| Week5 | 18–24 Jan | pp template-fit production + resonance templates; fake-muon program: muon-level Δp/p templates, choice of the π/K-enriched MC | reconstruction efficiency (finish) | **ZDC 1/2**: ATLAS ZDC and its heavy-ion role; ZDC work part 1 |
| Week6 | 25–31 Jan | Pb+Pb template fit with the mixed-event combinatoric; fake-muon program: muon-level yield fit | signal extraction (start) | **ZDC 2/2**: ZDC work part 2, performance, summary |
| Week7 | 1–7 Feb | template-fit validation + signal yields into the cross section/R_AA; fake-muon program: propagation to the pair fit, double-subtraction check | signal extraction (continued) | Ch. 3 finish + reconstruction/centrality; Ch. 5 data and simulation |
| Week8 | 8–14 Feb | signal acceptance final; template-fit and fake-muon review iterations | signal extraction incl. fake muons (finish); acceptance; cross-section/R_AA definition | Ch. 6 selection and centrality; Ch. 7 truth-level studies |
| Week9 | 15–21 Feb | systematics: variation framework; normalization; trigger (finish) | appendix: closure tests | Ch. 8 trigger efficiency (adapted) |
| Week10 | 22–28 Feb | systematics: reconstruction (finish) | systematics (start) | Ch. 8 reconstruction efficiency (adapted) |
| Week11 | 1–7 Mar | systematics: momentum scale/resolution; **start the Medium-muon full chain** | systematics (continued) | Ch. 9 signal extraction (adapted) |
| Week12 | 8–14 Mar | systematics: template fit, acceptance, selection; Medium-muon chain complete + compared | systematics (continued) | Ch. 9 acceptance and fake muons |
| Week13 | 15–21 Mar | systematics combination, correlations, summary tables and plots; plot review | systematics (finish) | buffer: revise Ch. 1–4 with advisor/committee feedback |
| Week14 | 22–28 Mar | final cross section and R_AA (2023–26 combined), year consistency, models and Run 2 comparison; take in any external inputs that have arrived | Results; appendices | Ch. 10 cross section, R_AA and systematics |
| Week15 | 29 Mar–4 Apr | freeze + full-chain rerun; versioned backups | Introduction + conclusion; final checks; **circulate note v1 to the group** | Ch. 11 results and discussion (new) |
| Week16 | 5–11 Apr | buffer: regressions, group comments | note v1.1 from the comments | Ch. 12 conclusion, abstract, acknowledgments; full read-through → advisor |
| (Week17–18) | 12–25 Apr | contingency: slips in the template fit or the Pb+Pb efficiencies (most likely), or late external inputs that force a refill | | |

**Critical path (Option B):**
- open decisions (Week1) → Pb+Pb efficiencies (Week1–4) → template fit + fake-muon program (Week5–8) →
  systematics (Week1–13) → final results (Week14) → thesis Ch. 10–11 (Week14–15);
- the longest link is fake-muon program → template fit → template-fit systematics;
- fallback: if no usable π/K-enriched MC sample is identified by the end of Week5, the fake-muon contribution
  is treated as a systematic only, as in Option A; that saves ~1.5 weeks.

**What Option B still cannot guarantee:** the external inputs. If the 2024/25 centrality and ⟨T_AA⟩ or the
Run 3 luminosity uncertainties have not arrived by Week14, Option B ends with the same disclosed placeholders
as Option A for those items; everything else is final.
