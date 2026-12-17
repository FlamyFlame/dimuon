# IntNote update 2026-12 — efficiencies, datasets MC, muon/pair selection, preliminary systematics

## Objective
Bring the internal note (`IntNotes/`, ANA-HION-2023-07-INT1) up to the 2026-12-16 analysis state (user request
2026-12-16): (1) trigger-efficiency section (pp + Pb+Pb) to the current procedures; (2) reconstruction-efficiency
section (pp + Pb+Pb); (3) other sections where possible: Datasets MC section, the missing muon + pair selection
section; (4) a very initial, explicitly PRELIMINARY systematics chapter (list of planned sources only). NO template-fit
section and NO explorative template-fit plots. Then commit + push the IntNotes repo.

## Autonomy Contract (DONE 2026-12-17)
- Mandate: run autonomously to DONE; do NOT pause to confirm progress. Finishing a
  plan, a passing small test, or one pipeline stage is NOT a stopping point.
- Done = (1) `tex/trigger_efficiency.tex` + `tex/reconstruction_efficiency.tex` describe the current nominal pp and
  Pb+Pb procedures (open user decisions disclosed as \PHtext/\PHbox), figures synced via the manifest; (2) `tex/datasets.tex`
  MC section current; new muon/pair-selection section; (3) new `tex/systematics.tex` labelled PRELIMINARY (source list);
  (4) /review-note PASS (or escalation), note compiles clean (G6); (5) IntNotes committed + pushed to gitlab (or the
  user told why not); placeholder.md synced; this doc + INDEX updated.
- Stop-and-ask = ANY physics-results-bending ambiguity (no fixed list; use judgment;
  when unsure whether an ambiguity is blocking, treat it as blocking → AskUserQuestion).

## Context
- Last note efficiency update: 2026-10-07 (`intnote_trig_reco_eff_update_2026_10.md`) + reco D7 commit b41a1e3 (2026-10-13).
- Gap audit: `Analysis/docs/thesis_analysis_plan_8wk_202612.md` §1.
- CONCURRENT: `hijing_overlay_full_rerun_20261215.md` (autonomous, started 2026-12-16) regenerates EVERY Pb+Pb overlay
  product (trigger ε_ΔR, N_trk-class reco eff). Pb+Pb overlay numbers/figures in the note are therefore pre-rerun and
  must be labelled as such; this task must NOT regenerate overlay outputs (output collision).
- Uncommitted IntNotes work of 2026-11-13 (event_selection.tex, survival table/figures, manifest entries) is already
  \input by the master; it is committed as a separate commit.

## Sub-steps
1. Parallel drafting by 4 subagents (disjoint files; scratch docs in the session scratchpad `sub/`):
   T = trigger_efficiency.tex (trigeff_* figures), R = reconstruction_efficiency.tex (recoeff_* figures),
   S = datasets.tex + new muon_pair_selection.tex, Y = new systematics.tex. Orchestrator owns the master .tex,
   manifest/provenance, bib, placeholder.md, git, compile.
2. Merge: master \input, manifest entries, bib entries; /sync-note-figures; compile.
3. /review-note loop (log `.claude/logs/review-note-20261216-230436-intnote-eff-update-dec.md`).
4. Commit (event-selection commit separate) + push.

## Accumulated Findings
(append-only)

## Ruled Out
(append-only)

## Latest Stage
(cleared — DONE 2026-12-17)


### Progress 2026-12-16 (orchestrator)
- IntNotes commit 84487dc: the 2026-11-13 event-selection section (previously uncommitted) committed separately; baseline build clean (58 pp).
- Y (systematics) DONE: `IntNotes/tex/systematics.tex` (\label{sec:syst}), opening \PHbox (nothing evaluated, plan not user-reviewed), groups A–G with plan IDs from `systematics_pp_crossx_raa_plan.md`, table tab:syst:sources, Option-A full/flat/sens. column; no numbers. Extra sources flagged as not-in-plan: pileup survival (#17), pp trigger granularity, pair-origin composition / gap acceptance / empty-cell fallback. Scratch `_sub_syst.md`.
- T (trigger) DONE: `trigger_efficiency.tex` rewritten to the applied procedures. FINDING (verified in code, `dr_correction_sample_cfg.h:1013` `PairTrigEffCrossxRegionBMode()="dr_fit_cascade"`): pp region B single-value × SF1SF2 is OBSOLETE since USER D11 2026-12-03 — ε1ε2ε_ΔR cascade over 9–150 GeV, both signs. Pb+Pb data mu4 applied = fp_D_l8_w2_d03 (choice still open, \PHbox). Pb+Pb crossx on disk reads D29 (edge 1.0) fits from backup_pre_d31_20261210 while figures show D31 (edge 1.05) — disclosed. pp data mu4 refit 12-11 (488239 fix) postdates the turn-on figures and the pp crossx — disclosed. pp closure figure header stale (interp/single-value text) → not used, \PHbox. Closure numbers OS 1.0004/0.9965, SS 1.0069/0.9921; Pb+Pb 1.0045–1.0083. Figures + manifest entries + 5 retired copies: scratch `_sub_trigeff.md`.
- Follow-up for systematics.tex: B4/B5 + "granularity" item describe superseded procedures → fix at merge.
- S (datasets + selection) DONE: datasets.tex MC section rewritten (pp FULL ATLHI-666 9.87 M + 803336–803342 e8631 3.02 M; overlay full 480 configs, frozen record 500 ds / 10.41 M; note numbers from the 7.07 M subset disclosed; POWHEG truth only); NEW `tex/muon_pair_selection.tex` (sec:musel, tab:musel:cuts, every cut with code anchor in % comments). Verified by orchestrator: re-merged ip12+ valid and in b0to12p; resonance veto drops ANY pair with an OS-tagged muon (`DimuonDataAlgCoreT.c:940-952`). Bib: Ball:2012cx/Lange:2001uf only in unloaded bib/ATLAS-useful.bib; 3 keys missing everywhere — generators named without \cite. Placeholder recs: items 12/13/15 stale. Cross-file flags: reconstruction_efficiency.tex pp sample size + "test productions only" (R agent owns).
- R (reco) DONE: D11 numerator (migration-in 1.32 %), 15-bin fine pT axis + ln-pT interpolation, SF_2024 (0.5919 → 0.5614), strict/split closures (1.0011/1.0019), no η^pair reweighting (user 2026-12-16), within-cell shape syst kept but \PHbox (old product); Pb+Pb rewritten: crossx applies overlay 3+1D ε^{reco,SF_2024} per N_trk class (`s_pbpb_real_effs = true`), DD7 2+1D main not yet in crossx, deficit open, pre-rerun numbers. Run 2 placeholder only in the legacy chain. Scratch `_sub_recoeff.md`.
- Merge step (orchestrator): cross-file stale text — datasets.tex Run-2-proxy box, trigger_efficiency.tex R_AA reason, systematics C7/C8 + procedure R_AA note, reco PHtext on datasets; placeholder items 3,7,10,12,13,14,15.
- Merge DONE: master \input muon_pair_selection (after event_selection) + systematics (after reconstruction_efficiency); systematics B3–B5 redefined to the applied trigger procedures (plan IDs kept, \PHtext that plan B4/B5 need redefinition), C7/C8 updated (C8 retired), deficit item added, R_AA reason = deficit; datasets Pb+Pb box rewritten; manifest trig/reco blocks rebuilt (8 retired copies git rm'd); `/sync-note-figures` SYNC: CLEAN (29 figs); build clean 67 pp, 0 undefined, 1 overfull 5.9 pt; placeholder.md: STATUS notes items 3,7,10,12–15, new items 19–22.
- /review-note it.1 (2 reviewers) FAIL 14 W → amended; G2 citation-verifier: 1 MAJOR (TRIG-2018-01 "ΔR-dependent correction" claim) → fixed; 9 generator/PDF keys added + VERIFIED. it.2 FAIL 5 W → amended. Build 68 pp clean.
- FINDING (it.2 reviewer, verified in code by reviewer; for the USER): the Pb+Pb MC trigger closure (`FillPbPbMCTrigEffClosure.cxx` optB_nom, D20 per-step neighbour-mean rules) does NOT follow the applied crossx routing (`PbPbPairTrigEffCrossxEvaluator.h:131-132` joint S3+S4 rejection + single-neighbour backup) → quoted 1.0045–1.0083 do not test the applied procedure. Disclosed in the note, placeholder item 23. Not rerun here (collides with `hijing_overlay_full_rerun_20261215.md`).
- FINDING: the pp crossx fill 2026-12-10 already reads the 12-01 extended-sample products (datasets draft claimed otherwise; fixed, placeholder 21 reworded).
- Doc/code drift noticed (not fixed, out of note scope): `pp_crossx_propagation_202611.md` §2 still states the old hybrid; `pythia_fullsim_overlay.md:28,44` + `FullSimSampleType.h:250-256` comment + `ami_weights.md:149` describe the old Gaussian f_z / pp-beam overlay; `PairTrigEffCrossxEvaluator.h:309` "uncapped in pT" comment vs D12 ε(60) hold.

### Final summary 2026-12-17
- /review-note: 3 iterations (0 CRITICAL throughout; 14 → 5 → 2 WARNING), then closed under the NEW user rule (max 3 review
  iterations for all loops; after the 3rd review the main agent applies the fixes and moves on). Iteration-4 reviewer stopped.
  Log `.claude/logs/review-note-20261216-230436-intnote-eff-update-dec.md`.
- IntNotes pushed to gitlab master 40c9500..73f56a9 (12 commits: 5 older local + event selection 84487dc + 7 of this task). Note 68 pp, clean build.
- Open for the USER: Pb+Pb MC trigger closure routing ≠ applied crossx routing (placeholder 23); all Pb+Pb overlay
  numbers/figures to be refreshed after `hijing_overlay_full_rerun_20261215.md`; pp closure figure header stale (figure withheld);
  systematics plan B4/B5/B6/C8 to be redefined at the plan review.
