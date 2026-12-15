# HIJING overlay Pb+Pb-2024 FULL sample: skim, download, bookkeeping

## Objective

Skim, download, bookkeep and sanity-check the Pb+Pb-2024-conditions Pythia8 HardQCD DiMu fullsim
HIJING-overlay FULL production (e8599 nPDF evgen, 4 isospins, 6 pT-hat slices, 5 vertex-z points ×
4 impact-parameter intervals = 20 production requests, 480 configurations). Every finished output
dataset must be skimmed exactly once; none missed, none duplicated; aborted/broken ones never. The
production is still running → this doc is re-entered periodically ("check latest status & skim
newly finished slices") — see §Runbook. Out of scope: running the overlay analysis (NTP/RDF) or
modifying analysis code (another agent's job).

> **ip12+ (b > 12 fm):** the b = 0 datasets (pile task < 53813025) are WRONG and OBSOLETE, never use them (R3, R5). Since
> 2026-11-24 production RE-RUNS the overlay on regenerated HIJING (b in [12, 26] fm, verified) INSIDE the same requests with
> the SAME r-tags and the same Pythia HITS (R6): regenerated chains = pile task >= 53813025; same NTUP cfg tag `b12pfm`, new
> merge tid. **Since 2026-12-09 only the RE-MERGED regenerated chains (ATLHI-668 HIJING HITS `…_s4688_s4688`, R9; incl. r18202) are
> valid**: the regenerated chains on the OLD HITS (merge tids 53813027–53813069) are superseded; the NTP refuses every b12pfm merge
> tid < 53867003 (`OverlayPbPb24FirstValidIp12pTid`, user 2026-12-09).

## Physics Procedure

1. **What the sample is.** Each configuration = (isospin beam ∈ {pp,pn,np,nn}, pT-hat slice ∈ 6) ×
   (vertex z, HIJING b interval). Chain per configuration: `simul` (s-tag, Pythia EVNT → HITS, vertex
   pinned per z point) → `pile` (r-tag: HIJING HITS overlay + digi + reco, Athena 24.0.90, HI mode,
   trigger simulated) → `merge` (r17855, AOD merge). The skim input = the merge AOD dataset
   `mc23_5p36TeV.<DSID>.Py8EG_A14_<beam>_hQCD_DiMu_<slice>.merge.AOD.e8599_<s>_<r>_r17855_tid<merge>_00`.
2. **Unit of bookkeeping = the merge task (jeditaskid), NOT the configuration.** One configuration
   can have several output-bearing merge tasks: (a) independent extra chains on disjoint EVNT file
   ranges (e.g. 72899: 2–3 chains per config, simul offsets 288/304 + an extension EVNT), (b) merge
   resubmissions after a broken merge (e.g. 72837 802759: broken 53155444, done 53440921).
3. **Ready to skim ⇔ merge task status ∈ {done, finished}** (user decision 2026-11-08). `finished` =
   terminal but partial (some input files failed; dataset closed). NEVER skim: `exhausted` (dataset
   still OPEN, may grow), `broken`/`failed` (no output in rucio), `pending`/`registered`/`running`,
   `aborted` (obsolete placeholders — e.g. 72838's 24 s4684 chains, 72850's 25), and any request marked
   `OBSOLETE` in `requests.tsv` (the five b = 0 "12+" requests, R5) — never skimmed, farmed or used.
4. **Event count of every dataset is the ACTUAL one** (`neventsUsedTot` of the merge task = rucio
   `events`), recorded at skim time; a `finished` task can be retried by production later (happened
   2026-11-10) → the refresh flags CHANGED; once READY again the WHOLE dataset is re-skimmed (next VER_TAG)
   and the farm swapped (superseded links removed first) — never old + new together.
5. **No duplicated events**: all 20 requests draw from the same e8599 EVNT datasets at different
   file offsets. The refresh checks that the [offset, offset+nFiles) EVNT file ranges of all
   non-aborted simul tasks are disjoint per EVNT dataset.
6. **AMI weights**: e8599 nPDF (`pythia_truth_full_sample/pythia_5p36TeV/ami_info_nPDF/`,
   `docs/ami_weights.md` table A) — NEVER e8613 (test sample only). Not used by the skim itself.
7. **Negative constraints.** The skim (`TrigRates_CA.py`, run mode `ppmcfullsim_hioverlay24`) is the
   one validated on the r17913 test sample (`hijing_overlay_pbpb24_test_sample_skim.md`); all full
   r-tags have the identical Athena 24.0.90 release / preInclude / steering / preExec (checked
   2026-11-08), differing only in the beam-spot posZ postExec and the HIJING HITS. Do not change skim
   code for this sample without re-validating.

## Reference info (everything needed to re-enter)

### Production requests (r-tag, vertex, b verified 2026-11-08 from AMI descriptions + postExec `beamcond.posZ` and the pile task HIJING HITS input)

| request | r-tag | s-tag | vtx z [mm] | b [fm] | HIJING HITS | cfg tag | status |
|---|---|---|---|---|---|---|---|
| 72900 | r17913 | s4684 | −71.2 | 0–5 | 860250 ip0_5 | vtxz-71_2mm_b0_5fm | valid |
| 72752 | r18090 | s4684 | −71.2 | 5–9 | 860251 op5_9 | vtxz-71_2mm_b5_9fm | valid |
| 72832 | r18091 | s4684 | −71.2 | 9–12 | 860252 ip9_12 | vtxz-71_2mm_b9_12fm | valid |
| 72837 | r18092 | s4684 | −71.2 | 12+ | 860253 ip12p | vtxz-71_2mm_b12pfm  **OBSOLETE (b = 0, R3/R5)** |
| 72838 | r18093 | s4685 | −28.5 | 0–5 | 860250 | vtxz-28_5mm_b0_5fm | valid |
| 72847 | r18094 | s4685 | −28.5 | 5–9 | 860251 | vtxz-28_5mm_b5_9fm | valid |
| 72848 | r18095 | s4685 | −28.5 | 9–12 | 860252 | vtxz-28_5mm_b9_12fm | valid |
| 72849 | r18096 | s4685 | −28.5 | 12+ | 860253 | vtxz-28_5mm_b12pfm  **OBSOLETE (b = 0, R3/R5)** |
| 72850 | r18097 | s4683 | −4.8 | 0–5 | 860250 | vtxz-4_8mm_b0_5fm | valid |
| 72865 | r18103 | s4683 | −4.8 | 5–9 | 860251 | vtxz-4_8mm_b5_9fm | valid |
| 72866 | r18104 | s4683 | −4.8 | 9–12 | 860252 | vtxz-4_8mm_b9_12fm | valid |
| 72867 | r18105 | s4683 | −4.8 | 12+ | 860253 | vtxz-4_8mm_b12pfm  **OBSOLETE (b = 0, R3/R5)** |
| 72869 | r18106 | s4686 | 18.9 | 0–5 | 860250 | vtxz18_9mm_b0_5fm | valid |
| 72886 | r18107 | s4686 | 18.9 | 5–9 | 860251 | vtxz18_9mm_b5_9fm | valid |
| 72887 | r18108 | s4686 | 18.9 | 9–12 | 860252 | vtxz18_9mm_b9_12fm | valid |
| 72888 | r18109 | s4686 | 18.9 | 12+ | 860253 | vtxz18_9mm_b12pfm  **OBSOLETE (b = 0, R3/R5)** |
| 72889 | r18110 | s4687 | 61.6 | 0–5 | 860250 | vtxz61_6mm_b0_5fm | valid |
| 72897 | r18111 | s4687 | 61.6 | 5–9 | 860251 | vtxz61_6mm_b5_9fm | valid |
| 72898 | r18112 | s4687 | 61.6 | 9–12 | 860252 | vtxz61_6mm_b9_12fm | valid |
| 72899 | r18113 | s4687 | 61.6 | 12+ | 860253 | vtxz61_6mm_b12pfm  **OBSOLETE (b = 0, R3/R5)** |

The five 12+ rows are OBSOLETE (R5); the regenerated ip12+ requests will be NEW rows (to be added).
All 20 rows verified 2026-11-08 (`ami command AMIGetAMITagInfo -amiTag=<r>`: description, `posZ`,
HIJING HITS name). Release/preInclude/steering/preExec identical to r17913 for all.
Human-readable request pages (CERN SSO, not reachable from SDCC):
`https://prodtask-dev.cern.ch/prodtask/inputlist_with_request/<request>/`.
cfg tag = `vtxz<z>mm_b<lo>_<hi>fm` per `FullSimSampleType.h` / `grid_sub_*.sh` `_cfg_tag` (z '.'→'_',
sign kept; the open interval uses its HITS token `12p`). r17913 is ALSO the r-tag of the TEST sample
(e8613_e8586 evgen) — the full sample is e8599, distinguished by the e-tag and its own directory.

### PanDA access (since 2026-11-24: PanDA server + rucio; BigPanDA answers 401 "No token provided")

All task information comes from the PanDA server through `pandaclient` with the grid proxy: `Client.get_task_details_json(tid)`
(status, nFiles*, errorDialog, parent_tid, reqID, raw_task_params), `Client.get_tasks_detailed_info_since` (OWN tasks only),
`Client.get_job_descriptions(tid, True)` (failed jobs), `Client.getTaskParamsMap` (EVNT offset/nFiles),
`Client.get_files_in_datasets` (per-file status). The server cannot list by reqid: task set of a request = cached listing
`<NTUP_DIR>/bookkeeping_cache/req_<req>.json` + all tasks with a registered recon.AOD / merge.AOD dataset (rucio, by
r-/s-tag) + their parents. Event counts = rucio `events` (== BigPanDA neventsUsedTot for all 355 ready merges, 2026-11-24);
rucio gives none for a still-OPEN dataset, so `exhausted`/`running` merges show 0 events. Limitation: a chain with no output
dataset yet and not in the cache is not listed until its first recon.AOD registers (before it can be skimmed).
Chain = merge → parent pile → parent simul.

**`rucio list-dids …merge.AOD.e8599_s*_<r>_r17855_tid*` is NOT a ready-list**: it shows done AND
finished (closed, partial) AND exhausted (OPEN, partial) merge outputs; it does not show broken /
failed / pending / aborted ones (verified on all 9 r-tags 2026-11-08). Select by BigPanDA status.

### Tools (all re-runnable, idempotent)

- `SkimCode/scripts/overlay_full_bookkeeping.py` (run with plain `python3` after `lsetup panda rucio`,
  NOT `python3 -I`, which drops the pandaclient PYTHONPATH) — refresh: BigPanDA → chains → readiness, EVNT
  offset-overlap check, rucio name check, merge with skim/download state → writes the bookkeeping.
- Bookkeeping files (git-tracked): `SkimCode/run_pythia_fullsim_HIJING_overlay/pbpb24_full_sample/`
  - `requests.tsv` — the request table above (input).
  - `bookkeeping.tsv` — one row per non-aborted merge task (output of refresh; overwritten).
  - `skim_state.tsv` — append-only: merge tid → skim jediTaskID, outDS, VER_TAG, date, AOD
    nfiles/events at submission.
  - `summary.txt` — per-request counts by stage (output of refresh).
- Submission: `overlay_full_bookkeeping.py submit` (pathena, one task per ready un-skimmed merge
  dataset; records skim_state).
- **Storage = BNL-OSG2_LOCALGROUPDISK + symlink farm (user decision D4, 2026-11-08)**, NOT a GPFS
  download: `overlay_full_bookkeeping.py lgd` — for every skim task done/finished: `rucio add-rule
  user.yuhang:<outDS>_EXT0 1 BNL-OSG2_LOCALGROUPDISK` (rule ids in `<NTUP_DIR>/lgd_rules.txt`), when the
  rule is OK → symlinks `<NTUP_DIR>/<ntup base>.NTUP.partNN.root` → LGD PFNs (`root://host:port/` stripped
  generically), entries of `HeavyIonD3PD` counted THROUGH the links and compared with the AOD events →
  `<NTUP_DIR>/merging-record.txt` (`<ntup>.NTUP.root | <DID> -> LGD symlink farm … | date | N entries
  [!!! MISMATCH]`). NTUP_DIR = `~/usatlasdata/pythia_fullsim_hijing_overlay_full_sample/`.
- **Entry counts go through xrootd** (`root://dcgftp.usatlas.bnl.gov:1094//pnfs/...` from `rucio list-file-replicas
  --protocols root`), NOT the /pnfs symlinks: a TChain count over the NFS /pnfs paths of merge 53160742 hung > 1 h
  (watch iter 2, 2026-11-09 ~02:44), the same 6 files over xrootd took 6 s (12000 entries). Readers of the farm
  (analysis agent) should expect the same NFS-hang risk and prefer root:// URLs for bulk reading.
- `grid_monitor.sh --mode overlay_full <skim tids>` (GPFS download + hadd) exists for small local copies
  only (e.g. one dev dataset); the canonical access is the LGD farm.

### NTUP naming

`Pythia_5p36TeV_<beam>_hQCD_DiMu_<slice>.FullSimHIJINGOverlayPbPb24.<cfg>.tid<merge>.NTUP.root` —
one file per merge task (the `tid<merge>` token keeps multiple chains of one configuration apart).
outDS (SHORT form — pathena requires the `--mergeOutput` container name `outDS/` < 120 chars; the long
form was 124): `user.yuhang.NTUP.OvlPbPb24.<beam>_hQCD_DiMu_<slice>.<cfg>.tid<merge>.<VER_TAG>.`
(≤ 94 chars); `grid_monitor.sh --mode overlay_full` maps `…_EXT0` back to the NTUP name above.
VER_TAG `Nov2026.v1` (bump on any resubmission of the same merge dataset; skim_state keeps every line).
Combining files per configuration (and configs per b/z) is the analysis agent's decision
(`FullSimSampleType.h` currently reads ONE config per year — the test one).

## Runbook ("check latest status & skim newly finished")

0. **Regenerated ip12+**: handled automatically (R6). If the 4 other requests restart under NEW r/s tags → TAG-MISMATCH
   warning → verify in AMI, add a `requests.tsv` row.

1. `cd SkimCode; source setup_25.sh; cd run_pythia_fullsim_HIJING_overlay; lsetup panda rucio`
   (proxy: `voms-proxy-init -voms atlas -valid 96:00` — user types the passphrase).
2. `python3 ../scripts/overlay_full_bookkeeping.py refresh` → read `summary.txt`, check the
   OVERLAP / CHANGED / NAME-MISMATCH warnings (any → stop, investigate).
3. `python3 ../scripts/overlay_full_bookkeeping.py submit --dry-run`, then without `--dry-run`.
4. `python3 ../scripts/overlay_full_bookkeeping.py lgd` (repeat until no rule is replicating; FTS
   can take 1–12 h), then `refresh` again: every skimmed row must reach `available_ok` (NTUP entries
   == AOD events). `skim:failed/broken/exhausted` or `DOWNLOADED_MISMATCH` → retry the skim task
   (`pbook retry`) or `submit --resubmit <merge tid> --ver-tag <new> [--nfiles-per-job 1]` (refuses unless the
   last skim is failed/broken/exhausted/aborted; new skim_state line), never silently skip.
   ORPHAN warning → a PanDA skim task missing from skim_state: reconcile by hand before submitting.
   If an input dataset is only complete at a failing site: `rucio add-rule --lifetime 2592000 <AOD DID> 1
   BNL-OSG2_LOCALGROUPDISK`, add a `holds.tsv` line (merge, rule id, reason, date), re-skim when the rule is OK,
   then delete the hold line. **Automated since 2026-11-15** for brokerage-stuck skims (`autofix`, below).
5. Unattended: `[AUTO_SUBMIT=1] bash ../scripts/overlay_full_watch.sh [POLL_MIN] [MAX_ITER]` (harness background or
   tmux) loops refresh + lgd (+ `autofix` each pass with AUTO_SUBMIT=1: site-side failures → resubmit; partial
   `finished` → retryTask; **brokerage-stuck** skim (errordialog "brokerage failed"/"no candidates" and `exhausted`, or
   `pending`/`ready` > 12 h after creation) → input AOD rule to BNL LGD (30 d) + `holds.tsv` + kill skim; held merge
   with rule OK and terminal latest skim → re-skim next VER_TAG + drop the hold; hold rule not OK/REPLICATING →
   NEEDS-HUMAN; stuck although the input is already at BNL = capped HIMEM queue → WAIT ≤ 72 h, then NEEDS-HUMAN) and exits with ONE line: `DONE` / `ACTION: …` (failed skim, mismatch,
   warning, overlap above the R1 baseline 16, newly READY datasets to submit) / `TIMEOUT`. Log
   `pbpb24_full_sample/watch.log`.
6. Append a Progress Log entry; bump INDEX.md; commit the bookkeeping files.

## Context

- Test sample (same recipe, r17913, e8613, pp beam, b 0–5, vtx −71.2): `hijing_overlay_pbpb24_test_sample_skim.md`,
  `hijing_overlay_pbpb24_test_6slices.md` (CLOSED). Test NTUP size: ~21.6 GB per 10k events (b 0–5) = 2.16 MB/event.
- pp24 full sample precedent for LOCALGROUPDISK storage: `pythia_fullsim_pp24_full_sample_skim.md`,
  `SkimCode/scripts/fullsim_pp24_full_to_lgd.sh`.

## Design Decisions

- D1 (user 2026-11-08): skim merge tasks with status done + finished.
- D2: bookkeeping unit = merge task; NTUP and outDS carry `tid<merge>` (Physics Procedure §2).
- D4 (user 2026-11-08): outputs stay on BNL-OSG2_LOCALGROUPDISK, read through a symlink farm in the
  full-sample dir (pp24-full precedent) — the GPFS data area (~0.45 TB free) cannot hold O(10 TB).
- D5: short outDS form (pathena 120-char container limit), mapped back to the long NTUP name.
- ~~D6~~ (user 2026-11-09, superseded by D7 on 2026-11-11): the "12+" skims (b = 0 fm in truth, R3) are KEPT — skimmed, replicated to LGD, file
  names unchanged (`b12pfm`, matching the production), flagged `BAD_CONFIG` via the `note` column of
  `requests.tsv` → every bookkeeping row + summary line. Use decided later (e.g. extra central statistics).
- D7 (user 2026-11-11, SUPERSEDES D6): the "12+" (b = 0) datasets are confirmed WRONG and OBSOLETE by the
  heavy-ion group → never used; skims killed, LGD rules deleted, farm links + records removed (R5); requests
  marked `OBSOLETE` in `requests.tsv` (bookkeeping stage `obsolete`; submit/resubmit/lgd/autofix skip them).
- D8 (USER 2026-12-14, resolves R8): the skim's PV requirement stands for MC (current skim code unchanged); b > 12 fm short skims
  (PV-less rate 1.4e-5 there, 0 in 4.3 M b 0–12 events) are ACCEPTED and farmed with their NTUP entry count. b 0–12 shorts stay held.
- D3: include ready datasets of ALL 20 requests (not only the 9 in the user's 2026-11-08 table): the
  goal is "skim everything finished"; on 2026-11-08 72865 (2) and 72898 (1) had done merges.

## Implementation Plan

1. [x] bookkeeping/refresh script + requests.tsv; first refresh (all 20 requests).
2. [~] submit script; pilot = 1 task (53546967), check its scout jobs; then all ready.
3. [x] storage → LGD + symlink farm (D4); size estimate per b (R2, R4).
4. [ ] LGD rules + farm + entry check for all skimmed; bookkeeping updated; storage estimate (task 4).

## Progress Log

### 2026-12-15 SWITCH DONE: frozen re-merged record `merging-record_frozen_20261215.txt` (500 datasets, 10 411 959 events; audit 0 problems)
- Watcher DONE (iter 33): 500 re-merged datasets available_ok, 0 in flight, 0 held (32 b > 12 fm shorts accepted, D8), 0 warnings beyond the
  16 known R1 overlaps. 2026-12-14: one brokerage-stuck skim waited > 72 h behind our OWN BNL user share (JEDI final check `weight below
  MIN_WEIGHT_user`, userQ 517) → BNL_WAIT_HOURS 72 → 168 (2d1f697).
- `freeze --deficit accept` (user 2026-12-09): one dataset per Pythia simul task — 360 re-merged replacing old, 139 re-merged new statistics,
  1 OLD kept (merge 53199247, 72900 pp pTH24_40, z −71.2 b 0–5, 36 000 ev; its re-merged twin is an `exhausted` production merge), 3 old-HITS ip12+
  excluded, 8 partial re-merged accepted (430 ev). Per (z, b) 97.6–100 % of 506 000 except z 61.6 b > 12 = 817 672 (r18202 has 44 chains).
  Report: `pbpb24_full_sample/freeze_report_20261215.txt`. 0 errors.
- Independent `overlay_full_freeze_audit.py --recount 20`: 895 e8599 merges walked to simul; 499/499 done/finished re-merged simul tasks in
  the record; no simul/pile twice; pile HITS ↔ (z, b) consistent; b > 12 all re-merged ≥ 53867003; entries = rucio AOD events (accepted
  shorts excepted); 20/20 xrootd recounts; PROBLEMS 0. Per (b, gen): b0–5 rem 119 (2 477 870) + old 1 (36 000); b5–9 rem 120 (2 529 600);
  b9–12 rem 120 (2 529 970); b>12 rem 140 (2 838 519).
- NOT done (USER go needed, blast radius): NTP/analysis still on `merging-record_frozen_20261125.txt` (OVERLAY_FARM_RECORD; event-geometry
  weight tag frozen20261125_sumkde). Repointing = NTP rerun (rebuild PythiaAnalysisClasses_h.so first: ip12+ guard 53867003) + every
  overlay efficiency / weight / closure consumer (pbpb_overlay_full_efficiencies.md, hijing_overlay_pbpb24_full_sample_ntp_qa.md).

### 2026-12-14 R8 resolved (D8): b > 12 fm short skims ACCEPTED and farmed
- `overlay_full_bookkeeping.py`: skim_short state `accepted` (b12pfm only, `short_accepted()`), `accept-short` subcommand, lgd farms an
  accepted skim iff its re-count equals the held count (tag `[SHORT-ACCEPTED: …]`), refresh → available_ok, freeze + both audits accept
  exactly these rows; future b12pfm shorts auto-accepted after 2 identical counts; b 0–12 shorts still `held` → stop. Independent review:
  1 blocker fixed (freeze `parse_record_file` regex anchored at `entries$`), guards moved into `short_accepted`, freeze audit keyed by DID.
- Watcher iter 18 (22:4x EST): all 32 farmed into `merging-record_remerged.txt`: 766 080 AOD events, 766 039 NTUP entries (41 PV-less);
  available_ok 463 → 495, held-short 0, warnings 0.

### 2026-12-12 catch-up status (watcher 80 iterations → TIMEOUT, restarted 120 × 30 min; proxy to 2026-12-15 16:09 EST)
- 260 re-merged datasets farmed (available_ok), 227 skims in flight (203 PanDA-`throttled` = per-user queue throttle after ~500
  submissions, not failures), 8 brokerage-stuck → inputs staged at BNL (holds.tsv) and re-skim automatic. 0 ENTRY-MISMATCH, 0 unknown
  overlaps. One new failure mode: JEDI `low_efficiency` exhaustion of light b > 12 fm skims (54069727) → autofix 10 files/job (3d3ac9f).
- PV-less (R8) FULL-STATISTICS rate so far, re-merged generation, AOD events vs NTUP entries (farmed + held): b 0–5 0/1 324 990,
  b 5–9 0/1 266 000, b 9–12 0/1 723 000, b > 12 18/1 287 000 = 1.4e-5 (13 held datasets, 1–4 events each, all `done` skims; skim_short.tsv).
- R8 decision (accept the skim PV requirement for MC → farm the held ip12+ with their deficit) → USER (asked 2026-12-09).

### 2026-12-07 status check: re-merged (ATLHI-668) production nearly complete for b 0–12; ip12+ 70 %
- 12 new re-merged clone tags since 11-29 (AMI: posZ + HITS `…e8613_s468x_s4688_s4688`): r18191 (72900), r18186 (72752), r18192–94
  (72838/47/48), r18195 (72866), r18196–98 (72869/86/87), r18199–r18201 (72889/97/98) → requests.tsv (REMERGED_OF). With r18187–89 every
  (z, b 0–12) has a re-merged tag. r18202 = re-merged ip12+ at z 61.6 (72899; HITS 860253 …s4687_s4688_s4688) NOT yet registered: 2 recon
  AODs closed (28k ev), merges open, nothing ready. ip12+ for the other 4 z re-runs under the OLD tags (pile 539xxx/5386xxx, REMERGED note).
- PRODUCTION-READY re-merged events (refresh 20:25 EST; nominal 506 000 per (z, b)): b 0–5 2 477 870 (97.9 %), b 5–9 2 475 600 (97.8 %)
  → b 0–9 4 953 470 = 97.9 %; b 9–12 2 039 990 (80.6 %; z 61.6 only 77 990 = 5/24 configs, z 18.9 444 000); b 0–12 6 993 460 = 92.1 %
  (old generation READY 7 477 890). Per (z, b): z −71.2 b0–5 457 900 (old 415 970: re-merged has chains the old never finished),
  b5–9 452 000; everything else ≥ 502 000 except the two above.
- ip12+ re-merged READY: 1 773 870 = 70.1 % of 2.53 M (z −71.2 504 000, −28.5 416 000, −4.8 367 000 + 4 running, 18.9 486 870, 61.6 0).
  Old-HITS regenerated ip12+ (53813xxx) superseded; its 4 merges are gone from rucio (NAME-MISMATCH/CHANGED, ignore).
- OUR SIDE lags (watcher down since 11-29 17:42, proxy expiry): re-merged b 0–12 farmed 144 000 only (r18187), 61 skims done unfarmed,
  ~270 READY unskimmed; ip12+ 23 skims done unfarmed, 62 unskimmed. Proxy renewed (valid to 2026-12-11 17:51 EST).

### 2026-11-25 05:05 watcher stop (PanDA 503) → transient-safe; production retries the memory-failed merges
- 304 farmed, 5 984 920 ev. Of the 55 skims of 11-24, ~30 were brokerage-stuck 12 h (input complete at ONE site only: TOKYO,
  IN2P3-CC, PIC …; none was caused by BAD_SITES) → inputs staged to BNL within ~30 min, 26 re-skimmed as v2.
- Stop cause: 2 re-skims hit "failed to upload sandbox" (PanDA 503, before any task exists) + one input rule STUCK
  NO_SOURCES (53181328, only copy at UAM). Fixed: sandbox-upload failures retried (3x, then next pass); STUCK hold waits 72 h.
- Production RETRIED the R7 merges: 53160646, 53183838, 53183958, 53183974, 53197807, 53197860, 53197915, 53197931 running;
  new merge tasks 53823815 (72889 pn pTH40_70), 53823761 (72897 pn pTH24_40). It also reopened skimmed partial merges
  53160711, 53160759, 53181140, 53198144 (farmed, earlier snapshot stays until the CHANGED re-skim swaps it), 53184286 (done
  again, 36000 ev → re-skim) and 53197997, 53198082 (skims unfinished → KILLED by the new autofix rule).

### 2026-11-24 re-entry after 6 days without watcher; BigPanDA replaced; skim-failure tally; ip12+ restarted
- Watcher died with its session 2026-11-18 13:32 (260 available_ok). Of the 29 skims then in flight: 27 `done` complete, 1
  `finished` 34/36 (53702481, merge 53181120: MPPMU 1150 looping jobs), 1 stuck `pending` 20/54 since 11-18 (53714485, merge
  53198256: brokerage; input complete only at LRZ-LMU). No orphan task, no CHANGED merge.
- All 401 skim tasks since 11-08: 341 done, 35 aborted (kills by us: staged inputs, ip12+, CHANGED), 13 finished
  (partial), 10 failed, 1 exhausted, 1 pending. Every bad one except the two above is SUPERSEDED by a complete re-skim or
  OBSOLETE. Failures are site-side only (no payload error): QMUL 1235 memory (6 tasks), INFN-CNAF 1235 (2), AGLT2 1104
  (2), MPPMU 1150 (3), RHUL_VP 1324/1151 stage-in (1); the rest = brokerage (input at one refusing site).
  → `BAD_SITES` excluded from every new submission and retry; b0-5: 1 file/job.
- 55 newly READY merges (1 240 940 ev) submitted (Nov2026.v1, skim 53816925 …); watcher AUTO_SUBMIT=1 restarted.
- Audit before submission: 344 valid READY merges, no shared pile/simul/AOD/EVNT key; EVNT overlaps = the 8 of R1 only.
  refresh now warns on READY merges sharing a pile/simul task or without event count. New independent
  `SkimCode/scripts/overlay_full_farm_audit.py`: 260 farmed merges, 5 096 940 ev, 1720 links, 0 problems.
- NTP input (`PythiaAlgCoreT` config-set mode) read-only check: chains exactly the datasets of `merging-record.txt` (part
  count and entries cross-checked, throws on any difference) → a rerun picks up the whole farm; nothing hard-coded.
  Config set `b0to12` does NOT include b12pfm (R6: user decision).

### 2026-11-15 status check; two brokerage-stuck skims → input staged at BNL
- Baseline (user "208") = 206 merges of 11-08 + 2 of 11-09: 56 obsolete 12+, 152 valid → 147 available_ok (2.961 M ev),
  5 not (148k ev). New since: 46 merges, 0.893 M ev (43 available_ok, 0.805 M) = +28.7 % on the valid baseline
  (b0–5 +17 %, b5–9 +11 %, b9–12 +60 %, mostly 72887). Total 190 available_ok (3.77 M ev).
- Stuck `pending` with "no candidates. brokerage failed" (autofix acts only on `exhausted`): skim v3 53653290 (merge
  53158430, 20/35 files; input complete only at DESY-HH_DATADISK) and v1 53550994 (merge 53158248, 14/16, since 11-08;
  complete only at INFN-T1). Both KILLED (partial, never farmed). Input rules (30 d, BNL-OSG2_LOCALGROUPDISK):
  **4b12cabaf2d24e109a0e2d12948c8f0c** (53158430), **d7fc09a688af45e1951bfd94385fce30** (53158248); both in `holds.tsv`.
  Old watcher (pid 2247801, iter 88/96) stopped; new harness-owned `AUTO_SUBMIT=1 overlay_full_watch.sh 30 96` exits
  ACTION when a hold rule is OK → `submit --resubmit <merge> --ver-tag <next>`, remove hold line.
- 21:16 EST: both input rules OK (35/35, 16/16) → re-skims **53663641** (53158430, Nov2026.v4) and **53663644**
  (53158248, Nov2026.v2); hold lines removed; watcher restarted (harness-owned, AUTO_SUBMIT=1).
- `autofix` extended (user-approved): brokerage-stuck skims auto-staged (`brokerage_stuck`, `stage_input`,
  `release_holds` in `overlay_full_bookkeeping.py`); the `exhausted`-after-brokerage case now stages too instead of
  an immediate full re-skim (which can hit the same wall); watcher with AUTO_SUBMIT=1 no longer exits on a hold rule
  OK. Tests: 7/7 constructed task states classified right; BNL-replica check true on the two staged inputs;
  release_holds dry-run: OK+aborted → re-skim, OK+running → wait, done-after-hold → release, unreadable rule →
  NEEDS-HUMAN. Real dry-run flagged 53622404 (merge 53160749, 0/35 files 3 d, input only at TRIUMF) and 53659223
  (merge 53184504, 16/18, only at IN2P3-CPPM). Watcher pass 22:58 EST: **53184504 staged** (rule
  ce56c404d2434cbc896bc1338dc0172c, skim killed, hold); 53622404 had moved to `scouting` at 22:22 → correctly left.
- 23:42 EST pass 2: hold path worked end-to-end — rule ce56c404… OK → re-skim **53664405** (53184504, Nov2026.v2), hold
  released; 53622404 back to `pending` → staged (rule **7d761f0cfd9b4072b2977ed553812392**, skim killed, hold). Watcher
  then stopped on a spurious NEEDS-HUMAN for 53184504: autofix used the skim_state read BEFORE release_holds
  resubmitted → fixed (re-read after release); dry-run clean; watcher restarted.
- 2026-11-16 10:47 EST (iter 19, 197 available_ok): watcher stopped on NEEDS-HUMAN "53158248 brokerage-stuck although the
  input is already complete at BNL" (re-skim 53663644, 12/16 files). JEDI log: BNL IS a candidate; the remaining jobs
  are SCORE_HIMEM (scouts measured ~2.6–2.8 GB RSS on these b0–5 events → JEDI minRAM 2700 MB) and BNL/SCORE_HIMEM is
  "capped with gshare+resource_type" (nQueue 5674 > 2×2235 running) = temporary problem, JEDI waits; 6 HIMEM jobs of
  this task did finish at BNL that day. Same for 53664678 (53160749 v3, 20/35). Also explains v1 53550994 (14/16 for a
  week at INFN-T1). → `stage_input`: input already complete at BNL → `WAIT` (no stop) until the skim is
  `BNL_WAIT_HOURS` = 72 h old, then NEEDS-HUMAN. Done meanwhile: 53158430 (v4 53663641) and 53184504 (v2 53664405)
  `done`; 53160749 hold released → re-skim **53664678** (v3). Watcher restarted.

### 2026-11-13 partial re-skim → never link partial skims; input staging to BNL
- v2 re-skim 53622847 of merge 53160711 (72850 pn pTH14_24, b0–5) ended `finished` with 10/35 files: 25 failed at
  UKI-LT2-RHUL_VP on STAGE-IN (pilot 1151 transfer timeout, 1324 service not available). The input's only complete
  replica is at UKI-LT2-QMUL_DATADISK (the site excluded after its 1235 memory failures) → remote reads from QMUL
  storage failed. `lgd` had linked the partial output (10000 of 35000 entries, MISMATCH record): links + record
  REMOVED by hand. `retryTask` accepted, then the task went `exhausted` ("failed/total HEP score rate 0.932 > 0.9.
  No further retries").
- Fix: input AOD (35 files, 168.3 GB) replicated to BNL-OSG2_LOCALGROUPDISK, rule **5c9d2ac4aa644ffe871fc0899d5d1f87**
  (30-day lifetime, self-cleaning); merge put on HOLD (`holds.tsv`). When the rule is OK the watcher exits ACTION →
  re-skim v3 (brokerage then has a BNL replica).
- Code: `lgd` NEVER links a partial skim (entries ≠ AOD events at skim time → links removed, no record,
  `PARTIAL-SKIM`); `autofix` (now run on every watcher pass) retries a `finished` skim with failed files via
  `Client.retryTask(newParams={'excludedSite': <failing sites>})`, ≤ 2 per task (`skim_retries.tsv`); `holds.tsv`
  merges are skipped by autofix and checked by the watcher.
- Status iter 36: 166 available_ok.
- 2026-11-13 15:14 EST: input rule 5c9d2ac4… OK (35/35 at BNL) → re-skim Nov2026.v3 **53644348** (excluded QMUL,
  RHUL_VP, AGLT2; 1 file/job; 4000 MB; params verified); hold removed. 168 available_ok.

### 2026-11-12 memory failure (1235); rule deletion confirmed; overlaps 16 → 10
- 53 "12+" LGD rules confirmed gone (0 left, 17:03 UTC).
- Skim 53586640 (72850 pn pTH14_24, merge 53160711, b0–5) `exhausted`: 10 jobs failed at UKI-LT2-QMUL with pilot
  1235 "Payload exceeded maximum allowed memory", then brokerage timeout. Full re-skim Nov2026.v2: 1 file/job,
  `--memory=4000`, excluded [UKI-LT2-QMUL, AGLT2] → **53622847** (params verified: ramCount 4000). `--extra` is now
  repeatable; `autofix` treats 1235 as site-side (+`--memory=4000`, 1 file/job, exclude site).
- autofix had already handled 53160749 (brokerage-exhausted → v2 53622404) on its own.
- Started-task EVNT overlaps 16 → 10: the 6 that vanished all involved 12+ simul tasks (72849, 72867, 72888)
  aborted by production. Of the 10 left, 2 involve obsolete 12+ requests, **8 are between valid requests** (R1).
  Watcher OVERLAP_BASELINE 16 → 10.
- Status iter 23: 155 available_ok, 27 skims in flight.

### 2026-11-11 ip12+ declared obsolete → removed (D7, R5)
- Watcher stopped; 12 "12+" skims killed; 53 LGD rules deleted; 435 farm links + 53 record lines removed (backups in
  `<NTUP_DIR>/obsolete_ip12p_records/`); `requests.tsv` notes → `OBSOLETE:…`; `overlay_full_bookkeeping.py`: stage
  `obsolete` (refresh), skipped by submit / --resubmit (refuses) / lgd / autofix. Verified: refresh → 167 obsolete
  rows, 141 available_ok, 0 b12pfm links/records; `submit --dry-run` proposes only 72887 b9–12 merge 53184202;
  `autofix --dry-run` nothing. No valid ip12+ dataset exists; regeneration pending.

### 2026-11-11 brokerage-exhausted skim
- Skim 53550909 (72837 pn pTH14_24, merge 53155692, "12+"/b=0) `exhausted`: 20/34 files done at IN2P3-CC, then
  "no candidates. brokerage failed … timeout while in pending since 2026/11/09 18:51" — 0 failed jobs. Input
  (201.9 GB, 34 files) fully replicated ONLY at IN2P3-CC_DATADISK (CPPM 6/34, CERN-PROD 9/34). `retryTask` refused
  ("not accepted if the task is in exhausted status and production role is missing") → FULL re-skim
  Nov2026.v2, 1 file/job, AGLT2 excluded → skim **53609304**. The partial v1 output (20000 ev) is never farmed.
  If brokerage fails again: replicate the input AOD to BNL (rucio rule) before the next attempt.
- `autofix` extended: latest skim `exhausted` with no failed jobs and a brokerage errordialog → full re-skim
  (counts toward MAX_FAILED_ATTEMPTS = 3).
- Status iter 15 (2026-11-11 14:23): 193 available_ok, 46 in flight.

### 2026-11-11 site-side failure #3 (looping jobs) → generalized autofix
- v2 re-skim of 53160610 (skim 53592860) failed: 8/8 files, all jobs at MPPMU, pilot 1150 "Looping job killed by
  pilot" (3 attempts); v1 of the same dataset had succeeded elsewhere → site problem. Resubmitted as Nov2026.v3,
  excludedSite [MPPMU, AGLT2] → skim **53601172** (params verified). Farm still holds the v1 7000-ev skim (no swap
  until a re-skim succeeds).
- `autofix` generalized: all failed jobs of the latest skim have pilot errors in SITE_ERRORS {1104, 1150} (exe 0)
  → next VER_TAG, excludedSite = all sites where earlier attempts failed that way (+AGLT2 and 1 file/job once a
  1104 was seen); ≥ 3 failed attempts or any other error → NEEDS-HUMAN. Detection checked on 53592860 (1150,
  MPPMU), 53550962 / 53551761 (1104, AGLT2).
- Status watch iter 22 (2026-11-11): 187 available_ok, 47 in flight; auto-submitted since 11-10: 53160759, 53184539
  and others (see skim_state).

### 2026-11-10 re-skim path working; third CHANGED merge (farmed one)
- 53160719 (now 24000 ev) and 53160726 (12000 ev) returned to `done` → auto re-skimmed in full as Nov2026.v2:
  skims 53583766, 53588273.
- 53160610 (72850 nn pTH40_70) had been skimmed + FARMED at 7000 ev (v1 53551474, available_ok), then production
  retried it → `done` with 8000 ev. Watch iter 13 stopped on a spurious ENTRY-MISMATCH (farm 7000 vs CURRENT AOD
  8000). Fix: the entry check compares with the AOD events AT SKIM TIME (skim_state); the retry is the CHANGED
  flag's job → v2 re-skim + lgd SWAP (first exercise of the swap). Status iter 13: 177 available_ok, 50 in flight.

### 2026-11-10 production retried two `finished` merges (CHANGED) → re-skim path
- Watch iter 41 (2026-11-10 09:07): 72850 merges **53160726** (7000 → 11000 ev) and **53160719** (20000 → 22000 ev),
  `finished` when skimmed, were retried by production and are `running` again (dataset open, growing). Their
  v1 skims 53551532 / 53551525 had never started (pending, no output, no farm) → KILLED (pandaclient killTask) so
  they cannot skim an arbitrary snapshot of a growing dataset.
- New handling (Physics Procedure §4): a CHANGED merge is re-skimmed IN FULL under the next VER_TAG once it is
  READY again (`submit` picks it up; watcher counts it as READY); `lgd` then SWAPS the farm — removes every
  `<base>.partNN.root` link and the record line of the superseded skim BEFORE linking the new one (old partial
  and new full NTUPs of one merge are never both in the farm); `refresh` ignores a record whose DID is not the
  latest skim's. The old LGD rule is kept (cleanup later). CHANGED no longer stops the watcher; failure handling
  (`bad`, `autofix`) skips CHANGED rows.
- Status at iter 41: 174 `available_ok` (3.13 M events), 46 skims in flight, 0 mismatches.

### 2026-11-09 second 1104 failure → autofix
- Skim **53550962** (72837 pp pTH40_70, merge 53155898, "12+"/b=0) failed the same way: 18/18 files, AGLT2, pilot
  1104. Resubmitted `--resubmit 53155898 --ver-tag Nov2026.v2 --nfiles-per-job 1 --extra=--excludedSite=AGLT2` →
  **53557686** (taskparams verified: excludedSite [AGLT2], nFilesPerJob 1).
- New `overlay_full_bookkeeping.py autofix`: a v1 skim whose failed jobs are ALL pilot 1104 → resubmit as v2,
  1 file/job, AGLT2 excluded; anything else → `NEEDS-HUMAN`, exit 1. Called by the watcher when AUTO_SUBMIT=1;
  a second failure of a v2 task always stops the watcher.

### 2026-11-09 new ready datasets, auto-submit
- Watcher exit "2 newly READY" (72866 b9–12: merge 53181081 nn pTH70_125, 53181257 pn pTH40_70) → skims 53556526,
  53556531. Status then: 132 `available_ok` (2.30 M events), 74 skims in flight. Watcher restarted with
  `AUTO_SUBMIT=1` (submits new READY datasets in the loop; exits only on failures/warnings/DONE/TIMEOUT).

### 2026-11-09 failed skim → resubmission
- Watch iter 6 (06:26): 131 `available_ok`, 75 in flight; skim **53551761** (72899 pn pTH40_70, merge 53198399,
  "12+"/b=0 config) `failed`: 12/12 files failed at AGLT2, pilot 1104 "User work directory too large" (b = 0 events:
  AOD 5.9 MB/ev, 2 files/job). Resubmitted with `submit --resubmit 53198399 --ver-tag Nov2026.v2 --nfiles-per-job 1`
  → skim **53556058** (skim_state keeps both lines; lgd/refresh use the last). If more "12+" or b0–5 skims hit 1104,
  same recipe.

### 2026-11-09 watcher
- Watch iter 1: 28 datasets farmed + `available_ok` (NTUP entries == AOD events). Iter 2 crashed on the /pnfs NFS
  entry-count hang (above) after 37 records, no MISMATCH; fixed (xrootd count, timeout → COUNT-RETRY next pass),
  watcher restarted.

### 2026-11-08 step 1–2
- `requests.tsv` (20 requests, all AMI-verified); `overlay_full_bookkeeping.py` refresh/submit;
  `grid_monitor.sh --mode overlay_full`. Refresh: READY 206 merge datasets / 3 979 400 events (the 203 of
  the 9 listed requests + 72865 ×2, 72898 ×1 per D3); exhausted 14 [136k ev], broken 9, failed 2,
  pending/registered 1141, aborted 121. EVNT check → R1.
- Pilot submit failed first on the outDS length (124 ≥ 120) → short outDS form; resubmitted: skim
  jediTaskID **53546967**.

### 2026-11-08 prerequisites
- BigPanDA access verified (above). Panda statuses of the 9 user-listed requests match the user's
  table. Readiness (merge tasks done+finished): 203 datasets, 3 935 400 events
  (72752 24/506k, 72832 23/494k, 72837 22/450k, 72838 24/506k, 72847 22/464k, 72848 23/470k,
  72850 17/279k, 72899 34/452k, 72900 14/314k).
- 72899 parallel chains are disjoint (simul 53198287 offset 288 / 53198914 offset 304 of EVNT
  tid45576752; 53198922 offset 0 of extension EVNT tid46578038); 72837's 53155450 uses offset 32 of
  the same EVNT.
- Storage: test NTUP 2.16 MB/event (b 0–5) → 3.9 M ready events ≈ 4–8.5 TB; GPFS data area
  (mmlsquota/2) used 1.16 TB of 1.61 TB quota (1.88 TB limit) → does NOT fit; BNL-OSG2_LOCALGROUPDISK
  47.3 TB free of 50 TB. → Decision needed (Implementation Plan step 3).

## Results & Observations

### R1 — EVNT reuse between configurations (production-side duplication; REPORT to user / production)
- First refresh (2026-11-08 21:29 EST): 1365 non-aborted, non-registered simul tasks over 57 EVNT datasets.
  **16 overlaps between STARTED simul tasks**, all in pTH70_125 pp (802780, EVNT tid45576794, 72 files ×
  5000 ev) and pn (802774, EVNT tid45576781, 48 files × 5000 ev): consecutive requests' file ranges share
  exactly ONE EVNT file, e.g. 72752 simul 53149332 [0,4) vs 72832 simul 53149729 [3,7). Verified at job
  level (`getFullJobStatus`): both tasks fully simulated `EVNT.45576794._000004` (skipEvents 0…4000) →
  5000 identical Pythia hard-scatter events in two configurations (different HIJING b / vertex).
  Pattern: task nFiles = 4 (pp) / 3 (pn), offset step 3 (pp) / 2–3 (pn) → 1 file shared per neighbour pair.
  Per affected chain up to 5000/20000 (pp) or 5000/15000 (pn) events are shared with a neighbour.
  The other 22 (beam, slice) EVNT datasets show NO overlap between started tasks.
- 1862 further overlaps involve not-yet-started placeholder chains (registered/pending/paused; e.g.
  72838's 72 placeholder chains repeat the offsets of its 24 done chains). Offsets of placeholders may be
  reassigned when they start; re-checked by every refresh (hard warning only once both have started).
- Update 2026-11-12: after the 12+ requests became obsolete (R5), 8 started-task overlaps remain between VALID
  requests (pp 802780: 72752/72832, 72850/72865, 72886/72887, 72889/72897; pn 802774: 72752/72832, 72838/72847,
  72865/72866, 72869/72886) — each one shared EVNT file (5000 hard-scatter events).
- Consequence: skimming is unaffected (each merge dataset is skimmed once). Combining configurations
  for statistics must know the shared events — analysis-side/user decision; the bookkeeping `evnt`
  column (`<EVNT tid>:<offset>+<nFiles>`) identifies them.

### R2 — skimmed NTUP size per event (2026-11-08, from the 28 finished skims, `rucio list-files` totals of `_EXT0`)

| b | datasets | events | NTUP MB/event | AOD MB/event (pp pTH8_14) | HIJING HITS MB/event (s4684) |
|---|---|---|---|---|---|
| 0–5 | 2 | 35 000 | 2.14 | 4.80–4.85 | 45.1 (ip0_5, 49k ev, 2.21 TB) |
| 5–9 | 5 | 58 000 | 1.15 | 3.03–3.11 | 23.5 (op5_9) |
| 9–12 | 18 | 305 000 | 0.38 | 1.62–1.67 | 8.8 (ip9_12) |
| 12+ | 3 | 50 000 | **2.68** | **5.93** | **53.6** (ip12p, 49k ev, 2.63 TB) |

NTUP entries in `_EXT0` == AOD events for all 28. Monotonic falloff 0–5 → 9–12 as expected; **12+ breaks it → R3**.

### R3 — the "b > 12 fm" HIJING sample 860253 (ip12p) has b = 0 fm in the generator output although its JO asks for b > 12 fm (`bmin 12`, no bmax BY INTENTION); CONFIRMED; REPORT
- Every size measure puts ip12p ABOVE the most central sample: HIJING HITS 53.6 MB/event vs 45.1 (b 0–5) and 8.8
  (b 9–12); overlay AOD 5.93 vs 4.85 / 1.65 MB/event; skimmed NTUP 2.68 vs 2.14 / 0.38 MB/event.
- Job options `/cvmfs/atlas.cern.ch/repo/sw/Generators/MCJobOptions/860xxx/860253/mc.Hijing_PbPb_UCC_Flow_JJFV6_ip12p.py`
  set only `"bmin 12"` (no `bmax`), while 860250/860252 set both (`bmin 0, bmax 5` / `bmin 9, bmax 12`). Hypothesis:
  with the Hijing_i default bmax (0?), b is sampled from [0, 12] fm (∝ b² between the limits) → a near-min-bias
  sample, not b > 12. NOT yet verified from the Hijing_i source.
- Generator level already: HIJING EVNT 1.93 MB/event (ip12p, `EVNT.47677975._000001`, 19.3 GB / 10k ev) vs 0.31
  (ip9_12, `EVNT.47677969._000001`, 3.1 GB / 10k ev).
- **CONFIRMED 2026-11-09** from the generator record: `CollectionTree` branch
  `HijingEventParams_Hijing_event_params.m_b`, first 2000 events read over xrootd
  (`root://lcg-se01.icepp.jp:1094//dpm/.../EVNT.47677975._000001.pool.root.1`): **ip12p b = 0.00 fm for every
  event** (mean 0.00, rms 0.00); control ip9_12 (`EVNT.47677969._000001`): b ∈ [9, 12] fm, mean 10.57, rms 0.87.
  ⇒ `bmin 12` without `bmax` generated HEAD-ON (b = 0) Pb+Pb collisions.
- Also in the evgen job log (evgen task 47677975, PanDA job 6904421252, `log.47677975._000001.job.log.tgz` →
  `log.generate`): the HIJING init commands are `efrm 5360, frame CMS, proj/targ A, iap/izp/iat/izt 208/82, bmin 12,
  ihpr2 4 0, ihpr2 12 2, ihpr2 21 1` (no bmax); per event `b = 0 fm`, HepMC HeavyIon `impact=0`, np=201 nt=205
  (≈ all 416 nucleons participate). The BigPanDA task page only shows `--jobConfig=860253`; the setting is visible
  via a job's log files (log.generate) or the JO on cvmfs/MCJobOptions.
- User 2026-11-09: `bmin 12` WITHOUT bmax is intended (b > 12 fm); b = 0 in the output is the real problem.
  Logs kept in `~/usatlasdata/pythia_fullsim_hijing_overlay_full_sample/diagnostics/hijing_evgen_logs/`:
  `860253_ip12p_tid47677975_job1/log.generate` (l.156 `bmin 12`; all 161 printed events `b = 0 fm`, l.285
  `HeavyIon: … np=201 nt=205 … impact=0`) and control `860252_ip9_12_tid47677969_job1/log.generate` (l.156-157
  `bmin 9`/`bmax 12`; 161 distinct b in [9.9, 11.3…] fm, `impact=11.3257`, np=46 nt=30).
- **FCal ΣE_T diagnosis** (`Analysis/plotting_codes/overlay_validation/plot_overlay_fcal_by_b.C`, NTUP `FCal_Et`
  over xrootd from the finished skims, b0–5 reference at z = −71.2 from the r17913 test sample) →
  `~/usatlasdata/dimuon_data/plots/hijing_overlay_full_sample_qa/fcal_et_by_impact_parameter.png`. Means [TeV]:
  b0–5 4.37 (test, z −71.2) / 4.31 (z −28.5) / 4.25 (z −4.8); b5–9 2.25 / 2.27; b9–12 0.69 / 0.72;
  **"b > 12" 5.42 (rms 0.25)** — ABOVE b0–5, narrow peak at the most-central end: consistent with b = 0, not
  peripheral (true b > 12 fm would sit below the b9–12 peak at ~0.7 TeV). The "12+" sample is the MOST central
  possible, not peripheral.
- Affects all five 12+ requests (72837, 72849, 72867, 72888, 72899). → Confirmed wrong/obsolete by the heavy-ion
  group 2026-11-11; removed (R5).

### R4 — storage estimate (task 4), from R2 sizes
- Ready now (3.98 M events): b0–5 1.10 M × 2.14 + b5–9 1.00 M × 1.15 + b9–12 0.98 M × 0.38 + "12+"(b=0)
  0.90 M × 2.68 MB ≈ 2.35 + 1.15 + 0.37 + 2.42 ≈ **6.3 TB**.
- Full production, ~10 M events ≈ 2.5 M per b token (5 requests × ~0.5 M): 5.4 + 2.9 + 0.95 + 6.7 ≈
  **16 TB** (the b = 0 "12+" sample is the largest single contributor; a regenerated true b > 12 sample would
  be ≲ 0.38 MB/event → ~1 TB, total ≈ 10 TB).
- GPFS data area: ~0.45 TB free (1.16/1.61 TB used, real) → cannot hold it. BNL-OSG2_LOCALGROUPDISK:
  47.3 TB free of 50 TB → fits (D4). Caveat: sizes measured on 28 datasets, slice mix not uniform.

### R5 — ip12+ datasets removed; no valid ip12+ dataset yet (2026-11-11)
- User 2026-11-11: the b = 0 "12+" datasets are confirmed within the heavy-ion group to be wrong and obsolete →
  remove from LGD, abort skims; ip12+ is being RE-GENERATED.
- Done 2026-11-11 ~03:20 UTC (watcher stopped first): 68 "12+" skim tasks on 65 merge datasets (BigPanDA lists the
  same 68): **12 killed** (pending/scouting/running: 53550861, 53550864, 53550867, 53550942, 53551748, 53551789,
  53551803, 53601220, 53607902, 53608492, 53609304, 53609411), 56 already terminal (53 done, 2 failed, 1 exhausted).
  **53 LGD rules deleted** (`rucio delete-rule`, all `…b12pfm…_EXT0` on BNL-OSG2_LOCALGROUPDISK = exactly the 53 in
  `lgd_rules.txt`; rucio applies the deletion as a 1 h expiry → rules gone after ~04:19 UTC, replicas then reaped).
  PanDA's own scratch/log rules on these datasets are left to expire. **435 symlinks + 53 `merging-record.txt`
  lines removed**; backups + the removed-link list in `<NTUP_DIR>/obsolete_ip12p_records/`. The grid `_EXT0`
  outputs on user scratch expire on their own.
- Bookkeeping: the five requests carry note `OBSOLETE:…` → 167 merge rows `obsolete` (1.10 M events); after removal
  141 `available_ok` (2.60 M ev), all from valid b intervals. **There is NO valid ip12+ dataset; none finished.**
- The skim_state lines of the killed/obsolete skims stay (history); the 53160610 etc. history is unaffected.

### R4 addendum (2026-11-11)
- Without the b = 0 sample the full-production estimate is ≈ 5.4 + 2.9 + 0.95 ≈ 9.3 TB for b 0–12, plus the
  regenerated true ip12+ (≲ 0.38 MB/event, likely less → ≲ 1 TB) ≈ **≲ 10 TB** on LGD.

### R6 — regenerated ip12+ (2026-11-24)
- HIJING 860253 ip12p regenerated under the SAME DSID and e8613: EVNT tids 53622452/458/464/471/477 (50k ev each, created
  2026-11-12, 0.045 MB/ev vs 1.93 for b = 0), merge HITS per vertex s4683–s4687 tids 53622469/456/462/475/481 (50k each,
  1.24–1.26 MB/ev vs 53.6). b verified (`HijingEventParams.m_b`, 2000 ev each): 53622452 [12.005, 25.1] mean 14.50;
  53622471 [12.002, 26.4] mean 14.51. The HITS containers `…ip12p.merge.HITS.e8613_s468x_s4688` hold ONLY the new datasets.
- 24 new pile tasks 53813025…53813126 (created 2026-11-24 14:45 UTC) in request 72837, tag r18092, input = the original
  72837 Pythia simul HITS + the container above, posZ −71.2. Not yet restarted: 72849, 72867, 72888, 72899 (their simul:
  72849 7 done/17 aborted, 72867 1/47, 72888 0/24, 72899 44 done).
- Trap: same request and tags as the b = 0 chains → a request-level OBSOLETE flag would silently drop them. Now: obsolete
  ⇔ OBSOLETE note AND pile tid < `FIRST_REGENERATED_PILE_TID` = 53813025 (`overlay_full_bookkeeping.py`).
- USER DECISION needed before analysis use: NTP config set `b0to12` (n_b = 3 uniform b weights, D1) must be redefined to
  include b12pfm; code comments/labels call `b12pfm` "b = 0" (`FullSimSampleType.h`, QA macros).
- With ip12+ valid, two more R1 one-file EVNT overlaps become valid-valid (pn 72832/72837, pp 72837/72838).

### R7 — production status and forecast inputs (2026-11-24 15:42 EST)
- One request = 506 000 ev (24 configs); b0–12 = 15 requests = 7.59 M; with ip12+ 20 requests = 10.12 M. READY 7 029 880 =
  92.6 % of b0–12 = 69.5 % of all. Not ready, b0–12: 10 merges whose simul+pile are done but the merge is
  `exhausted`/`broken` on memory (scout RSS 4.3 GB > 4 GB; needs a production-side retry; 355k ev, all b0–5 except
  72897 pn pTH24_40): 53160646, 53183838, 53183958, 53183974, 53197807, 53197860, 53197877, 53197915, 53197931, 53198054;
  7 chains of 72900 with simul `ready` 0 jobs since 10-21 (own evgen done 11-12…11-22; prio 220; 160k ev);
  ~45k ev lost in `finished` merges. ~870 not-started placeholder chains of 72838/72850/72869/72889 (simul `paused`)
  repeat existing EVNT offsets; not counted.

### R8 — one event lost in a regenerated ip12+ skim = the skim's primary-vertex requirement (2026-11-29)
- merge 53813069 (72837 np pTH40_70, regenerated b > 12 fm, z −71.2): 12 AOD files × 1000 = 12 000 events, skim (53869518, BNL, all
  12 inputs finished) → 11 999 entries; `lgd` refused it (PARTIAL-SKIM). Missing: eventNumber 81889 = AOD.53813069._000006 entry 882
  (event-number diff of NTUP vs AOD: every other event exactly once). Local rerun of the skim on that file (same run mode, local build):
  999 entries, 81889 absent → deterministic, skim code.
- Cause: `TrigRates::CleaningCuts` vertex block (`MaxZvtx = 250` set unconditionally, TrigRates_CA.py:309) applies to MC too: an event
  needs ≥ 2 entries in the vertex container (primary + dummy) and |z(vtx0)| < 250 mm. Event 81889's container holds ONLY the dummy (z =
  −71.2 = the pinned beam spot); the other 999 have 2. Not the trigger (StoreAllEvents = True for MC), not ZDC (StoreZdc = 0 for the
  overlay), not GRL/error-state (data only); there is NO muon-count requirement in the skim.
- Consequence: every MC event without a reconstructed primary vertex is dropped at the skim (all MC samples using this mode), i.e. the
  NTP denominators are conditional on a PV. The data skim applies the same cut. Until now no b 0–12 dataset lost an event (354 exact
  matches); the very peripheral b > 12 fm sample is where PV-less events appear. → USER decision (accept 11 999 / keep PV-less MC events).

### R8 addendum — the lost event has NO offline ID tracks; PV-less rate per b ~ 0 (subagent 2026-12-09; scratch merged, scripts /tmp/claude-101379/s/841851236455/scratchpad/r8/)
- Skim criterion (code): `TrigRates::CleaningCuts` TrigRates.cxx:461-481 (called :297, also for MC): fail if `PrimaryVertices.size() <= 1`
  (:469) or |z(vtx0)| > 250 mm (:479); vtx0 type NOT checked. MaxZvtx = 250 at :70 and TrigRates_CA.py:309.
- Event 81889 (merge 53813069 = OLD-HITS regenerated ip12+, AOD ._000006 entry 882; local copy survived in an earlier scratchpad): vertex
  container = the type-0 dummy only (= beamPos); **0 InDetTrackParticles**, 0 combined / GSF tracks; 2 muons, both stand-alone (MuidSA,
  VeryLoose, 7.70 / 17.92 GeV); truth: 296 stable charged, 49 with pT > 0.4, |η| < 2.5 (= neighbour 81893 which has a 26-track PV);
  FCal ΣE_T 16.1 GeV; all detector error states 0, Background flag 0x2 as the neighbour (HI MBTS-halo tracking veto not the cause).
  The TRIGGER in the same event found 19 FS tracks + a 10-track vertex at z = −71.20 and combined muons 17.75 / 7.72 GeV → Si data present,
  the OFFLINE Si track finding returned nothing (TrackParticleCnvAlg.cxx:174-180 would still write tracks w.r.t. the dummy). Root cause
  UNRESOLVED (inference: spurious HI SiZvertexMaker z restricting seeds, or old-HITS input). The SAME Pythia event in the re-merged chain
  (53867052 _000064 entry 35, other HIJING event): PV with 47 tracks, 2 combined Tight muons. → a reconstruction failure, not a
  physically vertex-less peripheral event.
- d0/z0 (Q2): HI reco `Tracking.perigeeExpression = "Vertex"` (TrkConfigFlags.py:129-132): measured ID track reference point = vtx0, i.e.
  d0 is w.r.t. the PV in the overlay (DimuonDataAlgCoreT.c:692-695 comment "beamline" is inaccurate for HI-reco samples; offset ~0.02–0.03
  mm vs the 2 mm cut; pp reco uses BeamLine; Pb+Pb data AODs not checked). With no PV, parameters would be w.r.t. the dummy = beam spot.
  Skim stores d0 = idTrk->d0(), z0 = idTrk->z0() + vz − z(vtx0) (TrigRates.cxx:1388-1390); PV-less events never reach ProcessMuons.
  NTP cuts |d0| < 2 mm, |z0 sinθ| < 2 mm (ParamsSet.h:803-804; DimuonDataAlgCoreT.c:447, :692-701; PythiaFullSimExtras.c:273-286, PV form
  for the overlay); no other PV cut. Stand-alone muons without ID track fail the combined requirement (DimuonDataAlgCoreT.c:434) anyway →
  dropping such an event removes a truth pair whose reco would fail (bias on ε_reco ~ +1/N, inference).
- Direct AOD scan, RE-MERGED generation, all 5 z, 100 ev/file (skim criterion; also "no type-1 vertex"): b 0–5 0/6000 (95 % UL 5.0e-4,
  min PV ntrk 2038); b 5–9 0/5400 (5.5e-4, 471); b 9–12 0/5300 (5.7e-4, 68); b > 12 0/19000 (1.6e-4; PV found down to 4 tracks). Old
  generation: 1/12000 (R8) + 0 in 7.4 M b 0–12 events (354 exact skim matches). File list scratchpad/r8/scanned_files.txt.
- Full-statistics per-b rate: from `skim_short.tsv` (lgd holds every short `done` skim) once the catch-up is done.

### R9 — RE-MERGED overlay production (ATLHI-668, "clone rX with remerged overlay files"; 2026-11-29)
- Production re-runs the overlay with re-merged HIJING HITS `...merge.HITS.e8613_s468x_s4688_s4688` (all 4 b × 5 z exist) on the SAME
  Pythia simul tasks (= same Pythia events as the old chains) → the re-merged chains REPLACE the old ones (user 2026-11-29: "always replace
  old: the reconstruction step is rerun to fix the lacking HIJING events input"; switch when ~1 M re-merged events are available; no
  missing / duplicated events).
- New r-tags so far (AMI verified: same posZ / b interval, only the HITS differ): r18187 = clone r18091 (72832, b 9–12, z −71.2),
  r18188 = clone r18097 (72850, b 0–5, z −4.8), r18189 = clone r18103 (72865, b 5–9, z −4.8). ALSO under the OLD tag r18092 (72837 ip12+):
  piles 53867xxx (2026-11-27) read the re-merged ip12p HITS → three generations in one request/tag (obsolete b = 0; regenerated on old
  HITS 53813xxx; regenerated on re-merged HITS 53867xxx).
- Bookkeeping (overlay_full_bookkeeping.py): the GENERATION of every chain = the HIJING HITS its pile task read (getTaskParamsMap,
  cached), never the tag; re-merged rows note `REMERGED(...)`; re-merged farm records go to `merging-record_remerged.txt` (the live record
  and the NTP never see both generations); duplicate checks per generation; pairing re-merged ↔ old by the shared simul task (old twins
  exclude obsolete rows); summary block "RE-MERGED" with farmed events vs old twin events and count differences. Requests rows added for
  r18187/r18188/r18189 (note REMERGED_OF:...). Watcher stopped 2026-11-28 01:00 on the r18187 TAG-MISMATCH; restarted only after a
  dry refresh shows no cross-generation duplicate.
- Status at registration: 64 re-merged datasets READY (1.28 M events; r18187 450k, r18188 436k, r18189 397k) + re-merged ip12+.
- SWITCH (later, user go): frozen record = per simul task the re-merged dataset where farmed, else the old one; audit: one dataset per
  simul task, event coverage per pair reported.

## Remaining Work

- Regenerated ip12+: auto-skimmed as they finish (R6); verify 72849/72867/72888/72899 restarts; NTP config set = user decision.
- Valid b intervals: keep refresh/lgd/auto-submit running until all READY datasets are `available_ok`.
- Later cleanup (ask user): LGD replicas of superseded re-skimmed versions (CHANGED swaps).


## Latest Stage
2026-12-15 10:30 EST: SWITCH DONE (Progress Log 2026-12-15): frozen re-merged record merging-record_frozen_20261215.txt, audit PROBLEMS 0.
Watcher stopped (DONE). NEXT = user decision: repoint the NTP / overlay analysis to it (rerun chain). Production leftovers: 1 exhausted
re-merged merge (old twin used), 864 never-started placeholder chains.

2026-12-14 PLAN (USER 2026-12-14, resolves R8: "PV-less rate ~1e-5 for b > 12 fm, zero elsewhere → no measurable impact, keep the
current skim code; release the ip12+ datasets from holding"): `overlay_full_bookkeeping.py` skim_short state `accepted` (b12pfm only):
`accept-short` converts the 32 held b12pfm skims; lgd farms an accepted skim iff its re-count equals the twice-counted entries, record
tag `[SHORT-ACCEPTED: AOD N, k PV-less …]` (no 'MISMATCH'/' entries' → NTP parser unaffected); future b12pfm shorts auto-accepted
after the 2nd identical count; b 0–12 shorts still `held` (unexpected → stop). refresh/freeze/farm-audit/freeze-audit accept exactly
these rows. Tested with mocks; independent review; install between watcher passes; verify farming on the next pass.

2026-12-09 PLAN (user 2026-12-09: "register r18202, restart the auto-skim watcher, catch up the skims, switch from old to re-merged;
no missed or duplicated events; be very careful with bookkeeping"; + R8 questions → subagent scratch `_sub_r8_pvless_1.md`):
 1. requests.tsv: 72899 r18202 (re-merged ip12+, z 61.6; AMI-verified 2026-12-07).
 2. overlay_full_bookkeeping.py: (a) stage `superseded` = old-generation chain (incl. old-HITS regenerated ip12+ 53813xxx) whose
    Pythia simul task has a READY re-merged chain → no skim / re-skim / lgd, no NAME-MISMATCH/CHANGED warnings (production deletes
    those AODs; the 4 warnings of 12-07); (b) lgd: a `done` skim (all files processed) with fewer entries than AOD events = events
    dropped by the skim's PV cut (R8) → `skim_short.tsv` + stage `held:skim_short`, never farmed until the user decides R8
    (gives the exact per-b PV-less fraction); n > AOD → ENTRY-MISMATCH (stop). watch.sh OVERLAP_BASELINE 10 → 16 (the 6 new = the
    restarted ip12+ simul tasks, R1 pattern).
 3. refresh (no warnings) → watcher AUTO_SUBMIT=1 (harness-owned) until DONE.
 2b. (independent review 2026-12-09, CHANGES REQUIRED → applied) hold only after 2 identical counts and deficit ≤ 5 % (else
    ENTRY-MISMATCH); count_entries retries on ROOT errors; a b 0–12 hold stops the watcher; held count in summary/watch line; overlaps
    checked against the VERBATIM list `known_overlaps.txt` (16) instead of a count; freeze ERRORS (not notes) on READY-but-unfarmed,
    on re-merged < old twin (farmed entries; `--deficit accept|keep-old` = USER), on CHANGED / AOD≠farmed, on any non-known refresh
    warning, on record mtime change; audit D fails on unresolvable chains and on READY re-merged simul tasks missing (unless held);
    resubmit/release_holds refuse superseded.
    USER 2026-12-09: (i) the 8 partial re-merged chains (53867552, 53927337, 53927604, 53927608, 53927720, 53927814, 53928002, 53928006;
    430 ev fewer than their old twins) → RE-MERGED, loss accepted (`freeze --deficit accept`); (ii) NTP ip12+ guard
    OverlayPbPb24FirstValidIp12pTid 53813025 → 53867003 (lowest re-merged ip12+ merge; old-HITS 53813027–53813069 and b = 0 ≤ 53440925
    now refused) — /review-analysis-code APPROVED (iter 2); NTP .so must be rebuilt before the next NTP run.
 4. SWITCH = `freeze`: merging-record_frozen_<date>.txt, per Pythia simul task exactly ONE dataset: the re-merged one if farmed,
    else the old one (R9 rule); old-HITS ip12+ never; per-simul coverage report; independent audit (separate script, PanDA parent
    chain + HIJING HITS + rucio) + independent review. NTP/analysis inputs NOT repointed (user decision, blast radius).

2026-12-07 20:45 EST: status check done (Progress Log 2026-12-07). Re-merged b 0–9 97.9 % / b 9–12 80.6 % / ip12+ 70.1 % production-ready;
skims lag (watcher down since 11-29). NEXT (user go): register r18202, restart `AUTO_SUBMIT=1 overlay_full_watch.sh`, then the SWITCH
(R9). OPEN for the user: R8.

2026-11-29 17:48 EST: grid proxy EXPIRED (17:42) → watcher stopped (PanDA SSL errors), nothing broken. State at iter 9: old generation
362 available_ok; RE-MERGED: 89 skims submitted (70 pending, 9 ready, 3 scouting, 2 running, 2 done), 5 farmed into
merging-record_remerged.txt (117 000 events, each equal to its old twin). NEXT (after the user renews the proxy): restart
`AUTO_SUBMIT=1 overlay_full_watch.sh 30 <n>`; when the re-merged b 0–12 farm reaches ~1 M events → ask the user for the switch. OPEN for the
user: R8 (PV requirement in the MC skim).

2026-11-25 05:15 EST: watcher restarted (harness-owned, AUTO_SUBMIT=1). Proxy ends 2026-11-28 15:05 EST. When it exits: rerun
`overlay_full_farm_audit.py` (it will flag farmed merges reopened by production until re-skimmed), log, commit. Cleanup later (ask
user): LGD rules of superseded partial/CHANGED skims (80cc119a… = 53181120 v2, …).
