# HIJING overlay Pb+Pb-2024 FULL sample: skim, download, bookkeeping

## Objective

Skim, download, bookkeep and sanity-check the Pb+Pb-2024-conditions Pythia8 HardQCD DiMu fullsim
HIJING-overlay FULL production (e8599 nPDF evgen, 4 isospins, 6 pT-hat slices, 5 vertex-z points ×
4 impact-parameter intervals = 20 production requests, 480 configurations). Every finished output
dataset must be skimmed exactly once; none missed, none duplicated; aborted/broken ones never. The
production is still running → this doc is re-entered periodically ("check latest status & skim
newly finished slices") — see §Runbook. Out of scope: running the overlay analysis (NTP/RDF) or
modifying analysis code (another agent's job).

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
   `aborted` (obsolete placeholders — e.g. 72838's 24 s4684 chains, 72850's 25).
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

| request | r-tag | s-tag | vtx z [mm] | b [fm] | HIJING HITS | cfg tag |
|---|---|---|---|---|---|---|
| 72900 | r17913 | s4684 | −71.2 | 0–5 | 860250 ip0_5 | vtxz-71_2mm_b0_5fm |
| 72752 | r18090 | s4684 | −71.2 | 5–9 | 860251 op5_9 | vtxz-71_2mm_b5_9fm |
| 72832 | r18091 | s4684 | −71.2 | 9–12 | 860252 ip9_12 | vtxz-71_2mm_b9_12fm |
| 72837 | r18092 | s4684 | −71.2 | 12+ | 860253 ip12p | vtxz-71_2mm_b12pfm |
| 72838 | r18093 | s4685 | −28.5 | 0–5 | 860250 | vtxz-28_5mm_b0_5fm |
| 72847 | r18094 | s4685 | −28.5 | 5–9 | 860251 | vtxz-28_5mm_b5_9fm |
| 72848 | r18095 | s4685 | −28.5 | 9–12 | 860252 | vtxz-28_5mm_b9_12fm |
| 72849 | r18096 | s4685 | −28.5 | 12+ | 860253 | vtxz-28_5mm_b12pfm |
| 72850 | r18097 | s4683 | −4.8 | 0–5 | 860250 | vtxz-4_8mm_b0_5fm |
| 72865 | r18103 | s4683 | −4.8 | 5–9 | 860251 | vtxz-4_8mm_b5_9fm |
| 72866 | r18104 | s4683 | −4.8 | 9–12 | 860252 | vtxz-4_8mm_b9_12fm |
| 72867 | r18105 | s4683 | −4.8 | 12+ | 860253 | vtxz-4_8mm_b12pfm |
| 72869 | r18106 | s4686 | 18.9 | 0–5 | 860250 | vtxz18_9mm_b0_5fm |
| 72886 | r18107 | s4686 | 18.9 | 5–9 | 860251 | vtxz18_9mm_b5_9fm |
| 72887 | r18108 | s4686 | 18.9 | 9–12 | 860252 | vtxz18_9mm_b9_12fm |
| 72888 | r18109 | s4686 | 18.9 | 12+ | 860253 | vtxz18_9mm_b12pfm |
| 72889 | r18110 | s4687 | 61.6 | 0–5 | 860250 | vtxz61_6mm_b0_5fm |
| 72897 | r18111 | s4687 | 61.6 | 5–9 | 860251 | vtxz61_6mm_b5_9fm |
| 72898 | r18112 | s4687 | 61.6 | 9–12 | 860252 | vtxz61_6mm_b9_12fm |
| 72899 | r18113 | s4687 | 61.6 | 12+ | 860253 | vtxz61_6mm_b12pfm |

All 20 rows verified 2026-11-08 (`ami command AMIGetAMITagInfo -amiTag=<r>`: description, `posZ`,
HIJING HITS name). Release/preInclude/steering/preExec identical to r17913 for all.
Human-readable request pages (CERN SSO, not reachable from SDCC):
`https://prodtask-dev.cern.ch/prodtask/inputlist_with_request/<request>/`.
cfg tag = `vtxz<z>mm_b<lo>_<hi>fm` per `FullSimSampleType.h` / `grid_sub_*.sh` `_cfg_tag` (z '.'→'_',
sign kept; the open interval uses its HITS token `12p`). r17913 is ALSO the r-tag of the TEST sample
(e8613_e8586 evgen) — the full sample is e8599, distinguished by the e-tag and its own directory.

### BigPanDA / PanDA access (no auth for BigPanDA, plain curl from SDCC)

**Rate limit:** BigPanDA answers HTTP 429 to bursts (8 parallel or even 1/s serial single-task
queries over a few hundred tasks). Use it only for the 20 per-request listings; fetch task
PARAMETERS through the PanDA server instead (proxy needed, `lsetup panda`, ~0.4 s/task, no limit):
`python3 -c "from pandaclient import Client; print(Client.getTaskParamsMap(53149332))"`; per-job input
files: `Client.getFullJobStatus([pandaids])` → `spec.Files` (used for the duplication check below).
Simul task params are cached forever in `<NTUP_DIR>/bookkeeping_cache/tasks/` (fixed at definition).

```bash
# all tasks of one production request (MUST pass days=…, else empty list; it also returns unrelated
# user tasks with a colliding reqid -> filter taskname 'mc23_5p36TeV.' + 'hQCD_DiMu')
curl -s "https://bigpanda.cern.ch/tasks/?reqid=72752&days=365&json"
# one task, incl. taskparams (EVNT offset/nFiles in jobParameters) and its datasets
curl -s "https://bigpanda.cern.ch/task/53155428/?json"
```
Per task: `jeditaskid, status, processingtype (simul|pile|merge|evgen), parent_tid, taskname,
neventsTot, neventsUsedTot, nfiles, nfilesfinished, nfilesfailed`. Chain = merge → parent pile →
parent simul.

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
5. Unattended: `[AUTO_SUBMIT=1] bash ../scripts/overlay_full_watch.sh [POLL_MIN] [MAX_ITER]` (harness background or
   tmux) loops refresh + lgd and exits with ONE line: `DONE` / `ACTION: …` (failed skim, mismatch,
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
- D6 (user 2026-11-09): the "12+" skims (b = 0 fm in truth, R3) are KEPT — skimmed, replicated to LGD, file
  names unchanged (`b12pfm`, matching the production), flagged `BAD_CONFIG` via the `note` column of
  `requests.tsv` → every bookkeeping row + summary line. Use decided later (e.g. extra central statistics).
- D3: include ready datasets of ALL 20 requests (not only the 9 in the user's 2026-11-08 table): the
  goal is "skim everything finished"; on 2026-11-08 72865 (2) and 72898 (1) had done merges.

## Implementation Plan

1. [x] bookkeeping/refresh script + requests.tsv; first refresh (all 20 requests).
2. [~] submit script; pilot = 1 task (53546967), check its scout jobs; then all ready.
3. [x] storage → LGD + symlink farm (D4); size estimate per b (R2, R4).
4. [ ] LGD rules + farm + entry check for all skimmed; bookkeeping updated; storage estimate (task 4).

## Progress Log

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
- Affects all five 12+ requests (72837, 72849, 72867, 72888, 72899). Skims proceed (each dataset is skimmed as
  produced); whether b12+ is usable is a user/production decision.

### R4 — storage estimate (task 4), from R2 sizes
- Ready now (3.98 M events): b0–5 1.10 M × 2.14 + b5–9 1.00 M × 1.15 + b9–12 0.98 M × 0.38 + "12+"(b=0)
  0.90 M × 2.68 MB ≈ 2.35 + 1.15 + 0.37 + 2.42 ≈ **6.3 TB**.
- Full production, ~10 M events ≈ 2.5 M per b token (5 requests × ~0.5 M): 5.4 + 2.9 + 0.95 + 6.7 ≈
  **16 TB** (the b = 0 "12+" sample is the largest single contributor; a regenerated true b > 12 sample would
  be ≲ 0.38 MB/event → ~1 TB, total ≈ 10 TB).
- GPFS data area: ~0.45 TB free (1.16/1.61 TB used, real) → cannot hold it. BNL-OSG2_LOCALGROUPDISK:
  47.3 TB free of 50 TB → fits (D4). Caveat: sizes measured on 28 datasets, slice mix not uniform.

## Remaining Work

## Latest Stage

2026-11-08 ~22:00 EST: pilot skim 53546967 (merge 53146749, 72752 nn pTH14_24) submitted; waiting for
its scouts, then `submit` for the remaining 205 READY merge datasets. Pilot scouts OK (running) → bulk
`submit` of the remaining 205 running in the background (~1–2 min per pathena call). Storage = LGD (D4).
All 206 skim tasks submitted (2026-11-08 23:45 EST), refresh: 28 done, no ORPHAN/NAME/CHANGED
warnings; 28 LGD rules created. R3 confirmed (b = 0), D6 keep+flag. `overlay_full_watch.sh 30 96`
running (harness background) → act on its exit line; then: all 206 `available_ok`, commit bookkeeping,
next production round via the Runbook.
