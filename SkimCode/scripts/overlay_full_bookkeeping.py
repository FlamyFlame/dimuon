#!/usr/bin/env python3
"""Bookkeeping + skim submission for the Pb+Pb-2024 HIJING-overlay FULL production.

Tracking doc: Analysis/docs/tracking/hijing_overlay_pbpb24_full_sample_skim.md (Runbook there).

  refresh             PanDA server + rucio -> simul/pile/merge chains for every request in requests.tsv,
                      readiness per merge task, EVNT offset-overlap check, rucio name check,
                      skim-task + download state -> bookkeeping.tsv, summary.txt
  lgd                 for every finished skim: rucio rule -> BNL-OSG2_LOCALGROUPDISK, when OK
                      symlink farm <ntup base>.partNN.root in NTUP_DIR, entries through the
                      farm vs AOD events -> merging-record.txt (run `refresh` first)
  submit [--dry-run] [--limit N] [--merge TID ...]
                      pathena-skim every READY merge dataset not yet in skim_state.tsv
                      (run from SkimCode/run_pythia_fullsim_HIJING_overlay after
                       `source ../setup_25.sh; lsetup panda rucio`)

Bookkeeping unit = merge task (jeditaskid).  READY <=> merge status in {done, finished}
(user decision 2026-11-08).  Never: exhausted (dataset still open), broken/failed, pending/
registered/running, aborted.
"""
import argparse, collections, concurrent.futures, datetime, glob, json, os, re, subprocess, sys, time

HERE = os.path.dirname(os.path.abspath(__file__))
BK_DIR = os.path.join(HERE, '..', 'run_pythia_fullsim_HIJING_overlay', 'pbpb24_full_sample')
REQ_FILE = os.path.join(BK_DIR, 'requests.tsv')
SKIM_STATE = os.path.join(BK_DIR, 'skim_state.tsv')
BK_FILE = os.path.join(BK_DIR, 'bookkeeping.tsv')
SUMMARY = os.path.join(BK_DIR, 'summary.txt')
NTUP_DIR = os.environ.get('OVERLAY_FULL_NTUP_DIR',
                          '/usatlas/u/yuhanguo/usatlasdata/pythia_fullsim_hijing_overlay_full_sample')
CACHE = os.path.join(NTUP_DIR, 'bookkeeping_cache')
RECORD = os.path.join(NTUP_DIR, 'merging-record.txt')
# RE-MERGED production (ATLHI-668, user 2026-11-29): the overlay re-run on re-merged HIJING HITS with the SAME Pythia simul tasks
# ("clone rXXXXX with remerged overlay files") REPLACES the old datasets. Its farm records go to a SEPARATE file so no reader of the
# live record (the NTP) ever sees old + re-merged of one Pythia simul task together; the switch builds a frozen record (later).
RECORD_REMERGED = os.path.join(NTUP_DIR, 'merging-record_remerged.txt')
# A `done` skim (every input file processed) whose NTUP holds FEWER entries than the AOD: events dropped inside the skim (R8: the
# PV requirement of TrigRates CleaningCuts, seen in b > 12 fm) -- or output lost in the merge step (JEDI --mergeOutput orphans).
# Never farmed while `held`: one line per skim task until the cause is classified and the user decides (doc R8).
SKIM_SHORT = os.path.join(BK_DIR, 'skim_short.tsv')     # merge_tid, skim_tid, outDS_EXT0, ntup entries, AOD events, date, state
# state: `candidate` (first count) -> `held` only after a SECOND identical count on a later pass (a transient xrootd failure
# undercounts once, review 2026-12-09); a deficit above SHORT_MAX_FRAC (whole job outputs: merge orphans) is never held -> ACTION.
SHORT_MAX_FRAC = 0.05
# USER 2026-12-14 (doc R8): b > 12 fm (`_b12pfm`) short skims are ACCEPTED -- the PV-less rate is ~1e-5 there (0 in b 0-12), no
# measurable impact, the current skim code stands. Second identical count -> state `accepted` -> farmed with the NTUP entry count
# (record tag SHORT-ACCEPTED). b 0-12 short skims stay `held` (unexpected -> stop). `accept-short` converts existing b12pfm holds.


def short_accepted(short, skim_tid, n):
    """True iff skim_tid is an ACCEPTED b > 12 fm short skim whose recorded (twice-counted) entries equal n (< AOD)."""
    c = short.get(skim_tid)
    return bool(c) and c['state'] == 'accepted' and '_b12pfm' in c['did'] and c['entries'] == n < c['aod']
# EVNT overlaps between started simul tasks that are KNOWN and accepted (doc R1: one shared EVNT file between neighbouring requests,
# pTH70_125 pp/pn; duplicates removed in the NTP by FindPythiaDuplicates). Any OVERLAP warning line not listed here -> ACTION.
KNOWN_OVERLAPS = os.path.join(BK_DIR, 'known_overlaps.txt')


def is_remerged(row_or_rq):
    # a request ROW is registered as re-merged by its note; a bookkeeping ROW (merge chain) is classified by the HIJING HITS its
    # pile task READ (refresh): production also re-ran chains under an OLD r-tag (72837 r18092 ip12+, piles 53867xxx, 2026-11-27)
    return 'REMERGED' in row_or_rq['note']


def pile_hijing_hits(tid):
    """HIJING HITS input (cavern/pile-up container) of a pile task; task params are fixed at definition -> cached."""
    f = os.path.join(CACHE, 'pile_hits', f'{tid}.txt')
    if os.path.exists(f):
        return open(f).read().strip()
    from pandaclient import Client
    st, tp = Client.getTaskParamsMap(int(tid))
    if st != 0 or not isinstance(tp, dict):
        raise RuntimeError(f'getTaskParamsMap {tid}: status {st}')
    hits = [j.get('dataset', '') for j in tp.get('jobParameters', []) if 'Hijing' in (j.get('dataset') or '')]
    if len(hits) != 1:
        raise RuntimeError(f'pile task {tid}: expected ONE HIJING input, got {hits}')
    os.makedirs(os.path.dirname(f), exist_ok=True)
    open(f, 'w').write(hits[0])
    return hits[0]


def hits_remerged(hits):
    # re-merged HIJING HITS (ATLHI-668) carry a second merge tag: ...merge.HITS.e8613_s468x_s4688_s4688
    return bool(re.search(r'\.merge\.HITS\.e\d+_s\d+_s4688_s4688', hits))


def record_of(row):
    return RECORD_REMERGED if is_remerged(row) else RECORD

READY = {'done', 'finished'}
# Regenerated ip12+ (2026-11-24, doc R6): production re-runs the overlay INSIDE the old 12+ requests, same s/r tags, same
# Pythia HITS, new pile tasks on the regenerated HIJING HITS 860253 (b in [12, 26] fm, verified). The OBSOLETE note of a
# request therefore applies only to chains whose PILE task is older than the first regenerated one.
FIRST_REGENERATED_PILE_TID = 53813025
COND_YEAR = 24
VER_TAG = 'Nov2026.v1'
SKIM_STATE_COLS = ['merge_tid', 'skim_tid', 'ver_tag', 'submit_date', 'merge_in_nfiles', 'aod_events',
                   'aod_dataset', 'outDS']


# ---- task information: PanDA server (pandaclient, grid proxy) + rucio. BigPanDA (bigpanda.cern.ch) was used until
# 2026-11-18 and now answers 401 "No token provided". The PanDA server cannot list tasks by reqid, so the task set of a
# request = the cached listing (req_<req>.json) + every task whose output dataset is registered in rucio (recon.AOD /
# merge.AOD of the request's tags) + all their parents. A chain with no output dataset yet is seen once it
# registers one -- always before it can be skimmed.
def panda_task(tid, tries=5):
    from pandaclient import Client
    for i in range(tries):
        try:
            st, out = Client.get_task_details_json(int(tid))
            if st == 0 and out[0] and isinstance(out[1], dict):
                d = out[1]
                return dict(jeditaskid=int(d['jediTaskID']), status=d['status'], processingtype=d['processingType'],
                            parent_tid=d.get('parent_tid'), taskname=d['taskName'].rstrip('/'), reqid=d.get('reqID'),
                            nfiles=d.get('nFiles'), nfilesfinished=d.get('nFilesFinished'),
                            nfilesfailed=d.get('nFilesFailed'), errordialog=d.get('errorDialog'),
                            creationdate=str(d['creationDate']), modificationtime=str(d['modificationTime']),
                            dsinfo=dict(nfilesfailed=d.get('nFilesFailed')))
            err = out
        except Exception as e:
            err = e
        time.sleep(10 * (i + 1))
    raise RuntimeError(f'PanDA task query failed: {tid}: {err}')


def panda_tasks(tids):
    with concurrent.futures.ThreadPoolExecutor(8) as ex:
        return {t['jeditaskid']: t for t in ex.map(panda_task, sorted(set(int(t) for t in tids)))}


def failed_jobs(tid):
    """Failed jobs of a task, with the BigPanDA key names the callers use."""
    from pandaclient import Client
    st, out = Client.get_job_descriptions(int(tid), True)
    if st != 0 or out is None:
        raise RuntimeError(f'get_job_descriptions {tid}: {st} {str(out)[:200]}')
    return [dict(computingsite=j.get('computingSite'), piloterrorcode=j.get('pilotErrorCode'),
                 exeerrorcode=j.get('exeErrorCode'), jobstatus=j.get('jobStatus'))
            for j in out if j.get('jobStatus') == 'failed']


def own_skim_tasks():
    from pandaclient import Client
    n = 10000
    st, out = Client.get_tasks_detailed_info_since(since='2026-11-07 00:00:00', n_tasks=n)
    if st != 0 or not isinstance(out, list) or len(out) >= n:
        raise RuntimeError(f'own task listing failed/truncated: {st} {len(out) if isinstance(out, list) else out}')
    return [t for t in out if f'NTUP.OvlPbPb{COND_YEAR}.' in t['taskName']]


def rucio_outputs():
    """{dataset name: events} of every e8599 HardQCD-DiMu recon.AOD / merge.AOD dataset in rucio."""
    from rucio.client import Client as RC
    c, names = RC(), []
    for d in range(802758, 802782):
        for step in ('recon.AOD', 'merge.AOD'):
            names += [x for x in c.list_dids('mc23_5p36TeV', {'name': f'mc23_5p36TeV.{d}.*.{step}.e8599_s*_tid*'},
                                             did_type='dataset')]
    ev = {n: None for n in names}
    merged = [n for n in names if '.merge.AOD.' in n]
    for i in range(0, len(merged), 200):
        for m in c.get_metadata_bulk([{'scope': 'mc23_5p36TeV', 'name': n} for n in merged[i:i + 200]]):
            ev[m['name']] = m['events']
    return ev


def request_tasks(rq, outputs):
    """All known tasks of a production request (BigPanDA key names), current status from the PanDA server."""
    f = os.path.join(CACHE, f"req_{rq['req']}_{rq['r_tag']}.json" if is_remerged(rq) else f"req_{rq['req']}.json")
    old = json.load(open(f)) if os.path.exists(f) else []
    old = [t for t in old if t['taskname'].startswith('mc23_5p36TeV.') and 'hQCD_DiMu' in t['taskname']
           and t.get('reqid') == int(rq['req']) and t['processingtype'] in ('simul', 'pile', 'merge')]
    tasks = {t['jeditaskid']: t for t in old if t['status'] == 'aborted'}
    todo = {t['jeditaskid'] for t in old} - set(tasks)
    for n in outputs:
        m = re.search(r'\.(recon\.AOD|merge\.AOD)\.e8599_(s\d+)_(r\d+)(?:_r17855)?_tid(\d+)_', n)
        if m and m.group(3) == rq['r_tag'] and m.group(2) == rq['s_tag']:
            todo.add(int(m.group(4)))
    todo -= set(tasks)
    while todo:
        new = panda_tasks(todo)
        tasks.update(new)
        todo = {t['parent_tid'] for t in new.values() if t['parent_tid'] and t['processingtype'] in ('merge', 'pile')} - set(tasks)
    old_tot = {t['jeditaskid']: t.get('neventsTot') for t in old}
    out = [t for t in tasks.values() if t['processingtype'] in ('simul', 'pile', 'merge')]
    for t in out:
        t['neventsTot'] = old_tot.get(t['jeditaskid'])     # planned events: BigPanDA-era value, informational only
        if t['processingtype'] == 'merge':
            m = re.match(r'(.*\.merge)\.(\S+)$', t['taskname'])
            t['neventsUsedTot'] = outputs.get(f"{m.group(1)}.AOD.{m.group(2)}_tid{t['jeditaskid']}_00") or 0
    json.dump(out, open(f, 'w'))
    return out


def read_requests():
    out = []
    for line in open(REQ_FILE):
        if line.startswith('#') or not line.strip():
            continue
        f = line.split()
        q, r, s, z, b, h = f[:6]
        note = f[6] if len(f) > 6 else '-'      # e.g. BAD_CONFIG (doc R3); carried into every row
        out.append(dict(req=q, r_tag=r, s_tag=s, vtxz=z, b=b, hits=h, note=note,
                        cfg=f"vtxz{z.replace('.', '_')}mm_b{b}fm"))
    return out


def read_skim_state():
    st = {}
    if os.path.exists(SKIM_STATE):
        for line in open(SKIM_STATE):
            if line.startswith('#') or not line.strip():
                continue
            d = dict(zip(SKIM_STATE_COLS, line.rstrip('\n').split('\t')))
            st.setdefault(d['merge_tid'], []).append(d)   # a re-skim appends a second line
    return st


def read_skim_short():
    out = {}
    if os.path.exists(SKIM_SHORT):
        for line in open(SKIM_SHORT):
            if line.strip() and not line.startswith('#'):
                f = line.rstrip('\n').split('\t')
                out[f[1]] = dict(merge_tid=f[0], skim_tid=f[1], did=f[2], entries=int(f[3]), aod=int(f[4]), date=f[5],
                                 state=f[6] if len(f) > 6 else 'candidate')
    return out


def simul_params(tid):
    """Single-task JSON of a simul task, for its taskparams (EVNT dataset/offset/nFiles), which are
    fixed at task definition -> cached on disk forever."""
    os.makedirs(os.path.join(CACHE, 'tasks'), exist_ok=True)
    f = os.path.join(CACHE, 'tasks', f'{tid}.json')
    if os.path.exists(f):
        return json.load(open(f))
    from pandaclient import Client
    st, tp = Client.getTaskParamsMap(int(tid))
    if st != 0 or not isinstance(tp, dict):
        raise RuntimeError(f'getTaskParamsMap {tid}: status {st}')
    d = {'taskparams': tp, 'source': 'pandaclient'}
    json.dump(d, open(f, 'w'))
    return d


def evnt_range(d):
    tp = d.get('taskparams') or {}
    for j in tp.get('jobParameters', []):
        ds = j.get('dataset', '')
        if '.EVNT.' in ds:
            nf = tp.get('nFiles')
            return ds.split(':')[-1], int(j.get('offset', 0) or 0), (int(nf) if nf else None)
    return None, None, None


def rucio_nfiles(ds):
    try:
        o = subprocess.run(['rucio', 'get-metadata', f'mc23_5p36TeV:{ds}'], capture_output=True, text=True, timeout=300)
        m = re.search(r'^length\s*:\s*(\d+)', o.stdout, re.M)
        return int(m.group(1)) if m else None
    except Exception:
        return None


def rucio_names(rtag):
    pat = f'mc23_5p36TeV:mc23_5p36TeV.*.Py8EG_A14_*_hQCD_DiMu_pTH*.merge.AOD.e8599_s*_{rtag}_r17855_tid*'
    try:
        o = subprocess.run(['rucio', 'list-dids', '--short', pat], capture_output=True, text=True, timeout=600)
    except Exception:
        return None
    if o.returncode != 0:
        return None
    return {l.split(':')[-1].strip() for l in o.stdout.splitlines() if l.strip()}


def read_record():
    """grid_monitor merging-record: '<file>.root | <outDS> | <date> | <N> entries[ !!! MISMATCH...]'."""
    rec = {}
    for rf in (RECORD, RECORD_REMERGED):
        if not os.path.exists(rf):
            continue
        for line in open(rf):
            p = [x.strip() for x in line.split('|')]
            if len(p) >= 4 and p[0].endswith('.root'):
                m = re.match(r'(\d+) entries', p[3])
                if p[0] in rec:
                    raise RuntimeError(f'{p[0]} recorded twice (live + re-merged record?)')
                rec[p[0]] = (int(m.group(1)) if m else -1, 'MISMATCH' in line, p[1].split(' -> ')[0].strip())
    return rec


def ntup_name(row):
    return (f"Pythia_5p36TeV_{row['beam']}_hQCD_DiMu_{row['slice']}."
            f"FullSimHIJINGOverlayPbPb{COND_YEAR}.{row['cfg']}.tid{row['merge_tid']}.NTUP.root")


def refresh(args):
    reqs = read_requests()
    os.makedirs(CACHE, exist_ok=True)
    warnings = []
    rows = []
    simul_tasks = []   # (req, tid, status)
    outputs = rucio_outputs()
    # a merge AOD whose (s, r) tags belong to no request (e.g. the regenerated ip12+): never skimmed silently
    known_tags = {(q['s_tag'], q['r_tag']) for q in reqs}
    for n in sorted(outputs):
        m = re.search(r'\.merge\.AOD\.e8599_(s\d+)_(r\d+)_r17855_', n)
        if m and (m.group(1), m.group(2)) not in known_tags:
            warnings.append(f'TAG-MISMATCH merge AOD of an unregistered request: {n}')
    for rq in reqs:
        d = request_tasks(rq, outputs)
        print(f"  request {rq['req']}: {len(d)} tasks", file=sys.stderr, flush=True)
        by = {t['jeditaskid']: t for t in d}
        # a re-merged row re-uses the old row's simul tasks: list each simul task ONCE (else it "overlaps" itself)
        seen_simul = {x[1] for x in simul_tasks}
        simul_tasks += [(rq['req'], t['jeditaskid'], t['status']) for t in d
                        if t['processingtype'] == 'simul' and t['jeditaskid'] not in seen_simul]
        for t in d:
            if t['processingtype'] != 'merge':
                continue
            m = re.match(r'mc23_5p36TeV\.(\d+)\.Py8EG_A14_(\w\w)_hQCD_DiMu_(pTH\d+_\d+)\.merge\.(\S+)$', t['taskname'])
            if not m:
                warnings.append(f"UNPARSED merge taskname {t['jeditaskid']}: {t['taskname']}")
                continue
            p = by.get(t['parent_tid'])
            s = by.get(p['parent_tid']) if p else None
            tags = m.group(4)
            if t['status'] != 'aborted' and not tags.startswith(f"e8599_{rq['s_tag']}_{rq['r_tag']}_r17855"):
                warnings.append(f"TAG-MISMATCH req {rq['req']} merge {t['jeditaskid']}: {tags} "
                                f"(expected e8599_{rq['s_tag']}_{rq['r_tag']}_r17855)")
            rows.append(dict(
                req=rq['req'], cfg=rq['cfg'], note=rq['note'], dsid=m.group(1), beam=m.group(2), slice=m.group(3), tags=tags,
                simul_tid=s['jeditaskid'] if s else '', simul_status=s['status'] if s else '',
                pile_tid=p['jeditaskid'] if p else '', pile_status=p['status'] if p else '',
                merge_tid=t['jeditaskid'], merge_status=t['status'],
                nfiles=t.get('nfiles') or 0, nfiles_finished=t.get('nfilesfinished') or 0,
                nfiles_failed=t.get('nfilesfailed') or 0,
                nevents_tot=t.get('neventsTot') or 0, nevents_used=t.get('neventsUsedTot') or 0,
                aod_dataset=f"mc23_5p36TeV.{m.group(1)}.Py8EG_A14_{m.group(2)}_hQCD_DiMu_{m.group(3)}"
                            f".merge.AOD.{tags}_tid{t['jeditaskid']}_00"))

            if rq['note'].startswith('OBSOLETE') and p and p['jeditaskid'] >= FIRST_REGENERATED_PILE_TID:
                rows[-1]['note'] = 'regenerated_ip12p'
            # GENERATION by the HIJING HITS the pile read (not by the r-tag): re-merged chains replace the old ones
            if p and t['status'] != 'aborted' and not rows[-1]['note'].startswith('OBSOLETE'):
                hits = pile_hijing_hits(p['jeditaskid'])
                rem = hits_remerged(hits)
                if rem and not is_remerged(rows[-1]):
                    rows[-1]['note'] = 'REMERGED(' + rows[-1]['note'] + ')'
                elif not rem and is_remerged(rows[-1]):
                    warnings.append(f"NAME-MISMATCH merge {t['jeditaskid']}: request row says re-merged, pile {p['jeditaskid']} read {hits}")

    # ---- EVNT offset-overlap check over every non-aborted, already-configured simul task
    todo = [(q, tid, st) for q, tid, st in simul_tasks if st not in ('aborted', 'registered')]
    res = []
    for i, x in enumerate(todo):
        res.append((x, evnt_range(simul_params(x[1]))))
        if i % 200 == 0:
            print(f'  simul params {i}/{len(todo)}', file=sys.stderr, flush=True)
    # nFiles unset => the task reads the EVNT dataset from `offset` to its end
    nfiles_cache = {}
    for k, ((q, tid, st), (ds, off, nf)) in enumerate(res):
        if ds and nf is None:
            if ds not in nfiles_cache:
                nfiles_cache[ds] = rucio_nfiles(ds)
            if nfiles_cache[ds] is not None:
                res[k] = ((q, tid, st), (ds, off, nfiles_cache[ds] - off))
    rng = collections.defaultdict(list)
    simul_evnt = {}
    for (q, tid, st), (ds, off, nf) in res:
        simul_evnt[tid] = (ds, off, nf)
        if ds is None or nf is None:
            warnings.append(f"EVNT-RANGE-UNKNOWN simul {tid} (req {q}, {st}): ds={ds} nFiles={nf}")
            continue
        rng[ds].append((off, off + nf, tid, q))
    # Overlap between two STARTED simul tasks (consumed EVNT files) = duplicated events -> hard warning.
    # Overlaps involving a not-yet-started placeholder (registered/pending/paused/defined) are only
    # counted: on 2026-11-08 there were 880 of them (e.g. 72838's 72 placeholder chains reuse the done
    # chains' offsets) and none between started tasks; re-checked every refresh as they start.
    NOT_STARTED = {'registered', 'pending', 'paused', 'defined', 'assigning'}
    sst = {tid: st for _, tid, st in simul_tasks}
    n_overlap = n_soft = 0
    for ds, lst in rng.items():
        for i, a in enumerate(lst):
            for b in lst[i + 1:]:
                if b[0] < a[1] and a[0] < b[1]:
                    if sst[a[2]] in NOT_STARTED or sst[b[2]] in NOT_STARTED:
                        n_soft += 1
                        continue
                    n_overlap += 1
                    warnings.append(f"OVERLAP {ds}: simul {a[2]} (req {a[3]}, {sst[a[2]]}) [{a[0]},{a[1]}) vs "
                                    f"simul {b[2]} (req {b[3]}, {sst[b[2]]}) [{b[0]},{b[1]})")

    # ---- ready chains must be distinct: two READY merges of one pile/simul task would hold the same events; a READY
    # merge with no rucio event count cannot be bookkept -> NAME-MISMATCH (stops the watcher)
    live = [r for r in rows if r['merge_status'] in READY and not r['note'].startswith('OBSOLETE')]
    for gen in (False, True):   # within each generation (old / re-merged); across them the shared simul task is the PAIRING
        g = [r for r in live if is_remerged(r) == gen]
        for k in ('pile_tid', 'simul_tid'):
            for t, n in collections.Counter(r[k] for r in g).items():
                if n > 1 or not t:
                    warnings.append(f"NAME-MISMATCH {n} READY merges with {k} '{t}' (same events twice / parent unknown)")
    # pairing re-merged <-> old by the Pythia simul task (the re-merged chain re-uses it)
    old_by_simul = collections.defaultdict(list)
    for r in rows:
        if not is_remerged(r) and r['merge_status'] != 'aborted' and r['simul_tid'] and not r['note'].startswith('OBSOLETE'):
            old_by_simul[r['simul_tid']].append(r)
    remerged_pairs = []
    for r in rows:
        if is_remerged(r) and r['merge_status'] != 'aborted':
            olds = old_by_simul.get(r['simul_tid'], [])
            # no old twin (e.g. re-merged ip12+ whose old-HITS chain was aborted by production) = new statistics, nothing to
            # replace: no duplication risk -> listed in the summary, not a warning
            remerged_pairs.append((r, olds))
    # SUPERSEDED (switch rule, user 2026-11-29 / 2026-12-09): an old-generation chain whose Pythia simul task has a READY re-merged
    # chain is replaced by it -> never skimmed/re-skimmed/farmed again; production deletes such AODs (NAME-MISMATCH) or empties
    # them (CHANGED): expected, no warning. Its existing farm stays in the live record until the frozen switched record is built.
    remerged_ready_simul = {r['simul_tid'] for r in rows
                            if is_remerged(r) and r['merge_status'] in READY and r['simul_tid']}

    def superseded(r):
        return (not is_remerged(r) and not r['note'].startswith('OBSOLETE') and r['merge_status'] != 'aborted'
                and r['simul_tid'] in remerged_ready_simul)
    # a merge that has JUST finished has no rucio event count until its dataset is closed: not ready yet (stage
    # not_ready:no_event_count below), never skimmed with an unknown AOD event count

    # ---- rucio name check for output-bearing merges
    if not args.no_rucio:
        for rq in reqs:
            have = [r for r in rows if r['req'] == rq['req'] and r['tags'].split('_')[2] == rq['r_tag']
                    and r['merge_status'] in READY | {'exhausted'}]
            if not have:
                continue
            names = rucio_names(rq['r_tag'])
            if names is None:
                warnings.append(f"RUCIO-UNAVAILABLE for {rq['r_tag']} (name check skipped)")
                continue
            for r in have:
                if r['note'].startswith('OBSOLETE') or superseded(r):
                    continue            # obsolete (b = 0) / superseded datasets are being deleted by production: expected
                if r['aod_dataset'] not in names:
                    warnings.append(f"NAME-MISMATCH merge {r['merge_tid']}: {r['aod_dataset']} not in rucio")

    # ---- skim + download state
    skim = read_skim_state()
    rec = read_record()
    short = read_skim_short()
    skim_status = {}
    sk_tids = [(e['skim_tid']) for v in skim.values() for e in v]
    # skim (user) task statuses: ONE listing query by task-name prefix (all VER_TAGs). Also the
    # ORPHAN check: a skim task on PanDA that skim_state.tsv does not know (e.g. a submit
    # interrupted between pathena success and the skim_state write) -> warning, reconcile by hand.
    lst = own_skim_tasks()
    known = {str(t['jediTaskID']): t['status'] for t in lst}
    for t in lst:
        if str(t['jediTaskID']) not in sk_tids and t['status'] not in ('aborted', 'broken'):
            warnings.append(f"ORPHAN skim task {t['jediTaskID']} ({t['status']}) not in skim_state.tsv: {t['taskName']}")
    if sk_tids:
        for tid in sk_tids:
            skim_status[tid] = known.get(tid) or panda_task(tid)['status']
    for r in rows:
        ev = simul_evnt.get(r['simul_tid'], (None, None, None))
        r['evnt'] = f"{(ev[0] or '').split('_tid')[-1]}:{ev[1]}+{ev[2]}" if ev[0] else ''
        e = skim.get(str(r['merge_tid']), [])
        last = e[-1] if e else None
        r['skim_tid'] = last['skim_tid'] if last else ''
        r['skim_status'] = skim_status.get(r['skim_tid'], '') if last else ''
        r['ntup'] = ntup_name(r)
        ent, mism, rdid = rec.get(r['ntup'], (None, False, ''))
        if last and ent is not None and rdid != f"{last['outDS']}_EXT0":
            ent, mism = None, False      # farm holds a SUPERSEDED skim (re-skim in flight); lgd swaps it
        r['ntup_entries'] = '' if ent is None else ent
        if r['note'].startswith('OBSOLETE'):
            # request declared wrong/obsolete (e.g. the "12+" b=0 requests, doc R3/R5): never skim/farm/use
            r['stage'] = 'obsolete'
            continue
        if superseded(r):
            r['stage'] = 'superseded'
            continue
        if r['merge_status'] == 'aborted':
            r['stage'] = 'aborted'
        elif r['merge_status'] not in READY:
            r['stage'] = f"not_ready:{r['merge_status']}"
        elif not r['nevents_used'] and not last:
            r['stage'] = 'not_ready:no_event_count'
        elif not last:
            r['stage'] = 'READY_unskimmed'
        elif ent is None and short.get(last['skim_tid'], {}).get('state') == 'held':
            r['stage'] = 'held:skim_short'
        elif ent is None:
            r['stage'] = f"skim:{r['skim_status']}"
        elif not mism and ent < int(last['aod_events']) and short_accepted(short, last['skim_tid'], ent):
            r['stage'] = 'available_ok'      # accepted short skim (R8, b > 12 fm): reference = the accepted NTUP count
        elif mism or ent != int(last['aod_events']):
            # reference = AOD events AT SKIM TIME (a later production retry is the CHANGED flag's job)
            r['stage'] = 'DOWNLOADED_MISMATCH'
            warnings.append(f"ENTRY-MISMATCH {r['ntup']}: NTUP {ent} vs AOD events at skim time {last['aod_events']}")
        else:
            r['stage'] = 'available_ok'
        if last and (int(last['aod_events']) != r['nevents_used'] or int(last['merge_in_nfiles']) != r['nfiles_finished']):
            r['stage'] += '+CHANGED'
            warnings.append(f"CHANGED merge {r['merge_tid']}: skimmed at {last['merge_in_nfiles']} merge-input files/"
                            f"{last['aod_events']} ev, now {r['nfiles_finished']}/{r['nevents_used']}")

    cols = ['req', 'cfg', 'dsid', 'beam', 'slice', 'tags', 'simul_tid', 'simul_status', 'pile_tid', 'pile_status',
            'merge_tid', 'merge_status', 'nfiles', 'nfiles_finished', 'nfiles_failed', 'nevents_tot', 'nevents_used',
            'evnt', 'stage', 'skim_tid', 'skim_status', 'ntup_entries', 'aod_dataset', 'ntup', 'note']
    rows.sort(key=lambda r: (r['req'], int(r['dsid']), r['merge_tid']))
    stamp = time.strftime('%Y-%m-%d %H:%M %Z')
    with open(BK_FILE, 'w') as f:
        f.write(f'# refreshed {stamp}; one row per merge task (aborted included, stage=aborted)\n')
        f.write('\t'.join(cols) + '\n')
        for r in rows:
            f.write('\t'.join(str(r[c]) for c in cols) + '\n')

    # ---- summary
    stages = sorted({r['stage'].split(':')[0].split('+')[0] if not r['stage'].startswith('not_ready')
                     else r['stage'] for r in rows})
    lines = [f'# refreshed {stamp}', '# per request: merge tasks by stage (events in brackets = nevents_used)', '']
    tot = collections.Counter(); tev = collections.Counter()
    for rq in reqs:
        rs = [r for r in rows if r['req'] == rq['req'] and r['tags'].split('_')[2] == rq['r_tag']]
        c = collections.Counter(r['stage'] for r in rs)
        evs = collections.Counter()
        for r in rs:
            evs[r['stage']] += r['nevents_used']
        for r in rs:                          # TOTAL = the old (current analysis) generation; re-merged summarized below
            if not is_remerged(r):
                tot[r['stage']] += 1; tev[r['stage']] += r['nevents_used']
        cfgs = {(r['dsid']) for r in rs if r['merge_status'] in READY}
        n_rem = sum(1 for r in rs if is_remerged(r) and not is_remerged(rq))
        lines.append(f"{rq['req']} {rq['r_tag']} {rq['cfg']:<22} configs_with_ready_output {len(cfgs):>2}/24 | " +
                     ', '.join(f'{k} {v} [{evs[k]}]' for k, v in sorted(c.items()) if k != 'aborted') +
                     (f", aborted {c['aborted']}" if c['aborted'] else '') +
                     (f"  !! {rq['note']}" if rq['note'] != '-' else '') +
                     (f"  [incl. {n_rem} RE-MERGED chains under this tag]" if n_rem else ''))
    # re-merged replacement status: per pair, farmed re-merged events vs the old twin's events (switch only when ~1M, user)
    n_pair = n_done = ev_new = ev_old = 0
    deficits = []
    for r, olds in remerged_pairs:
        n_pair += 1
        if r['stage'].startswith('available_ok'):
            n_done += 1; ev_new += r['nevents_used']
            o = sum(int(x['ntup_entries']) if x['ntup_entries'] != '' else x['nevents_used'] for x in olds)
            ev_old += o
            if r['nevents_used'] != o:
                deficits.append(f"{r['merge_tid']} ({r['nevents_used']} ev) vs old {[x['merge_tid'] for x in olds]} ({o} ev)")
    lines += ['', f'RE-MERGED (replacement, separate record {os.path.basename(RECORD_REMERGED)}): {n_pair} chains, {n_done} farmed '
              f'= {ev_new} events replacing {ev_old} old events; event-count differences: {len(deficits)}']
    lines += ['  ' + d for d in deficits[:20]]
    lone = [r['merge_tid'] for r, olds in remerged_pairs if not olds]
    lines += [f'  re-merged chains without an old twin (new statistics, nothing replaced): {len(lone)}']
    held = [r for r in rows if r['stage'].startswith('held:')]
    sh_ = read_skim_short()
    lost = sum(sh_[r['skim_tid']]['aod'] - sh_[r['skim_tid']]['entries'] for r in held if r['skim_tid'] in sh_)
    lines += [f"HELD short skims (skim_short.tsv, never farmed; doc R8): {len(held)} datasets, "
              f"{sum(int(sh_[r['skim_tid']]['aod']) for r in held if r['skim_tid'] in sh_)} AOD events, {lost} missing in the NTUP; "
              f"by b: {dict(collections.Counter(re.search(r'_b(.*)fm', r['cfg']).group(1) for r in held))}"]
    acc = [v for v in sh_.values() if v['state'] == 'accepted']
    lines += [f"ACCEPTED short skims (b > 12 fm, user 2026-12-14, farmed with the NTUP count): {len(acc)} datasets, "
              f"{sum(v['aod'] for v in acc)} AOD events, {sum(v['aod'] - v['entries'] for v in acc)} PV-less dropped by the skim"]
    lines += ['', 'TOTAL (old generation): ' + ', '.join(f'{k} {v} [{tev[k]}]' for k, v in sorted(tot.items())), '',
              f'EVNT ranges checked: {len(todo)} simul tasks over {len(rng)} EVNT datasets: overlaps between STARTED '
              f'simul tasks (duplicated events!): {n_overlap}; overlaps involving not-started placeholders: {n_soft}',
              '', f'WARNINGS ({len(warnings)}):'] + ['  ' + w for w in warnings]
    open(SUMMARY, 'w').write('\n'.join(lines) + '\n')
    print('\n'.join(lines))
    return rows


# QMUL, INFN-CNAF: pilot 1235 memory kills; AGLT2: 1104 work-dir limit; MPPMU: 1150 looping-job kills; RHUL_VP: stage-in
BAD_SITES = ('AGLT2', 'INFN-CNAF', 'MPPMU', 'UKI-LT2-QMUL', 'UKI-LT2-RHUL_VP')


def submit(args):
    if not os.path.exists(BK_FILE):
        sys.exit('run refresh first')
    hdr = None
    rows = []
    for line in open(BK_FILE):
        if line.startswith('#'):
            continue
        if hdr is None:
            hdr = line.rstrip('\n').split('\t'); continue
        rows.append(dict(zip(hdr, line.rstrip('\n').split('\t'))))
    skim = read_skim_state()
    ver_tag = args.ver_tag or VER_TAG
    if args.resubmit:
        # re-skim of merge datasets whose LAST skim task ended failed/broken/exhausted/aborted; needs a new
        # VER_TAG (distinct outDS); skim_state gets a second line, the old one is kept for history.
        if not args.ver_tag or args.ver_tag == VER_TAG:
            sys.exit('--resubmit needs --ver-tag different from ' + VER_TAG)
        todo = [r for r in rows if r['merge_tid'] in set(args.resubmit)]
        if any(r['stage'] in ('obsolete', 'superseded') for r in todo):
            sys.exit('refusing to resubmit an OBSOLETE request (requests.tsv note) / a chain superseded by its re-merged twin')
        for r in todo:
            if r['skim_status'] not in ('failed', 'broken', 'exhausted', 'aborted'):
                sys.exit(f"merge {r['merge_tid']}: last skim status '{r['skim_status']}' is not terminal-bad; refusing")
    else:
        todo = [r for r in rows if r['merge_status'] in READY and r['merge_tid'] not in skim
                and r['stage'] == 'READY_unskimmed']   # excludes obsolete and not_ready:no_event_count
        # production retried a merge after we skimmed it (CHANGED) and it is READY again -> FULL re-skim of the
        # (grown) dataset under the next VER_TAG; lgd later swaps the farm (old links removed first, no overlap)
        reskim = [r for r in rows if r['merge_status'] in READY and r['merge_tid'] in skim
                  and 'CHANGED' in r['stage'] and r['skim_status'] not in ('', 'ready', 'pending', 'running', 'scouting')]
        for r in reskim:
            last_v = skim[r['merge_tid']][-1]['ver_tag']
            n = int(last_v.rsplit('.v', 1)[1]) + 1
            r['_ver_tag'] = f"{last_v.rsplit('.v', 1)[0]}.v{n}"
        todo += reskim
    if args.merge:
        todo = [r for r in todo if r['merge_tid'] in set(args.merge)]
    if args.limit:
        todo = todo[:args.limit]
    print(f'{len(todo)} merge datasets to skim (VER_TAG {ver_tag}, nFilesPerJob {args.nfiles_per_job})')
    if not args.dry_run and not os.path.exists(SKIM_STATE):
        open(SKIM_STATE, 'w').write('# ' + '\t'.join(SKIM_STATE_COLS) + '\n')
    excl = ('clean.sh,vim_backup,test_r17618,test_r17662,test_r17663,test_r17864,test_r17864_tid52629267,'
            'test_r17913,mc23_5p36TeV,pbpb24_full_sample,\\*.root,\\*.log')
    for r in todo:
        out_tag = f"FullSimHIJINGOverlayPbPb{COND_YEAR}.{r['cfg']}.tid{r['merge_tid']}"
        sample = f"{r['beam']}_hQCD_DiMu_{r['slice']}"
        fname = f'Pythia_5p36TeV_{sample}.{out_tag}.NTUP.root'
        assert fname == r['ntup'], (fname, r['ntup'])
        # pathena: container name (outDS + '/') must be < 120 chars with --mergeOutput, so the outDS
        # is the SHORT form; grid_monitor --mode overlay_full maps it back to the NTUP name `fname`.
        vt = r.get('_ver_tag', ver_tag)
        outds = f"user.yuhang.NTUP.OvlPbPb{COND_YEAR}.{sample}.{r['cfg']}.tid{r['merge_tid']}.{vt}."
        assert len(outds) + 1 < 120, outds
        # sites with systematic failures (2026-11-24 tally over all 401 skim tasks) are excluded from the start; an input
        # available only there ends brokerage-stuck and is staged to BNL by `autofix`. b0-5 (2.1 MB/event, ~2.7-3 GB
        # RSS): 1 file/job.
        nfpj = 1 if '_b0_5fm' in r['cfg'] else (max(args.nfiles_per_job, LOWCPU_NFPJ) if '_b12pfm' in r['cfg'] else args.nfiles_per_job)
        excl_sites = set(BAD_SITES)
        extra = []
        for x in args.extra:
            if x.startswith('--excludedSite='):
                excl_sites |= set(x.split('=', 1)[1].split(','))
            else:
                extra.append(x)
        extra.append(f"--excludedSite={','.join(sorted(excl_sites))}")
        cmd = ['pathena', '--trf',
               f'TRIGRATES_RUNMODE=ppmcfullsim_hioverlay24 TRIGRATES_OUTPUT_FILE={fname} athena.py TrigRates_CA.py '
               f'--filesInput=%IN --evtMax=%MAXEVENTS',
               '--inDS', f"mc23_5p36TeV:{r['aod_dataset']}", '--outDS', outds, '--mergeOutput',
               '--nFilesPerJob', str(nfpj), '--extOutFile', fname, f'--excludeFile={excl}'] + extra
        if args.dry_run:
            print(f'[{vt}] ' + ' '.join(cmd)); continue
        # sandbox upload fails BEFORE any task is created -> safe to repeat (PanDA 503, 2026-11-25); nothing else is
        # retried (a lost task-insert answer may hide a created task: ORPHAN warning)
        for attempt in range(3):
            o = subprocess.run(cmd, capture_output=True, text=True)
            log = o.stdout + o.stderr
            transient = 'failed to upload sandbox' in log and 'new jediTaskID' not in log
            if not transient:
                break
            time.sleep(60)
        with open(os.path.join(BK_DIR, f'submit_{vt}.log'), 'a') as f:
            f.write(f"=== {time.strftime('%F %T')} merge {r['merge_tid']}\n{log}\n")
        m = re.search(r'new jediTaskID=(\d+)', log)
        if not m and transient:
            print(f"SUBMIT-LATER merge {r['merge_tid']}: sandbox upload unavailable; next pass"); continue
        if not m:
            print(f"SUBMIT FAILED merge {r['merge_tid']} (see submit_{vt}.log)"); continue
        with open(SKIM_STATE, 'a') as f:
            f.write('\t'.join([r['merge_tid'], m.group(1), vt, time.strftime('%F'), r['nfiles_finished'],
                               r['nevents_used'], r['aod_dataset'], outds]) + '\n')
        print(f"merge {r['merge_tid']} -> skim jediTaskID {m.group(1)}")


# ------------------------------------------------------------------------------------------------
# LGD stage (user decision 2026-11-08: outputs live on BNL-OSG2_LOCALGROUPDISK, read through a
# symlink farm in NTUP_DIR; GPFS cannot hold ~2 MB/event x O(10 M) events).  Idempotent.
LGD_RSE = 'BNL-OSG2_LOCALGROUPDISK'
RULE_FILE = os.path.join(NTUP_DIR, 'lgd_rules.txt')       # <EXT0 DID> \t <rule id>
SKIM_OK = {'done', 'finished'}


def sh(cmd, timeout=900):
    o = subprocess.run(cmd, capture_output=True, text=True, timeout=timeout)
    return o.returncode, o.stdout + o.stderr


def read_rules():
    r = {}
    if os.path.exists(RULE_FILE):
        for line in open(RULE_FILE):
            if '\t' in line:
                did, rid = line.rstrip('\n').split('\t')
                r[did] = rid
    return r


def count_entries(urls, timeout=1200):
    """Entries of HeavyIonD3PD over the given files. Use the xrootd URLs of the LGD replicas, NOT the /pnfs
    NFS paths: NFS reads of LGD files can hang indefinitely (a /pnfs TChain count hung > 1 h, 2026-11-09).
    Returns None on timeout / failure (caller retries on the next pass)."""
    adds = ' '.join(f'c.Add("{u}");' for u in urls)
    code = f'TChain c("HeavyIonD3PD"); {adds} printf("NENT %lld\\n", c.GetEntries());'
    try:
        rc, out = sh(['root', '-l', '-b', '-q', '-e', code], timeout=timeout)
    except subprocess.TimeoutExpired:
        return None
    if re.search(r'^Error|\bError in <', out, re.M):
        return None                 # an unreadable file would silently undercount the chain -> retry next pass
    m = re.findall(r'NENT (\d+)', out)
    return int(m[-1]) if m else None


def set_short_state(skim_tids, state):
    lines_ = open(SKIM_SHORT).readlines()
    with open(SKIM_SHORT + '.tmp', 'w') as f:
        for l in lines_:
            x = l.rstrip('\n').split('\t')
            f.write('\t'.join(x[:6] + [state]) + '\n' if len(x) > 1 and x[1] in skim_tids else l)
    os.replace(SKIM_SHORT + '.tmp', SKIM_SHORT)


def accept_short(args):
    """USER 2026-12-14 (doc R8): release the HELD b > 12 fm short skims -> `accepted` (lgd farms them next pass, after
    re-counting: the count must equal the held one). b 0-12 holds are never touched."""
    short = read_skim_short()
    sel = {k for k, v in short.items() if v['state'] == 'held' and '_b12pfm' in v['did']}
    rest = [k for k, v in short.items() if v['state'] == 'held' and k not in sel]
    print(f"accept-short: {len(sel)} b12pfm holds -> accepted ({sum(short[k]['aod'] - short[k]['entries'] for k in sel)} "
          f"PV-less events); {len(rest)} other holds untouched {rest}")
    if sel and not args.dry_run:
        set_short_state(sel, 'accepted')


def lgd(args):
    rows = read_bk()
    skim = read_skim_state()
    rules = read_rules()
    rec = read_record()
    short = read_skim_short()
    for r in rows:
        if not r['skim_tid'] or r['skim_status'] not in SKIM_OK or r['stage'] in ('obsolete', 'superseded'):
            continue
        if short.get(r['skim_tid'], {}).get('state') == 'held':
            continue                                   # held short skim (R8): never farmed, never re-counted
        outds = skim[r['merge_tid']][-1]['outDS']
        did = f'{outds}_EXT0'
        if r['ntup'] in rec and rec[r['ntup']][2] == did:
            continue                                   # farm already holds the latest skim
        rid = rules.get(did)
        if not rid:
            rc, out = sh(['rucio', 'list-rules', f'user.yuhang:{did}'])
            m = re.search(r'^([0-9a-f]{32})\s.*' + LGD_RSE, out, re.M)
            if not m:
                rc, out = sh(['rucio', 'add-rule', f'user.yuhang:{did}', '1', LGD_RSE])
                m = re.search(r'^([0-9a-f]{32})', out, re.M)
            if not m:
                print(f"RULE FAILED {did}: {out.strip()[-300:]}"); continue
            rid = m.group(1); rules[did] = rid
            open(RULE_FILE, 'a').write(f'{did}\t{rid}\n')
            print(f"rule {rid} for merge {r['merge_tid']}")
        rc, out = sh(['rucio', 'rule-info', rid])
        if not re.search(r'^\s*State:\s*OK', out, re.M):
            continue                                   # still replicating
        rc, out = sh(['rucio', 'list-file-replicas', '--rse', LGD_RSE, '--pfns', '--protocols', 'root', f'user.yuhang:{did}'])
        urls = sorted(l.strip() for l in out.splitlines() if re.match(r'^root://', l.strip()))
        pfns = [re.sub(r'^[a-z0-9+.-]+://[^/]+', '', u) for u in urls]
        if not pfns or not all(os.path.exists(p) for p in pfns):
            print(f"PFN PROBLEM merge {r['merge_tid']}: {len(pfns)} pfns, visible "
                  f"{sum(os.path.exists(p) for p in pfns)}"); continue
        base = r['ntup'][:-len('.root')]               # ...tid<merge>.NTUP
        if r['ntup'] in rec:
            # SUPERSEDED skim in the farm: remove ALL its links and its record line BEFORE linking the new one,
            # so old (partial) and new (full) NTUPs of one merge dataset can never be chained together
            for old in glob.glob(os.path.join(NTUP_DIR, f'{base}.part*.root')):
                os.remove(old)
            keep = [l for l in open(record_of(r)) if not l.startswith(r['ntup'] + ' |')]
            open(record_of(r), 'w').writelines(keep)
            print(f"SWAP merge {r['merge_tid']}: superseded farm ({rec[r['ntup']][2]}) removed")
        for i, p in enumerate(pfns, 1):
            link = os.path.join(NTUP_DIR, f'{base}.part{i:02d}.root')
            if os.path.islink(link) or os.path.exists(link):
                os.remove(link)
            os.symlink(p, link)
        n = count_entries(urls)
        if n is None:
            print(f"COUNT-RETRY merge {r['merge_tid']}: entry count failed/timed out (links made, no record; next pass)")
            continue
        aod = int(skim[r['merge_tid']][-1]['aod_events'])     # AOD events at skim time
        accepted = n < aod and r['skim_status'] == 'done' and '_b12pfm' in r['cfg'] and short_accepted(short, r['skim_tid'], n)
        if n != aod and not accepted:
            # PARTIAL skim (e.g. a 'finished' task with failed files, 53622847 2026-11-13): never expose it ->
            # remove the links, no record; `autofix` retries the skim task, the next pass links the full output
            for old in glob.glob(os.path.join(NTUP_DIR, f'{base}.part*.root')):
                os.remove(old)
            if short.get(r['skim_tid'], {}).get('state') == 'accepted':
                print(f"ENTRY-MISMATCH merge {r['merge_tid']}: accepted short skim {r['skim_tid']} counted "
                      f"{short[r['skim_tid']]['entries']}, now {n}; links removed, not recorded")
            elif n > aod:
                print(f"ENTRY-MISMATCH merge {r['merge_tid']}: {n} entries > {aod} AOD events (skim {r['skim_tid']}); "
                      f"links removed, not recorded")
            elif r['skim_status'] == 'done' and aod - n > SHORT_MAX_FRAC * aod:
                # whole job outputs missing (e.g. JEDI --mergeOutput orphans): never held, a human looks (watcher greps MISMATCH)
                print(f"ENTRY-MISMATCH merge {r['merge_tid']}: {n} entries of {aod} AOD events (skim {r['skim_tid']} done): "
                      f"deficit > {SHORT_MAX_FRAC:.0%}, links removed, not recorded")
            elif r['skim_status'] == 'done':
                # every input file processed, still short: dropped inside the skim (R8 PV cut) or lost in the output merge.
                # First count -> `candidate` (lgd re-counts next pass); a SECOND identical count -> `held` (never farmed).
                c = short.get(r['skim_tid'])
                if c is None:
                    with open(SKIM_SHORT, 'a') as f:
                        f.write(f"{r['merge_tid']}\t{r['skim_tid']}\t{did}\t{n}\t{aod}\t{time.strftime('%F')}\tcandidate\n")
                    print(f"SKIM-SHORT candidate merge {r['merge_tid']}: {n} of {aod} (skim {r['skim_tid']}); re-count next pass")
                elif c['entries'] != n:
                    print(f"ENTRY-MISMATCH merge {r['merge_tid']}: short skim {r['skim_tid']} counted {c['entries']} then {n}")
                else:
                    # b > 12 fm: ACCEPTED (user 2026-12-14, R8) -> farmed on the next pass with this count.
                    # PV-less events were never seen in b 0-12 (7.4 M events, doc R8): a hold there is unexpected -> stop
                    st_ = 'accepted' if '_b12pfm' in r['cfg'] else 'held'
                    set_short_state({r['skim_tid']}, st_)
                    tag = 'ACCEPTED (farmed next pass)' if st_ == 'accepted' else 'HELD-UNEXPECTED-MISMATCH (b 0-12)'
                    print(f"SKIM-SHORT {tag} merge {r['merge_tid']}: {n} of {aod} AOD events twice (skim {r['skim_tid']}); "
                          f"links removed, not recorded yet")
            else:
                print(f"PARTIAL-SKIM merge {r['merge_tid']}: {n} entries of {aod} AOD events (skim {r['skim_tid']}); "
                      f"links removed, not recorded")
            continue
        # NB: no 'MISMATCH' and no ' entries' in the tag (the NTP record parser keys on both)
        tag = (f' [SHORT-ACCEPTED: AOD {aod}, {aod - n} PV-less event(s) dropped by the skim PV cut; doc R8, user 2026-12-14]'
               if accepted else '')
        with open(record_of(r), 'a') as f:
            f.write(f"{r['ntup']} | {did} -> {LGD_RSE} symlink farm {base}.part01-{len(pfns):02d} | "
                    f"{time.strftime('%F')} | {n} entries{tag}\n")
        print(f"farm merge {r['merge_tid']}: {len(pfns)} parts, {n} entries (AOD {aod}){tag}")


SITE_ERRORS = {1104: 'User work directory too large', 1150: 'Looping job killed by pilot',
               1235: 'Payload exceeded maximum allowed memory', 1151: 'Stage-in timeout', 1324: 'Storage service not available'}
MAX_FAILED_ATTEMPTS = 3
MAX_RETRIES = 2
RETRY_LOG = os.path.join(BK_DIR, 'skim_retries.tsv')    # skim_tid, merge_tid, date, excluded sites
HOLDS = os.path.join(BK_DIR, 'holds.tsv')    # merge_tid, input rule id (BNL LGD), reason, date: autofix skips the
                                              # merge until the input rule is OK, then re-skims it + drops the line
STUCK_HOURS = 12        # a skim pending this long with a brokerage errordialog is stuck (JEDI re-brokers in minutes)
BNL_WAIT_HOURS = 168   # brokerage-stuck with the input already at BNL: capped queue, wait this long before NEEDS-HUMAN. 72 -> 168
                        # (2026-12-14): 54087494 waited 72 h only because OUR OWN user share at BNL was saturated (JEDI final check:
                        # weight below MIN_WEIGHT_user, userQ=517 after ~500 skim submissions) -> drains by itself
HOLD_STUCK_HOURS = 72
INPUT_RULE_LIFETIME = 2592000                 # 30 d: staged input AODs clean themselves up
BROKERAGE_MSGS = ('brokerage failed', 'no candidates')
LOWCPU_NFPJ = 10        # files/job of a re-skim after a JEDI low_efficiency exhaustion (b > 12 fm: ~100 ev, < 1 min per file)
LOWCPU_MAX_SKIMS = 2    # skim attempts of a merge after which a low_efficiency exhaustion is NEEDS-HUMAN


def read_holds():
    if not os.path.exists(HOLDS):
        return {}
    return {l.split('\t')[0]: l.rstrip('\n').split('\t') for l in open(HOLDS) if l.strip() and not l.startswith('#')}


def brokerage_stuck(t, now=None):
    """Skim task (panda_task) that no site will take: errordialog says brokerage failed and it is either
    `exhausted` or still `pending`/`ready` STUCK_HOURS after creation (BigPanDA times are UTC). Seen: 53550909
    exhausted (input only at IN2P3-CC, 2026-11-11); 53550994 pending 7 days (only at INFN-T1) and 53653290
    (only at DESY-HH), 2026-11-15."""
    dia = (t.get('errordialog') or '').lower()
    if not any(m in dia for m in BROKERAGE_MSGS):
        return False
    if t.get('status') == 'exhausted':
        return True
    if t.get('status') not in ('pending', 'ready'):
        return False
    c = datetime.datetime.strptime(t['creationdate'][:19].replace('T', ' '), '%Y-%m-%d %H:%M:%S')
    now = now or datetime.datetime.now(datetime.timezone.utc).replace(tzinfo=None)
    return (now - c).total_seconds() > STUCK_HOURS * 3600


def t_age_hours(tid):
    t = panda_task(tid)
    c = datetime.datetime.strptime(t['creationdate'][:19].replace('T', ' '), '%Y-%m-%d %H:%M:%S')
    return (datetime.datetime.now(datetime.timezone.utc).replace(tzinfo=None) - c).total_seconds() / 3600


def bnl_complete(did):
    rc, out = sh(['rucio', 'list-dataset-replicas', did])
    for line in out.splitlines():
        f = [x.strip() for x in line.strip('|').split('|')]
        if len(f) == 3 and f[0].startswith('BNL-OSG2') and f[1] == f[2] != '0':
            return True
    return False


def rule_state(rid):
    rc, out = sh(['rucio', 'rule-info', rid])
    m = re.search(r'^\s*State:\s*(\S+)', out, re.M)
    return m.group(1) if m else f'UNKNOWN(rc={rc})'


def stage_input(r, skim_tid, dry_run):
    """Brokerage-stuck skim: replicate the input AOD to BNL LGD (30 d rule), hold the merge, kill the skim
    (its partial output is never farmed: lgd links only complete skims). Returns an error string or None."""
    did = f"{r['aod_dataset'].split('.')[0]}:{r['aod_dataset']}"
    if bnl_complete(did):
        # input already at BNL: the usual cause is a capped queue ("temporary problems" in the JEDI log), e.g. the
        # b0-5 jobs need ~2.7 GB -> SCORE_HIMEM, whose user-analysis share at BNL is often over its cap (53663644,
        # 2026-11-16: 12/16 files done at BNL, rest waiting) -> wait; escalate only if still stuck after BNL_WAIT_HOURS
        if t_age_hours(skim_tid) < BNL_WAIT_HOURS:
            print(f"WAIT merge {r['merge_tid']}: skim {skim_tid} brokerage-waiting with the input at BNL "
                  f"(capped queue; escalates after {BNL_WAIT_HOURS} h)")
            return None
        return (f"{r['merge_tid']} (skim {skim_tid} brokerage-stuck > {BNL_WAIT_HOURS} h although the input is "
                f"complete at BNL; read its JEDI log)")
    print(f"STAGE merge {r['merge_tid']}: skim {skim_tid} brokerage-stuck -> rule {did} -> {LGD_RSE}, kill skim")
    if dry_run:
        return None
    rc, out = sh(['rucio', 'add-rule', '--lifetime', str(INPUT_RULE_LIFETIME), did, '1', LGD_RSE])
    rid = out.strip().splitlines()[-1].strip() if out.strip() else ''
    if rc != 0 or not re.fullmatch(r'[0-9a-f]{32}', rid):
        return f"{r['merge_tid']} (input rule for stuck skim {skim_tid} failed: {out.strip()[-200:]})"
    with open(HOLDS, 'a') as f:
        f.write(f"{r['merge_tid']}\t{rid}\tbrokerage-stuck skim {skim_tid}; input staged to BNL; skim killed"
                f"\t{time.strftime('%F %T')}\n")
    from pandaclient import Client
    st, out = Client.killTask(int(skim_tid))
    print(f"  input rule {rid}; killTask {skim_tid}: {st} {out}")
    return None


def release_holds(holds, rows, skim, dry_run):
    """Held merges whose input rule is OK: re-skim (next VER_TAG) once the latest skim is terminal, then drop the
    hold line. Rule not OK/REPLICATING (STUCK, gone, unreadable) -> NEEDS-HUMAN. Returns (still_held merge tids, problems)."""
    by_m = {r['merge_tid']: r for r in rows}
    keep, other, release = set(), [], []
    for m, h in holds.items():
        st = rule_state(h[1])
        r = by_m.get(m)
        last = skim[m][-1] if m in skim else None
        # STUCK = source storage unavailable (53181328 at UAM, 2026-11-25): rucio keeps retrying -> wait HOLD_STUCK_HOURS
        age = (time.time() - time.mktime(time.strptime(h[3], '%Y-%m-%d %H:%M:%S'))) / 3600
        if st == 'STUCK' and age < HOLD_STUCK_HOURS and r is not None and last is not None:
            print(f'HOLD merge {m}: input rule {h[1]} STUCK ({age:.0f} h; escalates after {HOLD_STUCK_HOURS} h)'); keep.add(m); continue
        if r and r['stage'] == 'superseded':
            print(f"HOLD merge {m}: superseded by its re-merged twin -> hold dropped, no re-skim"); release.append(m); continue
        if r and r['merge_status'] not in READY:
            print(f"HOLD merge {m}: production reopened the merge ({r['merge_status']})"); keep.add(m); continue
        if st not in ('OK', 'REPLICATING') or r is None or last is None:     # STUCK/SUSPENDED/gone/unreadable
            other.append(f"{m} (hold: input rule {h[1]} {st}{'' if r else ', merge not in bookkeeping'})")
            keep.add(m); continue
        if st != 'OK':
            print(f'HOLD merge {m}: input rule {h[1]} {st}'); keep.add(m); continue
        if r['skim_tid'] == last['skim_tid'] and r['skim_status'] in ('done', 'finished') \
                and last['submit_date'] >= h[3][:10]:
            release.append(m); continue                # re-skimmed by hand after staging; lgd takes over
        if r['skim_tid'] != last['skim_tid'] or r['skim_status'] not in ('failed', 'broken', 'exhausted', 'aborted'):
            print(f"HOLD merge {m}: input staged, waiting for skim {last['skim_tid']} to be terminal "
                  f"({r['skim_status']})"); keep.add(m); continue
        v = last['ver_tag']
        vt = f"{v.rsplit('.v', 1)[0]}.v{int(v.rsplit('.v', 1)[1]) + 1}"
        print(f'AUTOFIX merge {m}: input staged at BNL (rule {h[1]} OK) -> re-skim {vt}')
        if dry_run:
            keep.add(m); continue
        n0 = len(skim[m])
        submit(argparse.Namespace(resubmit=[m], ver_tag=vt, nfiles_per_job=2, extra=[], merge=None, limit=None,
                                  dry_run=False))
        if len(read_skim_state().get(m, [])) > n0:
            release.append(m)
        else:
            print(f'HOLD merge {m}: re-skim not submitted (see submit log), retried next pass'); keep.add(m)
    if release and not dry_run:
        lines = open(HOLDS).readlines()
        with open(HOLDS, 'w') as f:
            f.writelines(l for l in lines if l.startswith('#') or l.split('\t')[0] not in release)
        print(f"hold released: {release}")
    return keep, other


def autofix(args):
    """Mechanical recovery of SITE-SIDE skim failures: every failed job of the latest skim has a pilot error in
    SITE_ERRORS (exe code 0) -> resubmit under the next VER_TAG, excluding every site where any earlier attempt
    of this merge failed with such an error (+ AGLT2, 1 file/job once a 1104 was seen). After MAX_FAILED_ATTEMPTS
    failed attempts, or any other error -> NEEDS-HUMAN (exit 1). Seen: 1104 at AGLT2 (heavy b=0/b0-5 events,
    2026-11-09), 1150 looping jobs at MPPMU (2026-11-11), exhausted after a brokerage timeout (2026-11-11), 1235 memory at UKI-LT2-QMUL (2026-11-12,
    -> +--memory=4000, 1 file/job)."""
    rows = read_bk()
    skim = read_skim_state()
    held, other = release_holds(read_holds(), rows, skim, args.dry_run)
    skim = read_skim_state()    # re-read: release_holds may have resubmitted (else the stale aborted skim of a merge
                                # just re-skimmed is reported NEEDS-HUMAN below; happened 2026-11-15 23:42, 53184504)
    rows = [r for r in rows if r['merge_tid'] not in held]
    todo = []
    # production REOPENED a merge (finished -> running/pending) while its skim is unfinished: the skim would cover an
    # obsolete snapshot -> kill it; the whole dataset is re-skimmed once READY again (CHANGED path; 53197997, 2026-11-25)
    for r in rows:
        if r['stage'].startswith('not_ready') and r['skim_status'] in ('ready', 'pending', 'scouting', 'running'):
            print(f"KILL skim {r['skim_tid']} (merge {r['merge_tid']} reopened by production: {r['merge_status']})")
            if not args.dry_run:
                from pandaclient import Client
                print('  ', Client.killTask(int(r['skim_tid'])))
    rows = [r for r in rows if not r['stage'].startswith('not_ready')]     # nothing to fix until READY again
    # brokerage-stuck skims still pending/ready (no failed jobs; the status never turns bad on its own)
    for r in rows:
        if r['skim_status'] not in ('pending', 'ready') or 'CHANGED' in r['stage'] or r['stage'] in ('obsolete', 'superseded'):
            continue
        if skim[r['merge_tid']][-1]['skim_tid'] != r['skim_tid']:
            continue
        t = panda_task(r['skim_tid'])
        if brokerage_stuck(t):
            e = stage_input(r, r['skim_tid'], args.dry_run)
            if e:
                other.append(e)
    for r in rows:
        if r['skim_status'] not in ('failed', 'broken', 'exhausted', 'aborted'):
            continue
        if 'CHANGED' in r['stage'] or r['stage'] in ('obsolete', 'superseded'):
            continue            # re-skim path of `submit` / OBSOLETE request / replaced by a re-merged chain (never resubmit)
        lines = skim[r['merge_tid']]
        if lines[-1]['skim_tid'] != r['skim_tid']:
            continue            # already resubmitted; bookkeeping.tsv predates it (next refresh updates)
        sites, codes_all, nfail = set(), set(), 0
        latest_ok, latest_codes = False, set()
        for k, e in enumerate(lines):
            jobs = failed_jobs(e['skim_tid'])
            if not jobs:
                if k == len(lines) - 1:
                    # no failed job: e.g. 'exhausted' after a brokerage timeout (no site for the remaining files;
                    # input only at IN2P3-CC, 53550909, 2026-11-11). A user cannot retry an exhausted task
                    # (needs production role) -> FULL re-skim under the next VER_TAG; the partial output is never
                    # farmed (lgd links only done/finished skims)
                    # 2026-11-15: a plain re-skim can hit the same wall (input complete at one refusing site) ->
                    # stage the input at BNL first; release_holds re-skims once the rule is OK
                    t = panda_task(e['skim_tid'])
                    if brokerage_stuck(t):
                        latest_ok, latest_codes = None, {('brokerage', 0)}
                    elif 'reason=low_efficiency' in (t.get('errordialog') or ''):
                        # JEDI exhausts a task whose jobs are too short (CPU eff < 30 %): the light b > 12 fm events at 2 files/job
                        # (54069727, merge 53926779, 2026-12-10) -> full re-skim with LOWCPU_NFPJ files/job; never more than twice
                        latest_ok, latest_codes = 'lowcpu', {('low_efficiency', 0)}
                continue
            codes = {(j.get('piloterrorcode'), j.get('exeerrorcode')) for j in jobs}
            siteside = all(c in SITE_ERRORS and x == 0 for c, x in codes)
            nfail += 1
            if siteside:
                sites |= {j.get('computingsite') for j in jobs}
                codes_all |= {c for c, _ in codes}
            if k == len(lines) - 1:
                latest_ok = siteside
                latest_codes = codes
        if latest_ok == 'lowcpu':
            if len(lines) <= LOWCPU_MAX_SKIMS:
                v = lines[-1]['ver_tag']
                todo.append((r['merge_tid'], f"{v.rsplit('.v', 1)[0]}.v{int(v.rsplit('.v', 1)[1]) + 1}", LOWCPU_NFPJ,
                             sorted(s for s in sites if s), []))
            else:
                other.append(f"{r['merge_tid']} (skim {lines[-1]['skim_tid']} exhausted low_efficiency again after {len(lines)} skims)")
            continue
        if latest_ok is None:                          # brokerage-stuck exhausted skim -> stage input
            e = stage_input(r, lines[-1]['skim_tid'], args.dry_run)
            if e:
                other.append(e)
            continue
        if latest_ok and nfail < MAX_FAILED_ATTEMPTS:
            if 1104 in codes_all:
                sites.add('AGLT2')
            v = lines[-1]['ver_tag']
            todo.append((r['merge_tid'], f"{v.rsplit('.v', 1)[0]}.v{int(v.rsplit('.v', 1)[1]) + 1}",
                         1 if codes_all & {1104, 1235} else 2, sorted(s for s in sites if s),
                         ['--memory=4000'] if 1235 in codes_all else []))
        else:
            other.append(f"{r['merge_tid']} (skim {lines[-1]['skim_tid']} {lines[-1]['ver_tag']} {r['skim_status']}, "
                         f"{nfail} failed attempts, latest errors {sorted(latest_codes, key=str)[:4] if nfail else '?'})")
    # PARTIAL 'finished' skims (some files failed; lgd refuses to link them) -> retryTask (allowed for finished
    # user tasks) excluding the sites where files failed; <= MAX_RETRIES per skim task, logged in RETRY_LOG
    retried = collections.Counter(l.split('\t')[0] for l in open(RETRY_LOG)) if os.path.exists(RETRY_LOG) else {}
    for r in rows:
        if r['stage'] != 'skim:finished' or r['skim_status'] != 'finished':
            continue
        t = panda_task(r['skim_tid'])
        nfailed = (t.get('dsinfo') or {}).get('nfilesfailed') or 0
        if not nfailed:
            continue                                   # complete; lgd links it once the LGD rule is OK
        if retried.get(r['skim_tid'], 0) >= MAX_RETRIES:
            other.append(f"{r['merge_tid']} (skim {r['skim_tid']} finished with {nfailed} failed files, "
                         f"{retried[r['skim_tid']]} retries done)")
            continue
        jobs = failed_jobs(r['skim_tid'])
        bad_sites = sorted({j.get('computingsite') for j in jobs if j.get('computingsite')} | set(BAD_SITES))
        print(f"RETRY skim {r['skim_tid']} (merge {r['merge_tid']}): {nfailed} failed files; exclude {bad_sites}")
        if args.dry_run:
            continue
        from pandaclient import Client
        st, out = Client.retryTask(int(r['skim_tid']), newParams={'excludedSite': bad_sites} if bad_sites else None)
        # 0 = ok; 3 = 'reactivation accepted ... will be re-executed' (53702481, 2026-11-24), with the server's own text
        ok = st == 0 and isinstance(out, (tuple, list)) and (out[0] == 0 or (out[0] == 3 and 'accepted' in str(out[1])
                                                                             and 'not accepted' not in str(out[1])))
        if not ok:
            other.append(f"{r['merge_tid']} (retry of skim {r['skim_tid']} refused: {out})")
            continue
        with open(RETRY_LOG, 'a') as f:
            f.write(f"{r['skim_tid']}\t{r['merge_tid']}\t{time.strftime('%F %T')}\t{','.join(bad_sites)}\n")
    for o in other:
        print(f'NEEDS-HUMAN {o}')
    for mtid, vt, nfpj, excl, more in todo:
        print(f'AUTOFIX merge {mtid}: {vt}, nFilesPerJob {nfpj}, excludedSite {excl} {more}')
        a = argparse.Namespace(resubmit=[mtid], ver_tag=vt, nfiles_per_job=nfpj,
                               extra=([f"--excludedSite={','.join(excl)}"] if excl else []) + more,
                               merge=None, limit=None, dry_run=args.dry_run)
        submit(a)
    sys.exit(1 if other else 0)


# ------------------------------------------------------------------------------------------------
# SWITCH old -> re-merged (ATLHI-668; user 2026-11-29 "always replace old", 2026-12-09 "switch; no missed or duplicated events").
# Builds a FROZEN record for the NTP (OVERLAY_FARM_RECORD): per Pythia simul task (= one set of Pythia events) EXACTLY ONE dataset:
# the re-merged one if farmed, else the old one (old chain kept only while its re-merged replacement is not farmed). Never: OBSOLETE
# (b = 0 ip12+), old-HITS regenerated ip12+ (pile on the pre-ATLHI-668 HITS; deleted by production), held/short skims. Both
# generations of one simul task in one record would hold the SAME Pythia events (the NTP's FindPythiaDuplicates would silently
# keep the first copy) -> refused here. Lines are copied verbatim from the live / re-merged records.
def parse_record_file(path):
    out = {}
    if not os.path.exists(path):
        return out
    for line in open(path):
        if not line.strip():
            continue
        if 'MISMATCH' in line:
            raise RuntimeError(f'MISMATCH line in {path}: {line.strip()}')
        ntup = line.split(' | ')[0].strip()
        did = line.split(' | ')[1].split(' -> ')[0].strip()
        n = int(re.search(r'\|\s*(\d+) entries\b', line).group(1))
        if ntup in out:
            raise RuntimeError(f'duplicate record line for {ntup} in {path}')
        out[ntup] = dict(line=line if line.endswith('\n') else line + '\n', did=did, entries=n, path=path)
    return out


def freeze(args):
    rows = read_bk()
    stamp = open(BK_FILE).readline()
    age_h = (time.time() - os.path.getmtime(BK_FILE)) / 3600
    if age_h > 3:
        sys.exit(f'bookkeeping.tsv is {age_h:.1f} h old: run refresh first')
    skim = read_skim_state()
    mt0 = [os.path.getmtime(f) if os.path.exists(f) else 0 for f in (RECORD, RECORD_REMERGED)]
    rec_old, rec_rem = parse_record_file(RECORD), parse_record_file(RECORD_REMERGED)
    both = set(rec_old) & set(rec_rem)
    errors, info = [f'NTUP in both records: {x}' for x in sorted(both)], []
    # the refresh this freeze is based on must be clean: every warning except the KNOWN accepted EVNT overlaps (R1) blocks
    summ = open(SUMMARY).read().splitlines()
    if summ[0].split('refreshed ')[-1] != stamp.split('refreshed ')[-1].split(';')[0].strip():
        errors.append(f'summary.txt ({summ[0]}) is not from the same refresh as bookkeeping.tsv ({stamp.strip()})')
    known = {l.rstrip('\n') for l in open(KNOWN_OVERLAPS)} if os.path.exists(KNOWN_OVERLAPS) else set()
    w0 = summ.index(next(l for l in summ if l.startswith('WARNINGS (')))
    errors += [f'refresh warning: {l.strip()}' for l in summ[w0 + 1:] if l.strip() and l not in known]
    short = read_skim_short()
    by_ntup = {}
    for r in rows:
        if r['ntup'] in by_ntup:
            errors.append(f"two bookkeeping rows with NTUP {r['ntup']}")
        by_ntup[r['ntup']] = r
    farmed = {}     # merge tid -> record entry (verified)
    for rec, gen in ((rec_old, False), (rec_rem, True)):
        for ntup, e in rec.items():
            r = by_ntup.get(ntup)
            if r is None:
                errors.append(f'record line without bookkeeping row: {ntup}'); continue
            if is_remerged(r) != gen:
                errors.append(f"{ntup}: generation {'re-merged' if is_remerged(r) else 'old'} but in {os.path.basename(e['path'])}"); continue
            last = skim.get(r['merge_tid'], [None])[-1]
            if last is None or e['did'] != f"{last['outDS']}_EXT0":
                errors.append(f"{ntup}: record DID {e['did']} is not the latest skim"); continue
            if e['entries'] != int(last['aod_events']) and not short_accepted(short, last['skim_tid'], e['entries']):
                errors.append(f"{ntup}: record entries {e['entries']} != AOD events at skim {last['aod_events']}"); continue
            if r['stage'] == 'obsolete':
                if gen:
                    errors.append(f'{ntup}: OBSOLETE row in the re-merged record')
                continue            # obsolete b = 0 in the live record: never selected (below)
            farmed[r['merge_tid']] = e
    valid = [r for r in rows if r['stage'] not in ('obsolete', 'aborted')]
    groups = collections.defaultdict(list)
    for r in valid:
        if not r['simul_tid']:
            errors.append(f"merge {r['merge_tid']}: no simul task"); continue
        groups[r['simul_tid']].append(r)
    chosen, cat = [], collections.Counter()
    ev = collections.defaultdict(lambda: collections.Counter())          # cfg -> category -> events
    deficits, notes = [], []
    for st, rs in sorted(groups.items()):
        rem = [r for r in rs if is_remerged(r)]
        old = [r for r in rs if not is_remerged(r)]
        remF = [r for r in rem if r['merge_tid'] in farmed]
        oldF = [r for r in old if r['merge_tid'] in farmed and r['note'] != 'regenerated_ip12p']
        for r in old:
            if r['merge_tid'] in farmed and r['note'] == 'regenerated_ip12p':
                notes.append(f"excluded old-HITS regenerated ip12+ {r['merge_tid']} ({r['ntup']})"); cat['excluded_oldhits_ip12p'] += 1
        if len(remF) > 1 or len(oldF) > 1:
            errors.append(f"simul {st}: {len(remF)} re-merged + {len(oldF)} old farmed datasets (same events twice)"); continue
        rem_ready = [r for r in rem if r['merge_status'] in READY]
        if remF:
            r = remF[0]
            k = 'remerged_replacing_old' if [o for o in old if o['merge_status'] in READY] else 'remerged_new_statistics'
            # reference = the old twin's FARMED entries (rucio events drop to 0 once production deletes the old AOD)
            o_ev = sum(farmed[o['merge_tid']]['entries'] for o in oldF)
            n_ev = farmed[r['merge_tid']]['entries']
            if oldF and n_ev < o_ev:
                msg = f"simul {st}: re-merged {r['merge_tid']} {n_ev} ev < old {oldF[0]['merge_tid']} {o_ev} ev"
                if args.deficit == 'keep-old':
                    deficits.append(msg + ' -> OLD kept'); r = oldF[0]; k = 'old_kept_remerged_short'
                elif args.deficit == 'accept':
                    deficits.append(msg + ' -> re-merged (deficit accepted)')
                else:
                    errors.append(msg + ' (choose --deficit accept|keep-old)')
        elif oldF:
            r = oldF[0]
            if not rem:
                k = 'old_no_remerged_chain'
            elif not rem_ready:
                k = 'old_remerged_not_ready'
            else:
                k = 'old_REMERGED_READY_NOT_FARMED'
                msg = f"simul {st}: old {r['merge_tid']} kept; re-merged {[(x['merge_tid'], x['stage']) for x in rem_ready]} READY, not farmed"
                (notes if args.allow_partial_switch else errors).append(msg)
        else:
            k = 'none'
            ready = [x for x in rs if x['merge_status'] in READY]
            # allowed only when every READY chain is accounted for: held short skim (R8), superseded by a held/excluded twin,
            # or old-HITS ip12+ (never used); anything else READY but unfarmed = events silently missing -> error
            ok = all(x['stage'] == 'held:skim_short' or x['note'] == 'regenerated_ip12p' or
                     (x['stage'] == 'superseded' and all(y['stage'] == 'held:skim_short' for y in rem_ready)) for x in ready)
            if ready:
                msg = f"simul {st}: nothing farmed: {[(x['merge_tid'], 'rem' if is_remerged(x) else 'old', x['stage']) for x in rs]}"
                (notes if ok else errors).append(msg)
                k = 'none_held' if ok else 'NONE_READY_UNFARMED'
            cat[k] += 1
            continue
        if 'CHANGED' in r['stage']:
            errors.append(f"chosen {r['merge_tid']} is {r['stage']}: production changed it after the farmed skim (re-skim first)")
        aod_now = int(r['nevents_used'] or 0)      # 0 = AOD deleted by production (superseded old datasets): snapshot stands
        last_ = skim[r['merge_tid']][-1]
        ref_ = int(last_['aod_events']) if short_accepted(short, last_['skim_tid'], farmed[r['merge_tid']]['entries']) else farmed[r['merge_tid']]['entries']
        if aod_now and aod_now != ref_:
            errors.append(f"chosen {r['merge_tid']}: farmed {farmed[r['merge_tid']]['entries']} entries, production AOD now {aod_now} events")
        chosen.append(r); cat[k] += 1
        ev[r['cfg']][k] += farmed[r['merge_tid']]['entries']
    for key in ('merge_tid', 'pile_tid', 'simul_tid', 'ntup'):
        for v, n in collections.Counter(r[key] for r in chosen).items():
            if n > 1:
                errors.append(f'chosen datasets share {key} {v} ({n}x)')
    day = time.strftime('%Y%m%d')
    out = os.path.join(NTUP_DIR, f'merging-record_frozen_{day}{args.suffix}.txt')
    rep = os.path.join(BK_DIR, f'freeze_report_{day}{args.suffix}.txt')
    lines = [f'# freeze {time.strftime("%F %T %Z")} -> {out}', f'# from {stamp.strip()}',
             f'# records: {os.path.basename(RECORD)} ({len(rec_old)} lines), {os.path.basename(RECORD_REMERGED)} ({len(rec_rem)} lines)',
             f'# chosen {len(chosen)} datasets, {sum(farmed[r["merge_tid"]]["entries"] for r in chosen)} events; '
             f'per simul task: ' + ', '.join(f'{k} {v}' for k, v in sorted(cat.items())), '',
             '# per config: events by category (nominal 506000 per config = 24 (beam, pT-hat) x their EVNT share)']
    for c in sorted(ev):
        t = sum(ev[c].values())
        lines.append(f'{c:<22} total {t:>7} ({100 * t / 506000:5.1f} %) | ' + ', '.join(f'{k} {v}' for k, v in sorted(ev[c].items())))
    lines += ['', f'# re-merged with FEWER events than its old twin ({len(deficits)}):'] + ['  ' + d for d in deficits]
    lines += ['', f'# notes ({len(notes)}):'] + ['  ' + n for n in notes]
    lines += ['', f'# ERRORS ({len(errors)}):'] + ['  ' + e for e in errors]
    print('\n'.join(lines))
    if [os.path.getmtime(f) if os.path.exists(f) else 0 for f in (RECORD, RECORD_REMERGED)] != mt0:
        sys.exit('a farm record changed during freeze (lgd running?): nothing written; stop the watcher and rerun')
    if errors:
        sys.exit(f'{len(errors)} errors: nothing written')
    if args.dry_run:
        return
    if os.path.exists(out):
        sys.exit(f'{out} exists: frozen records are never overwritten (use --suffix)')
    with open(out, 'w') as f:
        for r in sorted(chosen, key=lambda r: r['ntup']):
            f.write(farmed[r['merge_tid']]['line'])
    os.chmod(out, 0o444)
    open(rep, 'w').write('\n'.join(lines) + '\n')
    print(f'wrote {out} ({len(chosen)} lines, read-only) and {rep}')


def read_bk():
    hdr, rows = None, []
    for line in open(BK_FILE):
        if line.startswith('#'):
            continue
        if hdr is None:
            hdr = line.rstrip('\n').split('\t'); continue
        rows.append(dict(zip(hdr, line.rstrip('\n').split('\t'))))
    return rows


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    sp = ap.add_subparsers(dest='cmd', required=True)
    a = sp.add_parser('refresh'); a.add_argument('--no-rucio', action='store_true')
    sp.add_parser('lgd')
    a = sp.add_parser('accept-short'); a.add_argument('--dry-run', action='store_true')
    a = sp.add_parser('autofix'); a.add_argument('--dry-run', action='store_true')
    a = sp.add_parser('submit'); a.add_argument('--dry-run', action='store_true')
    a.add_argument('--limit', type=int); a.add_argument('--merge', nargs='*')
    a.add_argument('--resubmit', nargs='*', help='merge tids whose last skim failed/broken/exhausted/aborted')
    a.add_argument('--ver-tag'); a.add_argument('--nfiles-per-job', type=int, default=2)
    a.add_argument('--extra', action='append', default=[], help='extra pathena option (repeatable), e.g. --extra=--excludedSite=X')
    a = sp.add_parser('freeze'); a.add_argument('--dry-run', action='store_true'); a.add_argument('--suffix', default='')
    a.add_argument('--deficit', choices=['error', 'accept', 'keep-old'], default='error',
                   help='a farmed re-merged dataset with FEWER events than its farmed old twin (partial re-merged merge)')
    a.add_argument('--allow-partial-switch', action='store_true',
                   help='keep old datasets whose re-merged twin is READY but not farmed yet (default: error)')
    args = ap.parse_args()
    {'refresh': refresh, 'submit': submit, 'lgd': lgd, 'autofix': autofix, 'freeze': freeze, 'accept-short': accept_short}[args.cmd](args)
