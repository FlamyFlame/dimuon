#!/usr/bin/env python3
"""INDEPENDENT audit of a FROZEN switched farm record of the Pb+Pb-2024 HIJING-overlay FULL sample (shares no code with
overlay_full_bookkeeping.py; reads neither bookkeeping.tsv nor skim_state.tsv). Needs `lsetup panda rucio` + proxy.
Tracking doc: Analysis/docs/tracking/hijing_overlay_pbpb24_full_sample_skim.md (R9, switch).

Usage: python3 overlay_full_freeze_audit.py <frozen record basename> [--recount N]

Checks, from PanDA + rucio + the farm only:
  A every line: merge tid unique; NTUP config tag (vtx z, b) == the pile task's HIJING HITS (b token, s-tag -> z);
    farm links part01..NN exist, NN == rucio file count of the DID, link targets == the DID's files, no target twice
  B one dataset per Pythia simul task (merge -> pile -> simul parent chain): no Pythia event set twice
  C generation: pile HITS re-merged (`..._s4688_s4688`) or old; b > 12 fm lines must be re-merged (no b = 0, no old-HITS)
  D completeness of the switch: an OLD line is allowed only if NO done/finished re-merged merge of the same simul task exists
    in rucio/PanDA (every e8599 merge.AOD of the line's DSID is walked to its simul task) -> otherwise the switch missed it
  E entries: record entries == rucio events of the merge AOD (when the AOD still exists; else reported as deleted);
    --recount N: N random datasets recounted through xrootd (TChain over the LGD replicas)
Exit 1 on any problem."""
import collections, concurrent.futures as cf, glob, os, random, re, subprocess, sys, time
from rucio.client import Client as RC
from pandaclient import Client as P

D = '/usatlas/u/yuhanguo/usatlasdata/pythia_fullsim_hijing_overlay_full_sample/'
STAG_Z = {'s4684': '-71_2', 's4685': '-28_5', 's4683': '-4_8', 's4686': '18_9', 's4687': '61_6'}
HITS_B = {'ip0_5': '0_5', 'op5_9': '5_9', 'ip9_12': '9_12', 'ip12p': '12p'}
FIRST_VALID_IP12P = 53867003   # = OverlayPbPb24FirstValidIp12pTid() (FullSimSampleType.h): lowest re-merged ip12+ merge
rc = RC()
bad, info = [], []


def task(tid, tries=6):
    for i in range(tries):
        try:
            st, out = P.get_task_details_json(int(tid))
            if st == 0 and out[0] and isinstance(out[1], dict):
                return out[1]
        except Exception:
            pass
        time.sleep(5 * (i + 1))
    raise RuntimeError(f'PanDA query failed {tid}')


def pile_hits(tid):
    st, tp = P.getTaskParamsMap(int(tid))
    h = [j.get('dataset') for j in tp.get('jobParameters', []) if 'Hijing' in (j.get('dataset') or '')]
    if len(h) != 1:
        raise RuntimeError(f'pile {tid}: HIJING inputs {h}')
    return h[0]


def chain(merge_tid):
    m = task(merge_tid)
    p = task(m['parent_tid'])
    s = task(p['parent_tid'])
    if (m['processingType'], p['processingType'], s['processingType']) != ('merge', 'pile', 'simul'):
        raise RuntimeError(f"merge {merge_tid}: chain types {m['processingType']},{p['processingType']},{s['processingType']}")
    return dict(merge=int(merge_tid), status=m['status'], pile=int(p['jediTaskID']), simul=int(s['jediTaskID']),
                hits=pile_hits(p['jediTaskID']))


def remerged(hits):
    return bool(re.search(r'\.merge\.HITS\.e\d+_s\d+_s4688_s4688', hits))


rec_name = sys.argv[1]
recount = int(sys.argv[sys.argv.index('--recount') + 1]) if '--recount' in sys.argv else 0
lines = [l for l in open(D + rec_name) if l.strip()]
recs = []
for l in lines:
    f = l.split(' | ')
    ntup = f[0].strip()
    m = re.match(r'Pythia_5p36TeV_(\w\w)_hQCD_DiMu_(pTH\d+_\d+)\.FullSimHIJINGOverlayPbPb24\.vtxz(\S+)mm_b(\S+)fm\.tid(\d+)\.NTUP\.root$', ntup)
    if not m:
        bad.append(f'unparsable NTUP name {ntup}'); continue
    recs.append(dict(ntup=ntup, beam=m.group(1), slice=m.group(2), z=m.group(3), b=m.group(4), merge=int(m.group(5)),
                     did=f[1].split(' -> ')[0].strip(), nparts=int(re.search(r'part01-(\d+)', f[1]).group(1)),
                     entries=int(re.search(r'(\d+) entries', f[3]).group(1))))
for k, n in collections.Counter(r['merge'] for r in recs).items():
    if n > 1: bad.append(f'merge tid {k} {n}x')
print(f'{rec_name}: {len(recs)} lines, {sum(r["entries"] for r in recs)} entries', flush=True)

with cf.ThreadPoolExecutor(8) as ex:
    chains = dict(zip([r['merge'] for r in recs], ex.map(chain, [r['merge'] for r in recs])))
for r in recs:
    c = chains[r['merge']]
    r.update(c)
    hm = re.search(r'Hijing_PbPb_UCC_Flow_JJFV6_(\w+?)\.merge\.HITS\.e\d+_(s\d+)_', c['hits'])
    if not hm or HITS_B.get(hm.group(1)) != r['b'] or STAG_Z.get(hm.group(2)) != r['z']:
        bad.append(f"A {r['ntup']}: pile HITS {c['hits']} does not match config z {r['z']} b {r['b']}")
    if c['status'] not in ('done', 'finished'):
        bad.append(f"A {r['ntup']}: merge status now {c['status']}")
    r['gen'] = 'remerged' if remerged(c['hits']) else 'old'
    if r['b'] == '12p' and (r['gen'] != 'remerged' or r['merge'] < FIRST_VALID_IP12P):
        bad.append(f"C {r['ntup']}: b > 12 fm line is not a re-merged regenerated chain ({c['hits']})")
for k in ('simul', 'pile'):
    for v, n in collections.Counter(r[k] for r in recs).items():
        if n > 1: bad.append(f'B {n} lines share {k} task {v}: {[x["ntup"] for x in recs if x[k] == v]}')

# links + rucio files
for r in recs:
    links = sorted(glob.glob(D + r['ntup'][:-len('.root')] + '.part*.root'))
    files = {x['name'] for x in rc.list_files('user.yuhang', r['did'])}
    tg = [os.path.basename(os.readlink(x)) for x in links]
    want = [D + r['ntup'][:-len('.root')] + f'.part{i:02d}.root' for i in range(1, r['nparts'] + 1)]
    if links != want or len(files) != r['nparts'] or set(tg) != files or len(set(tg)) != len(tg):
        bad.append(f"A {r['ntup']}: links {len(links)} record parts {r['nparts']} rucio files {len(files)}")
alltg = collections.Counter(os.readlink(x) for r in recs for x in glob.glob(D + r['ntup'][:-len('.root')] + '.part*.root'))
bad += [f'A link target used {n}x: {t}' for t, n in alltg.items() if n > 1]

# D: completeness -- every done/finished re-merged merge of the record's DSIDs, walked to its simul task
names = []
for d in range(802758, 802782):
    names += list(rc.list_dids('mc23_5p36TeV', {'name': f'mc23_5p36TeV.{d}.*.merge.AOD.e8599_s*_r*_r17855_tid*'}, did_type='dataset'))
tids = sorted({int(re.search(r'_tid(\d+)_', n).group(1)) for n in names})
print(f'D: walking {len(tids)} e8599 merge.AOD datasets to their simul tasks', flush=True)


def safe_chain(t):
    err = None
    for i in range(3):
        try:
            return chain(t)
        except Exception as e:
            err = str(e)
            time.sleep(10 * (i + 1))
    try:
        st = task(t)['status']
    except Exception:
        st = '?'
    return dict(merge=t, error=err, status=st)


with cf.ThreadPoolExecutor(8) as ex:
    allc = list(ex.map(safe_chain, tids))
errs = [c for c in allc if 'error' in c]
# an unresolvable chain would drop out of the completeness check -> only an ABORTED merge may be unresolvable
info += [f"D aborted merge, chain not walkable: {c['merge']}" for c in errs if c['status'] == 'aborted']
bad += [f"D chain not resolvable ({c['status']}): {c['merge']}: {c['error'][:160]}" for c in errs if c['status'] != 'aborted']
rem_ready = collections.defaultdict(list)
for c in allc:
    if 'error' not in c and c['status'] in ('done', 'finished') and remerged(c['hits']):
        rem_ready[c['simul']].append(c['merge'])
in_rec = {r['simul']: r for r in recs}
for r in recs:
    if r['gen'] == 'old' and rem_ready.get(r['simul']):
        bad.append(f"D OLD line {r['ntup']} although re-merged merge(s) {rem_ready[r['simul']]} of simul {r['simul']} are done/finished")
# allowance: the HELD short skims of skim_short.tsv (R8; listed explicitly so every exception is visible)
SHORT = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'run_pythia_fullsim_HIJING_overlay', 'pbpb24_full_sample', 'skim_short.tsv')
held = {int(l.split('\t')[0]) for l in open(SHORT) if l.strip() and l.rstrip('\n').split('\t')[-1] == 'held'} if os.path.exists(SHORT) else set()
# accepted short skims (b > 12 fm, user 2026-12-14): farmed with the NTUP count < AOD events (skim outDS_EXT0 -> entries)
accepted = {x[2]: int(x[3]) for x in (l.rstrip('\n').split('\t') for l in open(SHORT) if l.strip())
            if len(x) > 6 and x[6] == 'accepted' and '_b12pfm' in x[2]} if os.path.exists(SHORT) else {}
missing = {s: m for s, m in rem_ready.items() if s not in in_rec}
for s, m in sorted(missing.items()):
    if set(m) <= held:
        info.append(f'D simul {s}: re-merged {m} HELD (short skim, R8), not in the record')
    else:
        bad.append(f'D simul {s}: re-merged done/finished merge(s) {m} have NO line in the record')
info.append(f'D re-merged done/finished simul tasks: {len(rem_ready)}; in the record {len(rem_ready) - len(missing)}')

# E: entries vs rucio AOD events now
aod_names = {int(re.search(r'_tid(\d+)_', n).group(1)): n for n in names}
for r in recs:
    n = aod_names.get(r['merge'])
    if not n:
        info.append(f"E AOD of {r['merge']} not in rucio (deleted)"); continue
    md = rc.get_metadata('mc23_5p36TeV', n)
    if md['events'] != r['entries'] and not (r['did'] in accepted and accepted[r['did']] == r['entries'] < md['events']):
        bad.append(f"E {r['ntup']}: record {r['entries']} vs rucio AOD events {md['events']}")
if recount:
    random.seed(20261209)
    for r in random.sample(recs, min(recount, len(recs))):
        urls = [l.strip() for l in subprocess.run(['rucio', 'list-file-replicas', '--rse', 'BNL-OSG2_LOCALGROUPDISK', '--pfns',
                '--protocols', 'root', f"user.yuhang:{r['did']}"], capture_output=True, text=True).stdout.splitlines() if l.startswith('root://')]
        code = ('TChain c("HeavyIonD3PD"); ' + ' '.join(f'c.Add("{u}");' for u in urls) + ' printf("N=%lld\\n", c.GetEntries());')
        o = subprocess.run(['root', '-l', '-b', '-q', '-e', code], capture_output=True, text=True, timeout=1800).stdout
        m = re.search(r'N=(\d+)', o)
        if not m or int(m.group(1)) != r['entries']:
            bad.append(f"E recount {r['ntup']}: {m.group(1) if m else o[-200:]} vs record {r['entries']}")
        else:
            info.append(f"E recount ok {r['merge']}: {r['entries']}")

g = collections.Counter((r['b'], r['gen']) for r in recs)
ge = collections.Counter()
for r in recs: ge[(r['b'], r['gen'])] += r['entries']
print('per (b, generation): ' + ', '.join(f'{k}: {g[k]} datasets {ge[k]} ev' for k in sorted(g)))
for i in info: print('INFO ' + i)
print(f'PROBLEMS {len(bad)}')
for b in bad: print('  ' + b)
sys.exit(bool(bad))
