#!/usr/bin/env python3
"""Independent audit of the Pb+Pb-2024 HIJING-overlay FULL farm (no code shared with overlay_full_bookkeeping.py; needs
`lsetup rucio`, proxy). Checks: every record = the latest skim of a distinct merge tid, record entries = AOD events in
rucio NOW = AOD events at skim time; farm links = exactly the files of the skim's _EXT0 dataset (none missing, none twice,
none without a record), and every file's input-AOD coverage through the PanDA file table (each AOD file `finished` once,
AOD file list = rucio list). Then: which READY merges (bookkeeping.tsv) are not farmed. Exit 1 on any problem."""
import collections, concurrent.futures as cf, glob, os, re, sys
from rucio.client import Client
from pandaclient import Client as P
D = '/usatlas/u/yuhanguo/usatlasdata/pythia_fullsim_hijing_overlay_full_sample/'
BK = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'run_pythia_fullsim_HIJING_overlay', 'pbpb24_full_sample')
bad = []
sk = {}
for l in open(f'{BK}/skim_state.tsv'):
    if l.strip() and not l.startswith('#'):
        m, t, v, d, nf, ev, aod, out = l.rstrip('\n').split('\t'); sk[m] = (t, int(ev), aod, out)
rec = {}
# both generations: the live record (old) and the re-merged replacement record (ATLHI-668); a merge tid in both = error
for l in [x for rf in ('merging-record.txt', 'merging-record_remerged.txt') if os.path.exists(D + rf) for x in open(D + rf)]:
    if not l.strip(): continue
    ntup, rest = l.split(' | ')[0], l.split(' | ')
    m = re.search(r'\.tid(\d+)\.NTUP', ntup).group(1)
    if m in rec: bad.append(f'duplicate record {m}')
    rec[m] = (ntup, rest[1].split(' -> ')[0].strip(), int(re.search(r'part01-(\d+)', rest[1]).group(1)), int(re.match(r'(\d+) entries', rest[3].strip()).group(1)))
links = collections.defaultdict(dict)
for p in glob.glob(D + '*.NTUP.part*.root'):
    links[re.search(r'\.tid(\d+)\.NTUP', p).group(1)][os.path.basename(p)] = os.readlink(p)
tg = collections.Counter(t for d in links.values() for t in d.values())
bad += [f'link target used {n}x: {t}' for t, n in tg.items() if n > 1]
bad += [f'links without record: {m}' for m in links if m not in rec]
# obsolete (b = 0) chains must never be farmed
L = [l.rstrip('\n').split('\t') for l in open(f'{BK}/bookkeeping.tsv') if not l.startswith('#')]
R = [dict(zip(L[0], r)) for r in L[1:]]
obs = {r['merge_tid'] for r in R if r['stage'] == 'obsolete'}
bad += [f'OBSOLETE merge farmed: {m}' for m in rec if m in obs]
c = Client()
SHORT_ACC = {}
if os.path.exists(f'{BK}/skim_short.tsv'):
    for l in open(f'{BK}/skim_short.tsv'):
        x = l.rstrip('\n').split('\t')
        if len(x) > 6 and x[6] == 'accepted' and '_b12pfm' in x[2]: SHORT_ACC[x[1]] = int(x[3])


def check(m):
    out = []
    ntup, did, npart, n = rec[m]
    t, ev, aod, outds = sk[m]
    if did != outds + '_EXT0': out.append(f'{m}: record DID {did} is not the latest skim {outds}')
    md = c.get_metadata('mc23_5p36TeV', aod)
    acc = SHORT_ACC.get(t)       # accepted short skim (b > 12 fm, R8, user 2026-12-14): NTUP = the accepted count < AOD
    if not ((n == ev or (acc is not None and n == acc < ev)) and ev == md['events']): out.append(f"{m}: entries {n}, AOD at skim {ev}, AOD now {md['events']}")
    if md['is_open']: out.append(f'{m}: AOD dataset still open')
    fl = {f['name'] for f in c.list_files('user.yuhang', did)}
    tl = [os.path.basename(x) for x in links[m].values()]
    if len(tl) != npart or len(tl) != len(set(tl)) or set(tl) != fl: out.append(f'{m}: links {len(tl)} record {npart} rucio {len(fl)}')
    if any(f'.tid{m}.' not in b for b in links[m]): out.append(f'{m}: link name')
    st, ds = P.get_files_in_datasets(int(t))
    inp = [f for x in ds if aod in x['dataset']['name'] for f in x['files']]
    lf = collections.Counter(f['lfn'] for f in inp)
    want = {f['name'] for f in c.list_files('mc23_5p36TeV', aod)}
    if set(lf) != want or max(lf.values()) > 1 or any(f['status'] != 'finished' for f in inp):
        out.append(f"{m}: skim {t} input files {len(lf)}/{len(want)}, statuses {collections.Counter(f['status'] for f in inp)}")
    return out, n


tot = 0
with cf.ThreadPoolExecutor(6) as ex:
    for o, n in ex.map(check, sorted(rec)):
        bad += o; tot += n
ready = [r for r in R if r['stage'] not in ('obsolete', 'aborted') and r['merge_status'] in ('done', 'finished')]
miss = [r for r in ready if r['merge_tid'] not in rec]
print(f'farmed {len(rec)} merges, {tot} events, {sum(len(x) for x in links.values())} links')
print(f"READY valid merges {len(ready)} ({sum(int(r['nevents_used']) for r in ready)} events); not farmed {len(miss)} "
      f"({sum(int(r['nevents_used']) for r in miss)} events), of which never submitted: {[r['merge_tid'] for r in miss if r['merge_tid'] not in sk]}")
print(f'PROBLEMS {len(bad)}')
for b in bad: print('  ' + b)
sys.exit(bool(bad))
