#!/usr/bin/env python3
"""Rank the Pb+Pb mu4 turn-on forms from the per-unit summaries of fit_pbpb_mu4_forms.cxx
(docs/tracking/pbpb_overlay_full_efficiencies.md step 4, Physics Procedure 3c).

Per (sample, form), over all units (charge x 0.1 q*eta x centrality):
  abn_units   units with >= 3 abnormal points (|F/y-1| > 1 % and > 2.5 sigma)  -- the pp D36/D41 criterion (primary)
  abn_pts     abnormal points (2.5 sigma), fail3 points (> 3 sigma)
  chi2/ndf    summed chi2 / summed ndf, and the median per-unit chi2/ndf
  unconv      units whose fit did not converge (status != 0)
  at_lim      units with >= 1 parameter at a limit
  kinks       D42 audit: step turn-on (w < 0.05) / F > 1 cap / |dlnF/dlnpT|(60) > 0.05
Ranking key (same order of criteria the pp study used, R14/R15): abn_units, then kinks total, then abn_pts, then sum chi2.
Usage: rank_pbpb_mu4_forms.py SUMMARY_DIR [SUMMARY_DIR ...]  -> prints one table per dir + a combined ranking.
Writes <dir>/form_ranking.txt next to the summaries.
"""
import sys, os, glob, statistics

def read(path):
    rows = []
    for ln in open(path):
        if ln.startswith('#') or not ln.strip():
            continue
        f = ln.split()
        rows.append(dict(ctr=f[0], chg=f[1], qlo=float(f[2]), qhi=float(f[3]), npts=int(f[4]), chi2=float(f[5]),
                         ndf=int(f[6]), st=int(f[7]), abn=int(f[8]), f3=int(f[9]), lim=f[10],
                         step=int(f[11]), cap=int(f[12]), hold=int(f[13])))
    return rows

def metrics(rows):
    ok = [r for r in rows if r['st'] != -99]
    m = dict(units=len(rows))
    m['abn_units'] = sum(r['abn'] >= 3 for r in ok)
    m['abn_pts'] = sum(max(r['abn'], 0) for r in ok)
    m['fail3'] = sum(max(r['f3'], 0) for r in ok)
    m['chi2'] = sum(r['chi2'] for r in ok)
    m['ndf'] = sum(r['ndf'] for r in ok)
    m['med'] = statistics.median([r['chi2'] / r['ndf'] for r in ok if r['ndf'] > 0]) if ok else 0.
    m['unconv'] = sum(r['st'] != 0 for r in rows)
    m['at_lim'] = sum(r['lim'] != '-' for r in ok)
    m['step'] = sum(r['step'] for r in ok); m['cap'] = sum(r['cap'] for r in ok); m['hold'] = sum(r['hold'] for r in ok)
    m['kinks'] = m['step'] + m['cap'] + m['hold']
    return m

def key(m):
    return (m['abn_units'], m['kinks'], m['abn_pts'], m['chi2'])

def table(title, res):
    out = [title, f"{'form':28s} {'abnU':>5s} {'abnP':>5s} {'f3P':>5s} {'chi2/ndf':>9s} {'med':>6s} {'unconv':>6s} {'atlim':>5s} {'step/cap/hold':>13s}"]
    for form, m in sorted(res.items(), key=lambda kv: key(kv[1])):
        out.append(f"{form:28s} {m['abn_units']:5d} {m['abn_pts']:5d} {m['fail3']:5d} {m['chi2']/max(m['ndf'],1):9.3f} {m['med']:6.2f} "
                   f"{m['unconv']:6d} {m['at_lim']:5d} {m['step']:4d}/{m['cap']:3d}/{m['hold']:3d}")
    return '\n'.join(out)

combined = {}
for d in sys.argv[1:]:
    res = {}
    for p in sorted(glob.glob(os.path.join(d, '*_summary.txt'))):
        form = os.path.basename(p)[:-len('_summary.txt')]
        res[form] = metrics(read(p))
        c = combined.setdefault(form, {k: 0 for k in res[form]})
        for k, v in res[form].items():
            if k != 'med':
                c[k] += v
    t = table(f"== {d}", res)
    print(t + '\n')
    open(os.path.join(d, 'form_ranking.txt'), 'w').write(t + '\n')
for c in combined.values():
    c['med'] = float('nan')
if len(sys.argv) > 2:
    print(table("== COMBINED (sum over the samples above; med not combined)", combined))
