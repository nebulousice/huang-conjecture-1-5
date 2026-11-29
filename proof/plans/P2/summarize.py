"""Summarise rsd_survey output: python summarize.py survey_s*.jsonl"""
import sys, json, collections
import numpy as np

recs = []
for fn in sys.argv[1:]:
    for line in open(fn):
        try:
            recs.append(json.loads(line))
        except Exception:
            pass
st = collections.defaultdict(lambda: dict(shapes=0, err=0, pairs=0, adj=0, a2err=0, rsdA=0, zc_bad=0, chi_neg=0,
                                          gap=np.inf, gapadj=np.inf, srel=np.inf, chi=np.inf, B=0, rsdB=0, upB_bad=0,
                                          gapB=np.inf, nbad=0, Berr=0, lift=0.0, worst=None))
fails = []
agree = []
for r in recs:
    s = st[r['stratum']]
    s['shapes'] += 1
    if 'error' in r:
        s['err'] += 1
        continue
    for p in r['pairs']:
        if 'A2' not in p:
            s['a2err'] += 1
            continue
        a = p['A2']
        s['pairs'] += 1
        s['lift'] = max(s['lift'], a['lift_res'])
        if a['rsd_fail']:
            s['rsdA'] += 1; fails.append(('A2', r['id'], r['stratum'], p['pair'], p['delta'], a['rsd_fail']))
        if a['adjacent']:
            s['adj'] += 1
            if a['zeros_max'] != 1 or a['zeros_min'] != 1:
                s['zc_bad'] += 1; fails.append(('A2-zeros', r['id'], r['stratum'], p['pair'], a['zeros_min'], a['zeros_max']))
            if a['chi_min_scaled'] is not None:
                if a['chi_min_scaled'] <= 0:
                    s['chi_neg'] += 1
                s['chi'] = min(s['chi'], a['chi_min_scaled'])
            if a['gap_min'] < s['gapadj']:
                s['gapadj'] = a['gap_min']
        if a['gap_min'] < s['gap']:
            s['gap'] = a['gap_min']; s['worst'] = (r['id'], p['pair'], round(p['delta'] / np.pi, 5))
        s['srel'] = min(s['srel'], a['sin_margin_rel'])
        if 'B_error' in p:
            s['Berr'] += 1
        if 'B' in p:
            b = p['B']
            s['B'] += 1
            s['nbad'] += b['nbad']
            if b['rsd_fail']:
                s['rsdB'] += 1; fails.append(('B', r['id'], r['stratum'], p['pair'], p['delta'], b['rsd_fail'], b['nS']))
            if a['adjacent'] and (b['up_min'] != 1 or b['up_max'] != 1):
                s['upB_bad'] += 1; fails.append(('B-Up', r['id'], r['stratum'], p['pair'], b['up_min'], b['up_max']))
            s['gapB'] = min(s['gapB'], b['gap_min'])
            agree.append((a['gap_min'], b['gap_min'], a['adjacent']))
tot = collections.Counter()
print(f"{'stratum':10s} {'shapes':>6s} {'err':>4s} {'pairs':>6s} {'adj':>5s} {'A2err':>5s} {'RSDfailA2':>9s} {'zeros!=1':>8s} "
      f"{'chi<=0':>6s} {'gapA2min':>9s} {'gapAdj':>8s} {'sinrel':>7s} {'chi*(1+e^t)':>11s} {'Bpairs':>6s} {'RSDfailB':>8s} "
      f"{'UpB!=1':>6s} {'gapBmin':>8s} {'Berr':>4s} {'liftres':>8s}  worst gap (id, pair, delta/pi)")
for k in sorted(st):
    s = st[k]
    print(f"{k:10s} {s['shapes']:6d} {s['err']:4d} {s['pairs']:6d} {s['adj']:5d} {s['a2err']:5d} {s['rsdA']:9d} {s['zc_bad']:8d} "
          f"{s['chi_neg']:6d} {s['gap']:9.4f} {s['gapadj']:8.4f} {s['srel']:7.4f} {s['chi']:11.4f} {s['B']:6d} {s['rsdB']:8d} "
          f"{s['upB_bad']:6d} {s['gapB']:8.4f} {s['Berr']:4d} {s['lift']:8.1e}  {s['worst']}")
    for f in ['shapes', 'err', 'pairs', 'adj', 'a2err', 'rsdA', 'zc_bad', 'chi_neg', 'B', 'rsdB', 'upB_bad', 'Berr']:
        tot[f] += s[f]
print("TOTAL", dict(tot))
if agree:
    ag = np.array([(x, y) for x, y, _ in agree])
    rel = np.abs(ag[:, 0] - ag[:, 1]) / ag[:, 1]
    print(f"A2 vs B gap (different definitions: same level curve vs same circle): median rel diff {np.median(rel):.3f}, "
          f"90% {np.quantile(rel, 0.9):.3f}, max {rel.max():.3f}; min gap A2 {ag[:,0].min():.4f}, B {ag[:,1].min():.4f}")
print("FLAGS:", len(fails))
for f in fails[:60]:
    print("  ", f)
secs = [r.get('sec', 0) for r in recs]
print("records", len(recs))
