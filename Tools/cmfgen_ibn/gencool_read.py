#!/usr/bin/env python3
"""Read CMFGEN's GENCOOL (blocks of 10 depths; per-level rows of the bound-free
terms summed) into {section: array(ND)}. usage: gencool_read.py GENCOOL [v1 v2 ...]
prints the process x species table at the depths nearest the given velocities."""
import re, sys
import numpy as np

def read(fn):
    sec = {}
    cur = None; blk = []; nblk = -1; rows = {}
    for l in open(fn):
        s = l.strip()
        if not s: continue
        if re.match(r'^-?\d', s):
            if cur is None: continue
            vals = [float(re.sub(r'(\d)([-+]\d{3})$', r'\1E\2', x)) for x in s.split()]
            rows.setdefault((cur, nblk), []).append(vals)
        else:
            cur = re.sub(r'\s*\[.*$', '', s).strip()
            if cur == 'Depth': nblk += 1
    out = {}
    for (name, b), r in rows.items():
        if name == 'Depth': continue
        r = np.array(r)
        out.setdefault(name, {})[b] = r.sum(axis=0) if len(r) > 1 else r[0]
    return {k: np.concatenate([v[b] for b in sorted(v)]) for k, v in out.items()}

if __name__ == '__main__':
    d = read(sys.argv[1])
    v = d['Velocity']
    for vv in map(float, sys.argv[2:]):
        i = int(np.argmin(abs(v - vv)))
        print('\n# depth %d  v %.1f km/s  T %.0f K  ne %.3e' % (i + 1, v[i], 1e4 * d['Temperature'][i], d['Electron Density'][i]))
        sp = {}
        for k in d:
            m = re.match(r'(\S+) (Bound-Free Cooling|Collisional Cooling|\(ion\) Free-Free Cooling)', k)
            if m:
                ion, pr = m.group(1), {'Bound-Free Cooling': 'bf', 'Collisional Cooling': 'coll', '(ion) Free-Free Cooling': 'ff'}[m.group(2)]
                sp.setdefault(ion, {})[pr] = d[k][i]
        tot = {p: sum(s.get(p, 0) for s in sp.values()) for p in ['bf', 'coll', 'ff']}
        print('totals: bf %.3e  coll %.3e  ff %.3e  sum %.3e | shock %.3e  decay %.3e  net %.3e (%.2f%%)' % (
            tot['bf'], tot['coll'], tot['ff'], sum(tot.values()), d['Shock Power Term'][i],
            d['Radiative decay heating term'][i], d['Net Cooling Rate'][i], d['Net Cooling as percentage of total.'][i]))
        for ion in sorted(sp, key=lambda x: -sum(abs(y) for y in sp[x].values())):
            s = sp[ion]
            if sum(abs(y) for y in s.values()) < 1e-3 * sum(abs(y) for y in tot.values()): continue
            print('  %-7s bf %10.3e  coll %10.3e  ff %10.3e' % (ion, s.get('bf', 0), s.get('coll', 0), s.get('ff', 0)))
