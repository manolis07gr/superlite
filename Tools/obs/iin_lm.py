#!/usr/bin/env python3
# One line-measurement method for the IIn flash lines, the same for model and observed spectra
# (CSM_PHYSICS.md, IIn line measurement). For each feature: a straight continuum fitted by least
# squares to line-free windows on both sides, outside the electron-scattering wings (|v| > 3000 km/s
# for Halpha); the feature integrated over a fixed window at the native resolution (no smoothing):
# EW = int (f/c - 1) dl [A, emission > 0] and line flux = int (f - c) dl. N III and He II share the
# continuum of the blend and are fixed partitions of it (in 1998S the two are not separable).
# The windows were chosen on SN 1998S at MJD 50877 (flat continuum 4450-4580, 4770-4825 A) and
# checked on the line-masked formal integrals (in_fi_mask), which give the part of each model
# value that is not the line's own emission (electron-scattered light carried by the MC J).
#   usage: iin_lm.py SPEC [SPEC ...]
#   SPEC: path to output.fi_spectrum | run dir (MC, mean of output.flx_luminos iterations; dir:N for
#         the last N, dir:a-b for iterations a..b) | 2-column text file | 98S:<mjd> (iin_lines.sn98s)
import sys, numpy as np
sys.path.insert(0, __file__.rsplit('/', 1)[0])
from iin_lines import read_sl, sn98s
feats = [  # name, integration window [A], continuum windows [A]
    ('NIII4640', (4615, 4660), [(4450, 4580), (4770, 4825)]),
    ('HeII4686', (4670, 4710), [(4450, 4580), (4770, 4825)]),
    ('blend4660', (4590, 4730), [(4450, 4580), (4770, 4825)]),
    ('Hbeta', (4830, 4895), [(4780, 4825), (4900, 4960)]),
    ('CIII5696', (5675, 5720), [(5600, 5660), (5730, 5770)]),
    ('HeI5876', (5840, 5920), [(5760, 5820), (5930, 5990)]),
    ('Halpha', (6497, 6628), [(6380, 6470), (6650, 6710)])]
def mc(d, sel=None):
    g = np.array(open(d+'/output.flx_grid').read().split('\n')[1].split(), float)*1e8
    R = [np.array(l.split(), float) for l in open(d+'/output.flx_luminos') if l.strip()]
    if sel is None: R = R[-1:]
    elif '-' in sel: a, b = map(int, sel.split('-')); R = R[a-1:b]
    else: R = R[-int(sel):]
    return 0.5*(g[1:]+g[:-1]), np.mean(R, 0)/np.diff(g)
def load(p):
    if p.startswith('98S:'): return sn98s(p[4:])
    d, _, sel = p.partition(':')
    if d.endswith('fi_spectrum'): return read_sl(d)
    if d.endswith('.txt'): a = np.loadtxt(d); return a[:, 0], a[:, 1]
    return mc(d, sel or None)
def measure(l, f):
    e = np.r_[1.5*l[0]-0.5*l[1], 0.5*(l[1:]+l[:-1]), 1.5*l[-1]-0.5*l[-2]]; dl = np.diff(e)
    out = []
    for name, (a, b), cw in feats:
        k = np.zeros(len(l), bool)
        for x, y in cw: k |= (l > x)&(l < y)
        if l[0] > cw[0][0] or l[-1] < cw[-1][1]: out.append((np.nan, np.nan)); continue
        p = np.polyfit(l[k], f[k], 1); c = np.polyval(p, l); m = (l > a)&(l < b)
        out.append((np.sum((f[m]/c[m]-1)*dl[m]), np.sum((f[m]-c[m])*dl[m])))
    return out
if __name__ == '__main__':
    rows = [(p, measure(*load(p))) for p in sys.argv[1:]]
    w = max(len(p) for p, _ in rows)+2
    print('EW [A]'.ljust(w)+''.join('%11s' % n for n, _, _ in feats))
    for p, r in rows: print(p.ljust(w)+''.join('%11.2f' % x[0] for x in r))
    print('line flux [spectrum units x A]'.ljust(w))
    for p, r in rows: print(p.ljust(w)+''.join('%11.3e' % x[1] for x in r))
