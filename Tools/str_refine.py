#!/usr/bin/env python3
# This file is part of SuperLite. SuperLite is released under the terms of the GNU GPLv3, see COPYING.
"""Split chosen cells of an input.str into n sub-cells each, conserving each
parent cell's mass, for a resolution test of a thin layer (e.g. the cold
dense shell of a CSM model) on an otherwise unchanged structure.

usage: str_refine.py in.str out.str --cells A-B --n N [--raw modelA_<epoch>_raw.npz]

The cells A..B (1-based, inclusive) are split into N sub-cells of equal
radial width.  Every other row is copied unchanged.  Inside a parent:
- mass: without --raw, uniform density (mass in proportion to volume); with
  --raw, in proportion to the raw density profile at the sub-cell centres
  (Tools/dessart, extracted from Dessart et al. 2016, Fig. 3).  Either way
  the sub-cell masses sum to the parent's (checked).
- velocity: the parent's edge values at its edges; at the inner sub-edges
  linear in r between them, or the raw velocity profile with --raw.
- rad_temp, temp: the parent's, or the raw T at the sub-cell centres with
  --raw.
- lum (L(r) at the inner edge, the lumg source): linear in r between the
  parent's inner edge and the next cell's inner edge, so the injection per
  parent is unchanged.
- composition: the parent's.
A warm start (in_nltex_init) on the refined grid maps a saved state by the
exterior mass coordinate; nltex_state_refine.py gives the sub-cells their
parent's state instead.  The damping history (output.nltex_dmp_*) is per
cell index and must not be carried to the refined grid.
"""
import sys
import numpy as np


def read_str(p):
    lines = open(p).read().split('\n')
    head = lines[:3]
    rows = [l for l in lines[3:] if l.strip()]
    a = np.array([[float(x) for x in l.split()] for l in rows])
    return head, a


def main():
    a = sys.argv
    if len(a) < 3 or '--cells' not in a or '--n' not in a:
        sys.exit(__doc__)
    fin, fout = a[1], a[2]
    c1, c2 = (int(x) for x in a[a.index('--cells') + 1].split('-'))
    n = int(a[a.index('--n') + 1])
    raw = np.load(a[a.index('--raw') + 1]) if '--raw' in a else None
    head, s = read_str(fin)
    ncell = s.shape[0]
    if not (1 <= c1 <= c2 <= ncell) or n < 2:
        sys.exit('str_refine: bad --cells or --n')
    hd = head[1].split()
    if int(hd[1]) != ncell:
        sys.exit('str_refine: header cell count %s, rows %d' % (hd[1], ncell))
    if raw is not None:
        def prof(kr, ky):
            o = np.argsort(raw[kr])
            return raw[kr][o] * 1e15, raw[ky][o]
        rR, lr = prof('rR', 'lrho')
        rV, V = prof('rV', 'V')
        rT, T = prof('rT', 'T')
    out = []
    for i in range(ncell):
        p = s[i]
        if not (c1 - 1 <= i <= c2 - 1):
            out.append(p)
            continue
        e = np.linspace(p[0], p[1], n + 1)
        rc = 0.5 * (e[1:] + e[:-1])
        vol = e[1:] ** 3 - e[:-1] ** 3
        w = vol * (10 ** np.interp(rc, rR, lr) if raw is not None else 1.0)
        m = p[4] * w / w.sum()
        if raw is not None:
            v = np.interp(e, rV, V * 1e8)
            v[0], v[-1] = p[2], p[3]
            t = np.interp(rc, rT, T * 1e3)
            tr = t
        else:
            v = p[2] + (p[3] - p[2]) * (e - p[0]) / (p[1] - p[0])
            t = np.full(n, p[6])
            tr = np.full(n, p[5])
        lnext = s[i + 1, 7] if i + 1 < ncell else p[7]
        lum = p[7] + (lnext - p[7]) * (e[:-1] - p[0]) / (p[1] - p[0])
        for k in range(n):
            out.append(np.concatenate([[e[k], e[k + 1], v[k], v[k + 1], m[k], tr[k], t[k], lum[k]], p[8:]]))
        if abs(m.sum() / p[4] - 1) > 1e-12:
            sys.exit('str_refine: cell %d mass not conserved' % (i + 1))
    out = np.array(out)
    if abs(out[:, 4].sum() / s[:, 4].sum() - 1) > 1e-12:
        sys.exit('str_refine: total mass not conserved')
    hd[1] = str(out.shape[0])
    with open(fout, 'w') as f:
        f.write(head[0] + '\n')
        f.write('# %8d %10s %s %s %s\n' % (out.shape[0], hd[2], hd[3], hd[4], hd[5]))
        f.write(head[2] + '\n')
        for r in out:
            # edges, velocities and mass with 16 digits: nested splits stay resolved and the sub-cells sum to the parent as written
            f.write(' '.join(('%.15e' if k <= 4 else '%.6e') % y for k, y in enumerate(r)) + '\n')
    chk = np.array([[float(x) for x in l.split()] for l in open(fout).read().split('\n')[3:] if l.strip()])
    for i in range(c1 - 1, c2):
        j = c1 - 1 + (i - c1 + 1) * n
        if abs(chk[j:j + n, 4].sum() / s[i, 4] - 1) > 1e-12:
            sys.exit('str_refine: cell %d mass not conserved as written' % (i + 1))
    print('%s: cells %d-%d of %d split into %d each -> %d cells (%s), mass %.6e g conserved'
          % (fin, c1, c2, ncell, n, out.shape[0], 'raw profile' if raw is not None else 'uniform', out[:, 4].sum()))


if __name__ == '__main__':
    main()
