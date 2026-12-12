#!/usr/bin/env python3
# This file is part of SuperLite. SuperLite is released under the terms of the GNU GPLv3, see COPYING.
"""A saved NLTE state (output.nltex_state) on a grid refined by str_refine.py:
each sub-cell gets its parent cell's state fractions, T_e and n_e; its mass
and density are those of the refined input.str, and the exterior mass of
its centre is recomputed from it.

usage: nltex_state_refine.py <state> <old input.str> <new input.str> <new state>

Every new cell must lie inside one old cell, and the new cells of each old
cell must sum to its mass (relative 1e-10), or nothing is written.  The
parent -> children map is printed.

Without this, a warm start interpolates the old state linearly in the
exterior mass between the old cell centres, which smears a thin layer over
its neighbours.  The Monte Carlo estimators (output.nltex_jmc) are not
rewritten: the run maps them by exterior mass (nxt_read_jmc); leave the file
out to start from J = B(T_R).  The damping history (output.nltex_dmp_*) is
per cell index and must not be carried to the refined grid.
"""
import sys
import numpy as np


def read_state(p):
    lines = open(p).read().split('\n')
    head = lines[:4]
    nel, nst, ncell = (int(x) for x in head[1].split()[3:6])
    vals = np.array(' '.join(lines[4:]).split(), float)
    if vals.size != ncell * (5 + nst):
        sys.exit('nltex_state_refine: %s: %d values, expected %d' % (p, vals.size, ncell * (5 + nst)))
    return head, nst, ncell, vals.reshape(ncell, 5 + nst)


def read_str(p):
    rows = [l for l in open(p).read().split('\n')[3:] if l.strip()]
    return np.array([[float(x) for x in l.split()] for l in rows])


def main():
    if len(sys.argv) != 5:
        sys.exit(__doc__)
    fst, fold, fnew, fout = sys.argv[1:]
    head, nst, nold, x = read_state(fst)
    so, sn = read_str(fold), read_str(fnew)
    if so.shape[0] != nold:
        sys.exit('nltex_state_refine: the state has %d cells, the old str %d' % (nold, so.shape[0]))
    tol = 1e-9
    par = np.empty(sn.shape[0], int)
    for j, r in enumerate(sn):
        k = np.where((so[:, 0] <= r[0] * (1 + tol)) & (so[:, 1] >= r[1] * (1 - tol)))[0]
        if k.size != 1:
            sys.exit('nltex_state_refine: new cell %d (%.6e-%.6e cm) is not inside one old cell' % (j + 1, r[0], r[1]))
        par[j] = k[0]
    bad = []
    for i in range(nold):
        m = sn[par == i, 4].sum()
        if abs(m / so[i, 4] - 1) > 1e-10:
            bad.append('old cell %d: mass %.6e g, its new cells %.6e g' % (i + 1, so[i, 4], m))
    if bad:
        sys.exit('nltex_state_refine: masses not conserved, nothing written\n  ' + '\n  '.join(bad))
    mass = sn[:, 4]
    vol = 4 / 3 * np.pi * (sn[:, 1] ** 3 - sn[:, 0] ** 3)
    mext = np.empty_like(mass)
    mext[-1] = 0.5 * mass[-1]
    for c in range(len(mass) - 2, -1, -1):
        mext[c] = mext[c + 1] + 0.5 * (mass[c + 1] + mass[c])
    out = x[par].copy()
    out[:, 0], out[:, 1], out[:, 2] = mext, mass, mass / vol
    h1 = head[1].split()
    h1[5] = str(len(mass))
    head = [head[0], '%s %s %s %8d %8d %8d' % (h1[0], h1[1], h1[2], int(h1[3]), int(h1[4]), len(mass)),
            head[2], head[3]]
    with open(fout, 'w') as f:
        f.write('\n'.join(head) + '\n')
        for c in range(len(mass)):
            f.write(''.join('%16.7E' % v for v in out[c, :5]) + '\n')
            v = out[c, 5:]
            for i in range(0, nst, 8):
                f.write(''.join('%16.7E' % w for w in v[i:i + 8]) + '\n')
    for i in range(nold):
        ch = np.where(par == i)[0]
        if ch.size > 1:
            print('old cell %3d -> new cells %d-%d' % (i + 1, ch[0] + 1, ch[-1] + 1))
    print('%d -> %d cells, %d states each -> %s' % (nold, len(mass), nst, fout))
    print('note: output.nltex_jmc is not rewritten (the run maps it by exterior mass; '
          'without it the first iteration starts from J = B(T_R)); do not carry output.nltex_dmp_*')


if __name__ == '__main__':
    main()
