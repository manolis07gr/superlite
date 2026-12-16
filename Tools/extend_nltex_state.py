#!/usr/bin/env python3
# This file is part of SuperLite. SuperLite is released under the terms of the GNU GPLv3, see COPYING.
"""A saved NLTE state (output.nltex_state) for a larger set of model atoms:
the warm start (in_nltex_init) needs the atoms of the run that wrote it.
Every ion of the old set must be in the new one with the same atom (the
same super-levels); the new set may add ions above an element's old top
ion.  The states of the old ions are copied; the old top state (the ion
above the last old one) goes to the ground state of the first added ion;
the added ions above it and the new top start empty.  The statistical
equilibrium of the first iteration then moves them.
With --spread the old top fraction is shared equally by the ground states
of the added ions and the new top: a state that starts at zero stays near
1e-300 under the geometric damping of the populations (x_old^(1-w) x_new^w,
in_nltex_dmpsec), which moves its logarithm only by the weight w per
iteration, so the added ions of a hot cell take tens of iterations to
appear (exX_1: C VI-VII, N VI-VIII, O VII-IX, Ne VI-IX still below 1e-99
after the first solve at 5e5 K, where the undamped solution had ionized
C V to 4e-4).  --spread fills only the ground state of each added ion:
its excited super-levels start at zero and stay there in the same way
(emX: O VI, N V, Ne V, S V, Ca V and Fe VII excited 44 decades below their
grounds after four solves).  --boltz (implies --spread) shares each added
ion's fraction over its super-levels with the Boltzmann weights at the
cell's T_e, sum over the levels of g exp(-hcE/kT), each at least 1e-60
of the ground's and at most 1e-6 of it per unit statistical weight (the
order of n_e q/A of an allowed level at n_e ~ 1e10 cm^-3: at the T_e of
the reverse shock the Boltzmann weights are those of LTE, which a
radiatively decaying level is far below).  The Monte Carlo
estimators (output.nltex_jmc) belong to the old lines and are not
carried over: the first iteration builds its tables with J = B(T_R).

usage: extend_nltex_state.py [--spread | --boltz] <old state> <old atom dir | -> <new atom dir> <new state>
  '-': the old ions are the first ions of each element of the new set whose
  states add up to those of the state (as when the new set extends the old)
  each atom dir holds the .atom files of its set (those of in_nltex_atoms,
  and no others); the elements are in the order of Z, as in the run
"""
import glob
import os
import sys

import numpy as np


def atoms(d):
    """per element Z: the ions in order, each (stage, number of states, file)"""
    el = {}
    for n in sorted(glob.glob(os.path.join(d, '*.atom'))):
        z = stage = None
        nsl = 0
        for line in open(n):
            w = line.split()
            if not w or w[0].startswith('#'):
                continue
            if w[0] == 'element':
                z = int(w[1])
            elif w[0] == 'ion':
                stage = int(w[1])
            elif w[0] == 'nlev':
                nlev = int(w[1])
                rows = []
                break
        for line in open(n):
            w = line.split()
            if len(w) >= 5 and w[0].isdigit() and len(rows) < nlev:
                rows.append(int(w[-1]))
        nsl = max(rows)
        el.setdefault(z, []).append((stage, nsl, n))
    for z in el:
        el[z].sort()
    return el


def sl_weights(path, t):
    """Boltzmann weights of the super-levels of an atom at T [K] relative to
    the ground super-level, sum over the levels of g exp(-hcE/kT), at least 1e-60,
    at most 1e-6 of the ground's per unit statistical weight"""
    rows = []
    nlev = None
    for line in open(path):
        w = line.split()
        if not w or w[0].startswith('#'):
            continue
        if w[0] == 'nlev':
            nlev = int(w[1])
        elif nlev and len(w) >= 5 and w[0].isdigit() and len(rows) < nlev:
            rows.append((float(w[2]), float(w[3]), int(w[4])))
    c2 = 1.4387769  # hc/k [cm K]
    ns = max(r[2] for r in rows)
    wt = np.zeros(ns)
    gs = np.zeros(ns)
    for g, e, s in rows:
        wt[s - 1] += g*np.exp(-c2*e/t)
        gs[s - 1] += g
    r = np.maximum(wt/wt[0], 1e-60)
    r[1:] = np.minimum(r[1:], 1e-6*gs[1:]/gs[0])
    return r


def read_state(p):
    lines = [l for l in open(p) if not l.startswith('#')]
    nel, nst, ncell = (int(x) for x in lines[0].split()[3:6])
    zs = [int(x) for x in lines[1].split()[3:]]
    zn = list(zip(zs[0::2], zs[1::2]))
    cells = []
    vals = ' '.join(lines[2:]).split()
    k = 0
    for _ in range(ncell):
        head = [float(x) for x in vals[k:k + 5]]; k += 5
        x = np.array([float(v) for v in vals[k:k + nst]]); k += nst
        cells.append((head, x))
    return zn, cells


def main():
    args = sys.argv[1:]
    boltz = '--boltz' in args
    spread = '--spread' in args or boltz
    args = [a for a in args if a not in ('--spread', '--boltz')]
    if len(args) != 4:
        sys.exit(__doc__)
    old, dold, dnew, out = args
    for d in (dold, dnew):
        if d != '-' and not glob.glob(os.path.join(d, '*.atom')):
            sys.exit(f'no .atom files in {d}')
    an = atoms(dnew)
    zn, cells = read_state(old)
    if dold == '-':
        # the old ions: the first ions of each element whose states add up to the state's
        ao = {}
        for z, ns in zn:
            k, tot = 0, 1
            while k < len(an.get(z, [])) and tot < ns:
                tot += an[z][k][1]
                k += 1
            if tot != ns:
                sys.exit(f'Z={z}: no leading ions of the new atoms have the {ns} states of the state')
            ao[z] = an[z][:k]
    else:
        ao = atoms(dold)
    if [z for z, _ in zn] != sorted(an) or sorted(ao) != sorted(an):
        sys.exit('the elements of the state, the old and the new atoms differ')
    plan = []
    for z, ns in zn:
        io, inew = ao[z], an[z]
        if sum(i[1] for i in io) + 1 != ns:
            sys.exit(f'Z={z}: the state has {ns} states, the old atoms {sum(i[1] for i in io) + 1}')
        if [i[:2] for i in inew[:len(io)]] != [i[:2] for i in io]:
            sys.exit(f'Z={z}: the new atoms do not start with the old ions (same super-levels)')
        add = inew[len(io):]
        if add and add[0][0] != io[-1][0] + 1:
            sys.exit(f'Z={z}: the added ions do not follow the old top ion')
        plan.append((z, ns, sum(i[1] for i in inew) + 1, add))
    nst = sum(p[2] for p in plan)
    with open(out, 'w') as f:
        f.write('# SuperLite NLTE state populations per cell (in_nltex_prev of a later model)\n')
        f.write(f'nel nst ncell{len(plan):9d}{nst:9d}{len(cells):9d}\n')
        f.write('elements Z ns' + ''.join(f' {z:3d} {n:5d}' for z, _, n, _ in plan) + '\n')
        f.write('# per cell: exterior mass of the cell centre [g], mass [g], density [g/cm^3], '
                'T_e [K], n_e [cm^-3]; then the fractions of the states of each element\n')
        for head, x in cells:
            y = []
            o = 0
            for z, ns, nn, add in plan:
                xe = x[o:o + ns]; o += ns
                if add:
                    ye = np.zeros(nn)
                    ye[:ns - 1] = xe[:-1]
                    if spread:
                        # old top shared by the grounds of the added ions and the new top
                        g, k = [], ns - 1
                        for a in add:
                            g.append(k); k += a[1]
                        g.append(nn - 1)
                        ye[g] = xe[-1]/len(g)
                        if boltz:
                            for a, k in zip(add, g):
                                w = sl_weights(a[2], head[3])
                                ye[k:k + a[1]] = ye[k]*w/w.sum()
                    else:
                        ye[ns - 1] = xe[-1]      # old top -> ground state of the first added ion
                else:
                    ye = xe
                y.append(ye)
            y = np.concatenate(y)
            f.write(''.join(f'{v:16.7E}' for v in head) + '\n')
            for i in range(0, len(y), 8):
                f.write(''.join(f'{v:16.7E}' for v in y[i:i + 8]) + '\n')
    added = {z: [i[2] for i in add] for z, _, _, add in plan if add}
    print(f'{len(cells)} cells, {nst} states (was {sum(n for _, n in zn)}); added: {added}')


if __name__ == '__main__':
    main()
