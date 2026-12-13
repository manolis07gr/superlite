#!/usr/bin/env python3
# Departure coefficients of chosen levels and the ion fractions of an element per cell, from
# output.nltex_state: b = n / n*, with n* the LTE population relative to the next ion's ground
# state at the cell's own T_e and n_e (Saha-Boltzmann); a superlevel is compared with the
# Boltzmann sum of its levels.  b > 1: overpopulated against the actual ion above it.
#   usage: nltex_departure.py <atom dir> <output.nltex_state> <element, e.g. he> <ion,level;ion,level...> <cells, e.g. 40-90:5>
#   e.g.   nltex_departure.py atoms out/output.nltex_state h "1,1;1,2;1,3" 44-100:4
import sys, os, numpy as np
atoms, fstate, el, lvs, cs = sys.argv[1:6]
want = [tuple(int(t) for t in p.split(',')) for p in lvs.split(';')]
a, _, st = cs.partition(':'); lo, _, hi = a.partition('-'); cells = range(int(lo), int(hi or lo)+1, int(st or 1))
sym = {1:'h',2:'he',6:'c',7:'n',8:'o',10:'ne',11:'na',12:'mg',14:'si',16:'s',20:'ca',26:'fe',27:'co'}
L = open(fstate).read().splitlines(); tok = L[2].split()[3:]
Z = [int(t) for t in tok[0::2]]; NS = [int(t) for t in tok[1::2]]
nst = sum(NS); v = np.array(' '.join(L[4:]).split(), float).reshape(-1, 5+nst)
z = [k for k, s in sym.items() if s == el][0]; off = sum(NS[:Z.index(z)]); ns = NS[Z.index(z)]
ions = {}; s = 0
for k in range(1, z+1):
    f = '%s/%s%d.atom' % (atoms, el, k)
    if not os.path.exists(f): continue
    t = open(f).read().splitlines()
    chi = float(next(l for l in t if l.startswith('chi')).split()[1])
    gion = float(next(l for l in t if l.startswith('gion')).split()[1])
    i0 = next(i for i, l in enumerate(t) if l.startswith('nlev')); nl = int(t[i0].split()[1]); lv = []; i = i0+1
    while len(lv) < nl:
        q = t[i].split(); i += 1
        if q and q[0][0].isdigit(): lv.append((float(q[2]), float(q[3]), int(q[4]), q[1]))
    nsl = max(x[2] for x in lv); ions[k] = (s, nsl, chi, gion, lv); s += nsl
top = max(ions) + 1
hdr = ' '.join('%-9s' % ('%s%d' % (el, k)) for k in sorted(ions)) + ' %-9s' % ('%s%d' % (el, top))
print('# b = n/n* against the next ion ground state; levels: ' + ', '.join('%s%d %s' % (el, k, ions[k][4][l-1][3]) for k, l in want))
print('# cell  T_e     n_e      ' + hdr + ' ' + ' '.join('%-9s' % ('b %d,%d' % w) for w in want))
for c in cells:
    x = v[c-1]; T, ne = x[3], x[4]; f = x[5+off:5+off+ns]
    fr = {k: f[ions[k][0]:ions[k][0]+ions[k][1]].sum() for k in ions}; fr[top] = f[-1]
    out = []
    for k, l in want:
        s0, nsl, chi, gion, lv = ions[k]; sl = lv[l-1][2]
        # the next ion's ground-state fraction: superlevel 1 of ion k+1, or the bare top state
        if k+1 in ions:
            s1, _, _, _, lv1 = ions[k+1]; g1 = lv1[0][0]
            sup1 = [y for y in lv1 if y[2] == 1]; Z1 = sum(g*np.exp(-1.4388*(E-lv1[0][1])/T) for g, E, _, _ in sup1)
            nup = f[s1] * g1 / Z1                       # ground level of the next ion
        else:
            g1 = gion; nup = f[-1]
        # LTE population of superlevel sl relative to nup: sum over its levels
        phi = sum(g/(2*g1) * 4.1412e-16 * T**-1.5 * np.exp(1.4388*(chi-E)/T) for g, E, sup, _ in lv if sup == sl)
        out.append(f[s0+sl-1] / (nup * ne * phi))
    print('%4d %6.0f %.2e ' % (c, T, ne) + ' '.join('%.2e ' % fr[k] for k in sorted(fr)) + ' '.join('%.2e ' % b for b in out))
