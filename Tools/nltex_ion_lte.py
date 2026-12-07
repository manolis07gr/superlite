#!/usr/bin/env python3
# Ion fractions of an element per cell, NLTE (output.nltex_state) against Saha
# at the cell's T_e and n_e (partition functions of the model atoms' levels).
# usage: nltex_ion_lte.py <atom dir> <output.nltex_state> <element, e.g. he> <cells, e.g. 1,10,20 or 1-60>
import sys, os, numpy as np
atoms, fstate, el, cs = sys.argv[1:5]
cells = []
for p in cs.split(','):
    a = p.split('-'); cells += list(range(int(a[0]), int(a[-1])+1))
sym = {1:'h',2:'he',6:'c',7:'n',8:'o',10:'ne',11:'na',12:'mg',14:'si',16:'s',20:'ca',26:'fe',27:'co'}
L = open(fstate).read().splitlines(); tok = L[2].split()[3:]
Z = [int(t) for t in tok[0::2]]; NS = [int(t) for t in tok[1::2]]
nst = sum(NS); v = np.array(' '.join(L[4:]).split(), float).reshape(-1, 5+nst)
z = [k for k, s in sym.items() if s == el][0]; off = sum(NS[:Z.index(z)]); ns = NS[Z.index(z)]
ions = []; s = off
for k in range(1, z+1):
    f = '%s/%s%d.atom' % (atoms, el, k)
    if not os.path.exists(f): continue
    t = open(f).read().splitlines()
    chi = float(next(l for l in t if l.startswith('chi')).split()[1])
    gion = float(next(l for l in t if l.startswith('gion')).split()[1])
    i0 = next(i for i, l in enumerate(t) if l.startswith('nlev')); nl = int(t[i0].split()[1]); lv = []; i = i0+1
    while len(lv) < nl:
        a = t[i].split(); i += 1
        if a and a[0][0].isdigit(): lv.append((float(a[2]), float(a[3]), int(a[4])))
    nsl = max(x[2] for x in lv); ions.append((k, s, nsl, chi, gion, lv)); s += nsl
top = ions[-1][0] + 1          # the last state: the next ion (its ground state)
print('# %s: ions %s, top %d' % (el, ' '.join(str(x[0]) for x in ions), top))
print('# cell  T_e     n_e     ' + ' '.join('%-17s' % ('%s%d nlte/lte' % (el, x[0])) for x in ions) + ' %s%d nlte/lte' % (el, top))
for c in cells:
    x = v[c-1]; T, ne = x[3], x[4]; f = x[5+off:5+off+ns]
    fr = [f[i[1]-off:i[1]-off+i[2]].sum() for i in ions] + [f[-1]]
    # Saha: n_{k+1}/n_k = (2 U_{k+1}/U_k) (2 pi m k T/h^2)^1.5 exp(-chi/kT) / n_e
    lr = [0.0]
    for j, (k, s0, nsl, chi, gion, lv) in enumerate(ions):
        U = sum(g*np.exp(-1.4388*E/T) for g, E, _ in lv)
        Un = sum(g*np.exp(-1.4388*E/T) for g, E, _ in ions[j+1][5]) if j+1 < len(ions) else gion
        lr.append(lr[-1] + np.log(2*Un/U*2.4147e15*T**1.5/ne) - 1.4388*chi/T)
    lr = np.array(lr); lte = np.exp(lr - lr.max()); lte /= lte.sum()
    print('%4d %6.0f %.2e ' % (c, T, ne) + ' '.join('%.1e/%.1e' % (a, b) for a, b in zip(fr, lte)))
