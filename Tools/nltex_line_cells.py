#!/usr/bin/env python3
# Where a line forms: per cell, the Sobolev depth and the escaping emission
# n_u A h nu beta V (beta = (1 - exp(-tau))/tau; no continuum, no occultation)
# of the model-atom lines of one ion near a wavelength.
# usage: nltex_line_cells.py <atom dir> <output.nltex_state> <input.str> <ion, e.g. he2> <lambda A> [window km/s] [min share]
# The Sobolev length is |dr/dv| of the cell (input.str, any velocity field), at least r/v
# capped by the thermal width (the static CSM).  Superlevel fractions split by Boltzmann.
import sys, os, numpy as np
atoms, fstate, fstr, ion, lam0 = sys.argv[1], sys.argv[2], sys.argv[3], sys.argv[4], float(sys.argv[5])
win = float(sys.argv[6]) if len(sys.argv) > 6 else 300.
smin = float(sys.argv[7]) if len(sys.argv) > 7 else 0.01
sym = {1:'h',2:'he',6:'c',7:'n',8:'o',10:'ne',11:'na',12:'mg',14:'si',16:'s',18:'ar',20:'ca',22:'ti',24:'cr',26:'fe',27:'co',28:'ni'}
mass = {'h':1.008,'he':4.003,'c':12.01,'n':14.01,'o':16.0,'ne':20.18,'na':22.99,'mg':24.31,'si':28.09,'s':32.06,'ca':40.08,'fe':55.85,'co':58.93}
L = open(fstate).read().splitlines(); tok = L[2].split()[3:]
Z = [int(t) for t in tok[0::2]]; NS = [int(t) for t in tok[1::2]]
nst = sum(NS); v = np.array(' '.join(L[4:]).split(), float).reshape(-1, 5+nst)
S = np.loadtxt(fstr, comments='#'); nc = S.shape[0]
hdr = open(fstr).read().splitlines()[2].lstrip('#').split(); colx = {c: i for i, c in enumerate(hdr)}
r0, r1, v0, v1 = S[:, 0], S[:, 1], S[:, 2], S[:, 3]
vol = 4/3*np.pi*(r1**3 - r0**3); rc = 0.5*(r0+r1); vc = 0.5*(v0+v1)
def readatom(f):
    t = open(f).read().splitlines(); i0 = next(i for i, l in enumerate(t) if l.startswith('nlev')); nl = int(t[i0].split()[1])
    lv = []; i = i0+1
    while len(lv) < nl:
        a = t[i].split(); i += 1
        if a and a[0][0].isdigit(): lv.append((float(a[2]), float(a[3]), int(a[4])))
    j = next(k for k, l in enumerate(t) if l.startswith('nline')); n = int(t[j].split()[1]); ln = []; k = j+1
    while len(ln) < n:
        a = t[k].split(); k += 1
        if a and a[0][0].isdigit(): ln.append((int(a[0]), int(a[1]), float(a[2]), abs(float(a[4]))))
    return lv, ln
el = ''.join(c for c in ion if c.isalpha()); stage = int(''.join(c for c in ion if c.isdigit()))
z = [k for k, s in sym.items() if s == el][0]
off = sum(NS[:Z.index(z)]); s0 = off
for k in range(1, stage):
    f = '%s/%s%d.atom' % (atoms, el, k)
    if os.path.exists(f): s0 += max(x[2] for x in readatom(f)[0])
lv, ln = readatom('%s/%s%d.atom' % (atoms, el, stage))
g = np.array([x[0] for x in lv]); E = np.array([x[1] for x in lv]); sl = np.array([x[2] for x in lv]) - 1
sel = [x for x in ln if abs(x[3]/lam0 - 1)*2.998e5 < win]
X = S[:, colx[el]] if el in colx else None
tot = np.zeros(nc); tau = np.zeros(nc)
for c in range(nc):
    T = v[c, 3]; rho = v[c, 2]; nel = rho*X[c]/(mass[el]*1.6605e-24)
    w = g*np.exp(-1.4388*E/T); W = np.zeros(sl.max()+1); np.add.at(W, sl, w)
    n = nel*v[c, 5+s0+sl]*w/W[sl]
    dvdr = abs(v1[c]-v0[c])/(r1[c]-r0[c]); vth = np.sqrt(2*1.38e-16*T/(mass[el]*1.6605e-24)) + 1e6
    tl = min(1/max(dvdr, 1e-30), rc[c]/max(abs(vc[c]), 1.), (r1[c]-r0[c])/vth)
    for (l, u, f, lam) in sel:
        nl, nu = n[l-1], n[u-1]
        t = 0.02654*f*lam*1e-8*tl*(nl - g[l-1]/g[u-1]*nu)
        A = 6.670e15*g[l-1]*f/(g[u-1]*lam**2)
        b = 1.0 if abs(t) < 1e-6 else (1-np.exp(-t))/t
        tot[c] += nu*A*6.626e-27*2.998e18/lam*b*vol[c]; tau[c] += t
print('# %s lines within %.0f km/s of %.1f A: %d (%s)' % (ion, win, lam0, len(sel), ', '.join('%.1f' % x[3] for x in sel[:8])))
print('# total escaping Sobolev emission %.3e erg/s; cells with >= %.0f%% of it:' % (tot.sum(), 100*smin))
print('# cell   r[cm]     v[km/s]   T_e     n_e      tau     L[erg/s]  share  cum')
cum = 0
for c in range(nc):
    sh = tot[c]/tot.sum() if tot.sum() > 0 else 0; cum += sh
    if sh >= smin: print('%4d %.3e %7.0f %7.0f %.2e %9.2e %.2e %5.3f %5.3f' % (c+1, rc[c], vc[c]/1e5, v[c, 3], v[c, 4], tau[c], tot[c], sh, cum))
