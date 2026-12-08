#!/usr/bin/env python3
# Time evolution of the IIn twin (model A of Dessart+16 at several epochs) against
# SN 1998S at matching epochs and CMFGEN where the paper gives it: continuum colour
# (median F_lambda in line-poor windows 4150-4250 and 6800-6900 A over 5100-5300 A)
# and the line strengths of iin_lines.py (peak over a linear continuum, 8 A FWHM).
#   usage: iin_evol.py <epoch_d>:<output.fi_spectrum> [...]
# SN 1998S: E(B-V) = 0.15, z = 0.00302 (as iin_lines.py); epochs from MJD 50872.
# CMFGEN: 20 d from the digitized Fig. 5 (iin_lines.cmfgen); 2 d Halpha only, from the
# vector Fig. 6 (../../Runs/iin_day20/D16A20/modelA_halpha_cmfgen.npz) with the scale
# calibrated at 20 d (108 plot units per continuum; at 20 d it gives 1.062 against the
# 1.051 of Fig. 5).  Fig. 5 has no zero point ("normalised and shifted"), so it fixes
# neither the 2 d colour nor line contrasts; its 2.0 d trace shows no He II 4686,
# C III 4650 or He I 5876 above one pixel.
import sys, numpy as np
sys.path.insert(0, __file__.rsplit('/', 1)[0])
import iin_lines as L
OBS = {2: [('50877.0_x_2', '1998S +5d')], 20: [('50892.0_x_17', '1998S +20d'), ('50901.0', '1998S +29d')],
       40: [('50903.0', '1998S +31d')]}
def colour(l, f):
    w = lambda a, b: np.median(f[(l > a)&(l < b)]) if l.min() < a and l.max() > b else np.nan
    v = w(5100, 5300); return w(4150, 4250)/v, w(6800, 6900)/v
def fig6_halpha(e='2.0d', S=108.):
    d = np.load(__file__.rsplit('/', 1)[0]+'/../../Runs/iin_day20/D16A20/modelA_halpha_cmfgen.npz')
    v, y = d[e+'_v'], d[e+'_y']; o = np.argsort(v); v, y = v[o], y[o]
    l = 6562.8*(1+v*1e3/2.998e5); g, ys = L.smooth(l, y, 8.0)
    c1 = (g > 6380)&(g < 6430); c2 = (g > 6720)&(g < 6760)
    cont = np.interp(g, [g[c1].mean(), g[c2].mean()], [np.median(ys[c1]), np.median(ys[c2])])
    m = (g > 6540)&(g < 6590); return 1+np.max(ys[m]-cont[m])/S
def row(lab, l, f, col=True):
    m = L.metrics(l, f); b, r = colour(l, f) if col else (np.nan, np.nan)
    return '%-20s %7.3f %7.3f' % (lab, b, r) + ''.join('%11.3f' % m[x[0]] for x in L.feats)
if __name__ == '__main__':
    print('%-20s %7s %7s' % ('spectrum', 'B/V', 'R/V') + ''.join('%11s' % x[0] for x in L.feats))
    for a in sys.argv[1:]:
        ep, p = a.split(':', 1); ep = int(float(ep))
        print('# %d d' % ep)
        l, f = L.read_sl(p); print(row('model %d d' % ep, l, f))
        if ep == 20: print(row('CMFGEN Fig.5', *L.cmfgen(), col=False))  # no zero point: no colour
        if ep == 2: print('%-20s %7s %7s' % ('CMFGEN Fig.6', '-', '-') + '%11s' % '-'*4 + '%11.3f' % fig6_halpha())
        for mjd, lab in OBS.get(ep, []):
            try: print(row(lab, *L.sn98s(mjd)))
            except Exception as e: print('#', lab, e)
