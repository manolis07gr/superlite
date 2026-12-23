#!/usr/bin/env python3
# Line strengths of the IIn twin (model A, 20 d) against the published CMFGEN spectrum
# (Dessart+16 Fig. 5, digitized) and SN 1998S: peak over a linear continuum through two
# windows, after smoothing every spectrum to the digitization of the figure (FWHM 8 A);
# and the narrow Halpha P Cygni (minimum and peak within +-600 km/s over the continuum
# at +-(1500-2500) km/s, at the resolution of the spectrum, model at 60 km/s FWHM).
#   usage: iin_lines.py <output.fi_spectrum> [label] [more spectra ...]
import sys, glob, numpy as np
here = __file__.rsplit('/', 1)[0]
c = 2.998e5
# (He I 3889 + H8: continuum windows between H9 3835 and H8 and between H8 and Ca II K 3934;
# the first version, 3835-3860 and 3915-3935, put H9 and Ca II K into the continuum: on the
# model without any lines it read 1.040, with these 1.019)
feats = [('HeI3889+H8', (3875, 3905), (3850, 3870), (3905, 3920)),
         ('CIII4650', (4632, 4662), (4560, 4600), (4740, 4780)),
         ('HeII4686', (4676, 4698), (4560, 4600), (4740, 4780)),
         ('HeI5876', (5860, 5895), (5780, 5830), (5930, 5980)),
         ('Halpha', (6540, 6590), (6380, 6430), (6720, 6760))]
def smooth(l, f, fwhm):
    g = np.arange(l.min()+20, l.max()-20, 1.0); fg = np.interp(g, l, f)
    s = fwhm/2.355; x = np.arange(-4*s, 4*s+1); k = np.exp(-0.5*(x/s)**2); k /= k.sum()
    return g, np.convolve(fg, k, 'same')
def metrics(l, f, fwhm=8.0):
    g, fs = smooth(l, f, fwhm); out = {}
    for name, (a, b), w1, w2 in feats:
        if g.min() > w1[0] or g.max() < w2[1]: out[name] = np.nan; continue
        m1 = (g > w1[0])&(g < w1[1]); m2 = (g > w2[0])&(g < w2[1])
        x = [g[m1].mean(), g[m2].mean()]; y = [np.median(fs[m1]), np.median(fs[m2])]
        cont = np.interp(g, x, y, left=np.nan, right=np.nan)
        m = (g > a)&(g < b); out[name] = np.max(fs[m]/cont[m])
    return out
def pcyg(l, f, l0=6562.8, fwhm_kms=0.0):
    v = (l/l0-1)*c; q = np.abs(v) < 3000
    vv = np.arange(-2900, 2900, 10.); ff = np.interp(vv, v[q], f[q])
    if fwhm_kms > 0:
        s = fwhm_kms/2.355/10; x = np.arange(-4*s, 4*s+1); k = np.exp(-0.5*(x/s)**2); k /= k.sum(); ff = np.convolve(ff, k, 'same')
    cm = (np.abs(vv) > 1500)&(np.abs(vv) < 2500); cont = np.median(ff[cm])
    n = np.abs(vv) < 600
    i = np.argmin(ff[n]); j = np.argmax(ff[n])
    return ff[n][i]/cont, vv[n][i], ff[n][j]/cont, vv[n][j]
def read_sl(p):
    d = np.loadtxt(p, comments='#'); l = d[:, 0]; f = d[:, 1]
    if l.max() < 1e-3: l = l*1e8
    o = np.argsort(l); return l[o], f[o]
def cmfgen():
    d = np.loadtxt(here+'/../../Runs/iin_day20/D16A20H/fig5_cmfgen_digitized.txt')
    o = np.argsort(d[:, 0]); return d[o, 0], 1+(d[o, 1]+820)/142
def ccm(lam, R=3.1):  # Cardelli+89 optical/NIR A_lam/A_V (as iin_obs.py)
    x = 1e4/lam; y = x-1.82
    a = np.where(x < 1.1, 0.574*x**1.61, 1+0.17699*y-0.50447*y**2-0.02427*y**3+0.72085*y**4+0.01979*y**5-0.77530*y**6+0.32999*y**7)
    b = np.where(x < 1.1, -0.527*x**1.61, 1.41338*y+2.28305*y**2+1.07233*y**3-5.38434*y**4-0.62251*y**5+5.30260*y**6-2.09002*y**7)
    return a+b/R
def sn98s(mjd):
    # several files can match an epoch (e.g. 50877: LRIS_3 starts at 5180 A, x_1 is NIR, x_2 covers
    # 3851-10803 A): take the one that covers most of 3800-7000 A, not the first the glob returns
    def cover(q):
        w = np.loadtxt(q, usecols=0)
        return min(w.max(), 7000) - max(w.min(), 3800)
    p = max(sorted(glob.glob('/home/user/obs/spec/SN1998S_%s*' % mjd)), key=cover)
    d = np.loadtxt(p); d = d[np.argsort(d[:, 0])]
    return d[:, 0]/1.00302, d[:, 1]*10**(0.4*3.1*0.15*ccm(d[:, 0]))
if __name__ == '__main__':
    rows = [('CMFGEN Fig.5', *cmfgen(), None)]
    for mjd, lab in [('50892.0_x_17', '1998S +20d'), ('50901.0', '1998S +29d')]:
        try: rows.append((lab, *sn98s(mjd), 0))
        except Exception as e: print('#', lab, e)
    a = sys.argv[1:]
    while a:
        p = a.pop(0); lab = a.pop(0) if a and not a[0].endswith('fi_spectrum') else p
        l, f = read_sl(p); rows.append((lab, l, f, 60.))
    print('%-22s' % 'spectrum' + ''.join('%12s' % x[0] for x in feats) + '   Ha narrow: min (v)  peak (v)')
    for lab, l, f, pc in rows:
        m = metrics(l, f)
        s = '%-22s' % lab + ''.join('%12.3f' % m[x[0]] for x in feats)
        if pc is not None and l.min() < 6400 and l.max() > 6700:
            r = pcyg(l, f, fwhm_kms=pc); s += '   %.3f (%+.0f)  %.3f (%+.0f)' % r
        print(s)
