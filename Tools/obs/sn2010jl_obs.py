#!/usr/bin/env python3
# The SN 2010jl twin (slsn_iin, model X of Dessart+15) against the public spectra near its epoch.
# Model time t is days after the onset of the interaction. Dessart+15 place 41.7 d at about
# Nov 18.2 UT (MJD 55518), so the onset is ~MJD 55476.5 and the default 29.9 d is ~MJD 55506.
# The observed spectra are labelled "Uncalibrated" on WISeREP: band ratios over a few 1000 A are
# indicative only, line measures (EW, peak, FWHM against a local continuum) are robust.
#   usage: sn2010jl_obs.py label=output.fi_spectrum [label=...] [--t 29.9] [--png out.png]
import sys, os, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import obs, sl, smooth, norm
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
Z, EBV, ONSET, C = 0.0107, 0.027, 55476.5, 2.998e5
args = sys.argv[1:]; png = 'sn2010jl_obs.png'; t = 29.9; models = []
i = 0
while i < len(args):
    a = args[i]
    if a == '--png': png = args[i+1]; i += 2; continue
    if a == '--t': t = float(args[i+1]); i += 2; continue
    lab, p = a.split('=', 1); models.append((lab, p)); i += 1
spectra = [('55505.7', 'LRIS'), ('55507.7', 'DEIMOS'), ('55515.6', 'Kast'), ('55530.5', 'Kast')]
NB = (5100, 5400)
bands = [(3700, 4300), (4400, 4800), (5500, 6300), (6900, 7500), (7700, 8500), (8700, 9500)]
# line, centre, (continuum windows), +-integration half-width [km/s]
lines = [('Halpha', 6562.8, (6250, 6320), (6850, 6920), 12000),
         ('Hbeta', 4861.3, (4740, 4770), (4960, 4985), 6000),
         ('HeI5876', 5875.6, (5760, 5790), (5960, 5990), 3500),
         ('CaII8542', 8542.1, (8350, 8400), (8750, 8800), 5000)]
def linemeas(l, f, name, l0, w1, w2, hw):
    if l.min() > w1[0] or l.max() < w2[1]: return None
    m1 = (l > w1[0])&(l < w1[1]); m2 = (l > w2[0])&(l < w2[1])
    cont = np.interp(l, [l[m1].mean(), l[m2].mean()], [np.median(f[m1]), np.median(f[m2])])
    v = (l/l0-1)*C; q = np.abs(v) < hw
    r = f[q]/cont[q] - 1; ew = np.trapezoid(r, l[q])
    k = np.argmax(r); half = r >= r[k]/2
    # FWHM: contiguous region around the peak above half maximum
    j0 = k
    while j0 > 0 and half[j0-1]: j0 -= 1
    j1 = k
    while j1 < len(r)-1 and half[j1+1]: j1 += 1
    flux = np.trapezoid(f[q]-cont[q], l[q])
    return dict(peak=1+r[k], ew=ew, fwhm=v[q][j1]-v[q][j0], vpk=v[q][k], flux=flux)
mods = []
for lab, p in models:
    l, f = sl(p); g, fs = smooth(l, f, R=1000, lo=3300, hi=10500); mods.append((lab, g, fs))
fig, ax = plt.subplots(2, 1, figsize=(11, 9))
obsd = []
for mjd, inst in spectra:
    l, f, fn = obs('SN2010jl', mjd, Z, EBV)
    if inst not in fn: continue
    g, fs = smooth(l, f, R=1000, lo=3300, hi=10500); ok = np.isfinite(fs)
    lab = 'SN 2010jl %s %s (t %.1f d)' % (inst, mjd, float(mjd)-ONSET); obsd.append((lab, g, fs))
print('model t = %.1f d after the interaction onset = MJD %.1f' % (t, ONSET+t))
print('\nbands, obs/model, both normalised over %d-%d A (spectra uncalibrated: indicative)' % NB)
print('%-38s' % '' + ''.join('%11s' % ('%d-%d' % b) for b in bands))
for lab, g, fs in obsd:
    for ml, mg, mf in mods:
        row = []
        for a, b in bands:
            q = (g > a)&(g < b)&np.isfinite(fs)
            row.append(np.median(norm(g, fs, *NB)[q])/np.median(norm(mg, mf, *NB)[(mg > a)&(mg < b)]) if q.sum() > 20 else np.nan)
        print('%-38s' % (lab[9:]+' / '+ml) + ''.join('%11.2f' % x for x in row))
print('\nlines: peak/cont, EW [A], FWHM [km/s], peak velocity [km/s]')
allsp = [(ml, mg, mf) for ml, mg, mf in mods] + obsd
for name, l0, w1, w2, hw in lines:
    for lab, g, fs in allsp:
        ok = np.isfinite(fs); m = linemeas(g[ok], fs[ok], name, l0, w1, w2, hw)
        if m: print('%-9s %-40s %6.2f %7.1f %7.0f %7.0f' % (name, lab, m['peak'], m['ew'], m['fwhm'], m['vpk']))
print('\nHalpha/Hbeta line flux (needs the relative calibration over 4800-6600 A; indicative)')
for lab, g, fs in allsp:
    ok = np.isfinite(fs); a = linemeas(g[ok], fs[ok], *lines[0]); b = linemeas(g[ok], fs[ok], *lines[1])
    if a and b: print('%-40s %6.2f' % (lab, a['flux']/b['flux']))
cols = ['#1b6', '#e72', '#57c', '#c39']
for k, (lab, g, fs) in enumerate(obsd):
    ax[0].plot(g, norm(g, fs, *NB), lw=0.8, color=cols[k % 4], label=lab)
    v = (g/6562.8-1)*C/1e3; q = np.abs(v) < 14; ok = q&np.isfinite(fs)
    cont = np.median(fs[ok&(np.abs(v) > 11)]); ax[1].plot(v[ok], fs[ok]/cont, lw=0.8, color=cols[k % 4], label=lab)
for k, (lab, g, fs) in enumerate(mods):
    ax[0].plot(g, norm(g, fs, *NB), lw=1.4, color='k' if k == 0 else '0.5', label=lab)
    v = (g/6562.8-1)*C/1e3; q = np.abs(v) < 14; cont = np.median(fs[q&(np.abs(v) > 11)])
    ax[1].plot(v[q], fs[q]/cont, lw=1.4, color='k' if k == 0 else '0.5', label=lab)
ax[0].set_xlim(3400, 9600); ax[0].set_ylim(0, 3); ax[0].set_xlabel('rest wavelength [A]')
ax[0].set_ylabel('F_lambda / F(%d-%d)' % NB); ax[0].legend(fontsize=8)
ax[1].set_xlabel('velocity from Halpha [1000 km/s]'); ax[1].set_ylabel('F / continuum at 11-14 x 1000 km/s')
ax[1].legend(fontsize=8); fig.tight_layout(); fig.savefig(png, dpi=110); print('\nwrote', png)
