#!/usr/bin/env python3
# Broad blue absorption in Halpha, Hbeta and He I 5876: flux over a linear continuum
# fitted at +-13000-16000 km/s (rest frame, z = 0.00302), median per 750 km/s bin from
# -9000 to +6000 km/s.  For SN 1998S spectra (/home/user/obs/spec, WISeREP) and SuperLite
# formal-integral spectra (output.fi_spectrum: wavelength [A] and F_lambda columns).
#   usage: iin_trough.py [--z Z] <spectrum> [...]
# A model file is taken at rest (--z 0).  The continuum placement moves the bins by
# up to ~5 % (a +-7000-9000 km/s fit), so dips below ~5 % are not significant.
import sys, numpy as np
C = 2.998e5
LINES = {'Halpha': 6562.8, 'Hbeta': 4861.3, 'HeI5876': 5875.6}
BINS = range(-9000, 6001, 750)
def profile(w, f, l0):
    v = (w/l0-1)*C
    if v.min() > -16000 or v.max() < 16000: return None
    c = ((v > -16000)&(v < -13000)) | ((v > 13000)&(v < 16000))
    s = f/np.polyval(np.polyfit(v[c], f[c], 1), v)
    return [np.median(s[(v >= a-375)&(v < a+375)]) for a in BINS]
def main(a):
    z = 0.00302
    if a and a[0] == '--z': z = float(a[1]); a = a[2:]
    print('v [km/s]  ' + ' '.join('%6d' % b for b in BINS))
    for p in a:
        d = np.loadtxt(p, comments='#', usecols=(0, 1)); w, f = d[:, 0]/(1+z), d[:, 1]
        print(p.rsplit('/', 1)[-1])
        for n, l0 in LINES.items():
            r = profile(w, f, l0)
            print('  %-8s' % n + (' no coverage' if r is None else ' '.join('%6.2f' % x for x in r)))
if __name__ == '__main__': main(sys.argv[1:])
