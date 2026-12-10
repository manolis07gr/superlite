#!/usr/bin/env python3
"""Line peaks and bands of Icn spectra against CMFGEN's he12p0 (Dessart+22 Fig. 8).

  Tools/icn_lines.py name=output.fi_spectrum [name=...] [--res 300]

Each spectrum (and the CMFGEN reference, Runs/iin_day20/D22U12N/fig8_he12p0_full.txt) is
smoothed to R (Gaussian, default 300) on a common ln-lambda grid. Per line: the peak within
+-40 A of the line over the local continuum, the 10 % quantile of the smoothed flux within
+-250 A. Bands: the mean flux in each band over that of 5500-6500 A, divided by CMFGEN's.
"""
import sys
import numpy as np

LINES = [('4650', 4650), ('C III 5696', 5696), ('C IV 5801', 5801), ('C II 6580', 6580),
         ('C II 7234', 7234), ('O I 7774', 7774), ('O I 8446', 8446), ('9234', 9234)]
BANDS = [(3500, 4000), (4000, 4500), (4500, 5000), (5000, 5500), (5500, 6500), (6500, 7500),
         (7500, 8500), (8500, 9500)]
REF = '/home/user/superlite/Runs/iin_day20/D22U12N/fig8_he12p0_full.txt'


def load(fn):
    d = np.loadtxt(fn, comments='#')
    d = d[np.argsort(d[:, 0])]
    return d[:, 0], d[:, 1]


def smooth(w, f, res, grid):
    lg = np.log(grid)
    fi = np.interp(lg, np.log(w), f)
    dln = lg[1] - lg[0]
    sig = 1.0 / res / 2.3548 / dln
    n = int(4 * sig) + 1
    k = np.exp(-0.5 * (np.arange(-n, n + 1) / sig) ** 2)
    k /= k.sum()
    return np.convolve(fi, k, mode='same') / np.convolve(np.ones_like(fi), k, mode='same')


def measure(w, f, res):
    grid = np.exp(np.arange(np.log(3400.), np.log(9800.), 1e-4))
    s = smooth(w, f, res, grid)
    pk = []
    for _, l0 in LINES:
        m = np.abs(grid - l0) < 40
        c = np.quantile(s[np.abs(grid - l0) < 250], 0.10)
        pk.append(s[m].max() / c)
    n = s[(grid > 5500) & (grid < 6500)].mean()
    bd = [s[(grid > a) & (grid < b)].mean() / n for a, b in BANDS]
    return np.array(pk), np.array(bd)


def main():
    res = 300.
    if '--res' in sys.argv:
        res = float(sys.argv[sys.argv.index('--res') + 1])
    specs = [a.split('=', 1) for a in sys.argv[1:] if '=' in a]
    wr, fr = load(REF)
    pr, br = measure(wr, fr, res)
    print('peak / local continuum, R = %.0f' % res)
    print('%-14s' % '' + ''.join('%11s' % n for n, _ in LINES))
    print('%-14s' % 'CMFGEN' + ''.join('%11.2f' % x for x in pr))
    out = []
    for name, fn in specs:
        w, f = load(fn)
        p, b = measure(w, f, res)
        out.append((name, b))
        print('%-14s' % name + ''.join('%11.2f' % x for x in p))
    print('\nbands over 5500-6500 A, relative to CMFGEN')
    print('%-14s' % '' + ''.join('%11s' % ('%d-%d' % ab) for ab in BANDS))
    for name, b in out:
        print('%-14s' % name + ''.join('%11.2f' % x for x in b / br))


if __name__ == '__main__':
    main()
