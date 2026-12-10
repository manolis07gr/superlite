#!/usr/bin/env python3
"""Line peaks and bands of Icn spectra against CMFGEN's he12p0 (Dessart+22 Fig. 8).

  Tools/icn_lines.py name=output.fi_spectrum [name=...] [--res 300] [--vmax 2150]
                     [--mask name:LINE=masked.fi_spectrum ...]

Each spectrum (and the CMFGEN reference, Runs/iin_day20/D22U12N/fig8_he12p0_full.txt) is
smoothed to R (Gaussian, default 300) on a common ln-lambda grid. The local continuum of a
line is the 10 % quantile of the smoothed flux within +-250 A. Per line, within the line's
own velocity extent (its components +- vmax km/s, the outer edge of the dense shell; the old
+-40 A window reached the 7287 A feature next to C II 7234):
  peak  the maximum over the continuum;
  EW    the integral of (F - C)/C [A], emission positive.
Neighbouring lines inside that extent still count. --mask gives a spectrum of the same model
with the lines of one species removed in the window (in_fi_mask); LINE is a label of LINES
(e.g. 'C II 7234'). The line's own EW is then EW(model) - EW(masked), printed separately.
Bands: the mean flux in each band over that of 5500-6500 A, divided by CMFGEN's.
"""
import sys
import numpy as np

# label, component wavelengths [A, air]
LINES = [('4650', (4647.4, 4650.3, 4651.5)), ('C III 5696', (5695.9,)), ('C IV 5801', (5801.3, 5812.0)),
         ('C II 6580', (6578.1, 6582.9)), ('C II 7234', (7231.3, 7236.4)), ('O I 7774', (7771.9, 7775.4)),
         ('O I 8446', (8446.4,)), ('9234', (9234.0, 9262.7))]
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


def measure(w, f, res, vmax):
    grid = np.exp(np.arange(np.log(3400.), np.log(9800.), 1e-4))
    s = smooth(w, f, res, grid)
    pk, ew = [], []
    for _, comp in LINES:
        lc = 0.5 * (min(comp) + max(comp))
        lo, hi = min(comp) * (1 - vmax / 2.99792458e5), max(comp) * (1 + vmax / 2.99792458e5)
        m = (grid >= lo) & (grid <= hi)
        c = np.quantile(s[np.abs(grid - lc) < 250], 0.10)
        pk.append(s[m].max() / c if m.any() else np.nan)
        ew.append(np.trapezoid(s[m] / c - 1.0, grid[m]) if m.sum() > 1 else np.nan)
    n = s[(grid > 5500) & (grid < 6500)].mean()
    bd = [s[(grid > a) & (grid < b)].mean() / n for a, b in BANDS]
    return np.array(pk), np.array(ew), np.array(bd)


def main():
    res, vmax = 300., 2150.
    args = sys.argv[1:]
    if '--res' in args:
        res = float(args[args.index('--res') + 1])
    if '--vmax' in args:
        vmax = float(args[args.index('--vmax') + 1])
    masks = [args[i + 1] for i, a in enumerate(args) if a == '--mask']
    specs = [a.split('=', 1) for i, a in enumerate(args) if '=' in a and (i == 0 or args[i - 1] != '--mask')]
    wr, fr = load(REF)
    pr, er, br = measure(wr, fr, res, vmax)
    res_ = {'CMFGEN': (pr, er)}
    out = []
    for name, fn in specs:
        w, f = load(fn)
        p, e, b = measure(w, f, res, vmax)
        res_[name] = (p, e)
        out.append((name, b))
    print('peak / local continuum within each line\'s own extent (+-%.0f km/s), R = %.0f' % (vmax, res))
    print('%-14s' % '' + ''.join('%11s' % n for n, _ in LINES))
    for name in res_:
        print('%-14s' % name + ''.join('%11.2f' % x for x in res_[name][0]))
    print('\nEW [A] (emission > 0) within the same extent')
    for name in res_:
        print('%-14s' % name + ''.join('%11.1f' % x for x in res_[name][1]))
    if masks:
        labels = [n for n, _ in LINES]
        print('\nown EW of a species [A] = EW(model) - EW(model with its lines masked)')
        for mk in masks:
            key, fn = mk.split('=', 1)
            name, line = key.split(':', 1)
            j = labels.index(line)
            w, f = load(fn)
            _, e, _ = measure(w, f, res, vmax)
            print('%-14s %-11s EW %7.1f  masked %7.1f  own %7.1f' % (name, line, res_[name][1][j], e[j],
                                                                   res_[name][1][j] - e[j]))
    print('\nbands over 5500-6500 A, relative to CMFGEN')
    print('%-14s' % '' + ''.join('%11s' % ('%d-%d' % ab) for ab in BANDS))
    for name, b in out:
        print('%-14s' % name + ''.join('%11.2f' % x for x in b / br))


if __name__ == '__main__':
    main()
