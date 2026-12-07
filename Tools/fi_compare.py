#!/usr/bin/env python3
"""Compare two formal-integral spectra (output.fi_spectrum) of the same state.

  Tools/fi_compare.py <reference> <test> [--res 600] [--npeak 15]

Prints, test over reference:
  * the band luminosities (1000-1500, ..., 12000-25000 A; the bands within
    the common range),
  * the strongest emission peaks of the smoothed reference spectrum: the
    peak luminosity and the peak over the local continuum (the 5 % quantile
    within +-15000 km/s),
  * the smoothed spectra (Gaussian of FWHM lambda/res) pixel by pixel:
    largest, 99 % and median |ratio - 1| per band.
Exit status 1 when a band differs by more than 1 %, a peak by more than 2 %
or the smoothed spectrum by more than 2 % (largest).
"""
import argparse
import sys
import numpy as np

BANDS = [(1000, 1500), (1500, 2000), (2000, 2700), (2700, 2900), (2900, 4000),
         (4000, 5500), (5500, 7000), (7000, 8000), (8000, 9500), (9500, 12000),
         (12000, 25000)]


def load(fn):
    d = np.loadtxt(fn, comments='#')
    return d[:, 0], d[:, 1]


def smooth(wl, f, res):
    """Gaussian of FWHM wl/res on the (uniform in ln wl) grid of the spectrum."""
    dln = np.median(np.diff(np.log(wl)))
    sig = 1.0 / res / 2.3548 / dln
    n = int(4 * sig) + 1
    k = np.exp(-0.5 * (np.arange(-n, n + 1) / sig) ** 2)
    k /= k.sum()
    fs = np.convolve(f, k, mode='same')
    w = np.convolve(np.ones_like(f), k, mode='same')
    return fs / w


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('ref')
    ap.add_argument('test')
    ap.add_argument('--res', type=float, default=600.0)
    ap.add_argument('--npeak', type=int, default=15)
    a = ap.parse_args()
    w0, f0 = load(a.ref)
    w1, f1 = load(a.test)
    if len(w0) != len(w1) or np.max(np.abs(w0 / w1 - 1)) > 1e-7:
        f1 = np.interp(w0, w1, f1)
    ok = True
    print('band [A]          L_ref [erg/s]   test/ref')
    for b1, b2 in BANDS:
        m = (w0 >= b1) & (w0 < b2)
        if m.sum() < 10:
            continue
        l0 = np.trapezoid(f0[m], w0[m])
        l1 = np.trapezoid(f1[m], w0[m])
        r = l1 / l0
        flag = '' if abs(r - 1) <= 0.01 else '  <-- > 1 %'
        ok &= abs(r - 1) <= 0.01
        print(f'{b1:6d}-{b2:<6d}  {l0:13.5e}   {r:9.5f}{flag}')
    l0 = np.trapezoid(f0, w0)
    l1 = np.trapezoid(f1, w0)
    print(f'{"total":13s}  {l0:13.5e}   {l1 / l0:9.5f}')
    s0 = smooth(w0, f0, a.res)
    s1 = smooth(w0, f1, a.res)
    # the strongest peaks of the reference over the local continuum
    lnw = np.log(w0)
    dln = np.median(np.diff(lnw))
    hw = int(15000e5 / 2.998e10 / dln)
    pk = int(1500e5 / 2.998e10 / dln)
    cand = []
    for i in range(pk, len(w0) - pk, max(pk // 4, 1)):
        j = i - pk + np.argmax(s0[i - pk:i + pk + 1])
        if j in (c[0] for c in cand):
            continue
        if s0[j] < s0[max(j - pk, 0):j + pk + 1].max():
            continue
        lo, hi = max(j - hw, 0), min(j + hw + 1, len(w0))
        c0 = np.quantile(s0[lo:hi], 0.05)
        c1 = np.quantile(s1[lo:hi], 0.05)
        if c0 <= 0:
            continue
        cand.append((j, s0[j] / c0, s1[j] / max(c1, 1e-300)))
    cand.sort(key=lambda c: -c[1])
    print(f'\nstrongest peaks (R = {a.res:.0f}): wavelength, peak/cont (ref), test/ref of the peak and of peak/cont')
    for j, p0, p1 in sorted(cand[:a.npeak]):
        rp = s1[j] / s0[j]
        rc = p1 / p0
        flag = '' if max(abs(rp - 1), abs(rc - 1)) <= 0.02 else '  <-- > 2 %'
        ok &= max(abs(rp - 1), abs(rc - 1)) <= 0.02
        print(f'{w0[j]:10.1f}  {p0:7.3f}   {rp:8.5f}  {rc:8.5f}{flag}')
    print(f'\nsmoothed spectra (R = {a.res:.0f}), |test/ref - 1|: largest, 99 %, median')
    edge = 3 * int(1.0 / a.res / 2.3548 / dln)
    for b1, b2 in BANDS + [(0, 1e9)]:
        m = (w0 >= b1) & (w0 < b2)
        m[:edge] = False
        m[-edge:] = False
        m &= s0 > 0
        if m.sum() < 10:
            continue
        d = np.abs(s1[m] / s0[m] - 1)
        flag = '' if d.max() <= 0.02 else '  <-- > 2 %'
        ok &= d.max() <= 0.02
        name = 'all' if b2 > 1e8 else f'{b1}-{b2}'
        print(f'{name:13s}  {d.max():9.2e} {np.quantile(d, 0.99):9.2e} {np.median(d):9.2e}{flag}')
    print('\nPASS' if ok else '\nFAIL')
    return 0 if ok else 1


if __name__ == '__main__':
    sys.exit(main())
