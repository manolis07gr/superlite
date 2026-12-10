#!/usr/bin/env python3
"""CMFGEN spectra of model X of Dessart, Audit & Hillier (2015, MNRAS 449, 4304) from the vector curves
of their Fig. 11 (F_lambda, normalised and shifted, 1500-8000 A; 20.8, 41.7, 62.5 ... 208.3 d after the
onset of the interaction, top to bottom).  The page as SVG: pdftocairo -svg -f 13 -l 13 paper.pdf p13.svg.
Calibration from the tick marks (SVG points): x = 140.21 at 2000 A, 57.457 pt per 1000 A (ticks to
8000 A at 484.95); y = 627.51 at 0, 64.725 pt per unit (downwards).  The curves are the nine black
strokes of width 0.87 with > 1000 points.  Each curve is F_lambda / F_lambda(Halpha peak) shifted by
0.75 x (8 - i), i = 0 for 20.8 d: every Halpha peak sits at exactly shift + 1 and the 208.3 d curve
spans 0 to 1; the shift is removed here.  The figure is decimated to ~1800 points (~3.6 A apart).
Writes <out>_<age>.txt (wavelength [A], F_lambda in plot units) for each epoch, and, with --t, the
linear interpolation in time between the two bracketing epochs, each first normalised over 5100-5400 A.
usage: d15_fig11_extract.py p13.svg outprefix [--t 29.9]"""
import sys, numpy as np
sys.path.insert(0, __file__.rsplit('/', 1)[0])
from d15_fig5_extract import paths
AGES = [20.8, 41.7, 62.5, 83.3, 104.2, 125.0, 145.8, 166.7, 208.3]

def spectra(svg):
    cur = []
    for o in paths(svg):
        if abs(o['w'] - 0.87) > 0.05: continue
        for S in o['segs']:
            if len(S) > 1000: cur.append(np.array(S))
    cur.sort(key=lambda a: a[:, 1].min())
    assert len(cur) == len(AGES), len(cur)
    out = {}
    for age, a in zip(AGES, cur):
        lam = 2000 + (a[:, 0] - 140.21) / 57.457 * 1000; f = (627.51 - a[:, 1]) / 64.725 - 0.75 * (8 - AGES.index(age))
        o = np.argsort(lam, kind='stable'); lam, f = lam[o], f[o]
        u, i = np.unique(np.round(lam, 3), return_index=True); out[age] = (u, f[i])
    return out

if __name__ == '__main__':
    svg, pre = sys.argv[1], sys.argv[2]
    t = float(sys.argv[sys.argv.index('--t') + 1]) if '--t' in sys.argv else None
    sp = spectra(svg)
    for age, (l, f) in sp.items():
        np.savetxt('%s_%.1f.txt' % (pre, age), np.c_[l, f], fmt='%.3f %.5f')
    if t is not None:
        a = max(x for x in AGES if x <= t); b = min(x for x in AGES if x >= t); w = (t - a) / (b - a) if b > a else 0
        g = np.arange(1600, 7990, 2.0)
        def nn(age):
            l, f = sp[age]; fi = np.interp(g, l, f); return fi / np.median(fi[(g > 5100) & (g < 5400)])
        np.savetxt('%s_%.1f.txt' % (pre, t), np.c_[g, (1 - w) * nn(a) + w * nn(b)], fmt='%.3f %.5f',
                   header='interpolated %.1f d: %.3f x %.1f d + %.3f x %.1f d (each normalised over 5100-5400 A)' % (t, 1 - w, a, w, b))
        print('wrote %s_%.1f.txt (%.3f x %.1f d + %.3f x %.1f d)' % (pre, t, 1 - w, a, w, b))
