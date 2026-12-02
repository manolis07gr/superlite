"""Extract Fig. 8 spectra of Dessart+2022 (A&A 658, A130) from p9.svg.

Fig. 8 is the Form XObject <g id="source-8"> (used at page offset (302,56)).
All curve/tick paths in it share transform matrix(0.35389,0,0,-0.35389,0.938553,331.441748),
so we calibrate directly in the untransformed ("internal") path coordinates.
"""
import re, sys
import numpy as np

import sys
# usage: fig8_extract.py <page 9 of the paper as SVG (pdftocairo -svg)> <output dir>
SVG = sys.argv[1]
OUT = sys.argv[2]

s = open(SVG).read()
i0 = s.index('<g id="source-8"')
i1 = s.index('</defs>', i0)
src = s[i0:i1]

pat = re.compile(r'<path\b([^>]*?)\bd="([^"]*)"([^>]*)>', re.S)
def attr(a, name):
    m = re.search(name + r'="([^"]*)"', a)
    return m.group(1) if m else None

def parse_d(d):
    toks = re.findall(r'[MLCZmlcz]|-?[0-9.]+(?:[eE][-+]?\d+)?', d)
    pts = []; cmd = None; k = 0
    while k < len(toks):
        t = toks[k]
        if t.isalpha():
            cmd = t; k += 1
            if cmd in 'Zz': continue
            continue
        if cmd in ('M', 'L'):
            pts.append((float(toks[k]), float(toks[k+1]))); k += 2
        elif cmd == 'C':
            pts.append((float(toks[k+4]), float(toks[k+5]))); k += 6
        else:
            raise ValueError('cmd %s' % cmd)
    return np.array(pts)

paths = []
for m in pat.finditer(src):
    a = m.group(1) + m.group(3)
    paths.append(dict(stroke=attr(a, 'stroke'), sw=attr(a, 'stroke-width'),
                      tr=attr(a, 'transform'), d=m.group(2)))

TR = 'matrix(0.35389, 0, 0, -0.35389, 0.938553, 331.441748)'

# --- x calibration from major ticks (stroke-width 2, vertical, on bottom axis y=93.603608)
xt = sorted({round(p[0, 0], 6) for p in (parse_d(q['d']) for q in paths
             if q['stroke'] == 'rgb(0%, 0%, 0%)' and q['sw'] == '2' and q['tr'] == TR)
             if len(p) == 2 and p[0, 0] == p[1, 0] and abs(p[0, 1] - 93.603608) < 1e-3
             and abs(p[1, 1] - p[0, 1] - 5.0) < 0.1})
xt = np.array(xt)
labels = np.arange(2000, 2000 + 1000 * len(xt), 1000.)   # tick labels 2000..9000 (read from glyphs)
ax, bx = np.polyfit(xt, labels, 1)
xres = labels - (ax * xt + bx)
# --- y major ticks (left axis, horizontal, x=57.604593)
yt = sorted({round(p[0, 1], 6) for p in (parse_d(q['d']) for q in paths
             if q['stroke'] == 'rgb(0%, 0%, 0%)' and q['sw'] == '2' and q['tr'] == TR)
             if len(p) == 2 and p[0, 1] == p[1, 1] and abs(p[0, 0] - 57.604593) < 1e-3
             and abs(p[1, 0] - 62.604829) < 1e-3})
yt = np.array(yt)

# --- curves
order = ['he2p9', 'he3p3', 'he3p5', 'he4p0', 'he4p5', 'he5p0', 'he6p0', 'he7p0', 'he8p0', 'he12p0']
curves = [q for q in paths if q['stroke'] != 'rgb(0%, 0%, 0%)' and q['stroke'] and len(q['d']) > 1000]
assert all(q['tr'] == TR for q in curves)
colors = []
for q in curves:
    if q['stroke'] not in colors: colors.append(q['stroke'])
assert len(colors) == 10, colors
# horizontal stubs at right edge (x 676.32-712.80) mark each curve's zero level
stubs = {}
for q in paths:
    if q['stroke'] in colors and len(q['d']) < 200:
        p = parse_d(q['d'])
        if len(p) == 2 and p[0, 1] == p[1, 1] and abs(p[0, 0] - 676.320263) < 1e-3:
            stubs[q['stroke']] = p[0, 1]
base = np.array([stubs[c] for c in colors])
step = -np.mean(np.diff(base))
y0 = base[-1]          # he12p0 zero level == bottom frame (93.603608)

def X2lam(X): return ax * X + bx
def Y2y(Y): return (Y - y0) / step

info = []
for im, c in enumerate(colors):
    name = order[im]
    off = round(Y2y(stubs[c]), 6)
    for q in curves:
        if q['stroke'] != c: continue
        p = parse_d(q['d'])
        kind = 'full' if q['sw'] == '2' else 'he1'
        lam = X2lam(p[:, 0]); y = Y2y(p[:, 1])
        srt = np.argsort(lam, kind='stable')
        lam, y = lam[srt], y[srt]
        nonmono = int(np.sum(np.diff(p[:, 0]) < 0))
        fn = '%s/fig8_%s_%s.txt' % (OUT, name, kind)
        hdr = ('Dessart, Hillier & Kuncarayakti 2022 (A&A 658, A130) Fig. 8, model %s, %s\n'
               'extracted from vector paths of p9.svg (path stroke %s, width %s)\n'
               'col1: wavelength [A]; col2: plotted y (Normalised and Shifted), unit = vertical shift step\n'
               'between consecutive models; this curve\'s zero level (shift) = %.4f\n'
               % (name, 'thick line: full spectrum' if kind == 'full' else
                  'thin line: continuum + He I bound-bound only', c, q['sw'], off))
        np.savetxt(fn, np.c_[lam, y], fmt='%.3f %.6f', header=hdr)
        info.append((name, kind, len(lam), lam.min(), lam.max(), off, y.max() - off, nonmono))

print('x ticks internal:', xt)
print('x calib: lam = %.9f * X + %.6f ; tick residuals max %.3g A' % (ax, bx, abs(xres).max()))
print('A per internal unit %.6f ; per page pt %.4f' % (ax, ax / 0.35389))
print('frame X 57.604593..712.801009 ->', X2lam(57.604593), X2lam(712.801009))
print('y ticks internal:', yt, ' -> y units', Y2y(yt))
print('baselines internal', base, 'step', step, 'diffs', np.diff(base))
print('frame top y =', Y2y(926.645043))
for r in info:
    print('%-7s %-4s n=%5d lam %.1f-%.1f off=%.3f maxabove=%.3f nonmono=%d' % r)
