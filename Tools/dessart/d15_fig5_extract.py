#!/usr/bin/env python3
"""Structure of model X of Dessart, Audit & Hillier (2015, MNRAS 449, 4304; arXiv:1503.05463),
the SN 2010jl-like interaction model, at 29.9 d after the onset of interaction, from the vector
curves of their Fig. 5 (T, V, rho and the radiative luminosity of the 8 energy groups against
radius, HERACLES).  Writes the same npz as fig34_extract.py (rT, T [kK], rV, V [1e8 cm/s], rR,
lrho, rL<i>, lL<i>; radii in 1e15 cm) for build_modelA.py.
The page as SVG: pdftocairo -svg -f 7 -l 7 paper.pdf p7.svg.
Calibration from the tick marks (SVG points): radius 0 at x = 99.34 (left column) and 331.96
(right), 9.6275 pt per 1e15 cm (minor ticks every 1e15, frame edge at 20e15).  T: 1e5, 1e4, 1e3 K
at y = 67.98, 115.63, 163.27.  V: 6000 km/s at 177.57 to 0 at 272.87.  rho: 1e-11 at 287.16 to
1e-18 at 382.46.  L: 1e43 at 177.58 to 1e36 at 272.87 erg/s.  The curves are the strokes of width
5.58 inside each frame; the groups are told apart by colour (legend of the bottom-right panel:
1 dark blue ... 8 dark red).
usage: d15_fig5_extract.py p7.svg out.npz"""
import re, sys, numpy as np

def paths(svg):
    s = open(svg).read(); out = []
    for p in re.findall(r'<path ([^>]*)/>', s):
        m = re.search(r'd="([^"]*)"', p)
        if not m: continue
        toks = re.findall(r'[MLCZmlcz]|-?\d+\.?\d*(?:e-?\d+)?', m.group(1))
        P = []; i = 0; cmd = None; segs = []
        while i < len(toks):
            t = toks[i]
            if t in 'MLCZmlcz':
                cmd = t; i += 1
                if t == 'M' and P: segs.append(P); P = []
                continue
            if cmd == 'C': P.append((float(toks[i + 4]), float(toks[i + 5]))); i += 6
            else: P.append((float(t), float(toks[i + 1]))); i += 2
        if P: segs.append(P)
        tr = re.search(r'transform="matrix\(([^)]*)\)"', p)
        a, b, c, d, e, f = [float(x) for x in tr.group(1).split(',')] if tr else (1, 0, 0, 1, 0, 0)
        segs = [[(a * x + c * y + e, b * x + d * y + f) for x, y in S] for S in segs]
        w = re.search(r'stroke-width="([^"]*)"', p); col = re.search(r'stroke="([^"]*)"', p)
        out.append(dict(segs=segs, w=float(w.group(1)) * abs(a) if w else 0., col=col.group(1) if col else None))
    return out

GROUPS = ['rgb(0%, 0%, 49.804688%)', 'rgb(0%, 6.272888%, 100%)', 'rgb(0%, 64.646912%, 100%)',
          'rgb(24.705505%, 100%, 71.679688%)', 'rgb(71.679688%, 100%, 24.705505%)',
          'rgb(100%, 72.851562%, 0%)', 'rgb(100%, 18.821716%, 0%)', 'rgb(49.804688%, 0%, 0%)']
PAN = {  # frame x0, x1, y0, y1; radius zero; y calibration (y_a, v_a, y_b, v_b; log or linear)
    'T':   ((97.98, 291.84, 67.98, 163.27), 99.34, (67.98, 5., 163.27, 3.), True),
    'V':   ((97.98, 291.84, 177.57, 272.87), 99.34, (177.57, 6000., 272.87, 0.), False),
    'rho': ((97.98, 291.84, 287.16, 382.46), 99.34, (287.16, -11., 382.46, -18.), True),
    'L':   ((330.61, 524.46, 177.57, 272.87), 331.96, (177.58, 43., 272.87, 36.), True)}
SCALE = 9.6275

def curves(P, name):
    (x0, x1, y0, y1), xz, (ya, va, yb, vb), _ = PAN[name]; out = {}
    for o in P:
        if o['w'] < 0.4: continue                     # thick strokes only (0.56 pt)
        for S in o['segs']:
            xs = np.array([q[0] for q in S]); ys = np.array([q[1] for q in S])
            # a curve may run beyond its frame, where the plot clips it (the
            # groups below 1e36 erg/s near r = 0): keep a segment mostly inside
            # the frame, and its points inside
            ins = (xs >= x0 - 1) & (xs <= x1 + 1) & (ys >= y0 - 0.2) & (ys <= y1 + 0.2)
            if len(S) < 3 or ins.mean() < 0.5:
                continue
            xs, ys = xs[ins], ys[ins]
            r = (xs - xz) / SCALE; v = va + (ys - ya) * (vb - va) / (yb - ya)
            out.setdefault(o['col'], []).append((r, v))
    return {k: (np.concatenate([a for a, b in v]), np.concatenate([b for a, b in v])) for k, v in out.items()}

def main(svg, npz):
    P = paths(svg); res = {}
    T = curves(P, 'T'); V = curves(P, 'V'); R = curves(P, 'rho'); L = curves(P, 'L')
    one = lambda d: max(d.values(), key=lambda q: len(q[0]))
    r, t = one(T); res['rT'], res['T'] = r, 10 ** t / 1e3
    r, v = one(V); res['rV'], res['V'] = r, v * 1e5 / 1e8
    r, l = one(R); res['rR'], res['lrho'] = r, l
    for i, c in enumerate(GROUPS):
        if c not in L: raise SystemExit('group %d (%s) not found; colours: %s' % (i + 1, c, list(L)))
        res['rL%d' % i], res['lL%d' % i] = L[c]
    np.savez(npz, **res)
    for k in ('rT', 'rV', 'rR'): print(k, len(res[k]), '%.3f-%.3f' % (res[k].min(), res[k].max()))
    print('T %.2f-%.2f kK, V max %.0f km/s, log rho %.2f..%.2f' % (res['T'].min(), res['T'].max(),
          res['V'].max() * 1e3, res['lrho'].min(), res['lrho'].max()))
    for i in range(8):
        r = res['rL%d' % i]; l = res['lL%d' % i]; o = np.argsort(r)
        print('group %d: %d pts, L(outer) %.3e' % (i + 1, len(r), 10 ** l[o][-1]))

if __name__ == '__main__':
    main(sys.argv[1], sys.argv[2])
