#!/usr/bin/env python3
"""Regression record for the interaction-SN analogs.

Each analog's emergent spectrum (output.fi_spectrum, or a CMFGEN-style two-column
file) is reduced to a few numbers:
  - band ratios: mean L_lambda in 3700-4500, 4500-5300, 6200-7000, 7000-8000 and
    8000-9000 A over the mean in 5300-5900 A (the normalization used for the
    observation comparisons in the Runs/ READMEs);
  - L(3500-10000 A);
  - EW and peak/continuum of the class's diagnostic lines (+-W around the line,
    linear continuum from the windows at -(W+60)..-(W+20) and +(W+20)..+(W+60)).
    The sign convention is emission positive.

  record NAME SPEC [--lines SET] [--note TEXT]   store NAME's metrics (overwrites)
  check  NAME SPEC [--btol 0.03] [--ewtol 0.15]  compare SPEC with the record
  show   [NAME]                                  print the record
  floor  NAME RUN:i,j [RUN:i,j ...] [SPEC ...]    per-line EW floor of NAME: the larger of
         twice the scatter (sample std) of the Monte Carlo spectrum's EWs over the
         given iteration pairs (each the mean of iterations i and j of RUN's
         output.flx_luminos, 1-based) and twice that of the given FI spectra
         (arguments without ':', at least two); check then fails a line only if
         |dEW| > max(EWTOL*|EW| + 1 A, floor)

Monte Carlo records (--mc): SPEC is a run directory; its output.flx_grid and
output.flx_luminos (one row per iteration, L per bin) give the bands and L as
exact bin-overlap integrals, the mean of the last --mcits iterations (default
2).  No lines (the bins are too wide).  A record taken with --mc is checked in
the same mode (SPEC again a run directory).

A code change goes in only if every analog's FI-only spectrum on its saved
state passes check.  The tolerances cover Monte Carlo noise: two runs from the
same state agree to <= 2 % in the bands (D16A20H runH4/runH5).
"""
import argparse, json, os, sys
import numpy as np

REC = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'regress', 'analogs.json')
BANDS = [(3700, 4500), (4500, 5300), (6200, 7000), (7000, 8000), (8000, 9000)]
NORM = (5300, 5900)
LINESETS = {
    'iin': [('Ha', 6563, 60), ('Hb', 4861, 50), ('HeI5876', 5876, 40),
            ('HeII4686', 4686, 30), ('CIII4650', 4650, 20)],
    'icn': [('CIII4650', 4650, 60), ('CIII5696', 5696, 60), ('CIV5801', 5801, 60),
            ('CII6580', 6580, 60), ('OI7774', 7774, 60), ('OI8446', 8446, 60)],
    'ibn': [('HeI5876', 5876, 60), ('HeI6678', 6678, 60), ('HeI7065', 7065, 60),
            ('HeII4686', 4686, 40), ('CaII8500', 8580, 120)],
    'none': [],
}


def load(path):
    d = np.loadtxt(path, comments='#')
    l, f = d[:, 0], d[:, 1]
    o = np.argsort(l)
    return l[o], f[o]


def meas(l, f, lc, w):
    def win(a, b):
        return (l > lc + a) & (l < lc + b)
    c1, c2 = (-(w + 60), -(w + 20)), (w + 20, w + 60)
    fl, fr = np.median(f[win(*c1)]), np.median(f[win(*c2)])
    xl, xr = lc + np.mean(c1), lc + np.mean(c2)
    m = win(-w, w)
    cont = fl + (fr - fl) * (l[m] - xl) / (xr - xl)
    r = f[m] / cont
    return float(np.trapezoid(r - 1, l[m])), float(r.max())


def metrics(path, lineset):
    l, f = load(path)
    def mean(a, b):
        q = (l > a) & (l < b)
        return float(np.trapezoid(f[q], l[q]) / (l[q][-1] - l[q][0]))
    n = mean(*NORM)
    q = (l > 3500) & (l < 10000)
    out = {'bands': {'%d-%d' % b: round(mean(*b) / n, 4) for b in BANDS},
           'L_3500_10000': float('%.4e' % np.trapezoid(f[q], l[q])),
           'lines': {}}
    for nm, lc, w in LINESETS[lineset]:
        ew, pk = meas(l, f, lc, w)
        out['lines'][nm] = {'ew': round(ew, 2), 'peak': round(pk, 3)}
    return out


def mc_metrics(run, nits):
    hdr, body = open(os.path.join(run, 'output.flx_grid')).read().split('\n', 1)
    ng = int(hdr.split()[1])  # header line: '#  ng nmu nom'; then the ng+1 bin edges [cm]
    e = np.array(body.split()[:ng + 1], float) * 1e8
    rows = [np.array(r.split(), float) for r in open(os.path.join(run, 'output.flx_luminos'))
            if r.strip() and not r.lstrip().startswith('#')]
    if len(rows) < nits:
        sys.exit('%s: %d iterations in output.flx_luminos, --mcits %d' % (run, len(rows), nits))
    L = np.mean(rows[-nits:], axis=0)
    lo, hi = e[:len(L)], e[1:len(L) + 1]
    def tot(a, b):
        return float((L * np.clip(np.minimum(hi, b) - np.maximum(lo, a), 0, None) / (hi - lo)).sum())
    n = tot(*NORM) / (NORM[1] - NORM[0])
    return {'bands': {'%d-%d' % b: round(tot(*b) / (b[1] - b[0]) / n, 4) for b in BANDS},
            'L_3500_10000': float('%.4e' % tot(3500, 10000)), 'lines': {}}


def mc_lines(run, its, lineset):
    """Line EWs of the Monte Carlo spectrum: mean L per bin of iterations its, the record's windows."""
    hdr, body = open(os.path.join(run, 'output.flx_grid')).read().split('\n', 1)
    ng = int(hdr.split()[1])
    e = np.array(body.split()[:ng + 1], float) * 1e8
    rows = [np.array(r.split(), float) for r in open(os.path.join(run, 'output.flx_luminos'))
            if r.strip() and not r.lstrip().startswith('#')]
    L = np.mean([rows[i - 1] for i in its], axis=0)
    lo, hi = e[:len(L)], e[1:len(L) + 1]
    l, f = 0.5 * (lo + hi), L / (hi - lo)
    return {nm: meas(l, f, lc, w)[0] for nm, lc, w in LINESETS[lineset]}


def rd():
    return json.load(open(REC)) if os.path.exists(REC) else {}


def main():
    p = argparse.ArgumentParser()
    p.add_argument('cmd', choices=['record', 'check', 'show', 'floor'])
    p.add_argument('name', nargs='?')
    p.add_argument('spec', nargs='*')
    p.add_argument('--lines', default='iin', choices=sorted(LINESETS))
    p.add_argument('--note', default='')
    p.add_argument('--btol', type=float, default=0.03)
    p.add_argument('--ewtol', type=float, default=0.15)
    p.add_argument('--mc', action='store_true', help='SPEC is a run directory: Monte Carlo bands and L')
    p.add_argument('--mcits', type=int, default=2, help='--mc: mean of the last N iterations')
    a = p.parse_args()
    db = rd()
    if a.cmd == 'show':
        for k, v in db.items():
            if a.name in (None, k):
                print(k, json.dumps(v, indent=1))
        return
    if a.cmd == 'floor':
        ref = db[a.name]
        pairs, fis = [], []
        for x in a.spec:
            if ':' in x:
                run, its = x.rsplit(':', 1)
                pairs.append((run, [int(i) for i in its.split(',')]))
            else:
                fis.append(x)
        if len(fis) == 1:
            sys.exit('floor: at least two FI spectra')
        ews = [mc_lines(r, its, ref['lineset']) for r, its in pairs]
        few = [metrics(f, ref['lineset'])['lines'] for f in fis]
        for k in ref['lines']:
            v = np.array([e[k] for e in ews])
            sd = float(np.std(v, ddof=1)) if len(v) > 1 else 0.0
            w = np.array([e[k]['ew'] for e in few])
            sf = float(np.std(w, ddof=1)) if len(w) > 1 else 0.0
            ref['lines'][k]['ewfloor'] = round(2 * max(sd, sf), 2)
            print('%-10s MC EW %s  std %.2f | FI EW %s  std %.2f | floor %.2f' % (
                k, ' '.join('%.1f' % x for x in v), sd, ' '.join('%.2f' % x for x in w), sf, 2 * max(sd, sf)))
        ref['ewfloor_from'] = ' '.join(a.spec)
        json.dump(db, open(REC, 'w'), indent=1, sort_keys=True)
        return
    if len(a.spec) > 1:
        sys.exit('one SPEC')
    a.spec = a.spec[0] if a.spec else None
    if a.cmd == 'record':
        if a.mc:
            m = mc_metrics(a.spec, a.mcits)
            m.update(lineset='none', source='mc', mcits=a.mcits, note=a.note)
        else:
            m = metrics(a.spec, a.lines)
            m.update(lineset=a.lines, note=a.note)
        db[a.name] = m
        os.makedirs(os.path.dirname(REC), exist_ok=True)
        json.dump(db, open(REC, 'w'), indent=1, sort_keys=True)
        print('recorded', a.name, json.dumps(m['bands']))
        return
    ref = db[a.name]
    if ref.get('source') == 'mc':
        m = mc_metrics(a.spec, ref.get('mcits', 2))
    elif a.mc:
        sys.exit('%s is not a Monte Carlo record' % a.name)
    else:
        m = metrics(a.spec, ref['lineset'])
    bad = []
    for k, v in ref['bands'].items():
        d = m['bands'][k] / v - 1
        flag = abs(d) > a.btol
        bad += [k] if flag else []
        print('%-10s ref %.3f new %.3f %+6.1f%% %s' % (k, v, m['bands'][k], 100 * d, 'FAIL' if flag else ''))
    d = m['L_3500_10000'] / ref['L_3500_10000'] - 1
    flag = abs(d) > a.btol
    bad += ['L'] if flag else []
    print('%-10s ref %.3e new %.3e %+6.1f%% %s' % ('L', ref['L_3500_10000'], m['L_3500_10000'], 100 * d, 'FAIL' if flag else ''))
    for k, v in ref['lines'].items():
        e0, e1 = v['ew'], m['lines'][k]['ew']
        flag = abs(e1 - e0) > max(a.ewtol * abs(e0) + 1.0, v.get('ewfloor', 0.0))
        bad += [k] if flag else []
        print('%-10s EW ref %7.2f new %7.2f  peak %.3f -> %.3f %s' % (k, e0, e1, v['peak'], m['lines'][k]['peak'], 'FAIL' if flag else ''))
    print('PASS' if not bad else 'FAIL: ' + ', '.join(bad))
    sys.exit(1 if bad else 0)


if __name__ == '__main__':
    main()
