#!/usr/bin/env python3
"""Rescale CMFGEN XzV_IN departure coefficients so that a DC_METH R start keeps
SuperLite's ionization.

CMFGEN rebuilds the populations from the XzV_IN files with the top ion of each
species (the stage above the highest XzV_IN file) at its LTE density for the
model's T and n_e; every lower stage follows from its departure coefficients
relative to the stage above.  Where the gas is far from LTE ionization (the
He-rich shell at 7-8 kK) that rebuild resets e.g. He II from 2e9 to 4e5 cm^-3.

This script reads, for the highest XzV_IN stage of every species, the
next-ion density SuperLite intended (column 2 of each depth header of XzV_IN)
and the one CMFGEN actually used (the 'Ion Density' row of XzVPRRR from a run
started from those files), and multiplies that stage's departure coefficients
by intended / used, interpolated in log r.  Repeat until the PRRR ion densities
match.

usage: dc_rescale_top.py <dir with XzV_IN> <dir with XzVPRRR of a run from them> <out dir>
"""
import os, re, sys, glob
import numpy as np

STAGE = {'I': 1, '2': 2, 'III': 3, 'IV': 4, 'V': 5, 'SIX': 6}
PAT = re.compile(r'^(He|Ca|Co|Fe|Mg|Ne|Nk|Sk|C|N|O|S)(I|2|III|IV|V|SIX)_IN$')


def num(s):
    return float(re.sub(r'(\d)([-+]\d{3})$', r'\1E\2', s))


def read_in(fn):
    """header tokens, list of (depth header tokens, b array); with a '!Format date' line the
    depth headers have 7 values, else 4"""
    lines = open(fn).read().splitlines()
    fmt = any('!Format date' in l for l in lines[:10])
    if fmt:
        lines = lines[next(i for i, l in enumerate(lines) if '!Format date' in l) + 1:]
    toks = ' '.join(lines).split()
    nh = 7 if fmt else 4
    hdr = toks[:4]
    nlev, nd = int(float(hdr[2])), int(float(hdr[3]))
    out, p = [], 4
    for _ in range(nd):
        h = toks[p:p + nh][:4]; p += nh
        b = np.array([num(t) for t in toks[p:p + nlev]]); p += nlev
        out.append((h, b))
    return hdr, out


def write_in(fn, hdr, recs):
    with open(fn, 'w') as f:
        # with '!Format date' (see superlite2cmfgen_dc.py): no b-1 guess by CMFGEN, 7-value depth records
        f.write('                 24-FEB-2004              !Format date\n')
        f.write(' %s %s %s %s\n' % tuple(hdr))
        for h, b in recs:
            f.write(' %s 0.0 0.0 1.0\n' % ' '.join(h[:4]))
            for i in range(0, len(b), 8):
                f.write(' ' + ' '.join('%.5e' % x for x in b[i:i + 8]) + '\n')
            f.write('\n')


def read_prrr_ion(fn):
    """radius [1e10 cm] and 'Ion Density' per CMFGEN depth"""
    r, ion = [], []
    lines = open(fn).read().splitlines()
    sec = None
    for l in lines:
        s = l.strip()
        if not s:
            continue
        if re.match(r'^-?\d', s):
            if sec == 'Radius':
                r += [num(t) for t in s.split()]
            elif sec == 'Ion Density':
                ion += [num(t) for t in s.split()]
            sec = None if sec in ('Radius', 'Ion Density') else sec
        else:
            sec = 'Radius' if s.startswith('Radius') else ('Ion Density' if s.startswith('Ion Density') else None)
    return np.array(r), np.array(ion)


def main(indir, rundir, out):
    os.makedirs(out, exist_ok=True)
    files = {}
    for fn in glob.glob(os.path.join(indir, '*_IN')):
        m = PAT.match(os.path.basename(fn))
        if m:
            files.setdefault(m.group(1), []).append((STAGE[m.group(2)], fn))
    for sp, lst in sorted(files.items()):
        lst.sort()
        for st, fn in lst:
            name = os.path.basename(fn)
            hdr, recs = read_in(fn)
            if st == lst[-1][0]:
                pr = os.path.join(rundir, name[:-3] + 'PRRR')
                r, ion = read_prrr_ion(pr)
                o = np.argsort(r)
                for k, (h, b) in enumerate(recs):
                    rr, want = float(h[0]), float(h[1])
                    have = np.exp(np.interp(np.log(rr), np.log(r[o]), np.log(np.maximum(ion[o], 1e-300))))
                    s = want / have if want > 0 and have > 0 else 1.0
                    recs[k] = (h, b * s)
                print('%-6s top stage: scale at depth records %s' % (
                    name[:-3], ' '.join('%.1e' % (float(h[1]) / max(1e-300, np.exp(np.interp(np.log(float(h[0])), np.log(r[o]), np.log(np.maximum(ion[o], 1e-300))))))
                                        for h, _ in recs[::5])))
            write_in(os.path.join(out, name), hdr, recs)


if __name__ == '__main__':
    main(*sys.argv[1:4])
