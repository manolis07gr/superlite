#!/usr/bin/env python3
"""Correct CMFGEN XzV_IN departure coefficients so that a DC_METH R start has
SuperLite's ionization, using the start populations of a NUM_ITS = 0 run.

CMFGEN's start from departure coefficients did not reproduce SuperLite's ion
fractions in the 7-8 kK He shell of the Ibn twin (He II 4e5 against 2e9 cm^-3),
although the files carry SuperLite's populations; the cause inside CMFGEN's
set-up is not identified.  Since every stage follows from its departure
coefficients relative to the stage above (n_j = b_j n*_j(n_j+1)), multiplying
the b of all levels of stage j by
    f_j = (n_j / n_j+1)_SuperLite / (n_j / n_j+1)_CMFGEN start
corrects each ratio; the species total is renormalized by CMFGEN.  Repeat with
a new NUM_ITS = 0 run until f_j ~ 1.

usage: dc_fix_ionization.py <XzV_IN dir> <NUM_ITS=0 run dir (POPxxx)> <SuperLite output.nltex> <out dir>
"""
import os, re, sys, glob
import numpy as np
sys.path.insert(0, os.path.dirname(__file__))
from dc_rescale_top import read_in, write_in, PAT, STAGE

POPF = {'He': 'POPHE', 'C': 'POPCARB', 'N': 'POPNIT', 'O': 'POPOXY', 'Ne': 'POPNEON', 'Mg': 'POPMAG',
        'Sk': 'POPSIL', 'S': 'POPSUL', 'Ca': 'POPCAL', 'Fe': 'POPIRON', 'Co': 'POPCOB', 'Nk': 'POPNICK'}
ZOF = {'He': 2, 'C': 6, 'N': 7, 'O': 8, 'Ne': 10, 'Mg': 12, 'Sk': 14, 'S': 16, 'Ca': 20, 'Fe': 26, 'Co': 27, 'Nk': 28}
ROM = {'I': 1, 'II': 2, 'III': 3, 'IV': 4, 'V': 5, 'VI': 6, 'VII': 7}


def read_pop(fn):
    """{stage: total population (ND)}, including the top stage (ion density after the last block)"""
    L = open(fn).read().splitlines()
    nd = int(next(l for l in L if l.strip().startswith('ND:')).split()[1])
    blocks, cur, buf = [], None, []
    for l in L:
        m = re.match(r'\s*Number of (\S+) levels:\s*(\d+)', l)
        if m:
            if cur: blocks.append((cur, buf))
            cur, buf = (m.group(1), int(m.group(2))), []
            continue
        if cur and re.match(r'^\s*-?\d', l):
            try:
                buf += [float(x.replace('D', 'E')) for x in l.split()]
            except ValueError:
                pass
    blocks.append((cur, buf))
    out = {}
    for (name, nl), b in blocks:
        st = STAGE[re.sub(r'^(He|Ca|Co|Fe|Mg|Ne|Nk|Sk|C|N|O|S)', '', name)]
        a = np.array(b)
        out[st] = a[:nl * nd].reshape(nd, nl).sum(1)
        if len(a) >= nl * nd + nd:
            out[st + 1] = a[nl * nd:nl * nd + nd]   # ion density of the next stage
    return out


def read_sl(fn):
    """{Z: (r, {stage: fraction})}"""
    res, z, cols, rows = {}, None, None, []
    for l in open(fn):
        m = re.match(r'# element Z =\s*(\d+):\s*(.*)', l)
        if m:
            if z is not None: res[z] = (cols, np.array(rows))
            z = int(m.group(1)); names = m.group(2).split()[4:]; rows = []
            cols = []
            for k, n in enumerate(names):
                if n.startswith('top_'):
                    cols.append(cols[-1] + 1)
                else:
                    mm = re.match(r'(?:[A-Z][a-z]?|Z\d+)([IVX]+)$', n)
                    cols.append(ROM[mm.group(1)])
            continue
        if z is not None and l.strip() and not l.startswith('#'):
            rows.append([float(x) for x in l.split()])
    res[z] = (cols, np.array(rows))
    return res


def cmf_radius(popdir):
    sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
    import cmfgen_model as CM
    for d in (popdir, os.path.join(popdir, '..', 'cmfs3_ne')):
        f = os.path.join(d, 'RVTJ')
        if os.path.exists(f):
            _, rv = CM.read_rvtj(f)
            return np.array(rv['Radius (10^10 cm)'])
    raise SystemExit('no RVTJ for the CMFGEN radii')


def main(indir, popdir, nltex, out):
    os.makedirs(out, exist_ok=True)
    rc = cmf_radius(popdir)
    o = np.argsort(rc); lrc = np.log(rc[o])
    sl = read_sl(nltex)
    pops = {}
    for fn in sorted(glob.glob(os.path.join(indir, '*_IN'))):
        name = os.path.basename(fn)
        m = PAT.match(name)
        hdr, recs = read_in(fn)
        if not m or not os.path.exists(os.path.join(popdir, POPF[m.group(1)])):
            write_in(os.path.join(out, name), hdr, recs); continue
        sp, st = m.group(1), STAGE[m.group(2)]
        if sp not in pops: pops[sp] = read_pop(os.path.join(popdir, POPF[sp]))
        pop = pops[sp]
        cols, rows = sl[ZOF[sp]]
        rsl = rows[:, 0] / 1e10
        fr = rows[:, 4:]
        js, ju = cols.index(st), cols.index(st + 1)
        fs = []
        for k, (h, b) in enumerate(recs):
            R = float(h[0])
            c = int(np.argmin(abs(rsl - R)))
            ratio_sl = fr[c, js] / max(fr[c, ju], 1e-300)
            nj = np.exp(np.interp(np.log(R), lrc, np.log(np.maximum(pop[st][o], 1e-300))))
            nu = np.exp(np.interp(np.log(R), lrc, np.log(np.maximum(pop[st + 1][o], 1e-300))))
            f = np.clip(ratio_sl / max(nj / nu, 1e-300), 1e-30, 1e30)
            recs[k] = (h, np.clip(b * f, 1e-300, 1e300)); fs.append(f)
        fs = np.array(fs)
        print('%-7s f: min %.2e max %.2e median %.2e' % (name[:-3], fs.min(), fs.max(), np.median(fs)))
        write_in(os.path.join(out, name), hdr, recs)


if __name__ == '__main__':
    main(*sys.argv[1:5])
