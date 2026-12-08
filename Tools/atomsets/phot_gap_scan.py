#!/usr/bin/env python3
"""List the levels of a model-atom set whose CMFGEN photoionization table has
an explicit sigma = 0 at the edge (u <= 1: a spin-forbidden gap below an
excited channel, e.g. C II 2s2p2 4P) or a repeated u (a step).  Converters
before the fix of cmfgen2superlite_atom.py filled such gaps with the first
nonzero value and turned the steps into ramps.

usage: Tools/atomsets/phot_gap_scan.py <CMFGEN atomic dir> <atom dir> <ion table> [input.par]
  ion table: the SL_TABLE of make_nlte_atoms.sh (e.g. Runs/iin_day20/table_sn5.txt);
  input.par: scan only the atoms of its in_nltex_atoms (default: every ion of the table
  with a .atom file in <atom dir>).  Only the levels kept in each .atom are checked.
"""
import sys, re, glob, os
import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
import cmfgen2superlite_atom as C


def atom_levels(path):
    levs, inlev = [], False
    for s in open(path):
        if s.startswith('# level name'):
            inlev = True
            continue
        if inlev:
            q = s.split()
            if len(q) < 5 or not q[0].isdigit():
                break
            levs.append(q[1])
    return levs


def main():
    if len(sys.argv) < 4:
        sys.exit(__doc__)
    A, AT, table = sys.argv[1:4]
    tab = {}
    for s in open(table):
        p = s.split()
        if len(p) >= 5 and not p[0].startswith('#'):
            tab[p[0]] = p
    if len(sys.argv) > 4:
        par = open(sys.argv[4]).read()
        ions = [a.replace('.atom', '') for a in
                re.search(r"in_nltex_atoms\s*=\s*'([^']*)'", par).group(1).split()]
    else:
        ions = [n for n in tab if os.path.exists(os.path.join(AT, n + '.atom'))]
    for nm in ions:
        if nm not in tab:
            print(nm, 'not in the table')
            continue
        p = tab[nm]
        d = os.path.join(A, p[3])
        files = [('A', os.path.join(d, p[6] if len(p) > 6 else 'phot_data_A'))]
        files += [(f[-1], f) for f in sorted(glob.glob(d + '/phot_data_[B-Z]'))]
        levs = atom_levels(os.path.join(AT, nm + '.atom'))
        out = []
        for r, f in files:
            hdr, terms = C.read_phot(f)
            sj = hdr.get('!Split J levels', 'False').strip().lower().startswith('t')
            for lv in levs:
                try:
                    typ, sig, u = C.term_for_level(lv, terms, sj)
                except KeyError:
                    continue
                if typ not in (20, 21) or len(u) == 0:
                    continue
                zero = u[0] <= 1.0 and sig[0] <= 0.0
                dup = int(np.sum(u[1:] == u[:-1]))
                if zero or dup:
                    out.append('%s:%s%s%s' % (r, lv, ' zero-edge' if zero else '',
                                              ' dup-u=%d' % dup if dup else ''))
        nz = sum('zero-edge' in o for o in out)
        print('%-5s %4d levels, %4d flagged (%d zero-edge)' % (nm, len(levs), len(out), nz))
        for o in out:
            print('      ' + o)


if __name__ == '__main__':
    main()
