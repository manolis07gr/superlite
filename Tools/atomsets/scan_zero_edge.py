#!/usr/bin/env python3
"""List the levels of SuperLite model atoms whose CMFGEN photoionization table
(type 20/21) has sigma = 0 at the edge (u <= 1), or a step at a repeated u.

cmfgen2superlite_atom.py before commit e4217dd filled such an edge with the
first nonzero value of the table and turned the steps into ramps (C II
2s2p2 4P: zero below the C III 2s2p 3Po channel at u = 1.313).  The atoms
built before that have a spurious cross-section there.

usage: python3 -I scan_zero_edge.py <CMFGEN atomic dir> atom ...
  prints per atom: level, name, u where the table becomes nonzero, and
  whether the level's table has repeated-u steps.
"""
import os
import re
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
import cmfgen2superlite_atom as C  # noqa: E402

DIRS = {2: 'HE', 6: 'CARB', 7: 'NIT', 8: 'OXY', 10: 'NEON', 11: 'NA', 12: 'MAG', 14: 'SIL', 16: 'SUL',
        20: 'CA', 22: 'TIT', 24: 'CHRO', 26: 'FE', 27: 'COB', 28: 'NICK'}


def atom_info(path):
    z = stage = None
    phot = None
    names = []
    lines = open(path).read().splitlines()
    for l in lines[:12]:
        m = re.match(r'#\s+phot:\s+(\S+)', l)
        if m: phot = m.group(1)
        if l.startswith('element'): z = int(l.split()[1])
        if l.startswith('ion '): stage = int(l.split()[1])
    i0 = next(i for i, l in enumerate(lines) if l.startswith('nlev'))
    n = int(lines[i0].split()[1])
    names = [l.split()[1] for l in lines[i0 + 2:i0 + 2 + n]]
    return z, stage, phot, names


def main():
    A = sys.argv[1]
    for path in sys.argv[2:]:
        z, stage, phot, names = atom_info(path)
        if phot is None or z not in DIRS:
            continue
        src = os.path.join(A, DIRS[z], phot)
        if not os.path.exists(src):
            print('%s: %s not found' % (os.path.basename(path), src)); continue
        hdr, terms = C.read_phot(src)
        split_j = hdr.get('!Split J levels', 'False').strip().lower().startswith('t')
        hits = []
        seen = set()
        for i, nm in enumerate(names):
            try:
                term = C.term_for_level(nm, terms, split_j)
            except KeyError:
                continue
            typ, a, u = term
            if typ not in (20, 21) or len(u) == 0:
                continue
            key = id(term)
            zero = u[0] <= 1.0 and a[0] <= 0.0
            steps = any(u[k] == u[k + 1] for k in range(len(u) - 1))
            if zero or steps:
                unz = next((u[k] for k in range(len(u)) if a[k] > 0), float('nan'))
                hits.append((i + 1, nm, zero, unz, steps, key in seen))
                seen.add(key)
        nz = sum(1 for h in hits if h[2])
        print('%-10s %-22s levels %4d  zero at edge %3d  steps %3d' % (
            os.path.basename(path), phot, len(names), nz, sum(1 for h in hits if h[4])))
        for lv, nm, zero, unz, steps, dup in hits:
            if zero and not dup:
                print('    %4d %-28s sigma = 0 up to u = %.3f%s' % (lv, nm, unz, '  (steps)' if steps else ''))


if __name__ == '__main__':
    main()
