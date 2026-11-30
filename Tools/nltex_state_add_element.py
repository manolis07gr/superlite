#!/usr/bin/env python3
"""Add an element to a saved NLTE state (output.nltex_state): its ions from
the .atom files given (lowest first), the population in the ground state of
the first of them, the other states (and the top) empty; the statistical
equilibrium of the first iteration moves them.  The element is inserted at
its place in Z (the state lists the elements in Z order).
usage: nltex_state_add_element.py <state> <new state> <ion.atom> [ion.atom ...]
"""
import sys


def nstates(atom):
    """number of states of an ion: its super-levels (the last level column)"""
    nl = None
    sl = set()
    for line in open(atom):
        w = line.split()
        if not w or w[0].startswith('#'):
            continue
        if w[0] == 'element':
            z = int(w[1])
        if w[0] == 'nlev':
            nl = int(w[1])
            continue
        if nl is not None and len(sl) < 10**9 and w[0].isdigit() and len(w) >= 5:
            if int(w[0]) <= nl:
                sl.add(int(w[-1]))
            if int(w[0]) == nl:
                break
    return z, len(sl)


src, dst, ions = sys.argv[1], sys.argv[2], sys.argv[3:]
zs = [nstates(a) for a in ions]
z = zs[0][0]
ns = sum(n for _, n in zs) + 1          # the ions' states and the top
L = open(src).read().splitlines()
h = L[1].split()
nel, nst = int(h[3]), int(h[4])
els = L[2].split()
zold = [int(x) for x in els[3::2]]
nsold = [int(x) for x in els[4::2]]
assert z not in zold, 'the element is in the state already'
pos = sum(1 for zz in zold if zz < z)          # elements before it
off = sum(nsold[:pos])                         # their states
h[3], h[4] = str(nel + 1), str(nst + ns)
pairs = list(zip(zold, nsold))
pairs.insert(pos, (z, ns))
out = [L[0], ' '.join(h), 'elements Z ns ' + ' '.join('%3d %5d' % zz for zz in pairs), L[3]]
body = L[4:]
i = 0
ncell = 0
while i < len(body):
    out.append(body[i])
    i += 1
    vals = []
    while len(vals) < nst:
        vals += body[i].split()
        i += 1
    new = ['%.7E' % 1.0] + ['%.7E' % 0.0] * (ns - 1)
    vals = vals[:off] + new + vals[off:]
    for k in range(0, len(vals), 8):
        out.append('  ' + '  '.join(vals[k:k + 8]))
    ncell += 1
open(dst, 'w').write('\n'.join(out) + '\n')
print('added Z=%d with %d states (%s) at element %d to %d cells' % (z, ns, ' '.join(str(n) for _, n in zs), pos + 1, ncell))
