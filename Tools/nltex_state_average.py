#!/usr/bin/env python3
"""Average SuperLite NLTE states (output.nltex_state) of the same atoms and grid.

usage: nltex_state_average.py out state1 state2 [state3 ...]

The state fractions of each element are averaged geometrically (they span
many decades) and renormalized to unit sum per element; the cell quantities
(exterior mass, mass, density, T_e, n_e) arithmetically.  For a model whose
trace-ion populations swing between iterations (Monte Carlo noise in the
rates), the average of the last iterations is a steadier state for the
spectrum than any single one of them.
"""
import sys
import numpy as np


def read(p):
    lines = open(p).read().split('\n')
    head = lines[:4]
    nel, nst, ncell = (int(x) for x in head[1].split()[3:6])
    ez = [int(x) for x in head[2].split()[3:]]
    ns = ez[1::2]
    vals = np.array(' '.join(lines[4:]).split(), float)
    assert vals.size == ncell * (5 + nst), (p, vals.size, ncell, nst)
    return head, nst, ncell, ns, vals.reshape(ncell, 5 + nst)


def main():
    out, paths = sys.argv[1], sys.argv[2:]
    rs = [read(p) for p in paths]
    head, nst, ncell, ns = rs[0][:4]
    for r in rs[1:]:
        assert r[1] == nst and r[2] == ncell and r[3] == ns, 'states of different atoms or grids'
    a = np.array([r[4] for r in rs])
    res = a.mean(axis=0)
    x = np.exp(np.log(np.maximum(a[:, :, 5:], 1e-300)).mean(axis=0))
    o = 0
    for n in ns:
        s = x[:, o:o + n].sum(axis=1, keepdims=True)
        x[:, o:o + n] /= np.maximum(s, 1e-300)
        o += n
    res[:, 5:] = x
    with open(out, 'w') as f:
        f.write('\n'.join(head) + '\n')
        for c in range(ncell):
            f.write(''.join('%16.7E' % v for v in res[c, :5]) + '\n')
            v = res[c, 5:]
            for i in range(0, nst, 8):
                f.write(''.join('%16.7E' % w for w in v[i:i + 8]) + '\n')
    print('averaged %d states of %d cells, %d states each -> %s' % (len(paths), ncell, nst, out))


if __name__ == '__main__':
    main()
